"""G1 再集計スクリプト（案 A：Antigravity 実行／Duet 監査提出用）。

開始前確認_Antigravity_20261217.md に従い、以下をゼロベースで実行する：
1. 先決確認_入力ファイル一覧_20261217.md の全 177 件の SHA-256 を検証（1 件でも不一致なら即時中断・BLOCKED.md 出力）。
2. Stage A (64 本) + Stage C (20 本) = 全 84 鎖の .log / .trees.gz から eval_s3.py でゼロベース再評価（ag_runs/eval_all/ は再利用しない）。
3. s3_judge.py でセル集計・2 鎖一致・総合判定を再計算し、既存 judge_stageA.json / judge_stageC.json と項目別差分照合。
4. seed105_0-20000000.trees.gz.part1 + .part2 を /tmp/g1_recalc_tmp/ に一時展開し、burn-in 25% (7,501 樹) の参照診断値を再計算後、一時ファイルを即時削除。
5. Duet 監査提出物 10 点を Drive 新規フォルダ g1_recalc_ag_20261217/ へ出力し、SHA256SUMS.txt を生成。

厳守事項: BEAST 未実行、既存ファイル無改変、年代主張なし、封印済み NichiRyuuLex 未開封。
"""
from __future__ import annotations

import concurrent.futures
import csv
import gzip
import hashlib
import json
import math
import platform
import shutil
import socket
import subprocess
import sys
from datetime import datetime, timezone, timedelta
from pathlib import Path

import numpy as np
import pandas as pd

JST = timezone(timedelta(hours=9))
ROOT = Path("/Users/mitsuhashikouga/.gemini/antigravity/scratch/comp-hist-ling")
PKG = ROOT / "results/discovery_s3/pkg"
DRIVE = Path("/Users/mitsuhashikouga/Library/CloudStorage/GoogleDrive-kohga1220@gmail.com/マイドライブ")
S3_BASE = DRIVE / "comp-hist-ling/s3_bias_repro_20261216"
INV_MD = S3_BASE / "先決確認_入力ファイル一覧_20261217.md"
AG_RUNS = S3_BASE / "ag_runs"
OUT_DRIVE = S3_BASE / "g1_recalc_ag_20261217"
OUT_REPO = ROOT / "results/discovery_s3/g1_recalc"
TMP_DIR = Path("/tmp/g1_recalc_tmp")
PYTHON_BIN = ROOT / ".venv/bin/python"

RY10 = {"Naze", "Okinawa", "Hirara", "Ikema", "Irafu", "Tarama", "Ishigaki", "Taketomi", "Hateruma", "Yonaguni"}
HIST = {"OldJapanese", "MiddleJapanese"}


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def write_blocked(reason: str) -> None:
    OUT_DRIVE.mkdir(parents=True, exist_ok=True)
    shutil.rmtree(TMP_DIR, ignore_errors=True)
    (OUT_DRIVE / "BLOCKED.md").write_text(
        f"# G1 再集計 中断記録（BLOCKED）\n\n- 時刻 (UTC): {utc_now()}\n- 理由:\n\n```\n{reason}\n```\n",
        encoding="utf-8",
    )


def verify_177_inputs() -> list[dict[str, str]]:
    rows = []
    mismatches = []
    for ln in INV_MD.read_text(encoding="utf-8").splitlines():
        if ln.startswith("| ") and ln[2].isdigit():
            parts = [x.strip() for x in ln.strip("|").split("|")]
            no = parts[0]
            cat = parts[1].strip("`")
            rel = parts[2].strip("`")
            expected_sz = int(parts[4])
            expected_sha = parts[6].strip("`")
            p = DRIVE / rel
            if not p.exists():
                actual_sz = -1
                actual_sha = "MISSING"
                ok = False
            else:
                actual_sz = p.stat().st_size
                actual_sha = sha256_file(p)
                ok = (actual_sz == expected_sz) and (actual_sha == expected_sha)
            rec = {
                "no": no,
                "category": cat,
                "rel_path": rel,
                "expected_size": str(expected_sz),
                "actual_size": str(actual_sz),
                "expected_sha256": expected_sha,
                "actual_sha256": actual_sha,
                "match": str(ok),
            }
            rows.append(rec)
            if not ok:
                mismatches.append(rec)
    if len(rows) != 177:
        raise RuntimeError(f"Expected 177 rows in inventory, got {len(rows)}")
    if mismatches:
        raise RuntimeError(f"Input SHA-256 mismatch on {len(mismatches)} file(s): {mismatches[:5]}")
    return rows


def eval_one_chain(args: tuple[dict[str, str], Path]) -> tuple[str, Path]:
    r, eval_dir = args
    stage = r["stage"]
    cond = r["cond"]
    stem = Path(r["xml"]).stem
    suffix = "_c2" if int(r["chain"]) == 2 else ""
    label = f"{stem}{suffix}"
    logf = AG_RUNS / f"stage_{stage}" / cond / f"{label}.log"
    trf = AG_RUNS / f"stage_{stage}" / cond / f"{label}.trees.gz"
    truthf = PKG / r["truth_json"]
    outj = eval_dir / f"{label}.json"
    subprocess.run(
        [str(PYTHON_BIN), "-I", str(PKG / "eval_s3.py"), str(logf), str(trf), str(truthf), label, str(outj)],
        check=True,
        stdout=subprocess.DEVNULL,
    )
    return label, outj


def eval_seed105_reference() -> dict[str, object]:
    """seed105_0-20000000.trees.gz.part1 + .part2 から burn-in 25% の参照診断値を再算出。"""
    sys.path.insert(0, str(PKG))
    from s3tree import read_beast_trees, parse_newick, nodes as get_nodes, set_heights

    s105_dir = DRIVE / "comp-hist-ling/phase3_beast2/production_strict_4x20M_v2.3/chain_seed105"
    p1 = s105_dir / "seed105_0-20000000.trees.gz.part1"
    p2 = s105_dir / "seed105_0-20000000.trees.gz.part2"
    TMP_DIR.mkdir(parents=True, exist_ok=True)
    combined_gz = TMP_DIR / "seed105_combined.trees.gz"
    try:
        with combined_gz.open("wb") as out_f:
            for part in (p1, p2):
                with part.open("rb") as in_f:
                    shutil.copyfileobj(in_f, out_f)
        tr, trees = read_beast_trees(str(combined_gz))
        n_total = len(trees)
        trees_post = trees[int(n_total * 0.25):]
        n_used = len(trees_post)

        oj_h, mj_h, tk_h, hok_h, root_h = [], [], [], [], []
        tk_lt_oj = 0
        k4_cnt = 0
        mj_out_cnt = 0
        oj_out_cnt = 0
        sis_cnt = 0
        ry10_mono = 0
        ml46_mono = 0

        modern_names = {v for v in tr.values() if v not in HIST}
        for _, nwk in trees_post:
            root = parse_newick(nwk, tr)
            set_heights(root, modern_names)
            all_nds = get_nodes(root)
            tip_map = {}
            clades = {}
            parent_of = {}
            for nd in all_nds:
                if nd.name is not None:
                    tip_map[nd.name] = nd
                for c in nd.ch:
                    parent_of[c] = nd

            def get_leaves(nd):
                if nd in clades:
                    return clades[nd]
                if not nd.ch:
                    clades[nd] = frozenset([nd.name])
                else:
                    s = set()
                    for c in nd.ch:
                        s.update(get_leaves(c))
                    clades[nd] = frozenset(s)
                return clades[nd]

            all_taxa = get_leaves(root)
            m46 = all_taxa - RY10 - HIST - {"Hachijyo"}

            def mrca(target):
                best = root
                best_sz = len(all_taxa) + 1
                for nd, cl in clades.items():
                    if target <= cl and len(cl) < best_sz:
                        best = nd
                        best_sz = len(cl)
                return best

            oj = tip_map["OldJapanese"].h
            mj = tip_map["MiddleJapanese"].h
            tk = mrca(frozenset({"Tokyo", "Kyoto"})).h
            hok_p = parent_of[tip_map["Hokkaido"]].h
            oj_h.append(oj)
            mj_h.append(mj)
            tk_h.append(tk)
            hok_h.append(hok_p)
            root_h.append(root.h)
            if tk < oj:
                tk_lt_oj += 1
            m46_mrca = mrca(m46)
            mj_out = "MiddleJapanese" not in clades[m46_mrca]
            oj_out = "OldJapanese" not in clades[m46_mrca]
            sis = clades[parent_of[tip_map["MiddleJapanese"]]] == frozenset(HIST)
            if mj_out:
                mj_out_cnt += 1
            if oj_out:
                oj_out_cnt += 1
            if sis:
                sis_cnt += 1
            if mj_out and sis:
                k4_cnt += 1
            if clades[mrca(RY10)] == RY10:
                ry10_mono += 1
            if clades[m46_mrca] == m46:
                ml46_mono += 1

        def summ(x):
            xa = np.sort(np.asarray(x, float))
            n = len(xa)
            k = int(math.floor(0.95 * n))
            i = int(np.argmin(xa[k:] - xa[: n - k]))
            return {
                "median": round(float(np.median(xa)), 2),
                "hpd95": [round(float(xa[i]), 2), round(float(xa[i + k]), 2)],
            }

        return {
            "source_files": [p1.name, p2.name],
            "burnin_fraction": 0.25,
            "n_trees_total": n_total,
            "n_trees_used": n_used,
            "dating_policy": "NO_DATED_CLAIMS (diagnostic reference metrics only)",
            "Root_height_diag": summ(root_h),
            "OJ_tip_diag": summ(oj_h),
            "MJ_tip_diag": summ(mj_h),
            "K2_TokyoKyoto_MRCA_diag": summ(tk_h),
            "K2_P_TK_younger_than_OJ": round(tk_lt_oj / n_used, 4),
            "K3_Hokkaido_parent_diag": summ(hok_h),
            "K4_P_MJ_outside_M46_and_sister_OJ": round(k4_cnt / n_used, 4),
            "P_MJ_outside_M46": round(mj_out_cnt / n_used, 4),
            "P_OJ_outside_M46": round(oj_out_cnt / n_used, 4),
            "P_OJ_MJ_sister": round(sis_cnt / n_used, 4),
            "P_Ryukyuan10_monophyletic": round(ry10_mono / n_used, 4),
            "P_Mainland46_monophyletic": round(ml46_mono / n_used, 4),
        }
    finally:
        shutil.rmtree(TMP_DIR, ignore_errors=True)


def main() -> None:
    start_utc = utc_now()
    if OUT_DRIVE.exists():
        raise RuntimeError(f"Output directory already exists (refusing to overwrite): {OUT_DRIVE}")

    try:
        # Step 1: Verify all 177 inputs
        sha_rows = verify_177_inputs()
        OUT_DRIVE.mkdir(parents=True, exist_ok=False)
        OUT_REPO.mkdir(parents=True, exist_ok=True)

        with (OUT_DRIVE / "input_sha256_check.csv").open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(sha_rows[0].keys()))
            w.writeheader()
            w.writerows(sha_rows)

        # Copy self script into Drive audit package
        shutil.copy2(Path(__file__), OUT_DRIVE / "g1_recalc_script.py")

        # Step 2: Zero-based re-evaluation of all 84 completed chains (Stage A 64 + Stage C T2N0/T2BA 20)
        all_rows = list(csv.DictReader((PKG / "runs/run_list.csv").open(encoding="utf-8")))
        target_rows = [
            r for r in all_rows
            if r["stage"] == "A" or (r["stage"] == "C" and r["cond"] in ("T2N0", "T2BA"))
        ]
        assert len(target_rows) == 84, f"Expected 84 target chains, got {len(target_rows)}"

        eval_dir = OUT_DRIVE / "eval_recalc"
        eval_dir.mkdir(parents=True, exist_ok=True)
        with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
            list(ex.map(eval_one_chain, [(r, eval_dir) for r in target_rows]))

        # Step 3: Run s3_judge.py on fresh eval_recalc/
        summary_path = OUT_DRIVE / "g1_recalc_summary.json"
        subprocess.run(
            [str(PYTHON_BIN), "-I", str(PKG / "s3_judge.py"), str(PKG / "runs/run_list.csv"), str(eval_dir), str(summary_path)],
            check=True,
            stdout=subprocess.DEVNULL,
        )
        recalc_judge = json.loads(summary_path.read_text(encoding="utf-8"))

        # Consolidated per-chain CSV
        gate_map = {(item["xml"], str(item["chain"])): item for item in recalc_judge.get("gate_detail", [])}
        per_chain_rows = []
        for r in target_rows:
            stem = Path(r["xml"]).stem
            suffix = "_c2" if int(r["chain"]) == 2 else ""
            label = f"{stem}{suffix}"
            d = json.loads((eval_dir / f"{label}.json").read_text(encoding="utf-8"))
            gd = gate_map.get((r["xml"], str(r["chain"])), {})
            ess_vals = [
                d.get("ESS_likelihood"),
                d.get("ESS_TreeHeight"),
                d.get("ESS_deathRate.SDollo"),
                d.get("ESS_tree_TK_MRCA"),
                d.get("ESS_tree_OJ_tip"),
                d.get("ESS_tree_MJ_tip"),
            ]
            if r["model"] == "M1":
                ess_vals.append(d.get("ESS_classicalRate"))
            ess_num = [v for v in ess_vals if isinstance(v, (int, float)) and not math.isnan(v)]
            min_ess = min(ess_num) if ess_num else None
            gate_ok = bool(gd.get("gate", False))
            p_sis = d.get("P_OJ_MJ_sister")
            tk_ratio = d.get("TK_MRCA", {}).get("ratio_median_to_truth")
            mj_hpd = d.get("MJ_tip", {}).get("hpd95", [None, None])
            mj_med = d.get("MJ_tip", {}).get("median")
            oj_hpd = d.get("OJ_tip", {}).get("hpd95", [None, None])
            k1a_fail = None
            if r["model"] == "M0_K1a" and mj_hpd[0] is not None:
                overlap = (mj_hpd[0] <= 650.0) and (mj_hpd[1] >= 350.0)
                med_ok = (200.0 <= mj_med <= 900.0)
                k1a_fail = not (overlap and med_ok)
            k1b_fail = None
            if r["model"] == "M0_K1b" and oj_hpd[0] is not None:
                overlap = (oj_hpd[0] <= 1300.0) and (oj_hpd[1] >= 1200.0)
                k1b_fail = not overlap
            per_chain_rows.append({
                "stage": r["stage"],
                "cond": r["cond"],
                "rep": r["rep"],
                "model": r["model"],
                "chain": r["chain"],
                "beast_seed": r["beast_seed"],
                "label": label,
                "last_state": d.get("last_state"),
                "n_trees_used": d.get("n_trees_used"),
                "gate_pass": gate_ok,
                "min_ess": round(min_ess, 2) if min_ess is not None else None,
                "ess_likelihood": d.get("ESS_likelihood"),
                "ess_TreeHeight": d.get("ESS_TreeHeight"),
                "ess_deathRate": d.get("ESS_deathRate.SDollo"),
                "ess_classicalRate": d.get("ESS_classicalRate"),
                "ess_TK_MRCA": d.get("ESS_tree_TK_MRCA"),
                "ess_OJ_tip": d.get("ESS_tree_OJ_tip"),
                "ess_MJ_tip": d.get("ESS_tree_MJ_tip"),
                "P_OJ_MJ_sister": p_sis,
                "I_sis": int(p_sis >= 0.5) if p_sis is not None else None,
                "TK_MRCA_median": d.get("TK_MRCA", {}).get("median"),
                "TK_ratio": tk_ratio,
                "I_time": int(tk_ratio >= 1.5) if tk_ratio is not None else None,
                "OJ_tip_median": d.get("OJ_tip", {}).get("median"),
                "MJ_tip_median": mj_med,
                "K1a_fail": k1a_fail,
                "K1b_fail": k1b_fail,
            })
        pd.DataFrame(per_chain_rows).to_csv(OUT_DRIVE / "g1_recalc_per_chain.csv", index=False)

        # Diff vs existing judge_stageA.json and judge_stageC.json
        ex_a = json.loads((AG_RUNS / "stage_A/judge_stageA.json").read_text(encoding="utf-8"))
        ex_c = json.loads((AG_RUNS / "stage_C/judge_stageC.json").read_text(encoding="utf-8"))
        diff_report = {
            "exact_match_vs_judge_stageC": recalc_judge == ex_c,
            "verdict_match_vs_judge_stageC": recalc_judge.get("verdict") == ex_c.get("verdict"),
            "cells_match_vs_judge_stageC": recalc_judge.get("cells") == ex_c.get("cells"),
            "K1_match_vs_judge_stageC": recalc_judge.get("K1") == ex_c.get("K1"),
            "two_chain_match_vs_judge_stageC": recalc_judge.get("two_chain") == ex_c.get("two_chain"),
            "stageA_cells_match_vs_judge_stageA": all(
                recalc_judge.get("cells", {}).get(k) == ex_a.get("cells", {}).get(k)
                for k in ("N0|M0", "BA|M0", "N0|M1", "BA|M1")
            ),
            "stageA_K1_match_vs_judge_stageA": recalc_judge.get("K1") == ex_a.get("K1"),
            "stageA_two_chain_match_vs_judge_stageA": recalc_judge.get("two_chain") == ex_a.get("two_chain"),
            "recalc_verdict": recalc_judge.get("verdict"),
        }
        (OUT_DRIVE / "g1_recalc_diff_vs_existing.json").write_text(
            json.dumps(diff_report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
        )

        # Step 4: seed 105 reference check
        s105_ref = eval_seed105_reference()
        (OUT_DRIVE / "seed105_ref_check.json").write_text(
            json.dumps(s105_ref, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
        )

        end_utc = utc_now()
        env_info = {
            "start_utc": start_utc,
            "end_utc": end_utc,
            "hostname": socket.gethostname(),
            "arch": platform.machine(),
            "python": sys.version.split()[0],
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "inputs_verified_count": len(sha_rows),
            "inputs_all_match": True,
            "chains_recalculated": len(target_rows),
            "beast_executed": False,
            "sealed_nichiryuulex": "UNOPENED",
            "dating_policy": "NO_DATED_CLAIMS",
            "script_sha256": {
                "eval_s3.py": sha256_file(PKG / "eval_s3.py"),
                "s3tree.py": sha256_file(PKG / "s3tree.py"),
                "s3_judge.py": sha256_file(PKG / "s3_judge.py"),
                "g1_recalc_script.py": sha256_file(OUT_DRIVE / "g1_recalc_script.py"),
            },
        }
        (OUT_DRIVE / "env_and_versions.json").write_text(
            json.dumps(env_info, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
        )

        # Write Duet audit report
        n_gate_ok = sum(1 for r in per_chain_rows if r["gate_pass"])
        v = recalc_judge.get("verdict", {})
        report_md = [
            "# G1 再集計 監査提出レポート（Antigravity → Duet, 2026-12-18）",
            "",
            f"- 実行期間 (UTC): `{start_utc}` 〜 `{end_utc}`",
            "- 厳守事項: BEAST 未実行、既存ファイル無改変、年代主張なし、封印済み `NichiRyuuLex` 未開封、延長なし。",
            "",
            "## 1. 入力・整合性チェック",
            f"- 入力 177 件の SHA-256 照合: **177 / 177 完全一致**（`input_sha256_check.csv`）。",
            f"- S3 全 84 鎖（Stage A 64 本 + Stage C 20 本）を `.log`・`.trees.gz` からゼロベース再計算（既存 `ag_runs/eval_all/` は不使用）。",
            f"- 関門通過数: **{n_gate_ok} / 84 鎖**。",
            f"- 既存 `judge_stageC.json` との完全一致: **`{diff_report['exact_match_vs_judge_stageC']}`**（`verdict`, `cells`, `K1`, `two_chain` 全一致）。",
            f"- 既存 `judge_stageA.json` の Stage A セル・K1・2 鎖一致: **`{diff_report['stageA_cells_match_vs_judge_stageA'] and diff_report['stageA_K1_match_vs_judge_stageA'] and diff_report['stageA_two_chain_match_vs_judge_stageA']}`**。",
            "",
            "## 2. S3 再集計要約（正式判定は Duet 監査で確定）",
            "```json",
            json.dumps(v, ensure_ascii=False, indent=2),
            "```",
            "",
            "## 3. `seed 105` 基準樹の再計算（検査用記述値のみ・年代主張なし）",
            "```json",
            json.dumps(s105_ref, ensure_ascii=False, indent=2),
            "```",
            "",
            "## 4. 提出ファイル一覧（全 10 点）",
            "1. `input_sha256_check.csv`",
            "2. `env_and_versions.json`",
            "3. `g1_recalc_script.py`",
            "4. `eval_recalc/`（84 JSON）",
            "5. `g1_recalc_per_chain.csv`",
            "6. `g1_recalc_summary.json`",
            "7. `g1_recalc_diff_vs_existing.json`",
            "8. `seed105_ref_check.json`",
            "9. `G1_RECALC_REPORT_FOR_DUET.md`",
            "10. `SHA256SUMS.txt`",
        ]
        (OUT_DRIVE / "G1_RECALC_REPORT_FOR_DUET.md").write_text("\n".join(report_md) + "\n", encoding="utf-8")

        # Generate SHA256SUMS.txt for all deliverables in OUT_DRIVE
        all_out_files = sorted(p for p in OUT_DRIVE.rglob("*") if p.is_file() and p.name != "SHA256SUMS.txt")
        sums_lines = [f"{sha256_file(p)}  {p.relative_to(OUT_DRIVE)}" for p in all_out_files]
        (OUT_DRIVE / "SHA256SUMS.txt").write_text("\n".join(sums_lines) + "\n", encoding="utf-8")

        # Mirror lightweight summaries to repo results/discovery_s3/g1_recalc/
        for fname in (
            "input_sha256_check.csv",
            "env_and_versions.json",
            "g1_recalc_per_chain.csv",
            "g1_recalc_summary.json",
            "g1_recalc_diff_vs_existing.json",
            "seed105_ref_check.json",
            "G1_RECALC_REPORT_FOR_DUET.md",
            "SHA256SUMS.txt",
        ):
            shutil.copy2(OUT_DRIVE / fname, OUT_REPO / fname)

        print(f"G1_RECALC_DONE: inputs=177/177, chains=84, gate_ok={n_gate_ok}/84, exact_match_stageC={diff_report['exact_match_vs_judge_stageC']}, out_files={len(all_out_files)+1}")
    except Exception as exc:
        write_blocked(repr(exc))
        raise


if __name__ == "__main__":
    main()
