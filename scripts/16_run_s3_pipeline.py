"""S3 偏りの再現（F2）自動実行・評価パイプライン（S3-3 / S3-4）。

Duet 指示書 (S3_AG実装実行指示書_v1_20261216.md) および設計書 v1 に従い、
- 段 A（64 本）を 8 並列（BEAST 2.7.7 + FLC 1.2.0、BEAGLE なし、-threads 1、延長なし）で実行
- 1 本ごとに Drive ag_runs/stage_<X>/<条件>/ へ .log、.trees.gz、stdout 先頭60行+末尾60行を退避
- manifest_stage<X>.csv を記録
- eval_s3.py + s3_judge.py で段 A を集計し STAGE_A_DONE.md を作成
- verdict / stage_A_next に従って停止、または段 B / 段 C を自動継続実行する。
"""
from __future__ import annotations

import concurrent.futures
import csv
import gzip
import hashlib
import json
import os
import shutil
import socket
import subprocess
import sys
import threading
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PKG = ROOT / "results" / "discovery_s3" / "pkg"
WORK = ROOT / "results" / "discovery_s3" / "work"
DRIVE_AG = Path("/Users/mitsuhashikouga/Library/CloudStorage/GoogleDrive-kohga1220@gmail.com/マイドライブ/comp-hist-ling/s3_bias_repro_20261216/ag_runs")
JAVA_BIN = ROOT / ".tools" / "beast2.7.7" / "jre" / "bin" / "java"
LAUNCHER = ROOT / ".tools" / "beast2.7.7" / "lib" / "launcher.jar"
PKG_DIR = ROOT / ".tools" / "beast2_pkgs"
PYTHON_BIN = ROOT / ".venv" / "bin" / "python"

HOSTNAME = socket.gethostname()
MANIFEST_LOCK = threading.Lock()


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def head_tail_60(src: Path, dst: Path) -> None:
    lines = src.read_text(encoding="utf-8", errors="replace").splitlines()
    if len(lines) <= 120:
        dst.write_text("\n".join(lines) + "\n", encoding="utf-8")
    else:
        out = lines[:60] + [f"... ({len(lines) - 120} lines omitted) ..."] + lines[-60:]
        dst.write_text("\n".join(out) + "\n", encoding="utf-8")


def run_single_chain(row: dict[str, str], stage_dir: Path, manifest_path: Path) -> dict[str, str]:
    stage = row["stage"]
    cond = row["cond"]
    xml_rel = row["xml"]
    chain = int(row["chain"])
    seed = row["beast_seed"]
    chain_len = row["chainLength"]
    log_every = row["logEvery"]
    expected_sha = row["xml_sha256"]

    src_xml = PKG / "runs" / xml_rel
    actual_sha = sha256_file(src_xml)
    if actual_sha != expected_sha:
        raise RuntimeError(f"XML sha256 mismatch for {xml_rel}: {actual_sha} != {expected_sha}")

    stem = Path(xml_rel).stem
    suffix = "_c2" if chain == 2 else ""
    out_label = f"{stem}{suffix}"

    dst_cond_dir = stage_dir / cond
    dst_cond_dir.mkdir(parents=True, exist_ok=True)
    dst_log = dst_cond_dir / f"{out_label}.log"
    dst_trees_gz = dst_cond_dir / f"{out_label}.trees.gz"
    dst_stdout = dst_cond_dir / f"{out_label}_stdout_head60_tail60.txt"

    # Idempotent skip if already completed cleanly
    if dst_log.exists() and dst_trees_gz.exists() and dst_log.stat().st_size > 1000 and dst_trees_gz.stat().st_size > 1000:
        return {
            "xml": xml_rel,
            "chain": str(chain),
            "beast_seed": seed,
            "xml_sha256": actual_sha,
            "start_utc": "SKIPPED_EXISTING",
            "end_utc": "SKIPPED_EXISTING",
            "exit_code": "0",
            "retried": "False",
            "log_sha256": sha256_file(dst_log),
            "trees_gz_sha256": sha256_file(dst_trees_gz),
            "hostname": HOSTNAME,
        }

    wdir = WORK / f"stage_{stage}" / cond / out_label
    if wdir.exists():
        shutil.rmtree(wdir)
    wdir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src_xml, wdir / src_xml.name)

    cmd = [
        str(JAVA_BIN),
        "-Xss256m",
        "-Xmx1500m",
        "-Duser.language=en",
        f"-Dbeast.user.package.dir={PKG_DIR}",
        "-cp",
        str(LAUNCHER),
        "beast.pkgmgmt.launcher.BeastLauncher",
        "-threads",
        "1",
        "-seed",
        str(seed),
        "-overwrite",
        "-D",
        f"chainLength={chain_len},logEvery={log_every}",
        src_xml.name,
    ]

    retried = False
    start_utc = utc_now()
    stdout_path = wdir / "stdout.txt"
    with stdout_path.open("w", encoding="utf-8") as sf:
        p = subprocess.run(cmd, cwd=wdir, stdout=sf, stderr=subprocess.STDOUT)
    if p.returncode != 0:
        retried = True
        with stdout_path.open("w", encoding="utf-8") as sf:
            p = subprocess.run(cmd, cwd=wdir, stdout=sf, stderr=subprocess.STDOUT)
    end_utc = utc_now()

    raw_log = wdir / f"{stem}.log"
    raw_trees = wdir / f"{stem}.trees"
    log_sha = ""
    trees_sha = ""
    if p.returncode == 0 and raw_log.exists() and raw_trees.exists():
        shutil.copy2(raw_log, dst_log)
        with raw_trees.open("rb") as f_in, gzip.open(dst_trees_gz, "wb", compresslevel=6) as f_out:
            shutil.copyfileobj(f_in, f_out)
        head_tail_60(stdout_path, dst_stdout)
        log_sha = sha256_file(dst_log)
        trees_sha = sha256_file(dst_trees_gz)
        # Clean local work dir immediately to keep Mac mini disk lean
        shutil.rmtree(wdir, ignore_errors=True)
    else:
        if stdout_path.exists():
            head_tail_60(stdout_path, dst_stdout)

    rec = {
        "xml": xml_rel,
        "chain": str(chain),
        "beast_seed": seed,
        "xml_sha256": actual_sha,
        "start_utc": start_utc,
        "end_utc": end_utc,
        "exit_code": str(p.returncode),
        "retried": str(retried),
        "log_sha256": log_sha,
        "trees_gz_sha256": trees_sha,
        "hostname": HOSTNAME,
    }

    with MANIFEST_LOCK:
        write_hdr = not manifest_path.exists()
        with manifest_path.open("a", encoding="utf-8", newline="") as mf:
            w = csv.DictWriter(mf, fieldnames=list(rec.keys()))
            if write_hdr:
                w.writeheader()
            w.writerow(rec)
    print(f"[{utc_now()}] stage={stage} {out_label} seed={seed} exit={p.returncode} retried={retried}", flush=True)
    return rec


def run_stage(stage: str, rows: list[dict[str, str]], workers: int = 8) -> tuple[Path, list[dict[str, str]]]:
    stage_dir = DRIVE_AG / f"stage_{stage}"
    stage_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = stage_dir / f"manifest_stage{stage}.csv"

    print(f"[{utc_now()}] === Starting Stage {stage}: {len(rows)} chains with {workers} parallel workers ===", flush=True)
    records = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(run_single_chain, r, stage_dir, manifest_path) for r in rows]
        for fut in concurrent.futures.as_completed(futs):
            records.append(fut.result())
    print(f"[{utc_now()}] === Completed Stage {stage}: {len(records)} chains ===", flush=True)
    return stage_dir, records


def evaluate_stage(stage: str, rows: list[dict[str, str]], eval_all_dir: Path, stage_dir: Path) -> dict:
    eval_all_dir.mkdir(parents=True, exist_ok=True)
    for r in rows:
        cond = r["cond"]
        stem = Path(r["xml"]).stem
        suffix = "_c2" if int(r["chain"]) == 2 else ""
        label = f"{stem}{suffix}"
        logf = stage_dir / cond / f"{label}.log"
        trf = stage_dir / cond / f"{label}.trees.gz"
        truthf = PKG / r["truth_json"]
        outj = eval_all_dir / f"{label}.json"
        if logf.exists() and trf.exists() and not outj.exists():
            subprocess.run(
                [str(PYTHON_BIN), "-I", str(PKG / "eval_s3.py"), str(logf), str(trf), str(truthf), label, str(outj)],
                check=True,
                stdout=subprocess.DEVNULL,
            )

    judge_out = stage_dir / f"judge_stage{stage}.json"
    p = subprocess.run(
        [str(PYTHON_BIN), "-I", str(PKG / "s3_judge.py"), str(PKG / "runs" / "run_list.csv"), str(eval_all_dir), str(judge_out)],
        check=True,
        capture_output=True,
        text=True,
    )
    return json.loads(judge_out.read_text(encoding="utf-8"))


def write_done_md(stage: str, records: list[dict[str, str]], judge: dict) -> None:
    n_ok = sum(1 for r in records if r["exit_code"] == "0")
    n_retried = sum(1 for r in records if r["retried"] == "True")
    v = judge.get("verdict", {})
    md = (
        f"# S3 Stage {stage} 完了報告（Antigravity）\n\n"
        f"- 完了時刻 (UTC): {utc_now()}\n"
        f"- 実行本数: {len(records)}（正常終了 {n_ok}、やり直し {n_retried}）\n"
        f"- 年代主張なし、封印データ NichiRyuuLex 未開封、延長なし。\n\n"
        f"## s3_judge.py 要約（正式判定は Duet が実ファイルから再計算）\n\n"
        f"```json\n{json.dumps(v, ensure_ascii=False, indent=2)}\n```\n"
    )
    (DRIVE_AG / f"STAGE_{stage}_DONE.md").write_text(md, encoding="utf-8")


def main() -> None:
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    all_rows = list(csv.DictReader((PKG / "runs" / "run_list.csv").open(encoding="utf-8")))
    rows_a = [r for r in all_rows if r["stage"] == "A"]
    rows_b = [r for r in all_rows if r["stage"] == "B"]
    rows_c = [r for r in all_rows if r["stage"] == "C"]

    eval_all_dir = DRIVE_AG / "eval_all"

    # Stage A (64 chains)
    stage_a_dir, rec_a = run_stage("A", rows_a, workers=workers)
    judge_a = evaluate_stage("A", rows_a, eval_all_dir, stage_a_dir)
    write_done_md("A", rec_a, judge_a)

    verdict = judge_a.get("verdict", {})
    overall = verdict.get("overall_T1_M0", "")
    next_step = verdict.get("stage_A_next", "")
    print(f"[{utc_now()}] Stage A verdict: overall={overall} | stage_A_next={next_step}", flush=True)

    # Design doc §7.5 stopping rules (design doc takes priority over s3_judge.py on 判定不能)
    if overall == "判定不能" or overall.startswith("F2不要") or "停止" in next_step:
        print(f"[{utc_now()}] Stopping after Stage A per Design §7.5 (overall={overall}).", flush=True)
        return

    if "T2N0・T2BA だけ" in next_step or overall == "否定":
        rows_c_t2 = [r for r in rows_c if r["cond"] in ("T2N0", "T2BA")]
        stage_c_dir, rec_c = run_stage("C", rows_c_t2, workers=workers)
        judge_c = evaluate_stage("C", rows_c_t2, eval_all_dir, stage_c_dir)
        write_done_md("C", rec_c, judge_c)
        return

    # Otherwise proceed to Stage B (50 chains) then Stage C (30 chains)
    stage_b_dir, rec_b = run_stage("B", rows_b, workers=workers)
    judge_b = evaluate_stage("B", rows_b, eval_all_dir, stage_b_dir)
    write_done_md("B", rec_b, judge_b)

    stage_c_dir, rec_c = run_stage("C", rows_c, workers=workers)
    judge_c = evaluate_stage("C", rows_c, eval_all_dir, stage_c_dir)
    write_done_md("C", rec_c, judge_c)


if __name__ == "__main__":
    main()
