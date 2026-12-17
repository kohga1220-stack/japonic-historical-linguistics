# G1 再集計 監査提出レポート（Antigravity → Duet, 2026-12-18）

- 実行期間 (UTC): `2026-12-17T19:41:39Z` 〜 `2026-12-17T19:41:52Z`
- 厳守事項: BEAST 未実行、既存ファイル無改変、年代主張なし、封印済み `NichiRyuuLex` 未開封、延長なし。

## 1. 入力・整合性チェック
- 入力 177 件の SHA-256 照合: **177 / 177 完全一致**（`input_sha256_check.csv`）。
- S3 全 84 鎖（Stage A 64 本 + Stage C 20 本）を `.log`・`.trees.gz` からゼロベース再計算（既存 `ag_runs/eval_all/` は不使用）。
- 関門通過数: **81 / 84 鎖**。
- 既存 `judge_stageC.json` との完全一致: **`True`**（`verdict`, `cells`, `K1`, `two_chain` 全一致）。
- 既存 `judge_stageA.json` の Stage A セル・K1・2 鎖一致: **`True`**。

## 2. S3 再集計要約（正式判定は Duet 監査で確定）
```json
{
  "overall_T1_M0": "否定",
  "N0": {
    "sis": "非再現",
    "time": "非再現",
    "K1": "中間"
  },
  "BA": {
    "sis": "非再現",
    "time": "非再現",
    "K1": "中間"
  },
  "multimodal_flag": false,
  "two_chain_pairs": 4,
  "stage_A_next": "B を省き C の T2N0・T2BA だけ回す",
  "secondary": {
    "B1": {
      "sis": "判定不能",
      "time": "判定不能"
    },
    "B2": {
      "sis": "判定不能",
      "time": "判定不能"
    },
    "B3": {
      "sis": "判定不能",
      "time": "判定不能"
    },
    "B4": {
      "sis": "判定不能",
      "time": "判定不能"
    },
    "C4": {
      "sis": "判定不能",
      "time": "判定不能"
    },
    "X12": {
      "sis": "判定不能",
      "time": "判定不能"
    },
    "T2N0": {
      "sis": "非再現",
      "time": "非再現"
    },
    "T2BA": {
      "sis": "非再現",
      "time": "中間"
    }
  },
  "M1": {
    "N0": {
      "sis": "非再現",
      "time": "非再現"
    },
    "BA": {
      "sis": "非再現",
      "time": "中間"
    }
  }
}
```

## 3. `seed 105` 基準樹の再計算（検査用記述値のみ・年代主張なし）
```json
{
  "source_files": [
    "seed105_0-20000000.trees.gz.part1",
    "seed105_0-20000000.trees.gz.part2"
  ],
  "burnin_fraction": 0.25,
  "n_trees_total": 10001,
  "n_trees_used": 7501,
  "dating_policy": "NO_DATED_CLAIMS (diagnostic reference metrics only)",
  "Root_height_diag": {
    "median": 5507.57,
    "hpd95": [
      4273.58,
      5999.98
    ]
  },
  "OJ_tip_diag": {
    "median": 1233.97,
    "hpd95": [
      1200.01,
      1289.24
    ]
  },
  "MJ_tip_diag": {
    "median": 602.07,
    "hpd95": [
      455.63,
      650.0
    ]
  },
  "K2_TokyoKyoto_MRCA_diag": {
    "median": 2512.03,
    "hpd95": [
      1912.58,
      2965.51
    ]
  },
  "K2_P_TK_younger_than_OJ": 0.0,
  "K3_Hokkaido_parent_diag": {
    "median": 313.42,
    "hpd95": [
      174.19,
      465.45
    ]
  },
  "K4_P_MJ_outside_M46_and_sister_OJ": 1.0,
  "P_MJ_outside_M46": 1.0,
  "P_OJ_outside_M46": 1.0,
  "P_OJ_MJ_sister": 1.0,
  "P_Ryukyuan10_monophyletic": 1.0,
  "P_Mainland46_monophyletic": 0.8772
}
```

## 4. 提出ファイル一覧（全 10 点）
1. `input_sha256_check.csv`
2. `env_and_versions.json`
3. `g1_recalc_script.py`
4. `eval_recalc/`（84 JSON）
5. `g1_recalc_per_chain.csv`
6. `g1_recalc_summary.json`
7. `g1_recalc_diff_vs_existing.json`
8. `seed105_ref_check.json`
9. `G1_RECALC_REPORT_FOR_DUET.md`
10. `SHA256SUMS.txt`
