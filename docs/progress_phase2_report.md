# 第2フェーズ 本番実行レポート（前段診断・CoPaR 音韻対応抽出・借用候補）

- **実施日**: 2026-12-12
- **担当**: Antigravity（Mac mini 本番実行・成果物確定）
- **ブランチ**: `phase2-copar-borrowing`（`4c39f5e` → `8afadc5` [04] → `e707e0e` [05/06/smoke] の上に本番結果を確定）
- **実行環境**: macOS (Mac mini, Apple Silicon) / Python `3.14.4` / `lingrex 1.4.2` / `lingpy 2.6.14` / `numpy 2.5.5` / `pandas 3.0.x` / `scipy`
- **実行条件**: `seed=42`, Track1 (`expert`) / Track2 (`autocog_runs10000_seed42.tsv:lexstat@0.65`), `minrefs ∈ {2, 3, 5}`, `env ∈ {none, prosodic}`, `--cv all --mask one`, `--tag main_seed42`, 原データ非改変

---

## 1. 事前検証（API 版確認・smoke 再現確認）

1. **API 版確認（`00_check_api_phase2.py`）**: Claude Code 環境の `results/phase2/api_check.md` と **差分ゼロ**。
2. **smoke 再現確認（`autocog_verify_runs100_seed42.tsv`, `tag=verify_smoke_seed42`）**:
   - `05_copar_patterns.py` の 4 出力（`config_summary.csv`, `track_comparison.csv`, `cv_summary.csv`, `top50_patterns_track1.csv`）: **すべてバイト単位で完全一致**。
   - `06_borrowing_candidates.py` の `borrowing_top100.csv`: **全 100 語形・全 5 特徴量・スコア・タグが完全一致**（同スコア `0.8539` の `61_fog (kiri)` 32 変種間の pandas ソートタイブレーク順のみ環境差あり）。

---

## 2. 前段診断（`04_quick_diagnostics.py`, commit `8afadc5`）要約

- **語長別エラー内訳（`lexstat@0.65`）**: 短語形（`min_len 1-2`）は不一致率 10.72% と高く **Type B（過小統合: 65.5%）** が支配的。長語形（`6+`）では不一致率は 6.27% に下がる一方、**Type A（過剰統合: 54.2%）** と **Type C（部分同源・複合語疑い: 18.4%）** が急増。
- **NJ 樹 vs Glottolog 参照樹（`japo1237`, 共通 56 タクサ, 参照 split 26）**: `expert` 59 変種 NJ 樹射影で共有 10/26（RF 59/79 = 0.7468）、56 変種再構築で 8/26（0.7975）、`lexstat@0.65` で 11/26（0.7215）。琉球諸語の主要 6 クレードは両手法とも 100% 再現され、不一致の主因は本土方言内の微細地域区分。
- **概念 5 分割 CV による閾値選択の楽観性（固定距離行列上）**: `lexstat` は全 5 fold で `0.65` が安定選択され OOF F1 = `0.9417`（楽観性バイアス `+0.0000`）、`sca` も `+0.0000`、`edit-dist` は `+0.0044`。

---

## 3. CoPaR 音韻対応パターン抽出・Dual-Track 比較（`05_copar_patterns.py`, `main_seed42`）

### 3.1 パターン抽出サマリー（`config_summary.csv`）

| Track | minrefs | 環境 | 使用同源セット | サイト数 | パターン数 | サイズ≥2 | サイズ≥2 サイト割合 | `high_gap` (>50%) 割合 |
| :--- | :---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `track1_expert` | 2 | none | 441 | 3,005 | 1,337 | 481 | 0.715 | 0.279 |
| `track2_auto` | 2 | none | 467 | 3,139 | 1,286 | 488 | 0.746 | 0.268 |
| `track1_expert` | 3 | none | 369 | 2,608 | 1,329 | 439 | 0.659 | 0.321 |
| `track2_auto` | 3 | none | 379 | 2,625 | 1,270 | 457 | 0.690 | 0.320 |
| `track1_expert` | 5 | none | 305 | 2,215 | 1,303 | 378 | 0.582 | 0.350 |
| `track2_auto` | 5 | none | 311 | 2,215 | 1,234 | 399 | 0.623 | 0.350 |
| `track1_expert` | 2 | prosodic | 441 | 3,005 | 1,515 | 509 | 0.665 | 0.279 |
| `track2_auto` | 2 | prosodic | 467 | 3,139 | 1,465 | 527 | 0.701 | 0.268 |
| **`track1_expert`** | **3** | **prosodic** | **369** | **2,608** | **1,489** | **449** | **0.601** | **0.321** |
| **`track2_auto`** | **3** | **prosodic** | **379** | **2,625** | **1,421** | **456** | **0.632** | **0.320** |
| `track1_expert` | 5 | prosodic | 305 | 2,215 | 1,427 | 349 | 0.513 | 0.350 |
| `track2_auto` | 5 | prosodic | 311 | 2,215 | 1,355 | 374 | 0.557 | 0.350 |

- **smoke 基準値との照合**:
  - Track1 (`m3 prosodic`): 2,608 サイト / 1,489 パターン → smoke 基準値と **完全一致**。
  - Track2 (`m3 prosodic`): 本番 `runs=10000` では 2,625 サイト / 1,421 パターン（smoke `runs=100` の 2,527 サイト / 1,511 パターンから、サイト数は Track1 の 2,608 に接近し、パターンはより凝縮、`high_gap` 率も 0.344 → 0.320 へ改善）。

### 3.2 Track1 vs Track2 比較（`track_comparison.csv`, 全体層 / `low_gap` 層）

| minrefs | 環境 | `jaccard_exact` (all) | `jaccard_corr` (all / `low_gap`) | `spearman_union` (all) | `spearman_common` (all / `low_gap`) | smoke `jaccard_corr` / `spearman_common` |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: |
| 2 | none | 0.167 | 0.666 / 0.634 | 0.658 | 0.841 / 0.840 | 0.651 / 0.817 |
| 3 | none | 0.170 | 0.662 / 0.626 | 0.680 | 0.859 / 0.857 | 0.653 / 0.840 |
| 5 | none | 0.178 | 0.692 / 0.662 | 0.722 | 0.883 / 0.883 | 0.658 / 0.857 |
| 2 | prosodic | 0.158 | 0.675 / 0.660 | 0.689 | 0.885 / 0.875 | 0.643 / 0.859 |
| **3** | **prosodic** | **0.168** | **0.679 / 0.657** | **0.705** | **0.887 / 0.878** | 0.653 / 0.870 |
| **5** | **prosodic** | **0.182** | **0.710 / 0.694** | **0.744** | **0.908 / 0.902** | 0.671 / 0.886 |

- 全 6 条件で smoke（`jaccard_exact` 0.135–0.147、`jaccard_corr` 0.643–0.671、`spearman_common` 0.817–0.886）を上回り、本番 `runs=10000` での自動同源語検出の精度向上が CoPaR 音韻対応の再現性向上へ直結した。

### 3.3 概念単位 5 分割 CV 未観測語形予測（`cv_summary.csv`, `--cv all --mask one`）

| Track | minrefs | 環境 | 隠した語形 | 被覆率 | `copar` 列正解率 | 同列多数決 | `hybrid` 完全一致 | `baseline` 完全一致 | `hybrid` NED | `baseline` NED |
| :--- | :---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `track1_expert` | 2 | none | 369 | 0.479 | 0.810 | 0.816 | 0.407 | 0.439 | 0.265 | 0.254 |
| `track2_auto` | 2 | none | 379 | 0.514 | 0.787 | 0.797 | 0.422 | 0.443 | 0.278 | 0.267 |
| `track1_expert` | 3 | none | 336 | 0.422 | 0.833 | 0.843 | 0.417 | 0.435 | 0.273 | 0.267 |
| `track2_auto` | 3 | none | 340 | 0.473 | 0.834 | 0.848 | 0.441 | 0.471 | 0.243 | 0.236 |
| `track1_expert` | 5 | none | 286 | 0.365 | 0.876 | 0.872 | 0.518 | 0.514 | 0.223 | 0.229 |
| `track2_auto` | 5 | none | 281 | 0.368 | 0.893 | 0.911 | 0.495 | 0.527 | 0.217 | 0.209 |
| `track1_expert` | 2 | prosodic | 369 | 0.359 | **0.832** | 0.819 | 0.436 | 0.439 | **0.249** | 0.254 |
| `track2_auto` | 2 | prosodic | 379 | 0.400 | 0.803 | 0.804 | 0.435 | 0.443 | **0.261** | 0.267 |
| **`track1_expert`** | **3** | **prosodic** | **336** | **0.318** | **0.861** | 0.856 | **0.438** | 0.435 | **0.264** | 0.267 |
| **`track2_auto`** | **3** | **prosodic** | **340** | **0.351** | **0.851** | 0.843 | **0.482** | 0.471 | **0.225** | 0.236 |
| `track1_expert` | 5 | prosodic | 286 | 0.268 | **0.893** | 0.865 | **0.525** | 0.514 | **0.215** | 0.229 |
| `track2_auto` | 5 | prosodic | 281 | 0.268 | **0.926** | 0.916 | 0.520 | 0.527 | **0.204** | 0.209 |

- **音韻環境（`prosodic`）の効果**: `none` 環境では被覆率は高いが列正解率で多数決を下回る条件が多いのに対し、`prosodic` 環境では `minrefs=3, 5` の全条件で `copar` が同列多数決を上回り（特に `track1 m5` で +2.84 pt、`track2 m3` では smoke の 0.818 vs 0.849 から本番 0.851 vs 0.843 へ逆転）、`hybrid` NED も `prosodic` 全 6 条件で `baseline` を改善した。

---

## 4. 借用候補ランキング（`06_borrowing_candidates.py`, 要文献確認リスト）

> **注意**: スコアは借用の断定ではなく、文献照合の優先順位付け（候補提示）である。継承・方言接触・転写差・同源判定の誤り・短語形バイアスでも高スコアになりうる。5 特徴量の生値は `f1_corr_irregularity`, `f2_cross_region_similarity`, `f3_own_region_rarity`, `f4_cogset_other_region_share`, `f5_expert_auto_disagreement` の個別列で保存済み。

- **算出規模**: 全 11,363 語形中 **11,356 語形** でスコア算出（特徴量 3 つ以上）、うち `f1` 算出は 4,031 語形（smoke 基準値と一致）。
- **上位 100 の参考タグ内訳（重複あり）**:
  - `auto_expert_disagreement`: **73**（smoke 88 から減少）
  - `no_strong_signal`: **18**
  - `irregular_correspondence`: **16**（smoke 27 から減少）
  - `ryukyu_form_close_to_mainland_set`: **9**（smoke 13）
  - `historical_variety`: **7**（smoke 7）
  - `mainland_form_close_to_ryukyu_set`: **2**（smoke 5）
- **上位候補の傾向**: `176_stickwood`（`MiddleJapanese bau`, 琉球諸地点 `boː`）、`178_dust`（`Hiroshima/Tarama gomi`）など文献照合価値の高い候補が上位に入る一方、`133_at` の `ɴ`（1 分節の短語形）や上代/中世語も上位に残るため、文献照合・語長考慮が必須。

---

## 5. 実行時間・容量影響

- **本番実行時間（合計 907 秒 ≒ 15 分 07 秒）**:
  - `05_copar_patterns.py --cv all --mask one --tag main_seed42`: **905 秒**（15 分 05 秒）
  - `06_borrowing_candidates.py`: **2 秒**
  - （参考）事前 verify（`02 runs=100` 再生成 + `05 --cv default` + `06`）: 7 分 50 秒
- **不要物削除・容量影響**:
  - verify 生成物（`results/phase2/verify_smoke_seed42/`, `results/phase2/api_check_macmini.md`, `results/phase1/verify_runs100_seed42/`, `data/derived/autocog_verify_runs100_seed42.tsv`, `data/derived/phase2/verify_smoke_seed42/`）を削除済み。
  - 最終成果物 `results/phase2/main_seed42/`: **224 KB**（GitHub 対象）、`results/phase2/` 合計 **464 KB**。
  - `data/derived/phase2/`（`.gitignore` 対象）: **11 MB**。
  - 空き容量（`/`）: 第2フェーズ再開前 `91,260,248 KB`（87.03 GiB）→ 終了後 `91,108,820 KB`（86.89 GiB）、差分約 **-148 MiB**（`scipy` 導入＋`data/derived/phase2` 11 MB 等、100 MB 超の単体新規データ配置なし、原データ非改変）。

---

## 6. Drive 進捗欄 貼り付け用文面

```text
[2026-12-12 Antigravity] 第2フェーズ 本番実行・成果物確定完了（phase2-copar-borrowing, seed=42）
- 04 前段診断（commit 8afadc5）: 語長別エラー（1–2分節は不一致10.72%・Type B 65.5%、6+分節はType A 54.2%・Type C 18.4%）、expert NJ vs Glottolog japo1237 RF 59/79=0.7468（琉球主要6クレード100%再現）、概念5分割CV閾値選択楽観性 lexstat +0.0000 / sca +0.0000 / edit-dist +0.0044
- 事前verify: API差分ゼロ、05の4CSV完全一致、06 borrowing_top100 は全100語形・特徴量・スコア完全一致（同点タイブレーク順のみ差）
- 05 本番（--cv all --mask one --tag main_seed42, 905秒）:
  - Track1 m3 prosodic: 2,608サイト / 1,489パターン（smokeと一致）、Track2（runs=10000 lexstat@0.65）: 2,625サイト / 1,421パターン
  - Track1–2 比較（全体層）: jaccard_exact 0.158–0.182、jaccard_corr 0.662–0.710、spearman_common 0.841–0.908（全6条件でsmoke超え）
  - 概念5分割CV: prosodic環境はm3/m5全条件でcopar列正解率が同列多数決を上回り（例: Track1 m5 0.893 vs 0.865、Track2 m3 0.851 vs 0.843）、hybrid NEDも全6条件でbaseline改善
- 06 本番（借用候補提示、断定なし、5特徴量生値個別列保存、2秒）: 11,356語形算出（f1: 4,031）。上位100タグ: auto_expert_disagreement 73、irregular_correspondence 16、ryukyu_form_close_to_mainland_set 9 等（短語形ɴや歴史変種の上位混入に注意）
- 容量影響: verify不要物削除済、results/phase2/main_seed42 224KB、data/derived/phase2 11MB、空き容量 87.03 GiB → 86.89 GiB（-148 MiB）、原データ非改変
```
