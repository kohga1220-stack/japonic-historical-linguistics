# 発見志向解析 S1（安価な探索）結果レポート ＆ Duet 引き継ぎメモ

- **作成日**: 2026-12-15（Antigravity、Mac mini ローカル実行）
- **対象データ**: `lexibank/leejaponic`（Dataset C 16 語形マスク版、59 変種・210 概念）のみ。**すべて探索的（exploratory）**。
- **封印遵守確認**: `data/sealed/nichiryuulex_osf_5yqf9/` は未開封・未解析・読み取り専用（`dr-xr-xr-x`）を維持、ライセンス未確定（`LICENSE_UNSPECIFIED_ACTION_REQUIRED`）の扱いも無変更。
- **再現スクリプト**: `scripts/11_s1_exploratory_analyses.py`, `scripts/11b_ppc_summary_stats.py`
- **成果物ディレクトリ**: `results/discovery_s1/`

---

## 1. Antigravity と Duet の分担

| 担当 | 役割・範囲 |
| :--- | :--- |
| **Antigravity（実行・実装・計算・再現性）** | S0/S1〜S4/S6 のスクリプト実装、Mac mini ローカル実行、Colab 実行ノートブック整備、数値・CSV/JSON 出力、GitHub/Drive 同期、NichiRyuuLex 封印管理 |
| **Duet（評価役：設計判断・独立再計算・Go/No-Go・v3 承認）** | 出力ファイルからの主張数値の独立再計算（V8）、S1 結果に基づく S2 設計確定（M0–M3 仕様・WOLD 未対応 31 概念の扱い・D 統計の速度差補正方針）、S2/S3 の Go/No-Go 判定、事前登録 v3 の照合・承認 |

---

## 2. S1 実行結果要約（S1 Go 条件：**達成**）

S1 の Go 条件「少なくとも一つの統計量が並べ替えの 95% 帰無を超える」を明確に達成（Q3 鹿児島距離回帰 `p_perm = 0.0000`, 0/1,000 回）。

### 2.1 S1-1 残存スクリーニング（`results/discovery_s1/s1_1_retention_screening.csv`）
- **Q1′ 八丈**: `E_X = 10`（率 `0.05263`, 本土 47 地点中 87.2 パーセンタイル）、**他本土地点にない琉球単独共有 `E_X_unique = 4`（100.0 パーセンタイル・47 地点中 1 位）**。
- **Q3 九州上位**: `Kagoshima` `E_X = 15`（`0.07732`, unique `1`）、`Miyazaki` `13`（`0.06806`, unique `2`）、`Oita` `11`、`Ehime` `11`。

### 2.2 S1-2 語彙版 D 統計（ABBA–BABA, 概念ブロック・ジャックナイフ, `results/discovery_s1/s1_2_lexical_d_statistics.csv`）
- `P1 = Kyoto`, `O = OldJapanese` の 35 組（九州 7 地点 × 琉球 5 地点）:
  - 最大 $Z$: **`Kagoshima–Yonaguni`**: `ABBA = 16, BABA = 2`, **`D = +0.7778`, `Z = +3.349`**（$Z \ge 3$ を満たす 1 組。WOLD 低借用概念でも `10 vs 2`）。
  - 次点: `Kagoshima–Okinawa`（`ABBA = 19, BABA = 6`, `D = +0.520`, `Z = +2.218`, 低借用 `11 vs 2`）、`Kagoshima–Ishigaki`（`D = +0.478`, `Z = +1.863`, 低借用 `10 vs 2`）。
- **V5 負の対照（東北 6 地点 × 琉球 5 地点 = 30 組）**: 29/30 組が $|Z| < 2$（最大 $|Z| = 2.063$）で概ね期待通り。
- **八丈**: `P1 = Kyoto` で最大 `Z = +2.187`。

### 2.3 S1-3 空間回帰・全地点中心並べ替え検定 1,000 回（`results/discovery_s1/s1_3_spatial_regression_summary.json`, `s1_3_q5_center_sweep.csv`）
- **Q3（`E_X_rate ~ log(dist_kyoto + 1) + log(dist_kagoshima + 1)`, 本土現代 46 地点）**: $R^2 = 0.3939$
  - **`log(dist_kagoshima)`**: $\beta = -0.00697$, **$t = -5.283$, $p_{\text{OLS}} < 10^{-5}$, $p_{\text{perm}} = 0.0000$**（鹿児島からの距離に応じて琉球共有が有意に減少）。
  - **`log(dist_kyoto)`**: $\beta = -0.00054$, $t = -0.469$, $p_{\text{OLS}} = 0.641$, $p_{\text{perm}} = 0.719$（京都からの周辺性効果は検出されず）。
  - → 探索段階では **H3a（京都周辺残存のみ）より H3b/H3c（九州南部との近接・共有）を強く支持**。ただし `Kagoshima–Yonaguni` の低借用概念偏り（10 vs 2）は H3b（継承）と H3c（接触）の切り分けが S2/S4（`contacTrees`・シミュレーション S3）での主眼となる。
- **Q5（方言周圏論: 上代語残存率 ~ `log(dist_center + 1)`, 46 地点総当たり）**:
  - **京都中心**: $r = -0.2149$（46 地点中 **35 位**, 上位 `76.1%`, $p_{\text{perm}} = 0.908$）。基礎語彙の上代語残存率は京都に近いほど高く（負相関）、単純な「京都から遠いほど古い基礎語が残る」周圏勾配は基礎語彙では支持されない（探索的所見）。

### 2.4 S1-4 V2 事後予測チェック（PPC）観測ベースライン（`results/discovery_s1/s1_4_ppc_observed_baselines.json`）

| データ版 | 列数 | 概念数 | 単独集合総数 (琉球 / 本土46 / 八丈 / 歴史) | 古典語のみ共有列 | `OJ–Kyoto` 距離 | `MJ–Tokyo` 距離 | 本土46 Delta | 琉球10 Delta |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`C`** | 677 | 210 | 236 (143 / 70 / 9 / 14) | 10 | 0.3348 | 0.1250 | 0.3854 | 0.1929 |
| **`C−12`** | 663 | 198 | 229 (143 / 70 / 9 / 7) | 3 | 0.3348 | 0.1250 | 0.3854 | 0.1929 |
| **`C−12−10`** | 660 | 198 | 229 (143 / 70 / 9 / 7) | 0 | 0.3319 | 0.1165 | 0.3854 | 0.1929 |

---

## 3. Duet 側へ引き継ぐ確認・設計判断事項

1. **S1 数値の独立再計算（V8）**: `results/discovery_s1/` の各 CSV/JSON から Q1′・Q3・Q5 の主要数値（特に `Kagoshima–Yonaguni Z=3.349`、Q3 回帰 `t=-5.283 / p_perm=0.0000`、Q5 京都順位 `35/46`）を再計算・照合してください。
2. **S2 着手前の設計確定**:
   - **M1（文体パラメータ）の BEAST2 実装形式**: 古典語 2 末端枝（`OldJapanese`, `MiddleJapanese`）の喪失率倍率を `LocalClock` / `RandomLocalClock` / 固定ブランチ倍率のどれで組むか、および SA（`SA` パッケージ）＋`Babel`（`SDollo`）の互換性チェック（R2 のフォールバック二値 CTMC 併用条件）。
   - **WOLD 未対応 31 概念の扱い**: V6・Q3 の低/高借用層別において、WOLD 未対応 31 概念を除外するか・中立扱いとするか。
   - **Q5 の扱い**: 基礎語彙で京都中心が負相関（35/46 位）となったため、Q5 を現行のまま S4 まで残すか・探索的棄却として記録して計算資源を Q1/Q1′/Q2/Q3 に集中するか。
3. **継続中の未解決事項（Kohga 側確認）**:
   - **U1**: Colab 上の旧 v2.3 `seed 103–104`・感度 6 本の停止確認。
   - **U3**: 封印済み NichiRyuuLex（OSF `5yqf9`）のライセンス未明記への対応方針（著者照会 vs 確認なし運用 V7）。
