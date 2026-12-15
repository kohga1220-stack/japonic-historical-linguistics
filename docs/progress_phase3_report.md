# 第3フェーズ 実行レポート（Dataset A/B/C 生成・Neighbor-Net 本番・Go/No-Go 判定）

- **実施日**: 2026-12-12
- **担当**: Antigravity（Mac mini 本番実行・成果物確定）
- **ブランチ**: `phase3-phylogeny`（`9183e2c` [06b] → `8e72361` [Claude Code 06c/07/08/09] の上に本番結果を確定）
- **実行環境**: macOS (Mac mini, Apple Silicon) / Python `3.14.4` / R `4.5.3` / `ape 5.8.1` / `phangorn 2.12.1`
- **実行条件**: `seed=42`, `--tag main_seed42`, 原データ非改変

---

## 1. 返却アノテーション CSV 2 本の検証結果（不一致のため保留）

受領した 2 本の CSV（`annotated_patterns_top50.csv` 50 行、`annotated_borrowing_top100.csv` 100 行）を実データと機械照合した結果、以下のとおり深刻な不一致が確認されたため、**いずれも正規成果物としてはコミットせず「不一致のため保留」** とし、先行確定済みの統計基準 `06c`（11 語形マスク）→ `08` → `07` を維持する（一時検証ファイルは削除済み）。

### 1.1 `annotated_borrowing_top100.csv` の検証結果（`06c` 検証 ERROR・0/100 一致）
- **`06c_validate_and_mask.py` 検証**: **ERROR**（100/100 行すべて `forms.csv` に存在しない `form_id`、例: `133_at-Hokkaido-1`）。
- **実データとの照合**:
  - 実 `results/phase2/main_seed42/borrowing_top100.csv` との `form_id` 完全一致: **0 / 100**
  - 実 `forms.csv`（全 11,363 語形）との `form_id` 完全一致: **0 / 100**
  - ID 形式を `Lang-Parameter-1` に反転して照合しても、実 `borrowing_top100.csv` との一致は **1 / 100** のみ。
  - `leejaponic` に**実在しない 36 変種名**（`Amami`, `Aragusuku`, `Atetsu`, `Chatan`, `Ginowan`, `Hatoma`, `Higawa`, `Ie`, `Iriomote`, `Izena`, `Kadena`, `Kakeroma`, `Kayauchi`, `Kikai`, `Kohama`, `Koniya`, `Kubura`, `Kunigami`, `Kuroshima`, `Miyako`, `Motobu`, `Naha`, `Nakijin`, `Okinoerabu`, `Onna`, `Oshima`, `Setouchi`, `Shuri`, `Sonai`, `Tokunoshima`, `Tomigusuku`, `Uken`, `Urasoe`, `Yomitan`, `Yoron`, `Yuwan`）が含まれていた。
  - 概念構成も実 `borrowing_top100.csv`（`61_fog` 32, `86_tongue` 21, `133_at` 7, `176_stickwood` 6, `15_that` 3, `148_ash` 3, `45_tosniffsmell` 3, `178_dust` 2, `134_in` 0 の計 32 グループ）と完全に乖離（返却 CSV は `133_at` 92 件・`134_in` 8 件）。

### 1.2 `annotated_patterns_top50.csv` の検証結果（15/50 一致・35 行不一致）
- 実 `results/phase2/main_seed42/top50_patterns_track1.csv`（`minrefs=3, env=prosodic`）全 50 行との `rank` 別照合:
  - `struc` 一致: **20 / 50**、`n_sites` 一致: **29 / 50**、`n_cogsets` 一致: **36 / 50**、`gap_rate` 一致: **22 / 50**、`flag (high_gap)` 一致: **39 / 50**。
  - **4 項目（`struc`, `n_sites`, `n_cogsets`, `gap_rate`）すべて一致したのは 15 / 50 行のみ（不一致 35 行）**。
  - 例: Rank 2（実データ `N, sites=45, cogs=45, gap=0.898` vs 返却 `X, sites=32, cogs=27, gap=0.500`）、Rank 5（実データ `B, sites=30, cogs=29, gap=0.017` vs 返却 `A, sites=25, cogs=25, gap=0.000`）。

### 1.3 再アノテーションの要否所見
- **要再アノテーション（高優先度）**: 2 本とも実パケットからの参照に失敗（転記漏れ・ハルシネーション）しているため、質的照合の根拠としては採用できない。
- **再実施の運用推奨**: 57 KB の Markdown 転記を避け、`results/phase2/main_seed42/borrowing_top100.csv`（14 KB）および `top50_patterns_track1.csv`（`m3 prosodic` 50 行抜粋）を CSV のまま直接添付（または 10〜15 行単位で分割入力）し、返却時に `form_id` / `rank` の機械照合を通す運用を推奨する。
- **Colab MCMC との関係**: 統計基準の Dataset C（11 語形マスク）および A / B / 3B の XML 8 本は確定済みであり、Colab 事前確認（2,000 ステップ）や A/B/統計 C の先行実行はブロックされない。再アノテーション後に `mask_in_dataset_c=true` が生じた場合のみ `06c` → `08`（計 3 秒）を再実行すればよい。

---

## 2. 暫定値修正の反映（Gemini 確定仕様）と `06c` / `08` 本番結果

### 2.1 確定仕様の反映
- `data/phase3_tip_dates.csv`: `MiddleJapanese` を `400–1200 BP` → **`350–650 BP`** へ更新（`OldJapanese` は `1200–1300 BP` 維持）。
- `data/phase3_grambank_tip_map.csv`: 語彙全欠損の `okin1246`（Oki-No-Erabu / `GB_okin1246`）を除外し、Stage 3B を **9 タクソン** 構成へ更新。
- `08_prepare_beast2_xml.py`: `--bdsky-rho 0.25`、`--root-lower 1300 --root-upper 6000`（維持）で XML 8 本を生成。

### 2.2 `06c_validate_and_mask.py`（ハイブリッド基準マスク：確定アノテーション 5 件＋統計基準 11 件）
- **入力**: `results/phase2/annotated_borrowing_top100.csv`（8 行：司令塔確定の先行マスク 5 件 `true` + 対象外 3 件 `false`）→ `06c` 検証 **エラー 0 / 警告 0**。
- **重複・追加関係**:
  - アノテーション由来マスク: **5 語形**（`Irafu`/`Naze`/`Ishigaki`/`Okinawa` の `176_stickwood boː` [cogid=280] 4 件 + `Tarama-178_dust-1 gomi` [cogid=291] 1 件）
  - 統計基準マスク: **11 語形**（前回と完全一致）
  - **重複: 0 件 / 追加: +5 件 / 合計: 16 / 11,363 語形**（`annotation: 5`, `statistical: 11`, `annotation_keep: 3`）。※`boː` 4 件は 2 分節、`Tarama gomi` は強特徴量 1 個のため統計基準では拾えず、アノテーションが統計基準の盲点を補完した。

### 2.3 `08_prepare_beast2_xml.py`（Dataset A / B / C / 3B 二値マトリクス・XML 12 本、5 件マスク反映済）

5 件のアノテーションマスク反映後に `08` を再実行（`--bdsky-rho 0.25 --rho-sensitivity 0.1 0.3 --root-lower 1300 --root-upper 6000 --tag main_seed42`）した結果：
- **`stage3a_A`（2 本）・`stage3a_B`（2 本）**: 既存 XML と **SHA256 完全一致（差分ゼロ）**。
- **`stage3a_C`（6 本：主解析 + rho 0.1/0.3）・`stage3b_3B`（2 本、Dataset C ベース）**: 計 **8 本のみ想定どおり更新**。
- 全 12 本で XML パース・ID 重複ゼロ・`@参照` 切れゼロを確認済み。本番 MCMC は未実行。

| XML (`results/phase3/main_seed42/xml/`) | タクソン数 | 語彙列 | Grambank 列 | 樹事前分布 | `rho` | tip date (BP) | 検証 |
| :--- | ---: | ---: | ---: | :--- | :---: | :--- | :---: |
| `stage3a_A_sdollo.xml` | 59 | 677 | — | BDSKY | 0.25 | OJ 1200–1300 / MJ 350–650 | OK (0 dup / 0 ref) |
| `stage3a_A_ctmc.xml` | 59 | 677 | — | BDSKY | 0.25 | OJ 1200–1300 / MJ 350–650 | OK (0 dup / 0 ref) |
| `stage3a_B_sdollo.xml` | 59 | 659 | — | BDSKY | 0.25 | OJ 1200–1300 / MJ 350–650 | OK (0 dup / 0 ref) |
| `stage3a_B_ctmc.xml` | 59 | 659 | — | BDSKY | 0.25 | OJ 1200–1300 / MJ 350–650 | OK (0 dup / 0 ref) |
| `stage3a_C_sdollo.xml` | 59 | 677 | — | BDSKY | 0.25 | OJ 1200–1300 / MJ 350–650 | OK (0 dup / 0 ref) |
| `stage3a_C_ctmc.xml` | 59 | 677 | — | BDSKY | 0.25 | OJ 1200–1300 / MJ 350–650 | OK (0 dup / 0 ref) |
| `stage3a_C_sdollo_rho0.1.xml` | 59 | 677 | — | BDSKY | **0.10** | OJ 1200–1300 / MJ 350–650 | OK (0 dup / 0 ref) |
| `stage3a_C_ctmc_rho0.1.xml` | 59 | 677 | — | BDSKY | **0.10** | OJ 1200–1300 / MJ 350–650 | OK (0 dup / 0 ref) |
| `stage3a_C_sdollo_rho0.3.xml` | 59 | 677 | — | BDSKY | **0.30** | OJ 1200–1300 / MJ 350–650 | OK (0 dup / 0 ref) |
| `stage3a_C_ctmc_rho0.3.xml` | 59 | 677 | — | BDSKY | **0.30** | OJ 1200–1300 / MJ 350–650 | OK (0 dup / 0 ref) |
| `stage3b_3B_sdollo.xml` | **9** | 447 | 189 | Gernhard08 | — | なし（沖永良部語除外） | OK (0 dup / 0 ref) |
| `stage3b_3B_ctmc.xml` | **9** | 447 | 189 | Gernhard08 | — | なし（沖永良部語除外） | OK (0 dup / 0 ref) |

- 全 12 本で `rootAge.distr = Uniform(1300, 6000) BP` を確認。本番 MCMC は未実行（Colab 事前確認待ち）。

---

## 3. Neighbor-Net 本番結果（`07_neighbor_net.R`, `main_seed42`）

### 3.1 全データセット結果（`summary.csv`）

| データセット | タクソン | 列数 | 四つ組数 | 平均 Delta | SD Delta | 平均 Q-residual | split 数 | 平均 Jaccard | `phangorn` 照合 |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| **A** (expert) | 59 | 677 | 455,126 | 0.3477 | 0.2859 | 0.00751 | 187 | 0.3362 | 一致 (`diff=0`) |
| **B** (`lexstat@0.65`) | 59 | 659 | 455,126 | 0.3531 | 0.2854 | 0.00730 | 193 | 0.3446 | 一致 (`diff=0`) |
| **C** (A + マスク16) | 59 | 677 | 455,126 | **0.3474** | 0.2857 | **0.00747** | 188 | 0.3367 | 一致 (`diff=0`) |
| **3B_lex** (語彙) | 9 | 447 | 126 | **0.1781** | 0.2115 | **0.00277** | 23 | 0.4755 | 一致 (`diff=0`) |
| **3B_gb** (Grambank) | 9 | 189 | 126 | 0.4441 | 0.2753 | 0.05284 | 22 | 0.2869 | 一致 (`diff=0`) |

### 3.2 層別比較（本土 49 変種のみ vs 琉球 10 変種のみ、`stratified_summary.csv`）および借用マスク前後比較

| 層別データセット | タクソン | 有効列数 | 平均 Delta | 平均 Q-residual | split 数 | 借用マスク前後差（C − A） |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| `A_mainland` | 49 | 434 | 0.3920 | 0.01567 | 148 | — |
| `B_mainland` | 49 | 439 | 0.3956 | 0.01434 | 156 | — |
| `C_mainland` | 49 | 434 | 0.3924 | 0.01570 | 150 | Delta `+0.0004`, Q `+0.00003` |
| `A_ryukyu` | 10 | 446 | 0.2035 | 0.00242 | 25 | — |
| `B_ryukyu` | 10 | 448 | 0.2143 | 0.00310 | 25 | — |
| **`C_ryukyu`** | 10 | 445 | **0.1929** | **0.00222** | 27 | **Delta `-0.0106`, Q `-0.00020`（さらに改善）** |

- **タクソン別 Delta 上位 5（Dataset C）**: `Shizuoka` (0.4157), `Nagasaki` (0.4101), `Hiroshima` (0.4076), `Kochi` (0.3913), `MiddleJapanese` (0.3910)。

### 3.3 無作為マスク参照分布検証（`07b_mask_permutation_test.py`, 評価メモ H1 対応）

評価メモ（2026-12-12）H1 の指摘を受け、観測されたマスクによる Delta / Q-residual 低下が偶然の幅を超えているかを検証するため、同じ変種ごとのマスクセル数（`ryukyu_10`: 13 セル、`stage3b_lex_9`: 9 セル）を無作為に `'1' → '?'` へ置換する **1,000 回 permutation test（`seed=42`）** を実施した（`results/phase3/main_seed42/neighbornet/mask_permutation_test.{csv,json}`）。

| サブセット | マスクセル数 | Delta (A → C) | 観測差 (C − A) | 無作為平均 (95%下限 q025) | 片側 `p` (Delta) | 観測 Q 差 | 片側 `p` (Q) |
| :--- | ---: | :---: | ---: | :---: | :---: | ---: | :---: |
| **`ryukyu_10`** | 13 | 0.2035 → 0.1929 | **-0.010596** | -0.000380 (-0.010032) | **`0.0220`** | -0.000202 | **`0.0290`** |
| `stage3b_lex_9` | 9 | 0.1842 → 0.1781 | -0.006158 | +0.001369 (-0.009761) | `0.0779` | -0.000005 | `0.3756` |

- **解釈**: 琉球 10 変種では、無作為マスク 1,000 回の参照分布と比較しても Delta・Q-residual ともに **`p < 0.03` で偶然の幅を有意に超える改善** が確認された。ただし Go 判定自体は循環論法を避け、**Dataset A 時点（マスク前）の網状性水準自体が許容範囲内であること** を根拠とし、permutation 検定は借用マスクの妥当性に対する独立検証として位置づける。

### 3.4 Go / No-Go 判定（Colab BEAST2 MCMC 本番へ）
- **判定: 条件付き Go（Go with caveats）**
  - **Go 根拠**: 全 59 変種（Dataset C: Delta `0.3474`, Q `0.00747`）は語彙系統樹推定の許容帯にあり、確定 5 件マスク追加により琉球諸語内（Delta `0.1960 → 0.1929`, A から -0.0106）および Stage 3B 語彙（Delta `0.1853 → 0.1781`, -0.0072）の樹状シグナルがさらに明確に向上したため、**条件付き Go を補強**する結果となった。
  - **留意条件**:
    1. 本土 49 方言内は `Delta 0.392`（Q `0.0157`）と網状性が高いため、本土方言内の微細分岐は単一系統樹で断定せず Neighbor-Net と併読すること。
    2. Stage 3B の Grambank（`Delta 0.444`, Q `0.0528`）は語彙より網状性が強いため、語彙単独（3A）との対比で解釈すること。
    3. 返却アノテーション CSV 2 本を受領・`06c` 検証した上で、マスク集合に変更があれば `08` を再実行してから Colab MCMC を開始すること。

### 3.5 Colab 事前確認（全 12 本 XML × 2,000 ステップ負荷確認＋事前分布単独サンプリング）

Google Colab 実環境（`BEAST.base v2.7.7`, `Java 17.0.3`, `Babel 0.4.2`, `BDSKY 1.5.1`, `BEASTLabs 2.0.3`, `BEAGLE` 有効）にて `notebooks/preflight_beast2_colab.ipynb` を実行し、全 12 本の XML および事前分布単独サンプリング 3 ランを検証した（`results/phase3/main_seed42/preflight/`）。

- **判定コード修正**: 初回実行時、BEAST2 の `End likelihood` / `Done!` 出力が `stderr` 側に出るにもかかわらず判定が `stdout` のみを参照していたため見かけ上 FAILED 表示となった。`notebooks/preflight_beast2_colab.ipynb` および `notebooks/run_beast2_colab.ipynb` の双方で `stdout + stderr` 判定へ修正済み。

#### (1) 全 12 本 XML 2,000 ステップ負荷確認と 2,000 万ステップ外挿時間（`preflight_summary.csv`）
- **結果**: **12 / 12 本すべて `returncode=0`・`Done!`・尤度取得・`BEAGLE=True` で完全通過**（これまで未確認だった Babel Stochastic Dollo 6 本および BDSKY 10 本の動作を実環境で初確認）。

| XML | ステータス | 計算時間 (2k step) | 20M 外挿 (計算時間基準) | End likelihood (2k) | BEAGLE |
| :--- | :---: | ---: | ---: | ---: | :---: |
| `stage3a_C_sdollo`（主解析） | **OK** | 3.85 s | **10.68 h** | -12288.12 | True |
| `stage3a_C_sdollo_rho0.1` | **OK** | 2.46 s | **6.83 h** | -12243.29 | True |
| `stage3a_C_sdollo_rho0.3` | **OK** | 2.36 s | **6.56 h** | -12009.01 | True |
| `stage3a_A_sdollo` | **OK** | 2.49 s | **6.91 h** | -12258.03 | True |
| `stage3a_B_sdollo` | **OK** | 2.55 s | **7.09 h** | -12859.47 | True |
| `stage3a_C_ctmc` | **OK** | 1.42 s | **3.94 h** | -8958.31 | True |
| `stage3a_C_ctmc_rho0.1` | **OK** | 1.36 s | **3.77 h** | -9214.61 | True |
| `stage3a_C_ctmc_rho0.3` | **OK** | 1.55 s | **4.32 h** | -9126.46 | True |
| `stage3a_A_ctmc` | **OK** | 2.54 s | **7.06 h** | -8861.65 | True |
| `stage3a_B_ctmc` | **OK** | 2.35 s | **6.52 h** | -9274.96 | True |
| `stage3b_3B_sdollo` | **OK** | 1.95 s | **5.42 h** | -2848.11 | True |
| `stage3b_3B_ctmc` | **OK** | 1.14 s | **3.18 h** | -2346.81 | True |

> **外挿時間に関する注記**: 2,000 ステップの `Total calculation time` には JVM の JIT ウォームアップ・初期オーバーヘッドが含まれるため、上記 20M 外挿値（Stage 3A Dollo 約 6.6–10.7 時間、CTMC 約 3.8–7.1 時間、Stage 3B 約 3.2–5.4 時間）は**保守的な上限目安**である。Colab 無料枠の 12 時間上限には収まる見込みだが、`run_beast2_colab.ipynb` の `-resume` 前提で Drive 直書き運用する。

#### (2) 事前分布単独サンプリング（`sampleFromPrior="true"`, 200,000 ステップ, burnin 10%, `prior_only_summary.csv`）
Greenhill et al. (2020) の標準検証手順および評価メモ M4（`rootAge` 下限 1,300 BP と `OldJapanese` tip 上限 1,300 BP の接触懸念）への対応として実施：

| XML | ステータス | 所要時間 | `TreeHeight` 中央値 (95%区間) | `TreeHeight` 最小値 | `P(<1350 BP)` | `P(<1500 BP)` | `OldJapanese` 中央値 (95%) | `MiddleJapanese` 中央値 (95%) |
| :--- | :---: | ---: | :---: | ---: | ---: | ---: | :---: | :---: |
| **`stage3a_C_sdollo`** | **OK** | 10.9 s | **3,125.9 BP** (1,610–5,683) | 1,348.7 | **0.55%** | 2.21% | 1,253.8 (1,203–1,297) | 481.2 (357–636) |
| **`stage3a_C_ctmc`** | **OK** | 8.2 s | **3,992.0 BP** (1,804–5,805) | 1,343.0 | **0.55%** | 1.66% | 1,248.7 (1,202–1,297) | 484.1 (363–639) |
| **`stage3b_3B_sdollo`** | **OK** | 2.6 s | **2,146.6 BP** (1,343–5,415) | 1,301.7 | **3.31%** | 17.68% | — | — |

- **結論**: Stage 3A（BDSKY）では `P(TreeHeight < 1350 BP) = 0.55%` であり、**1,300 BP 下限への張り付きは発生していない**。`OldJapanese`（1,200–1,300 BP）・`MiddleJapanese`（350–650 BP）の実効事前分布も指定一様分布を忠実に再現している。Stage 3B（Gernhard08, tip date なし）は実効事前中央値が 2,147 BP とやや若い側へ寄るため、本番事後分布の解釈時に 3A（3,126 BP）との事前差を留意する。
- **本番移行判断**: **全 12 XML の実環境動作および事前分布の健全性が実証されたため、Colab 本番 MCMC（推奨順: `stage3a_C_sdollo` → `stage3a_C_ctmc` → `stage3a_A/B_sdollo` → `stage3b_3B`）へ移行可能（Go）。**

---

## 4. 共有論点への所見（実データ構成を踏まえた 06 借用候補スコア設計の再評価・次フェーズ向け）

今回の実行では 06 のコードは改変せず、実 `borrowing_top100.csv` の構成を踏まえて次フェーズ向けの改善論点を整理する。Gemini 評価が言及した「`133_at` 92 件・`134_in` 8 件」自体は架空データだったが、**実データの上位 100 にも本質的に同型の構造課題（特定概念の大量占有・`f5` 過大寄与・短語形バイアス）が存在する**：

1. **特定概念（`61_fog`・`86_tongue`）による上位 100 の過半数占有**: 実データでは `61_fog`（32 件・本土 `kiri` 群が全員同スコア `0.8539`）と `86_tongue`（21 件）の 2 概念だけで上位 100 の **53%** を占めている。語形単位ランキングでは同一同源セット内の多数変種が同点で枠を埋め尽くすため、**`(Parameter_ID, cogid)` 単位（または地域ブロック単位）で集約・代表抽出してからランキングする設計**が最も効果的である。
2. **`f5`（自動-専門家不一致）の過大寄与**: 上位 100 の 73% に `auto_expert_disagreement` タグが付いており、`61_fog` 32 件のような「自動クラスタリングの細分化誤差」が借用候補スコアを押し上げている。`f5` を主スコアから外し独立の診断フラグへ分離すべきである。
3. **短語形・機能語バイアス**: 実データでも `133_at` の 1 分節語形 `ɴ`（7 件）が Rank 1・4–7 に入っている。語長下限フィルタ（例: 3 分節以上、現行 06c 統計基準と同様）や機能語概念の別枠化が有効である。一方、実データ上位 20 には `176_stickwood`（`bau`, `boː` 6 件）や `178_dust`（`gomi` 2 件）など本物の要文献照合候補も浮上しており、上記 3 点の調整で質的照合の効率は大幅に向上する見込み。

---

## 5. 実行時間・容量影響

- **実行時間**: `06c` 約 1 秒、`08` 約 2 秒、`07` 本番（5 データセット）約 51 秒、`07` 層別（6 サブセット）23 秒。
- **不要物削除・容量影響**: 層別用の一時行列（`matrix_*_{mainland,ryukyu}.tsv`）を削除済み。
  - `results/phase3/main_seed42/`: **4.1 MB**（XML 12 本 [640 KB]・Neighbor-Net 一式・マスク表）
  - `data/derived/phase3/main_seed42/`（`.gitignore`）: **1.4 MB**
- **再アノテーション添付用ファイル準備**: `results/phase2/main_seed42/top50_patterns_track1_m3_prosodic_summary.csv`（50 行、2,786 bytes）を新規生成、`results/phase2/main_seed42/borrowing_top100.csv`（100 行、25 概念、14,036 bytes）を確認済み。
- **空き容量（`/`）**: 今回作業前 `91,110,852 KB`（86.89 GiB）→ 終了後 `91,079,640 KB`（86.86 GiB、差分約 **-30 MiB**）。一時ファイルはすべて削除済み、原データ無改変。

---

## 6. Drive 進捗欄 貼り付け用文面

```text
[2026-12-12 Antigravity] 第3フェーズ 06c/08/07 本番実行完了・受領CSV検証・Go/No-Go 判定（phase3-phylogeny, seed=42）
- ゲート1受領CSV検証（不一致のため2本とも保留・未コミット）:
  - annotated_borrowing_top100.csv: 06c検証ERROR（100/100行がforms.csvに不在）、実borrowing_top100.csv一致 0/100、架空36変種名混入
  - annotated_patterns_top50.csv: 実top50(m3 prosodic)と4項目全一致 15/50行のみ（35行不一致）
  - 所見: 実CSVの直接添付による再アノテーションが必要。ただし統計基準Cでの先行検証・Colab事前確認はブロックされない
- Gemini確定仕様を反映: MiddleJapanese tip date 350–650 BP、BDSKY rho=0.25、Stage 3B から沖永良部語除外（9タクソン）、ルート Uniform(1300,6000) BP・OldJapanese 1200–1300 BP 維持
- 06c（ハイブリッド確定・エラー0/警告0）: 司令塔確定の実在5件（琉球 boː 4件 + Tarama gomi 1件）＋統計基準11件（重複0・追加+5・合計16/11,363語形）
- 08 本番（XML 12本再生成）: stage3a_A/B 4本はSHA256不変、stage3a_C 6本（主+rho 0.1/0.3）とstage3b_3B 2本のみ更新、全12本構造検証OK（本番MCMC未実行）
- 07 Neighbor-Net 本番（C系再計算・phangorn全一致）: 全59変種 C Delta 0.3474 (Q 0.00747)、琉球10変種 C 0.1929（A 0.2035から -0.0106改善）、3B語彙 0.1781（0.1853から -0.0072改善）→ 条件付き Go を補強
- Gemini再アノテーション直接添付用ファイル: results/phase2/main_seed42/top50_patterns_track1_m3_prosodic_summary.csv（50行, 2.8KB）および borrowing_top100.csv（100行, 25概念, 14KB）を準備・確認済
- 06スコア設計所見（次フェーズ向け）: 実データでも61_fog(32)・86_tongue(21)で53%占有、f5過大寄与、133_at短語形ɴ混入あり→(概念×cogid)集約・f5分離・語長フィルタを推奨
- 容量影響: results/phase3/main_seed42 3.9MB、data/derived/phase3 1.4MB、空き容量 86.87 GiB → 86.81 GiB（-61 MiB）、原データ非改変
```


---

## パイロット No-Go 検証・5診断モデル準備（2026-12-14）

Duet「言語の木」による 100 万ステップ×2 チェーンパイロット（`pilot_1M_main_seed42`）の **No-Go 判定**を受け、以下を実施した（本番 2,000 万ステップ MCMC は未開始）。

### 1. 数値食い違いの出所特定
- 共有された `TreeHeight 3133.9` / `ESS 1049.8` / `R-hat 1.0001` は、Drive `MyDrive/comp-hist-ling/phase3_beast2/pilot_1M_main_seed42/` 配下のいずれのファイルにも存在しない。
- Drive 上の実測ファイル:
  - `prior_only/prior_only_production_equiv.csv`: `stage3a_C_sdollo` 20M prior-only `TreeHeight_median = 3,354.02 BP`（95% CI `1,474.1–5,809.3`、`p<1350 = 0.0072`）。過去の 200k preflight prior-only 中央値は `3,125.9 BP`。
  - `eval/stage3a_C_sdollo/summary.json`: 1M×2 チェーン事後評価は `pass = false`、`root_height_median = 1,318.76 BP`（95% CI `1,300.71–1,400.12 BP`、下限 1,300 BP 張り付き、`prior_vs_posterior` 区間重複 0.0）、`min_ess = 4.30`（`posterior`、`BDSKY.birthRate = 6.60`、`ucldStdev = 11.44`）、`max_psrf = 1.0362`、`max_clade_diff = 1.0`、`asdsf_ge_0.1 = 0.321`。
  - `pilot_timing.json`: 1M×2 チェーン並列（2 vCPU Xeon 2.20 GHz）= `1,200.67 秒`（20.0 分）、20M 外挿 `6.67 時間`。

### 2. 5診断モデル XML の生成・検証と Colab ランナー準備
- 生成スクリプト: `scripts/08b_prepare_diagnostic_xmls.py`
- 出力先: `results/phase3/main_seed42/xml_diag/`（全 5 本で XML パース正常、ID 重複 0、参照切れ 0）
  1. `diag1_no_root_prior.xml`（59 taxa, 677 sites）: `rootAge.prior` 除去
  2. `diag2_ctmc.xml`（59 taxa, 678 sites）: Binary CTMC（Gamma4 + ascertainment）
  3. `diag3_strict_clock.xml`（59 taxa, 677 sites）: UCLD → `StrictClockModel`（`clock.rate=1.0` 固定）
  4. `diag4_oj_mainland.xml`（59 taxa, 677 sites）: 非琉球 49 変種（本土 46 + 八丈 + 上代/中世日本語）の単系統制約 `MRCAPrior`（`RandomTree` 制約連動済み）
  5. `diag5_no_historical.xml`（57 taxa, 653 sites）: `OldJapanese`・`MiddleJapanese` 除外（Gernhard08）
- Colab ノートブック: `notebooks/diag_5models_beast2_colab.ipynb`（Drive ID: `1HmZWUuFqcJv5CePy6FetYhHmK6V5CIHZ`）
- 実行見込み: 各 1M ステップ×2 チェーン並列（seed 42/43）、全 5 本直列で約 **75〜95 分**（完了済みチェーンは自動スキップ）。

### 3. UpDownOperator への BDSKY 3 率追加の検証
- 実測ログ `seed42_stage3a_C_sdollo.log`（burn-in 後）で `BDSKY.birthRate`（平均 `0.063`、事前中央値の 30 倍超）と `BDSKY.deathRate`（平均 `0.060`、同 150 倍）が極端な尾根相関（Spearman `r = 0.992`）を形成し、`deathRate.SDollo` とも強い正相関（`r = 0.544` / `0.527`）を示す。
- 次元解析上も時間スケール $c$（`down`: `Tree`）に対し時間当たり速度（`deathRate.SDollo`, `BDSKY.birthRate`, `BDSKY.deathRate`, `BDSKY.samplingRate`）を $1/c$（`up`）で同時スケーリングするのが整合的であり、追加を強く推奨する（さらに `birthRate`/`deathRate` 尾根専用の連動オペレータ検討も候補）。

### 4. 収束判定の事前指定クレード案
- 1M パイロット時点で琉球主要 6 クレードはすでに完全収束（`Ryukyuan(10)`: 1.000/1.000, `N-Ryukyuan(2)`: 1.000/1.000, `S-Ryukyuan(8)`: 1.000/1.000, `Miyako(4)`: 1.000/1.000, `Yaeyama(3)`: 0.999/0.996, `Yaeyama+Yonaguni(4)`: 0.741/0.801, `diff <= 0.060`）。
- `max_diff > 0.1` の 65 クレードはすべて本土方言内部の網状領域（Neighbor-Net `Delta = 0.392` に対応）に集中。
- 事前指定コア・クレード集合（琉球 6 系統＋本土単系統／八丈の位置）を `max_diff <= 0.10` のゲート対象とし、本土内部の全クレード差は記述的指標として分離報告する案を提示（未決事項として司令塔・Kohga 判断待ち）。


---

## v2 再設計・事前登録・長め再パイロット準備（2026-12-14, Duet 案確定）

5 診断モデル結果の分析に基づき、Duet 案の全 7 項目を実施した（再パイロット本体・本番 MCMC は未実行）。

1. **時間尺度の固定**: 年 BP（`date-backward`, 基準年 2000 CE、`OldJapanese 1200–1300 BP`, `MiddleJapanese 350–650 BP`）を固定し、`DeathRateSDolloPrior` を `LogNormal(M=-8.5, S=1.0)`（中央値 `2.03e-4/yr`, 95% CI `[2.86e-5, 1.44e-3]/yr`）、初期根高さ `2,500 BP` に設定。
2. **BDSKY パラメータ化点検・修正**: `BDSKYBirthRatePrior` / `BDSKYDeathRatePrior` を `LogNormal(M=-6.9, S=1.0)`（97.5% 点 `0.00715/yr`）へ引き締め、`sdolloUpDownOperator`（`weight=5.0`）の `<up>` に `BDSKY.birthRate`・`deathRate`・`samplingRate` を追加（`rho=0.25` 固定、感度 `0.1/0.3`）。
3. **prior-only 確認**: ローカルで解析的事前分布監査（`scripts/08c_verify_repilot_priors.py`, `results/phase3/repilot_v2_seed42/prior_analytical_audit.csv`）を完了。Mac mini に BEAST2 非導入のため、BEAST2 `sampleFromPrior="true"`（各 200 万ステップ）は Colab ノートブックの Cell 4 に組み込み済み（再パイロット本体の前に自動実行）。
4. **主モデル（厳格時計＋SDollo）**: `results/phase3/repilot_v2_seed42/xml/stage3a_C_sdollo_strict.xml`（＋対照 `A` 版・`rho=0.1/0.3` 版）を生成・構造検証（重複 ID `0`・参照切れ `0`）。
5. **感度分析（正則化 UCLD＋SDollo）**: `results/phase3/repilot_v2_seed42/xml/stage3a_C_sdollo_ucld_reg.xml`（`ucldStdev upper="0.5"`, `Exponential(mean=0.10)`）を生成・構造検証。
6. **長め再パイロット準備**: `notebooks/repilot_5M_beast2_colab.ipynb`（Drive ID: `1E_GAug0AHDa05VMjBkbPygCSzlCe-gL5`、5M ステップ×2 並列、burn-in 25%、完了スキップ再開対応）を配置。
7. **判定基準の事前登録**: `docs/phase3_repilot_preregistration.json`・`docs/phase3_execution_protocol.md` §6・`scripts/09_evaluate_beast2_trees.py --prereg` に事前登録し、`diag3_strict_clock` 実測データで機械判定の単体検証を完了。


---

## v2.1 事前登録追記・実装修正・食い違い監査（2026-12-14, Duet 指摘対応）

再パイロット実行前に Duet 指摘の全 8 項目を反映・検証した（再パイロット本体・本番 MCMC は依然未実行）。

1. **UCLD 上限 `0.5` 撤廃**: `scripts/08_prepare_beast2_xml.py` および `results/phase3/repilot_v2_seed42/xml/stage3a_C_sdollo_ucld_reg.xml` から `upper="0.5"` を撤廃（`lower="0.0"`, `Exponential(mean=0.10)` 維持）。`scripts/08c_verify_repilot_priors.py` で `ucld_upper=None` を機械検証済み。
2. **安全係数 1.5**: `safe_extrapolated_steps = chain_length * (200 / min_ess) * 1.5 <= 60M`（5M 時点で `min_ess >= 25.0` 相当）、本番推奨長 `min(60M, max(20M, ceil_5M(safe_extrapolated_steps)))` を `09_evaluate_beast2_trees.py` および `docs/phase3_repilot_preregistration.json` v2.1 へ実装。
3. **本番 PSRF `< 1.01`**: 再パイロット基準（`< 1.05`, `repilot_psrf_pass`）と本番基準（`< 1.01`, `production_psrf_pass`）を分離実装。
4. **年代判定の参考扱い**: `dating_reference`（`TreeHeight` 95% CI と `1,350 / 5,900 BP` 境界張り付きフラグ）は出力維持しつつ `repilot_go` ゲートから除外。
5. **`width_shrinkage` 判定組み込み**: `TreeHeight` と `deathRate.SDollo` の双方が `width_shrinkage > 0.10` を必須化（`--prior-log` 欠損時は `FAIL_MISSING_PRIOR_LOG` で fail-closed）。3 ケースの単体テストで動作実証済み。
6. **実物との食い違い解消**: (a) `xml_summary.csv` が 2 回目の `08` 実行で 1 本のみに上書きされていた問題を `--merge-summary` で 5 本全収録へ修正、(b) 前回未実装だった `width_shrinkage` ゲートを `09` へ実装、(c) `docs/phase3_execution_protocol.md` §2 と §6 の基準不整合を解消、(d) `upper="0.5"` の残存表記を全撤去。
7. **事前登録追記**: `docs/phase3_repilot_preregistration.json`（`phase3_repilot_v2.1_2026-12-14`, 元 v2 コミット `900267a` 履歴保持＋`amendments` 追記）および `docs/phase3_execution_protocol.md` §6.3 をコミット・プッシュ。
8. **Colab ノートブック更新**: `notebooks/repilot_5M_beast2_colab.ipynb` を v2.1 仕様へ更新し、GitHub・Drive（ID: `1E_GAug0AHDa05VMjBkbPygCSzlCe-gL5`）へ配置。


---

## D1 枝速度監査・v2.2 登録（D3 案 3-1）・琉球 7 クレード暫定所見（D5）・`strict 20M × 2` 準備（D2）（2026-12-14）

### 1. D1: 正則化 UCLD 5M 再パイロットの枝速度監査（Mac mini ローカル実行）
- **スクリプト**: `scripts/09b_inspect_ucld_branch_rates.py`
- **出力**: `results/phase3/repilot_v2_seed42/ucld_rate_audit/`（`terminal_branch_rates.csv`, `key_internal_branch_rates.csv`, `ucld_transition_summary.json`）
- **モード遷移点**: `seed42` = `STATE 2,164,000`、`seed43` = `STATE 1,123,000`。移行後の 2 チェーン間末端枝速度相関は **Spearman $\rho = 0.9013$（$p = 2.28 \times 10^{-22}$）** と極めて再現性が高い。
- **「琉球 singleton 集中が速度ばらつきの主因」仮説の検証結果（棄却）**:
  - 末端枝速度 vs singleton 数（全 236 列）は **有意な負相関（Spearman $\rho = -0.4798, p = 1.20 \times 10^{-4}$）**、欠測率とは無相関（$\rho = -0.1458, p = 0.270$）。
  - **琉球 10 変種**は singleton 143 列（平均 14.3）を持つが末端速度中央値は **`0.703`**（最大 `0.960`）とむしろ遅い。
  - **本土現代 46 変種**は singleton 70 列（平均 1.52）にもかかわらず末端速度中央値 **`1.620`**（東北 6 県は **`2.23–2.86`**：`Akita 2.86`, `Iwate 2.86`, `Miyagi 2.60`, `Yamagata 2.44`, `Aomori 2.28`, `Fukushima 2.23`）、かつ末端枝長がわずか **4.4–9.7 年**へ圧縮されていた。
  - **歴史変種 2 点**（`OldJapanese`, `MiddleJapanese`）は末端速度中央値 **`0.0120`**（本土の 1/135）、内部枝 `All_Excl_OldJapanese_58` は頻度 **`1.000 / 1.000`**・速度 **`0.0098`**、`Ryukyuan_10` 幹枝も **`0.0747`** と極端に減速していた。
- **結論**: UCLD 崩壊の本質は琉球 singleton ではなく、**本土 46 方言の浅い網状語彙差を「5–10 年バースト（BDSKY 率 90–300 倍）＋末端枝速度 1.6–2.9 倍化」で吸収し、同時に上代日本語を基底外群へ押し出して深部枝を 1/100 速へ凍結した構造的不整合**。これを受け、D4 として `ucld` の MCMC 実行は停止を維持する。

### 2. D5: 琉球 7 クレード暫定所見（5M 再パイロット段階）

> [!WARNING]
> **位置づけの明記**: 以下は **5M 再パイロット段階の暫定所見（本番 MCMC 未確定・年代非主張）** である。**本土内部は収束しない（網状信号：チェーン間差 0.5 以上のクレード 39 件、Neighbor-Net `Delta = 0.392`）** ため単一樹として解釈せず、**年代についても上限（strict: 6,000 BP）／下限（ucld: 1,300 BP）張り付きにより一切主張しない**。

| 中核クレード（v2.1/v2.2 事前指定 8 系統） | `strict` seed42 | `strict` seed43 | `max_diff` | 暫定判定（5M 段階） |
| :--- | :---: | :---: | :---: | :--- |
| `Ryukyuan_10`（琉球 10 変種） | 1.0000 | 1.0000 | **0.0000** | 暫定一致（`ucld` でも 1.000/1.000） |
| `Northern_Ryukyuan_2`（名瀬・沖縄） | 1.0000 | 1.0000 | **0.0000** | 暫定一致（`ucld` でも 1.000/1.000） |
| `Southern_Ryukyuan_8`（先島 8 変種） | 1.0000 | 1.0000 | **0.0000** | 暫定一致（`ucld` でも 1.000/1.000） |
| `Miyako_4`（平良・池間・伊良部・多良間） | 1.0000 | 1.0000 | **0.0000** | 暫定一致（`ucld` でも 1.000/1.000） |
| `Yaeyama_3`（石垣・竹富・波照間） | 0.9989 | 0.9987 | **0.0003** | 暫定一致（`ucld` でも 0.999/1.000） |
| `Yaeyama_Yonaguni_4`（八重山＋与那国） | 0.8451 | 0.8523 | **0.0072** | 暫定一致（`strict` のみ） |
| `Non_Ryukyuan_49`（非琉球 49 変種） | 1.0000 | 1.0000 | **0.0000** | 暫定一致（`strict` のみ） |
| `Mainland_Modern_Excl_Hachijyo_46` | 0.9731 | 0.8344 | **0.1386** | **未収束**（`> 0.10`、再確認対象） |

### 3. v2.2 事前登録（D3 案 3-1）と `strict 20M × 2` 準備（D2）
- `docs/phase3_repilot_preregistration.json`（`phase3_repilot_v2.2_2026-12-14`）・`docs/phase3_execution_protocol.md` §6.4・`scripts/09_evaluate_beast2_trees.py` を更新し、WS ゲートを `deathRate.SDollo` に限定、TreeHeight の WS を `dating_reference` 側で `TH_ws_valid` 判定する仕様を実装・単体検証完了（数値閾値・中核クレード定義は無変更）。
- `notebooks/strict_20M_x2_resume_beast2_colab.ipynb`（`strict 20M × 2`, `seed 42–43`, 10M チャンク `-resume` 対応、本実行未開始）を作成・配置済み。


---

## `strict 20M × 2` 結果記録・必須開示・本番準備 v2.3 案（2026-12-14）

- **結果（Drive `strict_20M_x2_v2_seed42/eval/summary.json`）**: `repilot_go = true`, `min_ESS = 866.04`（`likelihood`）, **最大 PSRF = `1.0082`（`likelihood`、`1.00819`：基準 `1.01` に対し余裕小）**, `core_max_clade_diff = 0.0157`（`Mainland_Modern_Excl_Hachijyo_46`: `0.855 / 0.871`）, `deathRate.SDollo WS = 0.9615`（PASS）, `TreeHeight` 中央値 `5,491.4 BP`（95% CI `[3,956.9, 5,979.7]`, 上限張り付き・`TH_ws_valid = false`）。
- **Duet 最終判定**: **樹形のみ条件付き Go、年代は No-Go**。
  - 主張可能範囲: 琉球と下位クレード（PP `0.998–1.0`）。八重山＋与那国（~`0.85`）、本土 46 地点（~`0.86`）、八丈＋上代/中世日本語（`0.72–0.75`）は確率付き記述に留め、**本土内部の分岐順・年代・速度は主張しない**。
- **必須開示・過去記述の訂正**:
  1. `strict 20M × 2` の最大 PSRF は **`1.0082`** として記録する。また `seed42` は **`4,040,000` ステップ**まで若い山（`TH < 2,500 BP`）に滞在し、25% burn-in（`5,000,000`）までの余裕は `960,000` ステップであった。
  2. v2.2 での `TreeHeight` WS ゲート分離（`TH_ws_valid`）は **5M 結果を見た後の改訂**である。
  3. **D1 記述の訂正**: 上記 D1 節で「琉球 singleton 集中仮説を棄却」と書いたが、全体負相関（$\rho = -0.4798$）は地域差の交絡であり、**地域内相関は本土 $\rho \approx 0.002$・琉球 $\rho \approx -0.40$ であるため、単独語彙集中仮説の棄却とは主張しない**。
- **本番準備（未開始）**: 事前登録 v2.3 案（`docs/phase3_repilot_preregistration.json`, `docs/phase3_execution_protocol.md` §6.5）、全トレース・山の切り替わり監査（`scripts/09_evaluate_beast2_trees.py` `chain_trace_audit.csv`）、本番用ノートブック `notebooks/prod_strict_20M_x4_resume_beast2_colab.ipynb`（新規 4 シード `101–104` × 20M、`-resume` 分割対応）を準備済み。


---

## 本番 v2.3 確定・実行用 XML 11 本生成・Colab ノートブック完成（2026-12-14）

- **事前登録確定**: `docs/phase3_repilot_preregistration.json` → `phase3_production_v2.3_2026-12-14` / `LOCKED_BEFORE_PRODUCTION`（過去履歴無改変）。
- **実行用 XML 11 本（全本 well-formed・重複 ID 0・参照切れ 0・元 XML sha256 照合済み）**: `results/phase3/production_v2.3/xml/`（主解析 `seed 101–104` 4 本、事前のみ `seed 201` 1 本、感度 `A 301–302` / `rho0.1 401–402` / `rho0.3 501–502` 6 本、各 20M・`logEvery=2000`・`burnin=25%`）。
- **本番 Colab ノートブック**: `notebooks/prod_strict_20M_x4_resume_beast2_colab.ipynb`（Drive ID: `1-hEiYvXxqbjgeYjp-bKP2GCjwK87fUCz`）を全 11 本対応へ更新（`RUN_SENSITIVITY=False` ガード付き、長時間 MCMC は未開始）。


---

## 発見志向解析 S0 準備完了：NichiRyuuLex 取得・封印＋座標表・WOLD 借用率表整備（2026-12-15）

Duet 最終確定版（`発見志向の解析設計_最終確定版_20261215.md`）の S0 準備を実施した：

1. **NichiRyuuLex（OSF `5yqf9`）取得と封印（U2・U4 完了、U3 ライセンス要確認）**:
   - 取得元: `https://osf.io/5yqf9/`（Huisman, McLean & Wu 2025, OSF ノード更新日 `2025-09-25T18:58:44Z`, 取得日時 `2026-12-15T03:25+09:00`）。
   - 保存先（ローカル・`.gitignore` 除外）: `data/sealed/nichiryuulex_osf_5yqf9/`（全 5 ファイル計 2.49 MB、OSF API サーバー SHA256 と **5/5 完全一致**）。
   - 封印方法: `chmod -R a-w`（読み取り専用ロック）＋`SEALED_DO_NOT_ANALYZE_BEFORE_V3_TAG.txt` 設置＋V7 規則に従い **SHA256 と変種一覧（`lect` 列 81 変種）のみ** を `docs/nichiryuulex_seal_manifest.json` へ記録（語彙・同源語・系統解析は一切未実施）。
   - **ライセンス確認結果（U3 未解決・要判断）**: OSF ノードメタデータ（`license: None`）および `readme.txt` のいずれにもライセンス記載なし（`LICENSE_UNSPECIFIED_ACTION_REQUIRED`）。利用条件確定および v3 タグ付けまで確認解析には使用しない。
2. **検証準備（S0 Go 条件達成）**:
   - [10_prepare_s0_validation_tables.py](file:///Users/mitsuhashikouga/.gemini/antigravity/scratch/comp-hist-ling/scripts/10_prepare_s0_validation_tables.py) により以下を生成：
     - `data/leejaponic_coordinates.csv`: **59/59 変種**（CLDF 既存 9 ＋ 仮定 A2 県庁所在地/島/都プロキシ 50、京都・鹿児島 Haversine 距離付き）→ **S0 Go 条件達成**。
     - `data/leejaponic_wold_borrowing.csv`: **179/210 概念**を公式 `lexibank/wold/master/cldf/parameters.csv` へ Concepticon_ID 突合（古典語のみ 12 概念フラグ付き）。


---

## 発見志向解析 S1（安価な探索）完了 ＆ Duet 引き継ぎ（2026-12-15）

- **実行範囲（Antigravity・Mac mini ローカル）**: `scripts/11_s1_exploratory_analyses.py`・`scripts/11b_ppc_summary_stats.py` により `leejaponic`（Dataset C）のみで S1-1〜S1-4 を完走（封印済み NichiRyuuLex 未開封・未解析）。
- **S1 Go 条件達成**: Q3 空間回帰で `log(dist_kagoshima)` が $\beta=-0.00697, t=-5.283, p_{\text{perm}}=0.0000$（$R^2=0.3939$）、京都距離は非有意（$p_{\text{perm}}=0.719$）。語彙版 D 統計は `Kagoshima–Yonaguni` $D=+0.778, Z=+3.349$（負の対照東北は 29/30 組が $|Z|<2$）。Q1′ 八丈は `E_X_unique=4`（47 地点中 1 位）。Q5 方言周圏論は京都中心 $r=-0.2149$（35/46 位, $p_{\text{perm}}=0.908$）。V2 PPC 7 統計量の観測ベースライン（`C` / `C-12` / `C-12-10`）を整備完了。
- **Duet 引き継ぎ**: `docs/discovery_s1_report_and_duet_handoff.md`（Drive `計算歴史言語学パイプライン/` にも配置）に S1 数値照合・S2 設計判断事項を明記。


---

## Colab 本番 v2.3 状態照合 ＆ D1 基準値評価（`seed 201`・`101`・`102`, 2026-12-15）

Drive `phase3_beast2/production_strict_4x20M_v2.3/`・`production_sensitivity_v2.3/` の実ファイルを照合し、完了済み 3 本に対して Mac mini ローカルで `09_evaluate_beast2_trees.py` および `scripts/11c_d1_baseline_eval_k2_k4.py` を実行した（既存出力の上書きなし、感度分析 `RUN_SENSITIVITY=False` ガード無変更）。

- **完了・未開始の実測状態**:
  - `prior_only_seed201`（20M）: **完了**（`2026-12-14 21:10`、`TreeHeight ESS = 2,383.8`, `deathRate.SDollo ESS = 7,022.5` ≥ 200 合格）。
  - `chain_seed101`（20M）: **完了**（`2026-12-15 02:36`）、`chain_seed102`（20M）: **完了**（`2026-12-15 04:08`）。
  - `chain_seed103`・`chain_seed104`: **Drive 上にディレクトリ・ファイルなし（未開始または `seed 102` 完了後に Colab 停止）**。
  - `production_sensitivity_v2.3/`（感度 6 本）: **空（全 6 本未開始）**。
- **`seed 101` vs `seed 102` 評価結果（v2.3 基準 + D1 K2〜K4）**:
  - **収束不合格**: `seed 101` が下段プラトー（`post_mean_likelihood = -8,710.46`, `M3_S = 10,662,000` 不合格）に滞留したのに対し `seed 102` は上段プラトー（`-8,691.06`, `M3_S = 898,000` 合格）へ移行し、**`M2 差 = 19.40 > 5.0`・`min_ess = 5.07`・`max_psrf = 1.9787`（`likelihood`）・`pass = false`**。
  - **既知の答え検査（K2〜K4, `seed 105` と完全再現）**: K2（東京-京都 MRCA）`101: 2,533.7 BP` / `102: 2,485.8 BP`（**不合格**）、K3（北海道親）`101: 317.2 BP` / `102: 295.9 BP`（**合格**）、K4（中世語本土外＋上代姉妹）`101: 1.000` / `102: 1.000`（**不合格**）。
  - 以上により、Duet 決定 D1（`seed 103・104` および感度 6 本を停止し、発見志向設計 S1→S2 へ移行）の妥当性が数値で裏付けられた。


---

## S2 準備ステップ 1・2 完了（D-8/D-9 開示・S2 シード一覧・K5 50 樹相互照合関門 PASS, 2026-12-15）

Duet 判断と一致し、v2.3 本番（4 鎖×20M: `min_ESS = 5.1`, `max_PSRF = 2.01`, `not_evaluable`）は **主張なし・延長なし** で閉鎖し、S2（モデル検証）の順序 1・2 を完了した（順序 3 の `M1 × Dataset C` 6 鎖×10M は未開始、**年代主張なし・封印済み `NichiRyuuLex` 未開封**）。

### 1. S2-0：開示 D-8・D-9 追記と S2 シード一覧コミット
- `docs/phase3_repilot_preregistration.json` に `AMEND-2026-12-15-v2.3-DISCLOSURE-D8-D9` を追記し、status を `CLOSED_FAILED_NO_CLAIMS_TRANSITIONED_TO_S2` へ更新（過去履歴無改変）。`docs/phase3_execution_protocol.md` §6.7 にも同内容を追記。
  - **D-8**: v2.3 延長規則（+10M、上限 60M）の不適用開示（多峰性非収束と K2/K4/K5 モデル不適合のため延長せず閉鎖）。
  - **D-9**: `seed 103・104` は停止指示前の開始分が 20M まで完走したものであり、全 4 鎖を含めて不合格・主張なしで閉鎖した事実の開示。
- `docs/s2_seed_registry.json` を新規作成・コミット：禁止シード（`42, 43, 101–105, 201, 601–604`）と重複 0 件の S2 用合計 **50 シード** を事前固定（MCMC 用 48 件＝8 ブロック×6 件：`701–706`, `711–716`, `721–726`, `731–736`, `741–746`, `801–806`, `811–816`, `821–826` ＋ K5 照合用 2 件：`798`, `799`）。

### 2. S2-1：K5 SDollo PPC シミュレータ 50 樹相互照合関門（**PASS**）
- 対象：`chain_seed105`（burn-in 25%, プール 7,501 樹）から抽出した **同一の 50 樹**（`pick_seed=799`）。
- 実装比較：Antigravity 独立実装 `scripts/12_k5_sdollo_ppc_simulator.py` vs Duet `bundle/ppc_k5.py`（樹パーサ差分 0 件）。
- 成果物：`results/discovery_s2/k5_crosscheck_50trees/k5_crosscheck_50trees.{csv,json}`（一時展開した `.trees` は削除済み、容量増加なし）。

| 統計量 | obs (Duet / AG) | 50樹×10反復 med (Duet / AG) | `\|diff\|` | プール SD | `\|diff\|/SD` | 判定 (`<=0.20`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `T1_singletons_total` | `236.0` / `236.0` | `369.0` / `368.5` | `0.50000` | `14.49812` | `0.0345` | **PASS** |
| `T2_classical_only_shared` | `10.0` / `10.0` | `8.0` / `8.0` | `0.00000` | `3.37265` | `0.0000` | **PASS** |
| `T3_mean_pairwise_distance` | `0.3364` / `0.3367` | `0.6402` / `0.6420` | `0.00186` | `0.02214` | `0.0839` | **PASS** |
| `T4a_delta_mainland46` | `0.3869` / `0.3863` | `0.2055` / `0.2033` | `0.00221` | `0.02121` | `0.1040` | **PASS** |
| `T4b_delta_ryukyu10` | `0.1883` / `0.1929` | `0.1676` / `0.1666` | `0.00099` | `0.02986` | `0.0331` | **PASS** |
| `T6_d_OJ_Kyoto` | `0.3348` / `0.3348` | `0.6566` / `0.6633` | `0.00670` | `0.04906` | `0.1366` | **PASS** |
| `T7_d_MJ_Tokyo` | `0.1250` / `0.1250` | `0.6894` / `0.6869` | `0.00244` | `0.04565` | `0.0535` | **PASS** |

- **透明性のための注記**:
  - 50 樹 × 1 反復（単発 50 標本）では 2 つの独立な標本中央値差の理論 MC SE 自体が $\sqrt{\pi/50}\,\text{SD} \approx 0.251\,\text{SD}$ となり、`T3` (`0.316 SD`)・`T4a` (`0.237 SD`) が単発で 0.20 SD を超過したが、同一 50 樹 × 10 反復（500 標本、SE ≈ 0.079 SD）で全 7 指標が `0.0000–0.1366 SD` に収まり実装一致を確認。
  - `matrix_C.tsv`（欠測 1,952 セル）と `ppc_k5.py`（欠測 2,013 セル）の 61 セル差は、マスク語形が概念内単独語形の場合の `?` 範囲の差によるが、模擬中央値への影響は全指標 `<= 0.137 SD` で無視可能。


---

## S2 順序 3：M1 × Dataset C 実行・評価報告（Antigravity 担当 4 鎖完了、Duet 担当 2 鎖受け渡し済み, 2026-12-15）

事前登録シード（`docs/s2_seed_registry.json`：`701–706`）および S2 仕様 v1（`§2.2–§2.9`）に従い、M1（FLC `StrictCladeModel` 古典語 2 末端共通速度倍率 `classicalRate ~ LogNormal(0, 1)`）× Dataset C の 3 条件 × 2 鎖 × 10M（計 6 鎖）を分担して実行した。**年代主張なし、封印済み `NichiRyuuLex` 未開封、基準未達は「判定不能（NOT_EVALUABLE）」とし延長なし。**

### 1. 分担表（重複 0・欠落 0、計 6 鎖 × 10M）

| 条件 | 事前登録シード | 担当 | 実行状態 | XML (`results/discovery_s2/m1_c/xml/`) |
| :--- | :---: | :--- | :--- | :--- |
| `M1_C_main`（本番: OJ `U(1200,1300)`, MJ `U(350,650)`） | `701`, `702` | **Antigravity**（Mac mini, BEAST 2.7.7 + FLC 1.2.0） | **完了**（各 10M, `exit=0`, 並列 27m28s） | `M1_C_main.xml` |
| `M1_C_K1a_MJwide`（MJ `U(0,1300)`） | `703`, `704` | **Antigravity**（Mac mini, BEAST 2.7.7 + FLC 1.2.0） | **完了**（各 10M, `exit=0`, 並列 27m28s） | `M1_C_K1a_MJwide.xml` |
| `M1_C_K1b_OJwide`（OJ `U(650,3000)`） | `705`, `706` | **Duet**（受け渡しパック整備済み） | **未実行**（Antigravity から直接起動不可のため引き継ぎ） | `M1_C_K1b_OJwide.xml` |

### 2. Antigravity 担当 4 鎖の機械評価結果（burn-in 25%、延長なし）

- **`M1_C_main`（`seed 701, 702`）→ 関門不合格 → 公式判定：K2/K3/K4/K5 すべて `NOT_EVALUABLE`（判定不能）**
  - 関門：`min_ESS = 3.07`（不合格：`701` `deathRate.SDollo = 3.07`, `702` `min_ESS = 1,142.37`）、`max_PSRF = 1.37087`（不合格：`deathRate.SDollo`）、`M1_old_mode = False`（`701` で `1,955/3,751`、`702` で `3,751/3,751` が `< 2000`）、`M2_same_plateau = True`（`701 = -8,716.57`, `702 = -8,716.86`, 差 `0.285`）、`M3_settle_step = False`（`701: 6.452M`, `702: 10.000M` > `2.000M`）、`K4_inter_chain_diff = 0.4788 > 0.10`（不合格：`701 = 0.4788`, `702 = 0.0000`）。
  - 参考診断値（公式判定は判定不能）：`classicalRate` 中央値 `701: 0.42`, `702: 0.28`（統合 `0.32`）；K5 PPC（500 組、`seed=798`）は 5/7 統計量（`T1`, `T3`, `T4a`, `T6`, `T7`）が 95% 帯外。
- **`M1_C_K1a_MJwide`（`seed 703, 704`）→ 関門不合格 → 公式判定：K1a `NOT_EVALUABLE`（判定不能）**
  - 関門：`min_ESS = 14.86`（不合格：`703` `likelihood = 14.86`, `704` `min_ESS = 110.64`）、`max_PSRF = 1.69607`（不合格：`likelihood`）、`M1_old_mode = False`（`703`: 4 件、`704`: 1 件 `< 2000`）、`M2_same_plateau = False`（`703 = -8,687.88`, `704 = -8,702.14`, 差 `14.259`）、`M3_settle_step = False`（`703: 8.458M`, `704: 9.168M` > `2.000M`）、`K4_inter_chain_diff = 0.0000`（合格：両鎖 `1.0000`）。
  - 参考診断値（公式判定は判定不能）：検査用記述値 `MJ_tip` は両鎖とも上端 `1,300` 側へ張り付き（`703: 1,253.6 [1,136.0, 1,300.0]`, `704: 1,251.2 [1,117.9, 1,300.0]`、事前 `[350, 650]` と非重複）、`classicalRate` 統合中央値 `1.82`。

### 3. 成果物・Duet 受け渡し先
- GitHub（`phase3-phylogeny`）：`scripts/13_prepare_s2_m1_xmls.py`, `scripts/14_evaluate_s2_m1_c.py`, `results/discovery_s2/m1_c/xml/`（3 XML + manifest）, `results/discovery_s2/m1_c/eval_M1_C_main.json`, `results/discovery_s2/m1_c/eval_M1_C_K1a_MJwide.json`, `results/discovery_s2/m1_c/duet_handoff_K1b.md`
- Google Drive：`マイドライブ/comp-hist-ling/s2_m1_c_20261215/`（4 鎖 `.log` / `.trees.gz` / `stdout.txt`、`eval/`、`duet_handoff/` の `M1_C_K1b_OJwide.xml`・`SHA256SUMS.txt`・`README_duet_handoff_K1b_705_706.md`）
