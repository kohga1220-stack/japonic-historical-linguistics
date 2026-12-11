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

### 2.2 `06c_validate_and_mask.py`（統計基準マスク）
- **マスク数**: **11 / 11,363 語形**（照合 0 件、統計基準 11 件）。
  - ※smoke 基準（13 語形）との差（-2 語形）は、本番 `main_seed42`（`runs=10000` の `f5` 更新）に伴う上位 1% 境界の変動による。
  - 内訳（11 語形）: 琉球 8 語形（Hateruma 3, Naze 2, Okinawa 1, Taketomi 1, Yonaguni 1）、本土 3 語形（Hyogo 1, Kochi 1, Kyoto 1）。例: `Okinawa ʃina` (`93_sand`), `Naze akubi` (`3_toyawn`), `Kyoto/Kochi hai` (`148_ash`)。

### 2.3 `08_prepare_beast2_xml.py`（Dataset A / B / C / 3B 二値マトリクス・XML 12 本、`cb324b4` 反映済）

`cb324b4` の新 `08` で本番再実行（`--bdsky-rho 0.25 --rho-sensitivity 0.1 0.3 --root-lower 1300 --root-upper 6000 --tag main_seed42`）した結果、**既存 8 本はすべて SHA256 バイト単位で完全一致（差分ゼロ）**、新規の rho 感度 XML 4 本を含む **全 12 本で XML パース・ID 重複ゼロ・`@参照` 切れゼロ** を確認済み。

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
| **C** (A + マスク11) | 59 | 677 | 455,126 | **0.3475** | 0.2857 | **0.00748** | 188 | 0.3366 | 一致 (`diff=0`) |
| **3B_lex** (語彙) | 9 | 447 | 126 | **0.1853** | 0.2162 | **0.00280** | 22 | 0.4758 | 一致 (`diff=0`) |
| **3B_gb** (Grambank) | 9 | 189 | 126 | 0.4441 | 0.2753 | 0.05284 | 22 | 0.2869 | 一致 (`diff=0`) |

### 3.2 層別比較（本土 49 変種のみ vs 琉球 10 変種のみ、`stratified_summary.csv`）および借用マスク前後比較

| 層別データセット | タクソン | 有効列数 | 平均 Delta | 平均 Q-residual | split 数 | 借用マスク前後差（C − A） |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| `A_mainland` | 49 | 434 | 0.3920 | 0.01567 | 148 | — |
| `B_mainland` | 49 | 439 | 0.3956 | 0.01434 | 156 | — |
| `C_mainland` | 49 | 434 | 0.3924 | 0.01570 | 150 | Delta `+0.0004`, Q `+0.00003` |
| `A_ryukyu` | 10 | 446 | 0.2035 | 0.00242 | 25 | — |
| `B_ryukyu` | 10 | 448 | 0.2143 | 0.00310 | 25 | — |
| **`C_ryukyu`** | 10 | 445 | **0.1960** | **0.00219** | 25 | **Delta `-0.0075`, Q `-0.00023`（改善）** |

- **タクソン別 Delta 上位 5（Dataset C）**: `Shizuoka` (0.4157), `Nagasaki` (0.4101), `Hiroshima` (0.4076), `Kochi` (0.3913), `MiddleJapanese` (0.3910)。

### 3.3 Go / No-Go 判定（Colab BEAST2 MCMC 本番へ）
- **判定: 条件付き Go（Go with caveats）**
  - **Go 根拠**: 全 59 変種（Dataset C: Delta `0.3475`, Q `0.00748`）は語彙系統樹推定の許容帯にあり、琉球諸語内（Delta `0.1960`, Q `0.00219`）および Stage 3B 語彙（Delta `0.1853`, Q `0.00280`）は極めて強い樹状シグナルを示す。また統計マスク 11 語形の適用により琉球内 Delta が `0.2035 → 0.1960` へ改善した。Dataset B も本番 `runs=10000` で smoke（`0.3638`）より A に接近（`0.3531`）。
  - **留意条件**:
    1. 本土 49 方言内は `Delta 0.392`（Q `0.0157`）と網状性が高いため、本土方言内の微細分岐は単一系統樹で断定せず Neighbor-Net と併読すること。
    2. Stage 3B の Grambank（`Delta 0.444`, Q `0.0528`）は語彙より網状性が強いため、語彙単独（3A）との対比で解釈すること。
    3. 返却アノテーション CSV 2 本を受領・`06c` 検証した上で、マスク集合に変更があれば `08` を再実行してから Colab MCMC を開始すること。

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
  - 空き容量（`/`）: 今回再実行前 `91,130,004 KB`（86.91 GiB）→ 終了後 `91,129,104 KB`（86.91 GiB、差分約 **-0.9 MiB**、rho 感度 XML 4 本約 240 KB 追加のみ）。原データ無改変、不要物削除済。

---

## 6. Drive 進捗欄 貼り付け用文面

```text
[2026-12-12 Antigravity] 第3フェーズ 06c/08/07 本番実行完了・受領CSV検証・Go/No-Go 判定（phase3-phylogeny, seed=42）
- ゲート1受領CSV検証（不一致のため2本とも保留・未コミット）:
  - annotated_borrowing_top100.csv: 06c検証ERROR（100/100行がforms.csvに不在）、実borrowing_top100.csv一致 0/100、架空36変種名混入
  - annotated_patterns_top50.csv: 実top50(m3 prosodic)と4項目全一致 15/50行のみ（35行不一致）
  - 所見: 実CSVの直接添付による再アノテーションが必要。ただし統計基準Cでの先行検証・Colab事前確認はブロックされない
- Gemini確定仕様を反映: MiddleJapanese tip date 350–650 BP、BDSKY rho=0.25、Stage 3B から沖永良部語除外（9タクソン）、ルート Uniform(1300,6000) BP・OldJapanese 1200–1300 BP 維持
- 06c（統計基準）: 11/11,363語形マスク（smoke 13語形から -2、runs=10000 の f5 更新に伴う境界差）
- 08 本番（cb324b4 反映・XML 12本）: 既存8本はSHA256完全一致、新規rho感度4本（Dataset C×Dollo/CTMC×rho 0.1/0.3）追加、全12本パース・ID重複0・参照切れ0確認（本番MCMC未実行）
- 07 Neighbor-Net 本番（phangorn 照合全一致）:
  - 全59変種: A Delta 0.3477 (Q 0.00751) / B 0.3531 (0.00730) / C 0.3475 (0.00748)
  - 層別: 本土49変種 A 0.3920 / C 0.3924（高網状性）、琉球10変種 A 0.2035 → C 0.1960（強樹状・マスクで改善）、3B語彙 0.1853 / 3B Grambank 0.4441
- Go/No-Go 判定: 条件付き Go（全体・琉球・3B語彙は樹状シグナル十分。本土内微細分岐は Neighbor-Net 併読）
- 06スコア設計所見（次フェーズ向け）: 実データでも61_fog(32)・86_tongue(21)で53%占有、f5過大寄与、133_at短語形ɴ混入あり→(概念×cogid)集約・f5分離・語長フィルタを推奨
- 容量影響: results/phase3/main_seed42 3.9MB、data/derived/phase3 1.4MB、空き容量 86.87 GiB → 86.81 GiB（-61 MiB）、原データ非改変
```
