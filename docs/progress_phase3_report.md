# 第3フェーズ 実行レポート（Dataset A/B/C 生成・Neighbor-Net 本番・Go/No-Go 判定）

- **実施日**: 2026-12-12
- **担当**: Antigravity（Mac mini 本番実行・成果物確定）
- **ブランチ**: `phase3-phylogeny`（`9183e2c` [06b] → `8e72361` [Claude Code 06c/07/08/09] の上に本番結果を確定）
- **実行環境**: macOS (Mac mini, Apple Silicon) / Python `3.14.4` / R `4.5.3` / `ape 5.8.1` / `phangorn 2.12.1`
- **実行条件**: `seed=42`, `--tag main_seed42`, 原データ非改変

---

## 1. 返却アノテーション CSV 2 本の受領状況・重要な食い違いの報告

1. **CSV 未添付による保留**: 指示メッセージ内で「返却されたアノテーション CSV 2 本の全文をメッセージ内に渡す」とされていたが、メッセージ本文・リモートブランチ・Google Drive のいずれにも `annotated_patterns_top50.csv` / `annotated_borrowing_top100.csv` は存在しなかった。そのため **CSV 保存・`06c` の照合スキーマ検証は CSV 受領待ち** とし、先行して統計基準（`mask_in_dataset_c=true` 0 件想定と等価）で `06c` → `08` → `07` 本番まで実行した。
2. **Gemini 返却内容と実際の `borrowing_top100.csv` の重大な食い違い**:
   - 共有論点（指示6）では「上位 100 が `133_at`（92 件）と `134_in`（8 件）に集中し、`176_stickwood` や `178_dust` は上位 100 に現れていない」と報告されているが、実際の `results/phase2/main_seed42/borrowing_top100.csv`（および `docs/phase2_annotation_packet.md`）の概念内訳は以下のとおりである：
     - `61_fog`: 32 件、`86_tongue`: 21 件、`133_at`: **7 件**、`176_stickwood`: **6 件**（Rank 2 `bau`, Rank 3/10/11/18 `boː` 等）、`15_that`: 3 件、`148_ash`: 3 件、`45_tosniffsmell`: 3 件、`178_dust`: **2 件**（Rank 8/16 `gomi`）、`134_in`: **0 件**（全 32 グループ）。
   - すなわち Gemini の評価対象となった入力（または Gemini の出力生成過程）が実際の `docs/phase2_annotation_packet.md` と一致していない可能性が高い。返却 CSV 2 本の全文送付時に、`form_id` / `Parameter_ID` の整合性確認が必要である。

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

### 2.3 `08_prepare_beast2_xml.py`（Dataset A / B / C / 3B 二値マトリクス・XML 8 本）

| XML (`results/phase3/main_seed42/xml/`) | タクソン数 | 語彙列数 | Grambank 列数 | 備考 |
| :--- | ---: | ---: | ---: | :--- |
| `stage3a_A_{sdollo,ctmc}.xml` | 59 | 677 | — | expert 全語形, BDSKY `rho=0.25` |
| `stage3a_B_{sdollo,ctmc}.xml` | 59 | **659** | — | 本番 `lexstat@0.65`（smoke 558 列から expert 677 列へ大幅接近） |
| `stage3a_C_{sdollo,ctmc}.xml` | 59 | 677 | — | **主解析**（A に 11 語形マスク適用）, BDSKY `rho=0.25` |
| `stage3b_3B_{sdollo,ctmc}.xml` | **9** | 447 | 189 | 沖永良部語除外, Gernhard08 |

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

## 4. 共有論点への所見（06 借用候補スコア設計の見直し・次フェーズ向け）

今回の実行では 06 のコードは改変せず、次フェーズ以降の改善論点として所見を整理する：

1. **機能語・短語形バイアス**: 実際の `borrowing_top100.csv` でも `133_at` の 1 分節語形 `ɴ` や、`61_fog`（32 変種同スコア `kiri`）・`86_tongue`（21 変種）など、同一同源セット内の多数変種が一斉に上位を占める構造がある。機能語概念の別枠化・語長（分節数 ≤ 2）の下限フィルタまたは補正が有効。
2. **`f5`（自動-専門家不一致）の過大寄与**: 上位 100 の 73% が `auto_expert_disagreement` タグを持ち、`f5` は「借用」ではなく「自動クラスタリングの誤分割・細分化」を拾いやすい（例: `61_fog` の `kiri` 32 変種が同点ランクイン）。`f5` をスコア主成分から外し、独立の診断フラグとして分離する設計が望ましい。
3. **概念 × 同源セット単位での集約スコア化**: 現行の語形単位スコアでは、1 つの同源セットが上位 100 の数十枠を占有してしまう。`(Parameter_ID, cogid)` 単位または地域ブロック単位で集約・代表抽出した上でランキングすると、上位 100 の網羅性と質的照合効率が大きく向上する。

---

## 5. 実行時間・容量影響

- **実行時間**: `06c` 約 1 秒、`08` 約 2 秒、`07` 本番（5 データセット）約 51 秒、`07` 層別（6 サブセット）23 秒。
- **不要物削除・容量影響**: 層別用の一時行列（`matrix_*_{mainland,ryukyu}.tsv`）を削除済み。
  - `results/phase3/main_seed42/`: **3.9 MB**（XML 8 本・Neighbor-Net 一式・マスク表）
  - `data/derived/phase3/main_seed42/`（`.gitignore`）: **1.4 MB**
  - 空き容量（`/`）: 開始前 `91,085,056 KB`（86.87 GiB）→ 終了後 `91,022,572 KB`（86.81 GiB、差分約 **-61 MiB**、R パッケージ `ape`/`phangorn` 導入含む）。原データ無改変。

---

## 6. Drive 進捗欄 貼り付け用文面

```text
[2026-12-12 Antigravity] 第3フェーズ 06c/08/07 本番実行完了・Go/No-Go 判定（phase3-phylogeny, seed=42）
- ゲート1注意: 返却アノテーション CSV 2本が未添付のため保存・照合検証は受領待ち。なお実際の borrowing_top100.csv は 61_fog(32), 86_tongue(21), 133_at(7), 176_stickwood(6), 178_dust(2) 等（134_in は 0件）であり、Gemini評価報告（133_at 92件・134_in 8件）と大きく食い違うため要確認
- Gemini確定仕様を反映: MiddleJapanese tip date 350–650 BP、BDSKY rho=0.25、Stage 3B から沖永良部語除外（9タクソン）、ルート Uniform(1300,6000) BP・OldJapanese 1200–1300 BP 維持
- 06c（統計基準）: 11/11,363語形マスク（smoke 13語形から -2、runs=10000 の f5 更新に伴う境界差）
- 08 本番（XML 8本）: 3A A/C 59taxa×677列、B 59taxa×659列、3B 9taxa×(447語彙+189 Grambank)
- 07 Neighbor-Net 本番（phangorn 照合全一致）:
  - 全59変種: A Delta 0.3477 (Q 0.00751) / B 0.3531 (0.00730) / C 0.3475 (0.00748)
  - 層別: 本土49変種 A 0.3920 / C 0.3924（高網状性）、琉球10変種 A 0.2035 → C 0.1960（強樹状・マスクで改善）、3B語彙 0.1853 / 3B Grambank 0.4441
- Go/No-Go 判定: 条件付き Go（全体・琉球・3B語彙は樹状シグナル十分。本土内微細分岐は Neighbor-Net 併読、CSV受領検証後に Colab MCMC 開始推奨）
- 容量影響: results/phase3/main_seed42 3.9MB、data/derived/phase3 1.4MB、空き容量 86.87 GiB → 86.81 GiB（-61 MiB）、原データ非改変
```
