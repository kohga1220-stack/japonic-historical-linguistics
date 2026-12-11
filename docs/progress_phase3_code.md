# 第3フェーズ 実装記録（BEAST2 実環境確認・スクリプト群・短チェーン smoke）

- **担当**: Claude Code（実装・smoke のみ。本番 MCMC は回していない）
- **ブランチ**: `phase3-phylogeny`（Antigravity の `9183e2c` [06b] の上に積む。06b の成果物は変更していない）
- **実行環境（smoke）**: Claude Code クラウドコンテナ（Linux x86_64）、Python 3.13、R 4.3.3 / phangorn 2.11.1 / ape 5.7.1、
  BEAST2 2.7.7（bioconda パッケージ・同梱 JRE 17.0.3）、BEAGLE 3.1.2（Ubuntu `libhmsbeagle1v5`、CPU）
- **seed**: 42（チェーン2は 43）。原データ非改変

---

## 1. 冒頭必須手順: BEAST2 実環境の確認（XML 生成コードより先に実施）

### 1.1 本体と実行コマンド（BEAST 2.7.7 で実行して確認）

| 項目 | 確認結果 |
|:---|:---|
| 入手経路 | GitHub Releases はこの環境から 403。bioconda `noarch/beast2-2.7.7-he65b2d3_1.conda`（sha256 `11246c30…7fea8`、69 MB）を展開して使用。中身は公式配布物と同じ構成（`bin/` `lib/launcher.jar` `packages/BEAST.base` `packages/BEAST.app` `jre/`） |
| バージョン | `bin/beast -version` → `BEAST.base v2.7.7`、Java 17.0.3（同梱 JRE） |
| 実行 | `beast -seed <n> [-beagle] [-beagle_CPU] [-threads <n>] [-overwrite \| -resume] -D "chainLength=…,logEvery=…" <file>.xml` |
| パッケージ | `packagemanager -add <name>` / `-list`、ユーザーパッケージ置き場の変更は `-packagedir <dir>` |
| `-D` の既定値構文 | XML 内の `$(name=default)` を `-D name=value` で上書きできる。**同じ名前の既定値は XML 内で1回しか書けない**（2回書くと `user defined parameter 'logEvery' has multiple default values defined` で停止、実際に発生して修正済み） |
| ログ名 | `fileName="$(filebase).log"` で XML 名から自動命名 |
| BEAGLE | `apt install libhmsbeagle1v5`（3.1.2）＋ `LD_LIBRARY_PATH=/usr/lib/x86_64-linux-gnu` で `-beagle -beagle_CPU` を付けると `Using BEAGLE version: 3.1.2 resource 0: CPU` を確認。GPU 版は apt パッケージに含まれない（必要なら beagle-lib をソースビルド） |
| 決定性 | 同じ XML・同じ seed で再実行すると `.log` / `.trees` がバイト単位で一致 |

### 1.2 パッケージ（CBAN `packages2.7.xml` を raw.githubusercontent から取得して確認）

| パッケージ | 2.7 系の最新版 | 依存 | 用途 |
|:---|:---|:---|:---|
| **Babel** | 0.4.2 | BEAST.base ≥ 2.7.0, BEAST.app ≥ 2.7.0, **BEASTLabs ≥ 2.0.0** | Stochastic Dollo（主解析） |
| **BDSKY** | 1.5.1 | BEAST.base ≥ 2.7.0, BEAST.app ≥ 2.7.0 | tip date 付き birth-death（Stage 3A） |
| BEASTLabs | 2.0.3 | BEAST.base 2.7.0–2.7.9 | Babel の依存（packagemanager が自動導入） |
| 参考: MM 1.2.1 / SA 2.1.1 / ORC 1.2.1 | | | 今回は不使用 |

### 1.3 Stochastic Dollo のクラス名と XML 仕様（ソースで確認）

Babel `version.xml`（master = 0.4.2）と BEAST2 v2.7.7 のソースを raw.githubusercontent / jsDelivr から読んで確認した。

| クラス | 所在 | 主な入力 |
|:---|:---|:---|
| `beast.base.evolution.substitutionmodel.MutationDeathModel` | **BEAST.base 本体** | `deathprob`（必須）, `substmodel`, `frequencies` |
| `babel.evolution.likelihood.ALSTreeLikelihood` | Babel | TreeLikelihood の入力 ＋ `observationprocess` |
| `babel.evolution.likelihood.AnyTipObservationProcess` | Babel | `tree`（必須）, `data`（必須）, `siteModel`（必須）, `mu`（必須）, `branchRateModel`, `lam`, `integrateGainRate`（既定 false） |
| `babel.evolution.datatype.MutationDeathType` | Babel | `deathChar`（既定 "0"）, `extantCode` または `dataType`（どちらか一方） |

- 2.6 系の旧名 `beast.evolution.datatype.MutationDeathType` などは Babel の `version.xml` で新名に読み替える定義がある。08 は新名（`babel.…`）で書く。
- XML の構造は Babel 同梱の `examples/testSDollo.xml`（BEAUti の SDollo テンプレート出力）に合わせた。主な点は次のとおり。
  - `FilteredAlignment` に `userDataType=MutationDeathType(extantCode="1")` を付ける。
  - 頻度は `1.0 0.0` で固定する。
  - `integrateGainRate="true"` とする。
  - `deathprob` の事前分布は Exponential(mean 1e-4)、`ucldMean` は 1 で固定する。

### 1.4 BDSKY の XML 仕様（ソース v1.5.1 で確認）

`bdsky.evolution.speciation.BirthDeathSkylineModel` を使う。入力の指定方法と制約は次のとおり。

- **率の指定**: 次の3通りのどれか1つ。
  - `birthRate` / `deathRate` / `samplingRate`
  - `reproductiveNumber` / `becomeUninfectiousRate` / `samplingProportion`
  - `netDiversification` / `turnOver` / `samplingProportion`
- **その他の入力**: `rho`（現在時点の抽出率）、`conditionOnRoot`。
- **origin との関係**: `conditionOnRoot=true` のときに `origin` を与えるとエラーになる。逆に `conditionOnRoot=false` のときは `origin` が必須。
- **08 の採用**: `birthRate` / `deathRate` / `samplingRate`、`rho` 固定、`conditionOnRoot=true`、origin なし。

### 1.5 この環境で実行確認できたもの・できなかったもの

- **確認済み**: 公式 BEAST.base 2.7.7 だけで動く構成。CTMC と BirthDeathGernhard08 の組み合わせで、Stage 3B と Stage 3A の検証用変種を実際に走らせた（§4）。
- **未確認（Babel / BDSKY を使う XML、すなわち sdollo 全部と stage3a の ctmc）**:
  - 公式パッケージ zip は GitHub Releases にあり、ここからは取得できなかった（403）。
  - jsDelivr 経由で Babel 0.4.2 と BEASTLabs 2.0.0 のソースを取得し、`babel/evolution` 部分をコンパイルするところまでは進めた。しかし自前ビルドの jar で BEAST を走らせる操作はこのセッションの権限で許可されず、実行していない。
  - 代わりに次のことを確認した。
    - XML は上記ソースで確認したクラス名・入力名で生成した。
    - 8 本すべてについて、ID の重複がないこと（1件見つけて修正済み）と、未解決の `@参照` がないことを機械的に検査した。
  - **Colab ノートブックの「事前確認」セルで全 XML を 2,000 ステップ回し、読み込みエラーがないことを確かめてから本番に進む手順にしてある。**
- **Colab 想定バージョン**: BEAST2 2.7.7（bioconda、上と同一ファイル）、Babel 0.4.2 と BDSKY 1.5.1（packagemanager が 2.7 系の最新版を入れる。実際の版は `beast_packages.txt` に記録される）、BEAGLE 3.1.2（apt）。
  - Colab の Ubuntu 版で `libhmsbeagle1v5` が同名で入るかは、この環境（Ubuntu 24.04 noble）でしか確認していない。

---

## 2. 追加スクリプト

| ファイル | 内容 |
|:---|:---|
| `scripts/06c_validate_and_mask.py` | 06b パケットの返却 CSV（`form_id` / `group_id`、`mask_in_dataset_c`、`borrowing_status`、`note`）のスキーマ検証と、ハイブリッド基準による借用マスク生成。`group_id` は 06b と同じ規則で語形に展開する（06b パケットの 100 語形すべてで採番一致を確認） |
| `scripts/07_neighbor_net.R` | 在否行列 → 欠測を除いた Jaccard 距離 → `phangorn::neighborNet`、四つ組の Delta score と Q-residual（タクソン別・全体）。`--check-phangorn` で自前の Delta を `phangorn::delta.score` と照合する |
| `scripts/08_prepare_beast2_xml.py` | 同源セット在否行列（`data/derived/phase3/<tag>/matrix_*.tsv`）と BEAST2 XML（Stage 3A: A/B/C、Stage 3B: 3B、それぞれ sdollo / ctmc の計 8 本）を生成する |
| `scripts/09_evaluate_beast2_trees.py` | 2 チェーンの最小 ESS（Tracer 方式）、チェーン間のクレード事後確率差（最大差・ASDSF）、MCC 樹（節の高さはクレード高さの中央値）、参照樹との RF。判定基準は ESS ≥ 200 かつ最大差 ≤ 0.1 |
| `scripts/phase3_common.py` | 在否行列の作成、Newick の読み書き（BEAST の `[&…]` に対応）、split / RF、BEAST の NEXUS 樹ファイル読み込み |
| `notebooks/run_beast2_colab.ipynb` | Colab での手順: クローン、BEAST2・BEAGLE・Babel・BDSKY の導入、全 XML の事前確認、2 チェーン並列実行（Drive に直接書き出し、`-resume` 対応）、09 による診断、Drive への保存 |
| `data/phase3_tip_dates.csv` | 歴史変種の tip date の幅（暫定、§3） |
| `data/phase3_grambank_tip_map.csv` | Stage 3B のタクソン対応（Grambank 10 変種 ↔ leejaponic、`stage3b` 列で採否。確定仕様で 9 変種採用、§3・§10） |

---

## 3. 仕様上の判断（2026-12-12 に Gemini 検証の確定仕様を反映。変更履歴は §10）

指示文に定義がなかった項目は、次のように暫定的に決めた。いずれも CSV か CLI 引数で変更できる。

1. **Dataset の定義**（`08` の docstring と `xml_meta.json` に記録）
   - A: 専門家判定（全語形）。
   - B: 自動判定（`lexstat@0.65`、`runs=10000`）。
   - C: A に 06c のマスクを適用したもの（主解析）。
   - Stage 3B: C を Grambank 対応タクソンに絞り、Grambank 分割を足したもの。
2. **在否行列のコード化**
   - 変種がその概念の語形を1つも持たないときは、その概念の全列を `?` にする。
   - 語形があれば `1`、別セットの語形だけなら `0` にする。
   - マスクした語形だけで `1` になっていたセルは `?` にする（同じセルに未マスクの語形もあれば `1` のまま）。
   - 全変種で `1` が1つもない列は除く。
3. **Stage 3B のタクソン**（`data/phase3_grambank_tip_map.csv`）
   - Grambank の日琉語族 10 変種のうち **9 変種を採用**（確定仕様）。うち 7 変種は第1フェーズの対応をそのまま採用した。
   - 代表変種（**確定・維持**）:
     - `nucl1643` Japanese には本土 46 変種が集約されるため、Tokyo を代表にした。
     - `yaey1239` Yaeyama の候補 3 変種からは、Ishigaki を代表にした。
   - **`okin1246` Oki-No-Erabu は除外**（確定仕様）。leejaponic に対応する変種がなく語彙が全欠測になり、rogue taxon 化するおそれがあるため。旧方針（語彙全欠測の単独タクソン `GB_okin1246` として加える）は廃止した。CSV の `stage3b=no` で除外し、08 は対応のない変種が残っているとエラーで止まる。
   - Grambank 特徴は二値の 189 特徴を使う。多値の 6 特徴は除外し、9 変種すべてで欠測の特徴も除外した。189 のうち 9 変種間で変異があるのは 63（旧 10 変種では 64）。
4. **tip date**（`data/phase3_tip_dates.csv`、基準年は西暦 2000）
   - OldJapanese: 1200–1300 BP（奈良時代前後。**確定・維持**）。
   - MiddleJapanese: **350–650 BP**（**確定**。旧暫定値 400–1200 BP から変更）。出典確認の結果は §10.2。
   - XML では幅の中点を初期値とし、一様事前分布と `TipDatesRandomWalker` で推定する。
5. **ルート年代**: 一様分布 1300–6000 BP（`--root-lower` / `--root-upper`）。下限は OldJapanese の tip より古くなるように置いた。
6. **樹の事前分布**
   - **BEAST 自身が「BirthDeathGernhard08 は年代付き tip を扱えない」と警告した**ため、tip date を含む Stage 3A は BDSKY（1 区間）にした。tip date のない Stage 3B は Gernhard08（birthDiffRate ~ Uniform(0,1000)、relativeDeathRate ~ Uniform(0,1)）にした（`--tree-prior auto`）。
   - BDSKY の設定と事前分布:
     - rho = **0.25**（固定、`--bdsky-rho`。**確定**、旧暫定値 0.1）。感度比較用に rho = 0.1 / 0.3 の Dataset C の XML も生成する（`--rho-sensitivity`、既定 `0.1 0.3`）。
     - 以下の birth / death / sampling の事前分布は暫定のまま。
     - birthRate / deathRate: LogNormal(M=−6.9, S=2)。
     - samplingRate: Exponential(mean 1e-4)。
7. **モデルの細部**
   - sdollo: 上記テンプレートどおり、gamma なし。
   - ctmc（語彙）:
     - 置換モデルは二値 GeneralSubstitutionModel（rates 固定、頻度推定）＋ Gamma 4 カテゴリ。
     - 先頭に全 0 の列を1本加え、全欠如パターンの ascertainment 補正をかける。
     - ucldMean を LogNormal(M=−9.21, S=2) で推定する。
   - Grambank 分割:
     - 二値 CTMC（頻度推定、gamma なし、ascertainment 補正なし）。Grambank は変異のある特徴だけを選んだデータではないため。
     - 相対速度（`mutationRate.grambank`）は OneOnX 事前分布で推定する（Babel の SDollo テンプレートの MutationRatePrior と同じ形）。
   - 時計: UCLD（rateCategories 方式）。ucldStdev は Gamma(0.5396, 0.3819)（Babel 同梱 `testSDollo.xml` と同じ値）。
8. **ハイブリッドマスクの統計基準**（照合判定のない語形にだけ適用）。次をすべて満たす語形をマスクする。
   - スコアが全語形の上位 1%。
   - 分節数が 3 以上。
   - 歴史変種ではない。
   - f1 / f2 / f4 のうち 2 個以上が、その特徴の 90 パーセンタイル以上。
   - 第2フェーズで判明した、短語形と f5 / f3 にスコアが偏る問題を避けるための条件。`--mode annotation` を付けると照合判定だけでマスクを作る。

---

## 4. smoke 基準値（`tag=smoke_seed42`、入力は第2フェーズの smoke、Dataset B は `runs=100`）

### 4.1 06c（照合 CSV なし = 照合済みゼロ）

- 統計基準によるマスク: **13 / 11,363 語形**（12 同源セット）。
  - 内訳は Okinawa 5、Hateruma 2、ほか 6 変種が各 1。
  - 例: Okinawa `kubi`（首）、Kyoto / Kochi `hai`（灰）。一覧は `results/phase3/smoke_seed42/masked_forms.csv`。
- テスト用の入力（スクラッチのみ、コミットなし）で次を確認した。
  - 不正な真偽値、06b の採番にない `group_id`、キー欠落、重複行をエラーとして検出する。
  - 展開と優先順位が正しく働く（group 行 2 件と form 行 1 件 → マスク 3 語形、保持 5 語形）。

### 4.2 08（XML 12 本、`results/phase3/smoke_seed42/xml/`。2026-12-12 確定仕様で再生成）

| XML | タクソン | 語彙列 | Grambank 列 | tip date | 樹の事前分布 | rho |
|:---|---:|---:|---:|---:|:---|---:|
| stage3a_A / C (sdollo, ctmc) | 59 | 677 | – | 2 | BDSKY | 0.25 |
| stage3a_B (sdollo, ctmc) | 59 | 558 | – | 2 | BDSKY | 0.25 |
| stage3a_C_{sdollo,ctmc}_rho0.1 / _rho0.3（感度比較） | 59 | 677 | – | 2 | BDSKY | 0.1 / 0.3 |
| stage3b_3B (sdollo, ctmc) | **9** | 446 | 189 | 0 | Gernhard08 | – |

- 在否行列の `1` の割合と欠測割合:

  | 行列 | `1` の割合 | 欠測割合 |
  |:---|---:|---:|
  | A | 0.284 | 0.048 |
  | B | 0.345 | 0.047 |
  | C | 0.284 | 0.049 |
  | 3B 語彙 | 0.426 | 0.038 |
  | 3B Grambank | 0.242 | 0.181 |

- 再実行（`PYTHONHASHSEED=1`）で XML の sha256 がすべて一致した。

### 4.3 07（Neighbor-Net、約 100 秒）

| データ | タクソン | 列 | 平均 Delta | 平均 Q-residual | split 数 | phangorn 照合 |
|:---|---:|---:|---:|---:|---:|:---|
| A | 59 | 677 | 0.3477 | 0.0075 | 187 | 一致 |
| B | 59 | 558 | 0.3638 | 0.0092 | 194 | 一致 |
| C | 59 | 677 | 0.3478 | 0.0075 | 187 | 一致 |
| 3B 語彙 | 9 | 446 | 0.2030 | 0.0030 | 22 | 一致 |
| 3B Grambank | 9 | 189 | 0.4441 | 0.0528 | 22 | 一致 |

- タクソン別 Delta の上位は Shizuoka、Nagasaki、Hiroshima（A）。
- 3B は 2026-12-12 に沖永良部除外後の行列で smoke を再計算した（旧 3B Grambank: 10 タクソン、平均 Delta 0.4408、Q 0.0512、26 splits）。3B 語彙は旧版でも観測のない `GB_okin1246` を除いて計算していたため値は不変。07 の本番実行は Antigravity 担当。

### 4.4 BEAST2 短チェーン（公式 BEAST.base 2.7.7 のみ、200,000 ステップ × 2 チェーン、logEvery 1000）

| 解析 | 実行時間 / チェーン | End likelihood (seed 42 / 43) | 09: 最小 ESS | 最大クレード差 | 判定 |
|:---|---:|:---|---:|---:|:---|
| `stage3b_3B_ctmc`（本番と同じ XML、**9 タクソン版**、2026-12-12） | 約 4 秒 | −2251.13 / −2260.12 | 14.1 (freqParam.lex.2) | 0.050 | fail（ESS 不足。短チェーンのため想定どおり） |
| `stage3b_3B_ctmc`（旧 10 タクソン版、参考） | 9–10 秒 | −2285.89 / −2287.48 | 8.3 (ucldStdev) | 0.34 | fail |
| `stage3a_A_ctmc` の Gernhard08 変種（検証専用、コミットしていない） | 49–53 秒 | −7390.11 / −7420.84 | 3.2 | 1.00 | fail（同上） |

- 09 は、ESS をパラメータ別に、クレード比較を 35 / 606 行で、MCC 樹を `[&height, posterior]` 付きで、RF を第1フェーズの NJ 樹に対して出力した。どれも動作を確認済み。
- ESS の実装は、AR(1) 過程（φ = 0, 0.5, 0.9）で理論値 n(1−φ)/(1+φ) とほぼ一致することを確認した（19,511 / 6,744 / 995 vs 20,000 / 6,667 / 1,053）。

---

## 5. 本番実行手順

### 5.1 Antigravity（Mac mini、`~/.gemini/antigravity/scratch/comp-hist-ling`、`.venv`）

```bash
git fetch origin && git checkout phase3-phylogeny && git pull --rebase
# Grambank の値データ (51 MB、.gitignore 対象、languages.csv は既存と同一ハッシュ)
python data/fetch_grambank.py --with-values
# 06c: 照合 CSV が返ってきていれば results/phase2/annotated_borrowing_top100.csv に置く (無ければ統計基準のみ)
python scripts/06c_validate_and_mask.py --tag main_seed42
# 08: 本番入力 (runs=10000 の自動判定、main_seed42 の特徴量) で XML と在否行列
python scripts/08_prepare_beast2_xml.py --auto-tsv data/derived/autocog_runs10000_seed42.tsv --tag main_seed42
# 07: R と phangorn が必要 (install.packages("phangorn"))
Rscript scripts/07_neighbor_net.R --tag main_seed42 --datasets A,B,C,3B_lex,3B_gb --check-phangorn
git add results/phase3/main_seed42 && git commit -m "Phase 3: production inputs (main_seed42)" && git pull --rebase && git push
```

- 06c の既定の入力先は次のとおり。
  - `--features`: `data/derived/phase2/main_seed42/borrowing_features_all.tsv`
  - `--top100`: `results/phase2/main_seed42/borrowing_top100.csv`
- 照合 CSV が届いてから 06c と 08 を再実行すると、Dataset C と 3B の XML だけが変わる（A と B は変わらない）。

### 5.2 Colab（`notebooks/run_beast2_colab.ipynb`）

1. 「設定」セルの `XMLS` で実行する解析を選ぶ。既定は主解析の `stage3a_C_sdollo` だけ。
2. 非公開リポジトリなら、Colab のシークレットに読み取り専用の `GITHUB_TOKEN` を登録する。
3. 上から順に実行する。**事前確認セルで FAILED が出たら止めて、エラー全文を Claude Code に渡す。**
4. 2 チェーン（seed 42 / 43）を並列で実行する。出力は `MyDrive/comp-hist-ling/phase3_beast2/<TAG>/<xml>/seed<seed>/` に直接書き出す。接続が切れたら同じセルを再実行すると `-resume` で続きから走る。
5. 09 の結果が `…/<TAG>/eval/<xml>/` に保存される。`summary.json` の `pass` が false なら、`CHAIN_LENGTH` を増やして `-resume` する。

### 5.3 推奨する実行順

1. `stage3a_C_sdollo`（主解析）
2. `stage3a_C_ctmc`（モデル感度）
3. `stage3a_A_sdollo` / `stage3a_B_sdollo`（データ感度）
4. `stage3b_3B_sdollo` / `stage3b_3B_ctmc`

---

## 6. 所要時間の見積もり

- **計測値**（この環境、1 スレッド、BEAGLE なし）
  - Stage 3A の CTMC（59 タクソン、677 列）: 約 4.2 分 / 100 万ステップ。2,000 万ステップで **1 チェーン約 85 分**。
  - Stage 3B の CTMC: 約 0.8 分 / 100 万ステップ。2,000 万ステップで **約 16 分**。
- **未計測（Babel が必要）**: Stochastic Dollo（ALSTreeLikelihood）。CTMC より遅い可能性がある。事前確認セルの 2,000 ステップの所要時間から外挿すること。
- Colab 無料枠の連続実行上限（目安 12 時間）を超える場合は、`-resume` で分けて実行する。
- 06c は約 1 秒、08 は約 2 秒、07 は約 100 秒（5 データセット）。

---

## 7. 読むときの注意

- **Dollo と BDSKY の XML は、Colab の事前確認まで実行確認されていない**（§1.5）。
- **Stage 3A の短チェーン smoke は Gernhard08 変種で行った**。本番の BDSKY 版とは樹の事前分布だけが違う。
- tip date（OldJapanese 1200–1300 / MiddleJapanese 350–650 BP）、ルート年代 Uniform(1300, 6000) BP、rho = 0.25、3B の代表変種（Tokyo / Ishigaki）と沖永良部除外は**確定仕様**（§10）。BDSKY の birth / death / sampling の事前分布は暫定のまま。
- **分岐年代の絶対値は主結論にしない**。主結論はトポロジーとクレード事後確率。rho 感度比較（0.1 / 0.25 / 0.3）でもトポロジーとクレード事後確率の安定性を中心に見る。
- 07 の Q-residual は、上記の定義（正規化した距離での (S3−S2)²）で実装した。Delta は phangorn と一致したが、**SplitsTree の Q-residual との数値照合はしていない**。
- 09 の MCC 樹の節の高さは、そのクレードを含む樹での高さの中央値。TreeAnnotator の既定（common ancestor heights）とは異なる。必要なら TreeAnnotator でも作って比較する。
- smoke の Dataset B は `runs=100` の自動判定。本番は `runs=10000`。

---

## 8. 容量

- この環境の作業用一時領域（リポジトリ外）に、BEAST2 一式（展開後 252 MB）と、ビルドを試した Babel / BEASTLabs のソースを置いた。作業後に削除した。
- 2026-12-12 の確定仕様反映でも BEAST2 一式・smoke 出力・取得した sources.bib を一時領域に置き（計約 320 MB）、作業後に削除した。
- `data/grambank/cldf/values.csv` などを 51 MB 追加した（`.gitignore` 対象、100 MB 未満）。
- `results/phase3/smoke_seed42/` は 1.4 MB（コミット対象）、`data/derived/phase3/` は 1.4 MB（`.gitignore` 対象）。

---

## 9. Drive 進捗欄 貼り付け用文面

```text
[2026-12-12 Claude Code] 第3フェーズ 実装・短チェーンsmoke完了（phase3-phylogeny, seed=42, 本番MCMCは未実行）
- BEAST2実環境確認: 2.7.7(bioconda同一配布物, JRE17)で実行確認。Babel 0.4.2 / BDSKY 1.5.1 がCBAN上の2.7系最新。Stochastic DolloはBEAST.base MutationDeathModel + Babel ALSTreeLikelihood/AnyTipObservationProcess/MutationDeathType（クラス名・入力名をソースで確認）。BEAGLE 3.1.2(CPU, apt)認識確認
- 制約: GitHub Releases 403のためBabel/BDSKYを使うXMLはこの環境で実行未確認 → Colabノートブックに全XMLの2,000ステップ事前確認を組み込み
- 06c: 06bパケット返却CSV(form_id/group_id, mask_in_dataset_c)の検証とハイブリッドマスク。group_id採番は06bと100/100一致。照合ゼロ時の統計マスク13語形
- 07: Neighbor-Net(Jaccard)、Delta(phangornと完全一致)、Q-residual。平均Delta A 0.348 / B 0.364 / C 0.348
- 08: XML 8本（3A: A/B/C×Dollo/CTMC、3B: C+Grambank二値189特徴×Dollo/CTMC）、UCLD、BD(tip dateありはBDSKY: Gernhard08はBEASTが年代付きtip非対応と警告)、ルート一様1300–6000BP、2,000万ステップ
- 09: 最小ESS・チェーン間クレード差・MCC・RF。smoke(20万ステップ×2)で動作確認（3B CTMC 9–10秒/チェーン）
- 暫定値（要確認）: Dataset定義、tip date幅、ルート事前分布、BDSKY rho=0.1、3B代表変種 Tokyo/Ishigaki
```

追記用（2026-12-12 確定仕様反映）:

```text
[2026-12-12 Claude Code] 第3フェーズ 08 確定仕様反映（phase3-phylogeny, seed=42, 本番MCMCは未実行）
- MiddleJapanese tip date 400–1200 → 350–650 BP。leejaponic出典確認: MiddleJapanese 208語形の出典は全て「時代別国語大辞典 室町時代編」(三省堂2001)のみで平安期資料の混在なし（上限800BP条件も満たす）。OldJapanese 1200–1300 BP維持（出典: 上代編1967ほか）
- BDSKY rho 0.1 → 0.25。感度比較用に Dataset C の rho=0.1/0.3 XML（Dollo/CTMC 各2本）を追加 → XML計12本
- Stage 3B から沖永良部(okin1246)除外 → 3Bは9タクソン（語彙446列 + Grambank二値189特徴、変異63）。代表 Tokyo/Ishigaki維持
- 維持: Dataset A=専門家/B=lexstat@0.65/C=A+借用マスク(主解析)、ルート Uniform(1300,6000) BP。分岐年代の絶対値は主結論にせずトポロジーとクレード事後確率中心
- smoke: 12本とも重複ID・未解決参照なし、再実行でsha256一致。3B CTMC 20万×2チェーン（約4秒/チェーン、End lnL −2251.1/−2260.1、09動作確認）。3A(C, CTMC)の検証用Gernhard08変種でMiddleJapanese高さが350–650内（中央値522）に収まることを確認
- 06スコア設計所見: 上位100は32グループに集約、61_fog(32語形)と86_tongue(21)はそれぞれ単一同源セットの本土形 kiri / ʃita で、中世/上代日本語にも同形 → 継承形が「他地域に同形あり(f2)」と零過多分布の百分位化で押し上げられた可能性が高い。概念・同源セット単位の集約、零過多特徴の扱い見直し、f5の比重低下、短語形・機能語の別扱いを次フェーズで検討（06は未変更）
```

---

## 10. 確定仕様の反映（2026-12-12、Gemini「言語の木とAI検証」の検証結果）

### 10.1 変更点の一覧

| 項目 | 旧（暫定） | 新（確定） | 反映先 |
|:---|:---|:---|:---|
| MiddleJapanese tip date | 400–1200 BP | **350–650 BP** | `data/phase3_tip_dates.csv` |
| BDSKY rho | 0.1 | **0.25**（感度比較 0.1 / 0.3 を追加生成） | `08 --bdsky-rho`（既定値）、`--rho-sensitivity`（既定 `0.1 0.3`） |
| Stage 3B タクソン | 10（沖永良部を語彙全欠測の `GB_okin1246` として含む） | **9**（沖永良部 `okin1246` を除外） | `data/phase3_grambank_tip_map.csv` の新列 `stage3b`、08 |
| 3B 代表変種 | Tokyo / Ishigaki（要確認） | Tokyo / Ishigaki（**確定・維持**） | 同 CSV の status |

維持事項: Dataset A = 専門家判定 / B = `lexstat@0.65` / C = A に借用マスク（主解析）、OldJapanese 1200–1300 BP、ルート年代 Uniform(1300, 6000) BP。分岐年代の絶対値は主結論にせず、トポロジーとクレード事後確率を中心にする。

### 10.2 MiddleJapanese の出典確認（leejaponic）

- ローカルの `data/leejaponic/cldf/` には `sources.bib` がない（`cldf-metadata.json` は `"dc:source": "sources.bib"` を指す）。lexibank/leejaponic の `master` の `cldf/sources.bib` を作業用一時領域（リポジトリ外）に取得して照合した。`data/leejaponic/` は変更していない。
- `forms.csv` の `Source` 列:

  | 変種 | 語形数 | Source | sources.bib の書誌 |
  |:---|---:|:---|:---|
  | MiddleJapanese | 208 | `Muromachijidaigo2001`（のみ） | 室町時代語辞典編修委員会『時代別国語大辞典 室町時代編』三省堂, 2001 |
  | OldJapanese | 206 | `Jodaigojiten1967;YasumotoHonda1978` | 上代語辞典編修委員会『時代別国語大辞典 上代編』三省堂, 1967／安本・本田『日本語の誕生』大修館書店, 1978 |

- **結論**: MiddleJapanese の出典は室町時代編の 1 点のみで、**sources.bib 上は平安期の資料は混在していない**。室町期（おおむね西暦 1336–1573 年 = 664–427 BP）を中心に 350–650 BP（西暦 1350–1650 年）とする確定仕様と整合し、「平安期資料が混在していても上限 800 BP」の条件も満たす。
- 留意点: 辞書の見出し語が室町期以前の用例に基づく場合がありうるが、語形単位の用例年代は leejaponic に記録されていないため確認できない。この不確かさは 350–650 BP の一様事前分布の幅で吸収する扱いとする。

### 10.3 XML の差分（`tag=smoke_seed42`、旧 XML との diff で確認）

- Stage 3A（6 本とも）:
  - `tipDate.MiddleJapanese.distr`: `Uniform lower="400" upper="1200"` → `lower="350" upper="650"`。
  - tip 年代の初期値: `MiddleJapanese=800` → `MiddleJapanese=500`（幅の中点）。
  - `BDSKY.rho`: `0.1` → `0.25`。
  - それ以外の行は同一。
- 感度比較用 4 本を追加: `stage3a_C_{sdollo,ctmc}_rho0.1.xml` / `_rho0.3.xml`（rho の値だけが本体と異なる）。`xml_summary.csv` に `bdsky_rho` 列を追加した。
- Stage 3B（2 本）:
  - `GB_okin1246` の taxon、語彙 / Grambank の sequence、tip 年代の行を削除した。
  - `rateCategories` の次元: 18 → 16（枝数 2n−2）。
  - 語彙は 446 列で不変（沖永良部は全 `?` だったため）。Grambank は 189 特徴で不変、変異のある特徴は 64 → 63、欠測セルは 341 → 308。
- 検証:
  - 12 本すべて、XML として解析でき、重複 ID も未解決の参照（`idref` / `@id`）もない。
  - 同じ引数での再実行で、XML 12 本・行列・`xml_summary.csv` の sha256 がすべて一致した。

### 10.4 短チェーン smoke（BEAST 2.7.7 公式 BEAST.base、BEAGLE CPU、seed 42 / 43）

| 解析 | ステップ | 実行時間 / チェーン | End likelihood | 09 の結果 |
|:---|---:|---:|:---|:---|
| `stage3b_3B_ctmc`（本番と同一 XML、9 タクソン） | 200,000 × 2 | 約 4 秒 | −2251.13 / −2260.12 | 最小 ESS 14.1（freqParam.lex.2）、最大クレード差 0.050、ルート高さ中央値 2007 BP、RF（第1フェーズ NJ 樹、9 タクソン）4 / 12、fail（ESS 不足。短チェーンのため想定どおり） |
| `stage3a_C_ctmc` の Gernhard08 変種（検証専用、コミットしていない） | 200,000 × 1 | 17 秒 | −7404.49 | MiddleJapanese の高さ 355.2–650.0（中央値 521.9）、OldJapanese 1200.2–1299.9。tip 事前分布の logP = −5.7038 = −log(300) で、新しい幅が効いていることを確認 |

- 09 の出力は `results/phase3/smoke_seed42/eval/stage3b_3B_ctmc/` を上書きした。
- BDSKY と Babel を使う XML（Stage 3A 本体、全 sdollo）は、§1.5 のとおりこの環境では実行していない。Colab ノートブックの 2,000 ステップ事前確認で確認する。
- 07 の 3B smoke も 9 タクソンの行列で再計算した（§4.3）。

### 10.5 共有論点: 借用候補スコア（06）の設計についての所見（06 は変更・再実行していない）

確認に使ったデータ: `results/phase2/main_seed42/borrowing_top100.csv`（Antigravity の本番出力）、06b のパケット `docs/phase2_annotation_packet.md`、全語形の特徴量 `data/derived/phase2/smoke_seed42/borrowing_features_all.tsv`。全語形の特徴量は smoke のものしかこの環境にないため、分布に関する数値は smoke の値である。

1. **パケットの転記と実ファイルの食い違い**
   - 06b の出力（`docs/phase2_annotation_packet.md`）には `61_fog`（G30、32 語形）と `86_tongue`（G20、21 語形）が正しく載っている。`134_in` は 0 件。
   - したがって、Gemini の注記で「上位 100 は 133_at / 134_in に集中」とされた食い違いは、06b ではなく Gemini に渡した転記段階で生じたとみられる。照合のやり直しでは、パケットのファイル本体を渡すのが安全。
2. **61_fog・86_tongue への集中の解釈**
   - 61_fog の 32 語形は、すべて本土変種の `kiri`。専門家判定では単一の同源セット（cogid 538）に属し、スコアは全件 0.8584 で同じ。
   - 86_tongue の 21 語形は、すべて本土変種の `ʃita`（cogid 616）。スコアは 2 値（0.8537 / 0.8688）。
   - 上位 100 語形は 32 グループ（概念 × 同源セット）にまとまる。この 2 グループだけで 53 語形を占める。
   - 両グループとも歴史変種を含む: MiddleJapanese `kiri`、OldJapanese / MiddleJapanese `ʃita`。上代・中世から続く**本土の継承形である可能性が高く**、借用候補として上位に来るのは設計上の副作用とみる。
   - 押し上げの経路（61_fog の生値 → 百分位順位）:
     - f2 = 1.0（琉球側に同形または近い形がある）→ 0.945。
     - f3 = 0.27 → 0.80。全語形の 49% が f3 = 0 という零過多分布のため。
     - f4 = 0.22 → 0.86。
     - f5 = 0.07 → 0.81。全語形の 35% が f5 = 0 のため。
     - f1 は欠測で、平均から外れる。
   - つまり、**生値が小さくても、零過多分布を百分位順位にすると高順位になり**、f2 が満点の語形群がまとまって上がる。百分位はタイの語形に平均順位を与えるため、同じ同源セットの語形が同点で大量に並ぶ。
3. **f5（専門家判定と自動判定の不一致）の寄与**
   - smoke 全語形で f3 と f5 の Spearman 相関は 0.53。どちらも「その概念内で少数派の形」に反応し、情報が重複している。
   - 上位 100 では f5 の生値の平均は 0.285 と低い。一方、133_at の `ɴ` 群では 0.843 と高く、短語形では自動判定（LexStat）が不安定になる影響を強く受ける。
   - f5 は「同源判定の不確かさ」を測っており、借用の証拠とは性質が違う。スコアから外すか重みを下げ、別の注意フラグとして残す案を推奨する。
4. **機能語・短語形**
   - 上位 100 で分節数 ≤ 2 の語形は 12 件（`SHORT_FORM`）。最上位は 133_at の `ɴ`（1 分節、スコア 0.9749）。
   - 短語形では、正規化編集距離に基づく f2 と、自動判定に基づく f5 が偶然一致・不一致の影響を受けやすい。06c の統計マスクは分節数 ≥ 3 を条件にしているが、06 の順位付け自体にも、最小分節数か機能語概念（133_at、15_that、118_what、10_heshe など）の別枠化が必要。
5. **次フェーズへの提案（判断は次フェーズ）**
   - (a) 概念 × 同源セット単位に集約して順位付けする。グループの代表スコアに加え、構成語形数と歴史変種の有無を併記する。または、同一グループからの採用数に上限を設ける。
   - (b) 零過多の特徴（f3、f5）は百分位順位をやめ、生値かゼロ・非ゼロの二段階で扱う。
   - (c) f5 はスコアから外し、注意フラグにする。
   - (d) 分節数 ≤ 2 と機能語概念は、別リストで扱う。
   - (e) 歴史変種に同形がある同源セットは、「継承の可能性が高い」として減点するか、フラグを付ける。
   - いずれも 06 の再実行と 06b パケットの再生成を伴うため、今回は実施していない。

### 10.6 Antigravity の本番出力（`d621f7d`）との整合

- Antigravity は確定仕様の CSV を独自に反映し（`okin1246` 行の削除、MiddleJapanese 350–650 BP）、旧 08 に `--bdsky-rho 0.25` を指定して本番 XML 8 本（`results/phase3/main_seed42/`）を生成していた。
- 本コミットの rebase で 2 つの CSV が衝突した。本コミット版を採用した。
  - `okin1246` 行は残し、新列 `stage3b=no` で除外する（除外理由の記録を残すため）。
  - MiddleJapanese の basis は、§10.2 の出典確認に基づく記述にした。旧記述の「キリシタン資料等」は、leejaponic の sources.bib では確認できなかったため。
  - 値（350–650 BP、9 タクソン）は Antigravity 版と同じ。
- 新しい 08 で、本番入力（`masked_forms.csv` の 11 語形マスク）から Dataset A / C / 3B の XML を一時領域に生成し、`results/phase3/main_seed42/xml/` と照合した。**6 本すべて sha256 が一致**した。Dataset B は `autocog_runs10000_seed42.tsv` がこの環境にないため照合していない。Antigravity の本番出力は変更していない。
- rho 感度比較の XML（`stage3a_C_*_rho0.1/0.3.xml`）を本番入力で作るには、Mac mini で新しい 08 を `--tag main_seed42` で再実行する（既存 8 本は同一内容で再生成され、4 本が追加される。`xml_summary.csv` に `bdsky_rho` 列が加わる）。
