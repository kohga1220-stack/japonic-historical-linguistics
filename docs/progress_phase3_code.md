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
| `data/phase3_grambank_tip_map.csv` | Stage 3B のタクソン対応（Grambank 10 変種 ↔ leejaponic、暫定、§3） |

---

## 3. 仕様上の判断（暫定値は はね / Gemini の確認待ち）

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
   - Grambank の日琉語族 10 変種を対応させる。うち 7 変種は第1フェーズの対応をそのまま採用した。
   - **要確認 2 件**:
     - `nucl1643` Japanese には本土 46 変種が集約されるため、Tokyo を暫定代表にした。
     - `yaey1239` Yaeyama の候補 3 変種からは、Ishigaki を暫定代表にした。
   - `okin1246` Oki-No-Erabu は leejaponic に対応する変種がないため、語彙が全欠測の単独タクソン `GB_okin1246` として加えた。
   - Grambank 特徴は二値の 189 特徴を使う。多値の 6 特徴は除外し、10 変種すべてで欠測の特徴も除外した。189 のうち 10 変種間で変異があるのは 64。
4. **tip date**（`data/phase3_tip_dates.csv`、基準年は西暦 2000）
   - OldJapanese: 1200–1300 BP（奈良時代前後）。
   - MiddleJapanese: 400–1200 BP（中古〜中世をまとめた広い幅）。
   - **どちらも時代区分の一般的な境界にもとづく暫定値で、leejaponic の出典資料の年代は文献確認（Gemini）待ち。**
   - XML では幅の中点を初期値とし、一様事前分布と `TipDatesRandomWalker` で推定する。
5. **ルート年代**: 一様分布 1300–6000 BP（`--root-lower` / `--root-upper`）。下限は OldJapanese の tip より古くなるように置いた。
6. **樹の事前分布**
   - **BEAST 自身が「BirthDeathGernhard08 は年代付き tip を扱えない」と警告した**ため、tip date を含む Stage 3A は BDSKY（1 区間）にした。tip date のない Stage 3B は Gernhard08（birthDiffRate ~ Uniform(0,1000)、relativeDeathRate ~ Uniform(0,1)）にした（`--tree-prior auto`）。
   - BDSKY の設定と事前分布（**暫定・感度確認の対象**）:
     - rho = 0.1（固定、`--bdsky-rho`）。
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

### 4.2 08（XML 8 本、`results/phase3/smoke_seed42/xml/`）

| XML | タクソン | 語彙列 | Grambank 列 | tip date | 樹の事前分布 |
|:---|---:|---:|---:|---:|:---|
| stage3a_A / C (sdollo, ctmc) | 59 | 677 | – | 2 | BDSKY |
| stage3a_B (sdollo, ctmc) | 59 | 558 | – | 2 | BDSKY |
| stage3b_3B (sdollo, ctmc) | 10 | 446 | 189 | 0 | Gernhard08 |

- 在否行列の `1` の割合と欠測割合:

  | 行列 | `1` の割合 | 欠測割合 |
  |:---|---:|---:|
  | A | 0.284 | 0.048 |
  | B | 0.345 | 0.047 |
  | C | 0.284 | 0.049 |
  | 3B 語彙 | 0.383 | 0.134 |
  | 3B Grambank | 0.240 | 0.180 |

- 再実行（`PYTHONHASHSEED=1`）で XML の sha256 がすべて一致した。

### 4.3 07（Neighbor-Net、約 100 秒）

| データ | タクソン | 列 | 平均 Delta | 平均 Q-residual | split 数 | phangorn 照合 |
|:---|---:|---:|---:|---:|---:|:---|
| A | 59 | 677 | 0.3477 | 0.0075 | 187 | 一致 |
| B | 59 | 558 | 0.3638 | 0.0092 | 194 | 一致 |
| C | 59 | 677 | 0.3478 | 0.0075 | 187 | 一致 |
| 3B 語彙 | 9 | 446 | 0.2030 | 0.0030 | 22 | 一致 |
| 3B Grambank | 10 | 189 | 0.4408 | 0.0512 | 26 | 一致 |

- タクソン別 Delta の上位は Shizuoka、Nagasaki、Hiroshima（A）。
- 3B 語彙では、観測のない `GB_okin1246` を除いて計算した。

### 4.4 BEAST2 短チェーン（公式 BEAST.base 2.7.7 のみ、200,000 ステップ × 2 チェーン、logEvery 1000）

| 解析 | 実行時間 / チェーン | End likelihood (seed 42 / 43) | 09: 最小 ESS | 最大クレード差 | 判定 |
|:---|---:|:---|---:|---:|:---|
| `stage3b_3B_ctmc`（本番と同じ XML） | 9–10 秒 | −2285.89 / −2287.48 | 8.3 (ucldStdev) | 0.34 | fail（短チェーンのため想定どおり） |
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
- **tip date、ルート年代、BDSKY の rho と事前分布、3B の代表変種（Tokyo / Ishigaki）は暫定値**。文献確認後に CSV と CLI 引数で更新し、08 を再実行する。
- 07 の Q-residual は、上記の定義（正規化した距離での (S3−S2)²）で実装した。Delta は phangorn と一致したが、**SplitsTree の Q-residual との数値照合はしていない**。
- 09 の MCC 樹の節の高さは、そのクレードを含む樹での高さの中央値。TreeAnnotator の既定（common ancestor heights）とは異なる。必要なら TreeAnnotator でも作って比較する。
- smoke の Dataset B は `runs=100` の自動判定。本番は `runs=10000`。

---

## 8. 容量

- この環境の作業用一時領域（リポジトリ外）に、BEAST2 一式（展開後 252 MB）と、ビルドを試した Babel / BEASTLabs のソースを置いた。作業後に削除した。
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
