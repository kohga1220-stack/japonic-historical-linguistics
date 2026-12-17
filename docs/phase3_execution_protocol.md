# 第3フェーズ BEAST2 実行・収束判定・失敗時エスカレーションプロトコル

- **作成日**: 2026-12-14
- **対象ブランチ**: `phase3-phylogeny`（`--tag main_seed42`）
- **参照文献**: Bouckaert et al. (2019), Greenhill et al. (2009, 2020), Nicholls & Gray (2008), Stadler et al. (2013), Lee & Hasegawa (2011), Pellard (2015)（書誌・Drive PDF は `docs/literature_review.md`, `docs/references.csv`）

---

## 1. 主解析・副解析の優先順位と位置づけ

| 優先順 | 解析名 | 位置づけ | 比較目的 |
| :---: | :--- | :--- | :--- |
| **1 (主解析)** | `stage3a_C_sdollo` | Stage 3A 主解析（59 taxa, 677 列, ハイブリッド借用マスク 16 語形, BDSKY `rho=0.25`, `UpDownOperator`, `logEvery=5000`） | 日琉語族系統構造・琉球分岐・ルート年代の主推定 |
| **2 (モデル感度)** | `stage3a_C_ctmc` | 置換モデル対照（二値 CTMC + Gamma4 + ascertainment） | Stochastic Dollo 依存性の検証 |
| **3 (データ感度)** | `stage3a_A_sdollo` / `stage3a_B_sdollo` | 無マスク expert (A) / 自動同源語 `lexstat@0.65` (B) | 借用マスク効果（Greenhill 2009 予測：借用除去による年代・トポロジー変化）および自動パイプライン再現性の検証 |
| **4 (事前分布感度)** | `stage3a_C_sdollo_rho0.1` / `rho0.3` | BDSKY `rho` 感度（0.10 / 0.30） | `rho` 固定値が `birthRate`・`TreeHeight` を駆動していないかの確認 |
| **5 (探索的統合)** | `stage3b_3B_sdollo` / `ctmc` | 9 taxa 語彙 + Grambank 189 特徴（沖永良部語除外, Gernhard08） | 文法構造特徴追加による系統変動の探索（9 taxa のため単独結論には使わない） |

> **評価メモ H2 への位置づけ**: 5 件のアノテーションマスク（琉球 `boː` 4 件・多良間 `gomi` 1 件）は一次 CLDF 出典と語源辞典見出し語を `results/phase2/annotated_borrowing_top100.csv` に固定済み（具体頁番号は原典目視確認待ち）。主解析は 16 語形マスクの Dataset C としつつ、無マスク Dataset A との直接比較（および必要に応じた統計基準 11 語形版との対照）を必ず併記する。

---

## 2. 収束合格基準（v1 原案：v2.1 改訂版は §6.3 を参照）

> [!NOTE]
> 本節は v1 パイロット時点の原案履歴である。v2.1 再パイロットおよび本番 MCMC の現行有効基準（安全係数 1.5、本番 PSRF < 1.01、コア・クレード 8 系統、width_shrinkage ゲート組み込み、年代判定の参考扱い）は **§6.3（`phase3_repilot_v2.1_2026-12-14`）** を正とする。

すべての本番解析（2 チェーン: `seed 42 / 43`、burn-in 10% 既定・トレース確認により 10–25% 調整可）は以下をすべて満たすことを合格（`pass: true`）条件とする：

1. **ESS**: 各チェーン個別の全連続パラメータ最小 ESS **≥ 200**（および結合 ESS ≥ 200）。
2. **PSRF（Gelman–Rubin $\hat{R}$）**: 全連続パラメータの最大 PSRF **< 1.05**（`ess.csv` の `psrf` 列、`summary.json` の `max_psrf`）。
3. **トポロジー収束**: いずれかのチェーンで事後確率 ≥ 0.01 の全クレードについて、チェーン間事後確率差の最大値 **≤ 0.10**（補助指標: 0.1 以上のクレードの ASDSF）。
4. **Prior vs Posterior 確認（Greenhill et al. 2020）**: `--prior-log` による `prior_vs_posterior.csv` で、主要推定量（特に `TreeHeight`, `deathRate.SDollo`, `ucldStdev`）の 95% 区間幅が事前分布から実質的に収縮していること（`width_shrinkage > 0`）を確認し、事前分布が結論を駆動していないかを点検する。

---

## 3. パイロット（100 万ステップ）→ 本番（2,000 万ステップ）移行ゲート

本番 2,000 万ステップに入る前に、主解析 `stage3a_C_sdollo` のみ **2 チェーン並列 × 1,000,000 ステップ（`logEvery=500`）** のパイロットを Colab で実行し、以下を確認する：

1. **実測速度**: 2 チェーン並列（Colab 2 vCPU 競合込み）での 100 万ステップ実測時間から 2,000 万ステップ所要時間を再計算し、Colab 1 セッション（上限目安 12 時間）での完走可否と `-resume` 分割計画を確定する。
2. **ミキシング効率**: 100 万ステップ時点の `TreeHeight`・`deathRate.SDollo`・`posterior` の ESS 伸び率（ESS / 100 万ステップ）から、2,000 万ステップで最小 ESS ≥ 200 に到達する見込み（目安: 100 万ステップ時点で主要パラメータ ESS ≥ 15–20、あるいはトレースが定常状態へ移行）を確認する。
3. **事前分布単独サンプリング（20M ステップ）**: 本番同等の 20,000,000 ステップ（`logEvery=5000`）で取得した `stage3a_C_sdollo_prior_20M.log` と対照し、下限 1,300 BP 張り付きや事前分布異常がないことを最終確認する。

---

## 4. 失敗時・未収束時のエスカレーション手順

収束基準（ESS ≥ 200、PSRF < 1.05、最大クレード差 ≤ 0.10）を満たさない場合、以下の順序で段階的に対応し、**無断でモデルやデータを変えず各ステップのログを保存する**：

### Level 1：チェーン延長・burn-in 調整（モデル無変更）
- **条件**: トレースは単峰で緩やかに混ざっているが ESS が 50–199 帯、または初期 burn-in が長くて 10% では定常化前が混入している場合。
- **処置**:
  1. `09_evaluate_beast2_trees.py --burnin 0.2` または `0.25` で再評価。
  2. 不足する場合は、Drive 上の `.state` を用いて `-resume` で `CHAIN_LENGTH` を **20M → 40M**（最大 60M）へ延長。

### Level 2：オペレータ重み・スケール調整（モデル・事前分布は無変更）
- **条件**: 40M 延長後も特定パラメータ（例: `TreeHeight` / `deathRate.SDollo` / `ucldStdev` / `BDSKY.*`）のみ ESS < 100 または PSRF ≥ 1.05 が続く場合。
- **処置**:
  1. BEAST2 終了ログのオペレータ受理率（target 0.234 付近、許容 0.15–0.45）を確認し、逸脱したオペレータの `scaleFactor`・`weight` を調整（例: `sdolloUpDownOperator` の `weight` を `3.0 → 6.0`、あるいは `SubtreeSlide` `size` 調整）。
  2. 変更版 XML は別タグ（例: `main_seed42_opv2`）で保存し、100 万ステップパイロットを再実行して改善を数値確認してから本番へ戻る。

### Level 3：モデル・事前分布の簡略化（司令塔承認必須）
- **条件**: Level 2 でも 2 チェーンが異なる局所解へ分離（PSRF ≥ 1.10 または最大クレード差 > 0.20）する、あるいは `BDSKY.samplingRate` / `deathRate` の識別不能性が原因でチェーンが漂流する場合。
- **処置（司令塔承認のうえで実施）**:
  1. 識別不能パラメータの制約: `BDSKY.samplingRate` の事前分布をさらに情報的に絞る、または 2 歴史 tip のみを扱う固定値・感度解析へ切替。
  2. 時計モデルの感度比較: `UCRelaxedClockModel`（UCLD）に加え `StrictClockModel` を対照実行し、分岐順序と年代の頑健性を確認。
  3. 本土方言の網状性（Delta 0.392）がトポロジー収束を阻害している場合は、本土代表変種を絞ったサブセット（例: 琉球 10 + 本土主要方言群代表 10–15 + 歴史 2）での系統樹推定を副解析として追加。

---

## 5. 論文対照の事前固定評価項目（HARKing 防止）

本番完了後、`docs/progress_phase3_report.md` にて以下の事前定義項目を必ず報告する：

1. **日琉祖語分岐年代（`TreeHeight` 中央値・95% HPD）**: Lee & Hasegawa (2011) の中央値 **約 2,182 BP** との比較、および `prior_vs_posterior.csv` による実効事前分布からの収縮度。
2. **主要クレード事後確率（Pellard 2015 参照）**: 琉球諸語単系統、北琉球（名瀬・沖縄）、南琉球（宮古・八重山・与那国）、宮古（平良・池間・伊良部・多良間）、八重山＋与那国、八丈の位置づけ。
3. **借用マスク効果（Greenhill et al. 2009 予測検証）**: Dataset A（無マスク）vs Dataset C（16 語形マスク）でのルート年代差・琉球分岐年代差・MCC 樹間 RF 距離。
4. **本土方言の解釈境界**: Neighbor-Net（Delta `0.392`）を踏まえ、本土 49 方言内の低事後確率分岐は単一樹として断定せず網状構造と併読する。


---

## 6. v2 改訂仕様・再パイロット判定基準の事前登録（2026-12-14, Duet 案確定）

1M パイロット No-Go および 5 診断モデル結果を受け、再パイロット実行前に以下の改訂仕様と判定基準を事前登録（`docs/phase3_repilot_preregistration.json`）し、`scripts/09_evaluate_beast2_trees.py --prereg` へ実装した。

### 6.1 改訂モデル設定（`--tag repilot_v2_seed42`）
1. **時間尺度の固定**: 単位は年 BP（基準年 2000 CE、`date-backward`）、`OldJapanese = 1200–1300 BP`、`MiddleJapanese = 350–650 BP`、`rootAge = Uniform(1300, 6000)` 維持。`DeathRateSDolloPrior` を旧 `Exp(1.0e-4)` から `LogNormal(M=-8.5, S=1.0)`（中央値 `2.03e-4/yr`、95% CI `[2.86e-5, 1.44e-3]/yr`）へ改訂し、`RandomTree` 初期根高さを `2,500 BP` に設定。
2. **BDSKY パラメータ化点検・修正**: `BDSKYBirthRatePrior` / `BDSKYDeathRatePrior` を `LogNormal(M=-6.9, S=1.0)`（97.5% 点 `0.00715/yr`、旧 `S=2.0` の `0.0508/yr` 発散裾を遮断）へ改訂。`sdolloUpDownOperator`（`weight=5.0`）の `<up>` に `BDSKY.birthRate`・`BDSKY.deathRate`・`BDSKY.samplingRate` を追加して `Tree`（`<down>`）と次元整合連動。`rho=0.25` 固定（感度 `0.1 / 0.3`）。
3. **主モデル**: `stage3a_C_sdollo_strict.xml`（**厳格時計 `StrictClockModel` + SDollo**、Dataset C 16 語形マスク、59 taxa, 677 sites）。対照として Dataset A 版 `stage3a_A_sdollo_strict.xml` および `rho=0.1/0.3` 版を生成。
4. **感度分析モデル**: `stage3a_C_sdollo_ucld_reg.xml`（**正則化 UCLD + SDollo**: `ucldStdev` に `upper="0.5"`・`Exponential(mean=0.10)` を課し、旧 `Gamma` の `>1.0` 暴走・50 倍二峰性を遮断）。

### 6.2 事前登録 Go / No-Go 判定基準（再パイロット 5M ステップ × 2 チェーン、burn-in 25%）
1. **prior-only 確認**: 実行前に `sampleFromPrior="true"`（200 万ステップ）で両モデルの実効事前分布を確認し、`--prior-log` 比較で `TreeHeight`・`deathRate.SDollo` の区間幅収縮（`width_shrinkage > 0.10`）を検証。
2. **ESS・必要ステップ数**: 全連続パラメータの最小 ESS から外挿した ESS ≥ 200 必要長が **6,000 万ステップ以下**（5M 時点で `min_ess >= 17` 相当）かつ **最大 PSRF < 1.05**。
3. **事前指定コア・クレード収束（8 系統）**: `Ryukyuan_10`, `Northern_Ryukyuan_2`, `Southern_Ryukyuan_8`, `Miyako_4`, `Yaeyama_3`, `Yaeyama_Yonaguni_4`, `Non_Ryukyuan_49`, `Mainland_Modern_Excl_Hachijyo_46` についてチェーン間差最大値 **`<= 0.10`**（本土内部の網状細分クレードは記述指標として分離報告）。
4. **根年代の境界分離**: 事後 `TreeHeight` の 95% CI が下端 **`>= 1,350 BP`** かつ上端 **`<= 5,900 BP`** を満たせば `repilot_go_dated = true`。ESS・PSRF・コア・クレードは合格するが境界張り付きが残る場合は `repilot_go_topology_only = true` として「年代非解釈・樹形専用」へ明示的に切り替える。

### 6.3 事前登録追記（Amendment v2.1: 2026-12-14T03:50+09:00、Duet 指摘対応・再パイロット実行前）

元の v2 事前登録（§6.1–6.2、コミット `900267a`）の履歴を保持したまま、再パイロット実行前に以下の 5 点を追記・改訂し、`docs/phase3_repilot_preregistration.json`（バージョン `phase3_repilot_v2.1_2026-12-14`）および `scripts/09_evaluate_beast2_trees.py` へ反映した。

1. **UCLD 上限 `0.5` の撤廃**: `stage3a_C_sdollo_ucld_reg.xml` の `ucldStdev` から `upper="0.5"` を撤廃し、`lower="0.0"`・`Exponential(mean=0.10)` のソフト正則化のみを維持。
2. **外挿必要ステップ数の安全係数 `1.5`**: `safe_extrapolated_steps = chain_length * (200 / min_ess) * 1.5 <= 60,000,000`（5M 再パイロット時点で `min_ess >= 25.0` 相当）を再パイロット Go 条件とする。本番チェーン長は `min(60M, max(20M, ceil_5M(safe_extrapolated_steps)))` で決定。
3. **本番 PSRF 基準 `< 1.01`（再パイロット `< 1.05` と厳密分離）**:
   - 再パイロット Go 判定: `max_psrf < 1.05`（`repilot_psrf_pass`）
   - 本番 MCMC 収束判定: `max_psrf < 1.01`（`production_psrf_pass`）
4. **年代判定（`dating_interpretable` 等）の参考扱い化**: `TreeHeight` 95% CI（`[lo95, med, hi95]`）および下限 `< 1,350 BP`・上限 `> 5,900 BP` の張り付き有無は `dating_reference` として引き続き出力・報告するが、`repilot_go` の合否ゲートには含めない。
5. **`width_shrinkage` 判定の実装組み込み**: 対象パラメータ `TreeHeight` および `deathRate.SDollo` の双方が `width_shrinkage > 0.10` であることを `repilot_go` および `production_pass_core` の必須条件とする。`--prior-log` 未提供・欠損時は **fail-closed**（`width_shrinkage_pass = false`, `width_shrinkage_status = "FAIL_MISSING_PRIOR_LOG"`, `repilot_go = false`）とする。


### 6.4 事前登録追記（Amendment v2.2: 2026-12-14T12:15+09:00、D3 案 3-1・D2・D4 反映）

元の v2（`900267a`）および v2.1（`f74faac`）の履歴を保持したまま、5M 再パイロット No-Go・Duet 判定および D1 枝速度監査を踏まえて以下を追記した（数値閾値および中核クレード 8 系統の定義は v2.1 から無変更）：

1. **D3 案 3-1（`width_shrinkage` と境界張り付きの整合整理）**: `width_shrinkage > 0.10` ゲートの対象を非境界パラメータ（`deathRate.SDollo`）とし、`TreeHeight` の `width_shrinkage` は `dating_reference` 側へ移管。境界張り付き（`< 1,350 BP` または `> 5,900 BP`）時は **`TH_ws_valid = false`**（見かけの幅縮小として無効）と明示する。
2. **D2（`strict 20M × 2` 再確認準備）**: `stage3a_C_sdollo_strict.xml` について `seed 42–43`・`20,000,000` ステップ・`-resume` 分割対応（10M チャンク）の Colab ノートブックを準備（本実行は未開始）。
3. **D4（`ucld` MCMC 停止）**: D1 枝速度監査により、正則化 UCLD の崩壊原因は「琉球 singleton 集中」ではなく「本土 46 方言の 5–10 年バースト＋末端速度 1.6–2.9 化および上代日本語基底固定」と特定されたため、`ucld` の MCMC 実行は停止を維持。


### 6.5 事前登録追記（Amendment v2.3-DRAFT: 2026-12-14T20:50+09:00、本番準備・決定待ち）

`strict 20M × 2 (seed 42–43)` の結果（`min_ESS = 866`, `max_psrf = 1.0082 [likelihood]`, `core_max_diff = 0.0157`, `repilot_go = true`）と Duet 最終判定（**樹形のみ条件付き Go、年代は No-Go**）を受け、本番 MCMC 開始前の事前登録 v2.3 案を準備した（元の v2・v2.1・v2.2 履歴は保持、本番 MCMC は未開始）：

1. **解析スコープの正式限定**: 結論は **樹形および中核クレード事後確率のみ** とし、琉球と下位クレード（PP 0.998–1.0）を主所見、八重山＋与那国（~0.85）・本土 46 地点（~0.86）・八丈＋上代/中世日本語（0.72–0.75）は確率付きで報告。**本土内部の分岐順・根年代・進化速度は一切主張しない**。
2. **本番実行構成（決定待ち）**:
   - **案 A（Duet 推奨・事前登録準拠）**: 完全新規シード 4 本（`seed 101, 102, 103, 104`）× `20,000,000` ステップ（`logEvery = 2000`, `-resume` 10M チャンク分割、Colab 2 vCPU で約 11–14 時間）。
   - **案 B（既存流用）**: `seed 42–43` を含め `seed 44–45` を追加する場合は「結果を見た後の指定（post-hoc inclusion）」と明記。
3. **全トレース・山の切り替わり時点の必須報告**: `scripts/09_evaluate_beast2_trees.py` に `chain_trace_audit.csv` を追加し、burn-in 前を含む全チェーンの 4 分位尤度推移・若い山（`TreeHeight < 2,500 BP`）の最終出現ステップ・burn-in 境界までの余裕幅を自動出力する。
4. **必須開示事項（報告に必ず明記）**:
   - `strict 20M × 2` の最大 PSRF は **`1.0082`（`likelihood`）**（基準 `1.01` に対し余裕小）、`seed42` は約 `403 万` ステップまで若い山に滞在（25% burn-in = `500 万` まで余裕約 100 万ステップ）。
   - v2.2 での `TreeHeight` WS ゲート分離（`TH_ws_valid`）は **5M 結果を見た後の改訂**である。
   - D1 枝速度の負の相関（全体 $\rho = -0.4798$）は地域内では **本土 $\rho \approx 0.002$・琉球 $\rho \approx -0.40$** であり、**単独語彙集中仮説の棄却とは書けない**。
5. **感度分析の扱い**: Dataset A 無マスク版（`stage3a_A_sdollo_strict.xml`）を借用マスク頑健性の主要感度分析とし、`BDSKY rho=0.1/0.3` は年代非主張のため低優先、`ucld` は D4 停止継続、本土内部は Neighbor-Net（`Delta = 0.392`）を併置。


### 6.6 事前登録 v2.3 確定（`LOCKED_BEFORE_PRODUCTION`, 2026-12-14T21:02+09:00）

Duet 確定案（Drive `本番MCMC設計確定案_v2.3本文案つき_20261214.md`）に基づき、`docs/phase3_repilot_preregistration.json` を `phase3_production_v2.3_2026-12-14` / `LOCKED_BEFORE_PRODUCTION` へ正式確定した（過去履歴 v2・v2.1・v2.2・v2.3-DRAFT は無改変で保持）。

- **主解析 4 本**: `stage3a_C_sdollo_strict`（元 XML `sha256: a4ce7fc1e8500d7f412a29ecc84e9cfa69440d7d3414541b4194ea19dd38e1d9`）、新規 `seed 101, 102, 103, 104`、各 `20,000,000` ステップ、`logEvery = 2000`、`burnin = 0.25`（500 万）、`-resume` 10M チャンク。既存 `seed 42–43` は本番事後分布へ含めない。
- **事前のみ 1 本**: `seed 201`、`20,000,000` ステップ、`sampleFromPrior="true"`、`logEvery = 2000`（`TreeHeight`・`deathRate.SDollo` とも ESS ≥ 200、不足時は +10M 延長）。
- **感度分析 6 本（主解析合格後のみ実行）**: `stage3a_A_sdollo_strict`（`seed 301, 302`）、`stage3a_C_sdollo_strict_rho0.1`（`seed 401, 402`）、`stage3a_C_sdollo_strict_rho0.3`（`seed 501, 502`）、各 20M・`logEvery = 2000`・`burnin = 0.25`。`ucld` は D4 により停止継続。
- **実行用 XML 11 本**: `results/phase3/production_v2.3/xml/` に派生生成・全本構造検証済み（`results/phase3/production_v2.3/production_xml_manifest.csv`）。
- **本番用 Colab ノートブック**: `notebooks/prod_strict_20M_x4_resume_beast2_colab.ipynb`（事前のみ 1 本＋主解析 4 本＋感度 6 本＋sha256 照合＋`-resume` 追加ステップ仕様）。


### 6.7 v2.3 本番最終判定（開示 D-8・D-9）と S2 移行準備（2026-12-15）

Colab 本番 v2.3 全 4 鎖（`seed 101–104`、各 20M）は `min_ESS = 5.1`（`not_evaluable`）・`max_PSRF = 2.01`（Drive `japonic-historical-linguistics/phase3_phylogeny/prod_strict_20M_x4/summary.json`、および 4 鎖ログ再検証）により **完全不合格（主張なし・延長なし）** で閉鎖し、発見志向解析 **S2（モデル検証）** へ移行する（`docs/phase3_repilot_preregistration.json` の `AMEND-2026-12-15-v2.3-DISCLOSURE-D8-D9` として記録済み、過去版無改変）。**年代推定は一切主張せず、封印済み `NichiRyuuLex` は未開封を維持する。**

- **開示 D-8（v2.3 延長規則の不適用）**: v2.3 事前登録には `min_ESS < 200` かつ `max_PSRF > 1.01` 時の +10M 延長規則（上限 60M）が記載されていたが、本プロジェクトではこれを適用せず v2.3 本番を延長なしで閉鎖した。理由は、(1) `seed 102` が高尤度プラトー（約 `-8,691`）にあるのに対し `seed 101/103/104` が低尤度プラトー（約 `-8,706 〜 -8,710`）に滞留し、鎖間尤度差約 19・`max_PSRF = 2.01`・`min_ESS = 5.1` という多峰性による非収束であること、(2) K2/K4/K5 により旧モデル（`strict + SDollo + BDSKY`）自体のモデル不適合が確認済みであることの 2 点による。
- **開示 D-9（`seed 103・104` の停止指示後完了）**: `seed 103・104` は D1 停止指示前に Colab ランタイム上で開始されていた実行分がそのまま 20M まで完走したものである。意図的な継続実行ではなく、また結果を見てからの選別も行わず、4 鎖すべてを評価対象に含めたうえで旧設計の主張なし・延長なし・S2 移行を確定した。
- **S2 事前登録シード一覧（`docs/s2_seed_registry.json`）**: 既存使用済み・禁止シード（`42, 43, 101–105, 201, 601–604`）と一切重複しない合計 **50 個** の新規シードを事前固定・コミットした（重複 0 件を確認済み）。内訳は MCMC 用 **48 個**（8 条件 × 各 6 個の非連続ブロック：`701–706`, `711–716`, `721–726`, `731–736`, `741–746`, `801–806`, `811–816`, `821–826`；各ブロック間の `*07–*10` は未使用）＋ K5 相互照合用 **2 個**（`798`, `799`）。
- **S2-1 関門（K5 SDollo PPC シミュレータ相互照合）**: `scripts/12_k5_sdollo_ppc_simulator.py`（Antigravity 独立実装）と Duet `bundle/ppc_k5.py` を、`chain_seed105`（burn-in 25%, プール 7,501 樹）から同一の 50 樹（`pick_seed=799`）上で照合した（`results/discovery_s2/k5_crosscheck_50trees/k5_crosscheck_50trees.{csv,json}`）。
  - 樹パーサ・ノード数・枝長・`mu` 値：差分 **0 件**。
  - 同一 50 樹 × 10 反復（各 500 模擬、MC 誤差 SE ≈ 0.079 SD に抑制）：判定対象 7 統計量すべてで `|median_AG - median_Duet| <= 0.20 * SD` を達成（最大 **`0.1366 SD`**、`T6_d_OJ_Kyoto`）→ **S2-1 関門 PASS**。
  - 注記 1（MC 誤差）：50 樹 × 1 反復（独立 RNG 50 標本）では 2 つの標本中央値差の理論 MC SE 自体が $\sqrt{\pi/50}\,\text{SD} \approx 0.251\,\text{SD}$ となるため、`T3` (`0.316 SD`)・`T4a` (`0.237 SD`) が単発で 0.20 SD を超えたが、10 反復で完全に解消した。
  - 注記 2（欠測セル差 61 個）：BEAST2 実入力 `matrix_C.tsv`（`presence_matrix`）はマスク対象同源集合セルのみを `?` 化するため欠測 `1,952` セルであるのに対し、`ppc_k5.py` はフォーム除外後に概念存在表を構築するため単独語形マスク時に概念行全体が `?` となり欠測 `2,013` セル（+61 セル）。観測値差は最大 `0.0046`（`T4b`）、模擬中央値への影響は全指標 `<= 0.137 SD` で無視可能。
