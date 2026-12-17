# 計算歴史言語学パイプライン：実在学術論文レビューと方法論マッピング

- **作成日**: 2026-12-14
- **検索ソース**: OpenAlex API（全 18 本の DOI・書誌・被引用数を実在確認済み）
- **共有 PDF フォルダ（Google Drive）**: `マイドライブ/５AI/計算歴史言語学パイプライン/papers/`（フォルダ ID: `1lBu4StDhmRLo0yxxlaIccye7y8gtV7zi`）
  - 他の AI（Claude Code / Gemini / はね）も Drive 経由で直接 PDF 本文を参照可能。ローカル容量保護（100 MB 制限）のため、PDF 本体はリポジトリには含めず Drive 共有フォルダで一元管理する。
- **書誌一覧 CSV**: `docs/references.csv`

---

## 1. 共有 PDF 保存済み論文（9 本、Drive `papers/` フォルダ）

| Key | 年 | DOI / URL | PDF サイズ | Drive リンク | 本プロジェクトでの位置づけ |
| :--- | :---: | :--- | ---: | :--- | :--- |
| `Robbeets_2021` | 2021 | `10.1038/s41586-021-04108-8` | 22.5 MB | [PDF](https://drive.google.com/file/d/1TIR7IO6l7UY2Oz52cBRPmf16gErnkKie/view) | 対照データ原典・トランスユーラシア論争の比較枠組み |
| `Skirgard_2023_Grambank` | 2023 | `10.1126/sciadv.adg6175` | 13.2 MB | [PDF](https://drive.google.com/file/d/1fP9O_hLSJjGCfz-HxVDlxBfaylddnbzc/view) | Stage 3B Grambank 構造特徴データベース原典 |
| `List_2022_Lexibank` | 2022 | `10.1038/s41597-022-01432-0` | 10.0 MB | [PDF](https://drive.google.com/file/d/1V-tws0VPxlIz0znwzEBSZ4GFR-gOpdDc/view) | Lexibank 標準語彙フォーマット・音素セグメント仕様 |
| `List_2017_PLOS` | 2017 | `10.1371/journal.pone.0170046` | 4.5 MB | [PDF](https://drive.google.com/file/d/1OervDFmxJZH1LJTsewqpqchuzRNECntE/view) | 自動同源語検出→系統樹再現のベンチマーク（Phase 1 比較基準） |
| `List_2019_CoPaR` | 2019 | `10.1162/coli_a_00344` | 1.1 MB | [PDF](https://drive.google.com/file/d/1eU3N94QG10w_06OF-ja_QF5pyE1zrOd-/view) | **CoPaR 原典**（Phase 2 音韻対応パターン抽出・未観測語形予測） |
| `Bouckaert_2019_BEAST25` | 2019 | `10.1371/journal.pcbi.1006650` | 1.0 MB | [PDF](https://drive.google.com/file/d/1u8UV_-0e2GT_ZzQBLJDOTomZhooHpaqd/view) | BEAST 2.5 プラットフォーム原典（Phase 3 Colab 実行基盤） |
| `Forkel_2018_CLDF` | 2018 | `10.1038/sdata.2018.205` | 1.0 MB | [PDF](https://drive.google.com/file/d/1qaJbbQPJGqsWMwj-amIcPXm7njseQxXF/view) | CLDF 基盤データモデル原典 |
| `List_2012_LexStat` | 2012 | [ACL Anthology](https://aclanthology.org/W12-0216.pdf) | 0.4 MB | [PDF](https://drive.google.com/file/d/12NzvED0P0KyLyrL4W5TFj7kf0CpG7CE9/view) | **LexStat 原典**（Phase 1 置換統計ベース同源語検出） |
| `Nicholls_Gray_2008` | 2008 | `10.1111/j.1467-9868.2007.00648.x` | 0.3 MB | [PDF](https://drive.google.com/file/d/1JtRsssgvwaCbS6IxzX8ItPC5WUdJDEiT/view) | **Stochastic Dollo 原典**（Stage 3A/3B 主解析置換モデル） |

---

## 2. DOI・OA URL 実在確認済み論文（9 本、書誌登録済み）

| Key | 年 | DOI / URL | 主な適用ポイント |
| :--- | :---: | :--- | :--- |
| `Lee_Hasegawa_2011` | 2011 | `10.1098/rspb.2011.0518` | `leejaponic` 原典。日琉祖語分岐年代（中央値約 2,182 BP）を Phase 3 BEAST2 結果の直接比較対象とする |
| `Pellard_2015` | 2015 | `10.1515/9781614511151.13` ([HAL](https://hal.science/hal-01289257)) | 琉球諸語の系統構造（北琉球 vs 南琉球、宮古・八重山・与那国）と音韻改新の標準参照枠組み |
| `List_Forkel_2022` | 2022 | `10.12688/openreseurope.13843.3` | 多言語語彙表からの自動借用検出。Phase 4 での `06` スコア再設計（`f5` 分離・集約ランキング）の直接根拠 |
| `Bryant_Moulton_2004` | 2004 | `10.1093/molbev/msh018` | Neighbor-Net 原典（Phase 3 `07_neighbor_net.R`） |
| `Holland_2002_Delta` | 2002 | `10.1093/oxfordjournals.molbev.a004030` | Delta score 原典（四つ組による樹状性定量化） |
| `Gray_2010_Shape` | 2010 | `10.1098/rstb.2010.0162` | Q-residual 原典。オーストロネシア・印欧語等との Delta / Q-residual 比較基準 |
| `Greenhill_2009_Borrowing` | 2009 | `10.1098/rspb.2008.1944` | 借用（水平伝播）がベイズ系統樹のトポロジー・分岐年代に及ぼす歪みをシミュレーション実証。借用率 15–20% 以下では主トポロジーが比較的頑健だが分岐年代は若返る傾向 → Dataset A vs C 比較の解釈指針 |
| `Stadler_2013_BDSKY` | 2013 | `10.1073/pnas.1207965110` | Birth-Death Skyline 原典（Stage 3A tip-dated 解析の樹事前分布、`rho` 感度分析の理論背景） |
| `Greenhill_2020_AnnRev` | 2020 | `10.1002/9781118732168.ch11` | ベイズ系統言語学の標準チェックリスト（ascertainment 補正、事前分布単独サンプリング、複数時計・置換モデル比較） |

---

## 3. 各論文から本プロジェクト（Phase 3〜4）への具体的適用指針

1. **Colab BEAST2 本番前の事前分布単独サンプリング（Greenhill 2020; Stadler 2013; 評価メモ M4 対応）**:
   - `OldJapanese` tip 上限（1,300 BP）と `rootAge` 下限（1,300 BP）が接しているため、本番前に `sampleFromPrior="true"` の短チェーンで実効事前分布（effective prior）の樹高・分岐年代分布を確認することが文献上の標準手順である。
2. **Dataset A vs C（借用マスク）の解釈指針（Greenhill et al. 2009; Gray et al. 2010）**:
   - Greenhill et al. (2009) は水平伝播が系統樹の分岐年代を若く歪める（root age underestimation）ことを示している。本プロジェクトの Stage 3A で `stage3a_A_sdollo` と `stage3a_C_sdollo` のルート年代・琉球分岐年代を比較する際の直接的な理論予測となる。
   - さらに Gray et al. (2010) の基準に照らすと、本土 49 変種の高い Delta（0.392）は方言連続体（dialect continuum）の波状伝播を反映する一方、琉球 10 変種（Delta 0.193）と Stage 3B 語彙（0.178）は強い分岐的進化を示す。
3. **Phase 4 借用検出スコア（`06`）再設計の根拠（List & Forkel 2022; List 2019）**:
   - List & Forkel (2022) は語族間・地域間の音韻対応逸脱と語彙分布を組み合わせる際、クラスタリング誤差（本プロジェクトの `f5`）ではなく、音韻対応モデル（CoPaR）と分布的非対称性に基づく候補抽出を推奨している。
4. **Lee & Hasegawa (2011) との再現・差異比較（Phase 3 ステップ4 評価項目）**:
   - Lee & Hasegawa (2011) は同じ 59 変種・210 概念で日琉祖語分岐年代を約 2,182 BP（弥生時代農耕拡散仮説と整合）と推定した。我々の Stage 3A（Stochastic Dollo + BDSKY `rho=0.25`, `MiddleJapanese` 350–650 BP 補正, 借用 16 語形マスク）で得られる分岐年代と主要クレード事後確率（琉球・北琉球・南琉球・宮古・八重山+与那国・八丈の位置づけ）を直接対照する。
