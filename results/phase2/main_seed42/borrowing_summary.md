# 借用候補の順位付け (要文献確認リスト)

スコアは借用の判定ではない。文献照合の優先順位付けのための指標で、継承・方言接触・転写差・
同源判定の誤りでも高くなりうる。

- 入力: CoPaR Track1 minrefs=3 env=prosodic (05 tag=main_seed42)、自動判定 autocog_runs10000_seed42.tsv:lexstat@0.65
- 語形 11,363、スコア算出 11,356（特徴量3つ以上）、f1 算出 4,031

## 特徴量の要約

|       |   f1_corr_irregularity |   f2_cross_region_similarity |   f3_own_region_rarity |   f4_cogset_other_region_share |   f5_expert_auto_disagreement |
|:------|-----------------------:|-----------------------------:|-----------------------:|-------------------------------:|------------------------------:|
| count |               4031     |                    11324     |              11360     |                      11127     |                     11363     |
| mean  |                  0.212 |                        0.534 |                  0.16  |                          0.191 |                         0.075 |
| std   |                  0.365 |                        0.263 |                  0.273 |                          0.25  |                         0.188 |
| min   |                  0     |                        0     |                  0     |                          0     |                         0     |
| 25%   |                  0     |                        0.333 |                  0     |                          0.022 |                         0     |
| 50%   |                  0     |                        0.5   |                  0.021 |                          0.148 |                         0.01  |
| 75%   |                  0.333 |                        0.75  |                  0.191 |                          0.172 |                         0.046 |
| max   |                  1     |                        1     |                  1     |                          1     |                         0.967 |

## 特徴量間の Spearman 相関

|                              |   f1_corr_irregularity |   f2_cross_region_similarity |   f3_own_region_rarity |   f4_cogset_other_region_share |   f5_expert_auto_disagreement |
|:-----------------------------|-----------------------:|-----------------------------:|-----------------------:|-------------------------------:|------------------------------:|
| f1_corr_irregularity         |                   1    |                        -0.09 |                   0.08 |                           0.18 |                          0.05 |
| f2_cross_region_similarity   |                  -0.09 |                         1    |                  -0.31 |                           0.41 |                         -0.19 |
| f3_own_region_rarity         |                   0.08 |                        -0.31 |                   1    |                          -0.25 |                          0.39 |
| f4_cogset_other_region_share |                   0.18 |                         0.41 |                  -0.25 |                           1    |                         -0.21 |
| f5_expert_auto_disagreement  |                   0.05 |                        -0.19 |                   0.39 |                          -0.21 |                          1    |

## タグ件数 (全語形 / 上位100)

| candidate_layer_tag               |   all |   top100 |
|:----------------------------------|------:|---------:|
| auto_expert_disagreement          |  2283 |       73 |
| historical_variety                |   414 |        7 |
| irregular_correspondence          |   716 |       16 |
| mainland_form_close_to_ryukyu_set |    11 |        2 |
| no_strong_signal                  |  8126 |       18 |
| ryukyu_form_close_to_mainland_set |   209 |        9 |

## 上位20

|   rank | Language_ID    | Parameter_ID   | Value    |   borrowing_suspicion_score | candidate_layer_tag                                                  |
|-------:|:---------------|:---------------|:---------|----------------------------:|:---------------------------------------------------------------------|
|      1 | Chiba          | 133_at         | ɴ        |                      0.9749 | mainland_form_close_to_ryukyu_set;auto_expert_disagreement           |
|      2 | MiddleJapanese | 176_stickwood  | bau      |                      0.925  | irregular_correspondence;auto_expert_disagreement;historical_variety |
|      3 | Irafu          | 176_stickwood  | boː      |                      0.9214 | ryukyu_form_close_to_mainland_set;auto_expert_disagreement           |
|      4 | Ikema          | 133_at         | ɴ        |                      0.9206 | auto_expert_disagreement                                             |
|      5 | Hirara         | 133_at         | ɴ        |                      0.9206 | auto_expert_disagreement                                             |
|      6 | Tarama         | 133_at         | ɴ        |                      0.9206 | auto_expert_disagreement                                             |
|      7 | Irafu          | 133_at         | ɴ        |                      0.9206 | auto_expert_disagreement                                             |
|      8 | Hiroshima      | 178_dust       | gomi     |                      0.9178 | irregular_correspondence;auto_expert_disagreement                    |
|      9 | Ikema          | 24_lightening  | ɴnabikai |                      0.911  | ryukyu_form_close_to_mainland_set;auto_expert_disagreement           |
|     10 | Naze           | 176_stickwood  | boː      |                      0.9008 | ryukyu_form_close_to_mainland_set;irregular_correspondence           |
|     11 | Ishigaki       | 176_stickwood  | boː      |                      0.9008 | ryukyu_form_close_to_mainland_set;irregular_correspondence           |
|     12 | OldJapanese    | 94_tosit       | wiru     |                      0.8996 | auto_expert_disagreement;historical_variety                          |
|     13 | Miyazaki       | 127_tohit      | kurasuru |                      0.8993 | irregular_correspondence;auto_expert_disagreement                    |
|     14 | Kagoshima      | 150_tovomit    | aguQ     |                      0.8988 | auto_expert_disagreement                                             |
|     15 | Yonaguni       | 6_new          | atarasaɴ |                      0.896  | irregular_correspondence;auto_expert_disagreement                    |
|     16 | Tarama         | 178_dust       | gomi     |                      0.8954 | ryukyu_form_close_to_mainland_set;auto_expert_disagreement           |
|     17 | OldJapanese    | 15_that        | kare     |                      0.8941 | auto_expert_disagreement;historical_variety                          |
|     18 | Okinawa        | 176_stickwood  | boː      |                      0.8938 | ryukyu_form_close_to_mainland_set                                    |
|     19 | Hachijyo       | 64_toeat       | kamu     |                      0.893  | auto_expert_disagreement                                             |
|     20 | Naze           | 64_toeat       | kamjuɴ   |                      0.893  | auto_expert_disagreement                                             |
