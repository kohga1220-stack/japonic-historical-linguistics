# 借用候補の順位付け (要文献確認リスト)

スコアは借用の判定ではない。文献照合の優先順位付けのための指標で、継承・方言接触・転写差・
同源判定の誤りでも高くなりうる。

- 入力: CoPaR Track1 minrefs=3 env=prosodic (05 tag=smoke_seed42)、自動判定 autocog_runs100_seed42.tsv:lexstat@0.65
- 語形 11,363、スコア算出 11,356（特徴量3つ以上）、f1 算出 4,031

## 特徴量の要約

|       |   f1_corr_irregularity |   f2_cross_region_similarity |   f3_own_region_rarity |   f4_cogset_other_region_share |   f5_expert_auto_disagreement |
|:------|-----------------------:|-----------------------------:|-----------------------:|-------------------------------:|------------------------------:|
| count |               4031     |                    11324     |              11360     |                      11127     |                     11363     |
| mean  |                  0.212 |                        0.534 |                  0.16  |                          0.191 |                         0.092 |
| std   |                  0.365 |                        0.263 |                  0.273 |                          0.25  |                         0.206 |
| min   |                  0     |                        0     |                  0     |                          0     |                         0     |
| 25%   |                  0     |                        0.333 |                  0     |                          0.022 |                         0     |
| 50%   |                  0     |                        0.5   |                  0.021 |                          0.148 |                         0.017 |
| 75%   |                  0.333 |                        0.75  |                  0.191 |                          0.172 |                         0.071 |
| max   |                  1     |                        1     |                  1     |                          1     |                         0.978 |

## 特徴量間の Spearman 相関

|                              |   f1_corr_irregularity |   f2_cross_region_similarity |   f3_own_region_rarity |   f4_cogset_other_region_share |   f5_expert_auto_disagreement |
|:-----------------------------|-----------------------:|-----------------------------:|-----------------------:|-------------------------------:|------------------------------:|
| f1_corr_irregularity         |                   1    |                        -0.09 |                   0.08 |                           0.18 |                          0.01 |
| f2_cross_region_similarity   |                  -0.09 |                         1    |                  -0.31 |                           0.41 |                         -0.27 |
| f3_own_region_rarity         |                   0.08 |                        -0.31 |                   1    |                          -0.25 |                          0.53 |
| f4_cogset_other_region_share |                   0.18 |                         0.41 |                  -0.25 |                           1    |                         -0.43 |
| f5_expert_auto_disagreement  |                   0.01 |                        -0.27 |                   0.53 |                          -0.43 |                          1    |

## タグ件数 (全語形 / 上位100)

| candidate_layer_tag               |   all |   top100 |
|:----------------------------------|------:|---------:|
| auto_expert_disagreement          |  2244 |       88 |
| historical_variety                |   414 |        7 |
| irregular_correspondence          |   716 |       27 |
| mainland_form_close_to_ryukyu_set |    11 |        5 |
| no_strong_signal                  |  8191 |        0 |
| ryukyu_form_close_to_mainland_set |   209 |       13 |

## 上位20

|   rank | Language_ID    | Parameter_ID             | Value    |   borrowing_suspicion_score | candidate_layer_tag                                                                 |
|-------:|:---------------|:-------------------------|:---------|----------------------------:|:------------------------------------------------------------------------------------|
|      1 | Chiba          | 133_at                   | ɴ        |                      0.9736 | mainland_form_close_to_ryukyu_set;auto_expert_disagreement                          |
|      2 | MiddleJapanese | 176_stickwood            | bau      |                      0.9239 | irregular_correspondence;auto_expert_disagreement;historical_variety                |
|      3 | Irafu          | 176_stickwood            | boː      |                      0.921  | ryukyu_form_close_to_mainland_set;auto_expert_disagreement                          |
|      4 | Ikema          | 133_at                   | ɴ        |                      0.9193 | auto_expert_disagreement                                                            |
|      5 | Irafu          | 133_at                   | ɴ        |                      0.9193 | auto_expert_disagreement                                                            |
|      6 | Tarama         | 133_at                   | ɴ        |                      0.9193 | auto_expert_disagreement                                                            |
|      7 | Hirara         | 133_at                   | ɴ        |                      0.9193 | auto_expert_disagreement                                                            |
|      8 | Hiroshima      | 178_dust                 | gomi     |                      0.9162 | irregular_correspondence;auto_expert_disagreement                                   |
|      9 | Akita          | 21_painfulsick           | jamu     |                      0.9077 | mainland_form_close_to_ryukyu_set;irregular_correspondence;auto_expert_disagreement |
|     10 | Ikema          | 24_lightening            | ɴnabikai |                      0.9064 | ryukyu_form_close_to_mainland_set;auto_expert_disagreement                          |
|     11 | Miyazaki       | 127_tohit                | kurasuru |                      0.9055 | irregular_correspondence;auto_expert_disagreement                                   |
|     12 | Kagoshima      | 150_tovomit              | aguQ     |                      0.898  | auto_expert_disagreement                                                            |
|     13 | OldJapanese    | 94_tosit                 | wiru     |                      0.8966 | auto_expert_disagreement;historical_variety                                         |
|     14 | MiddleJapanese | 172_toswell              | Fukuragu |                      0.8942 | auto_expert_disagreement;historical_variety                                         |
|     15 | Tarama         | 178_dust                 | gomi     |                      0.8938 | ryukyu_form_close_to_mainland_set;auto_expert_disagreement                          |
|     16 | OldJapanese    | 15_that                  | kare     |                      0.8924 | auto_expert_disagreement;historical_variety                                         |
|     17 | Yonaguni       | 6_new                    | atarasaɴ |                      0.8903 | irregular_correspondence;auto_expert_disagreement                                   |
|     18 | Ishigaki       | 90_toknowbeknowledgeable | ʃiɴ      |                      0.8878 | irregular_correspondence;auto_expert_disagreement                                   |
|     19 | Naze           | 118_what                 | dïɴ      |                      0.8877 | auto_expert_disagreement                                                            |
|     20 | Yonaguni       | 174_old                  | Furumunu |                      0.886  | irregular_correspondence;auto_expert_disagreement                                   |
