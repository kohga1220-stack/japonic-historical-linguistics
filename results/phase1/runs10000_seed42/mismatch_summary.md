# 不一致分析 (lexstat@0.65, tag=runs10000_seed42)

- 同一概念内の語形ペア: 327,265 / 不一致: 23,628 (7.22%)
- Type A 過剰統合 / Type B 過小統合 / Type C 部分同源・複合語疑い (発見的判定、direction に元方向)

## 種別

| type   |     n |
|:-------|------:|
| B      | 11396 |
| A      |  9876 |
| C      |  2356 |

## Type C の内訳 (元方向 × 理由)

|                                              |   n |
|:---------------------------------------------|----:|
| ('over_merge', 'containment')                |  94 |
| ('over_merge', 'shared_prefix+length_diff')  | 372 |
| ('over_merge', 'shared_suffix+length_diff')  | 720 |
| ('under_merge', 'containment')               | 112 |
| ('under_merge', 'shared_prefix+length_diff') | 919 |
| ('under_merge', 'shared_suffix+length_diff') | 139 |

## 地域ペア層 × 種別

| region_stratum    |    A |    B |    C |   total |
|:------------------|-----:|-----:|-----:|--------:|
| mainland-mainland | 3702 | 5758 | 1394 |   10854 |
| mainland-ryukyu   | 5761 | 4998 |  835 |   11594 |
| ryukyu-ryukyu     |  413 |  640 |  127 |    1180 |

## 概念変異度 K 層 × 種別

| K_stratum   |    A |    B |    C |   total |
|:------------|-----:|-----:|-----:|--------:|
| K1-2        |  877 | 5102 |  519 |    6498 |
| K3-5        | 5771 | 5136 | 1377 |   12284 |
| K6+         | 3228 | 1158 |  460 |    4846 |

## 不一致の多い概念 (上位15)

| concept         |   A |   B |   C |   total |
|:----------------|----:|----:|----:|--------:|
| 133_at          | 816 |  73 |   0 |     889 |
| 1_green         |   0 | 868 |   0 |     868 |
| 204_good        |   1 | 785 |   2 |     788 |
| 33_tail         |   4 | 646 |   5 |     655 |
| 27_toplant      | 353 | 188 |  75 |     616 |
| 49_tocount      | 327 |   9 | 171 |     507 |
| 57_yellow       |  35 | 356 | 109 |     500 |
| 10_heshe        | 201 | 288 |   2 |     491 |
| 44_tobuy        |   0 | 490 |   0 |     490 |
| 24_lightening   |   4 | 465 |   8 |     477 |
| 96_narrow       | 441 |   0 |   0 |     441 |
| 45_tosniffsmell | 252 |   7 | 180 |     439 |
| 119_who         | 161 | 123 | 145 |     429 |
| 16_tosay        |  11 | 402 |   2 |     415 |
| 178_dust        | 413 |   0 |   0 |     413 |
