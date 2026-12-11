# Glottocode 診断と Grambank 階層マッピング

- leejaponic 変種: 59 / Grambank 日琉語族変種: 10
- 原データの Glottocode が Grambank と完全一致: 3 変種

## 不整合

| Language_ID    | original_glottocode   | original_family   | issues               | correction_status   | used_glottocode   |
|:---------------|:----------------------|:------------------|:---------------------|:--------------------|:------------------|
| MiddleJapanese |                       |                   | missing_glottocode   | no_code             |                   |
| Aichi          | gifu1238              | Japonic           | duplicate_glottocode | unresolved          | gifu1238          |
| Gifu           | gifu1238              | Japonic           | duplicate_glottocode | unresolved          | gifu1238          |
| Hokkaido       | hokk1243              | Ainu              | family=Ainu          | corrected           | hokk1249          |
| Kagoshima      | nort2935              | Japonic           |                      | corrected           | sats1241          |
| Nara           |                       |                   | missing_glottocode   | parent_level        | kink1238          |

## マッピング種別 (修正表適用後)

| match_type       |   n_varieties |
|:-----------------|--------------:|
| exact            |             3 |
| descendant       |             1 |
| descendant_multi |             0 |
| ancestor         |            48 |
| relative         |             4 |
| relative_multi   |             0 |
| none             |             3 |

## Grambank 変種ごとの対応 leejaponic 変種数

| grambank_glottocode   |   n_varieties |
|:----------------------|--------------:|
| nucl1643              |            46 |
| yaey1239              |             3 |
| sout2954              |             1 |
| cent2126              |             1 |
| ogam1239              |             1 |
| ikem1234              |             1 |
| irab1238              |             1 |
| tara1319              |             1 |
| yona1241              |             1 |

注: ancestor 対応 (例: 本土方言 → nucl1643 Japanese) は粒度が粗く、
Grambank の値は対応する全 leejaponic 変種で同一になる。文法特徴の変種間差は検出できない。
relative 対応は姉妹・いとこ関係の代理であり、同一変種のデータではない。

## 対応なし・近縁対応の内訳

| Language_ID    | used_glottocode   | match_type   | grambank_glottocode   | lca      |   lca_depth |
|:---------------|:------------------|:-------------|:----------------------|:---------|------------:|
| MiddleJapanese |                   | none         |                       | nan      |         nan |
| OldJapanese    | oldj1239          | none         |                       | nan      |         nan |
| Aomori         | tsug1237          | relative     | nucl1643              | hons1234 |           3 |
| Hachijyo       | hach1239          | relative     | nucl1643              | hons1234 |           3 |
| Kagoshima      | sats1241          | none         |                       | nan      |         nan |
| Naze           | naze1238          | relative     | sout2954              | oshi1235 |           6 |
| Hirara         | miya1260          | relative     | ogam1239              | cent2327 |           5 |
