# 第2フェーズ 質的照合・アノテーション用パケット

- **生成元**: `results/phase2/main_seed42/`（`minrefs=3`, `env=prosodic`, `seed=42`）
- **第1部**: Track1 上位 50 パターン（うち `HIGH_GAP`: 12 件、代表語形紐づけ: 50/50 件）
- **第2部**: 上位 100 借用候補 → **32 グループ**（`Parameter_ID × cogid`）、事前フラグ `SHORT_FORM`: 12 件 / `HISTORICAL`: 7 件

## 第1部: Track1（専門家判定）上位50音韻対応パターン（`minrefs=3`, `env=prosodic`）

- `high_gap` はサイト内非欠損反射のうちギャップ `-` が 50% 超のパターンを示す事前フラグ。
- 代表反射略号: `OJ`=OldJapanese, `Tky`=Tokyo, `Kyt`=Kyoto, `Kgs`=Kagoshima, `Naz`=Naze, `Okn`=Okinawa, `Hir`=Hirara, `Ish`=Ishigaki, `Yon`=Yonaguni。
- 各パターンの代表語形は、当該パターンに属する同源セットから最大 5 概念（3〜5 件）を抽出。

### 1.1 上位50パターン要約表

| rank | struc | n_sites | n_cogsets | gap_rate | flag | reflex_summary | 代表9地点反射 |
|---:|:---:|---:|---:|---:|:---|:---|:---|
| 1 | `X` | 69 | 69 | 0.000 |  | `a:59` | `OJ:a / Tky:a / Kyt:a / Kgs:a / Naz:a / Okn:a / Hir:a / Ish:a / Yon:a` |
| 2 | `N` | 45 | 45 | 0.898 | HIGH_GAP | `-:53 | ɴ:6` | `OJ:- / Tky:- / Kyt:- / Kgs:- / Naz:ɴ / Okn:ɴ / Hir:- / Ish:ɴ / Yon:ɴ` |
| 3 | `Y` | 32 | 27 | 0.000 |  | `a:59` | `OJ:a / Tky:a / Kyt:a / Kgs:a / Naz:a / Okn:a / Hir:a / Ish:a / Yon:a` |
| 4 | `X` | 30 | 30 | 0.000 |  | `o:48 | u:10 | ö:1` | `OJ:ö / Tky:o / Kyt:o / Kgs:o / Naz:u / Okn:u / Hir:u / Ish:u / Yon:u` |
| 5 | `B` | 30 | 29 | 0.017 |  | `r:54 | m:4 | -:1` | `OJ:r / Tky:r / Kyt:r / Kgs:r / Naz:r / Okn:r / Hir:m / Ish:r / Yon:-` |
| 6 | `Z` | 24 | 24 | 0.017 |  | `u:58 | -:1` | `OJ:u / Tky:u / Kyt:u / Kgs:- / Naz:u / Okn:u / Hir:u / Ish:u / Yon:u` |
| 7 | `A` | 22 | 22 | 0.000 |  | `n:59` | `OJ:n / Tky:n / Kyt:n / Kgs:n / Naz:n / Okn:n / Hir:n / Ish:n / Yon:n` |
| 8 | `A` | 22 | 22 | 0.000 |  | `k:58 | h:1` | `OJ:k / Tky:k / Kyt:k / Kgs:k / Naz:k / Okn:h / Hir:k / Ish:k / Yon:k` |
| 9 | `A` | 20 | 20 | 0.000 |  | `m:59` | `OJ:m / Tky:m / Kyt:m / Kgs:m / Naz:m / Okn:m / Hir:m / Ish:m / Yon:m` |
| 10 | `Z` | 17 | 17 | 0.000 |  | `a:59` | `OJ:a / Tky:a / Kyt:a / Kgs:a / Naz:a / Okn:a / Hir:a / Ish:a / Yon:a` |
| 11 | `B` | 16 | 16 | 0.000 |  | `n:59` | `OJ:n / Tky:n / Kyt:n / Kgs:n / Naz:n / Okn:n / Hir:n / Ish:n / Yon:n` |
| 12 | `B` | 16 | 16 | 0.000 |  | `m:59` | `OJ:m / Tky:m / Kyt:m / Kgs:m / Naz:m / Okn:m / Hir:m / Ish:m / Yon:m` |
| 13 | `C` | 15 | 15 | 0.983 | HIGH_GAP | `-:58 | j:1` | `OJ:- / Tky:- / Kyt:- / Kgs:- / Naz:j / Okn:- / Hir:- / Ish:- / Yon:-` |
| 14 | `A` | 11 | 11 | 0.000 |  | `h:52 | p:6 | β:1` | `OJ:h / Tky:h / Kyt:h / Kgs:h / Naz:h / Okn:β / Hir:p / Ish:p / Yon:h` |
| 15 | `A` | 11 | 11 | 0.000 |  | `t:59` | `OJ:t / Tky:t / Kyt:t / Kgs:t / Naz:t / Okn:t / Hir:t / Ish:t / Yon:t` |
| 16 | `A` | 11 | 11 | 0.000 |  | `j:58 | d:1` | `OJ:j / Tky:j / Kyt:j / Kgs:j / Naz:j / Okn:j / Hir:j / Ish:j / Yon:d` |
| 17 | `Z` | 10 | 10 | 0.017 |  | `u:45 | ɨ:7 | i:6 | -:1` | `OJ:- / Tky:u / Kyt:u / Kgs:u / Naz:ɨ / Okn:i / Hir:ɨ / Ish:ɨ / Yon:i` |
| 18 | `N` | 10 | 10 | 0.864 | HIGH_GAP | `-:51 | ɴ:6 | l:2` | `OJ:- / Tky:- / Kyt:- / Kgs:- / Naz:ɴ / Okn:ɴ / Hir:- / Ish:ɴ / Yon:ɴ` |
| 19 | `Y` | 10 | 10 | 0.080 |  | `e:30 | u:9 | Ø:9 | i:5 | -:4 | iː:1 | eː:1` | `OJ:u / Tky:e / Kyt:e / Kgs:u / Naz:- / Okn:- / Hir:i / Ish:i / Yon:i` |
| 20 | `X` | 10 | 10 | 0.000 |  | `u:48 | Ø:7 | i:3 | ŭ:1` | `OJ:u / Tky:u / Kyt:u / Kgs:u / Naz:u / Okn:u / Hir:ŭ / Ish:Ø / Yon:u` |
| 21 | `X` | 9 | 9 | 0.000 |  | `i:50 | e:9` | `OJ:i / Tky:i / Kyt:i / Kgs:i / Naz:i / Okn:i / Hir:i / Ish:i / Yon:i` |
| 22 | `X` | 9 | 9 | 0.000 |  | `e:49 | i:8 | ɨː:1 | aː:1` | `OJ:e / Tky:e / Kyt:e / Kgs:e / Naz:ɨː / Okn:aː / Hir:i / Ish:i / Yon:i` |
| 23 | `B` | 9 | 9 | 0.037 |  | `k:42 | g:8 | Ø:5 | β:2 | -:2` | `OJ:- / Tky:k / Kyt:k / Kgs:- / Naz:Ø / Okn:k / Hir:Ø / Ish:g / Yon:Ø` |
| 24 | `Y` | 9 | 8 | 0.500 |  | `-:21 | Ø:17 | a:13 | aː:7 | u:1` | `OJ:- / Tky:Ø / Kyt:aː / Kgs:- / Naz:Ø / Okn:- / Hir:a / Ish:- / Yon:-` |
| 25 | `Z` | 9 | 9 | 0.058 |  | `u:40 | Ø:7 | -:3 | oː:2 | ɨ:2 | iː:2 | i:1 | uː:1 | a:1` | `OJ:u / Tky:u / Kyt:u / Kgs:- / Naz:u / Okn:uː / Hir:ɨ / Ish:u / Yon:u` |
| 26 | `C` | 8 | 8 | 0.929 | HIGH_GAP | `-:52 | Ø:3 | l:2 | j:1 | h:1` | `OJ:- / Tky:- / Kyt:- / Kgs:- / Naz:- / Okn:- / Hir:- / Ish:Ø / Yon:-` |
| 27 | `B` | 8 | 8 | 0.729 | HIGH_GAP | `-:43 | k:8 | ʃ:5 | ts:1 | ɴ:1 | t:1` | `OJ:ʃ / Tky:- / Kyt:- / Kgs:- / Naz:ʃ / Okn:ʃ / Hir:k / Ish:ɴ / Yon:t` |
| 28 | `Z` | 7 | 7 | 0.983 | HIGH_GAP | `-:58 | ɨ:1` | `OJ:- / Tky:- / Kyt:- / Kgs:- / Naz:- / Okn:- / Hir:ɨ / Ish:- / Yon:-` |
| 29 | `B` | 7 | 7 | 0.000 |  | `g:27 | ŋ:22 | Ø:6 | k:3 | s:1` | `OJ:g / Tky:ŋ / Kyt:Ø / Kgs:g / Naz:g / Okn:g / Hir:k / Ish:g / Yon:ŋ` |
| 30 | `Y` | 7 | 7 | 0.244 |  | `Ø:14 | a:14 | -:11 | u:10 | i:5 | o:3 | e:1 | øː:1` | `OJ:a / Tky:a / Kyt:a / Kgs:i / Naz:u / Okn:u / Hir:u / Ish:u / Yon:Ø` |
| 31 | `C` | 6 | 6 | 0.949 | HIGH_GAP | `-:56 | z:3` | `OJ:- / Tky:- / Kyt:- / Kgs:- / Naz:- / Okn:- / Hir:- / Ish:- / Yon:-` |
| 32 | `A` | 6 | 6 | 0.000 |  | `k:59` | `OJ:k / Tky:k / Kyt:k / Kgs:k / Naz:k / Okn:k / Hir:k / Ish:k / Yon:k` |
| 33 | `A` | 6 | 6 | 0.000 |  | `d:49 | Ø:10` | `OJ:d / Tky:d / Kyt:d / Kgs:d / Naz:Ø / Okn:Ø / Hir:Ø / Ish:Ø / Yon:Ø` |
| 34 | `X` | 6 | 6 | 0.000 |  | `i:48 | ɨ:7 | u:3 | Ø:1` | `OJ:i / Tky:i / Kyt:i / Kgs:i / Naz:ɨ / Okn:i / Hir:ɨ / Ish:ɨ / Yon:Ø` |
| 35 | `A` | 6 | 6 | 0.017 |  | `β:57 | Ø:1 | -:1` | `OJ:β / Tky:β / Kyt:β / Kgs:β / Naz:β / Okn:β / Hir:β / Ish:β / Yon:-` |
| 36 | `Z` | 6 | 6 | 0.018 |  | `i:48 | u:4 | Ø:3 | ɨ:2 | -:1 | a:1` | `OJ:i / Tky:i / Kyt:i / Kgs:- / Naz:ɨ / Okn:Ø / Hir:ɨ / Ish:u / Yon:i` |
| 37 | `B` | 6 | 6 | 0.847 | HIGH_GAP | `-:50 | g:9` | `OJ:g / Tky:- / Kyt:- / Kgs:- / Naz:g / Okn:g / Hir:g / Ish:- / Yon:-` |
| 38 | `Z` | 6 | 6 | 0.020 |  | `i:42 | Ø:9 | u:5 | ɨ:1 | -:1 | oː:1` | `OJ:Ø / Tky:i / Kyt:i / Kgs:- / Naz:Ø / Okn:oː / Hir:i / Ish:ɨ / Yon:i` |
| 39 | `A` | 5 | 5 | 0.000 |  | `s:48 | Ø:7 | ts:2 | tʃ:1 | ʃ:1` | `OJ:Ø / Tky:s / Kyt:s / Kgs:Ø / Naz:ts / Okn:tʃ / Hir:s / Ish:ts / Yon:Ø` |
| 40 | `B` | 5 | 5 | 0.034 |  | `t:56 | -:2 | tʃ:1` | `OJ:t / Tky:t / Kyt:t / Kgs:t / Naz:- / Okn:tʃ / Hir:t / Ish:t / Yon:t` |
| 41 | `Z` | 5 | 5 | 0.707 | HIGH_GAP | `-:41 | i:5 | øː:4 | ɛ:2 | e:2 | ɨ:1 | eː:1 | iː:1 | ɛː:1 | Ø:1` | `OJ:i / Tky:- / Kyt:- / Kgs:- / Naz:- / Okn:- / Hir:ɨ / Ish:- / Yon:Ø` |
| 42 | `B` | 5 | 5 | 0.780 | HIGH_GAP | `-:46 | k:8 | ʃ:3 | h:1 | s:1` | `OJ:- / Tky:- / Kyt:- / Kgs:k / Naz:ʃ / Okn:ʃ / Hir:k / Ish:s / Yon:-` |
| 43 | `B` | 5 | 5 | 0.000 |  | `k:59` | `OJ:k / Tky:k / Kyt:k / Kgs:k / Naz:k / Okn:k / Hir:k / Ish:k / Yon:k` |
| 44 | `A` | 5 | 5 | 0.018 |  | `b:56 | Ø:2 | -:1` | `OJ:- / Tky:b / Kyt:b / Kgs:b / Naz:b / Okn:b / Hir:b / Ish:b / Yon:Ø` |
| 45 | `B` | 5 | 5 | 0.022 |  | `j:44 | Ø:13 | g:1 | -:1` | `OJ:j / Tky:j / Kyt:j / Kgs:j / Naz:g / Okn:- / Hir:Ø / Ish:Ø / Yon:Ø` |
| 46 | `Y` | 5 | 5 | 0.314 |  | `Ø:24 | a:15 | -:11 | u:6 | o:1 | aː:1 | i:1` | `OJ:Ø / Tky:Ø / Kyt:Ø / Kgs:- / Naz:Ø / Okn:Ø / Hir:a / Ish:a / Yon:a` |
| 47 | `Y` | 5 | 5 | 0.263 |  | `i:23 | Ø:21 | -:10 | u:2 | a:1 | e:1 | o:1` | `OJ:- / Tky:i / Kyt:i / Kgs:- / Naz:Ø / Okn:Ø / Hir:Ø / Ish:- / Yon:-` |
| 48 | `B` | 5 | 5 | 0.057 |  | `Ø:24 | r:10 | tʃ:10 | d:9 | -:2 | dʒ:1 | ʔ:1 | ɴ:1 | n:1` | `OJ:- / Tky:tʃ / Kyt:Ø / Kgs:ʔ / Naz:Ø / Okn:ɴ / Hir:d / Ish:d / Yon:n` |
| 49 | `M` | 4 | 4 | 0.983 | HIGH_GAP | `-:58 | ɴ:1` | `OJ:- / Tky:- / Kyt:- / Kgs:- / Naz:- / Okn:- / Hir:- / Ish:- / Yon:-` |
| 50 | `A` | 4 | 4 | 0.931 | HIGH_GAP | `-:54 | ʔ:4 | Ø:1` | `OJ:- / Tky:- / Kyt:- / Kgs:- / Naz:ʔ / Okn:ʔ / Hir:- / Ish:Ø / Yon:ʔ` |

### 1.2 各パターンの代表語形（3〜5件）

- **Rank 1** (`struc=X`, sites=69, `a:59`): **10_heshe** (cogid=3): Tokyo=anoçito, Kyoto=anoʃito, MiddleJapanese=anoçito, Akita=anoFuto ; **10_heshe** (cogid=5): OldJapanese=?anuQtʃu, Okinawa=ʔaɴtʃuː, Naze=ʔaɴtʃʔu ; **10_heshe** (cogid=6): Hirara=kanupiQtu, Ikema=kanusïːtu, Irafu=kanuQpitu, Taketomi=kanupusu ; **101_tostand** (cogid=11): OldJapanese=tatu, Tokyo=tatsu, Kyoto=tatsu, Okinawa=taQtuɴ, Hirara=tatsï ; **109_wife** (cogid=51): Aichi=kanëː, Ehime=kanai, Kagawa=kanai, Kochi=kanai
- **Rank 2** (`struc=N`, sites=45, `-:53 | ɴ:6`, `HIGH_GAP`): **100_topoundbeat** (cogid=7): OldJapanese=utsu, Tokyo=tataku, Kyoto=tataku, Okinawa=tatakuɴ ; **100_topoundbeat** (cogid=8): Hirara=vŭtsï, Yonaguni=?ut?uɴ, Hachijyo=butsu, Naze=?utʃuɴ ; **101_tostand** (cogid=11): OldJapanese=tatu, Tokyo=tatsu, Kyoto=tatsu, Okinawa=taQtuɴ, Hirara=tatsï ; **105_near** (cogid=25): OldJapanese=tikaʃi, Tokyo=tʃikai, Kyoto=tʃikai, Okinawa=ʃikjaʃeɴ, Hirara=tsïkakaiï ; **126_tocry** (cogid=103): OldJapanese=naku, Tokyo=naku, Kyoto=naku, Okinawa=nakuɴ, Hirara=nakSï
- **Rank 3** (`struc=Y`, sites=32, `a:59`): **127_tohit** (cogid=108): Akita=buQtadagu, Aomori=tataku, Fukushima=ʃiQpataku, Iwate=hadagu ; **141_rat** (cogid=167): Yonaguni=ujaɴtu, Hateruma=?ujaɴtʃu, Ishigaki=?ujaɴtʃu, Taketomi=ujadza ; **151_shyashamed** (cogid=196): Fukushima=kɛːbuɴŋawariː, Hyogo=Fuːŋawarui, Okayama=Fuːgawariː ; **152_towork** (cogid=202): Tokyo=hatarau, Okinawa=Fatarakuɴ, Hirara=patarakSï, Yonaguni=hatarati ; **158_woodsforest** (cogid=219): OldJapanese=hajaʃi, Tokyo=hajaʃi, Kyoto=hajaʃi
- **Rank 4** (`struc=X`, sites=30, `o:48 | u:10 | ö:1`): **102_egg** (cogid=14): Hirara=tunaka, Ikema=tunuka, Irafu=tunuka, Ishigaki=tunaga ; **104_small** (cogid=21): Yonaguni=gumatati, Shizuoka=kosui, Fukuoka=komaka, Kagoshima=kome ; **108_earthsoil** (cogid=40): Fukuoka=doro, Saga=doro, Ishikawa=doro, Toyama=doro ; **109_wife** (cogid=46): Okinawa=tudʒi, Hirara=tudzï, Yonaguni=tuɴ ; **112_and** (cogid=63): OldJapanese=tö, Yonaguni=t?u, MiddleJapanese=to, Hateruma=tu
- **Rank 5** (`struc=B`, sites=30, `r:54 | m:4 | -:1`): **108_earthsoil** (cogid=40): Fukuoka=doro, Saga=doro, Ishikawa=doro, Toyama=doro ; **127_tohit** (cogid=105): Tokyo=naŋuru, Aichi=naguru, Chiba=buɴnaguru, Gifu=naŋuru ; **127_tohit** (cogid=111): Okinawa=kuruɴ, Miyazaki=kurasuru, Hateruma=kurasuɴ ; **128_tothrow** (cogid=117): Kyoto=horu, Kanagawa=hoQpoːru, Fukui=hoːru, Hiroshima=hoːru ; **136_dullblunt** (cogid=141): Fukushima=toreː, Tochigi=toroi, Hiroshima=toroi, Hyogo=toroi
- **Rank 6** (`struc=Z`, sites=24, `u:58 | -:1`): **10_heshe** (cogid=6): Hirara=kanupiQtu, Ikema=kanusïːtu, Irafu=kanuQpitu, Taketomi=kanupusu ; **100_topoundbeat** (cogid=7): OldJapanese=utsu, Tokyo=tataku, Kyoto=tataku, Okinawa=tatakuɴ ; **119_who** (cogid=87): Hirara=ɴdʒipsïtu, Ikema=inusïtu, Irafu=talnupsïtu, Tarama=ɴdinupsïtu ; **127_tohit** (cogid=105): Tokyo=naŋuru, Aichi=naguru, Chiba=buɴnaguru, Gifu=naŋuru ; **127_tohit** (cogid=108): Akita=buQtadagu, Aomori=tataku, Fukushima=ʃiQpataku, Iwate=hadagu
- **Rank 7** (`struc=A`, sites=22, `n:59`): **133_at** (cogid=61): Okinawa=neːti, Naze=naɴtï, Taketomi=na ; **118_what** (cogid=82): OldJapanese=nani, Okinawa=nuːnu, Yonaguni=nuɴ ; **123_ininside** (cogid=100): OldJapanese=naka, Tokyo=naka, Kyoto=naka, Okinawa=naha, Hirara=naka ; **124_long** (cogid=101): OldJapanese=nagaʃi, Tokyo=naŋai, Kyoto=naŋai, Okinawa=nagaʃeɴ, Hirara=nagakaï ; **126_tocry** (cogid=103): OldJapanese=naku, Tokyo=naku, Kyoto=naku, Okinawa=nakuɴ, Hirara=nakSï
- **Rank 8** (`struc=A`, sites=22, `k:58 | h:1`): **10_heshe** (cogid=6): Hirara=kanupiQtu, Ikema=kanusïːtu, Irafu=kanuQpitu, Taketomi=kanupusu ; **109_wife** (cogid=51): Aichi=kanëː, Ehime=kanai, Kagawa=kanai, Kochi=kanai ; **15_that** (cogid=189): OldJapanese=kare, Hirara=kai, Ikema=kai, Irafu=kari ; **152_towork** (cogid=203): Aomori=kasegu, Fukushima=kaseŋu, Gunma=kasegu, Hokkaido=kasegu ; **155_feather** (cogid=212): Yonaguni=ki, Akita=ke, Aomori=ke, Fukushima=keː
- **Rank 9** (`struc=A`, sites=20, `m:59`): **134_meatflesh** (cogid=137): Hirara=mï, Kumamoto=mi, Miyazaki=mi, Oita=mi ; **182_correcttrue** (cogid=302): OldJapanese=masaʃi, Hirara=maːɴtiː, Yonaguni=mamuni ; **183_toturn** (cogid=303): OldJapanese=magaru, Tokyo=maŋaru, Kyoto=maŋaru, Okinawa=magaiɴ, Hirara=magaï ; **184_fruit** (cogid=305): OldJapanese=mï, Tokyo=mi, Kyoto=miː ; **186_short** (cogid=311): OldJapanese=midʒikaʃi, Tokyo=midʒikai, Kyoto=midʒikai
- **Rank 10** (`struc=Z`, sites=17, `a:59`): **102_egg** (cogid=13): Okinawa=Fuga, Naze=k?uga, Tarama=kuga ; **102_egg** (cogid=14): Hirara=tunaka, Ikema=tunuka, Irafu=tunuka, Ishigaki=tunaga ; **106_father** (cogid=31): Hirara=ïdza, Ikema=ïdza, Irafu=ïdza, Tarama=ïdza ; **106_father** (cogid=32): Yonaguni=?ija, Hateruma=?ija, Ishigaki=aja, Taketomi=aːja ; **108_earthsoil** (cogid=42): Hirara=mta, Hateruma=ɴta, Ikema=ɴta, Irafu=mta
- **Rank 11** (`struc=B`, sites=16, `n:59`): **10_heshe** (cogid=6): Hirara=kanupiQtu, Ikema=kanusïːtu, Irafu=kanuQpitu, Taketomi=kanupusu ; **102_egg** (cogid=14): Hirara=tunaka, Ikema=tunuka, Irafu=tunuka, Ishigaki=tunaga ; **109_wife** (cogid=51): Aichi=kanëː, Ehime=kanai, Kagawa=kanai, Kochi=kanai ; **141_rat** (cogid=165): Hirara=jumunu, Ikema=jumunu, Irafu=jumunu ; **153_flower** (cogid=208): OldJapanese=hana, Tokyo=hana, Kyoto=hana, Okinawa=Fanaː, Hirara=pana
- **Rank 12** (`struc=B`, sites=16, `m:59`): **104_small** (cogid=23): Hirara=imikaï, Ikema=imikai, Irafu=imikal, Tarama=imiʃsaːl ; **109_wife** (cogid=45): OldJapanese=tuma, Tokyo=tsuma, MiddleJapanese=tsuma, Fukushima=tsuma ; **13_rain** (cogid=121): OldJapanese=amë, Tokyo=ame, Kyoto=ame, Okinawa=ʔamiː, Hirara=ami ; **141_rat** (cogid=165): Hirara=jumunu, Ikema=jumunu, Irafu=jumunu ; **158_woodsforest** (cogid=220): Okinawa=jamaː, Hirara=jama, Yonaguni=jama
- **Rank 13** (`struc=C`, sites=15, `-:58 | j:1`, `HIGH_GAP`): **139_wet** (cogid=153): OldJapanese=nuru, Tokyo=nureru, Kyoto=nureru ; **142_tosleep** (cogid=168): Tokyo=nemuru, Kyoto=neru, Okinawa=niɴbuɴ, Hirara=nivŭ ; **143_toliedown** (cogid=171): Tokyo=neru, Kyoto=neru, Okinawa=niɴbuɴ, Hirara=nivŭ, Yonaguni=niɴduɴ ; **144_toclimb** (cogid=175): OldJapanese=noboru, Tokyo=noboru, Kyoto=noboru, Okinawa=nubuiɴ, Hirara=nuːï ; **145_todrink** (cogid=176): OldJapanese=nömu, Tokyo=nomu, Kyoto=nomu, Okinawa=numuɴ, Hirara=num
- **Rank 14** (`struc=A`, sites=11, `h:52 | p:6 | β:1`): **128_tothrow** (cogid=117): Kyoto=horu, Kanagawa=hoQpoːru, Fukui=hoːru, Hiroshima=hoːru ; **150_tovomit** (cogid=190): OldJapanese=haku, Tokyo=haku, Kyoto=haku, Okinawa=Fakuɴ, Hirara=pakSï ; **153_flower** (cogid=208): OldJapanese=hana, Tokyo=hana, Kyoto=hana, Okinawa=Fanaː, Hirara=pana ; **154_nose** (cogid=209): OldJapanese=hana, Tokyo=hana, Kyoto=hana, Okinawa=Fana, Hirara=pana ; **155_feather** (cogid=214): Hirara=paninupsïgi, Irafu=psïgi, Tarama=psïgi
- **Rank 15** (`struc=A`, sites=11, `t:59`): **101_tostand** (cogid=11): OldJapanese=tatu, Tokyo=tatsu, Kyoto=tatsu, Okinawa=taQtuɴ, Hirara=tatsï ; **102_egg** (cogid=14): Hirara=tunaka, Ikema=tunuka, Irafu=tunuka, Ishigaki=tunaga ; **109_wife** (cogid=46): Okinawa=tudʒi, Hirara=tudzï, Yonaguni=tuɴ ; **112_and** (cogid=63): OldJapanese=tö, Yonaguni=t?u, MiddleJapanese=to, Hateruma=tu ; **114_ten** (cogid=69): OldJapanese=to, Tokyo=toː, Kyoto=toː, Okinawa=tuː, Hirara=tuː
- **Rank 16** (`struc=A`, sites=11, `j:58 | d:1`): **139_wet** (cogid=154): Akita=joŋoreru, Niigata=jogoreru, Yamagata=joŋoreru ; **141_rat** (cogid=165): Hirara=jumunu, Ikema=jumunu, Irafu=jumunu ; **17_house** (cogid=260): Okinawa=jaː, Hirara=jaː, Naze=ja, Ikema=jaː ; **195_totieupfasten** (cogid=334): Miyazaki=juː, Hiroshima=juː, Kagawa=juwaeru ; **201_toburn** (cogid=352): Tokyo=jaku, Okinawa=jakuɴ, Hirara=jakSï, Yonaguni=daguɴ
- **Rank 17** (`struc=Z`, sites=10, `u:45 | ɨ:7 | i:6 | -:1`): **128_tothrow** (cogid=117): Kyoto=horu, Kanagawa=hoQpoːru, Fukui=hoːru, Hiroshima=hoːru ; **14_towalk** (cogid=160): Nagano=eːbu, Niigata=aebu, Shizuoka=eːku, Hachijyo=eːmu ; **162_fire** (cogid=241): Hirara=umatsï, Yonaguni=tʃ?i, Naze=m?atsï, Ikema=umatsï ; **190_three** (cogid=321): OldJapanese=mi, Tokyo=miQtsu, Kyoto=miQtsu, Okinawa=miːtʃi, Hirara=mïːtsï ; **200_tohold** (cogid=351): Hachijyo=sageru, Kagawa=sageru, Kochi=saɴgeru
- **Rank 18** (`struc=N`, sites=10, `-:51 | ɴ:6 | l:2`, `HIGH_GAP`): **104_small** (cogid=23): Hirara=imikaï, Ikema=imikai, Irafu=imikal, Tarama=imiʃsaːl ; **115_far** (cogid=71): OldJapanese=töhöʃi, Tokyo=toːi, Kyoto=toːi, Okinawa=tuːʃeɴ, Yonaguni=tuɴ ; **139_wet** (cogid=155): Okinawa=ɴriːɴ, Hirara=ɴmiï, Hachijyo=peːru, Ikema=ɴmiː ; **169_wide** (cogid=255): Hirara=psïsukaï, Hateruma=psïsuhaɴ, Irafu=psïsukal, Taketomi=pidzoːɴ ; **186_short** (cogid=313): Hirara=marukaï, Yonaguni=maraɴ, Hateruma=marohaɴ, Ikema=marukai
- **Rank 19** (`struc=Y`, sites=10, `e:30 | u:9 | Ø:9 | i:5 | -:4 | iː:1 | eː:1`): **10_heshe** (cogid=5): OldJapanese=?anuQtʃu, Okinawa=ʔaɴtʃuː, Naze=ʔaɴtʃʔu ; **128_tothrow** (cogid=116): OldJapanese=nagu, Tokyo=naŋeru, Okinawa=nagiːɴ, Yonaguni=naŋi ; **139_wet** (cogid=154): Akita=joŋoreru, Niigata=jogoreru, Yamagata=joŋoreru ; **14_towalk** (cogid=161): OldJapanese=ajume, MiddleJapanese=ajumu, Fukuoka=ajumu, Kagoshima=ajuɴ ; **152_towork** (cogid=203): Aomori=kasegu, Fukushima=kaseŋu, Gunma=kasegu, Hokkaido=kasegu
- **Rank 20** (`struc=X`, sites=10, `u:48 | Ø:7 | i:3 | ŭ:1`): **100_topoundbeat** (cogid=8): Hirara=vŭtsï, Yonaguni=?ut?uɴ, Hachijyo=butsu, Naze=?utʃuɴ ; **108_earthsoil** (cogid=38): OldJapanese=tuti, Tokyo=tsuʃi, Kyoto=tsuʃi ; **109_wife** (cogid=45): OldJapanese=tuma, Tokyo=tsuma, MiddleJapanese=tsuma, Fukushima=tsuma ; **127_tohit** (cogid=109): OldJapanese=utu, Yonaguni=?ut?uɴ, MiddleJapanese=utsu, Ibaraki=butsu ; **127_tohit** (cogid=111): Okinawa=kuruɴ, Miyazaki=kurasuru, Hateruma=kurasuɴ
- **Rank 21** (`struc=X`, sites=9, `i:50 | e:9`): **104_small** (cogid=23): Hirara=imikaï, Ikema=imikai, Irafu=imikal, Tarama=imiʃsaːl ; **19_tolivebealive** (cogid=319): OldJapanese=iku, Tokyo=ikiru, Kyoto=ikiru, Okinawa=ʔikiɴ, Hirara=ikSïdiïɴnutsïaï ; **20_stone** (cogid=348): OldJapanese=iʃi, Tokyo=iʃi, Kyoto=iʃi, Okinawa=iʃi, Hirara=isï ; **25_dog** (cogid=393): OldJapanese=inu, Tokyo=inu, Kyoto=inu, Okinawa=iɴgwaː, Hirara=iɴ ; **34_big** (cogid=424): Gifu=ikɛ, Shizuoka=ikai, Fukui=ikɛ, Shiga=ikɛː
- **Rank 22** (`struc=X`, sites=9, `e:49 | i:8 | ɨː:1 | aː:1`): **108_earthsoil** (cogid=39): Nagano=beto, Niigata=beto, Fukui=beto ; **133_at** (cogid=58): OldJapanese=te, Tokyo=de, Kyoto=de ; **141_rat** (cogid=163): OldJapanese=nedzumi, Tokyo=nedzumi, Kyoto=nedzumi ; **177_other** (cogid=286): Fukushima=betsu, Ibaraki=betsuna, Niigata=betsuno ; **42_womanfemale** (cogid=460): OldJapanese=me, Hirara=midum, Yonaguni=minuŋa
- **Rank 23** (`struc=B`, sites=9, `k:42 | g:8 | Ø:5 | β:2 | -:2`): **100_topoundbeat** (cogid=7): OldJapanese=utsu, Tokyo=tataku, Kyoto=tataku, Okinawa=tatakuɴ ; **127_tohit** (cogid=110): Kyoto=dotsuku, Hyogo=dotsuku, Osaka=dotsuku, Shimane=doːdʒiku ; **148_ash** (cogid=179): Akita=agu, Aomori=agu, Fukushima=agu, Hokkaido=aku ; **198_eye** (cogid=344): Akita=anagu, Aomori=anagu, Gunma=anako, Iwate=anagu ; **200_tohold** (cogid=350): Miyagi=taŋagu, Niigata=tagaku, Yamagata=taŋagu
- **Rank 24** (`struc=Y`, sites=9, `-:21 | Ø:17 | a:13 | aː:7 | u:1`): **118_what** (cogid=82): OldJapanese=nani, Okinawa=nuːnu, Yonaguni=nuɴ ; **127_tohit** (cogid=111): Okinawa=kuruɴ, Miyazaki=kurasuru, Hateruma=kurasuɴ ; **157_mother** (cogid=217): Kyoto=okaːtʃaɴ, Chiba=kaQka, Fukushima=oQkaː, Gunma=oQkasaɴ ; **204_good** (cogid=359): Yonaguni=ɴsaɴ, Hateruma=miʃahaɴ, Taketomi=misaɴ ; **34_big** (cogid=429): Hirara=upukaiː, Hateruma=busahaɴ, Ikema=Fuikai, Irafu=ukukal
- **Rank 25** (`struc=Z`, sites=9, `u:40 | Ø:7 | -:3 | oː:2 | ɨ:2 | iː:2 | i:1 | uː:1 | a:1`): **10_heshe** (cogid=5): OldJapanese=?anuQtʃu, Okinawa=ʔaɴtʃuː, Naze=ʔaɴtʃʔu ; **100_topoundbeat** (cogid=8): Hirara=vŭtsï, Yonaguni=?ut?uɴ, Hachijyo=butsu, Naze=?utʃuɴ ; **127_tohit** (cogid=109): OldJapanese=utu, Yonaguni=?ut?uɴ, MiddleJapanese=utsu, Ibaraki=butsu ; **138_tosteal** (cogid=152): Saitama=toru, Shizuoka=nusumu, Fukuoka=toru, Kagoshima=oQtoQ ; **141_rat** (cogid=167): Yonaguni=ujaɴtu, Hateruma=?ujaɴtʃu, Ishigaki=?ujaɴtʃu, Taketomi=ujadza
- **Rank 26** (`struc=C`, sites=8, `-:52 | Ø:3 | l:2 | j:1 | h:1`, `HIGH_GAP`): **136_dullblunt** (cogid=140): OldJapanese=nibuʃi, Tokyo=nibui, Kyoto=nibui, Hirara=nivŭkaï ; **169_wide** (cogid=254): OldJapanese=çiröʃi, Tokyo=çiroi, Kyoto=çiroi, Okinawa=çiruʃeɴ ; **186_short** (cogid=311): OldJapanese=midʒikaʃi, Tokyo=midʒikai, Kyoto=midʒikai ; **204_good** (cogid=357): OldJapanese=jöʃi, Tokyo=joi, Kyoto=eː ; **59_dirty** (cogid=521): OldJapanese=kitanaʃi, Tokyo=kitanai, Kyoto=kitanai
- **Rank 27** (`struc=B`, sites=8, `-:43 | k:8 | ʃ:5 | ts:1 | ɴ:1 | t:1`, `HIGH_GAP`): **104_small** (cogid=21): Yonaguni=gumatati, Shizuoka=kosui, Fukuoka=komaka, Kagoshima=kome ; **136_dullblunt** (cogid=140): OldJapanese=nibuʃi, Tokyo=nibui, Kyoto=nibui, Hirara=nivŭkaï ; **169_wide** (cogid=254): OldJapanese=çiröʃi, Tokyo=çiroi, Kyoto=çiroi, Okinawa=çiruʃeɴ ; **211_badevil** (cogid=386): OldJapanese=aʃi, Hirara=baïkaï, Ikema=baikai, Irafu=balkal ; **34_big** (cogid=426): Kagoshima=Fute, Kumamoto=Futoka, Miyazaki=Futi, Oita=Futiː
- **Rank 28** (`struc=Z`, sites=7, `-:58 | ɨ:1`, `HIGH_GAP`): **120_tofly** (cogid=90): OldJapanese=töbu, Tokyo=tobu, Kyoto=tobu, Hirara=tubiːpiï, Yonaguni=tubuɴ ; **139_wet** (cogid=155): Okinawa=ɴriːɴ, Hirara=ɴmiï, Hachijyo=peːru, Ikema=ɴmiː ; **151_shyashamed** (cogid=194): OldJapanese=hadzukaʃi, Tokyo=hadzukaʃiː, Kyoto=hadzukaʃi, Okinawa=Fadʒikaʃeɴ, Hirara=padzïkasïkaï ; **163_left** (cogid=242): OldJapanese=çidari, Tokyo=çidari, Kyoto=çidari, Hirara=piïdaï ; **169_wide** (cogid=255): Hirara=psïsukaï, Hateruma=psïsuhaɴ, Irafu=psïsukal, Taketomi=pidzoːɴ
- **Rank 29** (`struc=B`, sites=7, `g:27 | ŋ:22 | Ø:6 | k:3 | s:1`): **102_egg** (cogid=14): Hirara=tunaka, Ikema=tunuka, Irafu=tunuka, Ishigaki=tunaga ; **104_small** (cogid=23): Hirara=imikaï, Ikema=imikai, Irafu=imikal, Tarama=imiʃsaːl ; **127_tohit** (cogid=105): Tokyo=naŋuru, Aichi=naguru, Chiba=buɴnaguru, Gifu=naŋuru ; **128_tothrow** (cogid=116): OldJapanese=nagu, Tokyo=naŋeru, Okinawa=nagiːɴ, Yonaguni=naŋi ; **139_wet** (cogid=154): Akita=joŋoreru, Niigata=jogoreru, Yamagata=joŋoreru
- **Rank 30** (`struc=Y`, sites=7, `Ø:14 | a:14 | -:11 | u:10 | i:5 | o:3 | e:1 | øː:1`): **10_heshe** (cogid=6): Hirara=kanupiQtu, Ikema=kanusïːtu, Irafu=kanuQpitu, Taketomi=kanupusu ; **102_egg** (cogid=13): Okinawa=Fuga, Naze=k?uga, Tarama=kuga ; **104_small** (cogid=18): OldJapanese=tiçisaʃi, Tokyo=tʃiːsai, Kyoto=tʃiQtʃai ; **127_tohit** (cogid=111): Okinawa=kuruɴ, Miyazaki=kurasuru, Hateruma=kurasuɴ ; **141_rat** (cogid=165): Hirara=jumunu, Ikema=jumunu, Irafu=jumunu
- **Rank 31** (`struc=C`, sites=6, `-:56 | z:3`, `HIGH_GAP`): **108_earthsoil** (cogid=38): OldJapanese=tuti, Tokyo=tsuʃi, Kyoto=tsuʃi ; **11_they** (cogid=55): Tokyo=anoçitotatʃi, Akita=anoFutodadʒi, Aomori=anoFutodadzu, Fukushima=anoʃitodatʃi ; **189_roadpath** (cogid=316): OldJapanese=miti, Tokyo=mitʃi, Kyoto=mitʃi, Okinawa=mitʃi, Hirara=mtsï ; **209_we** (cogid=378): Akita=oreadadʒi, Fukushima=oredatʃi, Ibaraki=oretatʃi, Iwate=oredadzu ; **23_five** (cogid=389): OldJapanese=itu, Tokyo=itsutsu, Kyoto=itsutsu, Okinawa=itʃitʃiː, Hirara=itsïtsï
- **Rank 32** (`struc=A`, sites=6, `k:59`): **127_tohit** (cogid=111): Okinawa=kuruɴ, Miyazaki=kurasuru, Hateruma=kurasuɴ ; **195_totieupfasten** (cogid=335): Okinawa=kuɴbuɴ, Fukuoka=kibiru, Kagoshima=kibiQ, Kumamoto=kubiru ; **68_neck** (cogid=560): OldJapanese=kubi, Tokyo=kubi, Kyoto=kubi, Okinawa=kubi ; **72_black** (cogid=574): OldJapanese=kuroʃi, Tokyo=kuroi, Kyoto=kuroi, Okinawa=kuruʃeɴ ; **74_smoke** (cogid=577): OldJapanese=keburi, Tokyo=kemuri, Kyoto=kemuri, Okinawa=kibui, Hirara=kivŭsï
- **Rank 33** (`struc=A`, sites=6, `d:49 | Ø:10`): **108_earthsoil** (cogid=40): Fukuoka=doro, Saga=doro, Ishikawa=doro, Toyama=doro ; **113_how** (cogid=64): Tokyo=doː, Kyoto=donai, MiddleJapanese=dou, Aichi=doːdzo ; **116_where** (cogid=74): OldJapanese=iduku, Tokyo=doko, Kyoto=doko ; **118_what** (cogid=80): Tokyo=dono, Kyoto=dono, MiddleJapanese=dono, Aichi=dono ; **119_who** (cogid=84): Tokyo=donoçito, Kyoto=donoçito, MiddleJapanese=donoçito, Aichi=døːtsu
- **Rank 34** (`struc=X`, sites=6, `i:48 | ɨ:7 | u:3 | Ø:1`): **105_near** (cogid=25): OldJapanese=tikaʃi, Tokyo=tʃikai, Kyoto=tʃikai, Okinawa=ʃikjaʃeɴ, Hirara=tsïkakaiï ; **107_moon** (cogid=35): Okinawa=tiQtʃoː, Ikema=tsïQtʃu, Irafu=tsïQtʃu ; **133_at** (cogid=128): OldJapanese=ni, Tokyo=ni, Kyoto=ni ; **169_wide** (cogid=255): Hirara=psïsukaï, Hateruma=psïsuhaɴ, Irafu=psïsukal, Taketomi=pidzoːɴ ; **56_dry** (cogid=513): Ibaraki=çiru, Nagano=ʃiru, Shizuoka=çiru, Yamagata=Firu
- **Rank 35** (`struc=A`, sites=6, `β:57 | Ø:1 | -:1`): **170_toblow** (cogid=263): OldJapanese=Fuku, Tokyo=Fuku, Kyoto=Fuku, Okinawa=Fukuɴ, Hirara=FukSï ; **171_thatchroof** (cogid=264): OldJapanese=Fuku, Tokyo=Fuku, Kyoto=Fuku, Okinawa=Fukuɴ ; **172_toswell** (cogid=269): Okinawa=FuQkiɴ, Hirara=Fukuriï, Yonaguni=kuriruɴ ; **34_big** (cogid=426): Kagoshima=Fute, Kumamoto=Futoka, Miyazaki=Futi, Oita=Futiː ; **51_tobite** (cogid=493): Hirara=Fuː, Ikema=Fuː, Irafu=Fuː, Tarama=FaɴkSï
- **Rank 36** (`struc=Z`, sites=6, `i:48 | u:4 | Ø:3 | ɨ:2 | -:1 | a:1`): **108_earthsoil** (cogid=38): OldJapanese=tuti, Tokyo=tsuʃi, Kyoto=tsuʃi ; **151_shyashamed** (cogid=195): Akita=ʃoʃi, Aomori=ʃosu, Iwate=ʃosu, Miyagi=oʃosue ; **158_woodsforest** (cogid=219): OldJapanese=hajaʃi, Tokyo=hajaʃi, Kyoto=hajaʃi ; **17_house** (cogid=258): Chiba=utʃi, Kanagawa=utʃi, Nagano=utʃi, Saitama=utʃi ; **178_dust** (cogid=291): Akita=gomi, Kumamoto=gomi, Ikema=gumi, Irafu=gumi
- **Rank 37** (`struc=B`, sites=6, `-:50 | g:9`, `HIGH_GAP`): **102_egg** (cogid=13): Okinawa=Fuga, Naze=k?uga, Tarama=kuga ; **124_long** (cogid=101): OldJapanese=nagaʃi, Tokyo=naŋai, Kyoto=naŋai, Okinawa=nagaʃeɴ, Hirara=nagakaï ; **155_feather** (cogid=214): Hirara=paninupsïgi, Irafu=psïgi, Tarama=psïgi ; **185_right** (cogid=310): Naze=nigiri, Hateruma=nerï, Ishigaki=neːra, Taketomi=niːri ; **34_big** (cogid=428): Okinawa=maːgiʃeɴ, Yonaguni=maisa, Ishigaki=maiʃaːɴ, Taketomi=maijaɴ
- **Rank 38** (`struc=Z`, sites=6, `i:42 | Ø:9 | u:5 | ɨ:1 | -:1 | oː:1`): **107_moon** (cogid=35): Okinawa=tiQtʃoː, Ikema=tsïQtʃu, Irafu=tsïQtʃu ; **118_what** (cogid=83): Hirara=ɴdʒi, Ikema=inu, Irafu=idʒinu, Tarama=ɴdënu ; **176_stickwood** (cogid=281): MiddleJapanese=bau, Ikema=bau, Taketomi=bau, Fukui=bai ; **207_tocook** (cogid=363): Tokyo=rjoːri, Kyoto=orjoːri, Aichi=rjoːri, Aomori=rjoːri ; **24_lightening** (cogid=392): Yonaguni=Futi, Hateruma=putʃiri, Ishigaki=puturï, Taketomi=puturu
- **Rank 39** (`struc=A`, sites=5, `s:48 | Ø:7 | ts:2 | tʃ:1 | ʃ:1`): **133_at** (cogid=129): Akita=sa, Aomori=sa, Fukushima=sa, Ibaraki=sa ; **5_head** (cogid=483): Okinawa=tʃibuːru, Naze=tsʔïːburu, Ishigaki=tsïːburï, Taketomi=suburu ; **80_fish** (cogid=592): Tokyo=sakana, Kyoto=osakana, Aichi=sakana, Akita=sagana ; **83_cold** (cogid=607): Tokyo=samui, Kyoto=samui, Aichi=sabjuː, Akita=samue ; **98_togrow** (cogid=662): Tokyo=sodateru, Kyoto=sodateru, Hirara=sudatiï
- **Rank 40** (`struc=B`, sites=5, `t:56 | -:2 | tʃ:1`): **10_heshe** (cogid=6): Hirara=kanupiQtu, Ikema=kanusïːtu, Irafu=kanuQpitu, Taketomi=kanupusu ; **119_who** (cogid=87): Hirara=ɴdʒipsïtu, Ikema=inusïtu, Irafu=talnupsïtu, Tarama=ɴdinupsïtu ; **164_personhumanbeing** (cogid=245): OldJapanese=çitö, Tokyo=çito, Kyoto=ʃito, Hirara=psïtu, Yonaguni=t?u ; **34_big** (cogid=426): Kagoshima=Fute, Kumamoto=Futoka, Miyazaki=Futi, Oita=Futiː ; **85_below** (cogid=613): OldJapanese=ʃita, Tokyo=ʃita, Kyoto=ʃita, Okinawa=çitʃa, Hirara=sïta
- **Rank 41** (`struc=Z`, sites=5, `-:41 | i:5 | øː:4 | ɛ:2 | e:2 | ɨ:1 | eː:1 | iː:1 | ɛː:1 | Ø:1`, `HIGH_GAP`): **1_green** (cogid=1): OldJapanese=awoʃi, Tokyo=aoi, Kyoto=aoi, Okinawa=oːʃeɴ, Hirara=oːkaï ; **104_small** (cogid=23): Hirara=imikaï, Ikema=imikai, Irafu=imikal, Tarama=imiʃsaːl ; **195_totieupfasten** (cogid=337): Hirara=sïmaï, Ikema=sïmai, Irafu=sïmal, Kochi=ʃimeru ; **39_heavy** (cogid=449): Okinawa=ʔuɴbuʃeɴ, Hirara=ivăkaï, Naze=ʔuɴbuʃaɴ, Ikema=ɴbukai ; **5_head** (cogid=484): Hirara=kanamaï, Ikema=kanamai, Irafu=kanamal, Tarama=kanamal
- **Rank 42** (`struc=B`, sites=5, `-:46 | k:8 | ʃ:3 | h:1 | s:1`, `HIGH_GAP`): **1_green** (cogid=1): OldJapanese=awoʃi, Tokyo=aoi, Kyoto=aoi, Okinawa=oːʃeɴ, Hirara=oːkaï ; **186_short** (cogid=312): Okinawa=?iɴkjaʃeɴ, Naze=?iQkjaʃaɴ, Ishigaki=iɴtsïkasaːɴ, Taketomi=iʃikaːɴ ; **204_good** (cogid=359): Yonaguni=ɴsaɴ, Hateruma=miʃahaɴ, Taketomi=misaɴ ; **39_heavy** (cogid=449): Okinawa=ʔuɴbuʃeɴ, Hirara=ivăkaï, Naze=ʔuɴbuʃaɴ, Ikema=ɴbukai ; **96_narrow** (cogid=659): Okinawa=?ibaʃeɴ, Hirara=ʃibakaï, Yonaguni=ʃibaɴ
- **Rank 43** (`struc=B`, sites=5, `k:59`): **105_near** (cogid=25): OldJapanese=tikaʃi, Tokyo=tʃikai, Kyoto=tʃikai, Okinawa=ʃikjaʃeɴ, Hirara=tsïkakaiï ; **160_intestines** (cogid=237): Hirara=nakami, Naze=nakami, Ikema=nakami, Irafu=nakami ; **172_toswell** (cogid=269): Okinawa=FuQkiɴ, Hirara=Fukuriï, Yonaguni=kuriruɴ ; **186_short** (cogid=312): Okinawa=?iɴkjaʃeɴ, Naze=?iQkjaʃaɴ, Ishigaki=iɴtsïkasaːɴ, Taketomi=iʃikaːɴ ; **57_yellow** (cogid=519): Iwate=ukoNero, Yamagata=ukoN, Toyama=okoɴiro
- **Rank 44** (`struc=A`, sites=5, `b:56 | Ø:2 | -:1`): **108_earthsoil** (cogid=39): Nagano=beto, Niigata=beto, Fukui=beto ; **176_stickwood** (cogid=280): Tokyo=boː, Kyoto=boː, Okinawa=boː ; **176_stickwood** (cogid=281): MiddleJapanese=bau, Ikema=bau, Taketomi=bau, Fukui=bai ; **177_other** (cogid=286): Fukushima=betsu, Ibaraki=betsuna, Niigata=betsuno ; **211_badevil** (cogid=386): OldJapanese=aʃi, Hirara=baïkaï, Ikema=baikai, Irafu=balkal
- **Rank 45** (`struc=B`, sites=5, `j:44 | Ø:13 | g:1 | -:1`): **14_towalk** (cogid=161): OldJapanese=ajume, MiddleJapanese=ajumu, Fukuoka=ajumu, Kagoshima=ajuɴ ; **158_woodsforest** (cogid=219): OldJapanese=hajaʃi, Tokyo=hajaʃi, Kyoto=hajaʃi ; **37_husband** (cogid=437): Yamagata=ojadʒi, Oita=ojakata, Saga=utʃinoojadʒisaɴ, Fukui=ojaQsama ; **62_tocuthack** (cogid=543): Akita=hajaʃi, Yamagata=hajaʃi, Yamanashi=hajasu ; **83_cold** (cogid=609): Okinawa=çiːʃeɴ, Kagoshima=çijuQ, Saga=çijka, Naze=çiguruʃaɴ
- **Rank 46** (`struc=Y`, sites=5, `Ø:24 | a:15 | -:11 | u:6 | o:1 | aː:1 | i:1`): **102_egg** (cogid=14): Hirara=tunaka, Ikema=tunuka, Irafu=tunuka, Ishigaki=tunaga ; **104_small** (cogid=21): Yonaguni=gumatati, Shizuoka=kosui, Fukuoka=komaka, Kagoshima=kome ; **109_wife** (cogid=51): Aichi=kanëː, Ehime=kanai, Kagawa=kanai, Kochi=kanai ; **195_totieupfasten** (cogid=334): Miyazaki=juː, Hiroshima=juː, Kagawa=juwaeru ; **41_toswim** (cogid=458): Aichi=abiru, Fukushima=midzuabiʃiru, Gifu=abiru, Ibaraki=midzuabisuru
- **Rank 47** (`struc=Y`, sites=5, `i:23 | Ø:21 | -:10 | u:2 | a:1 | e:1 | o:1`): **175_snake** (cogid=276): Aichi=kutʃinawa, Fukuoka=kutʃinawa, Nagasaki=kutʃinawa, Saga=kutʃinawa ; **37_husband** (cogid=438): Aichi=ʃudʒiɴ, Miyagi=gote, Nagano=teːʃo, Niigata=tɛːʃu ; **39_heavy** (cogid=450): Yonaguni=ʔiɴsaɴ, Hateruma=sïtagiʃihaɴ, Taketomi=guQFaɴ ; **51_tobite** (cogid=490): OldJapanese=kamu, Tokyo=kamitsuku, Kyoto=kamitsuku ; **51_tobite** (cogid=491): Aomori=kuQtsugu, Fukushima=kuitsuku, Iwate=kuQtʃagaru, Shizuoka=kuQtsuku
- **Rank 48** (`struc=B`, sites=5, `Ø:24 | r:10 | tʃ:10 | d:9 | -:2 | dʒ:1 | ʔ:1 | ɴ:1 | n:1`): **11_they** (cogid=55): Tokyo=anoçitotatʃi, Akita=anoFutodadʒi, Aomori=anoFutodadzu, Fukushima=anoʃitodatʃi ; **195_totieupfasten** (cogid=335): Okinawa=kuɴbuɴ, Fukuoka=kibiru, Kagoshima=kibiQ, Kumamoto=kubiru ; **209_we** (cogid=378): Akita=oreadadʒi, Fukushima=oredatʃi, Ibaraki=oretatʃi, Iwate=oredadzu ; **42_womanfemale** (cogid=460): OldJapanese=me, Hirara=midum, Yonaguni=minuŋa ; **66_rotten** (cogid=557): Fukuoka=nemaru, Kagoshima=nemaQ, Kumamoto=nemaru, Nagasaki=nemaru
- **Rank 49** (`struc=M`, sites=4, `-:58 | ɴ:1`, `HIGH_GAP`): **163_left** (cogid=242): OldJapanese=çidari, Tokyo=çidari, Kyoto=çidari, Hirara=piïdaï ; **185_right** (cogid=309): OldJapanese=migi, Tokyo=migi, Kyoto=miŋi, Okinawa=ɴgiːri, Hirara=ɴgZï ; **26_above** (cogid=394): OldJapanese=uhe, Tokyo=ue, Kyoto=ue, Okinawa=ʔui ; **85_below** (cogid=613): OldJapanese=ʃita, Tokyo=ʃita, Kyoto=ʃita, Okinawa=çitʃa, Hirara=sïta
- **Rank 50** (`struc=A`, sites=4, `-:54 | ʔ:4 | Ø:1`, `HIGH_GAP`): **16_tosay** (cogid=224): OldJapanese=iFu, Tokyo=juː, Kyoto=juː, Okinawa=ʔjuɴ, Hirara=aï ; **19_tolivebealive** (cogid=319): OldJapanese=iku, Tokyo=ikiru, Kyoto=ikiru, Okinawa=ʔikiɴ, Hirara=ikSïdiïɴnutsïaï ; **27_toplant** (cogid=399): OldJapanese=uu, Tokyo=ueru, Kyoto=ueru, Okinawa=ʔuijuɴ ; **30_sea** (cogid=410): OldJapanese=umi, Tokyo=umi, Kyoto=umi, Okinawa=ʔumi, Hirara=im

---

## 第2部: 上位100借用候補（要文献確認リスト・断定なし）

- **注意**: スコアは借用の断定ではなく文献照合の優先順位付けである。
- **事前フラグ**: `SHORT_FORM`（分節数 ≤ 2、該当 12/100 件）、`HISTORICAL`（`OldJapanese` / `MiddleJapanese`、該当 7/100 件）。
- 上位 100 語形は **32 グループ**（`Parameter_ID × cogid`）に集約される。

### 2.1 概念ID × 同源セットID 集約表

| group_id | Parameter_ID | cogid | n_forms | min_rank | max_score | regions | pre_flags | sample_forms | tags_union |
|:---|:---|---:|---:|---:|---:|:---|:---|:---|:---|
| G01 | `133_at` | 131 | 5 | 1 | 0.9749 | mainland:1, ryukyu:4 | `SHORT_FORM` | Chiba:ɴ, Ikema:ɴ, Hirara:ɴ, Tarama:ɴ, …(+1) | `auto_expert_disagreement;mainland_form_close_to_ryukyu_set` |
| G02 | `176_stickwood` | 281 | 2 | 2 | 0.9250 | mainland:2 | `HISTORICAL` | MiddleJapanese:bau, Fukui:bai | `auto_expert_disagreement;historical_variety;irregular_correspondence` |
| G03 | `176_stickwood` | 280 | 4 | 3 | 0.9214 | ryukyu:4 | `SHORT_FORM` | Irafu:boː, Naze:boː, Ishigaki:boː, Okinawa:boː | `auto_expert_disagreement;irregular_correspondence;ryukyu_form_close_to_mainland_set` |
| G04 | `178_dust` | 291 | 2 | 8 | 0.9178 | mainland:1, ryukyu:1 | `` | Hiroshima:gomi, Tarama:gomi | `auto_expert_disagreement;irregular_correspondence;ryukyu_form_close_to_mainland_set` |
| G05 | `24_lightening` | 390 | 2 | 9 | 0.9110 | ryukyu:2 | `` | Ikema:ɴnabikai, Naze:çikjara | `auto_expert_disagreement;irregular_correspondence;ryukyu_form_close_to_mainland_set` |
| G06 | `94_tosit` | 654 | 1 | 12 | 0.8996 | mainland:1 | `HISTORICAL` | OldJapanese:wiru | `auto_expert_disagreement;historical_variety` |
| G07 | `127_tohit` | 111 | 1 | 13 | 0.8993 | mainland:1 | `` | Miyazaki:kurasuru | `auto_expert_disagreement;irregular_correspondence` |
| G08 | `150_tovomit` | 191 | 2 | 14 | 0.8988 | mainland:1, ryukyu:1 | `` | Kagoshima:aguQ, Ishigaki:agiruɴ | `auto_expert_disagreement` |
| G09 | `6_new` | 533 | 1 | 15 | 0.8960 | ryukyu:1 | `` | Yonaguni:atarasaɴ | `auto_expert_disagreement;irregular_correspondence` |
| G10 | `15_that` | 189 | 1 | 17 | 0.8941 | mainland:1 | `HISTORICAL` | OldJapanese:kare | `auto_expert_disagreement;historical_variety` |
| G11 | `64_toeat` | 548 | 2 | 19 | 0.8930 | mainland:1, ryukyu:1 | `` | Hachijyo:kamu, Naze:kamjuɴ | `auto_expert_disagreement` |
| G12 | `21_painfulsick` | 380 | 1 | 21 | 0.8869 | ryukyu:1 | `` | Yonaguni:damuɴ | `auto_expert_disagreement;irregular_correspondence` |
| G13 | `174_old` | 271 | 1 | 22 | 0.8865 | ryukyu:1 | `` | Yonaguni:Furumunu | `auto_expert_disagreement;irregular_correspondence` |
| G14 | `21_painfulsick` | 381 | 1 | 24 | 0.8785 | mainland:1 | `` | Akita:jamu | `irregular_correspondence;mainland_form_close_to_ryukyu_set` |
| G15 | `142_tosleep` | 169 | 1 | 25 | 0.8764 | ryukyu:1 | `` | Hateruma:nuQFuɴ | `auto_expert_disagreement;irregular_correspondence` |
| G16 | `148_ash` | 180 | 3 | 26 | 0.8764 | mainland:2, ryukyu:1 | `SHORT_FORM` | Okinawa:heː, Kochi:hai, Kyoto:hai | `auto_expert_disagreement;irregular_correspondence;ryukyu_form_close_to_mainland_set` |
| G17 | `93_sand` | 643 | 1 | 27 | 0.8739 | ryukyu:1 | `` | Okinawa:ʃina | `ryukyu_form_close_to_mainland_set` |
| G18 | `28_thin` | 402 | 1 | 28 | 0.8736 | ryukyu:1 | `` | Ikema:Qsukai | `auto_expert_disagreement` |
| G19 | `118_what` | 81 | 1 | 29 | 0.8710 | ryukyu:1 | `` | Naze:dïɴ | `auto_expert_disagreement` |
| G20 | `86_tongue` | 616 | 21 | 30 | 0.8688 | mainland:21 | `HISTORICAL` | Hyogo:ʃita, Aichi:ʃita, Kyoto:ʃita, Mie:ʃita, …(+17) | `historical_variety;irregular_correspondence;no_strong_signal` |
| G21 | `3_toyawn` | 408 | 1 | 31 | 0.8682 | ryukyu:1 | `` | Taketomi:nubi | `auto_expert_disagreement` |
| G22 | `93_sand` | 647 | 1 | 32 | 0.8678 | ryukyu:1 | `` | Yonaguni:tʃinaɴ | `auto_expert_disagreement` |
| G23 | `10_heshe` | 5 | 1 | 33 | 0.8677 | mainland:1 | `HISTORICAL` | OldJapanese:?anuQtʃu | `auto_expert_disagreement;historical_variety;irregular_correspondence` |
| G24 | `133_at` | 60 | 1 | 36 | 0.8650 | mainland:1 | `SHORT_FORM` | Oita:dʒi | `auto_expert_disagreement` |
| G25 | `133_at` | 130 | 1 | 37 | 0.8642 | ryukyu:1 | `SHORT_FORM` | Okinawa:neː | `auto_expert_disagreement` |
| G26 | `102_egg` | 12 | 1 | 40 | 0.8625 | ryukyu:1 | `` | Taketomi:koːma | `auto_expert_disagreement` |
| G27 | `3_toyawn` | 406 | 1 | 41 | 0.8613 | ryukyu:1 | `` | Naze:akubi | `ryukyu_form_close_to_mainland_set` |
| G28 | `157_mother` | 218 | 1 | 42 | 0.8599 | mainland:1 | `` | Akita:aba | `auto_expert_disagreement` |
| G29 | `56_dry` | 511 | 1 | 43 | 0.8596 | ryukyu:1 | `` | Hateruma:karuguɴ | `auto_expert_disagreement;irregular_correspondence` |
| G30 | `61_fog` | 538 | 32 | 44 | 0.8584 | mainland:32 | `HISTORICAL` | Gunma:kiri, Tochigi:kiri, Saitama:kiri, Hiroshima:kiri, …(+28) | `auto_expert_disagreement;historical_variety` |
| G31 | `45_tosniffsmell` | 465 | 3 | 76 | 0.8582 | mainland:3 | `` | Tokushima:kadzamu, Miyazaki:kadzamu, Kagoshima:kadzuN | `auto_expert_disagreement` |
| G32 | `15_that` | 187 | 2 | 79 | 0.8547 | ryukyu:2 | `` | Okinawa:ari, Naze:arï | `auto_expert_disagreement` |

### 2.2 個別 `form_id` 対応表（全100件）

| rank | group_id | form_id | Language_ID | region | Parameter_ID | cogid | Value | n_seg | score | f1 | f2 | f3 | f4 | f5 | pre_flags | candidate_layer_tag |
|---:|:---|:---|:---|:---|:---|---:|:---|---:|---:|---:|---:|---:|---:|---:|:---|:---|
| 1 | G01 | `Chiba-133_at-2` | Chiba | mainland | `133_at` | 131 | ɴ | 1 | 0.9749 |  | 1.000 | 1.000 | 1.000 | 0.796 | `SHORT_FORM` | `mainland_form_close_to_ryukyu_set;auto_expert_disagreement` |
| 2 | G02 | `MiddleJapanese-176_stickwood-1` | MiddleJapanese | mainland | `176_stickwood` | 281 | bau | 3 | 0.9250 | 0.667 | 1.000 | 0.979 | 0.667 | 0.862 | `HISTORICAL` | `irregular_correspondence;auto_expert_disagreement;historical_variety` |
| 3 | G03 | `Irafu-176_stickwood-1` | Irafu | ryukyu | `176_stickwood` | 280 | boː | 2 | 0.9214 | 0.500 | 1.000 | 0.556 | 0.920 | 0.962 | `SHORT_FORM` | `ryukyu_form_close_to_mainland_set;auto_expert_disagreement` |
| 4 | G01 | `Ikema-133_at-2` | Ikema | ryukyu | `133_at` | 131 | ɴ | 1 | 0.9206 |  | 1.000 | 0.625 | 0.250 | 0.796 | `SHORT_FORM` | `auto_expert_disagreement` |
| 5 | G01 | `Hirara-133_at-2` | Hirara | ryukyu | `133_at` | 131 | ɴ | 1 | 0.9206 |  | 1.000 | 0.625 | 0.250 | 0.796 | `SHORT_FORM` | `auto_expert_disagreement` |
| 6 | G01 | `Tarama-133_at-2` | Tarama | ryukyu | `133_at` | 131 | ɴ | 1 | 0.9206 |  | 1.000 | 0.625 | 0.250 | 0.796 | `SHORT_FORM` | `auto_expert_disagreement` |
| 7 | G01 | `Irafu-133_at-2` | Irafu | ryukyu | `133_at` | 131 | ɴ | 1 | 0.9206 |  | 1.000 | 0.625 | 0.250 | 0.796 | `SHORT_FORM` | `auto_expert_disagreement` |
| 8 | G04 | `Hiroshima-178_dust-1` | Hiroshima | mainland | `178_dust` | 291 | gomi | 4 | 0.9178 | 0.667 | 1.000 | 0.917 | 0.429 | 0.742 | `` | `irregular_correspondence;auto_expert_disagreement` |
| 9 | G05 | `Ikema-24_lightening-1` | Ikema | ryukyu | `24_lightening` | 390 | ɴnabikai | 8 | 0.9110 |  | 0.875 | 0.556 | 0.924 | 0.113 | `` | `ryukyu_form_close_to_mainland_set;auto_expert_disagreement` |
| 10 | G03 | `Naze-176_stickwood-1` | Naze | ryukyu | `176_stickwood` | 280 | boː | 2 | 0.9008 | 1.000 | 1.000 | 0.556 | 0.920 | 0.048 | `SHORT_FORM` | `ryukyu_form_close_to_mainland_set;irregular_correspondence` |
| 11 | G03 | `Ishigaki-176_stickwood-1` | Ishigaki | ryukyu | `176_stickwood` | 280 | boː | 2 | 0.9008 | 1.000 | 1.000 | 0.556 | 0.920 | 0.048 | `SHORT_FORM` | `ryukyu_form_close_to_mainland_set;irregular_correspondence` |
| 12 | G06 | `OldJapanese-94_tosit-1` | OldJapanese | mainland | `94_tosit` | 654 | wiru | 4 | 0.8996 |  | 0.600 | 1.000 | 1.000 | 0.952 | `HISTORICAL` | `auto_expert_disagreement;historical_variety` |
| 13 | G07 | `Miyazaki-127_tohit-1` | Miyazaki | mainland | `127_tohit` | 111 | kurasuru | 8 | 0.8993 | 0.750 | 0.750 | 1.000 | 1.000 | 0.143 | `` | `irregular_correspondence;auto_expert_disagreement` |
| 14 | G08 | `Kagoshima-150_tovomit-1` | Kagoshima | mainland | `150_tovomit` | 191 | aguQ | 4 | 0.8988 |  | 0.600 | 1.000 | 1.000 | 0.931 | `` | `auto_expert_disagreement` |
| 15 | G09 | `Yonaguni-6_new-1` | Yonaguni | ryukyu | `6_new` | 533 | atarasaɴ | 8 | 0.8960 | 0.800 | 0.750 | 1.000 | 1.000 | 0.106 | `` | `irregular_correspondence;auto_expert_disagreement` |
| 16 | G04 | `Tarama-178_dust-1` | Tarama | ryukyu | `178_dust` | 291 | gomi | 4 | 0.8954 | 0.333 | 1.000 | 0.778 | 0.714 | 0.742 | `` | `ryukyu_form_close_to_mainland_set;auto_expert_disagreement` |
| 17 | G10 | `OldJapanese-15_that-1` | OldJapanese | mainland | `15_that` | 189 | kare | 4 | 0.8941 | 0.333 | 0.750 | 1.000 | 1.000 | 0.800 | `HISTORICAL` | `auto_expert_disagreement;historical_variety` |
| 18 | G03 | `Okinawa-176_stickwood-1` | Okinawa | ryukyu | `176_stickwood` | 280 | boː | 2 | 0.8938 |  | 1.000 | 0.556 | 0.920 | 0.048 | `SHORT_FORM` | `ryukyu_form_close_to_mainland_set` |
| 19 | G11 | `Hachijyo-64_toeat-1` | Hachijyo | mainland | `64_toeat` | 548 | kamu | 4 | 0.8930 |  | 0.667 | 1.000 | 1.000 | 0.200 | `` | `auto_expert_disagreement` |
| 20 | G11 | `Naze-64_toeat-1` | Naze | ryukyu | `64_toeat` | 548 | kamjuɴ | 6 | 0.8930 |  | 0.667 | 1.000 | 1.000 | 0.200 | `` | `auto_expert_disagreement` |
| 21 | G12 | `Yonaguni-21_painfulsick-1` | Yonaguni | ryukyu | `21_painfulsick` | 380 | damuɴ | 5 | 0.8869 | 0.667 | 0.600 | 1.000 | 1.000 | 0.933 | `` | `irregular_correspondence;auto_expert_disagreement` |
| 22 | G13 | `Yonaguni-174_old-1` | Yonaguni | ryukyu | `174_old` | 271 | Furumunu | 8 | 0.8865 | 1.000 | 0.625 | 0.500 | 0.924 | 0.964 | `` | `irregular_correspondence;auto_expert_disagreement` |
| 23 | G05 | `Naze-24_lightening-1` | Naze | ryukyu | `24_lightening` | 390 | çikjara | 7 | 0.8802 | 1.000 | 0.714 | 0.556 | 0.924 | 0.113 | `` | `irregular_correspondence;auto_expert_disagreement` |
| 24 | G14 | `Akita-21_painfulsick-1` | Akita | mainland | `21_painfulsick` | 381 | jamu | 4 | 0.8785 | 0.667 | 0.800 | 0.952 | 0.857 | 0.059 | `` | `mainland_form_close_to_ryukyu_set;irregular_correspondence` |
| 25 | G15 | `Hateruma-142_tosleep-1` | Hateruma | ryukyu | `142_tosleep` | 169 | nuQFuɴ | 6 | 0.8764 | 1.000 | 0.500 | 1.000 | 1.000 | 0.933 | `` | `irregular_correspondence;auto_expert_disagreement` |
| 26 | G16 | `Okinawa-148_ash-1` | Okinawa | ryukyu | `148_ash` | 180 | heː | 2 | 0.8764 |  | 1.000 | 0.111 | 0.830 | 0.923 | `SHORT_FORM` | `ryukyu_form_close_to_mainland_set;auto_expert_disagreement` |
| 27 | G17 | `Okinawa-93_sand-1` | Okinawa | ryukyu | `93_sand` | 643 | ʃina | 4 | 0.8739 | 0.500 | 1.000 | 0.889 | 0.979 | 0.030 | `` | `ryukyu_form_close_to_mainland_set` |
| 28 | G18 | `Ikema-28_thin-1` | Ikema | ryukyu | `28_thin` | 402 | Qsukai | 6 | 0.8736 | 0.500 | 0.667 | 0.667 | 0.942 | 0.963 | `` | `auto_expert_disagreement` |
| 29 | G19 | `Naze-118_what-1` | Naze | ryukyu | `118_what` | 81 | dïɴ | 3 | 0.8710 |  | 0.667 | 1.000 |  | 0.500 | `` | `auto_expert_disagreement` |
| 30 | G20 | `Hyogo-86_tongue-1` | Hyogo | mainland | `86_tongue` | 616 | ʃita | 4 | 0.8688 | 1.000 | 1.000 | 0.333 | 0.238 | 0.049 | `` | `irregular_correspondence` |
| 31 | G21 | `Taketomi-3_toyawn-1` | Taketomi | ryukyu | `3_toyawn` | 408 | nubi | 4 | 0.8682 |  | 0.600 | 1.000 |  | 0.964 | `` | `auto_expert_disagreement` |
| 32 | G22 | `Yonaguni-93_sand-1` | Yonaguni | ryukyu | `93_sand` | 647 | tʃinaɴ | 5 | 0.8678 |  | 0.600 | 1.000 |  | 0.962 | `` | `auto_expert_disagreement` |
| 33 | G23 | `OldJapanese-10_heshe-1` | OldJapanese | mainland | `10_heshe` | 5 | ?anuQtʃu | 7 | 0.8677 | 0.600 | 0.571 | 1.000 | 1.000 | 0.500 | `HISTORICAL` | `irregular_correspondence;auto_expert_disagreement;historical_variety` |
| 34 | G16 | `Kochi-148_ash-1` | Kochi | mainland | `148_ash` | 180 | hai | 3 | 0.8653 | 1.000 | 1.000 | 0.208 | 0.192 | 0.103 | `` | `irregular_correspondence;auto_expert_disagreement` |
| 35 | G16 | `Kyoto-148_ash-1` | Kyoto | mainland | `148_ash` | 180 | hai | 3 | 0.8653 | 1.000 | 1.000 | 0.208 | 0.192 | 0.103 | `` | `irregular_correspondence;auto_expert_disagreement` |
| 36 | G24 | `Oita-133_at-1` | Oita | mainland | `133_at` | 60 | dʒi | 2 | 0.8650 |  | 0.500 | 1.000 | 1.000 | 0.964 | `SHORT_FORM` | `auto_expert_disagreement` |
| 37 | G25 | `Okinawa-133_at-2` | Okinawa | ryukyu | `133_at` | 130 | neː | 2 | 0.8642 |  | 0.500 | 1.000 | 1.000 | 0.959 | `SHORT_FORM` | `auto_expert_disagreement` |
| 38 | G02 | `Fukui-176_stickwood-1` | Fukui | mainland | `176_stickwood` | 281 | bai | 3 | 0.8635 | 0.500 | 0.667 | 0.979 | 0.667 | 0.862 | `` | `auto_expert_disagreement` |
| 39 | G08 | `Ishigaki-150_tovomit-1` | Ishigaki | ryukyu | `150_tovomit` | 191 | agiruɴ | 6 | 0.8629 |  | 0.500 | 1.000 | 1.000 | 0.931 | `` | `auto_expert_disagreement` |
| 40 | G26 | `Taketomi-102_egg-1` | Taketomi | ryukyu | `102_egg` | 12 | koːma | 4 | 0.8625 |  | 0.500 | 1.000 | 1.000 | 0.927 | `` | `auto_expert_disagreement` |
| 41 | G27 | `Naze-3_toyawn-1` | Naze | ryukyu | `3_toyawn` | 406 | akubi | 5 | 0.8613 | 0.500 | 1.000 | 0.333 | 0.889 | 0.046 | `` | `ryukyu_form_close_to_mainland_set` |
| 42 | G28 | `Akita-157_mother-1` | Akita | mainland | `157_mother` | 218 | aba | 3 | 0.8599 | 0.200 | 0.667 | 0.979 | 0.909 | 0.600 | `` | `auto_expert_disagreement` |
| 43 | G29 | `Hateruma-56_dry-1` | Hateruma | ryukyu | `56_dry` | 511 | karuguɴ | 7 | 0.8596 | 1.000 | 0.571 | 0.889 | 0.976 | 0.089 | `` | `irregular_correspondence;auto_expert_disagreement` |
| 44 | G30 | `Gunma-61_fog-1` | Gunma | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 45 | G30 | `Tochigi-61_fog-1` | Tochigi | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 46 | G30 | `Saitama-61_fog-1` | Saitama | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 47 | G30 | `Hiroshima-61_fog-1` | Hiroshima | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 48 | G30 | `Gifu-61_fog-1` | Gifu | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 49 | G30 | `Oita-61_fog-1` | Oita | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 50 | G30 | `Kanagawa-61_fog-1` | Kanagawa | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 51 | G30 | `Fukui-61_fog-1` | Fukui | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 52 | G30 | `MiddleJapanese-61_fog-1` | MiddleJapanese | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `HISTORICAL` | `auto_expert_disagreement;historical_variety` |
| 53 | G30 | `Nagasaki-61_fog-1` | Nagasaki | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 54 | G30 | `Niigata-61_fog-1` | Niigata | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 55 | G30 | `Miyazaki-61_fog-1` | Miyazaki | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 56 | G30 | `Hokkaido-61_fog-1` | Hokkaido | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 57 | G30 | `Wakayama-61_fog-1` | Wakayama | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 58 | G30 | `Shiga-61_fog-1` | Shiga | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 59 | G30 | `Nara-61_fog-1` | Nara | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 60 | G30 | `Kumamoto-61_fog-1` | Kumamoto | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 61 | G30 | `Hachijyo-61_fog-1` | Hachijyo | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 62 | G30 | `Kyoto-61_fog-1` | Kyoto | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 63 | G30 | `Fukuoka-61_fog-1` | Fukuoka | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 64 | G30 | `Tottori-61_fog-1` | Tottori | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 65 | G30 | `Yamanashi-61_fog-1` | Yamanashi | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 66 | G30 | `Miyagi-61_fog-1` | Miyagi | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 67 | G30 | `Chiba-61_fog-1` | Chiba | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 68 | G30 | `Aichi-61_fog-1` | Aichi | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 69 | G30 | `Ishikawa-61_fog-1` | Ishikawa | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 70 | G30 | `Fukushima-61_fog-1` | Fukushima | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 71 | G30 | `Nagano-61_fog-1` | Nagano | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 72 | G30 | `Okayama-61_fog-1` | Okayama | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 73 | G30 | `Tokyo-61_fog-1` | Tokyo | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 74 | G30 | `Kochi-61_fog-1` | Kochi | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 75 | G30 | `Yamaguchi-61_fog-1` | Yamaguchi | mainland | `61_fog` | 538 | kiri | 4 | 0.8584 |  | 1.000 | 0.271 | 0.222 | 0.072 | `` | `auto_expert_disagreement` |
| 76 | G31 | `Tokushima-45_tosniffsmell-1` | Tokushima | mainland | `45_tosniffsmell` | 465 | kadzamu | 7 | 0.8582 | 0.500 | 0.750 | 0.771 | 0.421 | 0.257 | `` | `auto_expert_disagreement` |
| 77 | G31 | `Miyazaki-45_tosniffsmell-1` | Miyazaki | mainland | `45_tosniffsmell` | 465 | kadzamu | 7 | 0.8582 | 0.500 | 0.750 | 0.771 | 0.421 | 0.257 | `` | `auto_expert_disagreement` |
| 78 | G31 | `Kagoshima-45_tosniffsmell-1` | Kagoshima | mainland | `45_tosniffsmell` | 465 | kadzuN | 6 | 0.8582 | 0.500 | 0.750 | 0.771 | 0.421 | 0.257 | `` | `auto_expert_disagreement` |
| 79 | G32 | `Okinawa-15_that-1` | Okinawa | ryukyu | `15_that` | 187 | ari | 3 | 0.8547 |  | 0.667 | 0.833 | 0.979 | 0.068 | `` | `auto_expert_disagreement` |
| 80 | G32 | `Naze-15_that-1` | Naze | ryukyu | `15_that` | 187 | arï | 3 | 0.8547 |  | 0.667 | 0.833 | 0.979 | 0.068 | `` | `auto_expert_disagreement` |
| 81 | G20 | `Aichi-86_tongue-1` | Aichi | mainland | `86_tongue` | 616 | ʃita | 4 | 0.8537 |  | 1.000 | 0.333 | 0.238 | 0.049 | `` | `no_strong_signal` |
| 82 | G20 | `Kyoto-86_tongue-1` | Kyoto | mainland | `86_tongue` | 616 | ʃita | 4 | 0.8537 |  | 1.000 | 0.333 | 0.238 | 0.049 | `` | `no_strong_signal` |
| 83 | G20 | `Mie-86_tongue-1` | Mie | mainland | `86_tongue` | 616 | ʃita | 4 | 0.8537 |  | 1.000 | 0.333 | 0.238 | 0.049 | `` | `no_strong_signal` |
| 84 | G20 | `Kagawa-86_tongue-1` | Kagawa | mainland | `86_tongue` | 616 | ʃita | 4 | 0.8537 |  | 1.000 | 0.333 | 0.238 | 0.049 | `` | `no_strong_signal` |
| 85 | G20 | `Kochi-86_tongue-1` | Kochi | mainland | `86_tongue` | 616 | ʃita | 4 | 0.8537 |  | 1.000 | 0.333 | 0.238 | 0.049 | `` | `no_strong_signal` |
| 86 | G20 | `Oita-86_tongue-1` | Oita | mainland | `86_tongue` | 616 | ʃita | 4 | 0.8537 |  | 1.000 | 0.333 | 0.238 | 0.049 | `` | `no_strong_signal` |
| 87 | G20 | `Saga-86_tongue-1` | Saga | mainland | `86_tongue` | 616 | ʃita | 4 | 0.8537 |  | 1.000 | 0.333 | 0.238 | 0.049 | `` | `no_strong_signal` |
| 88 | G20 | `Yamaguchi-86_tongue-1` | Yamaguchi | mainland | `86_tongue` | 616 | ʃita | 4 | 0.8537 |  | 1.000 | 0.333 | 0.238 | 0.049 | `` | `no_strong_signal` |
| 89 | G20 | `Hachijyo-86_tongue-1` | Hachijyo | mainland | `86_tongue` | 616 | ʃita | 4 | 0.8537 |  | 1.000 | 0.333 | 0.238 | 0.049 | `` | `no_strong_signal` |
| 90 | G20 | `Kanagawa-86_tongue-1` | Kanagawa | mainland | `86_tongue` | 616 | ʃita | 4 | 0.8537 |  | 1.000 | 0.333 | 0.238 | 0.049 | `` | `no_strong_signal` |
| 91 | G20 | `Kumamoto-86_tongue-1` | Kumamoto | mainland | `86_tongue` | 616 | ʃita | 4 | 0.8537 |  | 1.000 | 0.333 | 0.238 | 0.049 | `` | `no_strong_signal` |
| 92 | G20 | `MiddleJapanese-86_tongue-1` | MiddleJapanese | mainland | `86_tongue` | 616 | ʃita | 4 | 0.8537 |  | 1.000 | 0.333 | 0.238 | 0.049 | `HISTORICAL` | `historical_variety` |
| 93 | G20 | `OldJapanese-86_tongue-1` | OldJapanese | mainland | `86_tongue` | 616 | ʃita | 4 | 0.8537 |  | 1.000 | 0.333 | 0.238 | 0.049 | `HISTORICAL` | `historical_variety` |
| 94 | G20 | `Osaka-86_tongue-1` | Osaka | mainland | `86_tongue` | 616 | ʃita | 4 | 0.8537 |  | 1.000 | 0.333 | 0.238 | 0.049 | `` | `no_strong_signal` |
| 95 | G20 | `Fukuoka-86_tongue-1` | Fukuoka | mainland | `86_tongue` | 616 | ʃita | 4 | 0.8537 |  | 1.000 | 0.333 | 0.238 | 0.049 | `` | `no_strong_signal` |
| 96 | G20 | `Tottori-86_tongue-1` | Tottori | mainland | `86_tongue` | 616 | ʃita | 4 | 0.8537 |  | 1.000 | 0.333 | 0.238 | 0.049 | `` | `no_strong_signal` |
| 97 | G20 | `Yamanashi-86_tongue-1` | Yamanashi | mainland | `86_tongue` | 616 | ʃita | 4 | 0.8537 |  | 1.000 | 0.333 | 0.238 | 0.049 | `` | `no_strong_signal` |
| 98 | G20 | `Kagoshima-86_tongue-1` | Kagoshima | mainland | `86_tongue` | 616 | ʃita | 4 | 0.8537 |  | 1.000 | 0.333 | 0.238 | 0.049 | `` | `no_strong_signal` |
| 99 | G20 | `Shiga-86_tongue-1` | Shiga | mainland | `86_tongue` | 616 | ʃita | 4 | 0.8537 |  | 1.000 | 0.333 | 0.238 | 0.049 | `` | `no_strong_signal` |
| 100 | G20 | `Shimane-86_tongue-1` | Shimane | mainland | `86_tongue` | 616 | ʃita | 4 | 0.8537 |  | 1.000 | 0.333 | 0.238 | 0.049 | `` | `no_strong_signal` |

---

## 返却用アノテーション CSV 仕様（ステップ2 ゲート1 受け入れ形式）

- `results/phase2/annotated_patterns_top50.csv`（またはリポジトリ指定パス）: 必須キー列 `rank`（1–50）および質的評価列（例: `sound_law_status`, `linguistic_note`）。
- `results/phase2/annotated_borrowing_top100.csv`: 必須キー列 `form_id`（`ID`）または `group_id`、判定列（例: `borrowing_status`, `mask_in_dataset_c` [true/false], `note`）。
