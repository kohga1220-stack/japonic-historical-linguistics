# S2 順序 3（M1 × Dataset C）Duet 受け渡しパック（`K1b_OJwide`: seed 705・706）

- **作成日時**: 2026-12-15 JST
- **対象条件**: `M1_C_K1b_OJwide`（上代語末端年代事前 `U(650, 3000)`、中世語 `U(350, 650)`、FLC `StrictCladeModel` 古典語 2 末端共通速度倍率 `classicalRate ~ LogNormal(0, 1)`）
- **制約**: 年代推定は主張しない。封印済み `NichiRyuuLex` は未開封維持。基準未達は「判定不能」とし延長しない。

## 1. 順序 3 分担表（重複 0・欠落 0、計 6 鎖 × 10M）

| 条件 | シード | 担当 | XML (`results/discovery_s2/m1_c/xml/`) | XML SHA-256 |
| :--- | :---: | :--- | :--- | :--- |
| `M1_C_main` | `701`, `702` | **Antigravity**（Mac mini） | `M1_C_main.xml` | `58d77cb449a351b9e7f6997df8ff06007f646bb6004eee00588fc0a4462c2ed0` |
| `M1_C_K1a_MJwide` | `703`, `704` | **Antigravity**（Mac mini） | `M1_C_K1a_MJwide.xml` | `fc1b468eace48971856057c53e1b515bc4ca698bd52800ded03170c8c73d343f` |
| `M1_C_K1b_OJwide` | `705`, `706` | **Duet**（未実行・本パック引き継ぎ） | `M1_C_K1b_OJwide.xml` | `8ee827cc931cb67738d61f248082238f47a6f9e0fb10f03b560a9fcdb9d878fb` |

## 2. Duet 側実行コマンド（BEAST 2.7.7 + Babel 0.4.2 + BDSKY 1.5.1 + BEASTLabs 2.0.3 + FLC 1.2.0）

`M1_C_K1b_OJwide.xml` を各鎖ディレクトリに配置し、`-packagedir` で `BEAST.base 2.7.7` に固定して実行（各 10,000,000 step、`logEvery=2000`、burn-in 25%、延長なし）：

```bash
# Chain 1 (seed 705)
mkdir -p M1_C_K1b_OJwide_seed705 && cp M1_C_K1b_OJwide.xml M1_C_K1b_OJwide_seed705/
(cd M1_C_K1b_OJwide_seed705 && \
  beast -packagedir <BEAST_277_PKG_DIR> -threads 1 -seed 705 -overwrite \
    -D "chainLength=10000000,logEvery=2000" M1_C_K1b_OJwide.xml > stdout.txt 2>&1)

# Chain 2 (seed 706)
mkdir -p M1_C_K1b_OJwide_seed706 && cp M1_C_K1b_OJwide.xml M1_C_K1b_OJwide_seed706/
(cd M1_C_K1b_OJwide_seed706 && \
  beast -packagedir <BEAST_277_PKG_DIR> -threads 1 -seed 706 -overwrite \
    -D "chainLength=10000000,logEvery=2000" M1_C_K1b_OJwide.xml > stdout.txt 2>&1)
```

## 3. 出力配置先・独立再計算

- Drive 配置先: `マイドライブ/comp-hist-ling/s2_m1_c_20261215/`
  - Antigravity 担当 4 鎖（`701`, `702`, `703`, `704`）の `.log` / `.trees.gz` / 評価 JSON を同フォルダへ配置。
  - Duet 担当 2 鎖（`705`, `706`）完了後、S2 仕様 v1（`§2.2–§2.9`）に基づく K1b 判定および全 6 鎖の独立再計算・V0 総合判定を依頼。
