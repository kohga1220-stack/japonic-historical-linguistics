# 第2フェーズ コード実装と smoke 結果（Claude Code）

作成 2026-12-11。ブランチ `phase2-copar-borrowing`（`4c39f5e` → Antigravity `8afadc5`（04）の上に積んだ）。
本番の全量実行は Antigravity が Mac mini で行う。Claude Code は実装と smoke のみ。
04（`scripts/04_quick_diagnostics.py` とその出力）には手を加えていない。

## 0. 実行環境（smoke）

- Claude Code クラウドコンテナ（Linux、4コア、単一プロセス）。指示の作業ディレクトリ `~/.gemini/antigravity/scratch/comp-hist-ling` は Mac mini 上のため、このセッションからは参照できない。リポジトリのクローンで実行した
- Python 3.13.18 / lingrex 1.4.2 / lingpy 2.6.14 / numpy 2.5.3 / pandas 3.0.5 / scipy 1.18.1 / tabulate 0.10.0 / biopython 1.88
- Mac mini（Python 3.14.4）とは Python の版が違う。下の verify 手順で差分を確認すること

## 1. API 確認結果（コードを書く前に実施）

`scripts/00_check_api_phase2.py` の出力全文は `results/phase2/api_check.md`。05 / 06 が依存する点:

| API | 確認したシグネチャ / 挙動 | 実装での扱い |
|---|---|---|
| `CoPaR.__init__` | `(wordlist, minrefs=3, ref='cogids', structure='structure', missing='Ø', gap='-', irregular='!?', **kw)` | 既定の `ref` は部分同源用の `cogids`。今回は単一同源なので `ref='cogid'` を明示 |
| `structure` 列 | `_check()` が「構造記号の数 = 整列の非ギャップ分節数」を検査する | 記号を**空白区切り**で渡す（`"A X B Z"`）。区切らないと全行エラーになることを確認 |
| `get_sites()` | `self.sites[(cogid, pos)] = [struc, 反射タプル]`。言語数 `minrefs` 以上の同源セットのみ | サイト表として保存し、ギャップ率と層を付ける |
| `cluster_sites(match_threshold=1, score_mode='pairs')` | 貪欲クリーク被覆。`self.clusters[(struc, consensus)] = [(cogid, pos), …]` | 既定値のまま |
| `sites_to_pattern(threshold=1)` | `self.patterns[(cogid, pos)] = [(size, struc, consensus), …]` | 実行のみ |
| `predict_words(**kw)` | 学習時と同じデータの欠損言語を予測する（ホールドアウトを想定していない） | 概念単位 CV のため、同じ規則（構造記号が同じ・矛盾なし・1つ以上一致・クラスタサイズで投票）を `phase2_common.PatternPredictor` で再実装 |
| `positions_from_prostrings` | 列の構造記号 = 列で最初の非ギャップ分節の記号 | CV でも同じ規則を使用 |
| `lingpy.Alignments(…, ref='cogid')` + `align()` | 既定は progressive、SCA モデル | 05 で同源セットごとに多重整列 |
| `prosodic_string(tokens)` | 既定出力は韻律記号（例 `a w o ʃ i` → `XBYBZ`）、`_output='cv'` で CV 列 | prosodic 環境は既定出力を使用、none 環境は全分節 `X` |

## 2. 実装

| ファイル | 内容 |
|---|---|
| `scripts/00_check_api_phase2.py` | lingrex / lingpy の実シグネチャを Markdown に出力 |
| `scripts/phase2_common.py` | 多重整列、CoPaR 実行、パターン予測器（言語間の矛盾判定をベクトル化） |
| `scripts/05_copar_patterns.py` | Track1（専門家）/ Track2（自動 lexstat@0.65）の CoPaR、minrefs 2/3/5、環境 none/prosodic、ギャップ率50%超の層、概念5分割 CV、Track 比較、上位50パターン |
| `scripts/06_borrowing_candidates.py` | 生特徴量5列、`borrowing_suspicion_score`（0–1）、`candidate_layer_tag`、上位100 |

05 の要点
- **ギャップ率:** サイトの非欠損反射のうち `-` の割合。50%超を `high_gap` とし、`config_summary.csv` に件数と割合、`track_comparison.csv` に全体と `low_gap` の両方を出す
- **Track 比較:** 3種類を出す
  - パターン完全一致の Jaccard（`jaccard_exact`）
  - パターンを言語ペアの対応（構造, 言語i:音, 言語j:音）に分解し、支持サイト数2以上の対応集合で取った Jaccard（`jaccard_corr`）
  - 対応ごとの支持サイト数の Spearman 順位相関（和集合で欠けた側を0とするもの／共通部分のみ）
- **交差検証:** 概念を seed 42 で5分割し、学習概念だけでパターンを学習する。テスト同源セット（言語数 ≥ minrefs+1）から1言語を隠して予測し、予測器は3つを比べる
  - `copar`: 該当パターンがない列は予測なし
  - `copar+fallback`: 予測なしの列を列多数決で補う
  - `baseline`: 列多数決
  - 列ごとの正解は、隠した語形を含めて整列したテスト側の整列から取る。そのため**列の切り方には隠した語形の情報がわずかに入る**（反射音の予測自体には使っていない）

06 の生特徴量（大きいほど要確認）
1. `f1_corr_irregularity`: Track1 の CoPaR パターンで、その言語の反射を自分のクラスタを除いて leave-one-out 予測したときに外れた割合
2. `f2_cross_region_similarity`: 同じ概念の他地域（本土↔琉球）の語形との最大類似度
3. `f3_own_region_rarity`: 同じ地域の他変種のうち、同じ同源セットに属さない割合
4. `f4_cogset_other_region_share`: 同源セットの他メンバーに占める他地域の変種の割合
5. `f5_expert_auto_disagreement`: 専門家判定と自動判定の語形別 B-cubed F1 を1から引いた値

- **スコア:** 5つを百分位順位にし、利用できる特徴量（3つ以上）の単純平均を取る
- **タグ:** 規則ベースの記述にとどめ、断定はしない
- **出力の文言:** 出力 Markdown の冒頭に「借用の判定ではなく文献照合の優先順位付け」と明記した

## 3. smoke 基準値（seed=42）

条件
- `--cv default`: 交差検証は minrefs=3・prosodic のみ。パターン抽出と比較は minrefs 2/3/5 × 環境2種の全組み合わせ
- Track2 は第1フェーズ smoke の `autocog_runs100_seed42.tsv` の `lexstat@0.65`。**本番の runs=10000 とは異なる**

**決定性:** minrefs=3・prosodic を2回実行し（デバッグ実行と smoke）、サイト数・パターン数・比較値・CV 値が同一だった。06 も再実行で `borrowing_top100.csv` がバイト一致した

### 3.1 パターン抽出（`config_summary.csv`）

| Track | minrefs | 環境 | 使用同源セット | サイト | パターン | サイズ≥2 | high_gap サイト割合 |
|---|---|---|---|---|---|---|---|
| track1_expert | 3 | prosodic | 369 | 2,608 | 1,489 | 449 | 0.321 |
| track2_auto | 3 | prosodic | 347 | 2,527 | 1,511 | 455 | 0.344 |

全6条件の値は `results/phase2/smoke_seed42/config_summary.csv`。

### 3.2 Track1 と Track2 の比較（`track_comparison.csv`、全体層）

| minrefs | 環境 | jaccard_exact | jaccard_corr | spearman_union | spearman_common |
|---|---|---|---|---|---|
| 2 | none | 0.135 | 0.651 | 0.630 | 0.817 |
| 3 | none | 0.139 | 0.653 | 0.663 | 0.840 |
| 5 | none | 0.146 | 0.658 | 0.695 | 0.857 |
| 2 | prosodic | 0.135 | 0.643 | 0.652 | 0.859 |
| 3 | prosodic | 0.141 | 0.653 | 0.672 | 0.870 |
| 5 | prosodic | 0.147 | 0.671 | 0.709 | 0.886 |

low_gap 層は全条件で jaccard_corr が 0.02〜0.04 低い（例: m3 prosodic は 0.627）。

### 3.3 未観測語形予測（`cv_summary.csv`、minrefs=3・prosodic）

| Track | 隠した語形 | 被覆率 | copar 列正解率 | 同じ列の多数決 | hybrid 完全一致 | baseline 完全一致 | hybrid NED | baseline NED |
|---|---|---|---|---|---|---|---|---|
| track1_expert | 336 | 0.318 | 0.861 | 0.856 | 0.438 | 0.435 | 0.264 | 0.267 |
| track2_auto | 321 | 0.284 | 0.818 | 0.849 | 0.480 | 0.505 | 0.246 | 0.238 |

### 3.4 借用候補（`borrowing_top100.csv`、`borrowing_summary.md`）

- スコアは 11,363 語形中 11,356 で算出できた。f1 が出たのは 4,031（minrefs 以上の同源セットで、かつ予測可能なサイトがあるものに限られる）
- 上位100のタグ（重複あり）: auto_expert_disagreement 88、irregular_correspondence 27、ryukyu_form_close_to_mainland_set 13、historical_variety 7、mainland_form_close_to_ryukyu_set 5
- 上位100のうち 13 件は分節2つ以下の短い語形（例: 133_at の `ɴ`）

### 3.5 所要時間（このコンテナ）

- 05（smoke 全体）: 425 秒
  - 整列 1.3〜1.5 秒／回
  - CoPaR 18〜23 秒／条件×Track
  - CV（minrefs=3・prosodic）71〜74 秒／Track
- 06: 4 秒
- 本番 `--cv all --mask one` の推定: CoPaR 12回 × 約21秒 ＋ CV 12回 × 約73秒 で、**約20分**
- `--mask all` は未測定。予測部分が語形数に比例して増えるが、各 CV の主な時間は学習側の CoPaR（5 fold）なので、30〜40分程度と見込む（推定）

## 4. Antigravity 本番実行コマンド（Mac mini）

```bash
cd <リポジトリのクローン>            # 第1フェーズと同じクローン
git fetch origin && git checkout phase2-copar-borrowing && git pull --rebase origin phase2-copar-borrowing
source ~/.gemini/antigravity/scratch/comp-hist-ling/.venv/bin/activate
pip install "lingrex==1.4.2" "lingpy==2.6.14" scipy tabulate

# (0) API の版確認
python scripts/00_check_api_phase2.py --out results/phase2/api_check_macmini.md
diff <(sed 1,4d results/phase2/api_check.md) <(sed 1,4d results/phase2/api_check_macmini.md)

# (1) smoke の再現確認 (Track2 は第1フェーズ verify 時の runs=100 出力。smoke と同一内容のはず)
python scripts/05_copar_patterns.py --auto-tsv data/derived/autocog_verify_runs100_seed42.tsv \
    --cv default --seed 42 --tag verify_smoke_seed42
for f in config_summary.csv track_comparison.csv cv_summary.csv top50_patterns_track1.csv; do
  diff results/phase2/verify_smoke_seed42/$f results/phase2/smoke_seed42/$f && echo "same: $f"; done
python scripts/06_borrowing_candidates.py --copar-tag verify_smoke_seed42 \
    --auto-tsv data/derived/autocog_verify_runs100_seed42.tsv
diff results/phase2/verify_smoke_seed42/borrowing_top100.csv results/phase2/smoke_seed42/borrowing_top100.csv

# (2) 本番
python scripts/05_copar_patterns.py --auto-tsv data/derived/autocog_runs10000_seed42.tsv \
    --auto-col lexstat@0.65 --minrefs 2 3 5 --envs none prosodic --cv all --mask one --seed 42 --tag main_seed42
python scripts/06_borrowing_candidates.py --copar-tag main_seed42 --minrefs 3 --env prosodic \
    --auto-tsv data/derived/autocog_runs10000_seed42.tsv --auto-col lexstat@0.65
```

- (1) で差が出たら、まず `autocog_verify_runs100_seed42.tsv` と `autocog_runs100_seed42.tsv` が同一かを確認する（第1フェーズ verify で threshold_sweep が一致済みなので、同一のはず）。次に Python / lingpy / lingrex の版差を疑う
- GitHub に戻すのは `results/phase2/main_seed42/`（数百KB）。`data/derived/phase2/` は .gitignore 対象で、smoke 時点で 11MB

## 5. 解釈上の注意（smoke 時点）

1. **パターン完全一致の Jaccard は低い（0.13〜0.15）:** 59言語分の反射組が完全一致することはまれだから。対応単位の Jaccard（0.64〜0.67）と Spearman（共通部分で 0.82〜0.89）で読む
2. **CoPaR 予測の被覆率が約3割にとどまる:** 概念単位 CV では、テストのサイトが学習パターンと全言語で矛盾しないことがまれなため。予測できた列の正解率は、Track1 では同じ列の多数決とほぼ同等（0.861 vs 0.856）、Track2 では下回った（0.818 vs 0.849）。語形全体では hybrid と baseline の差は小さい。この点は本番の `--cv all` で条件ごとに確認すること
3. **06 のスコアは f5 と f3 に引っ張られやすい:**
   - f3 と f5 の Spearman 相関は 0.53。上位100の88件に auto_expert_disagreement が付いた
   - 短い語形（`ɴ` など）や上代・中世語が上位に入りやすい
   - 重み付けや語長の補正は、仕様変更になるため入れていない
4. **Track2 は smoke では runs=100 の自動判定:** 本番（runs=10000、第1フェーズで最適 0.65、F1 0.9417）とは異なるので、本番で Track 比較と f5 の値は変わる
5. **CV の列正解は隠した語形込みの整列から取っている**（§2 参照）。わずかに楽観側に偏る可能性がある
6. **地域区分は第1フェーズと同じ:** 琉球10地点、それ以外を本土とする。八丈・上代/中世日本語は本土側に入る

## 6. Drive 進捗欄 貼り付け用

```
[2026-12-11 Claude Code] 第2フェーズ コード実装・smoke 完了
- ブランチ phase2-copar-borrowing（Antigravity 04 の上に積み増し、04 は未変更）: scripts/00_check_api_phase2.py, 05_copar_patterns.py, 06_borrowing_candidates.py, phase2_common.py
- API 確認: lingrex 1.4.2 / lingpy 2.6.14（results/phase2/api_check.md）。CoPaR は ref='cogid' と空白区切りの structure 列が必要。predict_words はホールドアウト非対応のため同規則で再実装
- smoke（seed 42、Track2 は runs=100 の lexstat@0.65）: m3 prosodic で Track1 2,608 サイト / 1,489 パターン。Track1–2 の対応 Jaccard 0.653、Spearman（共通）0.870
- CV（m3 prosodic）: CoPaR 被覆率 0.318、被覆列の正解率 0.861（多数決 0.856）、hybrid 完全一致 0.438（baseline 0.435）
- 借用候補: スコア算出 11,356 語形、上位100を出力（判定ではなく文献照合の優先順位）。上位は自動・専門家の不一致と短い語形に偏る
- 本番推定: 05 --cv all 約20分（このコンテナ実測から）。コマンドは docs/progress_phase2_code.md §4
- 容量: data/derived/phase2 は 11MB（.gitignore）。100MB 超の配置なし
```
