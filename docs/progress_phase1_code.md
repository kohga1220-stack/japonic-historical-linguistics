# 第1フェーズ コード実装と smoke 結果（Claude Code）

作成 2026-12-11。本番 `--runs 10000` は Antigravity が Mac mini で実行する（二重実行回避のため Claude Code は smoke のみ）。
この文書の数値は **Antigravity 本番結果の突き合わせ基準値**（smoke 時点の暫定値）。

## 1. 実装

| ファイル | 役割 |
|---|---|
| `data/fetch_leejaponic.py` / `data/fetch_grambank.py` | CLDF 取得、SHA256 記録（データ本体は .gitignore） |
| `data/glottocode_corrections.csv` | Glottocode 外部修正表（原データ非改変） |
| `scripts/common.py` | 読み込み、地域区分、評価指標（概念マクロ/マイクロ B-cubed、Pairwise、層別） |
| `scripts/01_diagnose_glottocodes.py` | Glottocode 診断と Grambank 階層マッピング |
| `scripts/02_lexstat_benchmark.py` | lexstat / sca / edit-dist / turchin × 閾値 0.30–0.80 (0.05 刻み) |
| `scripts/03_error_analysis.py` | 不一致ペアを Type A/B/C に分類、`mismatch_details.csv` |

設計上の要点
- 無加工ベースライン: 形態素分割・接辞除去なし。部分同源・複合語は不一致として記録し 03 で Type C に分類
- 2セット以上に属す語形 3 件は最初のセットを採用
- CLTS の `S/s` 形式の分節は BIPA 側（`/` の後）を使用（読み込み時のみ、原データ非改変）
- 距離行列は手法ごとに1回計算し全閾値で再利用。`LexStat.cluster()` と同じ既定値・同じ `flat_cluster('upgma')`。
  `--verify` で lexstat@0.55 の分割が `LexStat.cluster()` と同一であることを確認済み
- 地域区分: 琉球 = Naze, Okinawa, Hateruma, Hirara, Ikema, Irafu, Ishigaki, Taketomi, Tarama, Yonaguni。
  それ以外（Hachijyo、Old/Middle Japanese を含む）を本土とした
- 概念変異度 K = 専門家同源セット数（K1-2: 106 概念、K3-5: 76、K6+: 28）

## 2. smoke 暫定結果（基準値）

条件: `--runs 100 --seed 42`、lingpy 2.6.14、numpy 2.5.3、pandas 3.0.5、Python 3.13.18、クラスタリング UPGMA

データ SHA256（先頭16桁）: forms.csv `ce7f4ea5c0387be2`、cognates.csv `0df0da43f1fc8eb7`（全桁は `results/phase1/runs100_seed42/run_meta.json`）

| 手法 | 最適閾値 | 概念マクロ B-cubed F1（主） | マイクロ B-cubed F1 | Pairwise F1 |
|---|---|---|---|---|
| lexstat | 0.60 | **0.9274** | 0.9312 | 0.9475 |
| sca | 0.50 | 0.9221 | 0.9225 | 0.9336 |
| edit-dist | 0.80 | 0.9136 | 0.9202 | 0.9270 |
| turchin | – | 0.8336 | 0.8360 | 0.8355 |

lexstat@0.60 の層別
- Pairwise F1: 本土内 0.9683 / 琉球内 0.8740 / 本土-琉球間 0.8821
- 概念マクロ B-cubed F1: K1-2 0.9675 / K3-5 0.8932 / K6+ 0.8684
- 感度（語形 10 以上の概念のみ）: 概念マクロ B-cubed F1 0.9265（195 概念）。sca 0.9174 / edit-dist 0.9100 / turchin 0.8261。seed 43 の lexstat@0.65 は 0.9234

再現性
- 同じ seed・runs なら完全に決定的: PYTHONHASHSEED を 0 / 1 / 未設定で実行し、全 34 判定列と `threshold_sweep.csv` がバイト一致
- seed 感度（runs=100）: seed 43 では lexstat 最適閾値 0.65（F1 0.9261）。seed 42 でも 0.60 と 0.65 の差は 0.0005。
  sca / edit-dist / turchin は置換分布を使わないため seed に依存しない
- runs=10（`results/phase1/probe_runs10`）では lexstat 最適 0.45、F1 0.8842。runs が少ないと LexStat は不安定

不一致（lexstat@0.60）: 同一概念内ペア 327,265 中 26,684（8.15%）。Type A 11,530 / Type B 12,334 / Type C 2,820。
本土-琉球間ペアでは A（過剰統合）が多く（7,614 vs B 4,530）、本土内では B（過小統合）が多い（7,090 vs A 3,351）。

## 3. 本番 runs=10000 の推定時間

実測（このコンテナ、4コア、単一プロセス）: scorer 21.1 s（runs=10）、25–27 s（runs=100）。
線形近似 scorer ≈ 20.5 s + 0.061 s × runs → runs=10000 で **約 10–11 分**。
その他の段階（読み込み 3 s、距離行列 lexstat 17–19 s / sca 7–8 s / edit-dist 3 s、turchin 11 s、評価・樹比較 約1分）を足して
**全体で約 12–13 分**（Mac mini の CPU 性能によって前後）。LexStat の shuffle 標本数は言語ペアごとに min(runs, 語ペア数²≈3.6万) なので runs=10000 まで線形とみなせる。

## 4. Antigravity 本番実行コマンド

```bash
# リポジトリ（作業領域とは別にクローン推奨）
git clone https://github.com/kohga1220-stack/japonic-historical-linguistics.git
cd japonic-historical-linguistics
git checkout claude/exciting-euler-o9wwb0   # PR #1 マージ後は main

source ~/.gemini/antigravity/scratch/comp-hist-ling/.venv/bin/activate
pip install "lingpy==2.6.14" pandas numpy biopython matplotlib tabulate

python data/fetch_leejaponic.py
python data/fetch_grambank.py
# 既存クローンを使う場合は SHA256 を run_meta.json と照合のこと

# (0) 基準値の突き合わせ: smoke を再現し、差分ゼロを確認
python scripts/02_lexstat_benchmark.py --runs 100 --seed 42 --tag verify_runs100_seed42
diff results/phase1/verify_runs100_seed42/threshold_sweep.csv results/phase1/runs100_seed42/threshold_sweep.csv

# (1) 本番
python scripts/01_diagnose_glottocodes.py
python scripts/02_lexstat_benchmark.py --runs 10000 --seed 42 --tag runs10000_seed42
python scripts/03_error_analysis.py --tag runs10000_seed42
```

(0) で差が出た場合はライブラリ版または入力データの違い。版を揃えてから (1) へ進む。
GitHub に戻すのは `results/phase1/runs10000_seed42/`（`data/derived/` は .gitignore、7MB 程度）。

## 5. 残る懸念

1. lexstat の最適閾値が平坦（0.60–0.70 で F1 差 0.004 以内）で、seed で入れ替わる。本番でも最適閾値は ±0.05 の揺れを想定し、判断は F1 曲線全体で行う
2. edit-dist の最適 0.80 は格子の上端。真の最適はさらに上の可能性（仕様どおり格子は 0.30–0.80 のまま）
3. 語形が 10 未満の概念が 15（うち 1–2 語形が 12）。これらの語形 36 件の内訳は Old Japanese 14、Middle Japanese 13、Hateruma・Ishigaki・Yonaguni 各3。概念マクロ平均で等重みになり、1語形の概念は自明に F1=1。感度指標を併記した
4. Type C は分節列の包含・共有接頭/接尾辞による発見的判定。例: green の awoʃi / aoka のような形容詞語尾差は接頭共有が1分節のため B に残る
5. Grambank マッピングは本土 46 変種が nucl1643 に集約（祖先・近縁対応）、Kagoshima（sats1241）・Old/Middle Japanese は対応なし。文法特徴で方言差は見えない
6. Glottocode 修正のうち Aichi/Gifu（gifu1238 重複）は根拠となる調査地点情報がなく未解決のまま。Nara は親群 kink1238 での対応
7. 本土 = 琉球以外としたため、八丈・上代/中世日本語が本土層に入る。層別指標の解釈時に注意
8. NJ 樹比較（補助）: lexstat@0.60 の自動判定で作った樹は専門家判定の樹の split を 23/56 しか再現しない（正規化 RF 0.589）。概念単位の F1 が高くても系統樹は大きく変わりうる

## 6. Drive 進捗欄 貼り付け用

```
[2026-12-11 Claude Code] 第1フェーズ コード実装・smoke 完了
- GitHub PR #1（claude/exciting-euler-o9wwb0）: scripts/01_diagnose_glottocodes.py, 02_lexstat_benchmark.py, 03_error_analysis.py, common.py, data/glottocode_corrections.csv
- smoke（runs=100, seed=42, lingpy 2.6.14）: lexstat 最適閾値 0.60、概念マクロ B-cubed F1 0.9274（sca 0.9221 / edit-dist 0.9136 / turchin 0.8336）
- 再現性: 同 seed で完全一致（PYTHONHASHSEED 非依存）。seed 43 では最適 0.65（F1 0.9261）
- 本番 runs=10000 推定 約12–13分（Claude Code 環境実測からの線形外挿）。実行は Antigravity（コマンドは docs/progress_phase1_code.md §4）
- Glottocode: Hokkaido→hokk1249、Kagoshima→sats1241（nort2935 は奄美で誤り、新規発見）、Nara→kink1238（親群）、Aichi/Gifu 重複は未解決、MiddleJapanese は該当なし。Grambank 階層対応: 完全一致3、子孫1、祖先48、近縁4、なし3
- 補足（第0フェーズ追加）: 専門家判定による NJ 系統樹 results/language_tree/（琉球 100%、宮古 100%、八重山+与那国 100%）
- 懸念: lexstat 閾値の平坦さと seed 依存、edit-dist 最適が格子上端、語形10未満の概念15
- 容量: ローカル生成物は data/derived 7MB のみ（.gitignore）。100MB 超の配置なし
```
