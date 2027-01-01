# japonic-historical-linguistics

計算歴史言語学パイプライン。CLDFを基盤に、データベース統合、音韻法則抽出と借用語分離、統計的系統推定を一貫して行う独立実験プロジェクト。

- 対象: 第1フェーズは日琉語族。第2フェーズで韓国語族などの対照データを混ぜ偽陽性テスト
- 目的: 系統推定の再現、音韻法則と借用語の統計的分離。知見は人工言語Logiの設計検証にも応用
- データ: lexibank/leejaponic、grambank/grambank（いずれもCC-BY-4.0）。データ本体はこのリポジトリに含めず、`data/`の取得スクリプトで取得する
- 計算: 前処理〜音韻法則抽出〜Rネットワーク解析はMac mini、BEAST2 MCMC本番はGoogle Colab
- 進捗・役割分担: Google Drive「マイドライブ/５AI/計算歴史言語学パイプライン/プロジェクト概要・役割分担・進捗.md」

## 役割分担

| 担当 | 役割 |
|---|---|
| はね（Muse） | 司令塔。指示出し、進捗管理、検証、報告 |
| Antigravity | データ収集・全体管理、Mac mini上の実行 |
| Claude Code | 統計アルゴリズム実装・デバッグ、BEAST2 XML生成 |
| Gemini | 音韻法則の文献照合・質的解釈 |

## 構成

- `data/` 取得スクリプトと外部マッピング表（データ本体は含めない）
  - `fetch_leejaponic.py`, `fetch_grambank.py`: CLDF 取得（SHA256 を記録）
  - `glottocode_corrections.csv`: Glottocode 修正表（原データは改変しない）
- `scripts/` 前処理・解析スクリプト
  - `build_language_tree.py`: 専門家同源判定による NJ 系統樹（第0フェーズ補足）
  - `01_diagnose_glottocodes.py` / `02_lexstat_benchmark.py` / `03_error_analysis.py`: 第1フェーズ
- `notebooks/` 探索用ノートブック
- `results/` 解析結果（要約のみ）
- `docs/` 設計メモ
