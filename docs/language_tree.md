# 言語の木（NJ距離系統樹）メモ

再現: `python data/fetch_leejaponic.py && python scripts/build_language_tree.py`
（依存: numpy, pandas, matplotlib, biopython）

## 方法
- データ: lexibank/leejaponic（Lee & Hasegawa 2011）。59変種 × 210概念、同源判定は専門家判定（`Cognate_Detection_Method=expert`）
- 距離: 2変種がともに語形を持つ概念のうち、同源セットを共有しない割合（語彙統計学的距離）
- 樹: Neighbor-Joining（自前実装）、中点根付け
- 支持率: 概念を復元抽出するブートストラップ1000回（seed=20261211）

## 結果（`results/language_tree/split_support.csv` より）
- 琉球10地点（Naze, Okinawa, 宮古・八重山・与那国）がまとまる分岐: 100%
- 宮古（Hirara, Ikema, Irafu, Tarama）: 100% / 八重山＋与那国: 100% / Okinawa＋Naze: 94.8%
- 中点根は琉球群と本土群の間に落ちた（根の位置はNJでは推定されないため、外群やBEAST2で要検証）
- Old/Middle Japanese の姉妹関係: 86.2%
- Hachijyo の位置は不安定（Hachijyo＋琉球の分岐の支持率は39.8%で、本土側に付く図の配置も強くは支持されない）
- 本土方言内部は支持率の低い分岐が多い（例: 九州4地点 Kagoshima, Kumamoto, Miyazaki, Oita 66.1%、Kyoto＋Osaka 72.9%）。方言連続体や借用による網状性が疑われ、次段階でネットワーク解析（NeighborNet等）が必要

## データ上の注意
- `languages.csv` の Glottocode 対応に疑わしいものがある
  - Hokkaido: `hokk1243`、Family=Ainu。語形（te, çi, midzu, me）は日本語北海道方言
  - Kagoshima: `nort2935`（Northern Amami-Oshima）。語形（aoka, me, çi）は九州方言的で、奄美の Naze とは明確に異なる
  - MiddleJapanese, Nara は Glottocode なし
  - いずれも本解析では語形・同源判定のみを使うため結果には影響しないが、地理・Glottolog連携時は要修正
- `Loan` 列は全て空。借用語の分離は今後の課題
