G1監査（Duet）の記録

このフォルダは、S3の鎖84本をDuetが2026-12-18（JST）に再計算した監査の一式である。2027-01-01に置いた事後の記録で、事前固定ではない。中身は12-18の版から変えていない。

ファイル
- G1監査_S3正式判定_20261218.md：監査の本文と正式判定
- G1監査_S3正式判定_20261218.json：数値の一式
- judge_duet_all.json：Duetの再計算にs3_judge.pyをかけた出力
- eval/：84鎖それぞれの再計算の結果
- ctl/：陽性対照（seed 105）と陰性対照（真の樹T1、T2）
- extra_pair_*.json、extra_single_all.jsonl：2鎖4組の分岐頻度の比較、開始の樹、前半と後半の比較
- tools/g1_extra.py：追加検査のスクリプト。作業環境の絶対パスが残っているので、動かすときはs3tree.pyのある場所に直す
- DECISIONS_AND_DISCLOSURES_20270101.md：2027-01-01に決めたことと開示
- SHA256SUMS.txt：このフォルダのファイルのSHA256

../g1_recalc/SHA256SUMS.txt は eval_recalc/ の84件を挙げているが、そのフォルダはコミットされていない。eval/ の84件は、同名のファイルとSHA256がすべて一致する。

入れていないもの：鎖のlogとtrees.gz（大きいため）、ファイル取得用の補助スクリプト2本、leejaponicの元データ。
