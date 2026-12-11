"""lexibank/leejaponic (CC-BY-4.0) の CLDF 表を data/leejaponic/cldf/ に取得する。

使い方:
    python data/fetch_leejaponic.py [--ref master]

出典: Lee, S. & Hasegawa, T. (2011). Bayesian phylogenetic analysis supports an
agricultural origin of Japonic languages. Proc. R. Soc. B 278(1725), 3662-3669.
"""
from __future__ import annotations

import argparse
import hashlib
import urllib.request
from pathlib import Path

FILES = ["cldf-metadata.json", "forms.csv", "languages.csv", "parameters.csv", "cognates.csv"]
BASE = "https://raw.githubusercontent.com/lexibank/leejaponic/{ref}/cldf/{name}"
OUT = Path(__file__).resolve().parent / "leejaponic" / "cldf"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", default="master", help="ブランチ名・タグ・コミット (再現性のためタグ推奨)")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    lines = [f"ref: {args.ref}"]
    for name in FILES:
        url = BASE.format(ref=args.ref, name=name)
        with urllib.request.urlopen(url) as r:
            body = r.read()
        (OUT / name).write_bytes(body)
        digest = hashlib.sha256(body).hexdigest()
        lines.append(f"{digest}  {name}")
        print(f"{name}: {len(body):,} bytes")
    (OUT / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
