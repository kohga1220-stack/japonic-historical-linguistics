"""grambank/grambank (CC-BY-4.0) の CLDF 表を data/grambank/cldf/ に取得する。

使い方:
    python data/fetch_grambank.py [--ref master] [--with-values]

既定は languages.csv のみ (Glottocode 階層マッピング用)。
--with-values で values.csv / parameters.csv / codes.csv も取得する (数十MB規模)。
"""
from __future__ import annotations

import argparse
import hashlib
import urllib.request
from pathlib import Path

BASE = "https://raw.githubusercontent.com/grambank/grambank/{ref}/cldf/{name}"
OUT = Path(__file__).resolve().parent / "grambank" / "cldf"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", default="master")
    ap.add_argument("--with-values", action="store_true")
    args = ap.parse_args()
    files = ["languages.csv"] + (["parameters.csv", "codes.csv", "values.csv"] if args.with_values else [])
    OUT.mkdir(parents=True, exist_ok=True)
    lines = [f"ref: {args.ref}"]
    for name in files:
        with urllib.request.urlopen(BASE.format(ref=args.ref, name=name)) as r:
            body = r.read()
        (OUT / name).write_bytes(body)
        lines.append(f"{hashlib.sha256(body).hexdigest()}  {name}")
        print(f"{name}: {len(body):,} bytes")
    (OUT / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
