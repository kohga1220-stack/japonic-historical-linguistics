"""第2フェーズ着手前の API 確認: lingrex / lingpy の実シグネチャを出力する。

05 / 06 が依存する関数の inspect.signature と docstring 冒頭を表示し、
`--out` に Markdown で保存する。Mac mini など別環境で版が変わっていないかの確認にも使う。

使い方: python scripts/00_check_api_phase2.py --out results/phase2/api_check.md
"""
from __future__ import annotations

import argparse
import importlib.metadata as md
import inspect
import platform
from pathlib import Path


def targets():
    from lingpy import Alignments, LexStat, Wordlist
    from lingpy.sequence.sound_classes import prosodic_string
    from lingrex import copar
    from lingrex.copar import CoPaR
    out = [("lingrex.copar.CoPaR.__init__", CoPaR.__init__)]
    for name in ("get_sites", "cluster_sites", "sites_to_pattern", "add_patterns", "irregular_patterns",
                 "predict_words", "positions_from_prostrings", "reflexes_from_pos", "purity",
                 "upper_bound", "write_patterns"):
        out.append((f"lingrex.copar.CoPaR.{name}", getattr(CoPaR, name)))
    for name in ("compatible_columns", "consensus_pattern", "score_patterns", "density"):
        out.append((f"lingrex.copar.{name}", getattr(copar, name)))
    out += [("lingpy.Alignments.__init__", Alignments.__init__),
            ("lingpy.Alignments.align", Alignments.align),
            ("lingpy.Wordlist.__init__", Wordlist.__init__),
            ("lingpy.LexStat.get_scorer", LexStat.get_scorer),
            ("lingpy.sequence.sound_classes.prosodic_string", prosodic_string)]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()
    lines = ["# lingrex / lingpy API 確認", "",
             f"- Python {platform.python_version()} / lingrex {md.version('lingrex')} / "
             f"lingpy {md.version('lingpy')}", ""]
    for name, obj in targets():
        doc = (inspect.getdoc(obj) or "").strip().splitlines()
        lines += [f"## `{name}`", "", "```", f"{inspect.signature(obj)}", "```",
                  "", (doc[0] if doc else "(docstring なし)"), ""]
    from lingpy.sequence.sound_classes import prosodic_string
    ex = "a w o ʃ i".split()
    lines += ["## 動作例", "", f"- prosodic_string({ex}) = `{prosodic_string(ex)}`",
              f"- prosodic_string({ex}, _output='cv') = `{prosodic_string(ex, _output='cv')}`", ""]
    text = "\n".join(lines)
    if args.out:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
