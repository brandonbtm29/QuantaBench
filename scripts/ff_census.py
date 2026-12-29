"""FF-PIPE census: which chemical groups keep ``--ff oplsaa-pf`` from typing the molecules of a list, and in what
order adding them unlocks the most molecules.

    python scripts/ff_census.py LIST.csv [--where set="training set"] [--smiles smiles] [--name name] [--names]

Reads a CSV with a SMILES column, types every molecule with today's ``md.oplsaa_pf``, and for each refused molecule
finds the missing groups (``quantabench.md.ff_census``). Prints, as Markdown: how many
molecules need each group, how many need that group alone, and the greedy order (the group that unlocks the most
molecules first, given the groups already added). ``--names`` lists the molecules per group. The list stays where
it is: nothing is copied, and no column but the SMILES and the name is read. ``quantabench-cli ff coverage --groups``
gives the same count for any list QuantaBench reads.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

from quantabench.md.ff_census import report


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("csv", type=Path)
    ap.add_argument("--smiles", default="smiles", help="the SMILES column (default: smiles)")
    ap.add_argument("--name", default="name", help="the name column, for --names (default: name)")
    ap.add_argument("--where", action="append", default=[], metavar="COLUMN=VALUE", help="keep only these rows (may repeat)")
    ap.add_argument("--names", action="store_true", help="list the refused molecules with their groups")
    ap.add_argument("--top", type=int, help="only the first N rows of each table")
    a = ap.parse_args(argv)
    csv.field_size_limit(10 ** 9)
    with open(a.csv, encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    for cond in a.where:
        col, _, val = cond.partition("=")
        rows = [r for r in rows if r.get(col) == val]
    print(report([r[a.smiles] for r in rows], [r.get(a.name, "") for r in rows], a.names, a.top))
    return 0


if __name__ == "__main__":
    sys.exit(main())
