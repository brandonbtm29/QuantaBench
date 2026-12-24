"""``quantabench-cli columns``: the property recipes' results (pKa, partition coefficients, the weakest bond) for every molecule of a run or
a list, as columns of a CSV (``chem.extra_columns``, COL-1)."""

from __future__ import annotations

import csv
import sys
from pathlib import Path


def register(sub) -> None:
    from .chem.extra_columns import KINDS

    p = sub.add_parser("columns", help="pKa, partition coefficients or the weakest bond of every molecule of a run or a list, as columns to join to "
                                       "its descriptors",
                       description="Computes the chosen properties for each molecule and writes one row each, with the molecule's id. A stopped or "
                                   "repeated command goes on with the same --out file. In the window: Analyze > Columns > Compute more columns...",
                       epilog="columns: " + "; ".join(f"{k.key}: {k.label} ({k.time} each)" for k in KINDS.values()))
    p.add_argument("list", help="a run folder, or a CSV/Excel table with a SMILES column, or an SD file")
    p.add_argument("--add", action="append", required=True, metavar="KIND", help=f"what to compute: {', '.join(KINDS)}; may be repeated, or a list "
                                                                                   "with commas")
    p.add_argument("--out", required=True, metavar="FILE.csv")
    p.add_argument("--ph", type=float, default=7.4, help="for the ionized fraction (default 7.4)")
    p.add_argument("--jobs", type=int, default=0, help="molecules at a time (default: half of the processor's cores)")
    p.add_argument("-q", "--quiet", action="store_true")
    p.set_defaults(func=run)


def run(args) -> int:
    from .chem import extra_columns as X
    from .chem.pubchem_enrich import read_queries

    out = Path(args.out).expanduser()
    try:
        keys = [k for a in args.add for k in a.split(",") if k.strip()]
        names = X.columns(keys)
        queries = [q for q in read_queries(args.list) if q.smiles]
        if not queries:
            raise X.ExtraError(f"{args.list}: no molecule with a SMILES")
        have: dict[str, dict] = {}
        if out.is_file():
            with out.open(encoding="utf-8-sig", newline="") as fh:
                reader = csv.DictReader(fh)
                if reader.fieldnames != ["id", *names, X.NOTE]:
                    raise X.ExtraError(f"{out} has other columns than this command would write; give another --out")
                have = {r["id"]: r for r in reader}
        todo = [q for q in queries if str(q.id) not in have]
        if have and not args.quiet:
            print(f"{len(queries) - len(todo)} of {len(queries)} molecules are in {out} already", file=sys.stderr)

        def write() -> None:                                              # in the list's order, whatever finished first
            X.write_csv(out, [have[str(q.id)] for q in queries if str(q.id) in have], names)

        def on_row(row: dict) -> None:
            have[row["id"]] = row
            write()
            if not args.quiet:
                new = len(have) - (len(queries) - len(todo))
                print(f"  {new} of {len(todo)}: {row['id']}" + (f"  ({row[X.NOTE]})" if row.get(X.NOTE) else ""), file=sys.stderr, flush=True)

        X.run(todo, keys, ph=args.ph, jobs=args.jobs, on_row=on_row)
        write()
    except (ValueError, OSError) as exc:
        print(f"columns: {exc}", file=sys.stderr)
        return 2
    rows = [have[str(q.id)] for q in queries if str(q.id) in have]
    empty = sum(not any(str(r.get(c, "")) != "" for c in names) for r in rows)
    print(f"Wrote {len(rows)} molecules and {len(names)} columns to {out}" + (f"; {empty} have no value (see {X.NOTE})" if empty else ""))
    return 0
