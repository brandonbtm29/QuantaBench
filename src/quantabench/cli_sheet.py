"""``quantabench-cli sheet``: everything about one molecule on one page (``chem.sheet``, SHEET-1).

    quantabench-cli sheet "perfluorobutanoic acid" --out pfba.html
    quantabench-cli sheet "OCCC(F)(F)C(F)(F)F" --name "2:2 FTOH" --with pka,partition,measured --ph 8
"""

from __future__ import annotations

import sys


def register(sub) -> None:
    from .chem.sheet import PARTS

    p = sub.add_parser("sheet", help="everything about one molecule on one page: computed values beside measured ones",
                       description="Runs the property recipes on one molecule and looks up what was measured: "
                                   + "; ".join(f"{k}: {v}" for k, v in PARTS.items()) + ". A part that cannot run here is named under the table.")
    p.add_argument("molecule", help="SMILES, or a name, a CAS RN or an InChIKey (looked up in PubChem)")
    p.add_argument("--name", default="", help="the page's title")
    p.add_argument("--with", dest="parts", action="append", default=[], metavar="PARTS",
                   help=f"what goes on it, comma-separated: {', '.join(PARTS)}, or all (default: all but bonds)")
    p.add_argument("--ph", type=float, default=7.4, help="for the charge and log D (default 7.4)")
    p.add_argument("--at", type=float, default=298.15, metavar="K", help="temperature of the measured values, K (default 298.15)")
    p.add_argument("--out", action="append", metavar="FILE", help="write it as .html (one file, with the pictures), .md or .json; may be repeated")
    p.add_argument("--runs", metavar="FOLDER", help="where your MD runs are (default: the output folder of the settings)")
    p.add_argument("--threads", type=int, default=0, help="processor threads (default: the recipes')")
    p.add_argument("--json", action="store_true")
    p.add_argument("-q", "--quiet", action="store_true", help="no progress on stderr")
    p.set_defaults(func=run)


def run(args) -> int:
    import json

    from . import settings
    from .chem import sheet as S

    names = [n for text in args.parts for n in text.split(",") if n.strip()]
    if [n.strip().lower() for n in names] == ["all"]:
        names = list(S.PARTS)

    def tick(i: int, n: int, what: str) -> None:
        if not args.quiet:
            print(f"\r  {i} of {n}  {what[:50]:50s}", end="" if what else "\n", file=sys.stderr, flush=True)

    try:
        s = S.make(args.molecule, names or [p for p in S.PARTS if p != "bonds"], name=args.name, ph=args.ph, temperature_K=args.at, threads=args.threads,
                   runs=args.runs or settings.load().output_path(), progress=tick)
        for path in args.out or ():
            S.write(path, s)
    except (ValueError, OSError) as exc:
        print(f"sheet: {exc}", file=sys.stderr)
        return 2
    print(json.dumps(s.to_dict(), indent=1, ensure_ascii=False) if args.json else "\n".join(S.lines(s)))
    if not args.json:
        for path in args.out or ():
            print(f"Wrote {path}")
    return 0
