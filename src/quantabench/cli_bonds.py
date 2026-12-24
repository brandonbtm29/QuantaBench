"""``quantabench-cli bond-strengths``: how strong each bond of a molecule is, and so which one breaks first (``chem.bond_strength``,
BDE-1).

    quantabench-cli bond-strengths "OCCC(F)(F)C(F)(F)F"                          # every kind of single bond outside rings
    quantabench-cli bond-strengths SMILES --bond C-F --bond C2-C3                # only these
    quantabench-cli bond-strengths SMILES --level gxtb --image bonds.svg         # seconds, less accurate; a picture
    quantabench-cli bond-strengths --list molecules.csv --out bonds.csv --no-hydrogens
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path


def register(sub) -> None:
    from .chem import bond_strength as B

    p = sub.add_parser("bond-strengths", help="bond dissociation enthalpies: how strong each bond is, and which breaks first",
                       description="The enthalpy at 298 K of breaking each single bond outside a ring into two fragments in the gas "
                                   "phase: GFN2-xTB geometries and frequencies, energies from a density functional (Psi4) or "
                                   "g-xTB. docs/BOND_STRENGTHS.md says how good the numbers are.")
    p.add_argument("smiles", nargs="*", help="SMILES of neutral molecules or singly charged anions; NAME=SMILES to name one")
    p.add_argument("--level", default="", metavar="LEVEL",
                   help=f"functional/basis for Psi4, or gxtb. Default: {B.DEFAULT_LEVEL}, and gxtb on a computer without Psi4")
    p.add_argument("--bond", action="append", default=[], metavar="BOND",
                   help="only this bond (C2-C3, numbered as in the SMILES) or kind (C-F); may be repeated")
    p.add_argument("--no-hydrogens", action="store_true", help="leave out the bonds to hydrogen")
    p.add_argument("--list", metavar="FILE", help="a CSV, SMILES or text list of molecules instead (needs --out)")
    p.add_argument("--out", metavar="FILE.csv", help="also write a CSV, one row per kind of bond. With --list a second run goes on "
                                                     "where the first stopped")
    p.add_argument("--image", metavar="FILE.svg", help="the structure with the strengths on its bonds (one molecule)")
    p.add_argument("--threads", type=int, default=4, help="CPU threads (default 4)")
    p.add_argument("--json", action="store_true", help="print JSON instead of the table")
    p.add_argument("-q", "--quiet", action="store_true", help="no progress")
    p.set_defaults(func=run)


def run(args) -> int:
    from .chem import bond_strength as B
    from .chem import external
    from .cli_partition import split_name

    if bool(args.smiles) == bool(args.list):
        print("Give SMILES, or a list with --list.", file=sys.stderr)
        return 2
    if args.list and not args.out:
        print("--list needs --out FILE.", file=sys.stderr)
        return 2
    if args.image and len(args.smiles) != 1:
        print("--image is for one molecule.", file=sys.stderr)
        return 2
    try:
        level = B.choose_level(args.level)
        ok, why = B.available(level)
        if not ok:
            raise B.BondStrengthError(f"{B.level_text(level)}: {why}")
        if args.list:
            return _list(args, level)
        results = [_one(args, *split_name(s), level) for s in args.smiles]
    except (ValueError, OSError, external.ExternalProgramError) as exc:
        print(f"bond-strengths: {exc}", file=sys.stderr)
        return 2 if isinstance(exc, ValueError) else 1
    if args.out:
        B.write_csv(args.out, results)
    if args.image:
        Path(args.image).write_text(B.picture(results[0]), encoding="utf-8")
    if args.json:
        print(B.to_json(results))
        return 0
    print("\n\n".join("\n".join(B.report(r)) for r in results))
    for path in (args.out, args.image):
        if path:
            print(f"Wrote {path}")
    return 0


def _one(args, name: str, smiles: str, level: str):
    from .chem import bond_strength as B

    def tick(i: int, n: int, what: str) -> None:
        if not args.quiet:
            print(f"\r  {(name or smiles)[:36]:36s} {i}/{n} {what[:30]:30s}", end="" if i < n else "\n", file=sys.stderr, flush=True)

    return B.compute(smiles, level, name=name, hydrogens=not args.no_hydrogens, only=args.bond, threads=args.threads,
                     progress=tick)


def _list(args, level: str) -> int:
    """Every molecule of a list, one after another; the CSV grows as they finish."""
    from .chem import bond_strength as B
    from .chem.pubchem_enrich import read_queries

    out = Path(args.out)
    columns = ["id", *B.COLUMNS, "error"]
    done: set[str] = set()
    if out.is_file():
        with out.open(encoding="utf-8", newline="") as fh:
            reader = csv.DictReader(fh)
            if reader.fieldnames != columns:
                raise ValueError(f"{out} has other columns than this run would write; give another --out")
            old = list(reader)
        done = {r["id"] for r in old}
        if any(r["level"] not in ("", level) for r in old):
            raise ValueError(f"{out} was written at another level than {level}; give another --out")
    queries = [q for q in read_queries(args.list) if q.smiles]
    todo = [q for q in queries if str(q.id) not in done]
    if done:
        print(f"{len(queries) - len(todo)} of {len(queries)} molecules are in {out} already", file=sys.stderr)
    failed = 0
    with out.open("a", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, columns)
        if not done:
            w.writeheader()
        for q in todo:
            try:
                rows = [{"id": q.id, **r, "error": ""} for r in B.rows(_one(args, q.name or str(q.id), q.smiles, level))]
            except Exception as exc:  # noqa: BLE001 - one molecule's failure is a row, not the list's
                rows = [{"id": q.id, "name": q.name, "smiles": q.smiles, "level": level, "error": str(exc).splitlines()[0]}]
                failed += 1
            w.writerows(rows)
            fh.flush()
    print(f"Wrote {len(todo) - failed} molecules to {out}" + (f", {failed} failed (their error is in the last column)" if failed else ""))
    return 0
