"""``quantabench-cli pka``: the pKa of every acidic hydrogen and every basic nitrogen of a molecule, from quantum chemistry
(``chem.pka``, PKA-1).

    quantabench-cli pka "OC(=O)C(F)(F)C(F)(F)F" --ph 7.4
    quantabench-cli pka "GenX=OC(=O)C(F)(C(F)(F)F)OC(F)(F)C(F)(F)C(F)(F)F" --like "OC(=O)C(F)(F)F=0.03"
    quantabench-cli pka --list molecules.csv --acids --out pka.csv
"""

from __future__ import annotations

import sys


def register(sub) -> None:
    p = sub.add_parser("pka", help="the pKa of a molecule's acids and bases, computed, and how much of each is charged at a pH",
                       description="GFN2-xTB energies in water with and without the proton, put on a straight line per kind of group that was "
                                   "fitted to IUPAC's measured values. Seconds a molecule. See docs/PKA.md for how good it is for each kind.")
    p.add_argument("molecules", nargs="*", metavar="SMILES", help="the molecules; NAME=SMILES to name one")
    p.add_argument("--list", metavar="FILE", help="more molecules from a list: a CSV/Excel table with a SMILES column, an SD file or a run folder")
    which = p.add_mutually_exclusive_group()
    which.add_argument("--acids", action="store_const", dest="only", const="acid", default="", help="acids only")
    which.add_argument("--bases", action="store_const", dest="only", const="base", help="bases only")
    p.add_argument("--ph", type=float, default=7.4, help="the pH for the share that is charged (default 7.4)")
    p.add_argument("--like", action="append", default=[], metavar="SMILES[=VALUE]",
                   help="a relative with the same kind of group and its measured pKa (for a base, that of its cation); without the value it is "
                        "looked up in IUPAC's tables and PubChem. May be repeated")
    p.add_argument("--measured", action="store_true", help="also the molecule's own measured value (IUPAC's tables, PubChem; needs the internet)")
    p.add_argument("--out", metavar="FILE", help="write a CSV, one row per group")
    p.add_argument("--threads", type=int, default=0, help="processor threads (default 3, one per conformer)")
    p.add_argument("--json", action="store_true")
    p.add_argument("-q", "--quiet", action="store_true", help="no progress on stderr")
    p.set_defaults(func=run)


def relatives(args_like, say=lambda text: None) -> list[tuple[str, float]]:
    """(SMILES, pKa) of each ``--like``, those without a value looked up: the acid's where it has an acid group, else the base's."""
    from .chem import pka as X
    from .cli_partition import split_like

    out = []
    for text in args_like:
        try:
            name, smiles, value = split_like(text)
        except ValueError:
            raise ValueError(f"--like {text!r}: write SMILES=VALUE, for example OC(=O)C(F)(F)F=0.03") from None
        if value is None:
            mol, _changed = X.molecule(smiles)
            kinds = [k for _i, k, _o in X.find_sites(mol)]
            acid = any(k.acid and k.key != "alcohol" for k in kinds) or not any(not k.acid for k in kinds)
            e = X.measured(smiles, acid)
            if e is None:
                raise ValueError(f"--like {name or smiles}: no measured pKa in IUPAC's tables{' or PubChem' if acid else ''}; give the value")
            say(f"{name or smiles}: measured {e.value:.2f}: {'; '.join(s.source for s in e.sources[:6])}")
            value = e.value
        out.append((smiles, value))
    return out


def run(args) -> int:
    from .chem import pka as X
    from .cli_partition import split_name

    say = (lambda text: None) if args.quiet else (lambda text: print(text, file=sys.stderr, flush=True))
    todo = [split_name(m) for m in args.molecules]
    done, failed = [], []
    try:
        if args.list:
            from .chem.pubchem_enrich import read_queries

            todo += [(q.name or str(q.id), q.smiles) for q in read_queries(args.list) if q.smiles]
        if not todo:
            print("Give a molecule (SMILES) or --list FILE.", file=sys.stderr)
            return 2
        ok, why = X.available()
        if not ok:
            raise X.PkaError(why)
        likes = relatives(args.like, say)
        for i, (name, smiles) in enumerate(todo, 1):
            try:
                r = X.compute(smiles, name=name, only=args.only, relatives=likes, threads=args.threads)
                if args.measured:
                    for text in X.compare(r):
                        say(text)
            except X.PkaError as exc:
                if len(todo) == 1:
                    raise
                failed.append(str(exc))
                continue
            done.append(r)
            if args.out:                                                      # after every molecule, so a stopped run keeps what it has
                X.write_csv(args.out, done, args.ph)
            if len(todo) > 1:
                say(f"  {i} of {len(todo)}: {r.name}  " + ", ".join(f"{s.label} {X.shown(s)}" for s in r.sites))
    except (ValueError, OSError) as exc:
        print(f"pka: {exc}", file=sys.stderr)
        return 2
    if args.json:
        print(X.to_json(done))
    elif not (args.out and len(done) > 1):
        print("\n".join(line for r in done for line in X.report(r, args.ph)))
    for text in failed:
        print(f"failed: {text}", file=sys.stderr)
    if args.out and done:
        print(f"Wrote {len(done)} molecules to {args.out}", file=sys.stderr)
    return 1 if failed and not done else 0
