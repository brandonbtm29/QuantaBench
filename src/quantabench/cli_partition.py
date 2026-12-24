"""``quantabench-cli partition``: air/water (Henry's law constant), octanol/water and octanol/air partition coefficients of
a neutral molecule, computed with GFN2-xTB and CPCM-X (``chem.partition``, PART-1; needs the xtb program).

    quantabench-cli partition "OCCC(F)(F)C(F)(F)C(F)(F)C(F)(F)F"                 # log Kaw, H, log Kow, log Koa
    quantabench-cli partition "8:2 FTOH=OCCC(F)(F)..." --like "OCCC(F)(F)...=-0.64"   # from a measured relative
    quantabench-cli partition SMILES --solvent hexadecane --pka 6.2 --ph 7.4
    quantabench-cli partition --list molecules.csv --out partition.csv --jobs 4
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path


def register(sub) -> None:
    from .chem import partition as P

    p = sub.add_parser("partition", help="air/water (Henry's constant), octanol/water and octanol/air partition coefficients "
                                         "of a neutral molecule (GFN2-xTB + CPCM-X)",
                       description="Free energies of solvation in water, octanol and other solvents (GFN2-xTB conformers, "
                                   "CPCM-X; needs the xtb program, 6.6 or later) and the partition coefficients at 25 °C that "
                                   "follow from them. With --like, from a relative whose coefficient has been measured, which "
                                   "is far more accurate. See docs/PARTITION.md for how good the numbers are.")
    p.add_argument("smiles", nargs="*", help="SMILES of neutral molecules; NAME=SMILES to name one")
    p.add_argument("--solvent", action="append", default=[], metavar="NAME",
                   help=f"also K between this solvent and water, and air; may be repeated. One of {', '.join(P.SOLVENTS)}")
    p.add_argument("--like", action="append", default=[], metavar="SMILES[=VALUE]",
                   help="a relative and its measured coefficient (--of): the answer is then also computed from it; may be "
                        "repeated (the mean of them). Without a value, its measured log Kaw or log Kow is looked up (see --measured)")
    p.add_argument("--measured", action="store_true",
                   help="beside it the measured log Kaw values of Sander's compilation of Henry's law constants (henrys-law.org) and the "
                        "measured log Kow of PubChem's records, with their sources")
    p.add_argument("--of", default="log_kaw", metavar="KEY",
                   help="the coefficient --like gives: log_kaw (default), log_kow, log_koa or log_k_SOLVENT_water")
    p.add_argument("--pka", type=float, help="pKa of the acid (or, with --base, of the base's conjugate acid): the apparent "
                                             "coefficients at --ph, where the ion stays in the water")
    p.add_argument("--ph", type=float, default=7.4, help="with --pka (default 7.4)")
    p.add_argument("--base", action="store_true", help="with --pka: the molecule is a base")
    p.add_argument("--uncorrected", action="store_true",
                   help="leave out the constants that aliphatic OH groups and iodine get (docs/PARTITION.md)")
    p.add_argument("--conformers", type=int, default=P.DEFAULT_CONFORMERS,
                   help=f"conformers optimized with GFN2-xTB (default {P.DEFAULT_CONFORMERS})")
    p.add_argument("--threads", type=int, default=1, help="threads per xtb run (default 1: these runs are short)")
    p.add_argument("--jobs", type=int, default=1, help="molecules at a time (default 1)")
    p.add_argument("--list", metavar="FILE", help="a molecule list: a CSV/Excel table with a SMILES column, an SD file or a "
                                                  "QuantaBench run folder")
    p.add_argument("--out", metavar="FILE", help="write a CSV, one row per molecule (with --list, a second run continues it)")
    p.add_argument("--json", action="store_true")
    p.add_argument("-q", "--quiet", action="store_true", help="no progress on stderr")
    p.set_defaults(func=run)


def split_name(arg: str) -> tuple[str, str]:
    """``(name, SMILES)`` of "NAME=SMILES" (a SMILES may hold = itself, as in C=C), else ``("", arg)``."""
    from rdkit import Chem, rdBase

    quiet = rdBase.BlockLogs()
    try:
        if Chem.MolFromSmiles(arg) is not None:
            return "", arg
        for i, ch in enumerate(arg):
            if ch == "=" and Chem.MolFromSmiles(arg[i + 1:]) is not None and arg[i + 1:]:
                return arg[:i].strip(), arg[i + 1:]
    finally:
        del quiet
    return "", arg


def split_like(arg: str) -> tuple[str, str, float | None]:
    """``(name, SMILES, value)`` of "SMILES=VALUE" or "NAME=SMILES=VALUE"; None for the value of a relative without one."""
    from rdkit import Chem, rdBase

    head, sep, value = arg.rpartition("=")
    try:
        number = float(value)
    except ValueError:
        sep = ""
    if not sep or not head:
        name, smiles = split_name(arg)
        quiet = rdBase.BlockLogs()
        ok = bool(smiles) and Chem.MolFromSmiles(smiles) is not None
        del quiet
        if not ok:
            raise ValueError(f"--like {arg!r}: write SMILES=VALUE, for example OCCC(F)(F)F=-1.57")
        return name, smiles, None
    name, smiles = split_name(head)
    return name, smiles, number


def _key(text: str) -> str:
    from .chem import partition as P

    key = text.strip().lower().replace(" ", "_")
    key = key if key.startswith("log_") else f"log_{key}"
    if key in ("log_kaw", "log_kow", "log_koa"):
        return key
    parts = key.split("_")
    if len(parts) == 4 and parts[1] == "k" and parts[3] in ("water", "air"):
        return f"log_k_{P.solvent_key(parts[2])}_{parts[3]}"
    raise ValueError(f"--of {text!r}: one of log_kaw, log_kow, log_koa, log_k_SOLVENT_water, log_k_SOLVENT_air")


def _looked_up(relatives, of: str) -> list[tuple[str, str, float]]:
    """The relatives, those without a value with the measured one: log Kaw of the compilation of Henry's law constants, log Kow of
    PubChem's records."""
    from .chem import henry as H
    from .chem import pubchem_measured as D

    out = []
    for name, smiles, value in relatives:
        if value is None and of == "log_kow":
            got = D.look_up(smiles, "log_kow")
            if got is None:
                raise ValueError(f"--like {name or smiles}: no measured log Kow in PubChem's records; give the value")
            name, value = name or got[0], got[1].value
            print(f"{name}: measured log Kow {got[1].text()}: {'; '.join(s.source for s in got[1].sources)}", file=sys.stderr)
        elif value is None:
            if of != "log_kaw":
                raise ValueError(f"--like {name or smiles} needs its measured value: only log Kaw and log Kow are looked up")
            sp = H.look_up(smiles)
            est = H.estimate(sp)
            if est is None:
                raise ValueError(f"--like {name or smiles}: no measured Henry's law constant in Sander's compilation; give the value")
            name, value = name or sp.trivial or sp.name, est.value
            print(f"{name}: measured {est.text()}", *("  " + x for x in H.lines(sp)), sep="\n", file=sys.stderr)
        out.append((name, smiles, value))
    return out


def _known(args, smiles: str):
    """``(the compilation's page, the measured log Kow)`` of the molecule with --measured, each None when there is none."""
    if not args.measured:
        return None, None
    from .chem import henry as H
    from .chem import pubchem_measured as D

    page = kow = None
    try:
        page = H.look_up(smiles)
    except H.HenryError as exc:
        print(f"partition: {exc}", file=sys.stderr)
    try:
        kow = (D.look_up(smiles, "log_kow") or (None, None))[1]
    except D.PubChemError as exc:
        print(f"partition: no measured log Kow: {exc}", file=sys.stderr)
    return page, kow


def run(args) -> int:
    from .chem import external
    from .chem import partition as P
    from .chem.henry import HenryError
    from .chem.pubchem import PubChemError

    if bool(args.smiles) == bool(args.list):
        print("Give SMILES, or a list with --list.", file=sys.stderr)
        return 2
    if args.list and not args.out:
        print("--list needs --out FILE.", file=sys.stderr)
        return 2
    try:
        solvents = [P.solvent_key(s) for s in args.solvent]
        of = _key(args.of)
        if of.startswith("log_k_"):
            solvents.append(of.split("_")[2])
        relatives = [split_like(x) for x in args.like]
        ok, why = P.available()
        if not ok:
            raise P.PartitionError(why)
        relatives = _looked_up(relatives, of)
        if args.list:
            return _list(args, solvents, of, relatives)
        molecules = [split_name(s) for s in args.smiles]
        likes = [(_one(args, n, s, solvents), v) for n, s, v in relatives]
        rows = []
        for name, smiles in molecules:
            p = _one(args, name, smiles, solvents)
            rows.append((p, P.from_relatives(p, likes, of) if likes else None, _known(args, smiles)))
    except (ValueError, OSError, external.ExternalProgramError, HenryError, PubChemError) as exc:
        print(f"partition: {exc}", file=sys.stderr)
        return 2 if isinstance(exc, ValueError) else 1
    flat = [_row(args, p, rel, of, known) for p, rel, known in rows]
    if args.out:
        P.write_csv(args.out, flat)
    if args.json:
        print(P.to_json(flat))
        return 0
    for p, rel, known in rows:
        print("\n".join(report(p, rel, of, args.pka, args.ph, args.base) + (compared(p, *known) if args.measured else [])))
    if args.out:
        print(f"Wrote {len(flat)} molecules to {args.out}")
    return 0


def _one(args, name: str, smiles: str, solvents):
    from .chem import partition as P

    def tick(i: int, n: int) -> None:
        if not args.quiet:
            print(f"\r  {(name or smiles)[:40]:40s} {i}/{n} xtb runs", end="" if i < n else "\n", file=sys.stderr, flush=True)

    return P.compute(smiles, solvents, name=name, conformers=args.conformers, corrected=not args.uncorrected,
                     threads=args.threads, progress=tick if args.jobs <= 1 else None)


def _row(args, p, rel, of: str, known=(None, None)) -> dict:
    from .chem import henry as H
    from .chem import partition as P

    r = P.row(p)
    if rel:
        r[f"{of}_like"] = round(rel[0], 3)
        r["like"] = "; ".join(f"{k.name}: {k.measured:g}" for k in rel[2])
    if args.pka is not None:
        for key in ("log_kaw", "log_kow"):
            r[f"{key}_pH{args.ph:g}"] = round(P.ionized(r[key], args.ph, args.pka, args.base), 3)
    if args.measured:
        known, kow = known
        est = H.estimate(known)
        r["log_kaw_measured"] = "" if est is None else round(est.value, 3)
        r["log_kaw_measured_low"], r["log_kaw_measured_high"] = (round(x, 3) for x in H.spread(known.measured())) if est else ("", "")
        r["log_kaw_measured_n"] = len(est.sources) if est else 0
        r["log_kow_measured"], r["log_kow_measured_n"] = (round(kow.value, 3), len(kow.sources)) if kow else ("", 0)
    return r


def _list(args, solvents, of: str, relatives) -> int:
    """Every molecule of a list, ``--jobs`` at a time; the CSV grows as they finish and a second run continues it."""
    from concurrent.futures import ThreadPoolExecutor

    from .chem.pubchem_enrich import read_queries

    likes = [(_one(args, n, s, solvents), v) for n, s, v in relatives]
    from .chem import partition as P

    queries = [q for q in read_queries(args.list) if q.smiles]
    out = Path(args.out)
    columns = ["id", *_row(args, *_blank(solvents, likes, of), of), "error"]
    done: set[str] = set()
    if out.is_file():
        with out.open(encoding="utf-8", newline="") as fh:
            reader = csv.DictReader(fh)
            if reader.fieldnames != columns:
                raise ValueError(f"{out} has other columns than this run would write; give another --out")
            done = {r["id"] for r in reader}
    todo = [q for q in queries if str(q.id) not in done]
    if done:
        print(f"{len(done)} of {len(queries)} molecules are in {out} already", file=sys.stderr)

    def work(q) -> dict:
        try:
            p = _one(args, q.name or str(q.id), q.smiles, solvents)
            rel = P.from_relatives(p, likes, of) if likes else None
            return {"id": q.id, **_row(args, p, rel, of, _known(args, q.smiles)), "error": ""}
        except Exception as exc:  # noqa: BLE001 - one molecule's failure is a row, not the list's
            return {"id": q.id, "name": q.name, "smiles": q.smiles, "error": str(exc).splitlines()[0]}

    failed = 0
    with out.open("a", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, columns)
        if not done:
            w.writeheader()
        with ThreadPoolExecutor(max(1, args.jobs)) as pool:
            for i, r in enumerate(pool.map(work, todo), 1):
                w.writerow(r)
                fh.flush()
                failed += bool(r["error"])
                if not args.quiet:
                    print(f"  {i} of {len(todo)}: {r.get('name') or r['id']}"
                          + (f" failed: {r['error']}" if r["error"] else f"  log Kaw {r['log_kaw']}, log Kow {r['log_kow']}"),
                          file=sys.stderr, flush=True)
    print(f"Wrote {len(todo) - failed} molecules to {out}" + (f", {failed} failed (their error is in the last column)"
                                                             if failed else ""))
    return 0


def _blank(solvents, likes, of):
    """A molecule with every number zero: the list's columns."""
    from .chem import partition as P

    p = P.Partition("", "", {s: 0.0 for s in dict.fromkeys([*P.BASE, *solvents])})
    return p, P.from_relatives(p, likes, of) if likes else None


def compared(p, known, kow=None) -> list[str]:
    """The measured log Kaw values, and the measured log Kow, beside the computed ones."""
    from .chem import henry as H
    from .chem import pubchem_measured as D

    more = ["  measured: no log Kow in PubChem's records"]
    if kow is not None:
        off = p.coefficients()["log_kow"] - kow.value
        more = [f"  measured log Kow {kow.text()}; the computed one lies {abs(off):.2f} {'above' if off > 0 else 'below'} it",
                *(f"    {s.value:6.2f}  {s.source}" for s in kow.sources), f"    {D.ATTRIBUTION}"]
    est = H.estimate(known)
    if est is None:
        return ["  measured: no Henry's law constant in Sander's compilation" + (
            f" ({len(known.predicted())} predictions)" if known is not None and known.predicted() else ""), *more]
    mine = p.coefficients()["log_kaw"]
    lo, hi = H.spread(known.measured())
    where = "between them" if lo <= mine <= hi else f"{abs(mine - est.value):.2f} {'above' if mine > est.value else 'below'} their median"
    n = len(est.sources)
    out = [f"  measured log Kaw {est.value:.2f}" + (f" (median of {n}, {lo:.2f} to {hi:.2f}); the computed value lies {where}" if n > 1 else
                                                    f" (one value); the computed one lies {abs(mine - est.value):.2f} "
                                                    f"{'above' if mine > est.value else 'below'} it")]
    return out + ["    " + x for x in H.lines(known)] + [f"    {H.ATTRIBUTION}"] + more


def report(p, rel, of: str, pka=None, ph: float = 7.4, base: bool = False) -> list[str]:
    from .chem import partition as P

    out = [f"{p.name}  {p.formula}  ({p.n_conformers} conformer{'' if p.n_conformers == 1 else 's'}; {P.LEVEL}; 25 °C)"]
    c = p.coefficients()
    fixed = p.correction_text()
    raw = p.uncorrected().coefficients()

    def was(key: str) -> str:
        return f" ({raw[key]:.2f} before the correction)" if fixed else ""

    out.append(f"  log Kaw  {c['log_kaw']:6.2f}   air/water; Henry's constant {P.henry_text(c['log_kaw'])} Pa m3/mol{was('log_kaw')}")
    out.append(f"  log Kow  {c['log_kow']:6.2f}   octanol/water{was('log_kow')}")
    out.append(f"  log Koa  {c['log_koa']:6.2f}   octanol/air{was('log_koa')}")
    if fixed:
        out.append(f"  corrected for {fixed}: CPCM-X makes these groups too weakly solvated by a constant (docs/PARTITION.md)")
    for s in p.dG:
        if s not in P.BASE:
            label = P.SOLVENTS[s][0]
            out.append(f"  log K    {c[f'log_k_{s}_water']:6.2f}   {label}/water; {label}/air {c[f'log_k_{s}_air']:.2f}")
    out.append("  CPCM-X's dG of solvation (kcal/mol, 1 mol/L gas to 1 mol/L solution): "
               + ", ".join(f"{P.SOLVENTS[s][0]} {g:.2f}" for s, g in p.dG.items()))
    if rel:
        value, spread, likes = rel
        name = of.replace("log_k_", "log K ").replace("log_k", "log K").replace("_", "/")
        out.append(f"  {name} from {'a measured relative' if len(likes) == 1 else f'{len(likes)} measured relatives'}: "
                   f"{value:.2f}" + (f" ± {spread:.2f} (half their range)" if spread is not None else ""))
        out += [f"    {k.name}: measured {k.measured:.2f}, computed {k.computed:.2f} -> {k.value:.2f}" for k in likes]
    if pka is not None:
        kind = "base, conjugate acid's " if base else ""
        out.append(f"  at pH {ph:g} ({kind}pKa {pka:g}, only the neutral species crossing): log Kaw "
                   f"{P.ionized(c['log_kaw'], ph, pka, base):.2f}, log D {P.ionized(c['log_kow'], ph, pka, base):.2f}")
    out += [f"  note: {n}" for n in p.notes]
    return out
