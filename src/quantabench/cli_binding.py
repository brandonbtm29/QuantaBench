"""``quantabench-cli binding``: how strongly a molecule holds on to another one, or to each of a sorbent's functional groups
(``chem.binding``, BIND-1).

    quantabench-cli binding "PFBA=[O-]C(=O)C(F)(F)C(F)(F)C(F)(F)F" --to quaternary-ammonium --to amide
    quantabench-cli binding SMILES --groups --out groups.csv --structures poses     # with every built-in group
    quantabench-cli binding --list pfas.csv --to "C[N+](C)(C)CC" --level m06-2x/def2-tzvp --counterpoise
"""

from __future__ import annotations

import hashlib
import json
import re
import sys
from pathlib import Path


def register(sub) -> None:
    from .chem import binding as X

    p = sub.add_parser("binding", help="how strongly a molecule binds another one or a sorbent's functional groups, in water, another solvent "
                                       "or the gas phase",
                       description="The free energy of forming a 1:1 complex at 298 K and 1 mol/L: many start poses, GFN2-xTB geometries and "
                                   "frequencies, better energies (g-xTB or a density functional) and a solvation model. For a first comparison of "
                                   "groups or molecules: a difference below 2 kcal/mol is none and the absolute numbers are several "
                                   "kcal/mol uncertain. Cyclodextrins are not validated. Needs the xtb program. See "
                                   "docs/BINDING.md for the tests.",
                       epilog="groups: " + ", ".join(X.GROUPS) + ". Hosts with a hollow: " + ", ".join(X.HOSTS))
    p.add_argument("guests", nargs="*", metavar="SMILES", help="the molecules, in the form they have at the pH (PFOA as its anion); "
                                                               "NAME=SMILES to name one")
    p.add_argument("--to", action="append", default=[], metavar="GROUP|SMILES", help="what it binds to: a built-in group or host (below), a SMILES or "
                                                                                     "NAME=SMILES; may be repeated")
    p.add_argument("--groups", action="store_true", help="every built-in group")
    p.add_argument("--list", metavar="FILE", help="more molecules from a list: a CSV/Excel table with a SMILES column, an SD file or a run folder")
    p.add_argument("--solvent", default="water", help=f"water (default), gas, or one of {', '.join(X.solvent_names()[1:])}")
    p.add_argument("--level", default="", help="energies from gxtb (default where installed), gfn2, or functional/basis through Psi4")
    p.add_argument("--counterpoise", action="store_true", help="with functional/basis: correct for the basis set superposition error")
    p.add_argument("--poses", type=int, default=X.POSES, help=f"start poses (default {X.POSES})")
    p.add_argument("--refine", type=int, default=X.REFINE, help=f"poses that get frequencies and energies (default {X.REFINE})")
    p.add_argument("--no-pose-check", action="store_true", help="do not try each pair in the poses of related molecules of the run at the end, which "
                                                                "warns of a pose search that missed a better pose")
    p.add_argument("--threads", type=int, default=0, help="processor threads (default: half of this computer's)")
    p.add_argument("--out", metavar="FILE", help="write a CSV, one row per pair")
    p.add_argument("--structures", metavar="DIR", help="write each pair's best pose as an XYZ file, and a better one that its search missed")
    p.add_argument("--json", action="store_true")
    p.add_argument("-q", "--quiet", action="store_true", help="no progress on stderr")
    p.set_defaults(func=run)


def run(args) -> int:
    import os

    from .chem import binding as X

    guests = list(args.guests)
    try:
        if args.list:
            from .chem.pubchem_enrich import read_queries

            guests += [f"{q.name or q.id}={q.smiles}" for q in read_queries(args.list) if q.smiles]
        hosts = [*args.to, *(X.GROUPS if args.groups else ())]
        if not guests or not hosts:
            print("Give a molecule and what it binds to: --to GROUP, --to SMILES, or --groups.", file=sys.stderr)
            return 2
        setup = X.Setup(level=args.level, solvent=args.solvent, poses=args.poses, refine=args.refine, counterpoise=args.counterpoise,
                        threads=args.threads or max(1, (os.cpu_count() or 2) // 2), pose_check=not args.no_pose_check)

        def tick(i: int, n: int, what: str) -> None:
            if not args.quiet:
                print(f"\r  {i}/{n}  {what[:90]:90s}", end="" if i < n else "\n", file=sys.stderr, flush=True)

        failed: list[str] = []

        def lost(host: str, guest: str, exc: Exception) -> None:
            failed.append(f"{guest} with {host}: {str(exc).splitlines()[0]}")

        many = len(guests) * len(hosts) > 1
        done = []
        behind = False

        def write(pairs) -> list[str]:
            """The table and the poses of ``pairs``. Returns what went wrong: Excel locks a table that is open in it, and the poses can still be written."""
            wrong = []
            try:
                if args.out:
                    X.write_csv(args.out, done)
            except OSError as exc:
                wrong.append(str(exc))
            try:
                for b in pairs if args.structures else ():
                    _write_structure(Path(args.structures).expanduser(), b)
            except OSError as exc:
                wrong.append(str(exc))
            return wrong

        def keep(b) -> None:                                                  # after every pair, so a stopped run keeps what it has
            nonlocal behind
            behind = bool(write([b])) or behind

        _can_write(args)
        # a pair changes later when another one finds a lower shape of a molecule alone, or when the check at the end warns of its search
        for b in X.screen(hosts, guests, setup, progress=tick, on_error=lost if many else None, on_revised=keep):
            done.append(b)
            keep(b)
        unwritten = write(done) if behind else []
    except (ValueError, OSError, RuntimeError) as exc:
        print(f"binding: {exc}", file=sys.stderr)
        return 2 if isinstance(exc, ValueError) else 1
    if args.json:
        print(json.dumps({"results": [b.to_dict() for b in done], "failed": failed}, indent=1, ensure_ascii=False))
    else:
        print("\n".join(X.report(done)))
    for f in failed:
        print(f"failed: {f}", file=sys.stderr)
    if unwritten:
        print(f"binding: the files lack the last results, because one could not be written: {'; '.join(unwritten)}", file=sys.stderr)
        return 1
    if args.out and done:
        print(f"Wrote {len(done)} pairs to {args.out}", file=sys.stderr)
    return 1 if failed and not done else 0


def _can_write(args) -> None:
    """Say before hours of computing that there is no place for the results. An old table is left as it is."""
    import tempfile

    if args.out:
        out = Path(args.out).expanduser()
        if out.exists():
            open(out, "r+b").close()
        elif not out.parent.is_dir():
            raise FileNotFoundError(f"there is no folder {out.parent} for {out.name}")
        else:
            tempfile.TemporaryFile(dir=out.parent).close()
    if args.structures:
        folder = Path(args.structures).expanduser()
        folder.mkdir(parents=True, exist_ok=True)
        tempfile.TemporaryFile(dir=folder).close()


def _write_structure(folder: Path, b) -> None:
    folder.mkdir(parents=True, exist_ok=True)
    name = f"{_file_name(b.guest, b.guest_smiles)}_{_file_name(b.host, b.host_smiles)}"
    (folder / f"{name}.xyz").write_text(b.xyz(), encoding="utf-8")
    missed = folder / f"{name}.missed.xyz"
    if b.missed is not None:
        missed.write_text(b.missed_xyz(), encoding="utf-8")
    else:
        missed.unlink(missing_ok=True)                                        # from an earlier run into the same folder


def _file_name(name: str, smiles: str) -> str:
    """The name of a molecule in a file name. One that has to be cut gets a mark from its SMILES, or two long acids would share a file. So does a
    SMILES that stands for the name, unless it is plain: an acid and its anion differ only by signs that a file name cannot have, and benzene
    and cyclohexane by capitals, which are the same to Windows."""
    clean = re.sub(r"[^A-Za-z0-9.+-]+", "-", name).strip("-") or "x"
    if len(clean) <= 40 and (name != smiles or re.fullmatch(r"[A-Z0-9]+", name)):
        return clean
    return f"{clean[:32]}-{hashlib.sha256(smiles.encode()).hexdigest()[:7]}"
