"""``quantabench-cli ff torsion`` and ``ff fits``: a force field's torsions against quantum chemistry, and fits to liquids read back
(FF-PIPE).

    quantabench-cli ff torsion                                                     # the perfluoroether scans that come with QuantaBench
    quantabench-cli ff torsion --scan A C --figure torsions.png
    quantabench-cli ff torsion myscans.json --ff oplsaa oplsaa-any                 # your own scans, with two force fields
    quantabench-cli ff torsion myscans.json --overrides fitted.json                # with fitted torsions, and without them beside it
    quantabench-cli ff fits step1                                                  # one fit of md ff-step or md ff-surrogate, in full
    quantabench-cli ff fits step1 step2 surrogate -o fits.csv                      # several side by side

They print what ``md.torsion_profile`` and ``md.ff_fits`` work out, which the Fits tab of the Force fields workspace shows too. Neither
fits anything: torsions are fitted from the ``torsions_to_fit.json`` of ``ff build``, and to liquids with ``md ff-step`` and
``md ff-surrogate``.
"""

from __future__ import annotations

import argparse
import itertools
import json
import sys
from collections import Counter
from collections.abc import Sequence
from pathlib import Path

PICTURES = (".png", ".svg", ".pdf")


def register(fsub) -> None:
    from .md import forcefield as F
    from .units import KCAL, KJ

    t = fsub.add_parser("torsion", help="a force field's torsions against relaxed scans from quantum chemistry",
                        description="Holds the scanned torsion of the molecule at each angle, relaxes everything else with the force field, one molecule in "
                                    "the gas phase, and compares the energies with the scan's. Without a file it uses the perfluoroether scans that come with "
                                    "QuantaBench. Each scan gets a table with the energies at its angles, how far the force field is off, the highest point of the "
                                    "full circle, and the torsion types behind it. Several values of --ff, --ether-torsions or --overrides give one column for each "
                                    "combination.")
    t.add_argument("scans", nargs="?", metavar="SCANS.json",
                   help="relaxed scans in the layout of the shipped file (docs/FORCEFIELDS.md says where it is): smiles, torsion (four atoms counted from 0), "
                        "phi, energy_kcal, elements and xyz for each scan")
    t.add_argument("--scan", nargs="+", action="extend", metavar="NAME", help="only these scans (default: all of the file)")
    t.add_argument("--ff", choices=list(F.BACKENDS), nargs="+", action="extend", metavar="FORCEFIELD",
                   help=f"{', '.join(F.BACKENDS)}. Default: for a perfluoroether oplsaa-pf with the published torsions and with the refit, for other "
                        "molecules the default force field")
    t.add_argument("--ether-torsions", choices=["black2017", "refit2026"], nargs="+", action="extend", help="torsions beside a perfluoroether O, as md liquid-slab")
    t.add_argument("--overrides", nargs="+", action="extend", metavar="FILE.json",
                   help="parameters to replace, as md liquid-slab (fitted torsions); the values without them get a column too")
    t.add_argument("--no-full", action="store_true", help="only the scan's own angles, not the full circle (faster)")
    t.add_argument("--step", type=_step, default=15.0, metavar="DEG", help="degrees between the points of the full circle, 1 to 60 (default 15)")
    t.add_argument("--units", choices=(KJ, KCAL), default=KJ, help="energy unit of the tables and the figure (default kJ/mol; --json is always kcal/mol)")
    t.add_argument("--figure", metavar="FILE.png", help="also draw the scans and the curves here, .png, .svg or .pdf (needs matplotlib)")
    t.add_argument("--json", action="store_true")
    t.set_defaults(func=_torsion)

    f = fsub.add_parser("fits", help="the results of md ff-step and md ff-surrogate: one in full, several side by side",
                        description="Reads the folders that md ff-step -o and md ff-surrogate -o wrote. One fit is printed in full: what was fitted, from what value "
                                    "to what value, and the measured densities and heats of vaporization before and after. Several are put side by side, one column "
                                    "each. Values are in the units of --overrides files: epsilon and torsions kcal/mol, sigma Å, charges e.")
    f.add_argument("folders", nargs="+", metavar="FOLDER", help="a folder of md ff-step or md ff-surrogate, or its ff_step.json or ff_surrogate.json")
    f.add_argument("-o", "--out", metavar="TABLE.csv", help="write the fitted values here, one column per fit")
    f.add_argument("--json", action="store_true")
    f.set_defaults(func=_fits)


def _step(text: str) -> float:
    try:
        v = float(text)
    except ValueError:
        v = 0.0
    if not 1.0 <= v <= 60.0:
        raise argparse.ArgumentTypeError(f"{text!r}: degrees between 1 and 60")
    return v


def _refused(text) -> int:
    print(f"Refused: {text}", file=sys.stderr)
    return 2


# ------------------------------------------------------------------------------------------------ ff torsion
def _file_labels(files: Sequence[str]) -> dict[str, str]:
    """What to call each overrides file: its name. md ff-step names the file after the run, so two rounds of a fit often share it: such files
    get their folder in front, and a number if that is the same too."""
    names = {x: Path(x).name for x in files}
    n = Counter(names.values())
    names = {x: f"{Path(x).parent.resolve().name}/{v}" if n[v] > 1 else v for x, v in names.items()}
    n, seen, out = Counter(names.values()), Counter(), {}
    for x, v in names.items():
        seen[v] += 1
        out[x] = f"{v} ({seen[v]})" if n[v] > 1 else v
    return out


def _sets(args) -> list:
    """The parameter sets of the command line, one per combination; empty when nothing was chosen."""
    from .md.forcefield import ETHER_BACKENDS
    from .md.simulate import read_overrides
    from .md.torsion_profile import ParameterSet

    if not (args.ff or args.ether_torsions or args.overrides):
        return []
    given = [x for x in args.overrides or [] if x.lower() != "none"]
    called = _file_labels(given)
    out = []
    for ff, ether, file in itertools.product(args.ff or [""], args.ether_torsions or [""], ["", *given]):
        others = [ether if ff in ("", *ETHER_BACKENDS) else ""]      # the other force fields have no such option
        if not file and not ether:                                    # beside a file: the torsion sets the files start from
            others = list(dict.fromkeys(str(read_overrides(x).get("ether_torsions") or "") for x in given)) or [""]
        for e in others:
            bits = [ff or "default", e, f"overrides {called[file]}" if file else ""]
            out.append(ParameterSet(", ".join(b for b in bits if b), ff, e, overrides_file=file))
    return list(dict.fromkeys(out))


def _pick(scans: dict, names: list[str] | None) -> list:
    if not names:
        return list(scans.values())
    by = {k.casefold(): s for k, s in scans.items()}
    if lost := [n for n in names if n not in scans and n.casefold() not in by]:
        raise ValueError(f"no scan {', '.join(lost)} in the file (it has {', '.join(scans)})"
                         + (". The file goes before --scan" if any(n.lower().endswith(".json") for n in lost) else ""))
    return list({s.name: s for s in (scans.get(n) or by[n.casefold()] for n in names)}.values())


def _torsion(args) -> int:
    from .md import torsion_profile as T

    picture = Path(args.figure).expanduser() if args.figure else None
    if picture is not None:                                           # before the work, not after it
        if picture.suffix.lower() not in PICTURES:
            return _refused(f"--figure {args.figure}: the file name has to end in {', '.join(PICTURES[:-1])} or {PICTURES[-1]}")
        try:
            T.need_matplotlib()
        except RuntimeError as exc:
            return _refused(exc)
    try:
        file = T.read_scans(args.scans) if args.scans else T.shipped()
        scans, chosen = _pick(file.scans, args.scan), _sets(args)
    except (OSError, ValueError) as exc:                              # ForceFieldError is a ValueError
        return _refused(exc)
    if not args.json:
        print(file.title + (f": {file.level}" if file.level else "") + "\n")
    items, refused = [], []
    for scan in scans:
        profiles = []
        for pset in chosen or T.default_sets(scan):
            try:
                profiles.append(T.profile(scan, pset, full=not args.no_full, step=args.step))
            except ValueError as exc:                                 # the force field refuses the molecule, or the model does not know its terms
                refused.append({"scan": scan.name, "label": pset.label, "error": str(exc)})
                print(f"Refused: scan {scan.name}, {pset.label}: {exc}", file=sys.stderr)
        if profiles:
            items.append((scan, profiles))
            if not args.json:
                print(T.table_text(scan, profiles, args.units), flush=True)
    if args.json:
        print(json.dumps({"file": str(args.scans or ""), "title": file.title, "level": file.level, "note": file.note, "energy_unit": T.KCAL,
                          "scans": [T.to_json(s, p) for s, p in items], "refused": refused}, indent=1, ensure_ascii=False))
    elif len(items) > 1:
        print(T.summary_text(items, args.units))
    if not items:
        return 2
    if picture is not None:
        try:
            T.figures(items, picture, args.units)
        except (OSError, ValueError, RuntimeError) as exc:
            return _refused(f"--figure {args.figure}: {exc}")
        print(f"Wrote {picture}", file=sys.stderr)
    return 0


# --------------------------------------------------------------------------------------------------- ff fits
def _fits(args) -> int:
    from dataclasses import asdict

    from .md import ff_fits as FIT

    out = Path(args.out).expanduser() if args.out else None
    if out is not None and out.suffix.lower() != ".csv":
        return _refused(f"-o {args.out}: the file name has to end in .csv")
    fits, wrong = [], []
    for folder in args.folders:
        try:
            fits.append(FIT.read_fit(folder))
        except (OSError, ValueError) as exc:
            wrong.append(str(exc))
    if wrong:
        for text in wrong:
            _refused(text)
        return 2
    table = FIT.side_by_side(fits)
    if args.json:
        print(json.dumps({"fits": [{"name": h, **asdict(f)} for h, f in zip(table.headings, fits)]}, indent=1, ensure_ascii=False))
    elif len(fits) == 1:
        print(FIT.fit_text(fits[0]), end="")
    else:
        for h, f in zip(table.headings, fits):
            print(f"{h}: {f.verdict}\n")
        print(FIT.table_text(table))
        print(FIT.table_text(FIT.results_side_by_side(fits)), end="")
    if out is not None:
        try:
            out.parent.mkdir(parents=True, exist_ok=True)
            with out.open("w", encoding="utf-8-sig", newline="") as fh:                # the mark at the front lets a spreadsheet read Å and ±
                fh.write(FIT.table_csv(table))
        except OSError as exc:
            return _refused(exc)
        print(f"Wrote {out}", file=sys.stderr)
    return 0
