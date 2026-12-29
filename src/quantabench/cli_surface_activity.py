"""``quantabench-cli surface-activity``: how strongly a molecule gathers at the surface of water and how much it lowers the surface tension, estimated
from its size and charge (``chem.surface_activity``, SURF-1).

    quantabench-cli surface-activity "PFOA=OC(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F" --at "1 mg/L" --at "1 mM"
    quantabench-cli surface-activity SMILES --salt --curve pfoa.csv
    quantabench-cli surface-activity --list molecules.csv --out activity.csv
"""

from __future__ import annotations

import csv
import json
import re
import sys
from pathlib import Path


def register(sub) -> None:
    p = sub.add_parser("surface-activity", help="how strongly a molecule gathers at the surface of water (K_ia) and from which concentration on it "
                                                "lowers the surface tension: an estimate in no time",
                       description="log K_ia, the air-water interfacial adsorption coefficient, from the molar volume and the charge, on a line fitted to "
                                   "39 measured fluorinated and hydrocarbon surfactants, and from it the curve of the surface tension. Within a factor of "
                                   "2.5 on average. See docs/SURFACE_ACTIVITY.md.")
    p.add_argument("smiles", nargs="*", metavar="SMILES", help="the molecule without its counter-ion; NAME=SMILES to name one")
    p.add_argument("--list", metavar="FILE", help="more molecules: a CSV/Excel table with a SMILES column, an SD file or a run folder")
    p.add_argument("--salt", action="store_true", help="the water has 0.01 mol/L of a salt or more")
    p.add_argument("--at", action="append", default=[], metavar="CONCENTRATION", help="the surface tension at this concentration, such as \"1 mg/L\" or "
                                                                                       "\"0.5 mM\"; may be repeated")
    p.add_argument("--temperature", type=float, default=298.15, help="K (default 298.15)")
    p.add_argument("--curve", metavar="FILE.csv", help="write the estimated curve of one molecule: concentration, surface tension")
    p.add_argument("--out", metavar="FILE.csv", help="write a table, one row a molecule")
    p.add_argument("--json", action="store_true")
    p.set_defaults(func=run)


def molar(text: str, molar_mass: float) -> float:
    """mol/L of "1 mg/L" or "0.5 mM"."""
    from .analysis.isotherm import IsothermError, to_molar

    m = re.fullmatch(r"\s*([0-9.]+(?:[eE][-+]?\d+)?)\s*(\S+)\s*", text)
    if not m:
        raise ValueError(f"--at {text!r}: a number and a unit, such as \"1 mg/L\" or \"0.5 mM\"")
    try:
        return float(to_molar([float(m[1])], m[2], molar_mass)[0])
    except IsothermError as exc:
        raise ValueError(f"--at {text!r}: {exc}") from exc


def run(args) -> int:
    from .chem import surface_activity as S
    from .cli_partition import split_name

    wanted = [split_name(x) for x in args.smiles]
    if args.list:
        from .chem.pubchem_enrich import read_queries

        wanted += [(q.name or q.id, q.smiles) for q in read_queries(args.list) if q.smiles]
    if not wanted:
        print("Give a molecule: a SMILES, or --list FILE.", file=sys.stderr)
        return 2
    done, bad = [], 0
    for name, smiles in wanted:
        try:
            e = S.estimate(smiles, name, salt=args.salt, kelvin=args.temperature)
            at = [molar(t, e.molar_mass) for t in args.at]
        except ValueError as exc:
            print(str(exc), file=sys.stderr)
            bad += 1
            continue
        done.append((e, at))
        if not args.json:
            print("\n".join(S.lines(e, at)))
    if args.json:
        print(json.dumps([{**e.to_dict(), "at": [{"mol_L": c, "surface_tension_mN_m": round(float(e.sigma_at(c)), 1),
                                                  "excess_umol_m2": round(1e6 * float(e.excess_at(c)), 3)} for c in at]} for e, at in done], indent=1,
                         ensure_ascii=False))
    if args.curve and done:
        with open(args.curve, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["c_mol_L", "sigma_mN_m"])
            w.writerows([f"{c:.4g}", f"{s:.2f}"] for c, s in S.curve(done[0][0]))
        print(f"Wrote {args.curve}", file=sys.stderr)
    if args.out and done:
        rows = [{k: v for k, v in e.to_dict().items() if k != "notes"} | {"notes": "; ".join(e.notes)} for e, _at in done]
        with open(Path(args.out), "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
        print(f"Wrote {args.out}", file=sys.stderr)
    return 0 if done and not bad else 1
