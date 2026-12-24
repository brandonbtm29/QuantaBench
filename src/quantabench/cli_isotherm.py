"""``quantabench-cli isotherm``: surface tension against concentration, to the surface excess, the area per molecule and the CMC
(``analysis.isotherm``, ISO-1).

    quantabench-cli isotherm pfoa.csv --ionic                              # a 1:1 ionic surfactant without added salt
    quantabench-cli isotherm ftoh.csv --unit mg/L --molar-mass 264.09
    quantabench-cli isotherm pfbs.csv --ionic --films pfbs-60 pfbs-80      # MD films on water beside the measured curve
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path


def register(sub) -> None:
    p = sub.add_parser("isotherm", help="surface tension against concentration: the maximum surface excess, the area per molecule and "
                                        "the critical micelle concentration of a surfactant",
                       description="Fits Langmuir's (Szyszkowski), Volmer's or Frumkin's isotherm to measured surface tensions, with a plateau at "
                                   "the critical micelle concentration when the data show one. docs/ISOTHERMS.md has the equations.")
    p.add_argument("file", metavar="FILE.csv", help="a table with a column of concentrations, its unit in the title such as c (mM), and "
                                                    "one of surface tensions in mN/m; a row at concentration 0 is the water alone")
    p.add_argument("--ionic", action="store_true", help="a 1:1 ionic surfactant without added salt (Gibbs' n = 2)")
    p.add_argument("--ions", type=float, metavar="N", help="Gibbs' n itself (default 1, or 2 with --ionic)")
    p.add_argument("--model", choices=["auto", "langmuir", "volmer", "frumkin"], default="auto",
                   help="auto takes Langmuir's unless another fits clearly better (default)")
    p.add_argument("--cmc", default="auto", metavar="auto|none|C",
                   help="auto: a plateau when the data show one (default); none; or a value in the column's unit, the points above it left out")
    p.add_argument("--sigma0", type=float, metavar="MN_M", help="surface tension without surfactant (default: the row at 0, else water's)")
    p.add_argument("--temperature", type=float, default=298.15, help="K (default 298.15)")
    p.add_argument("--concentration", default="", metavar="COLUMN", help="the column's title, when it is not found")
    p.add_argument("--tension", default="", metavar="COLUMN", help="the column's title, when it is not found")
    p.add_argument("--unit", default="", help="of the concentrations, when the title has none: M, mM, uM, nM, g/L, mg/L, ug/L or ng/L")
    p.add_argument("--molar-mass", type=float, metavar="G_MOL", help="for concentrations by mass")
    p.add_argument("--films", nargs="+", default=[], metavar="DIR", help="folders of md water-slab with their reports: which concentration "
                                                                         "makes each film, and the pressure measured there")
    p.add_argument("--out", metavar="CURVE.csv", help="write the fitted curve: concentration, surface tension, area per molecule")
    p.add_argument("--json", action="store_true", help="print JSON instead of the table")
    p.set_defaults(func=run)


def run(args) -> int:
    from .analysis import isotherm as I

    try:
        data = I.read_csv(args.file, concentration=args.concentration, tension=args.tension, unit=args.unit, molar_mass=args.molar_mass)
        cmc: str | float | None = args.cmc
        if args.cmc == "none":
            cmc = None
        elif args.cmc != "auto":
            try:
                cmc = float(I.to_molar([float(args.cmc)], data.unit, args.molar_mass)[0])
            except ValueError as exc:
                raise I.IsothermError(f"--cmc {args.cmc}: auto, none or a number in {data.unit}") from exc
        fit = I.fit_isotherm(data, ions=args.ions or (2.0 if args.ionic else 1.0), model=args.model, temperature=args.temperature,
                             sigma0=args.sigma0, cmc=cmc)
        films = I.compare_films(fit, I.read_films(args.films)) if args.films else []
    except (I.IsothermError, OSError) as exc:
        print(str(exc), file=sys.stderr)
        return 2
    if args.out:
        path = Path(args.out).expanduser()
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["c_mol_L", "sigma_mN_m", "area_per_molecule_A2"])
            w.writerows([f"{c:.6g}", f"{s:.4f}", f"{a:.4f}"] for c, s, a in I.curve(fit))
        print(f"Wrote {path}", file=sys.stderr)
    print(json.dumps({**fit.to_dict(), "films": films}, indent=1) if args.json else I.format_report(fit, films), end="" if not args.json else "\n")
    return 0
