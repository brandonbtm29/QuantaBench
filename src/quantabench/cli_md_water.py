"""``quantabench-cli md water-slab`` and ``md water-slab-properties``: water with a film of a molecule on both surfaces, and a
vacuum or another liquid beyond them (``md.water_slab``, ``md.water_slab_analysis``; MD-WATER-1, SIM-6)."""

from __future__ import annotations

import sys
from pathlib import Path


def register(msub) -> None:
    from .md import water as W

    w = msub.add_parser("water-slab", help="water with a film of a molecule (a PFAS, a surfactant) on both surfaces, or clean "
                                           "water: the surface tension at an area per molecule; with --oil, the interfacial "
                                           "tension against another liquid")
    w.add_argument("--smiles", help="the film's molecule, neutral or an anion, for example '[O-]S(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C"
                                    "(F)(F)F'; leave it out for clean water")
    w.add_argument("--name", default="", help="a short name for files and reports")
    w.add_argument("-o", "--out", required=True, help="the folder to write")
    n = w.add_mutually_exclusive_group()
    n.add_argument("--area", type=float, help="surface per molecule, Å² (a fluorocarbon chain standing upright covers about 28)")
    n.add_argument("--per-side", type=int, help="molecules on each surface")
    w.add_argument("--water", choices=list(W.MODELS), default=W.DEFAULT,
                   help="water model (default %(default)s; its surface tension is close to the measured one)")
    w.add_argument("--cation", choices=list(W.CATIONS), default="Na", help="counter-ion of an anion (default Na)")
    w.add_argument("--ff", default=None, help="force field of the molecule: oplsaa-pf (default), oplsaa-any (any organic "
                                              "molecule or anion, dodecyl sulfate for one, with a grade), ligpargen-cm1a-lbcc (LigParGen's values "
                                              "for a neutral molecule) and ligpargen-cm1a-lbcc-wjlj (a mix with Watkins and Jorgensen's Lennard-Jones "
                                              "made here), both for comparison: not validated for fluorinated liquids; openff, gaff2")
    w.add_argument("--fccf-torsion", default="gromacs", choices=["gromacs", "wj2001"],
                   help="oplsaa-pf: the F-C-C-F torsion (as md liquid-slab)")
    w.add_argument("--ether-torsions", default=None, choices=["black2017", "refit2026"], help="the torsions beside a perfluoroether O (as md liquid-slab)")
    w.add_argument("--overrides", metavar="FILE.json", help="parameters of the molecule to replace (as md liquid-slab)")
    w.add_argument("--temperature", type=float, default=298.15, help="K (default 298.15)")
    w.add_argument("--lateral", type=float, default=40.0, help="width of the box, Å (default 40)")
    w.add_argument("--thickness", type=float, default=50.0, help="thickness of the water, Å (default 50)")
    w.add_argument("--vacuum", type=float, default=40.0, help="vacuum beyond the film on each side, Å (default 40)")
    w.add_argument("--oil", metavar="SMILES", help="another liquid beyond both surfaces instead of a vacuum, one that does not mix "
                                                   "with water (an alkane, a perfluoroalkane): the interfacial tension")
    w.add_argument("--oil-name", default="", metavar="NAME", help="its short name")
    w.add_argument("--oil-thickness", type=float, default=40.0, metavar="Å", help="thickness of the other liquid (default 40)")
    w.add_argument("--oil-density", type=float, metavar="G_CM3", help="density it is filled at (default: an estimate; the run finds "
                                                                      "its own at --pressure)")
    w.add_argument("--pressure", type=float, default=1.0, help="with --oil: atm along z (default 1)")
    w.add_argument("--reference-tension", type=float, metavar="MN_M", help="with --oil: the measured interfacial tension, for the "
                                                                            "report")
    w.add_argument("--reference-note", default="", metavar="TEXT", help="where it is from")
    w.add_argument("--refs", choices=["measured"], help="with --oil: look the measured interfacial tension up in NIST's ThermoML "
                                                         "Archive")
    w.add_argument("--cutoff", type=float, default=12.0, help="cutoff of the direct space, Å (default 12)")
    w.add_argument("--settle-ns", type=float, default=2.0, help="ns before the production (default 2)")
    w.add_argument("--production-ns", type=float, default=8.0, help="ns of production (default 8)")
    w.add_argument("--timestep", type=float, default=2.0, help="fs (default 2: water and X-H bonds are rigid)")
    w.add_argument("--frames-ps", type=float, default=10.0, help="ps between the saved frames (default 10)")
    w.add_argument("--seed", type=int, default=20261224)
    w.add_argument("--force", action="store_true",
                   help="write the folder even when a pre-flight check finds an error (recorded as overridden)")
    w.set_defaults(func=_water_slab)
    p = msub.add_parser("water-slab-properties", help="surface tension, surface pressure, profiles and tilt of water-slab "
                                                      "folders; with the clean slab among them, the isotherm")
    p.add_argument("dirs", nargs="+", metavar="DIR", help="one or more folders")
    p.add_argument("--csv", metavar="FILE", help="also write the table as CSV")
    p.add_argument("--json", action="store_true")
    p.set_defaults(func=_properties)


def _water_slab(args) -> int:
    from .cli_md import _read_overrides
    from .md import forcefield as F
    from .md import preflight as PF
    from .md import water_slab as WS

    ref, note = args.reference_tension, args.reference_note
    if args.oil and args.refs and ref is None:
        from .md import simulate as SIM

        got = SIM.with_references(SIM.SlabChoices(smiles=args.oil, kind="water-liquid", temperature=args.temperature, refs="measured",
                                                  ref_note=note))
        ref, note = got.sigma_ref, got.ref_note
        print(f"Measured value to compare with: {note}")
    ch = WS.WaterSlabConfig(temperature=args.temperature, water=args.water, per_side=args.per_side or 0, area=args.area,
                            lateral=args.lateral, thickness=args.thickness, vacuum=args.vacuum, cation=args.cation,
                            timestep=args.timestep, cutoff=args.cutoff, settle_ns=args.settle_ns,
                            production_ns=args.production_ns, frames_ps=args.frames_ps, seed=args.seed,
                            oil_thickness=args.oil_thickness, pressure_atm=args.pressure, reference_tension=ref, reference_note=note)
    try:
        film, overrides = None, _read_overrides(args.overrides)
        if args.smiles:
            film = WS.type_film(args.smiles, args.name, args.ff, overrides=overrides,
                                fccf_torsion=args.fccf_torsion, ether_torsions=args.ether_torsions)
        oil = WS.type_oil(args.oil, args.oil_name, args.ff, density=args.oil_density, fccf_torsion=args.fccf_torsion,
                          ether_torsions=args.ether_torsions or F.ether_beside(overrides, args.smiles, args.oil)) if args.oil else None
        s = WS.write_water_slab(film, args.out, ch, oil=oil, force=args.force)
    except (F.ForceFieldError, ValueError, RuntimeError, ImportError, OSError) as exc:
        print(f"Refused: {exc}", file=sys.stderr)
        return 2
    for line in setup_lines(s):
        print(line)
    for line in PF.format_findings(s.findings, indent="    ", skip=()):
        print(f"  {line}")
    return 0


def setup_lines(s) -> list[str]:
    from .md import water as W

    film = next((c for c in s.components if c.role == "film"), None)
    m = W.model(s.choices.water)
    out = [f"Wrote {', '.join(f.name for f in s.files)} to {s.out_dir}"]
    if film is not None:
        out += [f"  Film: {film.count // 2} {film.tm.name} on each surface, {s.area:.1f} A2 per molecule. {film.tm.label}"]
    out += [f"  Water: {next(c.count for c in s.components if c.role == 'water')} {m.label}, a {s.config.slab_thickness:g} A layer; "
            f"its own surface tension is {m.surface}",
            *(f"  Counter-ions: {c.count} {c.tm.name}" for c in s.components if c.role == "ion"),
            *(f"  Beyond the water: {c.count} {c.tm.name}. {c.tm.label}" for c in s.components if c.role == "oil"),
            f"  Box: {s.box[0]:g} x {s.box[1]:g} x {s.box[2]:.1f} A, {s.n_atoms} atoms",
            f"  Run: {s.config.settle_ns:g} ns to settle + {s.config.production_ns:g} ns at {s.config.timestep:g} fs, OpenMM",
            *(f"  note: {n}" for n in s.notes),
            f"  Run it: quantabench-cli md run {s.out_dir} [--detach]   (or Simulate > Run MD folder...)",
            f"  Then: quantabench-cli md water-slab-properties {s.out_dir}" + (" CLEAN_WATER_FOLDER" if film is not None else "")]
    return out


def _properties(args) -> int:
    from .md import sim
    from .md import water_slab_analysis as A

    results, failed = [], 0
    for d in args.dirs:
        folder = Path(d).expanduser()
        try:
            results.append((folder, A.analyze(folder)))
        except (A.WaterSlabAnalysisError, sim.RunError, OSError, KeyError, StopIteration, ValueError) as exc:
            print(str(exc) if str(folder) in str(exc) else f"{folder}: {exc}", file=sys.stderr)
            failed += 1
    done = A.add_pressure([r for _f, r in results])
    for folder, r in results:
        A.write_report(folder, r)
    if args.csv and done:
        Path(args.csv).expanduser().write_text(A.table_csv(A.table(done)), encoding="utf-8")
        print(f"Wrote {args.csv}", file=sys.stderr)
    if args.json:
        if done:
            print(A.to_json(done))
    elif len(done) == 1:
        print(A.format_report(done[0]))
        print(f"Written: {A.REPORT_NAME}, {A.JSON_NAME} and {A.PROFILE_NAME} in the folder")
    elif done:
        print(A.table_text(A.table(done)))
        print("Each folder has its own report.")
    return 1 if failed else 0
