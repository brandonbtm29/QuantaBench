"""``quantabench-cli md water-surface`` and ``md surface-energy``: the free energy of a molecule at every depth through the surface of water, and from it K_ia,
the air-water interfacial adsorption coefficient (``md.water_surface``, ``md.water_surface_analysis``; MD-PMF-1)."""

from __future__ import annotations

import json
import sys
from pathlib import Path


def register(msub) -> None:
    from .md import water as W
    from .md.water_surface import SurfaceConfig

    d = SurfaceConfig()
    p = msub.add_parser("water-surface", help="how strongly a molecule gathers at the surface of water (K_ia), from the free energy at every depth "
                                              "through the surface")
    p.add_argument("--smiles", required=True, help="the molecule, neutral or an anion without its counter-ion, for example "
                                                   "[O-]S(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F")
    p.add_argument("--name", default="", help="a short name for files and reports")
    p.add_argument("-o", "--out", required=True, help="the folder to write")
    p.add_argument("--water", choices=list(W.MODELS), default=W.DEFAULT, help="water model (default %(default)s)")
    p.add_argument("--ff", default=None, help="force field: oplsaa-pf (default), oplsaa-any, ligpargen-cm1a-lbcc "
                   "(LigParGen's values) and ligpargen-cm1a-lbcc-wjlj (a mix with Watkins and Jorgensen's Lennard-Jones made here), both "
                   "for comparison: not validated for fluorinated liquids; openff, gaff2")
    p.add_argument("--fccf-torsion", default="gromacs", choices=["gromacs", "wj2001"], help="oplsaa-pf: the F-C-C-F torsion (as md liquid-slab)")
    p.add_argument("--ether-torsions", default=None, choices=["black2017", "refit2026"], help="the torsions beside a perfluoroether O (as md liquid-slab)")
    p.add_argument("--overrides", metavar="FILE.json", help="parameters of the molecule to replace (as md liquid-slab)")
    p.add_argument("--cation", choices=list(W.CATIONS), default="Na", help="an anion's counter-ion (default Na)")
    p.add_argument("--temperature", type=float, default=d.temperature, help="K (default 298.15)")
    p.add_argument("--lateral", type=float, help="width of the box, Å (default: by the cutoff and the molecule's length)")
    p.add_argument("--per-side", type=int, default=d.per_side, choices=[1, 2, 4], help="copies at each surface (default 1); 4 make the run four times "
                                                                                        "shorter in a box four times as large, which suits a GPU")
    p.add_argument("--thickness", type=float, default=d.thickness, help="Å of water (default 40)")
    p.add_argument("--depth", type=float, default=d.depth, help="the deepest window, Å under the surface (default 13)")
    p.add_argument("--height", type=float, help="the highest window, Å over the surface (default 14, for an ion 6)")
    p.add_argument("--spacing", type=float, default=d.spacing, help="Å between windows (default 1.5)")
    p.add_argument("--cutoff", type=float, default=d.cutoff, help="Å (default 12; LJ-PME beyond it)")
    p.add_argument("--window-ns", type=float, default=d.window_ns, help="ns sampled in each window (default 2)")
    p.add_argument("--settle-ps", type=float, default=d.settle_ps, help="ps each window settles first (default 200)")
    p.add_argument("--equil-ns", type=float, default=d.equil_ns, help="ns before the first window (default 0.3)")
    p.add_argument("--timestep", type=float, default=d.timestep, help="fs (default 2: water and X-H bonds are rigid)")
    p.add_argument("--reference", type=float, metavar="LOG_KIA", help="a measured log K_ia (K_ia in cm), for the report")
    p.add_argument("--reference-note", default="", metavar="TEXT", help="where it is from")
    p.add_argument("--refs", choices=["measured"], help="look the measured K_ia up among the 39 values of Brusseau 2019")
    p.add_argument("--seed", type=int, default=d.seed)
    p.add_argument("--force", action="store_true", help="write the folder even when a pre-flight check finds an error (recorded as overridden)")
    p.set_defaults(func=_setup)
    e = msub.add_parser("surface-energy", help="K_ia and the free energy profile from md water-surface folders")
    e.add_argument("dirs", nargs="+", metavar="DIR")
    e.add_argument("--json", action="store_true")
    e.set_defaults(func=_energy)


def _setup(args) -> int:
    from .cli_md import _read_overrides
    from .md import forcefield as F
    from .md import preflight as PF
    from .md import water_surface as WS
    from .md.water_slab import type_film

    d = WS.SurfaceConfig()
    ref, note = args.reference, args.reference_note
    if args.refs and ref is None:
        from .chem.surface_activity import measured

        ref, note = measured(args.smiles)
        print(f"Measured value to compare with: {'' if ref is None else f'log K_ia {ref:.2f}, '}{note}")
        if ref is not None:
            from .chem.measured import looked_up_note

            note = looked_up_note("log_kia", f"{ref:.2f}", note)
    ch = WS.SurfaceConfig(temperature=args.temperature, water=args.water, lateral=args.lateral, thickness=args.thickness, depth=args.depth,
                          per_side=args.per_side,
                          height=args.height or d.height, height_ion=args.height or d.height_ion, spacing=args.spacing, cation=args.cation,
                          timestep=args.timestep, cutoff=args.cutoff, equil_ns=args.equil_ns, settle_ps=args.settle_ps, window_ns=args.window_ns,
                          seed=args.seed, reference_log_kia=ref,
                          reference_note=note if ref is not None else "")
    try:
        tm = type_film(args.smiles, args.name, args.ff, overrides=_read_overrides(args.overrides), fccf_torsion=args.fccf_torsion,
                       ether_torsions=args.ether_torsions)
        s = WS.write_water_surface(tm, args.out, ch, force=args.force)
    except (F.ForceFieldError, ValueError, RuntimeError, ImportError, OSError) as exc:
        print(f"Refused: {exc}", file=sys.stderr)
        return 2
    print("\n".join(setup_lines(s)))
    for line in PF.format_findings(s.findings, indent="    ", skip=()):
        print(f"  {line}")
    return 0


def setup_lines(s) -> list[str]:
    tm, w = s.components[0].tm, s.windows
    return [f"Wrote {', '.join(f.name for f in s.files)} to {s.out_dir}", f"  Molecule: {tm.name}, {s.components[0].count} copies. {tm.label}",
            f"  Water: {s.components[-1].count} molecules. {s.components[-1].tm.label}",
            f"  Box: {s.box[0]:g} x {s.box[1]:g} x {s.box[2]:.0f} A, {s.n_atoms} atoms",
            f"  Run: {len(w['stages'])} windows of {w['ns']:g} ns, {s.total_ns:g} ns in all at {s.config.timestep:g} fs, OpenMM",
            *(f"  note: {n}" for n in s.notes),
            f"  Run it: quantabench-cli md run {s.out_dir} [--detach]   (or Simulate > Run MD folder...)",
            f"  Then: quantabench-cli md surface-energy {s.out_dir}"]


def _energy(args) -> int:
    from .md import sim
    from .md import water_surface_analysis as A

    results, failed = [], 0
    for d in args.dirs:
        folder = Path(d).expanduser()
        try:
            r = A.analyze(folder)
        except (A.SurfaceError, sim.RunError, OSError, KeyError, ValueError) as exc:
            print(str(exc) if str(folder) in str(exc) else f"{folder}: {exc}", file=sys.stderr)
            failed += 1
            continue
        A.write_report(folder, r)
        results.append(r)
    if args.json:
        print(json.dumps([r.to_dict() for r in results], indent=1, ensure_ascii=False))
    else:
        for r in results:
            print("\n".join(A.lines(r)))
        if results:
            print(f"Written: {A.REPORT}, {A.RESULT} and {A.PROFILE} in {'the folder' if len(results) == 1 else 'each folder'}")
    return 1 if failed else 0
