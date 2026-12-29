"""``quantabench-cli md solvation`` and ``md solvation-energy``: the free energy of solvation of a molecule in water or another liquid, by switching
it off in a simulation (``md.solvation``, ``md.solvation_analysis``; MD-FEP-1)."""

from __future__ import annotations

import json
import sys
from pathlib import Path


def register(msub) -> None:
    from .md import water as W

    p = msub.add_parser("solvation", help="the free energy of solvation of a molecule in water or another liquid, by switching it off step by step: "
                                          "Henry's constant, partition coefficients, a liquid's vapour pressure")
    p.add_argument("--smiles", required=True, help="the molecule, neutral, for example OCCC(F)(F)C(F)(F)F")
    p.add_argument("--name", default="", help="a short name for files and reports")
    p.add_argument("-o", "--out", required=True, help="the folder to write")
    p.add_argument("--solvent", metavar="SMILES", help="another liquid than water; the molecule's own SMILES gives its vapour pressure")
    p.add_argument("--solvent-name", default="", metavar="NAME", help="its short name")
    p.add_argument("--solvent-density", type=float, metavar="G_CM3", help="density it is filled at (default: an estimate; the run finds its own)")
    p.add_argument("--water", choices=list(W.MODELS), default=W.DEFAULT, help="water model (default %(default)s)")
    p.add_argument("--ff", default=None, help="force field: oplsaa-pf (default), oplsaa-any, ligpargen-cm1a-lbcc "
                   "(LigParGen's values) and ligpargen-cm1a-lbcc-wjlj (a mix with Watkins and Jorgensen's Lennard-Jones made here), both "
                   "for comparison: not validated for fluorinated liquids; openff, gaff2")
    p.add_argument("--fccf-torsion", default="gromacs", choices=["gromacs", "wj2001"], help="oplsaa-pf: the F-C-C-F torsion (as md liquid-slab)")
    p.add_argument("--ether-torsions", default=None, choices=["black2017", "refit2026"], help="the torsions beside a perfluoroether O (as md liquid-slab)")
    p.add_argument("--overrides", metavar="FILE.json", help="parameters of the molecule to replace (as md liquid-slab)")
    p.add_argument("--temperature", type=float, default=298.15, help="K (default 298.15)")
    p.add_argument("--pressure", type=float, default=1.0, help="atm (default 1)")
    p.add_argument("--edge", type=float, help="edge of the box, Å (default: by the cutoff and the molecule's length)")
    p.add_argument("--cutoff", type=float, default=12.0, help="Å (default 12)")
    p.add_argument("--window-ns", type=float, default=1.0, help="ns sampled in each window (default 1)")
    p.add_argument("--settle-ps", type=float, default=100.0, help="ps each window settles first (default 100)")
    p.add_argument("--equil-ns", type=float, default=0.5, help="ns with the molecule fully there first (default 0.5)")
    p.add_argument("--elec-steps", type=int, default=0, help="windows for the charges (default 5)")
    p.add_argument("--vdw-steps", type=int, default=0, help="windows for the Lennard-Jones energy (default: by the molecule's size)")
    p.add_argument("--timestep", type=float, default=2.0, help="fs (default 2: water and X-H bonds are rigid)")
    p.add_argument("--reference", type=float, metavar="KCAL", help="a measured free energy of solvation, for the report")
    p.add_argument("--reference-note", default="", metavar="TEXT", help="where it is from")
    p.add_argument("--refs", choices=["measured"], help="in water: look the measured Henry's law constant up in Sander's compilation")
    p.add_argument("--seed", type=int, default=20261224)
    p.add_argument("--force", action="store_true", help="write the folder even when a pre-flight check finds an error (recorded as overridden)")
    p.set_defaults(func=_solvation)
    e = msub.add_parser("solvation-energy", help="the free energy of solvation from md solvation folders; two folders of one molecule, water "
                                                 "first, give its partition coefficient")
    e.add_argument("dirs", nargs="+", metavar="DIR")
    e.add_argument("--json", action="store_true")
    e.set_defaults(func=_energy)


def measured_kcal(smiles: str, kelvin: float) -> tuple[float | None, str]:
    """(ΔG(solv) in water from the measured log Kaw, where it is from); (None, why) without one."""
    from .md import simulate as SIM
    from .md.solvation import kcal_per_log

    got = SIM.with_references(SIM.SlabChoices(smiles=smiles, kind="solvation", temperature=kelvin, refs="measured"))
    return (None if got.logkaw_ref is None else float(got.logkaw_ref) * kcal_per_log(kelvin)), got.ref_note


def _solvation(args) -> int:
    from .cli_md import _read_overrides
    from .md import forcefield as F
    from .md import preflight as PF
    from .md import solvation as SV

    ref, note = args.reference, args.reference_note
    if args.refs and ref is None and not args.solvent:
        ref, note = measured_kcal(args.smiles, args.temperature)
        print(f"Measured value to compare with: {'' if ref is None else f'{ref:.2f} kcal/mol, '}{note}")
    ch = SV.SolvationConfig(temperature=args.temperature, pressure_atm=args.pressure, water=args.water, edge=args.edge, cutoff=args.cutoff,
                            timestep=args.timestep, equil_ns=args.equil_ns, settle_ps=args.settle_ps, window_ns=args.window_ns,
                            elec_steps=args.elec_steps, vdw_steps=args.vdw_steps, seed=args.seed, reference_kcal=ref,
                            reference_note=note if ref is not None else "")
    try:
        overrides = _read_overrides(args.overrides)
        solute = SV.type_solute(args.smiles, args.name, args.ff, overrides=overrides, fccf_torsion=args.fccf_torsion,
                                ether_torsions=args.ether_torsions)
        solvent = (SV.type_solvent(args.solvent, args.solvent_name, args.ff, density=args.solvent_density, fccf_torsion=args.fccf_torsion,
                                   ether_torsions=args.ether_torsions or F.ether_beside(overrides, args.smiles, args.solvent))
                   if args.solvent else SV.water_solvent(args.water))
        s = SV.write_solvation(solute, solvent, args.out, ch, force=args.force)
    except (F.ForceFieldError, ValueError, RuntimeError, ImportError, OSError) as exc:
        print(f"Refused: {exc}", file=sys.stderr)
        return 2
    print("\n".join(setup_lines(s)))
    for line in PF.format_findings(s.findings, indent="    ", skip=()):
        print(f"  {line}")
    return 0


def setup_lines(s) -> list[str]:
    solute, solvent = s.components
    w = s.windows
    return [f"Wrote {', '.join(f.name for f in s.files)} to {s.out_dir}", f"  Molecule: {solute.tm.name}. {solute.tm.label}",
            f"  Liquid: {solvent.count} {solvent.tm.name}. {solvent.tm.label}",
            f"  Box: {s.box[0]:g} A wide, {s.n_atoms} atoms",
            f"  Run: {len(w['stages'])} windows of {w['ns']:g} ns, {s.total_ns:g} ns in all at {s.config.timestep:g} fs, OpenMM",
            *(f"  note: {n}" for n in s.notes),
            f"  Run it: quantabench-cli md run {s.out_dir} [--detach]   (or Simulate > Run MD folder...)",
            f"  Then: quantabench-cli md solvation-energy {s.out_dir}"]


def _energy(args) -> int:
    from .md import sim
    from .md import solvation_analysis as A

    results, failed = [], 0
    for d in args.dirs:
        folder = Path(d).expanduser()
        try:
            r = A.analyze(folder)
        except (A.SolvationError, sim.RunError, OSError, KeyError, ValueError) as exc:
            print(str(exc) if str(folder) in str(exc) else f"{folder}: {exc}", file=sys.stderr)
            failed += 1
            continue
        A.write_report(folder, r)
        results.append(r)
    between = []
    if results:
        first = results[0]
        for r in results[1:]:
            try:
                k, err = A.partition(first, r)
            except A.SolvationError as exc:
                between.append({"from": first.solvent, "to": r.solvent, "error_text": str(exc)})
                continue
            between.append({"from": first.solvent, "to": r.solvent, "log_K": round(k, 3), "error": round(err, 3)})
    if args.json:
        print(json.dumps({"results": [r.to_dict() for r in results], "partition": between}, indent=1, ensure_ascii=False))
    else:
        for r in results:
            print("\n".join(A.lines(r)))
        for b in between:
            print(f"log K between {b['to']} and {b['from']}: " + (b["error_text"] if "error_text" in b else f"{b['log_K']:.2f} ± {b['error']:.2f}"))
        if results:
            print(f"Written: {A.REPORT} and {A.RESULT} in {'the folder' if len(results) == 1 else 'each folder'}")
    return 1 if failed else 0
