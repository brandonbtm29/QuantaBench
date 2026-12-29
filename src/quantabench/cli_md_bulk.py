"""``quantabench-cli md bulk-liquid`` and ``md bulk-properties``: a bulk liquid with its gas phase, for the density, the
heat of vaporization and the properties that follow from them (``md.bulk``, ``md.bulk_analysis``; SIM-2)."""

from __future__ import annotations

import sys
from pathlib import Path


def register(msub) -> None:
    from .cli_md import add_refs_flag, add_start_flags

    b = msub.add_parser("bulk-liquid", help="a bulk liquid (NPT) and the same molecule in the gas phase: density, heat "
                                            "of vaporization, solubility parameter, thermal expansion, compressibility")
    b.add_argument("--smiles", required=True, help="the molecule (neutral; one fragment)")
    b.add_argument("--name", default="", help="a short name for files and reports")
    b.add_argument("-o", "--out", required=True, help="the folder to write")
    b.add_argument("--ff", default=None, help="force field, as md liquid-slab's: oplsaa (default, switching to oplsaa-pf "
                                              "where it refuses), oplsaa-pf, oplsaa-any, ligpargen-cm1a-lbcc (LigParGen's values) and "
                                              "ligpargen-cm1a-lbcc-wjlj (the same with Watkins and Jorgensen's Lennard-Jones on the "
                                              "perfluoroalkyl C and F, a mix made here), both for comparison: not validated for "
                                              "fluorinated liquids; openff, gaff2")
    b.add_argument("--ff-charges", default="auto", metavar="SCHEME",
                   help="with --ff oplsaa-any: where the charges come from (as md liquid-slab)")
    b.add_argument("--fccf-torsion", default="gromacs", choices=["gromacs", "wj2001"],
                   help="oplsaa / oplsaa-pf: the F-C-C-F torsion (as md liquid-slab)")
    b.add_argument("--ether-torsions", default=None, choices=["black2017", "refit2026"],
                   help="oplsaa-pf and oplsaa-any: the torsions beside a perfluoroether O: black2017 (as published; such bonds do not turn at room temperature) or refit2026 (refitted to quantum chemistry, FF-1g). Default: refit2026 for a perfluoroether, that is carbon, fluorine and ether O only; "
                        "black2017 for any other molecule, such as a hydrofluoroether")
    b.add_argument("--ligpargen-charges", default="raw", choices=["raw", "symmetric"],
                   help="with the LigParGen force fields: LigParGen's charges as it gives them, or averaged over "
                        "symmetry-equivalent atoms (as md liquid-slab)")
    b.add_argument("--offxml", default=None, help="with --ff openff: the SMIRNOFF file")
    b.add_argument("--overrides", metavar="FILE.json", help="parameters to replace (as md liquid-slab)")
    b.add_argument("--temperature", type=float, default=298.15, help="K (default 298.15)")
    b.add_argument("--pressure", type=float, default=1.0, help="atm (default 1)")
    b.add_argument("--molecules", type=int, help="molecules in the box (default: at least 300, and a box that clears "
                                                 "twice the cutoff by 6 Å)")
    b.add_argument("--density", type=float, help="g/cm3 to pack at (default: QuantaBench's estimate)")
    b.add_argument("--packing", choices=["auto", "packmol", "lattice"], default="auto")
    add_start_flags(b)
    b.add_argument("--conformer-window", type=float, default=3.0, metavar="KCAL",
                   help="with --conformers: kcal/mol above the lowest conformer that the start may take (default 3)")
    b.add_argument("--conformers-from", metavar="RUN_FOLDER",
                   help="start the liquid and the gas from the conformers of a QuantaBench run folder (as md liquid-slab), "
                        "for example a ring that GFN2-xTB puts in another shape than this build's MMFF94s search; with "
                        "--conformers 1 every molecule starts in that run's lowest conformer")
    b.add_argument("--equil-ns", type=float, default=0.5, help="NPT before the production, ns (default 0.5)")
    b.add_argument("--production-ns", type=float, default=5.0, help="NPT production, ns (default 5)")
    b.add_argument("--timestep", type=float, default=1.0, help="fs (default 1; 2 only for molecules without hydrogen)")
    b.add_argument("--long-range", choices=["auto", "ewald", "cutoff"], default="auto",
                   help="ewald (full long-range dispersion), cutoff (LJ cutoff + homogeneous tail), or auto (default): "
                        "ewald on OpenMM, as the slabs, cutoff on LAMMPS")
    b.add_argument("--cutoff", type=float, default=12.0, help="LJ cutoff, Å (default 12)")
    b.add_argument("--no-gas", action="store_true", help="the liquid only: no heat of vaporization")
    b.add_argument("--gas-copies", type=int, default=64, help="gas-phase copies of the molecule (default 64)")
    b.add_argument("--gas-ns", type=float, default=1.0, help="ns per gas-phase copy (default 1)")
    b.add_argument("--frames-ps", type=float, default=0.0, metavar="PS",
                   help="OpenMM: save frames of the liquid and the gas every PS ps (5 is a good start), for md ff-gradients, "
                        "md ff-reweight and md ff-step; about 12 bytes per atom and frame (default 0: none)")
    b.add_argument("--engine", choices=["auto", "lammps", "openmm"], default="auto",
                   help="auto (default): this computer's setting, as md liquid-slab")
    b.add_argument("--seed", type=int, default=20261120)
    b.add_argument("--density-ref", type=float, help="measured density, g/cm3, for the report")
    b.add_argument("--dhvap-ref", type=float, help="measured heat of vaporization, kJ/mol, for the report")
    b.add_argument("--ref-note", default="", help="where the measured values come from")
    add_refs_flag(b)
    b.add_argument("--force", action="store_true",
                   help="write the folder even when a pre-flight check finds an error (recorded as overridden)")
    b.set_defaults(func=_bulk_liquid)
    p = msub.add_parser("bulk-properties", help="density, heat of vaporization, solubility parameter, thermal expansion "
                                                "and compressibility of bulk-liquid folders")
    p.add_argument("dirs", nargs="+", metavar="DIR", help="one or more folders (several: a table of all)")
    p.add_argument("--skip-ns", type=float, help="drop exactly this much of the NPT (default: the folder's equilibration "
                                                 "time, or more when the density settled later)")
    p.add_argument("--json", action="store_true")
    p.set_defaults(func=_bulk_properties)


def _bulk_liquid(args) -> int:
    from .cli_md import _read_overrides, default_engine, fill_refs, start_choice
    from .md import bulk as B
    from .md import forcefield as F
    from .md import preflight as PF

    try:
        overrides = _read_overrides(args.overrides)
    except (OSError, ValueError) as exc:
        print(f"--overrides {args.overrides}: {exc}", file=sys.stderr)
        return 2
    engine, why = (args.engine, "as chosen") if args.engine != "auto" else default_engine(with_reason=True)
    fill_refs(args, "bulk-liquid")
    ch = B.BulkLiquidConfig(
        temperature=args.temperature, pressure_atm=args.pressure, molecules=args.molecules, equil_ns=args.equil_ns,
        production_ns=args.production_ns, timestep=args.timestep, engine=engine, long_range=args.long_range,
        cutoff=args.cutoff, density=args.density, packing=args.packing, seed=args.seed, gas=not args.no_gas,
        gas_copies=args.gas_copies, gas_ns=args.gas_ns, frames_ps=args.frames_ps, reference_density=args.density_ref,
        reference_dhvap=args.dhvap_ref, reference_note=args.ref_note, conformer_window=args.conformer_window,
        conformers_from=str(Path(args.conformers_from).expanduser()) if args.conformers_from else "", **start_choice(args))
    try:
        mol = F.prepare_molecule(args.smiles, seed=args.seed)
        rho, how = F.estimate_density(mol)
        tm = F.type_molecule(args.smiles, args.name, args.ff, mol=mol, offxml=args.offxml or F.DEFAULT_OPENFF,
                             overrides=overrides, fccf_torsion=args.fccf_torsion, ether_torsions=args.ether_torsions,
                             charges=args.ff_charges, ligpargen_charges=args.ligpargen_charges)
        s = B.write_bulk_liquid(tm, args.out, ch, density_estimate=rho, density_source=how, force=args.force)
    except (ValueError, RuntimeError, ImportError) as exc:
        print(f"Refused: {exc}", file=sys.stderr)
        return 2
    for line in setup_lines(tm, s, why):
        print(line)
    for line in PF.format_findings(s.findings, indent="    ", skip=()):
        print(f"  {line}")
    return 0


def setup_lines(tm, s, engine_why: str = "") -> list[str]:
    """What was written, in plain lines (the CLI; ``md setup`` too)."""
    from .md import forcefield as F

    g = s.gas
    out = [f"Wrote {', '.join(p.name for p in s.files)} to {s.out_dir}", f"  {tm.label}",
           *(f"  {x}" for x in F.choice_lines(tm)),
           f"  Liquid: {s.n_molecules} molecules ({s.n_atoms} atoms), packed by {s.packing} at {s.density:.3f} g/cm3 "
           f"({s.density_source}), a {s.box[0]:.1f} A cube; NPT {s.choices.equil_ns:g} + {s.choices.production_ns:g} ns",
           f"  Gas: {g['copies']} copies x {g['ns']:g} ns" if g else "  No gas phase: no heat of vaporization",
           f"  Long range: {'full long-range dispersion' if s.choices.method == 'ewald' else 'LJ cutoff + tail'}, "
           f"cutoff {float(s.config.cutoff):g} A",
           f"  Engine: {s.config.engine}" + (f" ({engine_why})" if engine_why else "")]
    out += [f"  note: {n}" for n in [*tm.notes, *s.notes] if not n.startswith("force field: ")]
    out += [f"  Run: quantabench-cli md run {s.out_dir} [--detach]   (or Simulate > Run MD folder...)",
            f"  Then: quantabench-cli md bulk-properties {s.out_dir}"]
    if s.choices.frames_ps:
        out.append(f"        quantabench-cli md ff-gradients {s.out_dir}")
    return out


def _bulk_properties(args) -> int:
    from .md import bulk_analysis as A
    from .md import sim

    results, failed = [], 0
    for d in args.dirs:
        folder = Path(d).expanduser()
        try:
            r = A.analyze(folder, skip_ns=args.skip_ns)
        except (A.BulkAnalysisError, sim.RunError, OSError, KeyError, StopIteration) as exc:
            print(f"{folder}: {exc}" if str(folder) not in str(exc) else str(exc), file=sys.stderr)
            failed += 1
            continue
        A.write_report(folder, r)
        results.append(r)
    if args.json:
        if results:
            print(A.to_json(results))
    elif len(results) == 1:
        print(A.format_report(results[0]))
        print(f"Written: {A.REPORT_NAME} and {A.JSON_NAME} in the folder")
    elif results:
        print("\n".join(A.compare_lines(results)))
    return 1 if failed else 0
