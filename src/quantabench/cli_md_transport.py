"""``quantabench-cli md transport`` and ``md transport-properties``: the viscosity and the self-diffusion coefficient of a
liquid (``md.transport``, ``md.transport_analysis``; SIM-5)."""

from __future__ import annotations

import sys
from pathlib import Path


def register(msub) -> None:
    from .cli_md import add_refs_flag, add_start_flags

    b = msub.add_parser("transport", help="the viscosity and the self-diffusion coefficient of a liquid: NPT for its "
                                          "volume, then NVT under a weak wave-shaped force")
    b.add_argument("--smiles", required=True, help="the molecule (neutral; one fragment)")
    b.add_argument("--name", default="", help="a short name for files and reports")
    b.add_argument("-o", "--out", required=True, help="the folder to write")
    b.add_argument("--ff", default=None, help="force field, as md liquid-slab's: oplsaa (default, switching to oplsaa-pf "
                                              "where it refuses), oplsaa-pf, oplsaa-any, ligpargen-cm1a-lbcc (LigParGen's values) and "
                                              "ligpargen-cm1a-lbcc-wjlj (the same with Watkins and Jorgensen's Lennard-Jones on the "
                                              "perfluoroalkyl C and F, a mix made here), both for comparison: not validated for "
                                              "fluorinated liquids; openff, gaff2")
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
    b.add_argument("--width", type=float, help="the box's x and y edge, Å (default: twice the cutoff + 6)")
    b.add_argument("--length", type=float, help="its z edge, Å, the wave length of the flow (default: 2.79 x the width)")
    b.add_argument("--accelerations", type=_floats, default=None, metavar="A,B,...",
                   help="the force's strengths, nm/ps2, one after the other (default 0.01,0.015,0.02)")
    b.add_argument("--flow-ns", type=float, default=2.0, help="production per acceleration, ns (default 2; a liquid as "
                                                              "viscous as water or more: 5)")
    b.add_argument("--settle-ps", type=float, default=100.0, help="after each change of the force, ps (default 100)")
    b.add_argument("--equil-ns", type=float, default=0.5, help="NPT that is dropped, ns (default 0.5)")
    b.add_argument("--volume-ns", type=float, default=1.0, help="NPT for the mean volume, ns (default 1)")
    b.add_argument("--density", type=float, help="g/cm3 to pack at (default: QuantaBench's estimate)")
    b.add_argument("--packing", choices=["auto", "packmol", "lattice"], default="auto")
    add_start_flags(b)
    b.add_argument("--timestep", type=float, default=1.0, help="fs (default 1; 2 only for molecules without hydrogen)")
    b.add_argument("--long-range", choices=["auto", "ewald", "cutoff"], default="auto",
                   help="ewald (full long-range dispersion), cutoff (LJ cutoff + homogeneous tail), or auto (default): "
                        "ewald on OpenMM, cutoff on LAMMPS")
    b.add_argument("--cutoff", type=float, default=12.0, help="LJ cutoff, Å (default 12)")
    b.add_argument("--engine", choices=["auto", "lammps", "openmm"], default="auto",
                   help="auto (default): this computer's setting, as md liquid-slab")
    b.add_argument("--seed", type=int, default=20261224)
    b.add_argument("--viscosity-ref", type=float, help="measured viscosity, mPa s, for the report")
    b.add_argument("--diffusion-ref", type=float, help="measured self-diffusion coefficient, 1e-9 m2/s, for the report")
    b.add_argument("--density-ref", type=float, help="measured density, g/cm3, for the report")
    b.add_argument("--ref-note", default="", help="where the measured values come from")
    add_refs_flag(b)
    b.add_argument("--force", action="store_true",
                   help="write the folder even when a pre-flight check finds an error (recorded as overridden)")
    b.set_defaults(func=_transport)
    p = msub.add_parser("transport-properties", help="viscosity and self-diffusion coefficient of transport folders")
    p.add_argument("dirs", nargs="+", metavar="DIR", help="one or more folders (several: a table of all)")
    p.add_argument("--json", action="store_true")
    p.set_defaults(func=_transport_properties)


def _floats(text: str) -> tuple[float, ...]:
    return tuple(float(x) for x in str(text).replace(";", ",").split(",") if x.strip())


def _transport(args) -> int:
    from .cli_md import _read_overrides, default_engine, fill_refs, start_choice
    from .md import forcefield as F
    from .md import preflight as PF
    from .md import transport as TR

    try:
        overrides = _read_overrides(args.overrides)
    except (OSError, ValueError) as exc:
        print(f"--overrides {args.overrides}: {exc}", file=sys.stderr)
        return 2
    engine, why = (args.engine, "as chosen") if args.engine != "auto" else default_engine(with_reason=True)
    more = {"accelerations": args.accelerations} if args.accelerations else {}
    fill_refs(args, "liquid-transport")
    ch = TR.TransportConfig(
        temperature=args.temperature, pressure_atm=args.pressure, width=args.width, length=args.length,
        equil_ns=args.equil_ns, volume_ns=args.volume_ns, settle_ps=args.settle_ps, flow_ns=args.flow_ns,
        timestep=args.timestep, engine=engine, long_range=args.long_range, cutoff=args.cutoff, density=args.density,
        packing=args.packing, seed=args.seed, reference_viscosity=args.viscosity_ref,
        reference_diffusion=args.diffusion_ref, reference_density=args.density_ref, reference_note=args.ref_note, **more,
        **start_choice(args))
    try:
        mol = F.prepare_molecule(args.smiles, seed=args.seed)
        rho, how = F.estimate_density(mol)
        tm = F.type_molecule(args.smiles, args.name, args.ff, mol=mol, offxml=args.offxml or F.DEFAULT_OPENFF,
                             overrides=overrides, fccf_torsion=args.fccf_torsion, ether_torsions=args.ether_torsions,
                             ligpargen_charges=args.ligpargen_charges)
        s = TR.write_transport(tm, args.out, ch, density_estimate=rho, density_source=how, force=args.force)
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

    f = s.flow
    out = [f"Wrote {', '.join(p.name for p in s.files)} to {s.out_dir}", f"  {tm.label}",
           *(f"  {x}" for x in F.choice_lines(tm)),
           f"  Liquid: {s.n_molecules} molecules ({s.n_atoms} atoms), packed by {s.packing} at {s.density:.3f} g/cm3 "
           f"({s.density_source}), a box of " + " x ".join(f"{b:.1f}" for b in s.box)
           + f" A; NPT {s.choices.equil_ns:g} + {s.choices.volume_ns:g} ns",
           "  Flow: " + ", ".join(f"{x['acceleration_nm_ps2']:g}" for x in f["stages"])
           + f" nm/ps2, {f['settle_ps']:g} ps + {f['ns']:g} ns each",
           f"  Long range: {'full long-range dispersion' if s.choices.dispersion == 'ewald' else 'LJ cutoff + tail'}, "
           f"cutoff {float(s.config.cutoff):g} A",
           f"  Engine: {s.config.engine}" + (f" ({engine_why})" if engine_why else "")]
    out += [f"  note: {n}" for n in [*tm.notes, *s.notes] if not n.startswith("force field: ")]
    out += [f"  Run: quantabench-cli md run {s.out_dir} [--detach]   (or Simulate > Run MD folder...)",
            f"  Then: quantabench-cli md transport-properties {s.out_dir}"]
    return out


def _transport_properties(args) -> int:
    from .md import sim
    from .md import transport_analysis as A

    results, failed = [], 0
    for d in args.dirs:
        folder = Path(d).expanduser()
        try:
            r = A.analyze(folder)
        except (A.TransportAnalysisError, sim.RunError, OSError, KeyError, StopIteration) as exc:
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
