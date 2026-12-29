"""``quantabench-cli md liquid-slab`` and ``md surface-tension`` (MD-2): liquid-vapour slabs of pure liquids in
LAMMPS and their surface tension.

    quantabench-cli md liquid-slab --smiles "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F" --name c6f14 -o DIR
        [--ff oplsaa|oplsaa-pf|oplsaa-any|ligpargen-cm1a-lbcc|ligpargen-cm1a-lbcc-wjlj|openff|gaff2] [--fccf-torsion gromacs|wj2001]
        [--long-range auto|ewald|cutoff] [--cutoff RC] [--purpose screen|reference]
        [--gpu auto|yes|no] [--coulomb-accuracy A] [--coulomb-mesh spacing|accuracy] [--disp-grid spacing|accuracy]
        [--disp-gewald G]
        [--disp-spacing H] [--disp-accuracy REAL KSPACE] [--dispersion ewald|cutoff12|cutoff16|...]
        [--size pilot|full] [--molecules N] [--sigma-ref 12.23 --density-ref 1.67] [--run]
        [--engine lammps|openmm] [--frame-every N] [--kb-every N] [--ta-every auto|N] (OPENMM-1, TA-DEFAULT)
        [--sigma-precision auto|double|run] [--kb-every-double N] (GPU-SCREEN-2)
        [--orientation random|aligned] [--conformers auto|N] [--stereo warn|error] [--conformer-window KCAL] [--conformers-from RUN_FOLDER]
        [--anneal-temperature K] [--anneal-ps PS] [--cool-ps PS] (the start: SLAB-START-1)
        [--no-guard] [--guard-temperature LO HI] [--guard-energy KT] [--guard-bulk-temperature LO HI]
        [--guard-bulk-density LO HI] [--guard-bulk-plateau TOL] (the blow-up guard, both engines)
        (the long-range options and their recommendation: md.long_range, MD-LR)
    quantabench-cli md liquid-slab --list-ff
    quantabench-cli md surface-tension DIR [--skip-ns 2] [--block-ns 1] [--json] [--no-isotropy]
        [--sigma-estimator on-the-fly|corrected|rerun] [--sigma-error blocks|half-blocks|plateau]
        [--rerun auto|lammps|openmm|openmm-reference|none] [--threads N]   (an OpenMM run: its frames in double
        precision first, OPENMM-1)
    quantabench-cli md estimate (DIR | --atoms N --ns NS) [--dispersion ewald] [--geometry slab|bulk]
        [--machine NAME] [--all-variants] [--include-unverified] [--json]
                                                 run time from each machine's MD benchmark (MD-BENCH-1/2)
    quantabench-cli md run DIR [--variant auto|cpu|gpu|gpu-cutoff16] [--threads N] [--priority P] [--detach]
        [--ignore-preflight]
    quantabench-cli md status DIR [--json]
    quantabench-cli md pause DIR [--now]
    quantabench-cli md resume DIR [--variant ...] [--threads N] [--detach]
        MD runs as jobs (SIM-1, md.supervisor): segments, pause through a STOP file, resume from a checkpoint
    quantabench-cli md check DIR [--all] [--json] [--no-after]
        the pre-flight checks of an MD folder (SIM-3, md.preflight): errors, warnings and notes, and the
        after-the-fact checks of the outputs it has (exit 1 when there is an error)
    md liquid-slab and md smd refuse to write a folder with a pre-flight error (--force writes it, the errors marked
    overridden); md run refuses to start one (--ignore-preflight)
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

LR_PURPOSES = ("screen", "reference")


def register(msub) -> None:
    from . import (
        cli_md_bulk,
        cli_md_ff,
        cli_md_solvation,
        cli_md_structure,
        cli_md_transport,
        cli_md_water,
        cli_md_water_surface,
        cli_md_write_up,
    )

    cli_md_bulk.register(msub)
    cli_md_structure.register(msub)
    cli_md_solvation.register(msub)
    cli_md_transport.register(msub)
    cli_md_ff.register(msub)
    cli_md_water.register(msub)
    cli_md_water_surface.register(msub)
    cli_md_write_up.register(msub)
    ls = msub.add_parser("liquid-slab", help="liquid-vapour slab of a pure liquid (bulk NPT, then NVT slab) for its "
                                             "surface tension, for LAMMPS or OpenMM")
    ls.add_argument("--smiles", help="the molecule (neutral; one fragment)")
    ls.add_argument("--name", default="", help="a short name for files and reports")
    ls.add_argument("-o", "--out", help="folder for system.data, ff.params, in.bulk, in.slab, README.txt")
    ls.add_argument("--ff", default=None, help="force field: oplsaa (the default; without --ff a molecule it refuses but "
                    "oplsaa-pf types gets oplsaa-pf, with a note; --ff oplsaa refuses it), oplsaa-pf (OPLS-AA + published "
                    "fluorinated groups, FF-1), oplsaa-any (any organic molecule, with labelled fallbacks and a grade; never "
                    "automatic), ligpargen-cm1a-lbcc (your own LigParGen's OPLS-AA parameters and charges, for "
                    "comparison: not validated for fluorinated liquids; never automatic), ligpargen-cm1a-lbcc-wjlj (the same with "
                    "Watkins-Jorgensen 2001's LJ on the perfluoroalkyl C and F, as oplsaa-pf has them: a mix made here, for comparison too), "
                    "openff, gaff2 (--list-ff)")
    ls.add_argument("--ff-charges", default="auto", metavar="SCHEME",
                    help="with --ff oplsaa-any: where the charges come from (default auto: the tables' when they fit, else "
                         "scaled CM5 charges from xtb; quantabench-cli ff build --help)")
    ls.add_argument("--fccf-torsion", default="gromacs", choices=["gromacs", "wj2001"],
                    help="oplsaa / oplsaa-pf: the F-C-C-F torsion of fluoroalkyl chains: gromacs (default; GROMACS' "
                         "1,2-difluoride term, V3 = 0, as the validated pilots ran) or wj2001 (Watkins & Jorgensen "
                         "2001's own term, V3 = 0.25 kcal/mol)")
    ls.add_argument("--ether-torsions", default=None, choices=["black2017", "refit2026"],
                    help="oplsaa-pf and oplsaa-any: the torsions beside a perfluoroether O: black2017 (as published; such bonds do not turn at room temperature) or refit2026 (refitted to quantum chemistry, FF-1g). Default: refit2026 for a perfluoroether, that is carbon, fluorine and ether O only; "
                         "black2017 for any other molecule, such as a hydrofluoroether")
    ls.add_argument("--ligpargen-charges", default="raw", choices=["raw", "symmetric"],
                    help="with --ff ligpargen-cm1a-lbcc or ligpargen-cm1a-lbcc-wjlj: raw (default; LigParGen's charges "
                         "as it gives them) or symmetric (averaged over symmetry-equivalent atoms; the net charge is "
                         "kept)")
    ls.add_argument("--offxml", default=None, help="with --ff openff: the SMIRNOFF file (default openff-2.3.0.offxml)")
    ls.add_argument("--overrides", metavar="FILE.json",
                    help="JSON file of parameters to replace, with their source: Lennard-Jones and charges by atom type, "
                         'torsions by label, e.g. {"source": "...", "lj": {"f": {"epsilon": 0.06, "sigma": 2.9}}, '
                         '"charges": {"types": {"opls_956": -0.264}, "balance": "opls_957"}, '
                         '"dihedrals": {"F-CT-CT-F": [-2.5, 0, 0.25, 0]}} (docs/ENGINES.md)')
    lr = ls.add_argument_group("long-range interactions (md.long_range; without a choice the recommendation for this "
                               "setup is used, and it is printed either way)")
    lr.add_argument("--long-range", default="auto", metavar="METHOD",
                    help="auto (the recommendation; default), ewald (full long-range dispersion: lj/long/coul/long + "
                         "pppm/disp, CPU only) or cutoff (LJ cutoff + analytic tail: lj/cut/coul/long + pppm, GPU or "
                         "CPU)")
    lr.add_argument("--cutoff", type=float, metavar="RC",
                    help="LJ cutoff (screening length), Å, 8-30: the real-space cutoff of the LJ and Coulomb terms "
                         "(default: ewald 12, cutoff 16)")
    lr.add_argument("--purpose", choices=sorted(LR_PURPOSES), default="screen",
                    help="what the recommendation aims at: screen (σ to a few %%, the fastest on the machine; "
                         "default) or reference (numerically converged full long-range dispersion)")
    lr.add_argument("--gpu", default="auto", metavar="auto|yes|no",
                    help="can LAMMPS use a GPU on the machine that runs the folder? auto (default): this computer's "
                         "LAMMPS (lmp -h: the GPU package and a GPU; the MD benchmark's CPU/GPU check)")
    lr.add_argument("--coulomb-accuracy", type=float, metavar="A",
                    help="Coulomb PPPM relative accuracy (default 1e-6; the cutoff variants used 1e-5 before 2026-11-24)")
    lr.add_argument("--disp-grid", choices=["spacing", "accuracy"],
                    help="ewald's dispersion k-space: spacing (G from the cutoff and a mesh from the box; the "
                         "slab-safe default) or accuracy (LAMMPS picks both from --disp-accuracy)")
    lr.add_argument("--disp-gewald", type=float, metavar="G", help="ewald, spacing: dispersion G, 1/Å (default 2.77/rc)")
    lr.add_argument("--disp-spacing", type=float, metavar="H",
                    help="ewald, spacing: largest dispersion-mesh spacing, Å (default 0.52/G)")
    lr.add_argument("--disp-accuracy", type=float, nargs=2, metavar=("REAL", "KSPACE"),
                    help="ewald, accuracy: force/disp/real and force/disp/kspace, kcal/mol/Å (default 1e-5 2e-5; "
                         "implies --disp-grid accuracy)")
    lr.add_argument("--coulomb-mesh", choices=["spacing", "accuracy"],
                    help="cutoff (plain pppm): spacing (G from the Coulomb accuracy and one mesh spacing h <= 0.47/G "
                         "in every direction; the slab-safe default) or accuracy (LAMMPS picks the mesh: about 1.5x "
                         "coarser along a slab box's z; implies --long-range cutoff)")
    lr.add_argument("--dispersion", default=None,
                    help="the method and cutoff in one word, as before: ewald, cutoff12, cutoff16, cutoff18, ... "
                         "(= --long-range cutoff --cutoff 16)")
    en = ls.add_argument_group("MD engine (OPENMM-1)")
    en.add_argument("--engine", choices=["lammps", "openmm"], default=None,
                    help="lammps (the reference engine) or openmm (the same model and files on OpenMM: much faster on "
                         "GPUs at reduced arithmetic precision, single on Apple GPUs and mixed on most others; its σ "
                         "samples are evaluated in double precision where the GPU has FP64, and checked afterwards "
                         "against a double-precision rerun). Default: Settings > Engines > MD engine (lammps)")
    en.add_argument("--frame-every", type=int, metavar="STEPS",
                    help="openmm: steps between saved slab frames (slab.dcd) for the double-precision σ rerun "
                         "(default 1000; 0 = none)")
    en.add_argument("--frame-keep-every", type=int, metavar="N",
                    help="openmm: once md surface-tension's σ check has passed, keep every Nth saved frame and delete "
                         "the rest (default 10; 0 = keep all)")
    en.add_argument("--frames-in-settle", action="store_true", default=None,
                    help="openmm: save slab frames in the settle part too, to view the slab settle (by default they "
                         "start with the production: the σ rerun, its check and the frame analyses use only those)")
    en.add_argument("--kb-every", type=int, metavar="STEPS",
                    help="openmm: steps between on-the-fly Kirkwood-Buff σ samples at the run's precision (default "
                         "20; 0 = off)")
    en.add_argument("--kb-every-double", type=int, metavar="STEPS",
                    help="openmm: steps between σ samples evaluated in double precision (default 40: as precise per "
                         "ns as every 20 for C6F14, at half the double-precision evaluations)")
    en.add_argument("--sigma-precision", default=None, choices=["auto", "double", "run"],
                    help="openmm: where σ samples are evaluated: auto (default: a second double-precision context "
                         "where the GPU has FP64, else the run's precision), double (refused without FP64) or run")
    en.add_argument("--ta-every", type=_ta_every_arg, metavar="auto|STEPS",
                    help="openmm: steps between on-the-fly test-area samples, a second σ estimate. Default auto: "
                         "every 200 fs (200 steps at the 1 fs time step) where the run's GPU has FP64 and evaluates "
                         "the σ samples in double precision (--sigma-precision auto; about 36 ms a sample, +14 %% "
                         "wall time on a 10,000-atom slab), off on GPUs without FP64 (Apple) and on the CPU "
                         "platform; decided per slab segment where it runs and recorded in run.json. A number is "
                         "used as given on any platform; 0 = off")
    en.add_argument("--mts", type=_mts_arg, default=None, metavar="OUTER/INNER|off",
                    help="openmm: multiple time stepping in the slab, e.g. 2/1 at the 1 fs time step: the slow "
                         "forces every OUTER fs, the rest and the thermostat every INNER fs (the folder's time "
                         "step); off = every force every step. Default (MTS-2): 4/2 for a molecule without hydrogen "
                         "at a 2 fs time step, else off; this command's folders are at 1 fs, so off. What was "
                         "chosen and why is recorded in liquid_setup.json and run.json. See docs/ENGINES.md "
                         "(Multiple time stepping)")
    en.add_argument("--mts-split", choices=["nonbonded", "reciprocal"], default=None,
                    help="openmm --mts: the slow forces: nonbonded (default: direct and reciprocal space) or "
                         "reciprocal (only the PME meshes)")
    en.add_argument("--openmm-platform", default=None, metavar="P",
                    help="openmm: auto (default), OpenCL, CUDA, HIP or CPU")
    en.add_argument("--openmm-precision", default=None, metavar="P",
                    help="openmm: auto (mixed where the GPU has FP64, else single), single, mixed or double")
    ls.add_argument("--size", choices=["pilot", "full"], default="pilot",
                    help="pilot: 4 x 4 nm lateral, full: 5 x 5 nm; both a 10 nm liquid slab")
    ls.add_argument("--molecules", type=int, help="number of molecules (sets the slab thickness; the lateral size stays)")
    ls.add_argument("--lateral", type=float, help="lateral box edge, Å (overrides --size)")
    ls.add_argument("--thickness", type=float, help="liquid slab thickness at the packing density, Å")
    ls.add_argument("--vacuum", type=float, default=50.0, help="vacuum on each side of the slab, Å (default 50)")
    ls.add_argument("--temperature", type=float, default=298.15, help="K (default 298.15)")
    ls.add_argument("--density", type=float, help="g/cm³ to pack at (default: QuantaBench's estimate)")
    ls.add_argument("--packing", choices=["auto", "packmol", "lattice"], default="auto",
                    help="auto: Packmol if found, else a lattice and an NVT compression")
    sg = ls.add_argument_group("the start (SLAB-START-1): orientations, conformers, melt-and-cool")
    sg.add_argument("--orientation", choices=["random", "aligned"], default="random",
                    help="lattice start: random (default: each molecule turned by its own random rotation, in cells "
                         "that clear any turn) or aligned (every molecule on its principal axes, as before SLAB-START-1)")
    add_start_flags(sg)
    sg.add_argument("--conformer-window", type=float, default=3.0, metavar="KCAL",
                    help="with --conformers: kcal/mol above the lowest conformer the ensemble may take (default 3)")
    sg.add_argument("--conformers-from", metavar="RUN_FOLDER",
                    help="take the conformers and their energies from a QuantaBench run folder (its *_conformers.sdf "
                         "for this molecule, refined by that run's method) instead of this build's MMFF94s search")
    sg.add_argument("--anneal-temperature", type=float, metavar="K",
                    help="melt-and-cool: after the warm-up/compression, NVT at K, then a linear cool to the "
                         "temperature, then the bulk NPT (default: none). Stay well below the liquid's critical "
                         "temperature, about 0.8 Tc: 400 K for C8F18 (Tc 502 K) or C6F6 (517 K), 360 K for C6F14 "
                         "(448 K)")
    sg.add_argument("--anneal-ps", type=float, default=200.0, help="melt-and-cool: ps at the high temperature (200)")
    sg.add_argument("--cool-ps", type=float, default=200.0, help="melt-and-cool: ps of the linear cool (200)")
    gg = ls.add_argument_group("the blow-up guard (both engines; on by default): a run stops with QB_ERROR when a "
                               "thermo row or the bulk's end leaves these bands")
    gg.add_argument("--no-guard", action="store_true", help="turn the guard off")
    gg.add_argument("--guard-temperature", type=float, nargs=2, metavar=("LO", "HI"),
                    help="thermo rows: the temperature within LO-HI x the thermostat's (default 0.5 2)")
    gg.add_argument("--guard-energy", type=float, metavar="KT",
                    help="thermo rows: the potential energy within KT kT per atom of the row before (LAMMPS: checked "
                         "by the run supervisor from the log) (default 100)")
    gg.add_argument("--guard-bulk-temperature", type=float, nargs=2, metavar=("LO", "HI"),
                    help="the bulk's end: the temperature within LO-HI x T, or no slab (default 0.8 1.2)")
    gg.add_argument("--guard-bulk-density", type=float, nargs=2, metavar=("LO", "HI"),
                    help="the bulk's end: the density within LO-HI x the packing density, or no slab (default 0.75 "
                         "1.25)")
    gg.add_argument("--guard-bulk-plateau", type=float, metavar="TOL",
                    help="the bulk's end: the mean density of the NPT's last tenth within TOL (a fraction) of the "
                         "NPT's own plateau, or no slab; checked by the run supervisor (default 0.05)")
    ls.add_argument("--bulk-ns", type=float, default=1.0)
    ls.add_argument("--settle-ns", type=float, default=2.0)
    ls.add_argument("--production-ns", type=float, default=10.0)
    ls.add_argument("--seed", type=int, default=20261120)
    ls.add_argument("--sigma-ref", type=float, help="measured σ (mN/m) the report compares against")
    ls.add_argument("--density-ref", type=float, help="measured density (g/cm³) the report compares against")
    ls.add_argument("--ref-note", default="", help="where the reference values come from")
    add_refs_flag(ls)
    ls.add_argument("--force", action="store_true",
                    help="write the folder even when a pre-flight check finds an error (SIM-3: the errors are "
                         "printed and recorded in run.json as overridden)")
    ls.add_argument("--list-ff", action="store_true", help="list the force fields and whether they are installed")
    ls.add_argument("--run", action="store_true",
                    help="run both stages now with the LAMMPS Python module (blocks; for short checks)")
    ls.add_argument("--run-var", action="append", default=[], metavar="NAME=VALUE",
                    help="with --run: LAMMPS variables, e.g. --run-var bulk_ns=0.02 --run-var production_ns=0.05")
    ls.set_defaults(func=_liquid_slab)

    st = msub.add_parser("surface-tension", help="σ ± error, densities and checks of a liquid-slab folder")
    st.add_argument("dir")
    st.add_argument("--skip-ns", type=float, help="time skipped before averaging (default: the setup's settle time)")
    st.add_argument("--block-ns", type=float, default=1.0, help="block length for the error bar (default 1 ns)")
    st.add_argument("--json", action="store_true", help="print the full JSON report")
    st.add_argument("--rerun", choices=["auto", "lammps", "openmm", "openmm-reference", "none"], default="auto",
                    help="an OpenMM run: how its saved frames are evaluated in double precision first (auto: LAMMPS "
                         "where QuantaBench finds it, else OpenMM's CPU platform; none: use what is there)")
    st.add_argument("--threads", type=int, help="threads of that rerun (default 2)")
    st.add_argument("--kspace-accuracy", type=float, metavar="A",
                    help="Coulomb k-space accuracy of a LAMMPS rerun (default: the run's, at most 1e-6)")
    st.add_argument("--sigma-estimator", choices=["on-the-fly", "corrected", "rerun"], default="on-the-fly",
                    help="an OpenMM run: which σ leads the report: on-the-fly (default: the run's own samples as "
                         "measured; the frame check's offset is reported beside it), corrected (minus that offset, "
                         "the errors combined) or rerun (the saved frames' double-precision rerun, far fewer samples)")
    st.add_argument("--sigma-error", choices=["blocks", "half-blocks", "plateau"],
                    help="which error bar σ is reported with (all three are in surface_tension.json): blocks (of "
                         "--block-ns, 1 ns), half-blocks (blocks half as long, 0.5 ns) or plateau (the Flyvbjerg-"
                         "Petersen blocking curve's plateau). Default: the setting engines.md_sigma_error (settings "
                         "--md-sigma-error), blocks unless changed")
    st.add_argument("--no-isotropy", action="store_true",
                    help="skip the molecules' order per production block (SLAB-START-1; it reads the saved frames)")
    st.add_argument("--keep-frames", action="store_true",
                    help="an OpenMM run: keep all its saved frames (by default, once the slab part has finished and "
                         "the on-the-fly σ has passed its check against the rerun, every frame_keep_every-th frame, "
                         "10, is kept and the rest deleted)")
    st.set_defaults(func=_surface_tension)

    es = msub.add_parser("estimate", help="run time of an MD job on each machine, from its MD benchmark "
                                          "(quantabench-cli machines --bench md)")
    es.add_argument("dir", nargs="?", help="a liquid-slab folder (its atoms, bulk + slab ns and dispersion)")
    es.add_argument("--atoms", type=int, help="atoms of the job")
    es.add_argument("--ns", type=float, help="simulated time, ns")
    es.add_argument("--dispersion", help="ewald, cutoff12, cutoff16, ... (default: any measured variant)")
    es.add_argument("--geometry", choices=["slab", "bulk"], default="slab",
                    help="the job's: slab (a liquid-slab run, the default) uses the slab benchmark, bulk the bulk "
                         "box's; a machine without that one falls back to the other, noted")
    es.add_argument("--machine", help="only this machine (default: every machine in the registry)")
    es.add_argument("--all-variants", action="store_true", help="every measured variant, not only the fastest")
    es.add_argument("--include-unverified", action="store_true",
                    help="also variants whose CPU/GPU pressure check failed")
    es.add_argument("--json", action="store_true")
    es.set_defaults(func=_estimate)

    # SIM-1: MD runs as jobs (md.supervisor)
    for name, resume, text in (("run", False, "run an MD folder as a job: its parts one segment at a time, with "
                                               "progress.json, pause and resume"),
                               ("resume", True, "continue a paused, stopped or failed MD run from its newest "
                                                "checkpoint")):
        rp = msub.add_parser(name, help=text)
        rp.add_argument("dir", help="a folder written by md liquid-slab or md smd (or the Surface builder)")
        rp.add_argument("--variant", default="auto",
                        help="auto (default: the GPU where LAMMPS has one and the folder's dispersion has GPU "
                             "styles), cpu, gpu, kokkos, or a full name such as gpu-cutoff16. An OpenMM run: auto, "
                             "gpu, cpu, or a platform with an optional precision (opencl, opencl-mixed, cuda-single)")
        rp.add_argument("--engine", choices=["lammps", "openmm"],
                        help="run a liquid-slab folder that has not started on this engine (its run.json is "
                             "rewritten; default: the folder's)")
        rp.add_argument("--threads", type=int, help="CPU (OpenMP) threads; with a GPU, those of PPPM and the bonded "
                                                     "terms (default: this machine's thread budget)")
        rp.add_argument("--priority", choices=["normal", "low", "background"],
                        help="run priority of LAMMPS (default: the settings')")
        rp.add_argument("--lammps", help="the LAMMPS executable (default: the one QuantaBench finds: settings, PATH)")
        rp.add_argument("--detach", action="store_true",
                        help="start the supervisor in the background and return (follow it with md status)")
        rp.add_argument("--force", action="store_true", help="take over a lock left by another machine")
        rp.add_argument("--ignore-preflight", action="store_true",
                        help="start even when a pre-flight check finds an error (SIM-3; md check DIR lists them; the "
                             "errors are recorded in run.json as overridden)")
        if resume:
            rp.add_argument("--after-blowup", action="store_true",
                            help="continue a run that blew up anyway, from its newest checkpoint (which can already "
                                 "hold the blow-up); without it md resume refuses such a run: start it over from a "
                                 "new folder instead")
        rp.set_defaults(func=_md_run, resume=resume)
    ck = msub.add_parser("check", help="the pre-flight checks of an MD folder (SIM-3): errors, warnings, notes")
    ck.add_argument("dir")
    ck.add_argument("--all", action="store_true", help="also list the checks that passed")
    ck.add_argument("--json", action="store_true")
    ck.add_argument("--no-after", action="store_true",
                    help="only the setup checks, not those of the outputs (bulk density, LAMMPS' meshes, σ analysis)")
    ck.add_argument("--lammps", metavar="EXE",
                    help="also review this LAMMPS build's packages against the inputs' styles (the supervisor does "
                         "this with the LAMMPS it finds)")
    ck.set_defaults(func=_md_check)
    sp = msub.add_parser("status", help="where an MD run is: state, ns, ns/day, ETA, segments, alerts")
    sp.add_argument("dir")
    sp.add_argument("--json", action="store_true")
    sp.set_defaults(func=_md_status)
    pp = msub.add_parser("pause", help="pause an MD run at its next pause point (a checkpoint is written there)")
    pp.add_argument("dir")
    pp.add_argument("--now", action="store_true",
                    help="stop LAMMPS if the run has not paused within 30 s (the next segment then starts from the "
                         "last restart file)")
    pp.set_defaults(func=_md_pause)
    # SIM-2: setup templates (md.templates)
    tp = msub.add_parser("templates", help="the MD setup templates (SIM-2): default geometries and common setups, "
                                           "with what each measures and where its values come from")
    tp.add_argument("name", nargs="?", help="one template's full description (default: the list)")
    tp.add_argument("--json", action="store_true")
    tp.set_defaults(func=_md_templates)
    su = msub.add_parser("setup", help="write an MD folder from a setup template (SIM-2): the folder md liquid-slab "
                                       "writes, with the template's values (md templates lists them)")
    su.add_argument("--template", default="liquid-slab", help="the template (default liquid-slab: md liquid-slab's "
                                                               "own defaults)")
    su.add_argument("--smiles", required=True, help="the molecule (neutral; one fragment)")
    su.add_argument("--name", default="", help="a short name for files and reports")
    su.add_argument("-o", "--out", help="the folder to write (default: a new md-<name>-<date> in the output folder)")
    su.add_argument("--lateral", type=float, help="lateral box edge, Å (default: the template's, 40)")
    su.add_argument("--molecules", type=int, help="number of molecules (sets the slab thickness)")
    su.add_argument("--thickness", type=float, help="liquid slab thickness at the packing density, Å")
    su.add_argument("--temperature", type=float, help="K (default 298.15)")
    su.add_argument("--production-ns", type=float, help="ns of production (default: the template's)")
    su.add_argument("--engine", choices=["lammps", "openmm"], help="override the template's engine")
    su.add_argument("--gpu", default=None, metavar="auto|yes|no",
                    help="can the engine use a GPU on the machine that runs the folder (default: the template's)")
    su.add_argument("--seed", type=int, help="random seed (default 20261120)")
    add_refs_flag(su)
    add_start_flags(su)
    su.add_argument("--ether-torsions", default=None, choices=["black2017", "refit2026"], help="the torsions beside a perfluoroether O (as md liquid-slab)")
    su.add_argument("--mts", type=_mts_arg, default=None, metavar="OUTER/INNER|off",
                    help="openmm: multiple time stepping in the slab, INNER the template's time step (e.g. 4/2 with "
                         "liquid-slab-2fs), or off. Default (MTS-2): 4/2 for a liquid slab of a molecule without "
                         "hydrogen at 2 fs (the liquid-slab-2fs template), else off")
    su.add_argument("--mts-split", choices=["nonbonded", "reciprocal"], default=None,
                    help="--mts: the slow forces (default nonbonded)")
    su.add_argument("--check", action="store_true",
                    help="type the molecule and run the pre-flight checks only; write nothing")
    su.add_argument("--force", action="store_true",
                    help="write the folder even when a pre-flight check finds an error (recorded as overridden)")
    su.set_defaults(func=_md_setup)
    from . import cli_md_queue, cli_md_repeats  # md queue (RUN-QUEUE-1), md compare (MD-REPEATS-1)

    cli_md_repeats.register(msub)
    cli_md_queue.register(msub)


def add_refs_flag(p) -> None:
    p.add_argument("--refs", choices=["measured"], default=None,
                   help="look up the measured values the report compares with (quantabench-cli measured's sources: journal articles in "
                        "NIST's ThermoML Archive, else handbooks); a value given by hand stays")


def fill_refs(args, kind: str) -> None:
    """--refs measured of the commands with their own flags: fills ``args.sigma_ref`` and the like, and says what was found."""
    if getattr(args, "refs", None) != "measured":
        return
    from dataclasses import replace

    from .chem.measured import MD_REFERENCES
    from .md import simulate as SIM

    fields = MD_REFERENCES[kind]
    ch = SIM.with_references(replace(SIM.SlabChoices(smiles=args.smiles, kind=kind, temperature=args.temperature, refs="measured",
                                                     ref_note=args.ref_note), **{f: getattr(args, f) for f in fields}))
    for f in fields:
        setattr(args, f, getattr(ch, f))
    args.ref_note = ch.ref_note
    print(f"Measured values to compare with: {ch.ref_note}")


def _md_templates(args) -> int:
    from .md import templates as T

    if args.name:
        try:
            t = T.get(args.name)
        except KeyError as exc:
            print(exc.args[0], file=sys.stderr)
            return 2
        print(json.dumps(t.to_dict(), indent=1) if args.json else T.describe(t))
        return 0
    if args.json:
        print(json.dumps([t.to_dict() for t in T.TEMPLATES], indent=1))
        return 0
    for t in T.TEMPLATES:
        mark = "" if t.ready or "(planned)" in t.title else "  (planned)"
        print(f"{t.key:24s} {t.title}{mark}")
        print(f"{'':24s} {t.summary}")
    print("quantabench-cli md templates NAME: what a template sets and why; md setup --template NAME --smiles ... "
          "writes its folder")
    return 0


def _md_setup(args) -> int:
    from dataclasses import replace

    from .md import preflight as PF
    from .md import simulate as SIM
    from .md import templates as T

    try:
        t = T.get(args.template)
    except KeyError as exc:
        print(exc.args[0], file=sys.stderr)
        return 2
    if t.kind == "surface":
        print(f"{t.title}: set it up with the Surface builder (Simulate) or quantabench-cli md smd", file=sys.stderr)
        return 2
    ok, why = T.applies(t, args.smiles)
    if not ok:
        print(f"Refused: {why}", file=sys.stderr)
        return 2
    ch = T.apply(t, SIM.SlabChoices(smiles=args.smiles, name=args.name))
    over = {k: v for k, v in (("lateral", args.lateral), ("molecules", args.molecules), ("thickness", args.thickness),
                              ("temperature", args.temperature), ("production_ns", args.production_ns),
                              ("engine", args.engine), ("gpu", args.gpu), ("seed", args.seed),
                              ("ether_torsions", args.ether_torsions)) if v is not None}
    ch = replace(ch, **over, **_mts_kwargs(args, ch.timestep), **start_choice(args), refs=args.refs or "")
    out = args.out
    if not out:
        from . import settings as settings_mod

        out = SIM.default_folder(settings_mod.load().output_dir, ch)
    try:
        typed = SIM.type_choices(ch)
        rv = SIM.review(ch, typed, folder=Path(out).expanduser().parent)
    except (ValueError, RuntimeError, ImportError) as exc:
        print(f"Refused: {exc}", file=sys.stderr)
        return 2
    print(f"Template: {t.title} [{t.key}]")
    for line in rv.lines():
        print(f"  {line}")
    for line in PF.format_findings(rv.findings, indent="    "):
        print(f"  {line}")
    for line in rv.estimate:
        print(f"  run time: {line}")
    if args.check:
        return 1 if rv.errors else 0
    try:
        s = SIM.write(ch, out, typed, force=args.force)
    except (ValueError, RuntimeError) as exc:
        print(f"Refused: {exc}", file=sys.stderr)
        return 2
    print(f"Wrote {', '.join(p.name for p in s.files)} to {s.out_dir}")
    print(f"  Run: quantabench-cli md run {s.out_dir} [--detach]   (or Simulate > Run MD folder...)")
    then = {"bulk-liquid": "bulk-properties", "liquid-transport": "transport-properties",
            "water-slab": "water-slab-properties", "water-liquid": "water-slab-properties",
            "solvation": "solvation-energy", "water-surface": "surface-energy"}.get(ch.kind, "surface-tension")
    print(f"  Then: quantabench-cli md {then} {s.out_dir}")
    return 0


def _md_run(args) -> int:
    from .md import sim
    from .md import supervisor as SV

    folder = Path(args.dir).expanduser()
    if not sim.is_run_folder(folder):
        print(f"{folder}: not an MD run folder (md liquid-slab or md smd writes one)", file=sys.stderr)
        return 2
    variant = None if (args.variant or "auto") == "auto" else args.variant
    if getattr(args, "engine", None):
        from .md import liquid as L

        if not (folder / "liquid_setup.json").is_file():
            print(f"{folder}: --engine is for liquid-slab folders", file=sys.stderr)
            return 2
        try:
            run = L.set_engine(folder, args.engine)
        except (sim.RunError, ValueError) as exc:
            print(exc, file=sys.stderr)
            return 2
        print(f"Engine: {run.engine}" + (f" ({L.ENGINE_NOTE})" if run.engine == "openmm" else ""))
    if args.detach:
        holder = SV.lock_holder(folder)
        if holder is not None:
            print(f"{folder}: already running (pid {holder.get('pid')} on {holder.get('machine')})", file=sys.stderr)
            return 1
        proc = SV.start_detached(folder, resume=args.resume, variant=variant, threads=args.threads,
                                 lammps=args.lammps, priority=args.priority,
                                 ignore_preflight=getattr(args, "ignore_preflight", False),
                                 after_blowup=getattr(args, "after_blowup", False))
        if not SV.wait_started(folder, proc):
            print(f"The supervisor did not start (exit {proc.poll()}); see {folder / sim.SUPERVISOR_LOG}",
                  file=sys.stderr)
            return 1
        print(f"Started the supervisor (pid {proc.pid}); follow it with: quantabench-cli md status {folder}")
        return 0
    SV.install_signal_handlers()
    import os

    echo = None if os.environ.get(SV.DETACHED_ENV) else print
    try:
        run = SV.Supervisor(folder, variant=variant, threads=args.threads, lammps=args.lammps,
                            priority=args.priority, resume=args.resume, force=args.force, echo=echo,
                            ignore_preflight=getattr(args, "ignore_preflight", False),
                            after_blowup=getattr(args, "after_blowup", False)).run()
    except sim.RunError as exc:
        print(exc, file=sys.stderr)
        return 2
    except KeyboardInterrupt:
        print("Stopped; continue with: quantabench-cli md resume " + str(folder), file=sys.stderr)
        return 130
    return {"done": 0, "paused": 0, "stopped": 3}.get(run.state, 1)


def _md_check(args) -> int:
    """md check DIR: every pre-flight check of the folder (SIM-3). Exit 1 with an error, 2 when it is no MD folder."""
    from .md import preflight as PF
    from .md import sim

    folder = Path(args.dir).expanduser()
    if not sim.is_run_folder(folder):
        print(f"{folder}: not an MD run folder (md liquid-slab or md smd writes one)", file=sys.stderr)
        return 2
    info = None
    if args.lammps:
        from .md import supervisor as SV

        info, why = SV.find_engine(args.lammps)
        if info is None:
            print(f"--lammps: {why}", file=sys.stderr)
    try:
        findings = PF.check_folder(folder, engine_info=info, after=not args.no_after)
    except sim.RunError as exc:
        print(exc, file=sys.stderr)
        return 2
    if args.json:
        print(PF.findings_json(findings))
    else:
        print(f"{folder}:")
        for line in PF.format_findings(findings, passed=args.all):
            print(line)
        if PF.errors(findings):
            print("  An error stops md run (--ignore-preflight runs it anyway) and the GUI's Run MD folder...")
    return 1 if PF.errors(findings) else 0


def _md_status(args) -> int:
    from .md import supervisor as SV

    st = SV.read_status(Path(args.dir).expanduser())
    if args.json:
        print(json.dumps(st, indent=1, default=str))
    else:
        print(SV.format_status(st))
    return 2 if st.get("state") == "unknown" else 0


def _md_pause(args) -> int:
    from .md import sim
    from .md import supervisor as SV

    try:
        print(SV.request_pause(Path(args.dir).expanduser(), now=args.now))
    except sim.RunError as exc:
        print(exc, file=sys.stderr)
        return 1
    return 0


def _read_overrides(path) -> dict | None:
    """The ``--overrides`` file (``TypedMolecule.apply_overrides``); None without one."""
    if not path:
        return None
    data = json.loads(Path(path).expanduser().read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        raise ValueError("not a JSON object {\"source\": .., \"lj\": .., \"charges\": .., \"dihedrals\": ..}")
    return data


def _liquid_slab(args) -> int:
    from .md import forcefield as F
    from .md import liquid as L

    if args.list_ff:
        F.describe_backends()
        return 0
    if not args.smiles or not args.out:
        print("--smiles and -o/--out are required (or --list-ff)", file=sys.stderr)
        return 2
    try:
        explicit = _long_range_choice(args)
    except ValueError as exc:
        print(exc, file=sys.stderr)
        return 2
    try:
        overrides = _read_overrides(args.overrides)
    except (OSError, ValueError) as exc:
        print(f"--overrides {args.overrides}: {exc}", file=sys.stderr)
        return 2
    try:
        mol = F.prepare_molecule(args.smiles, seed=args.seed)
        rho, how = F.estimate_density(mol)
        tm = F.type_molecule(args.smiles, args.name, args.ff, mol=mol, offxml=args.offxml or F.DEFAULT_OPENFF,
                             overrides=overrides, fccf_torsion=getattr(args, "fccf_torsion", "gromacs"),
                             ether_torsions=getattr(args, "ether_torsions", None),
                             charges=getattr(args, "ff_charges", "auto"),
                             ligpargen_charges=getattr(args, "ligpargen_charges", "raw"))
    except F.ForceFieldError as exc:
        print(f"Refused: {exc}", file=sys.stderr)
        return 2
    if tm.ff_choice.get("automatic"):         # FF-1b: say it before anything else, on stdout and stderr
        c = tm.ff_choice
        msg = (f"NOTE: force field {c['used']}, not the default {c['default']}: {c['reason']} {c['strict']}. "
               "The choice is recorded in run.json, liquid_setup.json and README.txt.")
        print(msg)
        print(msg, file=sys.stderr)
    if F.stereo_text(tm.stereo):              # STEREO-1: said before anything is built, on stdout and stderr
        msg = ("WARNING: " + F.stereo_text(tm.stereo) + ". Recorded in liquid_setup.json (start.stereo) and "
               "README.txt.")
        print(msg)
        print(msg, file=sys.stderr)
    fill_refs(args, "liquid-slab")
    cfg = L.LiquidSlabConfig(temperature=args.temperature, size=args.size,
                             lateral=args.lateral, slab_thickness=args.thickness, n_molecules=args.molecules,
                             vacuum=args.vacuum, density=args.density, packing=args.packing, bulk_ns=args.bulk_ns,
                             settle_ns=args.settle_ns, production_ns=args.production_ns, seed=args.seed,
                             reference_sigma=args.sigma_ref, reference_density=args.density_ref,
                             reference_note=args.ref_note, **_start_kwargs(args), **_engine_kwargs(args))
    try:
        cfg, record = _apply_long_range(cfg, explicit, args, tm, args.density or rho)
    except ValueError as exc:
        print(f"Refused: {exc}", file=sys.stderr)
        return 2
    try:
        s = L.write_liquid_slab(tm, args.out, cfg, density_estimate=rho, density_source=how, long_range=record,
                                force=getattr(args, "force", False))
    except (ValueError, RuntimeError) as exc:
        print(f"Refused: {exc}", file=sys.stderr)
        return 2
    except ImportError as exc:                 # --conformers without RDKit's conformer search
        print(f"Refused: {exc}", file=sys.stderr)
        return 2
    print(f"Wrote {', '.join(p.name for p in s.files)} to {s.out_dir}")
    print(f"  {tm.label}")
    for line in F.choice_lines(tm)[1 if tm.ff_choice.get("automatic") else 0:]:   # the switch: printed above
        print(f"  {line}")
    print(f"  {s.n_molecules} molecules ({s.n_atoms} atoms), packed by {s.packing} at {s.density_estimate:.3f} g/cm3 "
          f"({s.density_source}); box at that density {' x '.join(f'{v:.1f}' for v in s.target_box)} A")
    print(f"  dispersion {s.config.dispersion}, cutoff {s.config.cutoff:g} A, vacuum {s.config.vacuum:g} A per side, "
          f"bulk {s.config.bulk_ns:g} ns, slab {s.config.settle_ns:g} + {s.config.production_ns:g} ns")
    if s.config.engine == "openmm":
        print(f"  multiple time stepping: {s.config.mts_text()}")
    for line in _start_lines(s):
        print(f"  {line}")
    _print_long_range(s.config, record)
    for n in tm.notes + s.notes:
        if not n.startswith("force field: "):          # the automatic choice: the NOTE above
            print(f"  note: {n}")
    from .md import preflight as PF

    for line in PF.format_findings(s.findings, indent="    ", skip=("kspace",)):  # SIM-3 (k-space: printed above)
        print(f"  {line}")
    _runtime_estimate(s)
    if s.config.engine == "openmm":
        print(f"  Engine: OpenMM. {L.ENGINE_NOTE}")
        print(f"  Test-area samples (test_area.txt): {s.config.ta_text()}")
        print(f"  Run: quantabench-cli md run {s.out_dir} [--detach]   (needs the OpenMM environment, envs/openmm.yml)")
    else:
        print(f"  Run: cd {s.out_dir} && lmp -in in.bulk && lmp -in in.slab   (OpenMP, MPI and GPU commands: README.txt)")
    print(f"  Then: quantabench-cli md surface-tension {s.out_dir}")
    if args.run and s.config.engine == "openmm":
        print("--run is for LAMMPS (its Python module); an OpenMM folder runs with: quantabench-cli md run "
              f"{s.out_dir}", file=sys.stderr)
        return 1
    if args.run:
        from . import resources

        if not resources.has_package("lammps"):
            print("--run needs the LAMMPS Python module: pip install 'quantabench[md]'", file=sys.stderr)
            return 1
        variables = {}
        for item in args.run_var:
            k, sep, v = item.partition("=")
            if not sep:
                print(f"--run-var wants NAME=VALUE (got {item!r})", file=sys.stderr)
                return 2
            variables[k.strip()] = v.strip()
        print("Running LAMMPS (bulk, then slab; this blocks until both are done)...")
        L.run_liquid_slab(s.out_dir, variables=variables)
        return _surface_tension(_Args(dir=str(s.out_dir), skip_ns=None, block_ns=1.0, json=False))
    return 0


def default_engine(with_reason: bool = False):
    """This computer's MD engine (Settings > Engines > MD engine; ``Settings.md_engine_for``): "lammps" or "openmm".
    "auto" (the default) is OpenMM where OpenMM sees a usable GPU platform here (CUDA, HIP or OpenCL), else LAMMPS
    (Brandon, 2026-11-24). ``with_reason``: (engine, why)."""
    try:
        from . import settings as settings_mod

        value, where = settings_mod.load().md_engine_for(scope=True)
    except Exception:  # noqa: BLE001 - no settings: automatic
        value, where = "auto", "default"
    if value in ("lammps", "openmm"):
        out = (value, f"set for {where}")
    else:
        from .md import openmm_engine as OE

        gpu = OE.usable_gpu(OE.probe_platforms())
        out = ("openmm", f"automatic: OpenMM has a usable GPU here ({gpu})") if gpu else \
            ("lammps", "automatic: OpenMM has no usable GPU here")
    return out if with_reason else out[0]


CONFORMERS_HELP = ("the conformers the molecules start in: auto (default, CONF-START-1: up to 8 distinct low-energy "
                   "conformers when the molecule has a backbone torsion, one otherwise), or N: up to N, 1 = the "
                   "lowest MMFF94s conformer in every molecule (the default before 2026-12-24). Several are "
                   "Boltzmann-weighted by their MMFF94s energies at the temperature and assigned at random: a hedge "
                   "against a start from one conformer, not the liquid's own populations")
STEREO_HELP = ("a stereocentre or a ring's cis/trans that the SMILES leaves open: warn (default: build the isomer "
               "QuantaBench picks, the same for every seed, and say which) or error (stop)")


def _conformers_arg(text: str):
    """``--conformers``: "auto" or a whole number of 1 or more."""
    import argparse

    t = str(text).strip().lower()
    if t == "auto":
        return "auto"
    try:
        n = int(t)
    except ValueError:
        n = 0
    if n < 1:
        raise argparse.ArgumentTypeError(f"{text!r}: auto, or 1 or more")
    return n


def add_start_flags(p) -> None:
    """``--conformers`` and ``--stereo`` of every command that packs a liquid (CONF-START-1, STEREO-1)."""
    p.add_argument("--conformers", type=_conformers_arg, default=None, metavar="auto|N", help=CONFORMERS_HELP)
    p.add_argument("--stereo", choices=["warn", "error"], default=None, help=STEREO_HELP)


def start_choice(args) -> dict:
    """``--conformers`` and ``--stereo`` as config fields (only what was given)."""
    return {k: getattr(args, k) for k in ("conformers", "stereo") if getattr(args, k, None) is not None}


def _start_kwargs(args) -> dict:
    """The LiquidSlabConfig fields of the start (SLAB-START-1)."""
    out: dict = {}
    for key in ("orientation", "conformers", "stereo", "conformer_window", "anneal_temperature", "anneal_ps", "cool_ps"):
        v = getattr(args, key, None)
        if v is not None:
            out[key] = v
    if getattr(args, "conformers_from", None):
        out["conformers_from"] = str(Path(args.conformers_from).expanduser())
    if getattr(args, "no_guard", False):
        out["guard"] = False
    for opt, key in (("guard_temperature", "guard_t_band"), ("guard_bulk_temperature", "guard_bulk_t_band"),
                     ("guard_bulk_density", "guard_bulk_rho_band")):
        v = getattr(args, opt, None)
        if v:
            out[key] = (float(v[0]), float(v[1]))
    if getattr(args, "guard_energy", None) is not None:
        out["guard_pe_kt"] = float(args.guard_energy)
    if getattr(args, "guard_bulk_plateau", None) is not None:
        out["guard_bulk_plateau"] = float(args.guard_bulk_plateau)
    return out


def _start_lines(s) -> list[str]:
    """What the start is (SLAB-START-1), for the build's printout."""
    st = s.start or {}
    cfg = s.config
    iso = st.get("isotropy") or {}
    b = iso.get("baseline") or {}
    where = (f"lattice, {st.get('orientation')} orientations" if s.packing == "lattice" else "Packmol")
    out = [f"start: {where}" + (f"; order S = {iso['S']:.3f} (isotropic {b.get('mean', 0):.3f}, 99th percentile "
                                f"{b.get('p99', 0):.3f} for {iso['n']} molecules)" if iso else "")]
    conf = st.get("conformers") or {}
    why = f"; {conf['why']}" if conf.get("requested") == "auto" and conf.get("why") else ""
    if int(conf.get("n") or 1) > 1 or conf.get("source"):
        out.append(f"conformers: {conf['n']} ({conf.get('method', '')}), molecules "
                   + " / ".join(str(m) for m in conf.get("molecules") or [])
                   + " at +" + " / ".join(f"{e:.2f}" for e in conf.get("energies_kcal") or []) + " kcal/mol" + why)
    elif why:
        out.append("conformers: one in every molecule" + why)
    if cfg.anneal:
        out.append(f"melt-and-cool: {cfg.anneal_ps:g} ps NVT at {float(cfg.anneal_temperature):g} K, then a "
                   f"{cfg.cool_ps:g} ps linear cool to {cfg.temperature:g} K, before the bulk NPT")
    out.append(f"blow-up guard: {cfg.guard_text()}")
    return out


def _ta_every_arg(text: str):
    """``--ta-every``: "auto" (the default, TA-DEFAULT) or a number of steps, 0 or more (0 = off)."""
    import argparse

    t = str(text).strip().lower()
    if t == "auto":
        return "auto"
    try:
        n = int(t)
    except ValueError:
        raise argparse.ArgumentTypeError(f"{text!r}: auto, 0 (off) or a number of steps") from None
    if n < 0:
        raise argparse.ArgumentTypeError(f"{text!r}: auto, 0 (off) or a number of steps")
    return n


MTS_OFF = "off"


def _mts_arg(text: str):
    """``--mts``: "OUTER/INNER" in fs (e.g. 2/1) as (outer, inner), or "off" (also none, no, 0, 1) as "off"."""
    import argparse

    t = str(text).strip().lower()
    if t in ("off", "none", "no", "0", "1"):
        return MTS_OFF
    try:
        outer, inner = (float(x) for x in t.split("/"))
    except ValueError:
        raise argparse.ArgumentTypeError(f"{text!r}: OUTER/INNER in fs (e.g. 2/1) or off") from None
    k = outer / inner if inner > 0 else 0.0
    if inner <= 0 or k < 1 or abs(k - round(k)) > 1e-9:
        raise argparse.ArgumentTypeError(f"{text!r}: OUTER must be a whole multiple of INNER (e.g. 2/1, 4/2)")
    return outer, inner


def _mts_kwargs(args, timestep: float = 1.0) -> dict:
    """``--mts`` and ``--mts-split`` as LiquidSlabConfig (or SlabChoices) fields. ``--mts OUTER/INNER`` (MTS-1): INNER
    must be the folder's time step, and the slow forces go every OUTER / INNER steps. ``--mts off``: every force every
    step. Either one is a set choice (``mts_source`` "set"), which the default (MTS-2, ``md.liquid.default_mts``)
    leaves alone; without ``--mts`` nothing is returned and the writer decides."""
    mts, split = getattr(args, "mts", None), getattr(args, "mts_split", None)
    out: dict = {}
    if mts == MTS_OFF:
        if split:
            raise SystemExit("--mts-split needs --mts OUTER/INNER, not --mts off")
        return {"mts_every": 1, "mts_source": "set", "mts_why": "--mts off"}
    if mts:
        outer, inner = mts
        if abs(inner - float(timestep)) > 1e-9:
            raise SystemExit(f"--mts {outer:g}/{inner:g}: INNER must be the time step, {float(timestep):g} fs "
                             f"(e.g. --mts {2 * float(timestep):g}/{float(timestep):g})")
        out["mts_every"] = int(round(outer / inner))
        out["mts_source"], out["mts_why"] = "set", f"--mts {outer:g}/{inner:g}"
    if split:
        if not mts:
            raise SystemExit("--mts-split needs --mts OUTER/INNER")
        out["mts_split"] = split
    return out


def _engine_kwargs(args) -> dict:
    out: dict = {"engine": getattr(args, "engine", None) or default_engine()}
    out.update(_mts_kwargs(args, getattr(args, "timestep", None) or 1.0))
    for key in ("frame_every", "frame_keep_every", "kb_every", "kb_every_double"):
        v = getattr(args, key, None)
        if v is not None:
            if v < 0:
                raise SystemExit(f"--{key.replace('_', '-')} must be 0 or more")
            out[key] = v
    if getattr(args, "frames_in_settle", None):  # OPENMM-2: off by default
        out["frames_in_settle"] = True
    ta = getattr(args, "ta_every", None)
    if ta is not None:                         # "auto" is the config's default (None); a number is used as given
        out["ta_every"] = None if ta == "auto" else int(ta)
    for key in ("openmm_platform", "openmm_precision", "sigma_precision"):
        v = getattr(args, key, None)
        if v:
            out[key] = v
    return out


def _long_range_choice(args) -> dict:
    """The long-range settings the user chose explicitly (only those): method, cutoff, accuracies."""
    from .md import long_range as LR

    out: dict = {}
    if args.dispersion:
        d = args.dispersion.strip().lower()
        method = LR.method_of(d)
        if method == "cutoff":
            rc = d[len("cutoff"):]
            try:
                out["cutoff"] = LR.check_cutoff(float(rc))
            except ValueError:
                raise ValueError(f"--dispersion {args.dispersion!r}: ewald, or cutoff12 / cutoff16 / cutoff18 "
                                 "(any cutoffN, 8-30 Å)") from None
        elif d != "ewald":
            raise ValueError(f"--dispersion {args.dispersion!r}: ewald, or cutoff12 / cutoff16 / cutoff18")
        out["method"] = method
    if args.long_range and args.long_range.strip().lower() != "auto":
        m = LR.normalize_method(args.long_range)
        if "method" in out and out["method"] != m:
            raise ValueError(f"--dispersion {args.dispersion} and --long-range {args.long_range} disagree")
        out["method"] = m
    if args.cutoff is not None:
        rc = LR.check_cutoff(args.cutoff)
        if "cutoff" in out and abs(out["cutoff"] - rc) > 1e-9:
            raise ValueError(f"--dispersion {args.dispersion} and --cutoff {args.cutoff:g} disagree")
        out["cutoff"] = rc
    if args.coulomb_accuracy is not None:
        if not 0 < args.coulomb_accuracy < 1:
            raise ValueError("--coulomb-accuracy: a relative accuracy between 0 and 1, e.g. 1e-6")
        out["kspace_accuracy"] = args.coulomb_accuracy
    if args.disp_accuracy:
        out["disp_grid"] = "accuracy"
        out["disp_real_accuracy"], out["disp_kspace_accuracy"] = (float(x) for x in args.disp_accuracy)
    if args.disp_grid:
        if args.disp_accuracy and args.disp_grid != "accuracy":
            raise ValueError("--disp-accuracy goes with --disp-grid accuracy")
        out["disp_grid"] = args.disp_grid
    for k in ("disp_gewald", "disp_spacing"):
        v = getattr(args, k)
        if v is not None:
            if v <= 0:
                raise ValueError(f"--{k.replace('_', '-')} must be positive")
            out[k] = v
    if any(k.startswith("disp_") for k in out):
        out.setdefault("method", "ewald")           # the --disp-* options choose full long-range dispersion
    if getattr(args, "coulomb_mesh", None):
        out["coul_grid"] = args.coulomb_mesh
        out.setdefault("method", "cutoff")          # the Coulomb mesh rule is plain pppm's (the cutoff runs)
        if out["method"] != "cutoff":
            raise ValueError("--coulomb-mesh is for --long-range cutoff (plain pppm); pppm/disp picks an isotropic "
                             "Coulomb mesh itself")
    if out.get("disp_grid") == "accuracy" and ("disp_gewald" in out or "disp_spacing" in out):
        raise ValueError("--disp-gewald and --disp-spacing go with --disp-grid spacing")
    if out.get("method") == "cutoff" and any(k.startswith("disp_") for k in out):
        raise ValueError("the --disp-* options are for --long-range ewald (pppm/disp)")
    return out


def _apply_long_range(cfg, explicit: dict, args, tm, density: float):
    """(config with the long-range settings, the record for README/JSON): the recommendation for this setup, and the
    user's explicit choices on top of it (``md.simulate.apply_long_range``, which the Simulate panel calls too)."""
    from .md import simulate as SIM

    return SIM.apply_long_range(cfg, explicit, tm, density, gpu=args.gpu, purpose=args.purpose)


def _print_long_range(cfg, record: dict) -> None:
    from .md import long_range as LR

    rec = record["recommendation"]
    if record["machine"].get("note"):
        print(f"  machine: {record['machine']['note']}")
    print(f"  {rec['summary']}")
    chosen = LR.settings_of(cfg)
    text = LR.describe(chosen, rec["inputs"].get("box"))
    if record["chosen_by"] == "recommendation":
        print(f"  Using it: {text} (choose with --long-range, --cutoff, --coulomb-accuracy, --disp-*)")
    elif record["differences"]:
        print(f"  Your choice: {text}")
        print(f"  It differs from the recommendation in: {'; '.join(record['differences'])}")
    else:
        print(f"  Your choice is the recommendation: {text}")
    for w in record["warnings"]:
        print(f"  warning: {w}")
    for n in record.get("notes", []):
        print(f"  note: {n}")


class _Args:
    def __init__(self, **kw):
        self.__dict__.update(kw)


def _runtime_estimate(s) -> None:
    """Print, and add to README.txt, how long bulk + slab take on each machine with an MD benchmark (MD-BENCH-1)."""
    from .md import bench

    ns = s.config.bulk_ns + s.config.anneal_ns + s.config.settle_ns + s.config.production_ns
    lx, ly, lz = s.target_box
    try:
        lines = bench.estimate_lines(s.n_atoms, ns, s.config.dispersion, geometry="slab",
                                     box=(lx, ly, lz + 2.0 * float(s.config.vacuum)))
    except Exception as exc:  # noqa: BLE001 - an estimate never stops a setup
        lines = []
        print(f"  Run time: no estimate ({type(exc).__name__}: {exc})")
    if not lines:
        print("  Run time: no machine has an MD benchmark yet (quantabench-cli machines --bench md on each)")
        return
    head = (f"{ns:g} ns of {s.n_atoms:,} atoms ({s.config.dispersion}), from each machine's MD benchmark "
            "(quantabench-cli machines --bench md):")
    print(f"  Run time, {head}")
    for line in lines:
        print(f"    {line}")
    readme = s.out_dir / "README.txt"
    note = ("The hours come from each machine's slab benchmark (a bulk-box benchmark leaves out the slab's vacuum "
            "mesh: a lower bound) and include the bulk stage at the slab's speed. quantabench-cli md estimate <this "
            "folder> repeats this with newer benchmarks.")
    with open(readme, "a", encoding="utf-8") as fh:
        fh.write("\nRUN TIME ESTIMATE\n  " + head + "\n" + "".join(f"    {x}\n" for x in lines) + f"  {note}\n")


def _estimate(args) -> int:
    from .dist import profile as profile_mod
    from .md import bench

    atoms, ns, dispersion = args.atoms, args.ns, args.dispersion
    geometry, box = getattr(args, "geometry", "slab") or "slab", None
    if args.dir:
        try:
            meta = json.loads((Path(args.dir).expanduser() / "liquid_setup.json").read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:
            print(f"{args.dir}: no readable liquid_setup.json ({exc})", file=sys.stderr)
            return 2
        cfg = meta.get("config") or {}
        atoms = atoms or int(meta.get("n_atoms") or 0)
        ns = ns or (sum(float(cfg.get(k) or 0.0) for k in ("bulk_ns", "settle_ns", "production_ns"))
                    + ((float(cfg.get("anneal_ps") or 0.0) + float(cfg.get("cool_ps") or 0.0)) / 1000.0
                       if cfg.get("anneal_temperature") is not None else 0.0))
        dispersion = dispersion or cfg.get("dispersion")
        target = meta.get("box_target_A") or []
        if geometry == "slab" and len(target) == 3:
            box = (float(target[0]), float(target[1]), float(target[2]) + 2.0 * float(cfg.get("vacuum") or 0.0))
    if not atoms or not ns or atoms <= 0 or ns <= 0:
        print("give a liquid-slab folder, or --atoms and --ns", file=sys.stderr)
        return 2
    if dispersion:
        try:
            dispersion = bench.parse_variant(f"cpu-{dispersion}").dispersion
        except ValueError as exc:
            print(exc, file=sys.stderr)
            return 2
    profiles = [p for p in profile_mod.load_profiles() if not args.machine or p.name == args.machine]
    rows = []
    for p in profiles:
        est = bench.estimate_hours(p.md_throughput, atoms, ns, dispersion=dispersion,
                                   include_unverified=args.include_unverified, geometry=geometry, box=box)
        for e in (est if args.all_variants else est[:1]):
            rows.append({"machine": p.name, "variant": e.variant, "geometry": e.geometry, "hours": round(e.hours, 2),
                         "ns_per_day": round(e.ns_per_day, 4), "measured_ns_per_day": e.measured_ns_per_day,
                         "measured_atoms": e.measured_atoms, "threads": e.threads, "check": e.check, "note": e.note})
    if args.json:
        print(json.dumps({"atoms": atoms, "ns": ns, "dispersion": dispersion, "geometry": geometry, "box_A": box,
                          "estimates": rows}, indent=1))
        return 0
    print(f"{ns:g} ns of {atoms:,} atoms ({dispersion or 'any dispersion'}, {geometry}), from each machine's MD "
          "benchmark:")
    if not rows:
        print("  no machine has a matching MD benchmark (quantabench-cli machines --bench md on each)")
        return 0
    for r in rows:
        flag = "" if r["check"] in ("", "ok") else f"  [pressure check: {r['check']}: unverified]"
        print(f"  {r['machine']:24s} {r['variant']:14s} {bench.format_hours(r['hours']):>18s}  "
              f"({bench.fmt_ns(r['ns_per_day'])} ns/day here; measured {bench.fmt_ns(r['measured_ns_per_day'])} on "
              f"{r['measured_atoms']:,} atoms, {r['geometry']} box" + (f", {r['note']}" if r["note"] else "") + ")"
              + flag)
    print("  Hours scale the benchmark's ns/day by its atoms / these atoms (with the job's box, its k-space share by "
          "the box volume: docs/WORKERS.md, \"The MD benchmark\").")
    return 0


def _surface_tension(args) -> int:
    from .md import surface_tension as S

    folder = Path(args.dir).expanduser()
    if not (folder / "slab_box.txt").is_file():
        print(f"{folder}: no slab_box.txt (has in.slab run yet?)", file=sys.stderr)
        return 2
    from .md import openmm_sigma as OS

    if OS.is_openmm_run(folder) and (folder / OS.FRAMES).is_file() and getattr(args, "rerun", "auto") != "none":
        n = OS.pending_frames(folder)
        if n:
            print(f"OpenMM run: evaluating {n} saved frames in double precision ({args.rerun}) ...", file=sys.stderr)
            try:
                res = OS.rerun(folder, args.rerun, threads=getattr(args, "threads", None),
                               kspace_accuracy=getattr(args, "kspace_accuracy", None),
                               echo=lambda m: print(m, file=sys.stderr))
            except (RuntimeError, OSError, ValueError) as exc:
                print(f"{folder}: the rerun failed: {exc}", file=sys.stderr)
                return 1
            print(f"  {res['frames']} frames by {res['method']} in {res['seconds']:.0f} s", file=sys.stderr)
    try:
        r = S.analyze(folder, skip_ns=args.skip_ns, block_ns=args.block_ns,
                      isotropy=not getattr(args, "no_isotropy", False),
                      estimator=getattr(args, "sigma_estimator", None) or "on-the-fly",
                      error=getattr(args, "sigma_error", None) or S.error_setting())
    except (ValueError, OSError) as exc:
        print(f"{folder}: {exc}", file=sys.stderr)
        return 1
    if OS.is_openmm_run(folder) and (folder / OS.FRAMES).is_file():
        if getattr(args, "keep_frames", False):
            r["frames"] = {"thinned": False, "why": "--keep-frames"}
        else:
            try:
                r["frames"] = OS.thin_frames(folder, (r.get("sigma") or {}).get("check"))
            except (OSError, ValueError) as exc:
                r["frames"] = {"thinned": False, "why": f"thinning failed: {exc}"}
            f = r["frames"]
            if f.get("thinned") and f.get("why") != "thinned earlier":
                print(f"Kept every {f['frame_keep_every']}th frame of {OS.FRAMES} ({f['frames_before']:,} -> "
                      f"{f['frames_after']:,} frames, {f['bytes_before'] / 1e6:,.0f} -> {f['bytes_after'] / 1e6:,.0f} "
                      "MB): the σ check passed", file=sys.stderr)
    js, md = S.write_report(folder, r)
    if args.json:
        print(json.dumps(r, indent=1, default=S._jsonable))     # numpy numbers and booleans, as the report's json
    else:
        print(S.format_report(r))
        print(f"Wrote {js.name} and {md.name} to {folder}")
    return 0
