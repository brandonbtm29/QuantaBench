"""Liquid-vapour slab MD of a pure liquid in LAMMPS, for its surface tension (MD-2).

``write_liquid_slab(typed_molecule, out_dir, config)`` writes a folder that runs with the plain ``lmp``
executable, no Python needed at run time::

    system.data        the packed bulk box: atom_style full, bonds, angles, dihedrals, impropers
    ff.params          pair/bond/angle/dihedral/improper coefficients (included by both inputs)
    in.bulk            minimize -> warm-up -> [compress] -> NPT at T, P  -> bulk_final.data, bulk_density.txt
    in.slab            reads bulk_final.data, opens the box along z with vacuum on both sides, NVT at T
                       -> pressure_tensor.txt (every 10 fs), density_profile.txt, slab_box.txt, slab_final.data
    in.run             both in one go (include in.bulk, clear, include in.slab)
    README.txt         the model, the exact commands (CPU, OpenMP, MPI, GPU where the variant allows it)
    liquid_setup.json  every setting and every force-field parameter with its source

``quantabench-cli md surface-tension DIR`` (``md.surface_tension``) turns the outputs into σ ± error.

The protocol, and why
---------------------
* **Bulk first.** The box is packed at an estimated density (Packmol if found, else molecules on a lattice and an
  NVT compression to that density), minimized, warmed at 0.5 fs, then equilibrated NPT (Nosé-Hoover thermostat
  and barostat, 1 fs, isotropic so the box keeps its shape). The bulk density of the force field is a result
  of its own (``bulk_density.txt``) and the reference the slab's centre is checked against.
* **The start (SLAB-START-1).** On the lattice every molecule is turned at random (``orientation="random"``, the
  default; cubic cells of the molecule's diameter, so no turn can make two overlap) or, as before SLAB-START-1, all
  aligned on their principal axes (``"aligned"``). ``conformers`` > 1 seeds up to that many distinct low-energy
  conformers (QuantaBench's own search, ``chem.conformers``, or a QuantaBench run folder's refined ones,
  ``conformers_from``), Boltzmann-weighted at T and assigned at random to the molecules (``conformer_ensemble``).
  ``anneal_temperature`` adds a melt-and-cool after the warm-up/compression: NVT at that temperature for
  ``anneal_ps``, a linear cool to T over ``cool_ps``, then the bulk NPT as before. ``md.isotropy`` checks what is
  left: the nematic order of the molecules' axes after the bulk NPT and per production block of the slab.
* **Then the slab.** ``in.slab`` makes every molecule whole across the z boundary (unwrapped coordinates,
  molecule centres of mass put back into the bulk box), adds ``vacuum_A`` of empty space on each side, and runs
  NVT. The box stays periodic in z (two interfaces, no walls, no slab correction): with 2 x 50 Å of vacuum
  the periodic images of a neutral slab interact negligibly, and a molecule that evaporates crosses the boundary
  instead of being lost.
* **Long-range dispersion** (``dispersion`` and ``cutoff``; the options, their defaults and the recommendation are in
  ``md.long_range``) is the main systematic choice:
  ``ewald``: ``lj/long/coul/long long long rc`` + ``pppm/disp`` (Ewald sums for r⁻⁶ as well as for charges; in 't
  Veld, Ismail & Grest 2007; Isele-Holder et al. 2012), rc 12 Å by default. CPU only (no GPU styles). Its dispersion
  k-space is set explicitly (MD-LR): G = 2.77 / rc and a mesh no coarser than 0.52 / G per direction, computed in the
  input from the box (again after the slab's box is opened), with Coulomb PPPM at 1e-6. LAMMPS' own choice from the
  Howto_dispersion accuracies gave pilot A's slab a 2 x 2 x 8 mesh and a σ 1.36 mN/m too low (``md.long_range``).
  ``cutoffN`` (``cutoff12``, ``cutoff16``, ...): ``lj/cut/coul/long N`` + ``pppm`` (1e-6): plain truncation of the LJ
  terms, which biases σ low (up to 20 % for alkanes at 12 Å, Ismail et al. 2007) until ``md surface-tension`` adds the
  tail; the GPU package runs it. The bulk NPT of the cutoff variants uses ``pair_modify tail yes`` (valid in a
  homogeneous liquid, so the bulk density is right); the slab never does (the tail correction assumes a uniform
  density).
  Their Coulomb mesh is set explicitly (MD-LR-2): G is LAMMPS' own first estimate for the accuracy, and the mesh has
  one spacing h ≤ 0.47 / G in all three directions, computed in the input from the box (again after the slab's box is
  opened). LAMMPS' own choice was about 1.5 times coarser along a slab box's z and put pilot C's σ 2.37 mN/m high
  (``md.long_range``; ``coul_grid="accuracy"`` keeps it).
* **Outputs for σ** (Kirkwood & Buff 1949): σ = (Lz/2)·⟨Pzz − (Pxx + Pyy)/2⟩ over the production run, the pressure
  tensor written every ``pressure_every`` steps; the mass density along z in ``profile_bin_A`` bins, averaged
  every 10 ps, for the plateau density, the vapour density, the interface width and the slab's drift.
  ``fix momentum`` removes the centre-of-mass motion every 1000 steps (PPPM does not conserve momentum
  exactly, and a drifting slab would smear the profile).

Units are LAMMPS ``real``: Å, fs, kcal/mol, g/mol, e, atm.
"""

from __future__ import annotations

import json
import math
import os
import re
import shutil
import subprocess
from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass, field, replace
from datetime import datetime
from pathlib import Path

import numpy as np

from .. import __version__
from . import long_range as LR
from . import openmm_engine as OE
from . import ring_types as RT
from . import sim
from .forcefield import AVOGADRO, ForceFieldError, TypedMolecule, choice_lines

#: lattice starts (SLAB-START-1): "random" (each molecule turned at random) or "aligned" (all on their principal axes,
#: the start before SLAB-START-1)
ORIENTATIONS = ("random", "aligned")

SIZES: dict[str, tuple[float, float]] = {
    # lateral box edge (Å) and liquid slab thickness (Å) at the estimated density
    "pilot": (40.0, 100.0),
    "full": (50.0, 100.0),
}
ENGINES = ("lammps", "openmm")
ENGINE_NOTE = ("OpenMM runs much faster on GPUs, at reduced arithmetic precision: single precision on Apple GPUs "
               "(no FP64), mixed on most others. On a GPU with FP64 its σ samples are evaluated in double precision "
               "(a second context; GPU-SCREEN-2), and a test-area σ is sampled there too, every 200 fs by default; "
               "elsewhere the σ samples are at the run's precision. A double-precision rerun of the saved frames "
               "checks them afterwards. LAMMPS stays the reference engine.")
DISPERSION_HELP = ("ewald (lj/long/coul/long + pppm/disp), cutoff12 / cutoff16 / cutoff18 (lj/cut/coul/long + "
                   "pppm, plain LJ truncation at 12/16/18 Å, any cutoffN for 8-30 Å)")


def parse_dispersion(name: str) -> tuple[str, float]:
    """``"ewald"`` -> ("ewald", 12.0); ``"cutoff16"`` -> ("cutoff", 16.0)."""
    s = name.strip().lower()
    if s == "ewald":
        return "ewald", 12.0
    m = re.fullmatch(r"cutoff(\d+(?:\.\d+)?)", s)
    if m and 8.0 <= float(m.group(1)) <= 30.0:
        return "cutoff", float(m.group(1))
    raise ValueError(f"dispersion {name!r}: choose {DISPERSION_HELP}")


@dataclass
class LiquidSlabConfig:
    """Everything that shapes the inputs. Times in fs or ns, lengths in Å, T in K, P in atm."""

    temperature: float = 298.15
    pressure_atm: float = 1.0
    timestep: float = 1.0
    # long range (md.long_range: the options, the slab-safe defaults and the recommendation)
    dispersion: str = "ewald"                # "ewald" (full long-range dispersion) | "cutoffN" (LJ cutoff N Å + tail)
    cutoff: float | None = None              # LJ cutoff (screening length), Å; None: ewald 12, cutoffN N
    kspace_accuracy: float | None = None     # Coulomb PPPM relative accuracy; None: 1e-6 (cutoff: 1e-5 before OPENMM-1)
    disp_grid: str = "spacing"               # ewald: "spacing" (G and mesh from rc and the box) | "accuracy"
    disp_gewald: float | None = None         # ewald, spacing: G in 1/Å; None: 2.77 / cutoff
    disp_spacing: float | None = None        # ewald, spacing: largest dispersion-mesh spacing, Å; None: 0.52 / G
    disp_real_accuracy: float = LR.DISP_REAL_ACCURACY      # ewald, accuracy: force/disp/real (kcal/mol/Å)
    disp_kspace_accuracy: float = LR.DISP_KSPACE_ACCURACY  # ewald, accuracy: force/disp/kspace
    coul_grid: str = "spacing"               # cutoff (plain pppm): "spacing" (isotropic mesh, h·G <= 0.47) | "accuracy"
    # box
    size: str = "pilot"
    lateral: float | None = None             # Å; None: from ``size``
    slab_thickness: float | None = None      # Å at the estimated density; None: from ``size``
    n_molecules: int | None = None           # overrides the thickness (the lateral size stays)
    vacuum: float = 50.0                     # Å of vacuum on each side of the slab
    density: float | None = None             # g/cm³ to pack at; None: QuantaBench's estimate
    packing: str = "auto"                    # auto (packmol if found) | packmol | lattice
    pack_tolerance: float = 2.0              # Å, Packmol's tolerance and the lattice margin
    packmol_density_factor: float = 0.95     # pack slightly below the estimate; NPT closes the gap
    # the start (SLAB-START-1, Brandon 2026-11-29): how the molecules are placed, and which conformers they start in
    orientation: str = "random"              # lattice start: "random" (each molecule turned at random, in cells that
                                             # clear any turn) | "aligned" (all on their principal axes, as before)
    conformers: int | str = "auto"           # up to this many distinct low-energy conformers, Boltzmann-weighted at T
                                             # and assigned at random to the molecules; 1 = the lowest one everywhere
                                             # (the default before CONF-START-1); "auto" (CONF-START-1, 2026-12-24):
                                             # up to CONFORMERS_AUTO for a molecule with a backbone torsion, else 1
    conformer_window: float = 3.0            # kcal/mol above the lowest conformer that the ensemble may take
    conformers_from: str = ""                # a QuantaBench run folder whose refined conformers to use ("": this
                                             # build's own search, chem.conformers, MMFF94s)
    stereo: str = "warn"                     # stereo the SMILES leaves open (STEREO-1): "warn" (build the isomer
                                             # forcefield.choose_stereoisomer picks, and say so) | "error" (refuse)
    # protocol
    warmup_ps: float = 10.0                  # NVT at half the timestep after the minimization
    compress_ps: float = 50.0                # lattice start only: NVT + fix deform to the estimated density
    anneal_temperature: float | None = None  # melt-and-cool (SLAB-START-1): NVT at this temperature (K) after the
                                             # warm-up/compression, then a linear cool to T; None = off
    anneal_ps: float = 200.0                 # ... ps at the high temperature
    cool_ps: float = 200.0                   # ... ps of the linear cool to T
    # the blow-up guard (both engines; 2026-11-29, after a C8F18 control bulk ran 6.5 GPU-hours at 2.8e14 K with
    # finite energies): every thermo row's temperature within guard_t_band x the thermostat's and its potential energy
    # within guard_pe_kt kT per atom of the row before (LAMMPS: checked by the run supervisor from the log, GUARD-2),
    # and the bulk's end within guard_bulk_t_band x T, guard_bulk_rho_band x the packing density and, before the slab
    # starts, the NPT's last tenth within guard_bulk_plateau of its own density plateau (md.guard, OPENMM-2), or the
    # run stops with QB_ERROR
    guard: bool = True
    guard_t_band: tuple[float, float] = (0.5, 2.0)
    guard_pe_kt: float = 100.0
    guard_bulk_t_band: tuple[float, float] = (0.8, 1.2)
    guard_bulk_rho_band: tuple[float, float] = (0.75, 1.25)
    guard_bulk_plateau: float = 0.05
    bulk_ns: float = 1.0
    settle_ns: float = 2.0
    production_ns: float = 10.0
    tdamp: float = 100.0                     # fs, Nosé-Hoover thermostat
    pdamp: float = 1000.0                    # fs, Nosé-Hoover barostat
    # output
    pressure_every: int = 10                 # steps between pressure-tensor samples (10 fs at 1 fs)
    profile_bin: float = 0.5                 # Å
    profile_every: int = 100                 # steps between density-profile samples ...
    profile_repeat: int = 100                # ... averaged over this many ...
    profile_freq: int = 10_000               # ... and written every this many steps (10 ps)
    thermo_every: int = 1000
    dump_every: int = 100_000                # slab trajectory frames (0 = none)
    restart_every: int = 100_000             # steps between binary restart files (crash recovery on this machine)
    pause_every: int | None = None           # steps between STOP-file checks; None: the output blocks' period
    momentum_every: int = 1000
    seed: int = 20261120
    # engine (OPENMM-1): "lammps" (the reference engine, these inputs) or "openmm" (md.openmm_run: the same model and
    # files on OpenMM, fast on GPUs at lower arithmetic precision; σ is computed afterwards in double precision)
    engine: str = "lammps"
    openmm_platform: str = "auto"            # auto (the fastest GPU platform, else CPU) | OpenCL | CUDA | HIP | CPU
    openmm_precision: str = "auto"           # auto (mixed where the GPU has FP64, else single) | single | mixed | double
    friction: float = 1.0                    # 1/ps, OpenMM's Langevin thermostat (LAMMPS: Nosé-Hoover, tdamp)
    barostat_every: int = 25                 # steps between OpenMM's Monte Carlo barostat moves (bulk NPT)
    frame_every: int = 1000                  # OpenMM: steps between slab frames (slab.dcd) for the σ rerun; 0 = none
    frame_keep_every: int = 10               # OpenMM: once md surface-tension's σ check has passed, keep every Nth
                                             # frame of slab.dcd and delete the rest; 0 or 1 = keep all (Brandon,
                                             # 2026-11-24: 12 ns of 9,780 atoms every 1 ps is 1.45 GB)
    frames_in_settle: bool = False           # OpenMM: also save slab.dcd frames in the settle part (for viewing); off,
                                             # the frames start with the production, the only part the σ rerun, its
                                             # check and the frame analyses use (OPENMM-2). Folders written before
                                             # OPENMM-2 have none and keep them (load_folder, md.openmm_run)
    kb_every: int = 20                       # OpenMM: steps between on-the-fly Kirkwood-Buff σ samples; 0 = off
    kb_strain: float = 1.0e-4                # ... the area strain of their central difference (bias ∝ strain: 0.16
                                             # mN/m at 1e-3 for hexane at 8 Å, from the LJ force jump at rc)
    # where the σ samples are evaluated (GPU-SCREEN-2, Brandon 2026-11-27): auto = in a second double-precision
    # context where the GPU has FP64 (mixed precision reads LJ-PME's σ ~0.3 mN/m high), else at the run's precision
    # (Apple GPUs); double (refused without FP64); run (the run's own context, as before)
    sigma_precision: str = "auto"
    kb_every_double: int = 40                # steps between σ samples evaluated in double precision (~38 ms each on
                                             # the RX 9060 XT): as precise per ns as every 20 for C6F14 (GPU-SCREEN-2)
    # OpenMM: steps between on-the-fly test-area samples (a second σ estimate). None = the default (TA-DEFAULT,
    # Brandon 2026-12-01), decided per slab segment where it runs (``openmm_engine.resolve_ta_every``): every 200 fs
    # where the σ samples go to the double-precision context of a GPU with FP64 (~14 % wall time on a 10,000-atom
    # slab), else off. A number is used as given; 0 = off (the default before TA-DEFAULT, so older folders keep it).
    ta_every: int | None = None
    ta_strain: float = 2.0e-4                # ... their ε, the relative change of each interface's area: 2e-4, as
                                             # md test-area's EPSILON (SIGMA-TA's ε test; Brandon 2026-11-30: lowered
                                             # from 5e-4, which read ~1 % high on C6F14). Older folders keep theirs.
    # OpenMM, the slab's NVT (MTS-1): multiple time stepping, the slow forces (mts_split: "nonbonded" or
    # "reciprocal") every mts_every steps of ``timestep`` and the rest every step (md.openmm_run); 1 = off. Every
    # interval of the slab counted in steps must be a multiple of it (``resolved`` checks).
    mts_every: int = 1
    mts_split: str = "nonbonded"
    # who chose it (MTS-2, Brandon 2026-12-24): "" = not decided yet, so the writer decides when it builds the folder
    # (``default_mts``: 4/2 fs for a molecule without hydrogen at the 2 fs time step on OpenMM, else off); "default"
    # = the writer's choice, with ``mts_why``; "set" = given (--mts OUTER/INNER or --mts off; an mts_every above 1
    # counts as set). A folder written before MTS-2 has "" and is never decided again: it runs as it was written.
    mts_source: str = ""
    mts_why: str = ""
    # what the analysis compares against (optional, any source)
    reference_sigma: float | None = None     # mN/m
    reference_density: float | None = None   # g/cm³
    reference_note: str = ""

    def resolved(self) -> LiquidSlabConfig:
        kind, rc = parse_dispersion(self.dispersion)
        if self.engine not in ENGINES:
            raise ValueError(f"engine {self.engine!r}: {' or '.join(ENGINES)}")
        if self.size not in SIZES:
            raise ValueError(f"size {self.size!r}: choose {', '.join(SIZES)}")
        if int(self.frame_keep_every) < 0:
            raise ValueError(f"frame_keep_every {self.frame_keep_every}: 0 (keep all frames) or more")
        if str(self.sigma_precision).strip().lower() not in ("auto", "double", "run"):
            raise ValueError(f"sigma_precision {self.sigma_precision!r}: auto, double or run")
        if int(self.kb_every_double) < 0:
            raise ValueError(f"kb_every_double {self.kb_every_double}: 0 (as kb_every) or more")
        ta = OE.ta_requested(self.ta_every)              # None (auto), or 0 or more; "auto" in a JSON becomes None
        if int(self.mts_every) < 1:
            raise ValueError(f"mts_every {self.mts_every}: 1 (off) or more")
        if str(self.mts_split) not in OE.MTS_SPLITS:
            raise ValueError(f"mts_split {self.mts_split!r}: {' or '.join(OE.MTS_SPLITS)}")
        if int(self.mts_every) > 1 and self.engine != "openmm":
            raise ValueError("multiple time stepping (--mts) is an OpenMM option: add --engine openmm")
        if str(self.mts_source) not in MTS_SOURCES:
            raise ValueError(f"mts_source {self.mts_source!r}: {', '.join(repr(x) for x in MTS_SOURCES)}")
        if self.orientation not in ORIENTATIONS:
            raise ValueError(f"orientation {self.orientation!r}: {' or '.join(ORIENTATIONS)}")
        conformers_requested(self.conformers)
        if str(self.stereo) not in STEREO_MODES:
            raise ValueError(f"stereo {self.stereo!r}: {' or '.join(STEREO_MODES)}")
        if not float(self.conformer_window) > 0:             # nan too
            raise ValueError(f"conformer_window {self.conformer_window:g} kcal/mol: more than 0")
        for name in ("guard_t_band", "guard_bulk_t_band", "guard_bulk_rho_band"):
            band = getattr(self, name)
            if len(band) != 2 or not 0.0 < float(band[0]) < 1.0 < float(band[1]):
                raise ValueError(f"{name} {list(band)}: two factors, low < 1 < high (e.g. 0.5 2)")
        if float(self.guard_pe_kt) <= 0:
            raise ValueError(f"guard_pe_kt {self.guard_pe_kt:g}: more than 0 kT per atom")
        if not 0.0 < float(self.guard_bulk_plateau) < 1.0:
            raise ValueError(f"guard_bulk_plateau {self.guard_bulk_plateau:g}: a fraction between 0 and 1 (e.g. 0.05)")
        if self.anneal_temperature is not None:
            if float(self.anneal_temperature) <= float(self.temperature):
                raise ValueError(f"anneal_temperature {float(self.anneal_temperature):g} K: above the run's temperature "
                                 f"({float(self.temperature):g} K)")
            if float(self.anneal_ps) <= 0 or float(self.cool_ps) <= 0:
                raise ValueError("anneal_ps and cool_ps must be more than 0 with an anneal_temperature")
        if kind == "cutoff" and self.cutoff is not None and abs(float(self.cutoff) - rc) > 1e-9:
            raise ValueError(f"dispersion {self.dispersion!r} and cutoff {self.cutoff:g} Å disagree: give "
                             f"dispersion='cutoff{self.cutoff:g}'")
        lat, thick = SIZES[self.size]
        s = LR.settings(kind, self.cutoff or rc, kspace_accuracy=self.kspace_accuracy, disp_grid=self.disp_grid,
                        disp_gewald=self.disp_gewald, disp_spacing=self.disp_spacing,
                        disp_real_accuracy=self.disp_real_accuracy, disp_kspace_accuracy=self.disp_kspace_accuracy,
                        coul_grid=self.coul_grid)
        out = replace(self, cutoff=s["cutoff"], kspace_accuracy=s["kspace_accuracy"],
                      disp_gewald=s.get("disp_gewald"), disp_spacing=s.get("disp_spacing"),
                      lateral=self.lateral or lat, slab_thickness=self.slab_thickness or thick,
                      ta_every=ta, pause_every=self._pause_every())
        out._check_mts()
        return out

    def _check_mts(self) -> None:
        """MTS-1: the slab's integrator takes ``mts_every`` steps at once, so every interval of the slab counted in
        steps (thermo, profile, frames, σ and test-area samples, momentum, pauses, restarts, the NVT's length) must be
        a multiple of it."""
        k = int(self.mts_every)
        if k == 1:
            return
        dt = float(self.timestep)
        steps = {"thermo_every": self.thermo_every, "profile_every": self.profile_every,
                 "profile_freq": self.profile_freq, "frame_every": self.frame_every, "kb_every": self.kb_every,
                 "kb_every_double": self.kb_every_double if self.kb_every else 0, "ta_every": self.ta_steps,
                 "momentum_every": self.momentum_every, "pause_every": self.pause_every,
                 "restart_every": self.restart_every,
                 "the slab's NVT": int(round((float(self.settle_ns) + float(self.production_ns)) * 1e6 / dt))}
        bad = [f"{name} {int(v)}" for name, v in steps.items() if v and int(v) % k]
        if bad:
            raise ValueError(f"--mts {k * dt:g}/{dt:g} (the slow forces every {k} steps): these steps are not "
                             f"multiples of {k}: {', '.join(bad)}")

    def mts_text(self) -> str:
        """The slab's multiple time stepping in words (README.txt, run.json)."""
        k, dt = int(self.mts_every), float(self.timestep)
        auto = self.mts_source == "default"
        if k == 1:
            return "off (every force every step)" + (f"; the default here: {self.mts_why}" if auto and self.mts_why
                                                     else "; --mts off" if self.mts_source == "set" else "")
        slow = ("the nonbonded forces (direct and reciprocal space)" if self.mts_split == "nonbonded" else
                "the reciprocal space of the nonbonded forces (Coulomb PME and LJ-PME meshes)")
        who = (f"the default, MTS-2: {self.mts_why}; --mts off turns it off" if auto else "--mts; MTS-1")
        return (f"{k * dt:g}/{dt:g} fs ({who}): in the slab, {slow} every {k} steps ({k * dt:g} fs), the "
                f"other forces and the Langevin thermostat every {dt:g} fs (BAOAB-RESPA); the bulk without it")

    def mts_record(self) -> dict:
        """The choice for run.json and the build's printout: ``mts_every``, ``mts_split``, ``mts_source`` and
        ``mts_why``, as ``ta_every`` records its own."""
        k, dt = int(self.mts_every), float(self.timestep)
        return {"mts_every": k, "mts_split": self.mts_split, "mts_outer_fs": k * dt, "mts_inner_fs": dt,
                "mts_source": self.mts_source or ("set" if k > 1 else ""), "mts_why": self.mts_why,
                "mts": self.mts_text()}

    @property
    def ta_steps(self) -> int:
        """Steps between test-area samples when they are taken: ``ta_every`` as set, or the default's interval
        (``openmm_engine.ta_default_steps``, 200 at 1 fs) for "auto"; 0 when set off."""
        ta = OE.ta_requested(self.ta_every)
        return OE.ta_default_steps(self.timestep) if ta is None else ta

    def ta_text(self) -> str:
        """The test-area setting in words (README.txt, run.json, the build's printout)."""
        ta = OE.ta_requested(self.ta_every)
        if ta is None:
            n = self.ta_steps
            return (f"auto (the default, TA-DEFAULT): every {n} steps ({n * float(self.timestep):g} fs) where the "
                    "run's GPU has FP64 and takes the sigma samples in double precision, else off (GPUs without "
                    "FP64, as Apple's; the CPU platform); decided per slab segment, recorded in run.json")
        if ta:
            return f"every {ta} steps ({ta * float(self.timestep):g} fs), as set (--ta-every {ta})"
        return "off (--ta-every 0)"

    def _pause_every(self) -> int:
        """Pauses land on output-block boundaries (SIM-1): ``pause_every`` is a multiple of every averaging period
        (pressure tensor, density profile, the bulk's 1000-step density blocks), so a pause or a restart file never
        splits a block, and ``restart_every`` is a multiple of it."""
        periods = [int(self.pressure_every), int(self.profile_freq), 1000]
        if min(periods) <= 0 or int(self.restart_every) <= 0:
            raise ValueError("pressure_every, profile_freq and restart_every must be positive")
        if self.engine == "openmm":          # the OpenMM run's own outputs: frames and on-the-fly σ samples
            periods += [int(p) for p in (self.frame_every, self.kb_every, self.ta_steps) if p and int(p) > 0]
            if self.kb_every and self.kb_every_double:
                periods.append(int(self.kb_every_double))
        base = 1
        for p in periods:
            base = base * p // math.gcd(base, p)
        every = int(self.pause_every) if self.pause_every else base
        if every % base:
            raise ValueError(f"pause_every {every}: must be a multiple of {base} (the pressure-tensor, density-profile "
                             "and bulk-density periods), so a pause never splits an averaging block")
        if int(self.restart_every) % every:
            raise ValueError(f"restart_every {self.restart_every}: must be a multiple of pause_every ({every})")
        return every

    @property
    def long_range(self) -> dict:
        """The long-range settings, resolved (``md.long_range.settings``)."""
        return LR.settings_of(self)

    @property
    def anneal(self) -> bool:
        """A melt-and-cool before the bulk NPT (``anneal_temperature`` set)."""
        return self.anneal_temperature is not None

    @property
    def anneal_ns(self) -> float:
        """Simulated time of the melt-and-cool (ns; 0 without one)."""
        return (float(self.anneal_ps) + float(self.cool_ps)) / 1000.0 if self.anneal else 0.0

    @property
    def guard_record(self) -> dict:
        """The blow-up guard's settings as run.json and README.txt record them ({"on": False} when it is off)."""
        if not self.guard:
            return {"on": False}
        return {"on": True, "temperature_band": [float(x) for x in self.guard_t_band],
                "energy_kt_per_atom": float(self.guard_pe_kt), "energy_check": "jump",
                "lammps_energy_backstop_kt_per_atom": float(GUARD_PE_BACKSTOP_KT),
                "bulk_end_temperature_band": [float(x) for x in self.guard_bulk_t_band],
                "bulk_end_density_band": [float(x) for x in self.guard_bulk_rho_band],
                "bulk_end_plateau_tolerance": float(self.guard_bulk_plateau),
                "every_steps": int(self.thermo_every)}

    def guard_text(self) -> str:
        """The guard in one line (README.txt, the build's printout)."""
        if not self.guard:
            return "off (md liquid-slab --no-guard)"
        lo, hi = self.guard_t_band
        blo, bhi = self.guard_bulk_t_band
        rlo, rhi = self.guard_bulk_rho_band
        return (f"on: every {self.thermo_every} steps T within {lo:g}-{hi:g} x the thermostat's and the potential energy "
                f"within {self.guard_pe_kt:g} kT per atom of the row before (LAMMPS: checked by the run supervisor, "
                f"and its input stops at |pe| over {GUARD_PE_BACKSTOP_KT:g} kT per atom); "
                f"the bulk's end within {blo:g}-{bhi:g} x T, {rlo:g}-{rhi:g} x the packing density and "
                f"{float(self.guard_bulk_plateau):.0%} of the NPT's own density plateau; else QB_ERROR")


@dataclass
class LiquidSetup:
    out_dir: Path
    files: list[Path]
    config: LiquidSlabConfig
    n_molecules: int
    n_atoms: int
    box: tuple[float, float, float]           # as packed (Å)
    target_box: tuple[float, float, float]    # at the estimated density (Å)
    density_estimate: float
    density_source: str
    packing: str
    min_contact: float
    notes: list[str] = field(default_factory=list)
    long_range: dict = field(default_factory=dict)   # the choice and the recommendation (md.long_range), if any
    start: dict = field(default_factory=dict)        # SLAB-START-1: orientations, conformers, melt-and-cool, order
    findings: list = field(default_factory=list)     # SIM-3: md.preflight's findings (also in run.json)


#: the config's intervals counted in steps that ``at_timestep`` scales, so each sample, frame, profile block and check
#: falls at the same time in fs at another time step (the 2 fs runs of 2026-12-02 halved exactly these). The OpenMM
#: barostat stays every ``barostat_every`` steps; the test-area default follows the time step by itself.
STEP_INTERVALS = ("pressure_every", "profile_every", "profile_freq", "thermo_every", "dump_every", "restart_every",
                  "momentum_every", "frame_every", "kb_every", "kb_every_double")


def at_timestep(cfg: LiquidSlabConfig, timestep: float) -> LiquidSlabConfig:
    """``cfg`` at another time step (fs), with every interval counted in steps (``STEP_INTERVALS``, and a numeric
    ``ta_every`` or ``pause_every``) scaled so it stays the same in fs: at 2 fs the pressure tensor is still sampled
    every 10 fs and the density profiles still written every 10 ps. Raises ValueError when an interval would not be a
    whole number of steps. The NVT warm-up keeps running at half the time step (``protocol_for``). The pre-flight
    check of the time step (SIM-3) decides whether the molecule takes it: 2 fs is for molecules without hydrogen."""
    new = float(timestep)
    if not 0.0 < new <= 5.0:
        raise ValueError(f"time step {timestep!r} fs: more than 0 and at most 5")
    factor = float(cfg.timestep) / new
    changes: dict = {"timestep": new}
    names = list(STEP_INTERVALS) + [n for n in ("ta_every", "pause_every") if isinstance(getattr(cfg, n), int)]
    for name in names:
        v = getattr(cfg, name)
        if not v:
            continue
        scaled = v * factor
        if abs(scaled - round(scaled)) > 1e-9 or round(scaled) < 1:
            raise ValueError(f"{name} = {v} steps at {float(cfg.timestep):g} fs is not a whole number of steps at "
                             f"{new:g} fs")
        changes[name] = int(round(scaled))
    return replace(cfg, **changes)


#: MTS-2 (Brandon 2026-12-24): the default multiple time stepping of an OpenMM slab whose molecule has no hydrogen, at
#: the 2 fs time step such liquids run at: the nonbonded forces every 2 steps (4/2 fs). Measured against plain 2 fs
#: on four perfluorinated liquids (docs/ENGINES.md, "Multiple time stepping").
MTS_SOURCES = ("", "default", "set")
MTS_DEFAULT_EVERY = 2
MTS_DEFAULT_SPLIT = "nonbonded"
MTS_DEFAULT_TIMESTEP = 2.0


def default_mts(tm, cfg: LiquidSlabConfig) -> LiquidSlabConfig:
    """``cfg`` with the slab's multiple time stepping decided (MTS-2), when nobody has decided it yet.

    A choice that is set stays: ``mts_source`` "set" (``--mts OUTER/INNER``, ``--mts off``) or an ``mts_every`` above
    1. Otherwise the default: 4/2 fs (``MTS_DEFAULT_EVERY`` steps, the nonbonded split) when the engine is OpenMM, the
    molecule has no hydrogen, the time step is 2 fs, the outer step is within the pre-flight check's quarter of the
    fastest bond's period and every interval of the slab is a multiple of the outer step; else off. The choice and
    its reason go to ``mts_source`` ("default") and ``mts_why``. Only the writers call this, for a new folder: a
    folder that exists keeps what its ``liquid_setup.json`` says."""
    if cfg.mts_source:
        return cfg
    if int(cfg.mts_every) > 1:
        return replace(cfg, mts_source="set", mts_why="as set")
    dt = float(cfg.timestep)
    outer = MTS_DEFAULT_EVERY * MTS_DEFAULT_TIMESTEP

    def off(why: str) -> LiquidSlabConfig:
        return replace(cfg, mts_every=1, mts_source="default", mts_why=why)

    if cfg.engine != "openmm":
        return off("off, multiple time stepping is an OpenMM option")
    if any(str(e) == "H" for e in getattr(tm, "elements", []) or []):
        return off("off, the molecule has hydrogen")
    if abs(dt - MTS_DEFAULT_TIMESTEP) > 1e-9:
        return off(f"off, the time step is {dt:g} fs and the default is for {MTS_DEFAULT_TIMESTEP:g} fs")
    from . import preflight as PF

    best = PF.fastest_free_bond(tm)
    if best is not None and outer > PF.MTS_OUTER_FRACTION * best[0]:
        return off(f"off, the fastest bond ({best[1]}, period {best[0]:.1f} fs) is too fast for a {outer:g} fs outer "
                   "step")
    on = replace(cfg, mts_every=MTS_DEFAULT_EVERY, mts_split=MTS_DEFAULT_SPLIT, mts_source="default",
                 mts_why=f"no hydrogen in the molecule and a {dt:g} fs time step")
    try:
        on._check_mts()
    except ValueError as exc:
        return off("off, " + str(exc).split(": ", 1)[-1].replace("these steps", "these intervals"))
    return on


# ---------------------------------------------------------------------------------------------- the box
def plan_box(tm: TypedMolecule, density: float, cfg: LiquidSlabConfig, check: bool = True
             ) -> tuple[int, tuple[float, float, float]]:
    """(molecules, box at ``density``): lateral L x L, thickness from ``slab_thickness`` or ``n_molecules``.
    ``check``: refuse a lateral box of 2 x the cutoff + 1 Å or less."""
    v = tm.mass / density / AVOGADRO * 1e24            # Å³ per molecule
    lat = float(cfg.lateral)
    if cfg.n_molecules:
        n = int(cfg.n_molecules)
    else:
        n = max(2, int(round(lat * lat * float(cfg.slab_thickness) / v)))
    t = n * v / (lat * lat)
    if check and lat < 2.0 * float(cfg.cutoff) + 1.0:
        raise ValueError(f"lateral box {lat:.1f} Å is too small for a {cfg.cutoff:g} Å cutoff (needs > 2 x cutoff)")
    return n, (lat, lat, t)


def _aligned(pos: np.ndarray) -> np.ndarray:
    """Coordinates centred and rotated onto their principal axes (longest along x)."""
    c = pos - pos.mean(axis=0)
    _u, _s, vt = np.linalg.svd(c, full_matrices=False)
    r = c @ vt.T
    if np.linalg.det(vt) < 0:
        r[:, 2] *= -1
    return r


def random_rotations(rng: np.random.Generator, n: int) -> np.ndarray:
    """``n`` rotation matrices (n, 3, 3) drawn uniformly from SO(3): unit quaternions from four normal deviates each
    (a normalized 4-D Gaussian is uniform on the 3-sphere; Shoemake, Graphics Gems III, 1992)."""
    q = rng.normal(size=(int(n), 4))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    w, x, y, z = q.T
    return np.stack([np.stack([1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)], axis=-1),
                     np.stack([2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)], axis=-1),
                     np.stack([2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)], axis=-1)], axis=1)


def pack_lattice(tm: TypedMolecule, n: int, box: Sequence[float], tolerance: float, seed: int,
                 orientation: str = "aligned", shapes: Sequence[np.ndarray] | None = None,
                 assign: Sequence[int] | None = None) -> tuple[np.ndarray, tuple[float, float, float]]:
    """Molecules on a rectangular lattice in the smallest box of ``box``'s shape whose cells clear each molecule by
    ``tolerance``. Returns (positions (n * atoms, 3), that box). The box is larger than ``box``; the bulk input
    then compresses it (NVT + fix deform) before the NPT stage.

    ``orientation`` "aligned" (every start before SLAB-START-1, still this function's default): every molecule on its
    principal axes, longest along x (every other one turned by 180° about z so the lattice has no net dipole), in cells
    of the aligned molecule's extent. "random" (``LiquidSlabConfig``'s default): every molecule turned by its own
    rotation, uniform over SO(3) (``random_rotations``), in cubic cells of the molecule's diameter (twice its largest
    atom distance from its centre) + ``tolerance``, so no turn can bring two molecules closer than ``tolerance``. The
    start is then isotropic, at a lower density than an aligned one (the compression closes the gap). The sites are
    drawn first from ``seed``'s generator, as before, then the rotations.

    ``shapes``: the coordinates of the conformers to place (default: ``tm.positions`` alone), ``assign``: the conformer
    of each molecule (default: all the first); the cells clear the largest conformer."""
    if orientation not in ORIENTATIONS:
        raise ValueError(f"orientation {orientation!r}: {' or '.join(ORIENTATIONS)}")
    shapes = [np.asarray(tm.positions, dtype=float)] if shapes is None else [np.asarray(s, dtype=float) for s in shapes]
    assign = np.zeros(int(n), dtype=int) if assign is None else np.asarray(assign, dtype=int)
    if len(assign) != int(n) or assign.min() < 0 or assign.max() >= len(shapes):
        raise ValueError(f"assign: {n} conformer indices below {len(shapes)} expected")
    if orientation == "aligned":
        refs = [_aligned(s) for s in shapes]
        ext = np.max([r.max(axis=0) - r.min(axis=0) for r in refs], axis=0) + tolerance
    else:
        refs = [s - s.mean(axis=0) for s in shapes]
        radius = max(float(np.sqrt((r * r).sum(axis=1)).max()) for r in refs)
        ext = np.full(3, 2.0 * radius + tolerance)
    b = np.asarray(box, dtype=float)
    s = 1.0
    while True:
        counts = np.maximum(1, np.floor(s * b / ext)).astype(int)
        if int(np.prod(counts)) >= n:
            break
        s *= 1.01
    big = s * b
    spacing = big / counts
    rng = np.random.default_rng(seed)
    sites = np.sort(rng.choice(int(np.prod(counts)), size=n, replace=False))
    out = np.empty((n, len(refs[0]), 3))
    if orientation == "aligned":
        flips = [r * np.array([-1.0, -1.0, 1.0]) for r in refs]
        for m, site in enumerate(sites):
            ix, iy, iz = np.unravel_index(site, counts)
            centre = (np.array([ix, iy, iz]) + 0.5) * spacing
            k = int(assign[m])
            out[m] = (flips[k] if (ix + iy + iz) % 2 else refs[k]) + centre
    else:
        rot = random_rotations(rng, n)
        for m, site in enumerate(sites):
            ix, iy, iz = np.unravel_index(site, counts)
            centre = (np.array([ix, iy, iz]) + 0.5) * spacing
            out[m] = refs[int(assign[m])] @ rot[m].T + centre
    return out.reshape(-1, 3), (float(big[0]), float(big[1]), float(big[2]))


# ------------------------------------------------------------------------------------------------ conformers
#: CONF-START-1 (2026-12-24): what ``conformers`` "auto" asks for when the molecule has a backbone torsion. The
#: search of the automatic ensemble uses one fixed seed, so every build of a liquid starts from the same conformers
#: (their places and orientations follow the run's seed); an explicit number keeps the run's seed, as before.
CONFORMERS_AUTO = 8
CONFORMERS_AUTO_SEED = 42
STEREO_MODES = ("warn", "error")


def conformers_requested(value) -> int | None:
    """``conformers`` as asked: None for "auto", else a whole number of 1 or more (ValueError otherwise)."""
    if isinstance(value, str) and value.strip().lower() == "auto":
        return None
    try:
        n = int(value)
    except (TypeError, ValueError):
        raise ValueError(f"conformers {value!r}: auto, or 1 or more") from None
    if n < 1:
        raise ValueError(f"conformers {value}: 1 or more")
    return n


def conformers_auto(tm: TypedMolecule) -> tuple[int, str]:
    """(how many conformers "auto" asks for, why): ``CONFORMERS_AUTO`` when the molecule has a backbone torsion
    (``torsion_states.backbone_torsions``), else 1."""
    from .torsion_states import backbone_torsions

    nt = len(backbone_torsions(tm))
    if not nt:
        return 1, "auto: no backbone torsion, so one conformer"
    return CONFORMERS_AUTO, (f"auto: {nt} backbone torsion{'s' if nt != 1 else ''}, so up to {CONFORMERS_AUTO} "
                             "conformers; a hedge against a start from one conformer, not the liquid's own "
                             "populations")


@dataclass
class ConformerEnsemble:
    """The conformers a liquid box starts from (SLAB-START-1): coordinates in the typed molecule's atom order, their
    energies relative to the lowest (kcal/mol) and their Boltzmann weights at ``temperature``."""

    positions: list[np.ndarray]
    energies_kcal: list[float]
    weights: list[float]
    method: str                              # where the coordinates and energies come from, in words
    source: str = ""                         # "" = this build's own conformer search; else the run folder read
    window_kcal: float = 3.0
    temperature: float = 298.15
    notes: list[str] = field(default_factory=list)

    def counts(self, n: int) -> list[int]:
        """Molecules per conformer: ``n`` × the weights, rounded to whole molecules that add up to ``n`` (largest
        remainders first)."""
        w = np.asarray(self.weights, dtype=float)
        raw = w / w.sum() * int(n)
        c = np.floor(raw).astype(int)
        for k in np.argsort(-(raw - c), kind="stable")[: int(n) - int(c.sum())]:
            c[k] += 1
        return [int(x) for x in c]

    def assignment(self, n: int, seed: int) -> np.ndarray:
        """The conformer of each of ``n`` molecules: ``counts(n)`` of each, shuffled by a generator of its own (the
        lattice's sites and rotations stay what ``seed`` gives them)."""
        idx = np.repeat(np.arange(len(self.positions)), self.counts(n))
        np.random.default_rng([int(seed), 1729]).shuffle(idx)
        return idx

    def to_dict(self, n: int | None = None) -> dict:
        d = {"n": len(self.positions), "method": self.method, "source": self.source, "window_kcal": self.window_kcal,
             "temperature_K": self.temperature, "energies_kcal": [round(float(e), 4) for e in self.energies_kcal],
             "weights": [round(float(w), 5) for w in self.weights], "notes": list(self.notes)}
        if n:
            d["molecules"] = self.counts(n)
        return d


def _reference_mol(tm: TypedMolecule):
    """The RDKit molecule of ``tm.smiles`` with explicit H, refused unless its atoms and bonds are ``tm``'s, in
    ``tm``'s order (the typing keeps ``forcefield.prepare_molecule``'s order)."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles(tm.smiles)
    if mol is None:
        raise ValueError(f"cannot parse {tm.smiles!r}")
    mol = Chem.AddHs(mol)
    bonds = {tuple(sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))) for b in mol.GetBonds()}
    if [a.GetSymbol() for a in mol.GetAtoms()] != list(tm.elements) or \
            bonds != {tuple(sorted((int(b[0]), int(b[1])))) for b in tm.bonds}:
        raise ValueError("the typed molecule's atoms are not in its SMILES' order: no conformer ensemble for it")
    # STEREO-1: the conformers are of the isomer that was built. Where the SMILES leaves stereo open, an embedding
    # would otherwise make each conformer whichever isomer it happens to give
    from rdkit.Geometry import Point3D

    conf = Chem.Conformer(mol.GetNumAtoms())
    for i, xyz in enumerate(np.asarray(tm.positions, dtype=float)):
        conf.SetAtomPosition(i, Point3D(*(float(v) for v in xyz)))
    cid = mol.AddConformer(conf, assignId=True)
    Chem.AssignStereochemistryFrom3D(mol, confId=cid, replaceExistingTags=True)
    mol.RemoveAllConformers()
    return mol


def _boltzmann(rel_kcal: Sequence[float], temperature: float) -> list[float]:
    from ..chem.conformers import boltzmann_weights

    return [float(w) for w in boltzmann_weights(list(rel_kcal), float(temperature))]


def _distinct_by_torsions(tm: TypedMolecule, positions: Sequence[np.ndarray], energies: Sequence[float],
                          tol_deg: float = 20.0, tol_kcal: float = 0.02) -> list[int]:
    """Indices of the conformers that differ from every earlier one in a backbone torsion (by more than ``tol_deg``)
    or in energy (by more than ``tol_kcal``). The search's RMSD pruning keeps copies of one conformer that differ only
    by a turned CF3 or CH3 group (the atoms are numbered, the structures are the same); this drops them."""
    from . import torsion_states as TS

    tors = TS.backbone_torsions(tm)
    na = tm.n_atoms
    angles = [TS.widest_angles(np.asarray(p, dtype=float), None, 1, na, tors)[:, 0] for p in positions]
    keep: list[int] = []
    for i, a in enumerate(angles):
        same = False
        for k in keep:
            d = np.abs((a - angles[k] + 180.0) % 360.0 - 180.0)
            if abs(float(energies[i]) - float(energies[k])) <= tol_kcal and (d.size == 0 or float(d.max()) <= tol_deg):
                same = True
                break
        if not same:
            keep.append(i)
    return keep


def conformer_ensemble(tm: TypedMolecule, n: int, *, temperature: float = 298.15, window_kcal: float = 3.0,
                       seed: int = 42, source: str | Path = "", by_torsions: bool = False) -> ConformerEnsemble:
    """Up to ``n`` distinct low-energy conformers of ``tm`` within ``window_kcal`` of the lowest, with their
    Boltzmann weights at ``temperature`` (SLAB-START-1).

    ``source`` "" (the default): QuantaBench's own conformer search (``chem.conformers.generate``: ETKDGv3 embedding,
    MMFF94s, RMSD pruning at 0.5 Å), with the same 30 embeddings and seed as ``forcefield.prepare_molecule``, so the
    first conformer is the one a single-conformer box copies. MMFF94s energies rank the conformers; the liquid's own
    force field may rank them otherwise (for perfluoroalkanes MMFF94s favours gauche-rich chains that OPLS-AA relaxes
    within the bulk NPT), so the ensemble diversifies the start rather than fixing the population.

    ``source`` a QuantaBench run folder (or one molecule's folder in it): the kept conformers of the molecule with the
    same structure (``<id>_summary.json`` and ``<id>_conformers.sdf``, ``chem.export``), refined by that run's method,
    with its relative energies (``QB_RelEnergy_kcal``), matched to ``tm``'s atoms by their bonds."""
    ref = _reference_mol(tm)
    n = max(1, int(n))
    if source:
        pos, rel, method, notes = read_run_conformers(source, ref, n, window_kcal)
        return ConformerEnsemble(pos, rel, _boltzmann(rel, temperature), method, str(source), float(window_kcal),
                                 float(temperature), notes)
    from ..chem import conformers as C

    cs = C.generate(ref, max_conformers=30, window_kcal=float(window_kcal), seed=int(seed), timeout_s=0)
    ids, e = list(cs.conf_ids), list(cs.energies_kcal)
    notes = list(cs.notes)
    if by_torsions:                          # CONF-START-1's automatic ensemble: no copies of one conformer
        keep = _distinct_by_torsions(tm, [cs.mol.GetConformer(i).GetPositions() for i in ids], e)
        if len(keep) < len(ids):
            notes.append(f"{len(ids) - len(keep)} of the search's {len(ids)} conformers repeat another one's backbone "
                         "torsions and energy (a turned end group) and were left out")
        ids, e = [ids[k] for k in keep], [e[k] for k in keep]
    ids, e = ids[:n], e[:n]
    rel = [float(x) - float(e[0]) for x in e]
    pos = [cs.mol.GetConformer(i).GetPositions() for i in ids]
    if len(ids) < n:
        notes.append(f"{len(ids)} distinct conformer{'s' if len(ids) != 1 else ''} within {window_kcal:g} kcal/mol "
                     f"(of {n} asked for)")
    method = (f"{cs.forcefield} energies (QuantaBench's conformer search, chem.conformers: ETKDGv3, {cs.n_embedded} "
              f"embedded, seed {seed}, RMSD 0.5 Å)")
    return ConformerEnsemble(pos, rel, _boltzmann(rel, temperature), method, "", float(window_kcal),
                             float(temperature), notes)


def read_run_conformers(folder: str | Path, ref, n: int, window_kcal: float
                        ) -> tuple[list[np.ndarray], list[float], str, list[str]]:
    """(coordinates in ``ref``'s atom order, relative energies kcal/mol, method, notes) of up to ``n`` conformers
    within ``window_kcal`` of a QuantaBench run folder's molecule with ``ref``'s structure (``conformer_ensemble``).

    The isomer is read from each conformer's coordinates, and one that is another stereoisomer is left out: a run whose
    SMILES leaves stereo open can hold several, and until FIX-18 ``build --ring-conformers thorough`` could turn a ring's
    stereocentre over when it forced the ring into a twist-boat. The mirror image of ``ref``'s isomer has the same
    energy and is the same liquid (STEREO-1), so such a conformer is reflected and kept, unless the file has it both
    ways round."""
    from rdkit import Chem

    from ..chem.conformers import _graph_only
    from .forcefield import smiles_from_3d

    folder = Path(folder).expanduser()
    if not folder.is_dir():
        raise ValueError(f"conformers from {folder}: no such folder")
    want = Chem.MolToSmiles(Chem.RemoveHs(ref))
    p, d = _run_molecule(folder, want)
    sdf = p.with_name(p.name[: -len("_summary.json")] + "_conformers.sdf")
    if not sdf.is_file():
        raise ValueError(f"conformers from {folder}: {sdf.name} is missing (the run kept no conformer file)")
    try:
        mols = list(Chem.SDMolSupplier(str(sdf), removeHs=False, sanitize=False))
    except OSError as exc:                                     # an empty file, or one that cannot be opened
        raise ValueError(f"conformers from {folder}: {sdf.name} cannot be read ({exc})") from exc
    gref = _graph_only(ref)
    rows, mirrored, others = [], [], 0

    def is_wanted(xyz: np.ndarray) -> bool:
        built = Chem.Mol(ref)                                  # the same graph, so its SMILES is the conformer's isomer
        conf = Chem.Conformer(ref.GetNumAtoms())
        for i, v in enumerate(xyz):
            conf.SetAtomPosition(i, [float(c) for c in v])
        built.AddConformer(conf, assignId=True)
        return smiles_from_3d(built) == want

    for m in mols:
        if m is None or m.GetNumAtoms() != ref.GetNumAtoms():
            continue
        match = _graph_only(m).GetSubstructMatch(gref)
        if len(match) != ref.GetNumAtoms():
            continue
        x = m.GetConformer().GetPositions()[list(match)]
        if m.HasProp("QB_RelEnergy_kcal"):
            e = float(m.GetProp("QB_RelEnergy_kcal"))
        elif m.HasProp("QB_Energy_eV"):
            e = float(m.GetProp("QB_Energy_eV")) * 23.060548
        else:
            continue
        if is_wanted(x):
            rows.append((e, x, _energy_level(m, d)))
        elif is_wanted(x * [-1.0, 1.0, 1.0]):
            mirrored.append((e, x * [-1.0, 1.0, 1.0], _energy_level(m, d)))
        else:
            others += 1
    new = [r for r in mirrored if not any(_same_shape(r, q) for q in rows)]
    rows += new
    if not rows:
        raise ValueError(f"conformers from {folder}: no conformer of {sdf.name} matches the molecule's atoms"
                         + (f" and stereo ({others} of another stereoisomer than {want})" if others else ""))
    rows.sort(key=lambda r: r[0])
    e0 = rows[0][0]
    kept = [r for r in rows if r[0] - e0 <= float(window_kcal)][: int(n)]
    notes = [f"{len(kept)} of the {len(rows)} conformers in {sdf.name} (within {window_kcal:g} kcal/mol, at most {n})"]
    if new:
        notes.append(f"{len(new)} of them {'was' if len(new) == 1 else 'were'} reflected: the file has "
                     f"{'its' if len(new) == 1 else 'their'} mirror image{'' if len(new) == 1 else 's'}, with the same energy")
    if others:
        notes.append(f"{others} more in that file {'is' if others == 1 else 'are'} another stereoisomer, left out")
    method = f"{kept[0][2]} (QuantaBench run {folder.name}, molecule {p.name[: -len('_summary.json')]})"
    return [r[1] for r in kept], [r[0] - e0 for r in kept], method, notes


def _same_shape(a: tuple, b: tuple, tol_kcal: float = 0.05, tol: float = 0.1) -> bool:
    """Whether two conformers (energy, coordinates, ...) of one molecule are the same: equal energies and equal sorted
    interatomic distances, which do not depend on which of two equivalent atoms has which number."""
    if abs(a[0] - b[0]) > tol_kcal:
        return False
    i, j = np.triu_indices(len(a[1]), 1)
    da, db = (np.sort(np.linalg.norm(x[i] - x[j], axis=1)) for x in (np.asarray(a[1]), np.asarray(b[1])))
    return bool(np.abs(da - db).max(initial=0.0) <= tol)


def _run_molecule(folder: Path, want: str) -> tuple[Path, dict]:
    """(``<id>_summary.json``, its content) of the run folder's molecule with the SMILES ``want``; without one, of the
    molecule that is ``want`` but for stereo its SMILES leaves open (``read_run_conformers`` looks at the isomers)."""
    from rdkit import Chem

    from .forcefield import open_stereo

    def flat(mol) -> str:
        mol = Chem.Mol(mol)
        Chem.RemoveStereochemistry(mol)
        return Chem.MolToSmiles(Chem.RemoveHs(mol))            # the H that marks an open C=N-H is written as an atom

    wanted, unmarked = flat(Chem.MolFromSmiles(want)), None
    for p in sorted(folder.glob("*_summary.json")) + sorted(folder.glob("*/*_summary.json")):
        try:
            d = json.loads(p.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        smi = d.get("smiles") or (d.get("input") or {}).get("smiles") or ""
        m = Chem.MolFromSmiles(smi) if smi else None
        if m is None or d.get("status", "ok") != "ok":
            continue
        if Chem.MolToSmiles(m) == want:
            return p, d
        if unmarked is None and flat(m) == wanted and open_stereo(m):
            unmarked = (p, d)
    if unmarked is None:
        raise ValueError(f"conformers from {folder}: no molecule {want} with status ok in its *_summary.json files")
    return unmarked


def _energy_level(m, summary: Mapping) -> str:
    """Where ``QB_RelEnergy_kcal`` of a run's conformer comes from, in words: the refinement, or the level that ranked
    the refined conformers afterwards (``chem.rank``; the coordinates stay the refinement's)."""
    how = (m.GetProp("QB_Method") if m.HasProp("QB_Method") else summary.get("method", "")) or "the run method"
    if not m.HasProp("QB_RankLevel"):
        return f"{how} energies"
    level, rank = m.GetProp("QB_RankLevel"), summary.get("rank") or {}
    name = str(rank.get("label") or level) if rank.get("level", level) == level else level
    if level == "qm" and (summary.get("qm") or {}).get("task") == "optimize":
        return f"{name} energies at geometries of its own, {how} coordinates"
    return f"{name} energies on {how} geometries"


def find_packmol() -> str | None:
    from ..chem import external

    info = external.find_program("packmol", version=False)
    return None if info is None or info.via_wsl else info.path


def pack_packmol(tm: TypedMolecule, n: int, box: Sequence[float], tolerance: float, seed: int, work: Path,
                 packmol: str, timeout: float = 3600.0, shapes: Sequence[np.ndarray] | None = None,
                 counts: Sequence[int] | None = None) -> np.ndarray:
    """``n`` copies packed by Packmol (Martínez et al., J. Comput. Chem. 2009, 30, 2157) inside ``box``, kept
    ``tolerance``/2 from every face so that images across the periodic boundaries are also ``tolerance`` apart.
    ``shapes`` and ``counts`` (SLAB-START-1): several conformers, ``counts[k]`` copies of ``shapes[k]`` (one Packmol
    structure each; the output has them in that order)."""
    work.mkdir(parents=True, exist_ok=True)
    m = tolerance / 2.0
    inside = f"  inside box {m:.4f} {m:.4f} {m:.4f} {box[0] - m:.4f} {box[1] - m:.4f} {box[2] - m:.4f}\nend structure\n"
    blocks = []
    if shapes is None:
        shapes, counts, names = [tm.positions], [n], ["molecule.xyz"]
    else:
        names = [f"molecule_{k + 1}.xyz" for k in range(len(shapes))]
    for name, pos, count in zip(names, shapes, counts):
        if not count:
            continue
        lines = [str(tm.n_atoms), tm.name]
        lines += [f"{e} {x:.6f} {y:.6f} {z:.6f}" for e, (x, y, z) in zip(tm.elements, pos)]
        (work / name).write_text("\n".join(lines) + "\n", encoding="utf-8")
        blocks.append(f"structure {name}\n  number {int(count)}\n" + inside)
    inp = f"tolerance {tolerance:g}\nfiletype xyz\noutput packed.xyz\nseed {seed}\n\n" + "\n".join(blocks)
    (work / "packmol.inp").write_text(inp, encoding="utf-8")
    with open(work / "packmol.inp", encoding="utf-8") as fin, open(work / "packmol.log", "w", encoding="utf-8") as log:
        cp = subprocess.run([packmol], stdin=fin, stdout=log, stderr=subprocess.STDOUT, cwd=work,  # noqa: S603
                            timeout=timeout)
    out = work / "packed.xyz"
    text = (work / "packmol.log").read_text(encoding="utf-8", errors="replace")
    if not out.is_file() or "Success!" not in text:
        tail = "\n".join(text.strip().splitlines()[-8:])
        raise RuntimeError(f"Packmol did not converge (exit {cp.returncode}); see {work / 'packmol.log'}:\n{tail}")
    rows = out.read_text(encoding="utf-8").splitlines()[2:2 + n * tm.n_atoms]
    return np.array([[float(v) for v in r.split()[1:4]] for r in rows])


def min_contact(positions: np.ndarray, n_atoms_per_mol: int, box: Sequence[float]) -> float:
    """Closest distance (Å) between atoms of different molecules, periodic in all three directions."""
    from scipy.spatial import cKDTree

    b = np.asarray(box, dtype=float)
    p = np.mod(positions, b)
    tree = cKDTree(p, boxsize=b)
    mol = np.arange(len(p)) // n_atoms_per_mol
    pairs = tree.query_pairs(4.0, output_type="ndarray")
    if len(pairs) == 0:
        return math.inf
    pairs = pairs[mol[pairs[:, 0]] != mol[pairs[:, 1]]]
    if len(pairs) == 0:
        return math.inf
    d = p[pairs[:, 0]] - p[pairs[:, 1]]
    d -= b * np.round(d / b)
    return float(np.sqrt((d * d).sum(axis=1)).min())


# ------------------------------------------------------------------------------------------------ writers
def _g(x: float) -> str:
    return f"{float(x):.10g}"


def _coeff_text(style: str, coeffs: Sequence[float]) -> str:
    """Coefficients as LAMMPS reads them: integers where the style wants integers."""
    c = list(coeffs)
    if style == "fourier":                       # m K1 n1 d1 [K2 n2 d2 ...]
        if len(c) % 3:
            raise ValueError(f"fourier coefficients come in (K, n, d) triples, got {len(c)}")
        return f"{len(c) // 3} " + " ".join(f"{_g(c[i])} {int(round(c[i + 1]))} {_g(c[i + 2])}"
                                             for i in range(0, len(c), 3))
    if style == "cvff":                          # K d n
        return f"{_g(c[0])} {int(round(c[1]))} {int(round(c[2]))}"
    return " ".join(_g(v) for v in c)


def _type_maps(tm: TypedMolecule) -> dict[str, dict[str, int]]:
    return {"atom": {k: i + 1 for i, k in enumerate(tm.lj_types)},
            "bond": {k: i + 1 for i, k in enumerate(tm.bond_types)},
            "angle": {k: i + 1 for i, k in enumerate(tm.angle_types)},
            "dihedral": {k: i + 1 for i, k in enumerate(tm.dihedral_types)},
            "improper": {k: i + 1 for i, k in enumerate(tm.improper_types)}}


def write_data(path: Path, tm: TypedMolecule, positions: np.ndarray, n_mol: int, box: Sequence[float],
               title: str) -> dict[str, int]:
    """LAMMPS data file (atom_style full) of ``n_mol`` copies; returns the section counts."""
    maps = _type_maps(tm)
    na = tm.n_atoms
    counts = {"atoms": n_mol * na, "bonds": n_mol * len(tm.bonds), "angles": n_mol * len(tm.angles),
              "dihedrals": n_mol * len(tm.dihedrals), "impropers": n_mol * len(tm.impropers)}
    head = [f"{title} (QuantaBench {__version__}; atom_style full, units real)", ""]
    head += [f"{counts[k]} {k}" for k in ("atoms", "bonds", "angles", "dihedrals", "impropers")]
    head += [""]
    for kind in ("atom", "bond", "angle", "dihedral", "improper"):
        if maps[kind]:
            head.append(f"{len(maps[kind])} {kind} types")
    head += ["", f"0.0 {box[0]:.8f} xlo xhi", f"0.0 {box[1]:.8f} ylo yhi", f"0.0 {box[2]:.8f} zlo zhi", "",
             "Masses", ""]
    head += [f"{maps['atom'][k]} {t.mass:.5f} # {k}" for k, t in tm.lj_types.items()]
    out = ["\n".join(head), "", "Atoms # full", ""]
    rows = []
    q = tm.charges
    types = [maps["atom"][t] for t in tm.atom_types]
    for m in range(n_mol):
        for a in range(na):
            i = m * na + a
            x, y, z = positions[i]
            rows.append(f"{i + 1} {m + 1} {types[a]} {q[a]:.8f} {x:.6f} {y:.6f} {z:.6f} 0 0 0")
    out.append("\n".join(rows))
    for sec, terms, kind, k in (("Bonds", tm.bonds, "bond", 2), ("Angles", tm.angles, "angle", 3),
                                ("Dihedrals", tm.dihedrals, "dihedral", 4), ("Impropers", tm.impropers, "improper", 4)):
        if not terms:
            continue
        rows = []
        c = 0
        for m in range(n_mol):
            off = m * na + 1
            for t in terms:
                c += 1
                rows.append(f"{c} {maps[kind][t[k]]} " + " ".join(str(off + i) for i in t[:k]))
        out += ["", sec, "", "\n".join(rows)]
    path.write_text("\n".join(out) + "\n", encoding="utf-8")
    return counts


def _ff_choice_comments(tm: TypedMolecule) -> list[str]:
    """ff.params comment lines: the force field requested and used, and its options (FF-1b)."""
    out = []
    c = tm.ff_choice
    if c:
        req = f"default ({c.get('default', '')})" if c.get("requested") == "default" else c.get("requested")
        out.append(f"# Force field used: {c.get('used', tm.forcefield)} (requested: {req}"
                   + (f"; chosen automatically: {c.get('reason', '')}" if c.get("automatic") else "") + ").")
    if "fccf_torsion" in tm.options:
        out.append(f"# Option fccf_torsion = {tm.options['fccf_torsion']} (F-C-C-F torsion; "
                   f"{tm.options.get('fccf_dihedrals', 0)} per molecule).")
    if "ether_torsions" in tm.options:
        out.append(f"# Option ether_torsions = {tm.options['ether_torsions']} (torsions beside a perfluoroether O; "
                   f"{tm.options.get('ether_dihedrals', 0)} per molecule).")
    out += [f"# {x}" for x in RT.lines(tm)]
    if tm.forcefield == "oplsaa-any":                       # FF-PIPE: the grade travels with the parameters
        from . import ff_any

        out += [f"# {x}" for x in ff_any.grade_lines(tm)]
    if tm.options.get("ligpargen"):                         # where the parameters came from, with LigParGen's own header line
        from . import ligpargen as LPG

        out += [f"# {x}" for x in LPG.comparison_lines(tm)]
    out += [f"# Override: {k}: {override_text(v)}." for k, v in tm.overrides.items()]
    return [_ascii(x) for x in out]


def override_text(rec: Mapping) -> str:
    """One overridden parameter in words (README.txt, ff.params): ``TypedMolecule.overrides``' records."""
    if "epsilon" in rec:
        what = f"epsilon {rec['epsilon']:.6g} kcal/mol, sigma {rec['sigma']:.6g} A"
    elif "charge" in rec:
        new, was = ((x if isinstance(x, (list, tuple)) else [x]) for x in (rec["charge"], rec["was"]))      # a list: md.ring_types
        what = ", ".join(f"{a:+.6g} e (was {b:+.6g})" for a, b in zip(new, was))
    elif "charges" in rec:
        what = " ".join(f"{q:+.4f}" for q in rec["charges"]) + " e, in atom order"
    else:
        what = f"{rec.get('style', '')} " + " ".join(f"{c:.6g}" for c in rec.get("coeffs", []))
    return f"{what}; {rec.get('source', '')}"


def write_ff_params(path: Path, tm: TypedMolecule) -> None:
    maps = _type_maps(tm)
    L = [f"# Force-field coefficients for {tm.name}: {tm.label}",
         f"# QuantaBench {__version__}. Units real (kcal/mol, Å, degrees). Sources: README.txt and liquid_setup.json.",
         f"# Mixing: {tm.mixing} (pair_modify in the inputs); 1-4 scaling LJ {tm.special_lj[2]:g}, "
         f"Coulomb {tm.special_coul[2]:.6g} (special_bonds).", *_ff_choice_comments(tm), ""]
    for k, t in tm.lj_types.items():
        L.append(f"pair_coeff {maps['atom'][k]} {maps['atom'][k]} {_g(t.epsilon)} {_g(t.sigma)}  # {k} {t.element}")
    for kind, types in (("bond", tm.bond_types), ("angle", tm.angle_types), ("dihedral", tm.dihedral_types),
                        ("improper", tm.improper_types)):
        if types:
            L.append("")
        for k, t in types.items():
            L.append(f"{kind}_coeff {maps[kind][k]} {_coeff_text(t.style, t.coeffs)}  # {k}")
    path.write_text("\n".join(L) + "\n", encoding="utf-8")


def _styles(tm: TypedMolecule, cfg: LiquidSlabConfig, stage: str) -> list[str]:
    kind, _rc = parse_dispersion(cfg.dispersion)
    L = ["units           real", "atom_style      full", "boundary        p p p"]
    for kind_t, terms in (("bond", tm.bonds), ("angle", tm.angles), ("dihedral", tm.dihedrals),
                          ("improper", tm.impropers)):
        if terms:
            L.append(f"{kind_t}_style{' ' * (10 - len(kind_t))}{tm.styles[kind_t]}")
    lj, cl = tm.special_lj, tm.special_coul
    L.append(f"special_bonds   lj {lj[0]:g} {lj[1]:g} {lj[2]:.10g} coul {cl[0]:g} {cl[1]:g} {cl[2]:.10g}")
    if kind == "ewald":
        L.append("pair_style      lj/long/coul/long long long ${rc}")
        L.append(f"pair_modify     mix {tm.mixing}")
    else:
        L.append("pair_style      lj/cut/coul/long ${rc}")
        if stage == "bulk":
            L.append(f"pair_modify     mix {tm.mixing} tail yes    # homogeneous bulk: the LJ tail correction is valid")
        else:
            L.append(f"pair_modify     mix {tm.mixing}             # NO tail correction: it assumes a uniform density")
    return L


def _kspace(tm: TypedMolecule, cfg: LiquidSlabConfig) -> list[str]:
    """kspace_style and kspace_modify lines; after read_data (the dispersion mesh is computed from the box)."""
    kind, _rc = parse_dispersion(cfg.dispersion)
    if kind != "ewald":
        L = ["kspace_style    pppm ${kacc}"]
        if _uses_coul_mesh(tm, cfg):
            L += coul_mesh_vars(tm) + coul_mesh_lines()
        return L
    L = ["kspace_style    pppm/disp ${kacc}"]
    if cfg.disp_grid == "accuracy":
        L += ["# dispersion: LAMMPS picks G and the mesh from these two accuracies (kcal/mol/A). Its error estimate",
              "# assumes a uniform density: for a slab, half vacuum, keep them tight (md.long_range; at LAMMPS'",
              "# Howto_dispersion values, 1e-4 / 2e-3, it gave pilot A's slab a 2 x 2 x 8 mesh, sigma 1.2 mN/m low)",
              f"kspace_modify   force/disp/real {cfg.disp_real_accuracy:g} force/disp/kspace {cfg.disp_kspace_accuracy:g}"]
    else:
        g, h = float(cfg.disp_gewald), float(cfg.disp_spacing)
        L += [f"variable disp_g         index {g:.6g}      # 1/A, dispersion Ewald splitting (G*rc = {g * cfg.cutoff:.3g})",
              f"variable disp_h         index {h:.6g}      # A, largest dispersion-mesh spacing (h*G = {h * g:.3g})",
              "# dispersion set explicitly, not from LAMMPS' error estimate (which assumes a uniform density and",
              "# gave pilot A's slab a 2 x 2 x 8 mesh, sigma 1.36 mN/m too low): G from the cutoff, the mesh from the box.",
              f"kspace_modify   gewald/disp ${{disp_g}} order/disp {LR.DISP_ORDER}",
              *disp_mesh_lines()]
    if tm.mixing == "arithmetic":
        L.append("kspace_modify   mix/disp geom    # Lorentz-Berthelot in real space, geometric in k-space (LAMMPS "
                 "Howto_dispersion)")
    return L


def disp_mesh_lines() -> list[str]:
    """The dispersion mesh from the current box: ceil(L / disp_h) per direction (LAMMPS immediate variables)."""
    return ["kspace_modify   mesh/disp $(ceil(lx/v_disp_h):%.0f) $(ceil(ly/v_disp_h):%.0f) $(ceil(lz/v_disp_h):%.0f)"]


def _uses_disp_mesh(cfg: LiquidSlabConfig) -> bool:
    return parse_dispersion(cfg.dispersion)[0] == "ewald" and cfg.disp_grid != "accuracy"


def mean_q2(tm) -> float:
    """The molecule's mean squared atomic charge (e²): Σq² / atoms, the same for the whole liquid."""
    q = getattr(tm, "charges", None)
    if q is None or not len(q):
        return 0.0
    return float(sum(float(x) * float(x) for x in q)) / len(q)


def _uses_coul_mesh(tm, cfg: LiquidSlabConfig) -> bool:
    """Plain pppm (a cutoff variant) with the isotropic Coulomb mesh rule (MD-LR-2): not for ``coul_grid="accuracy"``
    nor an uncharged molecule (LAMMPS needs no rule there)."""
    acc = getattr(cfg, "kspace_accuracy", None)
    return (parse_dispersion(cfg.dispersion)[0] != "ewald" and getattr(cfg, "coul_grid", "spacing") != "accuracy"
            and mean_q2(tm) > 0.0 and (acc is None or float(acc) < 1.0e-3))


def coul_mesh_vars(tm) -> list[str]:
    """The variables of the Coulomb mesh rule: the molecule's mean squared charge, the bound on h·G, and G as LAMMPS'
    own first estimate for the accuracy ``kacc`` at ``rc`` in the current box (``md.long_range.coulomb_gewald``, evaluated where it
    is used)."""
    return [f"variable coul_q2        index {mean_q2(tm):.8g}      # e^2, mean squared atomic charge (sum q^2 / atoms)",
            f"variable coul_hg        index {LR.COUL_H_G:g}         # largest Coulomb-mesh spacing x G, every direction",
            "# Coulomb mesh set explicitly (MD-LR-2): plain pppm's own choice is about 1.5x coarser along a slab box's z",
            "# (its error estimate assumes a uniform density; pilot C's sigma read 2.37 mN/m high). G: LAMMPS' first",
            "# estimate for the Coulomb accuracy kacc (real-space error at rc), pinned; mesh: one spacing h <= coul_hg / G,",
            "# from the box.",
            "variable coul_g         equal sqrt(-ln(${kacc}*sqrt(${rc}*vol/atoms)/(2.0*v_coul_q2)))/${rc}",
            "variable coul_h         equal v_coul_hg/v_coul_g"]


def coul_mesh_lines() -> list[str]:
    """G and the Coulomb mesh from the current box (LAMMPS immediate variables): again after the slab's box opens."""
    return ["kspace_modify   gewald $(v_coul_g:%.8f) mesh $(ceil(lx/v_coul_h):%.0f) $(ceil(ly/v_coul_h):%.0f) "
            "$(ceil(lz/v_coul_h):%.0f)"]


def _ascii(text: str) -> str:
    """Comment text for the LAMMPS inputs in ASCII (Å, ≤, σ, · spelled out)."""
    for a, b in (("Å", "A"), ("≤", "<="), ("σ", "sigma"), ("·", "*"), ("⁻⁶", "^-6"), ("±", "+-")):
        text = text.replace(a, b)
    return text


def _header(tm: TypedMolecule, cfg: LiquidSlabConfig, what: str) -> list[str]:
    return [f"# QuantaBench {__version__}: {what}",
            f"# {tm.name} ({tm.smiles}), {tm.label}",
            f"# dispersion variant '{cfg.dispersion}': {_ascii(LR.describe(cfg.long_range))}.",
            f"# Generated {datetime.now():%Y-%m-%d %H:%M}; see README.txt.",
            "# Override any 'index' variable on the command line, e.g.  -var production_ns 2", ""]


def _variables(cfg: LiquidSlabConfig) -> list[str]:
    return [f"variable T              index {cfg.temperature:g}       # K",
            f"variable P              index {cfg.pressure_atm:g}          # atm",
            f"variable dt             index {cfg.timestep:g}          # fs",
            f"variable rc             index {cfg.cutoff:g}         # Å, LJ cutoff (screening length), real space",
            f"variable kacc           index {cfg.kspace_accuracy:g}        # Coulomb PPPM, relative accuracy",
            f"variable seed           index {cfg.seed}",
            f"variable tdamp          index {cfg.tdamp:g}",
            f"variable pdamp          index {cfg.pdamp:g}",
            f"variable thermo_every   index {cfg.thermo_every}",
            f"variable pause_every    index {cfg.pause_every}       # steps between the checks for a STOP file"]


# ------------------------------------------------------------------------------------- pauses and segments (SIM-1)
def pause_lines() -> list[str]:
    """``fix halt`` on a file named STOP in the run folder (``quantabench-cli md pause``): the running ``run`` ends at
    the next multiple of ``pause_every`` steps, and the check after it (``pause_check``) writes the checkpoint."""
    return ["# --- pause (SIM-1): a file named STOP here (quantabench-cli md pause) ends the current run at the next",
            "# multiple of pause_every steps; the input then writes a checkpoint and stops, and md resume continues ---",
            "variable        qb_stop equal is_file(STOP)",
            "fix             qb_halt all halt ${pause_every} v_qb_stop != 0 error soft", ""]


def pause_check(part: str, end_var: str) -> str:
    """After a ``run ... upto``: a run that stopped before its end step was halted (STOP, or a ``timer timeout``), so
    write the pause checkpoint (a binary restart for this machine and build, a data file with velocities for any
    other) and stop with ``QB_PAUSED <part> step N``; the supervisor resumes from it."""
    return (f'if "$(step) < ${{{end_var}}}" then "write_restart {part}.pause.restart" '
            f'"write_data {part}.pause.data nocoeff" "print \'QB_PAUSED {part} step $(step)\'" "quit 0"')


def _steps(x: float) -> int:
    """LAMMPS' round() (half away from zero) of a positive step count."""
    return int(math.floor(float(x) + 0.5))


# ------------------------------------------------------------------------------------- the lattice start's compression
#: The largest fraction of its length by which one LAMMPS ``run`` of a lattice start's compression shrinks a box edge
#: (``compress_chunks``). PPPM sets the margin of its grid for atoms that leave their box between two neighbor-list
#: builds (half the neighbor skin, counted in grid points) when a run starts, and ``fix deform`` then shrinks the box
#: under that margin: after a shrink by a fraction s it covers only (1 - s) of the half skin. One 50 ps run from 49.5 to
#: 32.2 Å (100 C6F14) stopped with "Out of range atoms - cannot compute PPPM" at 34.7 Å, the box 30 % smaller
#: (2026-12-06); five runs along the same path (the last one shrinking it by 9.6 %) went through. Each run sets PPPM
#: up again.
COMPRESS_MAX_SHRINK = 0.05


def compress_chunks(start: Sequence[float], target: Sequence[float],
                    max_shrink: float = COMPRESS_MAX_SHRINK) -> list[tuple[float, float, float]]:
    """The box (Å, every edge from 0) at the end of each run of a lattice start's compression from ``start`` (the
    packed box) to ``target``: evenly spaced points of the straight line between them, the last exactly ``target``.
    The runs share the stage's steps equally, so they pass these boxes at the steps one ``fix deform`` run over the
    whole stage would. As few runs as keep each one's shrink of every edge within ``max_shrink`` of that edge's
    length at the run's start (the last run's shrink is the largest); one run when no edge shrinks."""
    a = [float(x) for x in start]
    b = [float(x) for x in target]
    if len(a) != 3 or len(b) != 3 or min(a + b) <= 0.0:
        raise ValueError(f"compression from {list(start)} to {list(target)}: three positive box edges each")
    if not 0.0 < float(max_shrink) < 1.0:
        raise ValueError(f"max_shrink {max_shrink}: between 0 and 1")
    s = float(max_shrink)
    # n runs: the last goes from l1 + d to l1 (d = (l0 - l1) / n) and shrinks the edge by d / (l1 + d) <= s
    n = max([1] + [math.ceil((l0 - l1) * (1.0 - s) / (s * l1) - 1e-9) for l0, l1 in zip(a, b) if l0 > l1])
    return [tuple(l0 + (l1 - l0) * k / n for l0, l1 in zip(a, b)) for k in range(1, n)] + [(b[0], b[1], b[2])]


def deform_line(box: Sequence[float]) -> str:
    """The ``fix squeeze`` (``fix deform ... remap x``) of one compression run to ``box`` (Å, every edge from 0)."""
    return (f"fix             squeeze all deform 1 x final 0.0 {box[0]:.6f} y final 0.0 {box[1]:.6f} "
            f"z final 0.0 {box[2]:.6f} remap x")


def _compress_boxes(compress_from: Sequence[float] | None,
                    compress_to: Sequence[float] | None) -> list[tuple[float, float, float]]:
    """``compress_chunks`` of a lattice start (``compress_to`` given), else []."""
    if not compress_to:
        return []
    if compress_from is None:
        raise ValueError("a lattice start's compression needs the packed box it starts from (compress_from)")
    return compress_chunks(compress_from, compress_to)


def _bulk_stage_vars(compress: int, anneal: bool = False) -> list[str]:
    """The bulk's step variables. ``compress``: the lattice start's compression runs (0: none; ``compress_chunks``),
    each ending at ``compress_end_<k>`` and the last at ``compress_end``."""
    n = int(compress)
    before = "v_compress_end" if compress else "v_warmup_end"
    L = ["variable warmup_steps   equal round(v_warmup_ps*1000/(0.5*v_dt))",
         "variable compress_steps equal round(v_compress_ps*1000/v_dt)" if compress else None,
         "variable anneal_steps   equal round(v_anneal_ps*1000/v_dt)" if anneal else None,
         "variable cool_steps     equal round(v_cool_ps*1000/v_dt)" if anneal else None,
         "variable bulk_steps     equal round(v_bulk_ns*1000000/v_dt)",
         "# the end step of each stage (the step counter starts at 0 after the minimization; runs go 'upto' them)",
         "variable warmup_end     equal v_warmup_steps",
         "variable compress_end   equal v_warmup_end+v_compress_steps" if compress else None,
         *([f"# the compression's {n} runs: each takes 1/{n} of its steps"] if n > 1 else []),
         *[f"variable {f'compress_end_{k}':<14} equal v_warmup_end+round({k}*v_compress_steps/{n})"
           for k in range(1, n)],
         f"variable anneal_end     equal {before}+v_anneal_steps" if anneal else None,
         "variable cool_end       equal v_anneal_end+v_cool_steps" if anneal else None,
         f"variable npt_end        equal {'v_cool_end' if anneal else before}+v_bulk_steps", ""]
    return [x for x in L if x is not None]


def _anneal_vars(cfg: LiquidSlabConfig) -> list[str]:
    """The melt-and-cool's variables (SLAB-START-1), none without one."""
    if not cfg.anneal:
        return []
    return [f"variable T_anneal       index {float(cfg.anneal_temperature):g}       # K, melt-and-cool (NVT)",
            f"variable anneal_ps      index {cfg.anneal_ps:g}",
            f"variable cool_ps        index {cfg.cool_ps:g}"]


def _bulk_thermo() -> list[str]:
    return ["variable        rho equal density",
            "thermo_style    custom step time temp press pe ke etotal density lx ly lz",
            "thermo          ${thermo_every}", "thermo_modify   flush yes", ""]


# ------------------------------------------------------------------------------------- the blow-up guard (LAMMPS)
GUARD_KT = 0.0019872043          # kcal/mol/K
#: LAMMPS' own backstop on the potential energy's size, in kT per atom at the run's highest temperature (Brandon,
#: 2026-12-02): far above any liquid's energy, so it stops only a run that blew up and that the run supervisor does
#: not watch (``lmp -in in.bulk`` started by hand); the supervisor's check of the jump (``md.guard``) stays the guard
GUARD_PE_BACKSTOP_KT = 1.0e4


def guard_lines(cfg: LiquidSlabConfig, warmup: bool = False) -> list[str]:
    """The blow-up guard of a LAMMPS input (``LiquidSlabConfig.guard``): every thermo_every steps ``fix halt`` ends the
    run when the temperature leaves qb_lo..qb_g_thi x the thermostat's target ``v_qb_target`` (set per stage), and
    ``guard_check`` after the run stops with QB_ERROR. The potential energy's jump from the row before is the run
    supervisor's check, from the log (``md.guard.ThermoGuard``, GUARD-2: an input cannot keep the row before, and a
    bound on the energy's size, as SLAB-START-1 had at ``guard_pe_kt``, stops a liquid whose energy is large, not one
    that blew up). The input keeps only a loose backstop on the size, ``GUARD_PE_BACKSTOP_KT`` kT per atom at the run's
    highest temperature, for a run started by hand without the supervisor.
    After the minimization: a minimized box has no temperature. ``warmup``: the bulk's warm-up follows, where a
    minimized structure takes up to half its kinetic energy into the potential, so the lower bound qb_lo is 0 until
    ``guard_after_warmup``."""
    if not cfg.guard:
        return []
    lo, hi = (float(x) for x in cfg.guard_t_band)
    tmax = max(float(cfg.temperature), float(cfg.anneal_temperature or 0.0))
    return ["# --- blow-up guard: every thermo_every steps T within qb_g_tlo..qb_g_thi x the thermostat's target, else",
            "# the run ends and stops with QB_ERROR (md liquid-slab --no-guard); the run supervisor checks the",
            f"# potential energy's jump between thermo rows (at most {float(cfg.guard_pe_kt):g} kT per atom), from the "
            "log; |pe| over qb_g_pe_max kT per atom stops even a run started by hand ---",
            f"variable qb_g_tlo        index {lo:g}",
            f"variable qb_g_thi        index {hi:g}",
            f"variable qb_g_pe_max     index {GUARD_PE_BACKSTOP_KT:g}    # kT per atom: a backstop, far above a liquid's",
            f"variable qb_g_tmax       index {tmax:g}    # K: the backstop's temperature",
            "variable        qb_target equal ${T}",
            "variable        qb_lo equal 0" if warmup else "variable        qb_lo equal ${qb_g_tlo}",
            "variable        qb_bad equal (temp<v_qb_lo*v_qb_target)||(temp>v_qb_g_thi*v_qb_target)||"
            f"(abs(pe)>v_qb_g_pe_max*atoms*{GUARD_KT}*v_qb_g_tmax)",
            "fix             qb_guard all halt ${thermo_every} v_qb_bad > 0.5 error soft", ""]


def guard_after_warmup(cfg: LiquidSlabConfig) -> list[str]:
    """The guard's lower temperature bound from the end of the warm-up on."""
    return ["variable        qb_lo equal ${qb_g_tlo}"] if cfg.guard else []


def guard_target(cfg: LiquidSlabConfig, expr: str) -> list[str]:
    """``variable qb_target equal expr``: the thermostat's target the guard compares with in the stage that follows."""
    return [f"variable        qb_target equal {expr}"] if cfg.guard else []


def guard_check(cfg: LiquidSlabConfig) -> list[str]:
    """After a run: stop with QB_ERROR when the guard ended it (before the pause check, which would take it for a
    pause)."""
    if not cfg.guard:
        return []
    return ['if "${qb_bad} > 0.5" then "print \'QB_ERROR: blow-up guard: T $(temp:%.5g) K against a thermostat target '
            "of $(v_qb_target:%.5g) K, pe $(pe:%.6g) kcal/mol at step $(step)'\" \"quit 3\""]


def guard_bulk_end(cfg: LiquidSlabConfig, rho_ref: float | None) -> list[str]:
    """Before ``bulk_final.data``: refuse a bulk whose temperature or density is far off (``guard_bulk_*_band``)."""
    if not cfg.guard:
        return []
    tlo, thi = (float(x) for x in cfg.guard_bulk_t_band)
    cond = [f"$(temp) < $(v_T*{tlo:g})", f"$(temp) > $(v_T*{thi:g})"]
    if rho_ref:
        rlo, rhi = (float(x) for x in cfg.guard_bulk_rho_band)
        cond += [f"$(density) < {rlo * float(rho_ref):.6g}", f"$(density) > {rhi * float(rho_ref):.6g}"]
    return [f"# the bulk's end (blow-up guard): T within {tlo:g}-{thi:g} x T"
            + (f", density within {float(cfg.guard_bulk_rho_band[0]):g}-{float(cfg.guard_bulk_rho_band[1]):g} x the "
               f"packing density {float(rho_ref):.4g} g/cm3" if rho_ref else "") + ", or no bulk_final.data",
            f'if "{" || ".join(cond)}" then "print \'QB_ERROR: blow-up guard: the bulk end at T $(temp:%.5g) K and '
            "$(density:%.5g) g/cm3 is far off: not handed to the slab'\" \"quit 3\""]


def _compress_lines(cfg: LiquidSlabConfig, boxes: Sequence[Sequence[float]], *, fresh: bool) -> list[str]:
    """A lattice start's NVT compression: one ``fix deform`` run to each box of ``boxes`` (``compress_chunks``), each
    run ending at its share of the steps (``compress_end_<k>``, the last at ``compress_end``) and set up anew, so
    PPPM's grid margins follow the box. A resumed segment (not ``fresh``) skips the runs that ended before its step;
    the one it resumes in goes on from the checkpoint's box (on the same straight path) to that run's box."""
    def skip(end_var: str, label: str) -> list[str]:
        return [] if fresh else [f'if "$(step) >= ${{{end_var}}}" then "jump SELF {label}"']

    n = len(boxes)
    L = ["# --- 3. lattice start: NVT compression to the estimated liquid density (fix deform) ---"]
    if n > 1:
        L += [f"# in {n} runs along one straight path: each run sets PPPM up again for its box (one run that",
              "# shrank a box by 30% put an atom out of PPPM's range; here no run shrinks an edge by more than "
              f"{COMPRESS_MAX_SHRINK:.0%})"]
    L += [*skip("compress_end", "qb_after_compress"),
          "fix             nvt all nvt temp ${T} ${T} ${tdamp}"]
    for k, box in enumerate(boxes, start=1):
        end = "compress_end" if k == n else f"compress_end_{k}"
        if k < n:
            L += skip(end, f"qb_after_compress_{k}")
        L += [deform_line(box),
              f"run             ${{{end}}} upto",
              *guard_check(cfg),
              pause_check("bulk", end),
              "unfix           squeeze"]
        if k < n and not fresh:
            L.append(f"label           qb_after_compress_{k}")
    L.append("unfix           nvt")
    return L


def _bulk_stages(cfg: LiquidSlabConfig, boxes: Sequence[Sequence[float]], *, fresh: bool,
                 rho_ref: float | None = None) -> list[str]:
    """The bulk's stages after the minimization. ``boxes``: a lattice start's compression (``compress_chunks``; empty:
    none). ``fresh``: from step 0 (velocities created, outputs started); else a resume input: each stage is skipped
    when the checkpoint's step is already past its end, and the outputs are appended to. ``rho_ref``: the packing
    density, for the blow-up guard's check of the bulk's end."""
    def skip(end_var: str, label: str) -> list[str]:
        return [] if fresh else [f'if "$(step) >= ${{{end_var}}}" then "jump SELF {label}"']

    L = [*guard_lines(cfg, warmup=True), "# --- 2. warm-up: NVT at half the time step ---",
         *skip("warmup_end", "qb_after_warmup")]
    if fresh:
        L.append("velocity        all create ${T} ${seed} dist gaussian mom yes rot yes")
    L += ["timestep        $(0.5*v_dt)",
          "fix             warm all nvt temp ${T} ${T} 50.0",
          "run             ${warmup_end} upto",
          *guard_check(cfg),
          pause_check("bulk", "warmup_end"),
          "unfix           warm"]
    if not fresh:
        L.append("label           qb_after_warmup")
    L += ["timestep        ${dt}", *guard_after_warmup(cfg), ""]
    if boxes:
        L += _compress_lines(cfg, boxes, fresh=fresh)
        if not fresh:
            L.append("label           qb_after_compress")
        L.append("")
    if cfg.anneal:
        L += ["# --- melt-and-cool (SLAB-START-1): NVT at T_anneal at the liquid density, then a linear cool to T, so",
              "# nothing of the start's order is left before the NPT; 'start'/'stop' keep the ramp of fix nvt on its",
              "# whole stage when a resumed segment continues it ---",
              *skip("anneal_end", "qb_after_anneal"),
              *guard_target(cfg, "${T_anneal}"),
              "fix             hot all nvt temp ${T_anneal} ${T_anneal} ${tdamp}",
              "run             ${anneal_end} upto",
              *guard_check(cfg),
              pause_check("bulk", "anneal_end"),
              "unfix           hot"]
        if not fresh:
            L.append("label           qb_after_anneal")
        L += [*skip("cool_end", "qb_after_cool"),
              *guard_target(cfg, "${T_anneal}+(${T}-${T_anneal})*(step-${anneal_end})/(${cool_end}-${anneal_end})"),
              "fix             cool all nvt temp ${T_anneal} ${T} ${tdamp}",
              "run             ${cool_end} upto start ${anneal_end} stop ${cool_end}",
              *guard_check(cfg),
              pause_check("bulk", "cool_end"),
              "unfix           cool"]
        if not fresh:
            L.append("label           qb_after_cool")
        L.append("")
    L += ["# --- NPT: Nosé-Hoover thermostat and barostat, isotropic (the box keeps its shape) ---",
          *skip("npt_end", "qb_after_npt"),
          *guard_target(cfg, "${T}"),
          "fix             npt all npt temp ${T} ${T} ${tdamp} iso ${P} ${P} ${pdamp}",
          "variable        vol equal vol",
          "variable        lxv equal lx",
          "variable        lyv equal ly",
          "variable        lzv equal lz",
          "variable        pev equal pe",
          "# every 1 ps: averages of 10 samples 100 steps apart (density g/cm3, volume A3, box A, pe kcal/mol)",
          "fix             rhoavg all ave/time 100 10 1000 v_rho v_vol v_lxv v_lyv v_lzv v_pev "
          + ("file" if fresh else "append") + " bulk_density.txt",
          f"restart         {cfg.restart_every} bulk.restart.a bulk.restart.b",
          "run             ${npt_end} upto",
          *guard_check(cfg),
          pause_check("bulk", "npt_end"),
          "unfix           rhoavg"]
    if not fresh:
        L.append("label           qb_after_npt")
    L += [*guard_bulk_end(cfg, rho_ref),
          "write_data      bulk_final.data nocoeff",
          'print           "QB_BULK done: bulk_final.data written (box $(lx) $(ly) $(lz))"', ""]
    return L


def bulk_input(tm: TypedMolecule, cfg: LiquidSlabConfig, compress_to: Sequence[float] | None,
               rho_ref: float | None = None, compress_from: Sequence[float] | None = None) -> str:
    """``in.bulk``. ``compress_to``: a lattice start's target box, compressed to from ``compress_from`` (the packed box
    in ``system.data``) in ``compress_chunks`` runs; None for a Packmol start."""
    boxes = _compress_boxes(compress_from, compress_to)
    L = _header(tm, cfg, "bulk liquid, NPT")
    L += ["log             log.bulk", ""]
    L += _variables(cfg)
    L += [f"variable warmup_ps      index {cfg.warmup_ps:g}",
          f"variable compress_ps    index {cfg.compress_ps:g}" if compress_to else "",
          *_anneal_vars(cfg),
          f"variable bulk_ns        index {cfg.bulk_ns:g}"]
    L += _bulk_stage_vars(len(boxes), cfg.anneal)
    L += _styles(tm, cfg, "bulk")
    L += ["read_data       system.data", "include         ff.params"]
    L += _kspace(tm, cfg)
    L += ["neighbor        2.0 bin", "neigh_modify    delay 0 every 1 check yes", ""]
    L += pair_energy_guard()
    L += pause_lines()
    L += _bulk_thermo()
    L += ["# --- 1. energy minimization: removes the close contacts of the packing ---",
          "min_style       cg",
          "minimize        1.0e-4 1.0e-6 2000 20000",
          "reset_timestep  0", ""]
    L += _bulk_stages(cfg, boxes, fresh=True, rho_ref=rho_ref)
    return "\n".join(x for x in L if x is not None) + "\n"


def _slab_variables(cfg: LiquidSlabConfig) -> list[str]:
    return [f"variable vacuum         index {cfg.vacuum:g}         # Å on each side",
            f"variable settle_ns      index {cfg.settle_ns:g}",
            f"variable production_ns  index {cfg.production_ns:g}",
            f"variable p_every        index {cfg.pressure_every}         # steps between pressure-tensor samples",
            f"variable bin            index {cfg.profile_bin:g}        # Å, density-profile bins",
            f"variable prof_every     index {cfg.profile_every}",
            f"variable prof_repeat    index {cfg.profile_repeat}",
            f"variable prof_freq      index {cfg.profile_freq}",
            f"variable dump_every     index {cfg.dump_every}",
            "variable settle_steps   equal round(v_settle_ns*1000000/v_dt)",
            "variable production_steps equal round(v_production_ns*1000000/v_dt)",
            "variable slab_steps     equal v_settle_steps+v_production_steps",
            "variable slab_end       equal v_slab_steps       # the step counter starts at 0 once the box is open", ""]


def _slab_nvt(cfg: LiquidSlabConfig, elements_by_type: Sequence[str], *, fresh: bool) -> list[str]:
    how = "file" if fresh else "append"
    L = ["# --- NVT (Nosé-Hoover); no drift of the slab's centre of mass ---",
         "fix             nvt all nvt temp ${T} ${T} ${tdamp}",
         f"fix             nodrift all momentum {cfg.momentum_every} linear 1 1 1",
         "variable        comz equal xcm(all,z)",
         "thermo_style    custom step time temp press pe ke etotal pxx pyy pzz v_comz cpuremain",
         "thermo          ${thermo_every}", "thermo_modify   flush yes", "",
         "# pressure tensor (atm) every p_every steps: sigma = (Lz/2) <Pzz - (Pxx+Pyy)/2>",
         "fix             ptens all ave/time ${p_every} 1 ${p_every} c_thermo_press[1] c_thermo_press[2] "
         f'c_thermo_press[3] {how} pressure_tensor.txt format " %.8g"',
         "# mass density along z (g/cm3), bins fixed in the box: averages written every prof_freq steps",
         "compute         zbins all chunk/atom bin/1d z lower ${bin} units box",
         "fix             dprof all ave/chunk ${prof_every} ${prof_repeat} ${prof_freq} zbins density/mass "
         f"{how} density_profile.txt",
         f"restart         {cfg.restart_every} slab.restart.a slab.restart.b"]
    if cfg.dump_every:
        mods = [f'  "dump_modify traj sort id element {" ".join(elements_by_type)}"']
        if not fresh:
            mods.append('  "dump_modify traj append yes"')
        L += ["if \"${dump_every} > 0\" then &",
              '  "dump traj all custom ${dump_every} slab.lammpstrj id mol type element x y z ix iy iz" &',
              *[m + " &" for m in mods[:-1]], mods[-1]]
    L += ["run             ${slab_end} upto",
          *guard_check(cfg),
          pause_check("slab", "slab_end"),
          "write_data      slab_final.data nocoeff",
          'print           "QB_SLAB done"', ""]
    return L


def slab_input(tm: TypedMolecule, cfg: LiquidSlabConfig, elements_by_type: Sequence[str]) -> str:
    L = _header(tm, cfg, "liquid-vapour slab, NVT, pressure tensor and density profile")
    L += ["log             log.slab", ""]
    L += _variables(cfg)
    L += _slab_variables(cfg)
    L += _styles(tm, cfg, "slab")
    L += ["read_data       bulk_final.data", "include         ff.params"]
    L += _kspace(tm, cfg)
    L += ["neighbor        2.0 bin", "neigh_modify    delay 0 every 1 check yes", ""]
    L += pair_energy_guard()
    L += [
          *open_box_lines(),
          *(["# the box is now longer along z: the dispersion mesh again from disp_h", *disp_mesh_lines()]
            if _uses_disp_mesh(cfg) else []),
          *(["# the box is now longer along z: G and the Coulomb mesh again for it", *coul_mesh_lines()]
            if _uses_coul_mesh(tm, cfg) else []),
          "reset_timestep  0",
          "timestep        ${dt}",
          'print           "QB_SLAB lx $(lx:%.6f) ly $(ly:%.6f) lz $(lz:%.6f) zlo $(zlo:%.6f) zhi $(zhi:%.6f) '
          'dt ${dt} p_every ${p_every} settle_steps ${settle_steps} production_steps ${production_steps} '
          'T ${T} rc ${rc} bulk_lz $(v_lz0:%.6f)" file slab_box.txt',
          ""]
    L += pause_lines()
    L += guard_lines(cfg)
    L += _slab_nvt(cfg, elements_by_type, fresh=True)
    return "\n".join(L) + "\n"


def _pair_lines(tm: TypedMolecule, cfg: LiquidSlabConfig, stage: str) -> list[str]:
    """The pair_style and pair_modify lines of ``_styles`` (re-given after read_restart: the GPU or OpenMP suffix of
    the new segment applies to them, and the bulk's tail correction is set again)."""
    return [x for x in _styles(tm, cfg, stage) if x.startswith(("pair_style", "pair_modify"))]


def resume_input(tm: TypedMolecule, cfg: LiquidSlabConfig, part: str, checkpoint: str, *, kind: str = "restart",
                 step: int | None = None, seg: int = 2, compress_to: Sequence[float] | None = None,
                 elements_by_type: Sequence[str] = (), rho_ref: float | None = None,
                 compress_from: Sequence[float] | None = None) -> str:
    """The input of segment ``seg`` of ``part`` ("bulk" or "slab"): continue from ``checkpoint`` to the part's end.

    ``kind`` "restart": a binary restart file (``read_restart``; the thermostat and barostat states come back; only the
    same LAMMPS build on the same machine can read it). "data": a ``write_data`` file (``read_data`` and
    ``reset_timestep step``; portable between machines and builds, the thermostat and barostat start again). The
    stages that ended before the checkpoint's step are skipped (``jump``), the current one runs ``upto`` its end,
    and every output is appended to (the supervisor cut them at the step first: ``md.sim.cut_outputs``).
    ``compress_to`` and ``compress_from``: a lattice start's target and packed boxes, as for ``bulk_input``."""
    boxes = _compress_boxes(compress_from, compress_to) if part == "bulk" else []
    if part not in ("bulk", "slab"):
        raise ValueError(f"part {part!r}: bulk or slab")
    if kind not in ("restart", "data"):
        raise ValueError(f"checkpoint kind {kind!r}: restart or data")
    if kind == "data" and step is None:
        raise ValueError("a data-file checkpoint needs its step (write_data does not keep it)")
    what = "bulk liquid, NPT" if part == "bulk" else "liquid-vapour slab, NVT"
    L = _header(tm, cfg, f"{what}: segment {seg}, continued from {checkpoint}")
    L += [f"# Written by the run supervisor (quantabench-cli md resume). Outputs are appended to; the {kind} file",
          "# gives the step to continue from" + (f" ({step})" if step is not None else "") + ".",
          f"log             log.{part}.seg{seg}", ""]
    L += _variables(cfg)
    if part == "bulk":
        L += [f"variable warmup_ps      index {cfg.warmup_ps:g}",
              f"variable compress_ps    index {cfg.compress_ps:g}" if compress_to else "",
              *_anneal_vars(cfg),
              f"variable bulk_ns        index {cfg.bulk_ns:g}"]
        L += _bulk_stage_vars(len(boxes), cfg.anneal)
    else:
        L += _slab_variables(cfg)
    if kind == "restart":
        L += [f"read_restart    {checkpoint}", *_pair_lines(tm, cfg, part)]
    else:
        L += _styles(tm, cfg, part)
        L += [f"read_data       {checkpoint}", f"reset_timestep  {int(step)}"]
    L += ["include         ff.params"]
    L += _kspace(tm, cfg)
    L += ["neighbor        2.0 bin", "neigh_modify    delay 0 every 1 check yes", ""]
    L += pair_energy_guard()
    L += pause_lines()
    if part == "bulk":
        L += _bulk_thermo()
        L += _bulk_stages(cfg, boxes, fresh=False, rho_ref=rho_ref)
    else:
        L += ["timestep        ${dt}", ""]
        L += guard_lines(cfg)
        L += _slab_nvt(cfg, elements_by_type, fresh=False)
    return "\n".join(x for x in L if x is not None) + "\n"


def protocol_for(cfg: LiquidSlabConfig, compress: bool) -> sim.Protocol:
    """The liquid slab's protocol as ``md.sim`` data: the step ranges the inputs run (``bulk_input``,
    ``slab_input``), the files they append to and how they resume."""
    cfg = cfg.resolved()
    dt = float(cfg.timestep)
    w = _steps(cfg.warmup_ps * 1000.0 / (0.5 * dt))
    c = _steps(cfg.compress_ps * 1000.0 / dt) if compress else 0
    a = _steps(cfg.anneal_ps * 1000.0 / dt) if cfg.anneal else 0
    k = _steps(cfg.cool_ps * 1000.0 / dt) if cfg.anneal else 0
    b = _steps(cfg.bulk_ns * 1e6 / dt)
    s0 = w + c
    ta = float(cfg.anneal_temperature) if cfg.anneal else 0.0
    bulk = sim.Part("bulk", "in.bulk", "log.bulk", stages=[
        sim.Stage("minimize", "minimize", 0, 0, dt, "conjugate gradient"),
        sim.Stage("warmup", "nvt", 0, w, dt / 2, f"NVT {cfg.warmup_ps:g} ps at {dt / 2:g} fs"),
        *([sim.Stage("compress", "nvt", w, w + c, dt, f"NVT + fix deform to the density, {cfg.compress_ps:g} ps")]
          if compress else []),
        *([sim.Stage("anneal", "nvt", s0, s0 + a, dt, f"melt-and-cool: NVT {cfg.anneal_ps:g} ps at {ta:g} K"),
           sim.Stage("cool", "nvt", s0 + a, s0 + a + k, dt,
                     f"melt-and-cool: NVT, linear cool {ta:g} → {cfg.temperature:g} K in {cfg.cool_ps:g} ps")]
          if cfg.anneal else []),
        sim.Stage("npt", "npt", s0 + a + k, s0 + a + k + b, dt,
                  f"NPT {cfg.bulk_ns:g} ns at {cfg.temperature:g} K, {cfg.pressure_atm:g} atm")],
        outputs=[sim.OutputFile("bulk_density.txt", "ave/time", 1000, rewrites_start=False)],
        restart_files=["bulk.restart.a", "bulk.restart.b"], done_tag="QB_BULK done", product="bulk_final.data",
        needs=["system.data", "ff.params"])
    s = _steps(cfg.settle_ns * 1e6 / dt) + _steps(cfg.production_ns * 1e6 / dt)
    if cfg.engine == "openmm":
        return _openmm_protocol(cfg, bulk, s)
    outs = [sim.OutputFile("pressure_tensor.txt", "ave/time", cfg.pressure_every, rewrites_start=True),
            sim.OutputFile("density_profile.txt", "ave/chunk", cfg.profile_freq,
                           rewrites_start=cfg.profile_repeat <= 1)]
    if cfg.dump_every:
        outs.append(sim.OutputFile("slab.lammpstrj", "dump", cfg.dump_every, rewrites_start=True))
    slab = sim.Part("slab", "in.slab", "log.slab", stages=[
        sim.Stage("open-box", "open-box", 0, 0, dt, f"{cfg.vacuum:g} Å of vacuum on each side"),
        sim.Stage("nvt", "production", 0, s, dt,
                  f"NVT {cfg.settle_ns:g} ns settle + {cfg.production_ns:g} ns production")],
        outputs=outs, restart_files=["slab.restart.a", "slab.restart.b"], done_tag="QB_SLAB done",
        product="slab_final.data", needs=["bulk_final.data", "ff.params"])
    return sim.Protocol("liquid-slab", "Liquid slab (surface tension)", [bulk, slab], dispersion=cfg.dispersion,
                        restart_every=int(cfg.restart_every), pause_every=int(cfg.pause_every),
                        guard=cfg.guard_record)


def _openmm_protocol(cfg: LiquidSlabConfig, bulk: sim.Part, slab_steps: int) -> sim.Protocol:
    """The same stages run by ``md.openmm_run`` (OPENMM-1): its inputs are ``liquid_setup.json`` and the LAMMPS
    files, its checkpoints OpenMM state XML files, its outputs those of ``in.slab`` plus the frames and the
    on-the-fly σ samples (``pressure_tensor.txt`` comes later, from the frames: ``md surface-tension``)."""
    dt = float(cfg.timestep)
    bulk = replace(bulk, input="liquid_setup.json", restart_files=["bulk.state.a.xml", "bulk.state.b.xml"],
                   outputs=[sim.OutputFile("bulk_density.txt", "ave/time", 1000, rewrites_start=False)])
    outs = [sim.OutputFile("density_profile.txt", "ave/chunk", cfg.profile_freq, rewrites_start=False)]
    if cfg.frame_every:
        outs.append(sim.OutputFile("slab.dcd", "dcd", cfg.frame_every, rewrites_start=True))
    if cfg.kb_every:
        outs.append(sim.OutputFile("sigma_kb.txt", "ave/time", cfg.kb_every, rewrites_start=True))
    if cfg.ta_steps:                         # set, or the default (TA-DEFAULT: decided per segment, so it may be on)
        outs.append(sim.OutputFile("test_area.txt", "ave/time", cfg.ta_steps, rewrites_start=True))
    slab = sim.Part("slab", "liquid_setup.json", "log.slab", stages=[
        sim.Stage("open-box", "open-box", 0, 0, dt, f"{cfg.vacuum:g} Å of vacuum on each side"),
        sim.Stage("nvt", "production", 0, slab_steps, dt,
                  f"NVT {cfg.settle_ns:g} ns settle + {cfg.production_ns:g} ns production")],
        outputs=outs, restart_files=["slab.state.a.xml", "slab.state.b.xml"], done_tag="QB_SLAB done",
        product="slab_final.data", needs=["bulk_final.data", "ff.params"])
    return sim.Protocol("liquid-slab", "Liquid slab (surface tension), OpenMM", [bulk, slab],
                        dispersion=cfg.dispersion, restart_every=int(cfg.restart_every),
                        pause_every=int(cfg.pause_every), guard=cfg.guard_record)


def run_record(tm: TypedMolecule, cfg: LiquidSlabConfig, meta: Mapping, *, legacy: bool = False) -> sim.Run:
    """The ``md.sim.Run`` of a liquid-slab folder, from what ``write_liquid_slab`` knows (or a ``liquid_setup.json``
    written before SIM-1: ``legacy``, whose inputs have no STOP lines)."""
    lr = dict(meta.get("long_range") or {})
    start = dict(meta.get("start") or {})
    conf = dict(start.get("conformers") or {})
    system = sim.System(
        name=f"{tm.name} liquid slab", kind="liquid-slab",
        components=[{"name": tm.name, "smiles": tm.smiles, "count": int(meta.get("n_molecules") or 0),
                     "role": "liquid", "atoms_per_molecule": tm.n_atoms}],
        box={"lateral_A": cfg.lateral, "slab_thickness_A": cfg.slab_thickness, "vacuum_A": cfg.vacuum,
             "packed_A": meta.get("box_packed_A"), "target_A": meta.get("box_target_A")},
        packing={"method": meta.get("packing"), "density_g_cm3": meta.get("density_pack_g_cm3"),
                 "density_source": meta.get("density_source"), "tolerance_A": cfg.pack_tolerance,
                 "seed": cfg.seed, "min_contact_A": meta.get("min_intermolecular_contact_A"),
                 # SLAB-START-1: the orientations on the lattice and the conformers the molecules start in
                 "orientation": start.get("orientation", cfg.orientation if meta.get("packing") == "lattice" else ""),
                 "conformers": int(conf.get("n") or 1), "conformer_molecules": conf.get("molecules"),
                 "conformer_method": conf.get("method", ""),
                 "conformers_requested": conf.get("requested"), "conformers_why": conf.get("why", ""),
                 "built_smiles": (start.get("stereo") or {}).get("built_smiles", ""),
                 "stereo_open": [f.get("label") for f in (start.get("stereo") or {}).get("open") or []],
                 "start_order_S": (start.get("isotropy") or {}).get("S")},
        n_atoms=int(meta.get("n_atoms") or 0))
    physics = {"vdw": {"form": "LJ 12-6", "method": lr.get("method"), "cutoff_A": cfg.cutoff,
                       "long_range": "Ewald (pppm/disp)" if lr.get("method") == "ewald"
                       else "tail: homogeneous in the bulk NPT, planar in the analysis"},
               "coulomb": {"method": "pppm/disp" if lr.get("method") == "ewald" else "pppm",
                           "accuracy": cfg.kspace_accuracy,
                           "mesh": ("LAMMPS' choice (pppm/disp: isotropic)" if lr.get("method") == "ewald" else
                                    f"isotropic, h·G <= {LR.COUL_H_G:g} (MD-LR-2)" if _uses_coul_mesh(tm, cfg) else
                                    "LAMMPS' choice")},
               "mixing": tm.mixing, "special_lj": list(tm.special_lj), "special_coul": list(tm.special_coul)}
    par = sim.Parameterization(
        components=[{"component": tm.name, "forcefield": tm.forcefield, "label": tm.label, "resolution": "all-atom",
                     "charges": tm.forcefield + (" + overrides" if any(k.startswith("charge") for k in tm.overrides)
                                                 else ""),
                     "overrides": list(tm.overrides),
                     # FF-1b: the force field asked for, the one used, and why; its options
                     "forcefield_requested": (tm.ff_choice or {}).get("requested", tm.forcefield),
                     "forcefield_automatic": bool((tm.ff_choice or {}).get("automatic")),
                     "forcefield_reason": (tm.ff_choice or {}).get("reason", ""),
                     "options": dict(tm.options or {})}],
        physics=physics,
        checks=[{"check": "neutral", "ok": abs(tm.net_charge) < 1e-6},
                {"check": "lateral box > 2 x cutoff + 1 Å", "ok": float(cfg.lateral) > 2 * float(cfg.cutoff) + 1}])
    compress = meta.get("packing") == "lattice"
    proto = protocol_for(cfg, compress)
    variant = "" if LR.method_of(cfg.dispersion) == "cutoff" else "cpu"
    notes = []
    if legacy:
        notes.append("inputs written before SIM-1: no STOP lines, so 'md pause' can only stop the run now (the next "
                     "segment resumes from the last periodic restart file); rewrite the folder for pauses")
    if cfg.anneal:
        notes.append(f"melt-and-cool (SLAB-START-1): NVT {cfg.anneal_ps:g} ps at {float(cfg.anneal_temperature):g} K, "
                     f"then a linear cool to {cfg.temperature:g} K in {cfg.cool_ps:g} ps, before the bulk NPT")
    if cfg.engine == "openmm":
        variant = ""                    # OpenMM picks its platform (the GPU where it has one) per segment
        physics["engine"] = {"name": "openmm", "platform": cfg.openmm_platform, "precision": cfg.openmm_precision,
                             "thermostat": f"Langevin, friction {cfg.friction:g}/ps",
                             "barostat": f"Monte Carlo, isotropic, every {cfg.barostat_every} steps",
                             "vdw": ("LJ-PME" if LR.method_of(cfg.dispersion) == "ewald" else "LJ cutoff"),
                             "sigma": (f"on-the-fly Kirkwood-Buff samples ({sigma_samples_text(cfg)}), checked "
                                       "against a rerun of the frames in double precision (md surface-tension)"
                                       if cfg.kb_every else
                                       "rerun of the frames in double precision (md surface-tension)"),
                             "sigma_precision": cfg.sigma_precision,
                             # TA-DEFAULT: as asked ("auto" = the default); each slab segment's build records the
                             # interval it used (ta_every, ta_source, ta_why)
                             "ta_every": "auto" if cfg.ta_every is None else int(cfg.ta_every),
                             "test_area": cfg.ta_text(),
                             "note": ENGINE_NOTE}
        if int(cfg.mts_every) > 1 or cfg.mts_source:     # MTS-1; MTS-2: the default's choice and its reason
            physics["engine"].update(cfg.mts_record())
        notes.append("OpenMM engine: " + ENGINE_NOTE)
    return sim.Run("liquid-slab", name=tm.name, system=system, parameterization=par, protocol=proto,
                   engine=cfg.engine, variant=variant, legacy=legacy, notes=notes)


def set_engine(folder: str | Path, engine: str, **openmm_settings) -> sim.Run:
    """Switch a liquid-slab folder that has not started yet to ``engine`` ("lammps" or "openmm"; OPENMM-1): its
    ``liquid_setup.json`` config and ``run.json`` (protocol, checkpoints, outputs) are rewritten; the LAMMPS inputs
    stay (the OpenMM engine reads the same data and coefficients). ``openmm_settings``: LiquidSlabConfig fields of the
    OpenMM run (``frame_every``, ``kb_every``, ``openmm_platform``, ...)."""
    folder = Path(folder)
    if engine not in ENGINES:
        raise ValueError(f"engine {engine!r}: {' or '.join(ENGINES)}")
    run = sim.Run.load(folder) if (folder / sim.RUN_FILE).is_file() else None
    if run is not None and run.segments:
        if run.engine == engine and not openmm_settings:
            return run
        raise sim.RunError(f"{folder}: the run has started on {run.engine}; its engine can only change before the "
                           "first segment (write a new folder)")
    if run is not None and run.engine != engine and (part := run.next_part()) is not None:
        from . import supervisor as SV

        found = SV.unrecorded_results(folder, run, part)
        if found["outputs"] or found["checkpoints"]:
            raise sim.RunError(f"{folder}: part {part.name} has results that run.json does not record "
                               f"({SV.describe_unrecorded(found)}); its engine can only change before the run has started "
                               "(write a new folder)")
    meta = read_setup(folder)
    if meta.get("kind") == "water-slab":
        if engine == "openmm":
            return sim.Run.load(folder)
        raise sim.RunError(f"{folder}: a water slab runs on OpenMM only (rigid water, the test area)")
    if meta.get("kind") in ("bulk-liquid", "liquid-transport"):
        cmd = "transport" if meta["kind"] == "liquid-transport" else "bulk-liquid"
        raise sim.RunError(f"{folder}: the long-range treatment of this kind of folder follows its engine: write it again "
                           f"with md {cmd} --engine {engine}")
    from dataclasses import fields as dc_fields

    known = {f.name for f in dc_fields(LiquidSlabConfig)}
    bad = sorted(set(openmm_settings) - known)
    if bad:
        raise ValueError(f"unknown settings {bad}")
    raw = {k: v for k, v in (meta.get("config") or {}).items() if k in known}
    raw.setdefault("orientation", "aligned")     # written before SLAB-START-1: its lattice was aligned
    raw.setdefault("conformers", 1)              # ... from one conformer
    raw.update(engine=engine, **openmm_settings)
    raw["pause_every"] = None
    again = raw.get("mts_source") == "default" and "mts_every" not in openmm_settings
    if again:                             # MTS-2: the writer's own choice follows the engine; a set one stays, and
        raw.update(mts_every=1, mts_source="", mts_why="")     # a folder written before MTS-2 is not decided at all
    cfg = LiquidSlabConfig(**raw).resolved()
    tm = TypedMolecule.from_dict(meta["molecule"])
    if again:
        cfg = default_mts(tm, cfg)
    meta["config"] = asdict(cfg)
    (folder / "liquid_setup.json").write_text(json.dumps(meta, indent=1) + "\n", encoding="utf-8")
    new = run_record(tm, cfg, meta)
    if run is not None:
        new.id, new.created = run.id, run.created
    new.save(folder)
    readme = folder / "README.txt"
    if engine == "openmm" and readme.is_file():
        with open(readme, "a", encoding="utf-8") as fh:
            fh.write("\n" + "\n".join(x for x in openmm_section(cfg) if x) + "\n")
    return new


def load_folder(folder: str | Path) -> tuple[TypedMolecule, LiquidSlabConfig, dict]:
    """(typed molecule, resolved config, liquid_setup.json) of a liquid-slab folder."""
    from dataclasses import fields as dc_fields

    meta = read_setup(folder)
    known = {f.name for f in dc_fields(LiquidSlabConfig)}
    raw = {k: v for k, v in (meta.get("config") or {}).items() if k in known}
    if "pause_every" not in raw:          # written before SIM-1: its runs keep their own output intervals
        raw["pause_every"] = None
    if "coul_grid" not in raw:            # written before MD-LR-2: its in.slab lets LAMMPS pick the Coulomb mesh, and
        raw["coul_grid"] = "accuracy"     # a resumed segment must keep it (one model per run)
    raw.setdefault("orientation", "aligned")   # written before SLAB-START-1: its lattice was aligned
    raw.setdefault("conformers", 1)            # ... and it started from one conformer (CONF-START-1's "auto" is new)
    raw.setdefault("frames_in_settle", True)   # written before OPENMM-2: its OpenMM slab saves the settle part's frames
    cfg = LiquidSlabConfig(**raw).resolved()
    return TypedMolecule.from_dict(meta["molecule"]), cfg, meta


def write_segment_input(folder: str | Path, part: str, checkpoint: sim.Checkpoint, seg: int) -> str:
    """Write ``in.<part>.seg<seg>`` in a liquid-slab folder (``resume_input``); returns its name."""
    folder = Path(folder)
    if part == "flow":                      # md.transport's own part
        from . import transport

        return transport.write_segment_input(folder, checkpoint, seg)
    tm, cfg, meta = load_folder(folder)
    compress_to = meta.get("box_target_A") if meta.get("packing") == "lattice" else None
    text = resume_input(tm, cfg, part, checkpoint.file, kind=checkpoint.kind, step=checkpoint.step, seg=seg,
                        compress_to=compress_to, elements_by_type=[t.element for t in tm.lj_types.values()],
                        rho_ref=meta.get("density_pack_g_cm3"),
                        compress_from=meta.get("box_packed_A") if compress_to else None)
    name = f"in.{part}.seg{seg}"
    (folder / name).write_text(text, encoding="utf-8")
    return name


def open_box_lines() -> list[str]:
    """Input lines that turn the bulk box into a slab: every molecule made whole across the z boundary (its centre of
    mass put back into the bulk box), then ``v_vacuum`` Å of empty space added on each side. Leaves ``v_zlo0`` and
    ``v_lz0`` (the bulk box) defined. Shared by ``in.slab`` and the MD benchmark's slab box (``md.bench``)."""
    return ["# --- open the box along z ---",
            "# Store every atom's unwrapped z and its molecule's centre of mass, shift each molecule by whole box",
            "# lengths so that its centre lies in the bulk box (molecules stay whole), then add the vacuum.",
            "variable        zlo0 equal $(zlo)",
            "variable        lz0 equal $(lz)",
            "compute         molchunk all chunk/atom molecule",
            "compute         molcom all com/chunk molchunk",
            "compute         molcomz all chunk/spread/atom molchunk c_molcom[3]",
            "fix             zsave all store/state 0 zu c_molcomz",
            "thermo_style    custom step temp press pe",
            "run             0 post no",
            "variable        kshift atom floor((f_zsave[2]-v_zlo0)/v_lz0)",
            "variable        znew atom f_zsave[1]-v_kshift*v_lz0",
            "change_box      all z final $(v_zlo0-v_vacuum) $(v_zlo0+v_lz0+v_vacuum) units box",
            "set             group all image NULL NULL 0",
            "set             group all z v_znew",
            "unfix           zsave",
            "uncompute       molcomz", "uncompute       molcom", "uncompute       molchunk"]


RUN_INPUT = """# QuantaBench: bulk NPT and then the slab, in one LAMMPS run (the same as in.bulk followed by in.slab)
include in.bulk
clear
include in.slab
"""


def gpu_switches(opencl: bool = True, omp_threads: int | None = 4) -> list[str]:
    """LAMMPS command-line switches for a GPU-package run.

    On OpenCL builds the GPU package picks per-vendor kernel tuning. On the workstation's AMD RX 9060 XT (gfx1200,
    RDNA4) the "AMD_GPU" tuning built empty neighbor lists without any error: the pair style and pppm/gpu then
    returned no force, energy or virial, so an NPT box of C6F14 expanded to half its density, and ``clear`` hung
    while the device shut down (2026-11-20, report in Runs\\md-gpu-check-2026-11-20). ``device_type generic``
    fixes both and matches the CPU forces to 1e-6. ``pair/only on`` keeps PPPM and the bonded terms on the CPU
    (OPENMP threads), which was also the fastest setup measured there (15.2 vs 10.2 ns/day for 9,780 atoms).
    ``opencl=False`` (CUDA/HIP builds) leaves the device tuning to LAMMPS."""
    pk = ["-pk", "gpu", "1"] + (["device_type", "generic"] if opencl else [])
    if omp_threads:
        return ["-sf", "hybrid", "gpu", "omp", *pk, "pair/only", "on", "-pk", "omp", str(omp_threads)]
    return ["-sf", "gpu", *pk]


def pair_energy_guard() -> list[str]:
    """Input lines that stop LAMMPS (exit code 3) when the pair style returns no energy at all: what a GPU
    neighbor-list failure looks like (see ``gpu_switches``). Placed after read_data and the force field."""
    return ["# --- guard: nonbonded energy must be non-zero (a GPU neighbor-list failure returns none) ---",
            "run             0 post no",
            "variable        qb_epair equal abs(ecoul)+abs(evdwl-etail)",
            'if "${qb_epair} < 1.0e-6" then "print \'QB_ERROR: the pair style returned no energy; nonbonded '
            'forces are missing (GPU neighbor-list failure?)\'" "quit 3"', ""]


def _commands(cfg: LiquidSlabConfig) -> list[str]:
    kind, _rc = parse_dispersion(cfg.dispersion)
    L = ["HOW TO RUN (from this folder; the two stages one after the other, or both with in.run)",
         "  Windows (native, the LAMMPS installer's lmp.exe; backlog MD-1: the PyPI wheel failed 5-10 % of",
         "  identical runs on Windows, so prefer the installer's binary there):",
         "    lmp.exe -sf omp -pk omp 12 -in in.bulk",
         "    lmp.exe -sf omp -pk omp 12 -in in.slab",
         "    (or MPI:  mpiexec -np 12 lmp.exe -in in.bulk   then   mpiexec -np 12 lmp.exe -in in.slab)",
         "  Linux / WSL / macOS:",
         "    lmp -sf omp -pk omp 12 -in in.bulk && lmp -sf omp -pk omp 12 -in in.slab",
         "    mpirun -np 12 lmp -in in.bulk && mpirun -np 12 lmp -in in.slab",
         "  Both stages in one command:  lmp -sf omp -pk omp 12 -in in.run"]
    if kind == "ewald":
        L += ["  GPU: not for this variant. LAMMPS has no GPU version of lj/long/coul/long or pppm/disp (their",
              "  accelerated versions are OPENMP, INTEL and OPT), so run it on the CPU as above. The GPU-friendly",
              "  option is an LJ cutoff + tail (quantabench-cli md liquid-slab ... --long-range cutoff --cutoff 16)."]
    else:
        g = " ".join(gpu_switches(True, 4))
        L += ["  GPU (GPU package; the pair style on the GPU, PPPM and the bonded terms on 4 OpenMP threads):",
              f"    lmp.exe {g} -in in.bulk",
              f"    lmp.exe {g} -in in.slab",
              f"    (Linux: lmp {g} -in in.bulk && lmp {g} -in in.slab)",
              "  'device_type generic' is needed on OpenCL builds: with LAMMPS' AMD tuning an RX 9060 XT (gfx1200)",
              "  built empty neighbor lists and the run had no nonbonded forces (the inputs now stop with QB_ERROR",
              "  if that happens). CUDA/HIP builds: drop 'device_type generic'. Run the two stages as separate",
              "  processes on a GPU (in.run, with clear between them, hung there without the fix)."]
    L += ["  Shorter runs: add for example  -var bulk_ns 0.2  to in.bulk and  -var settle_ns 0.5 -var production_ns 2",
          "  to in.slab. A smoke test: -var bulk_ns 0.02 (bulk), -var settle_ns 0.01 -var production_ns 0.01 (slab).",
          "  Python (the lammps module, for short checks): quantabench.md.liquid.run_liquid_slab(<this folder>)"]
    return L


def _job_section(cfg: LiquidSlabConfig) -> list[str]:
    return ["RUN AS A JOB (pause, resume, live progress; SIM-1)",
            "  quantabench-cli md run <this folder> [--variant auto|cpu|gpu] [--threads N] [--detach]",
            "      runs in.bulk, then in.slab, one LAMMPS process (segment) at a time at the run priority, and writes",
            "      progress.json (step, ns, ns/day, ETA) every few seconds",
            "  quantabench-cli md status <this folder>       where the run is, its segments and their speeds",
            "  quantabench-cli md pause <this folder> [--now]",
            f"      creates the file STOP here: the run ends at the next multiple of {cfg.pause_every:,} steps "
            f"({cfg.pause_every * cfg.timestep / 1000:g} ps) with a",
            "      checkpoint (<part>.pause.restart and .pause.data). --now also stops LAMMPS after 30 s; the next",
            f"      segment then starts from the last restart file (every {cfg.restart_every:,} steps).",
            "  quantabench-cli md resume <this folder> [--variant ...]   continues: from the binary checkpoint on the same",
            "      machine and LAMMPS build, else from the data file (statistically, not bitwise, the same run). Outputs",
            "      are cut at the checkpoint's step and appended to, so they stay one series.",
            "  Without QuantaBench: create a file named STOP to pause; in.bulk and in.slab run as before.",
            f"  Blow-up guard: {_ascii(cfg.guard_text())}."]


def sigma_samples_text(cfg: LiquidSlabConfig) -> str:
    """Where and how often an OpenMM run's σ samples are taken (GPU-SCREEN-2), for README and run.json."""
    ke, kd = int(cfg.kb_every or 0), int(cfg.kb_every_double or cfg.kb_every or 0)
    mode = str(cfg.sigma_precision).strip().lower()
    if mode == "run":
        return f"every {ke} steps, at the run's precision"
    if mode == "double":
        return f"every {kd} steps in double precision (a second context; needs a GPU with FP64)"
    return (f"every {kd} steps in double precision where the GPU has FP64 (a second context), else every {ke} "
            "steps at the run's precision")


def openmm_section(cfg: LiquidSlabConfig) -> list[str]:
    """README lines of a folder written for the OpenMM engine (OPENMM-1)."""
    fe, ke = int(cfg.frame_every or 0), int(cfg.kb_every or 0)
    keep = int(cfg.frame_keep_every or 0)
    return ["ENGINE: OpenMM (OPENMM-1)",
            f"  {ENGINE_NOTE}",
            "  quantabench-cli md run <this folder> runs the same stages with OpenMM (md.openmm_run) in the OpenMM",
            "  environment (conda env create -f envs/openmm.yml), from system.data, ff.params and liquid_setup.json;",
            "  the LAMMPS inputs above stay valid (lmp runs the same model). Thermostat: Langevin "
            f"({cfg.friction:g}/ps); barostat: Monte Carlo every {cfg.barostat_every} steps.",
            f"  Platform: {cfg.openmm_platform}, precision {cfg.openmm_precision} (md run --variant opencl-mixed, "
            "cuda, cpu, ...).",
            "  Checkpoints: <part>.pause.xml and <part>.state.a/b.xml (OpenMM state XML: any machine, platform or build).",
            (f"  slab.dcd: frames every {fe} steps ({fe * cfg.timestep / 1000:g} ps), "
             + ("from the start of the slab (frames_in_settle)" if cfg.frames_in_settle else
                f"from the production (after the {cfg.settle_ns:g} ns settle; --frames-in-settle saves those too)")
             if fe else "  No frames are saved."),
            (f"  Once md surface-tension's sigma check has passed, every {keep}th frame is kept and the rest deleted "
             "(--keep-frames keeps them all; frame_keep_every in liquid_setup.json)" if fe and keep > 1 else ""),
            f"  sigma_kb.txt: Kirkwood-Buff sigma on the fly (finite difference of the energy over the area), "
            f"{sigma_samples_text(cfg)} (sigma_precision {cfg.sigma_precision})" if ke else
            "  No on-the-fly sigma samples.",
            f"  test_area.txt: on-the-fly test-area samples (a second sigma estimate): {cfg.ta_text()}"
            if cfg.ta_steps else "  No on-the-fly test-area samples (--ta-every 0); md test-area can use the frames.",
            f"  Multiple time stepping: {cfg.mts_text()}" if int(cfg.mts_every) > 1 or cfg.mts_source else "",
            "  quantabench-cli md surface-tension <this folder> first evaluates the frames in double precision (LAMMPS",
            "  rerun, else OpenMM's CPU platform) into pressure_tensor.txt, checks the on-the-fly samples against them,",
            "  and reports sigma as for a LAMMPS run."]


def _long_range_section(cfg: LiquidSlabConfig, s: LiquidSetup) -> list[str]:
    """README lines: the choice, who made it, and the recommendation when it was asked for (md.long_range)."""
    lr = s.long_range or {}
    rec = lr.get("recommendation")
    if not rec:
        return []
    L = ["", "LONG-RANGE SETTINGS (md.long_range)",
         f"  Chosen ({lr.get('chosen_by', 'user')}): {LR.method_text(cfg.long_range['method'], cfg.cutoff)}.",
         f"  {rec['summary']}"]
    if lr.get("differences"):
        L.append("  The choice differs from the recommendation: " + "; ".join(lr["differences"]) + ".")
    L += [f"  Warning: {w}." for w in lr.get("warnings", [])]
    L += [f"  Note: {n}." for n in lr.get("notes", [])]
    if rec.get("provisional"):
        L.append(f"  The recommendation is {LR.PROVISIONAL_NOTE}.")
    return L


def _start_section(cfg: LiquidSlabConfig, s: LiquidSetup) -> list[str]:
    """README lines on the start (SLAB-START-1): orientations, conformers, melt-and-cool, the start's order."""
    st = s.start or {}
    L = ["", "THE START (SLAB-START-1)"]
    if s.packing == "lattice":
        L.append("  Lattice, " + ("random orientations: each molecule turned by its own rotation (uniform over SO(3)) in "
                                  "cubic cells of its diameter + the tolerance, so none overlap." if
                                  st.get("orientation", cfg.orientation) == "random" else
                                  "aligned: every molecule on its principal axes (longest along x), every other one "
                                  "turned 180 degrees about z (the start before SLAB-START-1)."))
    else:
        L.append("  Packmol: random positions and orientations.")
    iso = st.get("isotropy")
    if iso:
        b = iso.get("baseline") or {}
        L.append(f"  Order of the start: S = {iso['S']:.3f} of the molecules' "
                 f"{'long axes' if iso.get('axis') == 'long' else 'plane normals'} (isotropic baseline for "
                 f"{iso['n']} molecules {b.get('mean', math.nan):.3f}, 99th percentile {b.get('p99', math.nan):.3f}; "
                 "md.isotropy).")
    conf = st.get("conformers") or {}
    asked = f" Asked for: {conf['requested']} ({_ascii(conf.get('why') or 'as set')})." if conf.get("requested") else ""
    if int(conf.get("n") or 1) > 1 or conf.get("source"):
        mols = conf.get("molecules") or []
        L.append(f"  Conformers: {conf['n']}, {_ascii(conf.get('method', ''))}; within {conf.get('window_kcal', 0):g} "
                 f"kcal/mol, Boltzmann-weighted at {conf.get('temperature_K', cfg.temperature):g} K and assigned at "
                 "random: " + ", ".join(f"+{e:.2f} kcal/mol x {m}" for e, m in zip(conf.get("energies_kcal", []), mols))
                 + " molecules." + asked)
        L += [f"  Note: {_ascii(n)}." for n in conf.get("notes", [])]
        if conf.get("requested") == "auto" and int(conf.get("n") or 1) > 1:
            whose = ("come from the QuantaBench build that made the conformers, not from this simulation's force field"
                     if conf.get("source") else "are MMFF94s', not the run's force field's")
            L.append(f"  These energies {whose}: the mix spreads the start over several "
                     "conformers, it is not the liquid's equilibrium. md surface-tension checks whether the backbone "
                     "torsions moved during the run. --conformers 1 gives the start from one conformer.")
    else:
        L.append("  Conformers: one in every molecule, the lowest of QuantaBench's conformer search (MMFF94s)." + asked)
    stereo = st.get("stereo") or {}
    if stereo.get("open"):
        from .forcefield import stereo_text

        L.append("  WARNING, stereo: " + _ascii(stereo_text(stereo)) + ".")
    elif stereo.get("built_smiles"):
        L.append(f"  Isomer built: {_ascii(stereo['built_smiles'])} (the SMILES leaves no stereo open).")
    if cfg.anneal:
        L.append(f"  Melt-and-cool: after the warm-up{'/compression' if s.packing == 'lattice' else ''}, NVT "
                 f"{cfg.anneal_ps:g} ps at {float(cfg.anneal_temperature):g} K (at the liquid density), then a linear "
                 f"cool to {cfg.temperature:g} K in {cfg.cool_ps:g} ps, then the NPT.")
    else:
        L.append("  Melt-and-cool: none (md liquid-slab --anneal-temperature K adds one).")
    L.append("  After the bulk NPT the run supervisor writes isotropy.json (the molecules' order vs the isotropic "
             "baseline); md surface-tension reports it and the order per production block.")
    return L


def _readme(tm: TypedMolecule, cfg: LiquidSlabConfig, s: LiquidSetup, counts: dict[str, int]) -> str:
    kind, _rc = parse_dispersion(cfg.dispersion)
    lx, ly, lz = s.target_box
    slab_box = (lx, ly, lz + 2.0 * cfg.vacuum)
    lr = cfg.long_range
    coul_g = None
    if _uses_coul_mesh(tm, cfg):          # the Coulomb mesh in the planned slab box (the inputs redo it in the real one)
        try:
            coul_g = LR.coulomb_gewald(cfg.kspace_accuracy, cfg.cutoff, s.n_atoms,
                                       slab_box[0] * slab_box[1] * slab_box[2], mean_q2(tm) * s.n_atoms)
        except ValueError:
            coul_g = None
    disp = LR.describe(lr, slab_box if (_uses_disp_mesh(cfg) or coul_g) else None, coul_g)
    if kind == "cutoff":
        disp += "; sigma without the tail is biased low"
    runs = len(compress_chunks(s.box, s.target_box)) if s.packing == "lattice" else 0
    L = [f"QuantaBench {__version__}: liquid-vapour slab of {tm.name}", "=" * 60, "",
         "WHAT THIS SIMULATES",
         f"  {s.n_molecules} molecules of {tm.name} ({tm.smiles}), {s.n_atoms} atoms, M = {tm.mass:.3f} g/mol.",
         f"  Packed ({s.packing}) at {s.density_estimate:.4f} g/cm3 ({s.density_source}); at that density the box is "
         f"{lx:.2f} x {ly:.2f} x {lz:.2f} A.",
         f"  Bulk (in.bulk): minimize, {cfg.warmup_ps:g} ps NVT warm-up at {cfg.timestep / 2:g} fs"
         + ((f", {cfg.compress_ps:g} ps NVT compression to that box"
             + (f" ({runs} runs along one path)" if runs > 1 else "")) if s.packing == "lattice" else "")
         + (f", melt-and-cool ({cfg.anneal_ps:g} ps NVT at {float(cfg.anneal_temperature):g} K, then a "
            f"{cfg.cool_ps:g} ps linear cool)" if cfg.anneal else "")
         + f", then {cfg.bulk_ns:g} ns NPT at {cfg.temperature:g} K and {cfg.pressure_atm:g} atm (Nose-Hoover,",
         f"  Tdamp {cfg.tdamp:g} fs, Pdamp {cfg.pdamp:g} fs, isotropic), time step {cfg.timestep:g} fs.",
         f"  Slab (in.slab): the bulk box opened along z with {cfg.vacuum:g} A of vacuum on each side, periodic in all",
         f"  three directions; NVT at {cfg.temperature:g} K for {cfg.settle_ns:g} ns to settle + {cfg.production_ns:g} ns of "
         "production (one run;", "  the analysis skips the settle time).",
         f"  Long-range interactions: {disp}.",
         *_start_section(cfg, s),
         *_long_range_section(cfg, s),
         "",
         "FORCE FIELD",
         f"  {tm.label}.",
         *(f"  {x}" for x in choice_lines(tm)),
         f"  Mixing: {tm.mixing}. 1-4 scaling: LJ {tm.special_lj[2]:g}, Coulomb {tm.special_coul[2]:.6g}.",
         f"  Bonded styles: {', '.join(f'{k} {v}' for k, v in tm.styles.items())}.",
         "  Atom types (epsilon kcal/mol, sigma A, charge e):"]
    charges = {}
    for t, q in zip(tm.atom_types, tm.charges):
        charges.setdefault(t, []).append(float(q))
    for k, t in tm.lj_types.items():
        qs = charges.get(k, [0.0])
        qtxt = f"{qs[0]:+.4f}" if max(qs) - min(qs) < 1e-6 else f"{min(qs):+.4f}..{max(qs):+.4f}"
        L.append(f"    {k:12s} {t.element:2s} eps {t.epsilon:8.5f} sigma {t.sigma:7.4f} q {qtxt}")
        L.append(f"      {t.source}")
    for title, types in (("Bonds", tm.bond_types), ("Angles", tm.angle_types), ("Dihedrals", tm.dihedral_types),
                         ("Impropers", tm.improper_types)):
        if not types:
            continue
        L.append(f"  {title}:")
        for k, t in types.items():
            L.append(f"    {k:28s} {t.style:9s} {_coeff_text(t.style, t.coeffs)}")
            L.append(f"      {t.source}")
    if tm.overrides:
        L += ["  Overridden parameters (liquid_setup.json has the numbers):"]
        L += [f"    {k}: {override_text(v)}" for k, v in tm.overrides.items()]
    L += ["  References:"] + [f"    - {r}" for r in tm.references]
    if tm.notes:
        L += ["  Notes:"] + [f"    - {n}" for n in tm.notes]
    L += ["", *_commands(cfg), "", *_job_section(cfg), "",
          *([*openmm_section(cfg), ""] if cfg.engine == "openmm" else []),
          "OUTPUTS",
          "  log.bulk, log.slab        LAMMPS logs (thermo every 1 ps; Performance: ns/day at the end of each run)",
          "  bulk_density.txt          1-ps averages over the NPT run: density (g/cm3), volume, box, pe",
          "  bulk_final.data           the equilibrated bulk box (with velocities): the slab's start",
          "  slab_box.txt              the slab box and the run lengths the analysis needs",
          f"  pressure_tensor.txt       Pxx Pyy Pzz (atm) every {cfg.pressure_every} steps "
          f"({cfg.pressure_every * cfg.timestep:g} fs)",
          f"  density_profile.txt       mass density (g/cm3) in {cfg.profile_bin:g} A bins along z, averaged over "
          f"{cfg.profile_freq * cfg.timestep / 1000:g} ps blocks",
          f"  slab.lammpstrj            trajectory for OVITO (every {cfg.dump_every * cfg.timestep / 1000:g} ps)"
          if cfg.dump_every else "",
          "  slab_final.data, *.restart.a/b   snapshots and binary restart files (this machine and LAMMPS build only)",
          "  run.json, progress.json   the run as a job: protocol, segments, state; the supervisor's heartbeat",
          "  *.pause.restart/.data, in.*.segN, log.*.segN   pause checkpoints and the inputs and logs of later segments",
          "",
          "ANALYSIS",
          "  quantabench-cli md surface-tension <this folder>    (writes surface_tension.json and .md here)",
          "  sigma = (Lz/2) <Pzz - (Pxx+Pyy)/2>,  1 atm*A = 0.0101325 mN/m; error by 1-ns block averages.",
          "  Also: the slab's plateau density vs the bulk NPT density, the vapour density, the interface width",
          "  and the slab's drift.", "",
          "EXPECTED WARNINGS",
          "  'Using 'neigh_modify every 1 delay 0 check yes' setting during minimization': harmless.",
          "  'Increasing communication cutoff ...' / 'Bond/angle/dihedral extent > half of periodic box length' must",
          "  NOT appear for the slab (it would mean a molecule was split when the box was opened).",
          ]
    if cfg.reference_sigma or cfg.reference_density:
        from ..chem import measured as MS

        said = [f"{name} {value} {unit} ({MS.reference_label(cfg.reference_note, key)})" for name, value, unit, key in
                (("sigma", cfg.reference_sigma, "mN/m", "surface_tension"), ("density", cfg.reference_density, "g/cm3", "density")) if value]
        L += ["", "VALUES TO COMPARE WITH (for the analysis)", f"  {', '.join(said)}. {cfg.reference_note}".rstrip()]
    if s.findings:                      # SIM-3: what the pre-flight checks found (all of them: run.json)
        from . import preflight as PF

        L += ["", "PRE-FLIGHT CHECKS (md.preflight; every check in run.json, again with: quantabench-cli md check "
              "<this folder>)", *(PF.format_findings(s.findings)[1:] or ["  every check passed"]),
              "  " + PF.summary(s.findings)]
    L += ["", f"Counts: {counts}"]
    return "\n".join(x for x in L if x is not None) + "\n"


def start_order(tm: TypedMolecule, positions: np.ndarray, n: int) -> dict | None:
    """The nematic order of a packed box's molecular axes, with its isotropic baseline (``md.isotropy``); None for a
    near-spherical molecule."""
    from . import isotropy as ISO

    masses = np.array([tm.lj_types[t].mass for t in tm.atom_types], dtype=float)
    kind = ISO.axis_kind(tm.positions, masses)
    if kind == "none":
        return None
    o = ISO.box_order(positions, n, kind, np.tile(masses, n))
    return {"S": o["S"], "n": int(n), "axis": kind, "p2_xyz": o["p2_xyz"], "ok": o["ok"],
            "baseline": {k: o["baseline"][k] for k in ("mean", "std", "p99")}}


@dataclass
class PackedBox:
    """The packed bulk box (``pack_box``)."""

    positions: np.ndarray
    box: tuple[float, float, float]
    packing: str                             # "packmol" | "lattice"
    compress_to: tuple[float, float, float] | None      # a lattice start's target box; None for Packmol
    contact: float                           # Å, the smallest distance between atoms of different molecules
    notes: list[str]
    start: dict
    ensemble: ConformerEnsemble | None = None    # the conformers it was packed from; None: ``tm.positions`` alone


def pack_box(tm: TypedMolecule, cfg: LiquidSlabConfig, n: int, target: Sequence[float], rho: float, out: Path,
             ensemble: ConformerEnsemble | None = None) -> PackedBox:
    """``n`` molecules packed for a box of ``target`` lengths at density ``rho``, with Packmol or on a lattice (then
    compressed to ``target`` in the run), as ``cfg`` asks: orientations, conformers (``ensemble``, or ``cfg``'s own),
    the notes and the start's record (SLAB-START-1). The liquid slab and the bulk liquid (``md.bulk``) both use it."""
    asked = conformers_requested(cfg.conformers)             # None = auto (CONF-START-1)
    choice = {"requested": "auto" if asked is None else asked, "why": "as set" if asked is not None else ""}
    n_conf, conf_seed = asked or 1, cfg.seed
    if ensemble is not None:
        choice = {"requested": "given", "why": "the ensemble that was passed in"}
    elif asked is None:
        if cfg.conformers_from:
            n_conf, choice["why"] = CONFORMERS_AUTO, f"auto: up to {CONFORMERS_AUTO} of the run folder's conformers"
        else:
            n_conf, choice["why"] = conformers_auto(tm)
            conf_seed = CONFORMERS_AUTO_SEED
    if ensemble is None and (n_conf > 1 or cfg.conformers_from):
        try:
            ensemble = conformer_ensemble(tm, n_conf, temperature=cfg.temperature, window_kcal=cfg.conformer_window,
                                          seed=conf_seed, source=cfg.conformers_from, by_torsions=asked is None)
        except Exception as exc:  # noqa: BLE001 - an automatic ensemble never stops a build
            if asked is not None or cfg.conformers_from:
                raise
            choice["why"] += f"; no ensemble could be made ({exc}), so one conformer"     # auto never stops a build
    shapes = counts_k = assign = None
    if ensemble is not None and (len(ensemble.positions) > 1 or ensemble.source):
        shapes, counts_k = ensemble.positions, ensemble.counts(n)
        assign = ensemble.assignment(n, cfg.seed)
    notes: list[str] = []
    packmol = find_packmol() if cfg.packing in ("auto", "packmol") else None
    if cfg.packing == "packmol" and packmol is None:
        raise RuntimeError("Packmol not found (conda install -c conda-forge packmol), or use packing='lattice'")
    if packmol:
        f = (1.0 / cfg.packmol_density_factor) ** (1.0 / 3.0)
        box = (target[0] * f, target[1] * f, target[2] * f)
        pos = pack_packmol(tm, n, box, cfg.pack_tolerance, cfg.seed, out / "packing", packmol, shapes=shapes,
                           counts=counts_k)
        if shapes is not None:              # Packmol writes the conformers' molecules in their blocks' order
            assign = np.repeat(np.arange(len(shapes)), counts_k)
        packing, compress_to = "packmol", None
        notes.append(f"packed by Packmol at {cfg.packmol_density_factor:g} x the estimated density; NPT closes the gap")
    else:
        pos, box = pack_lattice(tm, n, target, cfg.pack_tolerance, cfg.seed, orientation=cfg.orientation,
                                shapes=shapes, assign=assign)
        packing, compress_to = "lattice", target
        notes.append(f"lattice start{' with random orientations' if cfg.orientation == 'random' else ''} at "
                     f"{rho * np.prod(target) / np.prod(box):.3f} g/cm3, compressed to "
                     f"{rho:.3f} g/cm3 in {cfg.compress_ps:g} ps before the NPT stage")
    if cfg.anneal:
        notes.append(f"melt-and-cool: {cfg.anneal_ps:g} ps NVT at {float(cfg.anneal_temperature):g} K, then a "
                     f"{cfg.cool_ps:g} ps linear cool to {cfg.temperature:g} K, before the NPT stage")
    start = {"orientation": cfg.orientation if packing == "lattice" else "random (Packmol)",
             "conformers": {**(ensemble.to_dict(n) if ensemble is not None else
                               {"n": 1, "method": "the lowest conformer of QuantaBench's conformer search (MMFF94s; "
                                "forcefield.prepare_molecule)", "molecules": [n]}), **choice},
             "stereo": dict(tm.stereo or {}),          # STEREO-1: what the SMILES left open, and the isomer built
             "anneal": ({"temperature_K": float(cfg.anneal_temperature), "anneal_ps": float(cfg.anneal_ps),
                         "cool_ps": float(cfg.cool_ps)} if cfg.anneal else None),
             "isotropy": start_order(tm, pos, n)}
    if ensemble is not None and len(ensemble.positions) > 1:
        notes.append(f"{len(ensemble.positions)} conformers ({ensemble.method}), molecules "
                     + "/".join(str(c) for c in ensemble.counts(n)))
    from .forcefield import stereo_text

    if stereo_text(tm.stereo):                 # --stereo error: the pre-flight check has refused it before this
        notes.append("WARNING, stereo: " + stereo_text(tm.stereo))
    contact = min_contact(pos, tm.n_atoms, box)
    if contact < 0.8:
        raise RuntimeError(f"packing left atoms of different molecules {contact:.2f} Å apart")
    return PackedBox(pos, tuple(box), packing, compress_to, contact, notes, start, ensemble)


def write_liquid_slab(tm: TypedMolecule, out_dir: str | Path, config: LiquidSlabConfig | None = None, *,
                      density_estimate: float | None = None, density_source: str = "",
                      long_range: Mapping | None = None, ensemble: ConformerEnsemble | None = None,
                      force: bool = False) -> LiquidSetup:
    """Write a runnable liquid-slab folder for the typed molecule ``tm`` (see the module docstring).

    ``long_range``: optional record of how the long-range settings were chosen, written to README.txt and
    liquid_setup.json: ``{"chosen_by": "user" | "recommendation", "recommendation": LongRangeRecommendation.to_dict(),
    "differences": [...], "warnings": [...]}`` (the CLI's; the Simulate panel passes the same).

    ``ensemble`` (SLAB-START-1): the conformers to start from; None = ``conformer_ensemble`` when ``config.conformers``
    > 1 or ``config.conformers_from`` is set, else ``tm.positions`` in every molecule.

    The pre-flight checks (SIM-3, ``md.preflight``) run before anything is written and again after packing; an error
    raises ``preflight.PreflightError`` (nothing written but the packing's work folder) unless ``force``. The findings
    are in ``run.json`` and ``LiquidSetup.findings``."""
    from . import preflight as PF

    cfg = (config or LiquidSlabConfig()).resolved()
    tm.check()
    cfg = default_mts(tm, cfg)                  # MTS-2: decided here, once, for a new folder
    if abs(tm.net_charge) > 1e-6:
        raise ForceFieldError("the molecule is not neutral")
    rho = cfg.density or density_estimate
    if not rho:
        raise ValueError("no density to pack at: pass config.density or density_estimate")
    how = "given" if cfg.density else (density_source or "estimate")
    n, target = plan_box(tm, rho, cfg)
    PF.refuse(PF.check_liquid(tm, cfg, {"n_molecules": n, "n_atoms": n * tm.n_atoms, "box_target_A": list(target),
                                        "density_pack_g_cm3": float(rho), "long_range": dict(long_range or {})},
                              folder=out_dir), force)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    pk = pack_box(tm, cfg, n, target, rho, out, ensemble)
    pos, box, packing, compress_to, contact = pk.positions, pk.box, pk.packing, pk.compress_to, pk.contact
    notes, start = pk.notes, pk.start
    title = f"{tm.name} liquid ({tm.forcefield})"
    elements_by_type = [t.element for t in tm.lj_types.values()]
    inputs = {"in.bulk": bulk_input(tm, cfg, compress_to, rho_ref=float(rho),
                                    compress_from=box if compress_to else None),
              "in.slab": slab_input(tm, cfg, elements_by_type)}
    meta = {"generator": f"QuantaBench {__version__}", "created": datetime.now().isoformat(timespec="seconds"),
            "kind": "liquid-slab", "config": asdict(cfg), "long_range": {**cfg.long_range, **dict(long_range or {})},
            "n_molecules": n, "n_atoms": n * tm.n_atoms,
            "counts": {}, "box_packed_A": list(box), "box_target_A": list(target),
            "density_pack_g_cm3": float(rho), "density_source": how, "packing": packing,
            "min_intermolecular_contact_A": contact, "notes": notes, "start": start,
            "forcefield": {"key": tm.forcefield, "label": tm.label, **dict(tm.ff_choice), "options": dict(tm.options)},
            "molecule": tm.to_dict(),
            "type_ids": _type_maps(tm), "commands": _commands(cfg)}
    run = run_record(tm, cfg, meta)
    findings = PF.check_liquid(tm, cfg, meta, inputs=inputs, run=run, folder=out)    # SIM-3, with the packing
    PF.refuse(findings, force)
    counts = write_data(out / "system.data", tm, pos, n, box, title)
    meta["counts"] = counts
    write_ff_params(out / "ff.params", tm)
    for name, text in inputs.items():
        (out / name).write_text(text, encoding="utf-8")
    (out / "in.run").write_text(RUN_INPUT, encoding="utf-8")
    setup = LiquidSetup(out_dir=out, files=[], config=cfg, n_molecules=n, n_atoms=n * tm.n_atoms, box=tuple(box),
                        target_box=tuple(target), density_estimate=float(rho), density_source=how, packing=packing,
                        min_contact=contact, notes=notes, long_range=dict(long_range or {}), start=start,
                        findings=findings)
    (out / "README.txt").write_text(_readme(tm, cfg, setup, counts), encoding="utf-8")
    (out / "liquid_setup.json").write_text(json.dumps(meta, indent=1) + "\n", encoding="utf-8")
    PF.store(run, findings).save(out)
    setup.files = [out / f for f in ("system.data", "ff.params", "in.bulk", "in.slab", "in.run", "README.txt",
                                     "liquid_setup.json", sim.RUN_FILE)]
    return setup


def read_setup(folder: str | Path) -> dict:
    return json.loads((Path(folder) / "liquid_setup.json").read_text(encoding="utf-8"))


# ------------------------------------------------------------------------------------------------ running
def run_liquid_slab(folder: str | Path, stages: Sequence[str] = ("bulk", "slab"),
                    variables: Mapping[str, object] | None = None, cmdargs: Sequence[str] = (),
                    screen: bool = False) -> list[Path]:
    """Run ``in.bulk`` and/or ``in.slab`` in ``folder`` with the LAMMPS Python module (short checks and tests;
    production runs belong to the ``lmp`` executable, README.txt). Returns the log paths."""
    import lammps  # lazy: optional dependency (quantabench[md])

    folder = Path(folder).resolve()
    logs = []
    cwd = Path.cwd()
    os.chdir(folder)        # the inputs use relative paths so the folder can be moved or synced as a unit
    try:
        for stage in stages:
            args = ["-nocite", "-log", "none"]
            if not screen:
                args += ["-screen", "none"]
            for k, v in (variables or {}).items():
                args += ["-var", str(k), str(v)]
            args += list(cmdargs)
            lmp = lammps.lammps(cmdargs=args)
            try:
                lmp.file(f"in.{stage}")
            finally:
                lmp.close()
            logs.append(folder / f"log.{stage}")
    finally:
        os.chdir(cwd)
    return logs


def lammps_executable() -> str | None:
    """``lmp`` (or the installer's names) on PATH, for the README's commands and ``--run``."""
    for name in ("lmp", "lmp_serial", "lmp_mpi", "lmp.exe"):
        p = shutil.which(name)
        if p:
            return p
    return None
