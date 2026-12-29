"""One OpenMM segment of a liquid-slab or bulk-liquid run (OPENMM-1): the process the run supervisor starts for an
OpenMM run.

    <OpenMM env python> -m quantabench.md.openmm_run FOLDER --part bulk|slab|gas|flow --log log.bulk [--checkpoint FILE]
        [--platform auto|OpenCL|CUDA|HIP|CPU] [--precision auto|single|mixed|double] [--device N] [--threads N]
        [--sigma-precision auto|double|run]

It runs the part's stages from ``run.json`` (``md.sim``) the way ``in.bulk`` and ``in.slab`` run them in LAMMPS, on
the model ``md.openmm_engine`` builds from the folder's own LAMMPS files, and writes the same files, so ``md status``,
the Jobs dock and ``md surface-tension`` read an OpenMM run like a LAMMPS one:

* **bulk**: minimize, NVT warm-up at half the time step, [a lattice start's NVT compression to the target box,
  molecules moved as wholes], [the melt-and-cool (SLAB-START-1): NVT at ``anneal_temperature``, then the thermostat's
  temperature moved linearly to T, ``Cool``], NPT (Monte Carlo barostat, isotropic) -> ``bulk_density.txt`` (1-ps
  averages of 10 samples: step, density, volume, lx, ly, lz, pe), ``bulk_final.data`` (LAMMPS data with velocities)
  and ``bulk_final.xml``.
* **slab**: the bulk box opened along z with ``vacuum`` Å on each side (molecules whole, the slab in the middle of the
  new box, which starts at 0), ``slab_start.data`` (the opened box, for the σ rerun), ``slab_box.txt``, then NVT:
  ``density_profile.txt`` (fix ave/chunk's layout), ``slab.dcd`` (frames every ``frame_every`` steps from the
  production on, or from step 0 with ``frames_in_settle``: ``first_frame_step``; molecules whole and their centres in
  the box), ``sigma_kb.txt`` (on-the-fly Kirkwood-Buff samples, below), optionally
  ``test_area.txt``, and ``slab_final.data`` / ``slab_final.xml``.
* **flow** (``md.transport``): NVT from ``flow_start.data`` under a cosine-shaped acceleration, several amplitudes one
  after the other -> ``flow.txt`` and ``molecule_yz.txt``.
* **gas** (``md.bulk``): the copies of the molecule in ``gas.data``, each alone (``openmm_engine``: only the pairs
  inside a molecule), Langevin at T -> ``gas_energy.txt`` (1-ps averages of the temperature and the energy).
* the log (``log.bulk``, ``log.slab``, ``log.<part>.segN``) has LAMMPS' shape: a ``Step ...`` header and thermo rows,
  ``Loop time ...`` and ``Performance: X ns/day ...`` after each stage, and the tags ``QB_PAUSED <part> step N``,
  ``QB_BULK done``, ``QB_SLAB done``, ``QB_ERROR: ...`` (``md.telemetry`` reads it as it grows).

Thermostat and barostat: Langevin (``LangevinMiddleIntegrator``, friction ``friction`` 1/ps) and OpenMM's Monte Carlo
barostat every ``barostat_every`` steps, where LAMMPS uses Nosé-Hoover: the same ensembles, other dynamics. The
centre-of-mass motion is removed every ``momentum_every`` steps (``CMMotionRemover``).

Multiple time stepping (MTS-1: ``mts_every`` > 1, set with ``--mts OUTER/INNER`` or by the writer's default, MTS-2,
``md.liquid.default_mts``; the run reads the folder's number and decides nothing): the slab's NVT
evaluates the slow forces (``mts_split``: "nonbonded", the NonbondedForce and the LJ table; or "reciprocal", only the
NonbondedForce's reciprocal space) every ``mts_every`` steps and the rest every step, with the Langevin thermostat at
every step (``openmm_engine.mts_integrator``, BAOAB-RESPA). The time step stays the run's step: every count of steps
(the stages, samples, frames, checkpoints) is in it and must be a multiple of ``mts_every``. The σ and test-area
samples evaluate the whole energy (``Engine.dyn_groups`` names the reciprocal group too). The bulk is unchanged.

Checkpoints: OpenMM state XML (positions, velocities, box; portable between machines, platforms and OpenMM builds,
unlike OpenMM's binary checkpoints), with the step in ``stepCount``: ``<part>.pause.xml`` when a STOP file pauses the
run at a multiple of ``pause_every`` steps, and every ``restart_every`` steps ``<part>.state.a.xml`` /
``<part>.state.b.xml``. A segment resumes from one of them (``--checkpoint``) and appends to the outputs, which the
supervisor cut at its step first.

σ on the fly (``kb_every`` > 0): every ``kb_every`` steps the slab's potential energy is evaluated at two strained
boxes, the area A = Lx·Ly scaled by (1 ± ε) at constant volume (x and y by √(1 ± ε), z by 1/(1 ± ε)) with every atom
moved with the box, and σ_inst = [U(+ε) − U(−ε)] / (2ε · 2A): the Kirkwood-Buff virial σ = (Lz/2)·(Pzz − (Pxx+Pyy)/2)
of that configuration (the kinetic part averages to zero and is left out), by a central difference;
``md.openmm_sigma`` checks it against the double-precision rerun of the saved frames at the steps both have. The
test-area method (Gloor et al. 2005) samples U(±ε) − U(0) of the nonbonded groups with each molecule moved as a
whole (``test_area.txt``) every ``ta_every`` steps: as set (0 = off), or by default (TA-DEFAULT, ``ta_every`` None)
every 200 fs where the σ samples go to the double-precision context below, else not at all
(``openmm_engine.resolve_ta_every``, decided per slab segment: ``Runner.ta_setting``; ``test_area.txt`` says which at
its top and at each resumed segment's start, the log a ``QB_TA`` line).

Where the samples are evaluated (``sigma_precision``, GPU-SCREEN-2): on a GPU with FP64 (``openmm_engine.fp64_check``)
the dynamics stay in mixed precision and every sample is evaluated in a second context of the full System in double
precision on the same device (``SigmaContext``), every ``kb_every_double`` steps (40 by default): mixed precision
reads LJ-PME's σ ~0.3 mN/m high (its NonbondedForce: the dispersion and Coulomb meshes +0.12, the direct space
+0.09; GPU-SCREEN-1/2), a whole double-precision run is ~14 times slower per step on a consumer GPU, and samples
every 40 fs are as precise per ns as every 20 fs (the σ noise is the bonds' vibrations: ``thinning_table``) for
half the double-precision evaluations. Elsewhere (Apple GPUs have no FP64; the CPU platform) the samples are taken in
the run's own context every ``kb_every`` steps, as before, with the strain moved by at most 5 % to where the two
strained boxes round to float32 alike (``float32_matched_strain``, SIGMA-F32-1: the float32 rounding of the boxes,
fixed for a whole NVT run, otherwise put each such run's σ off by its own constant, −0.50 to +0.51 mN/m against the
double-precision rerun of its frames). ``sigma_kb.txt`` says which at the top and at every
segment's start (``# sigma_precision ...``), and the log says it too. A resumed segment keeps the run's sample
interval (``Runner.kb_interval``), so a run that moves between a GPU with FP64 and one without stays one evenly spaced
series (its precision changes there, which ``md surface-tension`` notes).

The blow-up guard (2026-11-29, after a 40,352-atom C8F18 bulk jumped to 2.8e14 K and 4.8e20 kcal/mol in one ps of
its NPT, with finite energies, and ran on for 6.5 GPU-hours): every thermo row stops the run with ``QB_ERROR`` when its
temperature is outside ``guard_t_band`` times the thermostat's (the cool's ramp included) or its potential energy moved
by more than ``guard_pe_kt`` kT per atom since the row before (``thermo_problem``), and the bulk's end refuses to write
``bulk_final.data`` for the slab when its temperature or density is far off (``bulk_end_problem``:
``guard_bulk_t_band`` times the run's temperature, ``guard_bulk_rho_band`` times the packing density). The thresholds
are the folder's (``liquid_setup.json``'s config; ``md liquid-slab --guard-*``), these module values by default;
``guard`` false (``--no-guard``) turns it off.

Only ``numpy``, ``openmm`` and QuantaBench's pure-Python ``md.sim`` / ``md.openmm_engine`` / ``md.dcd`` are imported:
it runs in the OpenMM environment (``envs/openmm.yml``) with QuantaBench's source on PYTHONPATH.
"""

from __future__ import annotations

import argparse
import contextlib
import math
import os
import re
import sys
import time
from collections.abc import Sequence
from pathlib import Path

import numpy as np

from . import dcd, sim
from . import openmm_engine as OE

AMU_A3_TO_G_CM3 = 1.66053906660        # g/mol per Å³ -> g/cm³
KJ_MOL_NM3_TO_ATM = 16.6053906660 / 1.01325    # kJ/mol/nm³ -> bar -> atm
KCAL_MOL_A2_TO_MN_M = 4184.0 / 6.02214076e23 / 1e-20 * 1e3
WARMUP_FRICTION = 20.0                 # 1/ps (50 fs) for the warm-up and the compression
WARMUP_Z_ATM = 500.0                      # atm along z while two liquids warm up (md.water_slab): water shrinks by 2 %, a gap closes
PAUSE_XML = "{part}.pause.xml"
STATE_XML = ("{part}.state.a.xml", "{part}.state.b.xml")
FINAL_XML = "{part}_final.xml"


#: the blow-up guard (the module docstring): a thermo row's temperature must lie within these factors of the
#: thermostat's, and its potential energy may move by at most this many kT per atom from the row before
T_BAND = (0.5, 2.0)
PE_JUMP_KT = 100.0
#: the bulk's end hands the slab a bulk within these factors of the run's temperature and of the packing density
BULK_END_T = (0.8, 1.2)
BULK_END_RHO = (0.75, 1.25)


class RunFailed(RuntimeError):
    pass


def guard_settings(cfg: dict) -> dict | None:
    """The blow-up guard's thresholds from a folder's config (None: ``guard`` is off); folders from before it get the
    defaults above."""
    if not cfg.get("guard", True):
        return None

    def band(key, default):
        v = cfg.get(key)
        return (float(v[0]), float(v[1])) if v and len(v) == 2 else default

    return {"t_band": band("guard_t_band", T_BAND), "pe_kt": float(cfg.get("guard_pe_kt") or PE_JUMP_KT),
            "bulk_t_band": band("guard_bulk_t_band", BULK_END_T),
            "bulk_rho_band": band("guard_bulk_rho_band", BULK_END_RHO)}


def thermo_problem(temp: float, pe: float, target_T: float | None, prev_pe: float | None, n_atoms: int,
                   t_band: Sequence[float] = T_BAND, pe_kt: float = PE_JUMP_KT) -> str | None:
    """Why a thermo row says the run blew up (None: it does not): a temperature outside ``t_band`` x ``target_T``,
    or a potential-energy change since ``prev_pe`` of more than ``pe_kt`` kT per atom (kcal/mol, K)."""
    if not (math.isfinite(temp) and math.isfinite(pe)):
        return "the energy is not finite"
    lo, hi = (float(x) for x in t_band)
    if target_T and target_T > 0 and not (lo * target_T <= temp <= hi * target_T):
        return f"temperature {temp:.4g} K, outside {lo:g}-{hi:g} x the thermostat's {target_T:g} K"
    if prev_pe is not None and target_T and n_atoms:
        limit = float(pe_kt) * int(n_atoms) * OE.BOLTZ_KCAL * float(target_T)
        if abs(pe - prev_pe) > limit:
            return (f"potential energy {prev_pe:.6g} -> {pe:.6g} kcal/mol within one thermo interval (more than "
                    f"{float(pe_kt):g} kT per atom)")
    return None


def bulk_end_problem(temp: float, density: float, T: float, rho_ref: float | None,
                     t_band: Sequence[float] = BULK_END_T, rho_band: Sequence[float] = BULK_END_RHO) -> str | None:
    """Why the bulk's end must not go to the slab (None: it may): a temperature outside ``t_band`` x the run's ``T``,
    or a density outside ``rho_band`` x the packing density ``rho_ref`` (g/cm³; None: not checked)."""
    if not (math.isfinite(temp) and math.isfinite(density)):
        return "its temperature or density is not finite"
    lo, hi = (float(x) for x in t_band)
    if not (lo * T <= temp <= hi * T):
        return f"its temperature is {temp:.4g} K, outside {lo:g}-{hi:g} x {T:g} K"
    if rho_ref:
        lo, hi = (float(x) for x in rho_band)
        if not (lo * rho_ref <= density <= hi * rho_ref):
            return f"its density is {density:.4g} g/cm3, outside {lo:g}-{hi:g} x the packing density {rho_ref:.4g}"
    return None


def mts_steps(cfg: dict) -> int:
    """Steps of the run's time step between the slow forces' evaluations in the slab (``mts_every``, MTS-1; 1 = off)."""
    k = int(cfg.get("mts_every") or 1)
    if k < 1:
        raise RunFailed(f"mts_every {k}: 1 (off) or more")
    return k


def mts_text(cfg: dict) -> str | None:
    """The slab's multiple time stepping in words (the log's QB_MTS line), None when it is off."""
    k = mts_steps(cfg)
    if k == 1:
        return None
    dt = float(cfg.get("timestep", 1.0))
    split = str(cfg.get("mts_split") or "nonbonded")
    slow = ("the nonbonded forces (direct and reciprocal space)" if split == "nonbonded" else
            "the reciprocal space of the nonbonded forces (Coulomb PME and LJ-PME meshes)")
    return (f"multiple time stepping ({split}): {slow} every {k} steps ({k * dt:g} fs), the other forces and the "
            f"Langevin thermostat every step ({dt:g} fs); BAOAB-RESPA")


def pause_file(part: str) -> str:
    return PAUSE_XML.format(part=part)


def state_files(part: str) -> list[str]:
    return [s.format(part=part) for s in STATE_XML]


def xml_step(path: str | Path) -> int | None:
    """The ``stepCount`` of an OpenMM state XML file (read from its first lines, nothing parsed), or None."""
    try:
        with open(path, encoding="utf-8", errors="replace") as fh:
            head = fh.read(2048)
    except OSError:
        return None
    m = re.search(r'stepCount="(\d+)"', head)
    if m is None or "</State>" not in Path(path).read_text(encoding="utf-8", errors="replace")[-200:]:
        return None                    # unfinished (a crash while writing it)
    return int(m.group(1))


# ------------------------------------------------------------------------------------------- the log
class Log:
    """A LAMMPS-shaped log (``md.telemetry`` reads it)."""

    def __init__(self, path: Path, append: bool = False):
        self.fh = open(path, "a" if append else "w", encoding="utf-8", buffering=1)  # noqa: SIM115

    def line(self, text: str = "") -> None:
        self.fh.write(text + "\n")
        self.fh.flush()

    def close(self) -> None:
        with contextlib.suppress(Exception):
            self.fh.close()


# ------------------------------------------------------------------------------------------- the engine wrapper
class Engine:
    """One OpenMM context for one stage kind (NVT or NPT) of a part, with the helpers the runner needs."""

    def __init__(self, model: OE.LammpsModel, phys: OE.Physics, cfg: dict, *, platform: str, precision: str,
                 device: str | None, threads: int | None, box_A: Sequence[float], barostat: bool,
                 shift: bool = False, mts: bool = False, flow: dict | None = None, z_only: bool = False, switched: int = 0,
                 pull: dict | None = None):
        import openmm as mm

        self.mm = mm
        self.model = model
        if switched:                                 # md.solvation: the first atoms, whose energy with the rest is switched
            from . import alchemy

            self.system = OE.build_system(model, alchemy.liquid_physics(model, phys, switched), box_A=box_A)
            alchemy.decouple(self.system, model, phys, switched)
        else:
            self.system = OE.build_system(model, phys, box_A=box_A)
        self.shift_group = OE.add_cutoff_shift(self.system, model, phys) if shift else None
        if pull:                                     # md.water_surface: the springs on the two copies
            from . import water_surface

            self.springs = water_surface.add_pull(self.system, pull, model.n_atoms)
        self.n = model.n_atoms
        self.dof = 3 * int(np.count_nonzero(np.asarray(model.masses) > 0)) - len(model.constraints) - 3
        # multiple time stepping (MTS-1; the slab's NVT only): the slow forces every mts_every steps of the run's
        # time step, which stays the step that every count of steps (stages, samples, checkpoints) is in
        self.mts_every = mts_steps(cfg) if mts else 1
        if self.mts_every > 1 and barostat:
            raise RunFailed("multiple time stepping (mts_every) is for the slab's NVT, not with a barostat")
        self.mts_split: str | None = None
        self.system.addForce(mm.CMMotionRemover(max(1, int(cfg.get("momentum_every") or 1000) // self.mts_every)))
        T = float(cfg.get("temperature", 298.15))
        self.T = T
        self.barostat, self.z_pressure = None, None
        if barostat:
            p_bar = float(cfg.get("pressure_atm", 1.0)) * OE.ATM_TO_BAR
            every = int(cfg.get("barostat_every") or 25)
            self.z_pressure = p_bar if z_only else None
            if z_only:                               # md.water_slab with another liquid: the interface's area stays
                self.barostat = mm.MonteCarloAnisotropicBarostat(mm.Vec3(p_bar, p_bar, p_bar), T, False, False, True, every)
            else:
                self.barostat = mm.MonteCarloBarostat(p_bar, T, every)
            self.barostat.setRandomNumberSeed(int(cfg.get("seed", 1)) % 2**31)
            self.system.addForce(self.barostat)
        self.dt_fs = float(cfg.get("timestep", 1.0))
        friction = float(cfg.get("friction") or 1.0)
        groups = {self.system.getForce(i).getForceGroup() for i in range(self.system.getNumForces())}
        self.dyn_groups = groups - {OE.SHIFT_GROUP} if self.shift_group is not None else groups
        if self.mts_every > 1:
            self.mts_split = str(cfg.get("mts_split") or "nonbonded")
            slow, fast, self.dyn_groups = OE.mts_split(self.system, self.mts_split, self.dyn_groups)
            self.integrator = OE.mts_integrator(T, friction, self.mts_every * self.dt_fs / 1000.0, slow, fast,
                                                self.mts_every, constraints=self.system.getNumConstraints() > 0)
        elif flow:                                   # md.transport: driven, and thermostatted without the flow
            self.integrator = OE.flow_integrator(T, float(flow["thermostat_ps"]), self.dt_fs / 1000.0,
                                                 float(box_A[2]) / 10.0, self.dof, model.total_mass)
            self.integrator.setIntegrationForceGroups(self.dyn_groups)
        else:
            self.integrator = mm.LangevinMiddleIntegrator(T, friction, self.dt_fs / 1000.0)
            self.integrator.setIntegrationForceGroups(self.dyn_groups)
        self.integrator.setRandomNumberSeed(int(cfg.get("seed", 1)) % 2**31)
        self.context = OE.make_context(self.system, self.integrator, platform, precision=precision, threads=threads,
                                       device=device)
        self.platform = platform
        self.precision = precision
        self.device = device

    def set_box(self, box_A: Sequence[float]) -> None:
        b = [float(x) / 10.0 for x in box_A]
        mm = self.mm
        self.context.setPeriodicBoxVectors(mm.Vec3(b[0], 0, 0), mm.Vec3(0, b[1], 0), mm.Vec3(0, 0, b[2]))
        self.forces_changed()

    def set_positions(self, x_A: np.ndarray) -> None:
        self.context.setPositions(np.asarray(x_A, dtype=float) / 10.0)
        self.forces_changed()

    def set_velocities(self, v_A_fs: np.ndarray) -> None:
        self.context.setVelocities(np.asarray(v_A_fs, dtype=float) * 100.0)
        self.forces_changed()

    def forces_changed(self) -> None:
        """The positions, box or velocities were set from outside: an MTS integrator evaluates its kept forces again
        and takes the velocities it reports the temperature from (``openmm_engine.mts_integrator``) from the
        context."""
        if hasattr(self.integrator, "invalidate"):
            self.integrator.invalidate()
            self.integrator.sync_velocities(self.context)

    def timestep(self, dt_fs: float) -> None:
        """The run's time step (fs); with MTS the integrator's step is mts_every of them."""
        self.integrator.setStepSize(float(dt_fs) * self.mts_every / 1000.0)

    def step(self, n: int) -> None:
        """``n`` steps of the run's time step (with MTS: n / mts_every integrator steps; n must be a multiple)."""
        if n > 0:
            if n % self.mts_every:
                raise RunFailed(f"{n} steps is not a multiple of mts_every {self.mts_every}: every interval of the "
                                "slab counted in steps must be (md liquid-slab --mts checks it)")
            self.integrator.step(int(n) // self.mts_every)

    def state(self, positions: bool = False, velocities: bool = False, energy: bool = False, groups=None):
        kw = {"getPositions": positions, "getVelocities": velocities, "getEnergy": energy}
        if energy:
            kw["groups"] = set(groups) if groups is not None else set(self.dyn_groups)
        return self.context.getState(**kw)

    def strain_groups(self, groups=None) -> set:
        """The groups whose energy a σ sample differentiates: ``groups`` (default: the dynamics') plus the cutoff
        shift when the run has one."""
        g = set(groups) if groups is not None else set(self.dyn_groups)
        return g | ({self.shift_group} if self.shift_group is not None else set())

    @staticmethod
    def box_A(state) -> np.ndarray:
        v = state.getPeriodicBoxVectors(asNumpy=True)._value
        return np.array([v[0][0], v[1][1], v[2][2]]) * 10.0

    @staticmethod
    def pos_A(state) -> np.ndarray:
        return state.getPositions(asNumpy=True)._value * 10.0

    def thermo(self, state) -> dict:
        ke = state.getKineticEnergy()._value / OE.KCAL
        pe = state.getPotentialEnergy()._value / OE.KCAL
        box = self.box_A(state)
        vol = float(np.prod(box))
        return {"ke": ke, "pe": pe, "temp": 2.0 * ke / (self.dof * OE.BOLTZ_KCAL), "box": box, "vol": vol,
                "density": self.model.total_mass / vol * AMU_A3_TO_G_CM3}

    def energy_at(self, x_nm: np.ndarray, box_nm: Sequence[float], groups=None) -> float:
        """kJ/mol of the configuration ``x_nm`` in ``box_nm`` (the context's state is changed: ``restore`` it)."""
        mm = self.mm
        self.context.setPeriodicBoxVectors(mm.Vec3(float(box_nm[0]), 0, 0), mm.Vec3(0, float(box_nm[1]), 0),
                                           mm.Vec3(0, 0, float(box_nm[2])))
        self.context.setPositions(x_nm)
        st = self.state(energy=True, groups=groups)
        return st.getPotentialEnergy()._value

    def restore(self, state) -> None:
        """Back to ``state``'s box and positions, exactly (the platform's own numbers, never rescaled), so an MTS
        integrator's kept forces stay those of the positions (``forces_changed`` is not needed)."""
        self.context.setPeriodicBoxVectors(*state.getPeriodicBoxVectors())
        self.context.setPositions(state.getPositions(asNumpy=True))

    #: σ samples taken in the run's own context change its positions: ``restore`` them afterwards
    separate = False

    @property
    def sigma_label(self) -> str:
        return f"{self.precision} precision, the run's own {self.platform} context"

    @staticmethod
    def raw(state) -> tuple[np.ndarray, np.ndarray]:
        """(positions, box lengths) in nm as the platform has them."""
        v = state.getPeriodicBoxVectors(asNumpy=True)._value
        return state.getPositions(asNumpy=True)._value, np.array([v[0][0], v[1][1], v[2][2]])

    def save_xml(self, path: Path, step: int) -> None:
        mm = self.mm
        self.context.setStepCount(int(step))
        st = self.context.getState(getPositions=True, getVelocities=True, getParameters=True,
                                   enforcePeriodicBox=False)
        tmp = path.with_name(path.name + ".tmp")
        tmp.write_text(mm.XmlSerializer.serialize(st), encoding="utf-8")
        os.replace(tmp, path)

    def load_xml(self, path: Path) -> int:
        st = self.mm.XmlSerializer.deserialize(Path(path).read_text(encoding="utf-8"))
        self.context.setPeriodicBoxVectors(*st.getPeriodicBoxVectors())
        self.context.setPositions(st.getPositions())
        self.context.setVelocities(st.getVelocities())
        step = int(st.getStepCount())
        self.context.setStepCount(step)
        self.forces_changed()
        return step


class SigmaContext:
    """A second context of the run's System in double precision on the same platform and device, where σ samples
    are evaluated (GPU-SCREEN-2): ``energy_at`` like ``Engine.energy_at``, without touching the run's context (no
    ``restore``). The System is built again from the same model and physics (with the cutoff shift group when the run
    has one), so its energy is the run's energy in double precision."""

    separate = True

    def __init__(self, eng: Engine, model: OE.LammpsModel, phys: OE.Physics, box_A: Sequence[float]):
        import openmm as mm

        self.mm = mm
        self.platform = OE.sigma_platform(eng.platform)
        self.precision = "double"
        self.device = eng.device if self.platform == eng.platform else None
        ok, why = OE.fp64_check(self.platform, self.device)
        if not ok:
            raise RunFailed(f"σ samples in double precision: {self.platform} {why} (sigma_precision run takes them "
                            "at the run's precision)")
        self.check = why
        system = OE.build_system(model, phys, box_A=box_A)
        if eng.shift_group is not None:
            OE.add_cutoff_shift(system, model, phys)
        self.groups = {system.getForce(i).getForceGroup() for i in range(system.getNumForces())}
        self.context = OE.make_context(system, mm.VerletIntegrator(0.001), self.platform, precision="double",
                                       device=self.device)
        self.same_device = self.platform == eng.platform

    @property
    def sigma_label(self) -> str:
        return (f"double precision, a second {self.platform} context on the run's device" if self.same_device else
                f"double precision, a second context on OpenMM's {self.platform} platform")

    def energy_at(self, x_nm: np.ndarray, box_nm: Sequence[float], groups=None) -> float:
        mm = self.mm
        self.context.setPeriodicBoxVectors(mm.Vec3(float(box_nm[0]), 0, 0), mm.Vec3(0, float(box_nm[1]), 0),
                                           mm.Vec3(0, 0, float(box_nm[2])))
        self.context.setPositions(x_nm)
        g = set(groups) if groups is not None else set(self.groups)
        return self.context.getState(getEnergy=True, groups=g).getPotentialEnergy()._value


# ------------------------------------------------------------------------------------------- strain samples
def strained(x: np.ndarray, box: np.ndarray, eps: float, com: np.ndarray | None) -> tuple[np.ndarray, np.ndarray]:
    """Positions and box with the area scaled by (1 + eps) at constant volume: x, y by sqrt(1 + eps), z by
    1 / (1 + eps). ``com``: per-atom molecular centre of mass (molecules move as wholes), else every atom moves."""
    s = np.array([math.sqrt(1.0 + eps), math.sqrt(1.0 + eps), 1.0 / (1.0 + eps)])
    if com is None:
        return x * s, box * s
    return x + com * (s - 1.0), box * s


#: How far (a fraction of the strain) ``float32_matched_strain`` may move a σ sample's strain (SIGMA-F32-1)
F32_STRAIN_TOLERANCE = 0.05


def float32_rounding(box: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Relative float32 rounding errors of box lengths ``box`` (nm, shape (..., 3)) as OpenMM's GPU platforms get
    them at single and mixed precision: float(L)/L − 1, the box of the direct space (minimum image), and
    float(1/L)·L − 1, the reciprocal box of PME and LJ-PME (fractional coordinates, k vectors, volume), which OpenMM
    computes in double first (recip_x = Ly·Lz / (Lx·Ly·Lz), ...)."""
    L = np.asarray(box, dtype=np.float64)
    a, b, c = L[..., 0], L[..., 1], L[..., 2]
    scale = 1.0 / (a * b * c)
    rec = np.stack([b * c * scale, a * c * scale, a * b * scale], axis=-1)
    return L.astype(np.float32).astype(np.float64) / L - 1.0, rec.astype(np.float32).astype(np.float64) * L - 1.0


def float32_matched_strain(box: Sequence[float], eps: float, tolerance: float = F32_STRAIN_TOLERANCE,
                           n: int = 100001) -> float:
    """The strain within ``tolerance``·eps of ``eps`` at which the boxes ``strained`` makes for +e and −e round to
    float32 alike in x and y (SIGMA-F32-1). A sample at single or mixed precision sees its strained box through
    float(L) and float(1/L) (``float32_rounding``): their rounding errors differ between the +e and −e boxes by up to
    ~1e-7, which multiplies large box derivatives of the direct and reciprocal energies, and in an NVT slab the box,
    so that difference, is the same for every sample of a run. It put each single-precision run's σ off by its own
    constant, −0.50 to +0.51 mN/m, against the double-precision rerun of its frames. Here the strain moves (by ~5 %
    at most) to where the two boxes' errors are equal (to ~1e-9), so they cancel in U(+e) − U(−e); the sample
    stays a central difference of a constant-volume strain, at the same cost. The z length, across the vacuum, is
    left as it falls."""
    box = np.asarray(box, dtype=np.float64)
    e = float(eps) * (1.0 + np.linspace(-tolerance, tolerance, n))[:, None]
    lat = np.sqrt(1.0 + e), np.sqrt(1.0 - e)
    plus = box * np.concatenate([lat[0], lat[0], 1.0 / (1.0 + e)], axis=1)
    minus = box * np.concatenate([lat[1], lat[1], 1.0 / (1.0 - e)], axis=1)
    lp, rp = float32_rounding(plus)
    lm, rm = float32_rounding(minus)
    score = np.abs(lp[:, :2] - lm[:, :2]).sum(axis=1) + np.abs(rp[:, :2] - rm[:, :2]).sum(axis=1)
    return float(e[int(np.argmin(score)), 0])


def molecule_com(x: np.ndarray, masses: np.ndarray, mols: list[np.ndarray]) -> np.ndarray:
    """Per-atom centre of mass of its molecule (molecules whole in ``x``)."""
    out = np.empty_like(x)
    for idx in mols:
        m = masses[idx]
        out[idx] = (x[idx] * m[:, None]).sum(axis=0) / m.sum()
    return out


def wrap_molecules(x: np.ndarray, box: np.ndarray, masses: np.ndarray, mols: list[np.ndarray]) -> np.ndarray:
    """Each molecule shifted by whole box lengths so that its centre of mass lies in [0, L)."""
    com = molecule_com(x, masses, mols)
    return x - np.floor(com / box) * box


# ------------------------------------------------------------------------------------------- LAMMPS data out
def write_data_like(template: Path, out: Path, x_A: np.ndarray, v_A_fs: np.ndarray | None, box_A: Sequence[float],
                    step: int, model: OE.LammpsModel, note: str) -> None:
    """A LAMMPS data file like ``template`` (its masses, topology and coefficients as they stand) with new
    positions (box from 0, wrapped, with image flags), velocities and box; the first line says "timestep = step"
    (``md.sim.data_step``)."""
    box = np.asarray(box_A, dtype=float)
    img = np.floor(x_A / box).astype(int)
    xw = x_A - img * box
    lines = Path(template).read_text(encoding="utf-8", errors="replace").splitlines()
    head: list[str] = []
    i = 0
    first = f"LAMMPS data file via QuantaBench OpenMM engine, timestep = {int(step)}, units = real ({note})"
    while i < len(lines):
        s = lines[i].split("#", 1)[0].strip()
        if s in ("Masses", "Atoms", "Velocities", "Bonds", "Angles", "Dihedrals", "Impropers", "Pair Coeffs",
                 "PairIJ Coeffs", "Bond Coeffs", "Angle Coeffs", "Dihedral Coeffs", "Improper Coeffs"):
            break
        if i > 0:
            w = s.split()
            if len(w) == 4 and w[2] in ("xlo", "ylo", "zlo"):
                k = "xyz".index(w[2][0])
                lines[i] = f"0.0 {box[k]:.10f} {w[2]} {w[3]}"
            head.append(lines[i])
        i += 1
    sections: dict[str, list[str]] = {}
    order: list[str] = []
    cur = None
    for raw in lines[i:]:
        s = raw.split("#", 1)[0].strip()
        if s and not s[0].isdigit() and not s[0] == "-" and s[0].isalpha():
            cur = raw.strip()
            order.append(cur)
            sections[cur] = []
            continue
        if cur is not None and s:
            sections[cur].append(raw)
    index = {int(a): k for k, a in enumerate(model.ids)}
    out_lines = [first, *head]
    for name in order:
        key = name.split("#", 1)[0].strip()
        if key == "Velocities":
            continue
        if key == "Atoms":
            rows = []
            for r in sections[name]:
                w = r.split("#", 1)[0].split()
                k = index[int(w[0])]
                rows.append(f"{w[0]} {w[1]} {w[2]} {w[3]} {xw[k, 0]:.8f} {xw[k, 1]:.8f} {xw[k, 2]:.8f} "
                            f"{img[k, 0]} {img[k, 1]} {img[k, 2]}")
            out_lines += ["Atoms # full", "", *rows, ""]
            if v_A_fs is not None:
                out_lines += ["Velocities", "", *(f"{int(a)} {v_A_fs[k, 0]:.10g} {v_A_fs[k, 1]:.10g} "
                                                 f"{v_A_fs[k, 2]:.10g}" for k, a in enumerate(model.ids)), ""]
            continue
        out_lines += [name, "", *sections[name], ""]
    tmp = out.with_name(out.name + ".tmp")
    tmp.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
    os.replace(tmp, out)


# ------------------------------------------------------------------------------------------- the runner
class Runner:
    def __init__(self, folder: Path, part: str, log_name: str, *, checkpoint: str | None, platform: str,
                 precision: str, device: str | None, threads: int | None, sigma_precision: str | None = None):
        self.folder = folder
        self.run = sim.Run.load(folder)
        self.part = self.run.protocol.part(part)
        self.meta = OE.read_setup(folder)
        self.cfg = dict(self.meta.get("config") or {})
        self.checkpoint = checkpoint
        self.log = Log(folder / log_name)
        self.platform, self.precision = platform, precision
        self.device, self.threads = device, threads
        self.sigma_request = sigma_precision or str(self.cfg.get("sigma_precision") or "auto")
        self._sigma_mode: str | None = None      # "double" | "run", once decided (``sigma_mode``)
        self.pause_every = int(self.run.protocol.pause_every or 10_000)
        self.restart_every = int(self.run.protocol.restart_every or 100_000)
        self.restart_toggle = 0
        self.t_wall0 = time.time()
        self.prev_pe: float | None = None        # the blow-up guard's last thermo row
        self.guard = guard_settings(self.cfg)    # None: off

    # ------------------------------------------------------------------ helpers
    def stop_requested(self) -> bool:
        return (self.folder / sim.STOP_FILE).exists()

    def resolve_platform(self) -> tuple[str, str]:
        plat, prec = self.platform, self.precision
        if plat == "auto" or prec == "auto":
            desc = OE.describe_platforms()
            best, best_prec = OE.best_platform(desc)
            if plat == "auto":
                plat = best
            if prec == "auto":
                usable = next((p["precisions"] for p in desc["platforms"] if p["name"] == plat), [])
                prec = "mixed" if "mixed" in usable else (usable[0] if usable else "single")
        return plat, prec

    def engine(self, model: OE.LammpsModel, stage: str, box: Sequence[float], barostat: bool,
               shift: bool = False, mts: bool = False, flow: dict | None = None, z_only: bool = False,
               switched: int = 0, pull: dict | None = None) -> Engine:
        phys = OE.physics_from_setup(self.meta, stage)
        return Engine(model, phys, self.cfg, platform=self.platform, precision=self.precision, device=self.device,
                      threads=self.threads, box_A=box, barostat=barostat, shift=shift, mts=mts,
                      flow=flow, z_only=z_only, switched=switched, pull=pull)

    def sigma_mode(self) -> str:
        """Where this segment's σ samples are evaluated: "double" (a second double-precision context) or "run" (the
        run's own context), from ``sigma_precision`` and the run's platform, precision and device (``fp64_check``
        opens a small double-precision context there once; the answer is kept)."""
        if self._sigma_mode is None:
            fp64 = False
            if self.sigma_request.strip().lower() != "run" and self.platform in OE.GPU_PLATFORMS:
                fp64 = OE.fp64_check(self.platform, self.device)[0]
            self._sigma_mode = OE.sigma_precision(self.sigma_request, self.platform, self.precision, fp64)
        return self._sigma_mode

    def sigma_evaluator(self, eng: Engine, model: OE.LammpsModel, box: Sequence[float]) -> Engine | SigmaContext:
        """Where the slab's σ samples are evaluated (``sigma_precision``; the module docstring)."""
        if self.sigma_mode() == "double":
            return SigmaContext(eng, model, OE.physics_from_setup(self.meta, "slab"), box)
        return eng

    def ta_setting(self, fresh: bool) -> dict:
        """How often this slab segment samples the test area on the fly (TA-DEFAULT): the folder's ``ta_every`` as
        set (0 = off), or the default for this platform and σ context (``openmm_engine.resolve_ta_every``: every
        200 fs where the σ samples go to the double-precision context, else off; a resumed segment does not start
        them mid-run). The run supervisor records the same decision, from the same inputs, in the segment's build."""
        req = OE.ta_requested(self.cfg.get("ta_every"))
        mode = self.sigma_mode() if req is None and self.platform in OE.GPU_PLATFORMS else "run"
        started = None if fresh else (self.folder / "test_area.txt").is_file()
        return OE.resolve_ta_every(req, self.platform, mode, float(self.cfg.get("timestep", 1.0)), started=started,
                                   precision=self.precision)

    def kb_interval(self, ev, fresh: bool = True) -> int:
        """Steps between σ samples: ``kb_every_double`` for samples in a separate double-precision context, else
        ``kb_every`` (0 = no samples). A resumed segment keeps the interval the run's ``sigma_kb.txt`` has so far (its
        last ``# sigma_precision`` line; ``kb_every`` for a file from before GPU-SCREEN-2), so the series keeps one
        spacing when a run moves between a GPU with FP64 and one without."""
        ke = int(self.cfg.get("kb_every") or 0)
        if not ke:
            return 0
        if not fresh and (self.folder / "sigma_kb.txt").is_file():
            from . import openmm_sigma as OS

            prev = OS.read_kb_precision(self.folder)
            return int(prev["segments"][-1]["every"]) if prev else ke
        if getattr(ev, "separate", False):
            return int(self.cfg.get("kb_every_double") or ke)
        return ke

    def header(self, eng: Engine, what: str) -> None:
        self.log.line(f"OpenMM {eng.mm.__version__} on {eng.platform} ({eng.precision} precision)"
                      + (f", {self.threads} CPU threads" if eng.platform == "CPU" and self.threads else "")
                      + f": {what}")

    def thermo_header(self, slab: bool) -> None:
        self.log.line("Step Time Temp PotEng KinEng TotEng Density Lx Ly Lz" if not slab else
                      "Step Time Temp PotEng KinEng TotEng Lx Ly Lz")

    def thermo_row(self, eng: Engine, step: int, t_ps: float, slab: bool) -> dict:
        th = eng.thermo(eng.state(energy=True))
        if not (math.isfinite(th["pe"]) and math.isfinite(th["ke"])):
            raise RunFailed(f"the energy is not finite at step {step} (the run blew up)")
        b = th["box"]
        base = (f"{step} {t_ps * 1000:.1f} {th['temp']:.4f} {th['pe']:.4f} {th['ke']:.4f} {th['pe'] + th['ke']:.4f}")
        self.log.line(base + (f" {th['density']:.6f}" if not slab else "") + f" {b[0]:.5f} {b[1]:.5f} {b[2]:.5f}")
        if self.guard:
            lo, hi = self.guard["t_band"]
            if getattr(self, "stage_name", "") == "warmup":   # a minimized box takes up kinetic energy: no low bound
                lo = 0.0
            why = thermo_problem(th["temp"], th["pe"], self.thermostat_T(eng), self.prev_pe, eng.n,
                                 t_band=(lo, hi), pe_kt=self.guard["pe_kt"])
            self.prev_pe = th["pe"]
            if why:
                raise RunFailed(f"{why} at step {step}: the run blew up (blow-up guard)")
        return th

    @staticmethod
    def thermostat_T(eng: Engine) -> float | None:
        """The integrator's temperature now (K): the stage's, or the cool's ramp."""
        try:
            t = eng.integrator.getTemperature()
        except Exception:  # noqa: BLE001 - an integrator without a temperature: no band
            return None
        return float(getattr(t, "_value", t))

    def performance(self, steps: int, wall: float, dt_fs: float) -> None:
        if steps <= 0 or wall <= 0:
            return
        sps = steps / wall
        nsday = sps * dt_fs * 86400.0 / 1e6
        self.log.line(f"Loop time of {wall:.4f} on 1 procs for {steps} steps with {self.model_atoms} atoms")
        self.log.line(f"Performance: {nsday:.3f} ns/day, {24.0 / nsday if nsday else 0.0:.3f} hours/ns, "
                      f"{sps:.3f} timesteps/s")

    def stage_temperature(self, stage: sim.Stage) -> float:
        """The thermostat's temperature at the start of ``stage`` (K): ``anneal_temperature`` in the melt-and-cool's
        anneal, else the run's (the cool's ramp then moves it; ``Cool``)."""
        t = float(self.cfg.get("temperature", 298.15))
        ta = self.cfg.get("anneal_temperature")
        if stage.name == "anneal" and ta is not None:
            return float(ta)
        return t

    def periodic_restart(self, eng: Engine, step: int) -> None:
        name = state_files(self.part.name)[self.restart_toggle]
        eng.save_xml(self.folder / name, step)
        self.restart_toggle ^= 1

    def pause(self, eng: Engine, step: int) -> None:
        eng.save_xml(self.folder / pause_file(self.part.name), step)
        self.log.line(f"QB_PAUSED {self.part.name} step {step}")

    @property
    def reweight_frames(self) -> int:
        """Steps between the frames of a bulk liquid and its gas (``md bulk-liquid --frames-ps``; ``md.reweight``); 0: none."""
        return int(self.cfg.get("frame_every") or 0) if self.meta.get("kind") == "bulk-liquid" else 0

    def start_state(self) -> int | None:
        """The checkpoint's step (None: from the part's start)."""
        if not self.checkpoint:
            return None
        step = xml_step(self.folder / self.checkpoint)
        if step is None:
            raise RunFailed(f"{self.checkpoint}: not a complete OpenMM state file")
        return step

    # ------------------------------------------------------------------ the stage loop
    def run_stage(self, eng: Engine, stage: sim.Stage, step: int, outputs: list, slab: bool) -> tuple[int, bool]:
        """Run ``stage`` from ``step`` to its end in chunks, writing the outputs; (step, paused)."""
        dt = float(stage.timestep_fs)
        eng.timestep(dt)
        # the warm-up and a lattice start's compression are thermostatted tightly (LAMMPS: Tdamp 50 fs), as the
        # minimized lattice turns kinetic energy into potential; the NPT and production use ``friction``
        self.stage_name = stage.name
        warm = stage.name in ("warmup", "compress")
        if eng.z_pressure is not None:               # the loosely packed layer of the other liquid closes up under pressure
            eng.context.setParameter(eng.barostat.PressureZ(), max(WARMUP_Z_ATM * OE.ATM_TO_BAR, eng.z_pressure) if warm
                                     else eng.z_pressure)
        eng.integrator.setFriction(WARMUP_FRICTION if warm else float(self.cfg.get("friction") or 1.0))
        # the thermostat's temperature: the run's, except in the melt-and-cool (SLAB-START-1), where the anneal holds
        # anneal_temperature and the cool's ramp (``Cool``, among the outputs) sets it from the step
        eng.integrator.setTemperature(self.stage_temperature(stage))
        periods = [self.pause_every, int(self.cfg.get("thermo_every") or 1000)]
        periods += [o.every for o in outputs if o.every]
        if stage.kind == "nvt" and stage.name == "compress":
            periods.append(100)
        if self.restart_every:
            periods.append(self.restart_every)
        chunk = 0
        for p in periods:
            chunk = p if chunk == 0 else math.gcd(chunk, p)
        k = eng.mts_every
        if k > 1 and (chunk % k or (stage.end - step) % k):
            raise RunFailed(f"multiple time stepping every {k} steps: the slab's intervals ({sorted(set(periods))} "
                            f"steps) and the stage's {stage.end - step} steps to go must all be multiples of {k}")
        thermo_every = int(self.cfg.get("thermo_every") or 1000)
        self.thermo_header(slab)
        t_ps = lambda s: (self.part.ns_at(s)) * 1000.0          # noqa: E731
        self.thermo_row(eng, step, t_ps(step), slab)
        for o in outputs:
            o.start(eng, step)
        t0, s0 = time.time(), step
        while step < stage.end:
            n = min(chunk - step % chunk, stage.end - step)
            eng.step(n)
            step += n
            for o in outputs:
                o.after(eng, step)
            if step % thermo_every == 0 or step == stage.end:
                self.thermo_row(eng, step, t_ps(step), slab)
            if self.restart_every and step % self.restart_every == 0 and step < stage.end:
                self.periodic_restart(eng, step)
            if step % self.pause_every == 0 and step < stage.end and self.stop_requested():
                self.performance(step - s0, time.time() - t0, dt)
                for o in outputs:
                    o.close()
                self.pause(eng, step)
                return step, True
        self.performance(step - s0, time.time() - t0, dt)
        for o in outputs:
            o.close()
        return step, False

    # ------------------------------------------------------------------ bulk
    def run_bulk(self) -> int:
        folder, cfg = self.folder, self.cfg
        model = OE.load_model(folder / "system.data", folder / "ff.params")
        self.model_atoms = model.n_atoms
        start = self.start_state()
        box0 = model.box_len
        eng = self.engine(model, "bulk", box0, barostat=True)
        eng.barostat.setFrequency(0)
        eng.context.reinitialize(preserveState=False)
        self.header(eng, f"bulk liquid, {model.n_atoms} atoms")
        stages = [s for s in self.part.stages]
        if start is None:
            OE.set_state(eng.context, model, velocities=False)
            st = eng.state(energy=True)
            self.log.line(f"QB_MIN start: PE {st.getPotentialEnergy()._value / OE.KCAL:.4f} kcal/mol")
            eng.mm.LocalEnergyMinimizer.minimize(eng.context, 10.0, 2000)
            st = eng.state(energy=True)
            self.log.line(f"QB_MIN end: PE {st.getPotentialEnergy()._value / OE.KCAL:.4f} kcal/mol")
            eng.context.setVelocitiesToTemperature(float(cfg.get("temperature", 298.15)), int(cfg.get("seed", 1)))
            step = 0
        else:
            step = eng.load_xml(folder / self.checkpoint)
            self.log.line(f"QB_RESUME bulk from {self.checkpoint} at step {step}")
        density_out = BulkDensity(folder / "bulk_density.txt", model, fresh=start is None)
        for stage in stages:
            if not stage.steps or step >= stage.end:
                continue
            if stage.kind == "npt":
                eng.barostat.setFrequency(int(cfg.get("barostat_every") or 25))
                eng.context.reinitialize(preserveState=True)
            outputs: list = [density_out] if stage.kind == "npt" else []
            if stage.kind == "npt" and self.reweight_frames:
                equil = int(round(float(self.meta.get("equil_ns") or 0.0) * 1e6 / float(stage.timestep_fs)))
                outputs.append(Frames(folder / "bulk.dcd", model, model.molecules(), self.reweight_frames,
                                      float(stage.timestep_fs), first=stage.start + equil, what="bulk"))
            if stage.name == "compress":
                outputs.append(Compress(eng, model, np.array(self.meta.get("box_target_A") or box0, dtype=float),
                                        stage))
            if stage.name == "cool" and cfg.get("anneal_temperature") is not None:
                outputs.append(Cool(float(cfg["anneal_temperature"]), float(cfg.get("temperature", 298.15)), stage))
            self.log.line(f"QB_STAGE bulk {stage.name} steps {max(step, stage.start)}-{stage.end} "
                          f"dt {stage.timestep_fs:g} fs")
            step, paused = self.run_stage(eng, stage, max(step, stage.start), outputs, slab=False)
            if paused:
                return 0
            if stage.kind == "npt":
                eng.barostat.setFrequency(0)
                eng.context.reinitialize(preserveState=True)
        if self.guard:
            th = eng.thermo(eng.state(energy=True))
            why = bulk_end_problem(th["temp"], th["density"], float(cfg.get("temperature", 298.15)),
                                   self.meta.get("density_pack_g_cm3"), t_band=self.guard["bulk_t_band"],
                                   rho_band=self.guard["bulk_rho_band"])
            if why:
                raise RunFailed(f"the bulk's end: {why}; not handed to the slab (no bulk_final.data; blow-up guard)")
        st = eng.state(positions=True, velocities=True)
        box = eng.box_A(st)
        x = wrap_molecules(eng.pos_A(st), box, model.masses, model.molecules())
        v = st.getVelocities(asNumpy=True)._value / 100.0
        write_data_like(folder / "system.data", folder / "bulk_final.data", x, v, box, step, model, "bulk NPT end")
        eng.save_xml(folder / FINAL_XML.format(part="bulk"), step)
        self.log.line(f"QB_BULK done: bulk_final.data written (box {box[0]:.6f} {box[1]:.6f} {box[2]:.6f})")
        return 0

    def minimize_and_heat(self, eng: Engine) -> None:
        """A packed start: minimized, then velocities at the run's temperature."""
        st = eng.state(energy=True)
        self.log.line(f"QB_MIN start: PE {st.getPotentialEnergy()._value / OE.KCAL:.4f} kcal/mol")
        eng.mm.LocalEnergyMinimizer.minimize(eng.context, 10.0, 2000)
        st = eng.state(energy=True)
        self.log.line(f"QB_MIN end: PE {st.getPotentialEnergy()._value / OE.KCAL:.4f} kcal/mol")
        eng.context.setVelocitiesToTemperature(float(self.cfg.get("temperature", 298.15)), int(self.cfg.get("seed", 1)))

    # ------------------------------------------------------------------ slab
    def run_slab(self) -> int:
        folder, cfg = self.folder, self.cfg
        start = self.start_state()
        vac = float(cfg.get("vacuum", 50.0))
        water = self.meta.get("kind") == "water-slab"      # md.water_slab: it starts as a slab, with no bulk before it
        if start is None and not water:
            model = OE.load_model(folder / "bulk_final.data", folder / "ff.params")
            mols = model.molecules()
            box_bulk = model.box_len.copy()
            x = model.positions - model.box_lo
            x = wrap_molecules(x, box_bulk, model.masses, mols)
            x[:, 2] += vac
            box = box_bulk.copy()
            box[2] += 2.0 * vac
            write_data_like(folder / "bulk_final.data", folder / "slab_start.data", x, model.velocities, box, 0,
                            model, "slab: the bulk box opened along z")
        model = OE.rigid_model(OE.load_model(folder / "slab_start.data", folder / "ff.params"), self.meta.get("rigid"))
        self.model_atoms = model.n_atoms
        box = model.box_len
        mols = model.molecules()
        fresh = start is None
        ta = self.ta_setting(fresh)                  # TA-DEFAULT: before test_area.txt is (re)written below
        te = int(ta["every"])
        oil = water and any(c.get("role") == "oil" for c in self.meta.get("components") or [])   # another liquid, no vacuum
        eng = self.engine(model, "slab", box, barostat=oil, z_only=oil,
                          shift=bool(int(cfg.get("kb_every") or 0) or te), mts=not oil)
        self.header(eng, f"{'two liquids' if oil else 'liquid-vapour slab'}, {model.n_atoms} atoms")
        if mts_text(cfg):
            self.log.line(f"QB_MTS {mts_text(cfg)}")
        settle = settle_steps(cfg)
        if start is None:
            OE.set_state(eng.context, model, velocities=not water)
            if water:
                self.minimize_and_heat(eng)
            eng.forces_changed()
            step = 0
            bulk_lz = float(cfg.get("slab_thickness") or 0.0) if water else box[2] - 2.0 * vac
            st_ = self.part.stages[-1]
            pe = int(cfg.get("kb_every") or 0) or int(cfg.get("frame_every") or 0) or int(cfg.get("pressure_every") or 10)
            (folder / "slab_box.txt").write_text(
                f"QB_SLAB lx {box[0]:.6f} ly {box[1]:.6f} lz {box[2]:.6f} zlo {0.0:.6f} zhi {box[2]:.6f} "
                f"dt {float(cfg.get('timestep', 1.0)):g} p_every {pe} settle_steps {settle} "
                f"production_steps {st_.end - settle} T {float(cfg.get('temperature', 298.15)):g} "
                f"rc {float(cfg.get('cutoff') or 12.0):g} bulk_lz {bulk_lz:.6f} engine openmm\n", encoding="utf-8")
        else:
            step = eng.load_xml(folder / self.checkpoint)
            self.log.line(f"QB_RESUME slab from {self.checkpoint} at step {step}")
        outputs: list = [Profile(folder / "density_profile.txt", model, cfg, fresh=fresh)]
        fe = int(cfg.get("frame_every") or 0)
        if fe:
            outputs.append(Frames(folder / "slab.dcd", model, mols, fe, float(cfg.get("timestep", 1.0)),
                                  first=first_frame_step(cfg)))
        ev = eng
        ke = 0
        if int(cfg.get("kb_every") or 0) or te:
            ev = self.sigma_evaluator(eng, model, box)
            ke = self.kb_interval(ev, fresh)
            self.log.line(f"QB_SIGMA samples: {ev.sigma_label}"
                          + (f" ({ev.check})" if getattr(ev, "check", "") else "")
                          + (f", every {ke} steps" if ke else ""))
        self.log.line(f"QB_TA test-area samples ({ta['source']}): {ta['why']}")
        if ke:
            outputs.append(KBSampler(folder / "sigma_kb.txt", eng, ke, float(cfg.get("kb_strain") or 1e-4),
                                     fresh=fresh, evaluator=ev, step=step))
        if te:
            outputs.append(TestArea(folder / "test_area.txt", eng, model, mols, te,
                                    float(cfg.get("ta_strain") or 5e-4), fresh=fresh, evaluator=ev, setting=ta,
                                    step=step))
        for stage in self.part.stages:
            if not stage.steps or step >= stage.end:
                continue
            self.log.line(f"QB_STAGE slab {stage.name} steps {max(step, stage.start)}-{stage.end} "
                          f"dt {stage.timestep_fs:g} fs")
            step, paused = self.run_stage(eng, stage, max(step, stage.start), outputs if stage.name != "warmup" else [],
                                          slab=True)
            if paused:
                return 0
        st = eng.state(positions=True, velocities=True)
        x = wrap_molecules(eng.pos_A(st), eng.box_A(st), model.masses, mols)
        v = st.getVelocities(asNumpy=True)._value / 100.0
        write_data_like(folder / "slab_start.data", folder / "slab_final.data", x, v, eng.box_A(st), step, model,
                        "slab NVT end")
        eng.save_xml(folder / FINAL_XML.format(part="slab"), step)
        self.log.line("QB_SLAB done")
        return 0

    # ------------------------------------------------------------------ gas (md.bulk)
    def run_gas(self) -> int:
        """The molecule in the gas phase: ``gas.data``'s copies, none of which sees another."""
        folder, cfg = self.folder, self.cfg
        model = OE.load_model(folder / "gas.data", folder / "ff.params")
        self.model_atoms = model.n_atoms
        start = self.start_state()
        eng = self.engine(model, "gas", model.box_len, barostat=False)
        self.header(eng, f"gas phase, {len(model.molecules())} copies that do not interact, {model.n_atoms} atoms")
        if start is None:
            OE.set_state(eng.context, model, velocities=False)
            eng.mm.LocalEnergyMinimizer.minimize(eng.context, 1.0, 2000)
            eng.context.setVelocitiesToTemperature(float(cfg.get("temperature", 298.15)), int(cfg.get("seed", 1)))
            step = 0
        else:
            step = eng.load_xml(folder / self.checkpoint)
            self.log.line(f"QB_RESUME gas from {self.checkpoint} at step {step}")
        energy = GasEnergy(folder / "gas_energy.txt", fresh=start is None)
        for stage in self.part.stages:
            if not stage.steps or step >= stage.end:
                continue
            self.log.line(f"QB_STAGE gas {stage.name} steps {max(step, stage.start)}-{stage.end} "
                          f"dt {stage.timestep_fs:g} fs")
            outputs: list = [energy] if stage.name == "gas" else []
            if stage.name == "gas" and self.reweight_frames:
                outputs.append(Frames(folder / "gas.dcd", model, model.molecules(), self.reweight_frames,
                                      float(stage.timestep_fs), first=stage.start + 1, what="gas"))
            step, paused = self.run_stage(eng, stage, max(step, stage.start), outputs, slab=True)
            if paused:
                return 0
        eng.save_xml(folder / FINAL_XML.format(part="gas"), step)
        self.log.line("QB_GAS done: gas_energy.txt written")
        return 0

    # ------------------------------------------------------------------ the driven flow (md.transport)
    def run_flow(self) -> int:
        """NVT under a cosine-shaped acceleration, one amplitude after the other: ``flow.txt`` (the flow's amplitude and
        the temperature without it) and ``molecule_yz.txt`` (the molecules' centres across the flow)."""
        from . import transport as TR

        folder, flow = self.folder, self.meta["flow"]
        model = OE.load_model(folder / TR.START_DATA, folder / "ff.params")
        self.model_atoms = model.n_atoms
        start = self.start_state()
        eng = self.engine(model, "flow", model.box_len, barostat=False, flow=flow)
        self.header(eng, f"cosine-shaped acceleration, {len(model.molecules())} molecules, {model.n_atoms} atoms, box "
                         + " x ".join(f"{b:.2f}" for b in model.box_len) + " A")
        if start is None:
            OE.set_state(eng.context, model, velocities=True)
            step = 0
        else:
            step = eng.load_xml(folder / self.checkpoint)
            self.log.line(f"QB_RESUME flow from {self.checkpoint} at step {step}")
        fresh = start is None
        outputs = [FlowSampler(folder / TR.FLOW_FILE, int(flow["sample_every"]), fresh),
                   MoleculeCentres(folder / TR.COM_FILE, model, int(flow["com_every"]), fresh)]
        for i, stage in enumerate(self.part.stages):
            if not stage.steps or step >= stage.end:
                continue
            a = float(flow["stages"][i // 2]["acceleration_nm_ps2"])            # settle and production of each amplitude
            eng.integrator.setAcceleration(a)
            self.log.line(f"QB_STAGE flow {stage.name} steps {max(step, stage.start)}-{stage.end} "
                          f"dt {stage.timestep_fs:g} fs, acceleration {a:g} nm/ps2")
            step, paused = self.run_stage(eng, stage, max(step, stage.start), outputs, slab=False)
            if paused:
                return 0
        eng.save_xml(folder / FINAL_XML.format(part="flow"), step)
        self.log.line(f"QB_FLOW done: {TR.FLOW_FILE} written")
        return 0

    # ------------------------------------------------------------------ a molecule switched off (md.solvation)
    def run_solvation(self) -> int:
        """The molecule fully in the liquid (warm-up under pressure, NPT), then the windows: ``solvation.txt`` gets the energy at
        every window's switches at each sample."""
        from . import alchemy as AL
        from . import solvation as SV

        folder, w = self.folder, self.meta["windows"]
        model = OE.rigid_model(OE.load_model(folder / SV.START_DATA, folder / "ff.params"), self.meta.get("rigid"))
        self.model_atoms = model.n_atoms
        start = self.start_state()
        eng = self.engine(model, "bulk", model.box_len, barostat=True, z_only=True, switched=int(w["solute_atoms"]))
        states = [(float(s["lambda_elec"]), float(s["lambda_vdw"])) for s in w["stages"]]
        self.header(eng, f"{self.meta['name']}, {len(states)} windows, {model.n_atoms} atoms")
        if start is None:
            OE.set_state(eng.context, model, velocities=False)
            self.minimize_and_heat(eng)
            step = 0
        else:
            step = eng.load_xml(folder / self.checkpoint)
            self.log.line(f"QB_RESUME solvation from {self.checkpoint} at step {step}")
        sampler = SwitchSampler(folder / SV.SAMPLES, int(w["sample_every"]), states, fresh=start is None)
        for stage in self.part.stages:
            if not stage.steps or step >= stage.end:
                continue
            k = next((i for i, s in enumerate(w["stages"]) if s["start"] == stage.start), None)
            here = states[k] if k is not None else (1.0, 1.0)
            for name, value in zip((AL.ELEC, AL.VDW), here, strict=True):
                eng.context.setParameter(name, value)
            sampler.window = k
            self.log.line(f"QB_STAGE solvation {stage.name} steps {max(step, stage.start)}-{stage.end} dt {stage.timestep_fs:g} fs"
                          + (f", charges {here[0]:g}, Lennard-Jones {here[1]:g}" if k is not None else ""))
            step, paused = self.run_stage(eng, stage, max(step, stage.start), [sampler] if k is not None else [], slab=False)
            if paused:
                return 0
        eng.save_xml(folder / FINAL_XML.format(part="solvation"), step)
        self.log.line(f"QB_SOLVATION done: {SV.SAMPLES} written")
        return 0

    # ------------------------------------------------------------------ a molecule through the surface of water (md.water_surface)
    def run_surface(self) -> int:
        """Two copies of the molecule held by springs, window by window: ``surface.txt`` gets their heights at each sample."""
        from . import water_surface as WS

        folder, w = self.folder, self.meta["windows"]
        model = OE.rigid_model(OE.load_model(folder / WS.START_DATA, folder / "ff.params"), self.meta.get("rigid"))
        self.model_atoms = model.n_atoms
        start = self.start_state()
        eng = self.engine(model, "slab", model.box_len, barostat=False, pull=w)

        self.header(eng, f"{self.meta['name']}, {len(w['stages'])} windows, {model.n_atoms} atoms")
        if start is None:
            OE.set_state(eng.context, model, velocities=False)
            self.minimize_and_heat(eng)
            step = 0
        else:
            step = eng.load_xml(folder / self.checkpoint)
            self.log.line(f"QB_RESUME surface from {self.checkpoint} at step {step}")
        sampler = HeightSampler(folder / WS.SAMPLES, w, model.masses[:int(w["atoms"])], fresh=start is None)
        for stage in self.part.stages:
            if not stage.steps or step >= stage.end:
                continue
            k = next((i for i, s in enumerate(w["stages"]) if s["start"] == stage.start), None)
            here = w["stages"][k or 0]
            WS.hold(eng.springs, eng.context, here["z"])
            sampler.window = k
            self.log.line(f"QB_STAGE surface {stage.name} steps {max(step, stage.start)}-{stage.end} dt {stage.timestep_fs:g} fs"
                          + (f", held at {' '.join(f'{z:g}' for z in here['z'])} A" if k is not None else ""))
            step, paused = self.run_stage(eng, stage, max(step, stage.start), [sampler] if k is not None else [], slab=True)
            if paused:
                return 0
        eng.save_xml(folder / FINAL_XML.format(part="surface"), step)
        self.log.line(f"QB_SURFACE done: {WS.SAMPLES} written")
        return 0

    def go(self) -> int:
        try:
            self.platform, self.precision = self.resolve_platform()
            if self.part.name == "bulk":
                return self.run_bulk()
            if self.part.name == "slab":
                return self.run_slab()
            if self.part.name == "gas":
                return self.run_gas()
            if self.part.name == "flow":
                return self.run_flow()
            if self.part.name == "solvation":
                return self.run_solvation()
            if self.part.name == "surface":
                return self.run_surface()
            raise RunFailed(f"part {self.part.name!r}: the OpenMM engine runs liquids (bulk, slab, gas, flow, solvation, surface)")
        except Exception as exc:  # noqa: BLE001 - every failure ends as QB_ERROR in the log
            self.log.line(f"QB_ERROR: {type(exc).__name__}: {str(exc).splitlines()[0] if str(exc) else ''}"[:300])
            import traceback

            for line in traceback.format_exc().splitlines():
                self.log.line("# " + line)
            return 1
        finally:
            self.log.close()


# ------------------------------------------------------------------------------------------- outputs
class Output:
    every = 0

    def start(self, eng: Engine, step: int) -> None:
        pass

    def after(self, eng: Engine, step: int) -> None:
        pass

    def close(self) -> None:
        pass


class BulkDensity(Output):
    """``fix ave/time 100 10 1000 v_rho v_vol v_lxv v_lyv v_lzv v_pev``: written at multiples of 1000 steps."""

    every = 100

    def __init__(self, path: Path, model: OE.LammpsModel, fresh: bool):
        self.path, self.model = path, model
        if fresh or not path.is_file():
            path.write_text("# Time-averaged data for fix rhoavg (QuantaBench OpenMM engine)\n"
                            "# TimeStep v_rho v_vol v_lxv v_lyv v_lzv v_pev\n", encoding="utf-8")
        self.acc: list[np.ndarray] = []

    def after(self, eng: Engine, step: int) -> None:
        if step % 100:
            return
        th = eng.thermo(eng.state(energy=True))
        b = th["box"]
        self.acc.append(np.array([th["density"], th["vol"], b[0], b[1], b[2], th["pe"]]))
        if step % 1000 == 0:
            m = np.mean(self.acc[-10:], axis=0)
            with open(self.path, "a", encoding="utf-8") as fh:
                fh.write(f"{step} " + " ".join(f"{v:.8g}" for v in m) + "\n")
            self.acc = []


class GasEnergy(Output):
    """``in.gas``'s ``fix ave/time 100 10 1000 v_qb_temp v_qb_pe``: written at multiples of 1000 steps."""

    every = 100

    def __init__(self, path: Path, fresh: bool):
        self.path = path
        if fresh or not path.is_file():
            path.write_text("# Time-averaged data for fix gasavg (QuantaBench OpenMM engine)\n"
                            "# TimeStep v_qb_temp v_qb_pe\n", encoding="utf-8")
        self.acc: list[tuple[float, float]] = []

    def after(self, eng: Engine, step: int) -> None:
        if step % 100:
            return
        th = eng.thermo(eng.state(energy=True))
        self.acc.append((th["temp"], th["pe"]))
        if step % 1000 == 0:
            t, pe = np.mean(self.acc[-10:], axis=0)
            with open(self.path, "a", encoding="utf-8") as fh:
                fh.write(f"{step} {t:.8g} {pe:.10g}\n")
            self.acc = []


class FlowSampler(Output):
    """``in.flow``'s ``fix ave/time``: every ``every`` steps the flow's amplitude (Å/fs) and the temperature without the
    flow, averaged over the integrator's samples since the row before."""

    def __init__(self, path: Path, every: int, fresh: bool):
        self.path, self.every = path, every
        if fresh or not path.is_file():
            path.write_text("# Time-averaged data for fix flow (QuantaBench OpenMM engine)\n"
                            "# TimeStep c_qb_cos[7] c_qb_cos\n", encoding="utf-8")

    def start(self, eng: Engine, step: int) -> None:
        eng.integrator.take()

    def after(self, eng: Engine, step: int) -> None:
        if step % self.every:
            return
        v, t = eng.integrator.take()
        if math.isfinite(v):
            with open(self.path, "a", encoding="utf-8") as fh:
                fh.write(f"{step} {v * 0.01:.8g} {t:.8g}\n")                   # nm/ps -> Å/fs


class SwitchSampler(Output):
    """``solvation.txt``: at every sample the window, the volume and the energy at each window's switches less that at the window's own
    (kcal/mol). The volume is the same for all, so the pressure needs no term."""

    def __init__(self, path: Path, every: int, states: list[tuple[float, float]], fresh: bool):
        self.path, self.every, self.states = path, every, states
        self.window: int | None = None
        if fresh or not path.is_file():
            path.write_text("# Samples of the solvation free energy (QuantaBench OpenMM engine)\n"
                            "# windows (charges, Lennard-Jones): " + " ".join(f"{e:g},{v:g}" for e, v in states) + "\n"
                            "# TimeStep window volume_A3 dU_kcal[each window]\n", encoding="utf-8")

    def after(self, eng: Engine, step: int) -> None:
        if step % self.every or self.window is None:
            return
        from . import alchemy as AL

        volume = float(np.prod(eng.box_A(eng.state())))
        here = self.states[self.window]
        charges, soft = {}, {}
        for e in {s[0] for s in self.states}:                        # the soft core does not see the charges, nor they it
            eng.context.setParameter(AL.ELEC, e)
            charges[e] = eng.state(energy=True, groups={OE.GROUPS["nonbonded"]}).getPotentialEnergy()._value / OE.KCAL
        for v in {s[1] for s in self.states}:
            eng.context.setParameter(AL.VDW, v)
            soft[v] = eng.state(energy=True, groups={AL.SOFTCORE_GROUP}).getPotentialEnergy()._value / OE.KCAL
        for name, value in zip((AL.ELEC, AL.VDW), here, strict=True):
            eng.context.setParameter(name, value)
        d = np.array([charges[e] - charges[here[0]] + soft[v] - soft[here[1]] for e, v in self.states])
        d = np.where(np.isfinite(d), np.clip(d, -AL.WALL, AL.WALL), AL.WALL)
        with open(self.path, "a", encoding="utf-8") as fh:
            fh.write(f"{step} {self.window} {volume:.3f} " + " ".join(f"{x:.6g}" for x in d) + "\n")


class HeightSampler(Output):
    """``surface.txt``: at every sample the window and the heights of the copies over the middle of the water (Å)."""

    def __init__(self, path: Path, windows: dict, weights, fresh: bool):
        self.path, self.every, self.windows, self.weights = path, int(windows["sample_every"]), windows, weights
        self.window: int | None = None
        self.rows: list[str] = []
        if fresh or not path.is_file():
            path.write_text("# Heights over the centre of the water (QuantaBench OpenMM engine)\n# TimeStep window, then the height of each copy (A), those of the upper surface first\n", encoding="utf-8")

    def after(self, eng: Engine, step: int) -> None:
        if step % self.every or self.window is None:
            return
        from . import water_surface as WS

        z = WS.heights_of(10.0 * eng.state(positions=True).getPositions(asNumpy=True)._value, self.weights, self.windows)
        self.rows.append(f"{step} {self.window} {' '.join(f'{x:.4f}' for x in z)}\n")
        if len(self.rows) >= 50:
            self.close()

    def close(self) -> None:
        if self.rows:
            with open(self.path, "a", encoding="utf-8") as fh:
                fh.write("".join(self.rows))
            self.rows = []


class MoleculeCentres(Output):
    """``in.flow``'s ``fix ave/time ... mode vector`` of ``compute com/chunk``: the molecules' unwrapped centres of mass
    along y and z (Å), a block of rows every ``every`` steps."""

    def __init__(self, path: Path, model: OE.LammpsModel, every: int, fresh: bool):
        self.path, self.every = path, every
        mols = model.molecules()
        self.order = np.concatenate(mols)
        self.starts = np.cumsum([0, *(len(m) for m in mols[:-1])])
        self.w = model.masses[self.order]
        self.mass = np.add.reduceat(self.w, self.starts)
        if fresh or not path.is_file():
            path.write_text("# Time-averaged data for fix com (QuantaBench OpenMM engine)\n"
                            "# TimeStep Number-of-rows\n# Row c_qb_com[2] c_qb_com[3]\n", encoding="utf-8")

    def after(self, eng: Engine, step: int) -> None:
        if step % self.every:
            return
        x = eng.pos_A(eng.state(positions=True))[self.order][:, 1:3] * self.w[:, None]
        c = np.add.reduceat(x, self.starts, axis=0) / self.mass[:, None]
        rows = "".join(f"{i} {a:.4f} {b:.4f}\n" for i, (a, b) in enumerate(c.tolist(), 1))
        with open(self.path, "a", encoding="utf-8") as fh:
            fh.write(f"{step} {len(c)}\n{rows}")


class Compress(Output):
    """A lattice start's NVT compression to the target box (LAMMPS' ``fix deform ... remap x``, with molecules moved
    as wholes): every 100 steps the box lengths move linearly toward the target."""

    every = 100

    def __init__(self, eng: Engine, model: OE.LammpsModel, target: np.ndarray, stage: sim.Stage):
        self.target, self.stage = target, stage
        self.mols, self.masses = model.molecules(), model.masses
        self.box0: np.ndarray | None = None

    def start(self, eng: Engine, step: int) -> None:
        self.box0 = eng.box_A(eng.state())
        self.s0 = step

    def after(self, eng: Engine, step: int) -> None:
        if step % 100 and step != self.stage.end:
            return
        frac = (step - self.s0) / max(1, self.stage.end - self.s0)
        new = self.box0 + (self.target - self.box0) * frac
        st = eng.state(positions=True)
        old = eng.box_A(st)
        x = eng.pos_A(st)
        com = molecule_com(x, self.masses, self.mols)
        eng.set_box(new)
        eng.set_positions(x + com * (new / old - 1.0))


class Cool(Output):
    """The melt-and-cool's linear cool (SLAB-START-1; LAMMPS: ``fix nvt temp T_anneal T`` with ``run ... start stop``):
    every 100 steps the thermostat's temperature moves linearly from ``t_from`` at the stage's start to ``t_to`` at its
    end. It is set from the step itself, so a segment resumed inside the cool continues the ramp where it stopped."""

    every = 100

    def __init__(self, t_from: float, t_to: float, stage: sim.Stage):
        self.t_from, self.t_to, self.stage = float(t_from), float(t_to), stage

    def temperature(self, step: int) -> float:
        span = max(1, int(self.stage.end) - int(self.stage.start))
        frac = min(1.0, max(0.0, (int(step) - int(self.stage.start)) / span))
        return self.t_from + (self.t_to - self.t_from) * frac

    def start(self, eng: Engine, step: int) -> None:
        eng.integrator.setTemperature(self.temperature(step))

    def after(self, eng: Engine, step: int) -> None:
        if step % 100 == 0 or step == self.stage.end:
            eng.integrator.setTemperature(self.temperature(step))


class Profile(Output):
    """``fix ave/chunk prof_every prof_repeat prof_freq`` of the mass density in ``bin`` Å slices along z from z = 0."""

    def __init__(self, path: Path, model: OE.LammpsModel, cfg: dict, fresh: bool):
        self.path, self.model = path, model
        self.every = int(cfg.get("profile_every") or 100)
        self.freq = int(cfg.get("profile_freq") or 10_000)
        self.repeat = int(cfg.get("profile_repeat") or 100)
        self.bin = float(cfg.get("profile_bin") or 0.5)
        if fresh or not path.is_file():
            path.write_text("# Chunk-averaged data for fix dprof and group all (QuantaBench OpenMM engine)\n"
                            "# Timestep Number-of-chunks Total-count\n# Chunk Coord1 Ncount density/mass\n",
                            encoding="utf-8")
        self.sum: np.ndarray | None = None
        self.cnt: np.ndarray | None = None
        self.n = 0

    def after(self, eng: Engine, step: int) -> None:
        if step % self.every:
            return
        if (step % self.freq) and (step % self.freq) <= self.freq - self.every * self.repeat:
            return
        st = eng.state(positions=True)
        box = eng.box_A(st)
        z = eng.pos_A(st)[:, 2] % box[2]
        nb = int(math.ceil(box[2] / self.bin - 1e-9))
        k = np.minimum((z / self.bin).astype(int), nb - 1)
        mass = np.bincount(k, weights=self.model.masses, minlength=nb)
        cnt = np.bincount(k, minlength=nb).astype(float)
        dens = mass / (box[0] * box[1] * self.bin) * AMU_A3_TO_G_CM3
        if self.sum is None:
            self.sum, self.cnt, self.n = np.zeros(nb), np.zeros(nb), 0
        elif len(self.sum) != nb:                    # a box that breathes along z: as many slices as its longest needs
            nb = max(nb, len(self.sum))
            self.sum, self.cnt = (np.pad(a, (0, nb - len(a))) for a in (self.sum, self.cnt))
            dens, cnt = (np.pad(a, (0, nb - len(a))) for a in (dens, cnt))
        self.sum += dens
        self.cnt += cnt
        self.n += 1
        if step % self.freq == 0:
            d, c = self.sum / self.n, self.cnt / self.n
            rows = [f"{step} {nb} {self.model.n_atoms}"]
            rows += [f"  {i + 1} {(i + 0.5) * self.bin:.4f} {c[i]:.6g} {d[i]:.8g}" for i in range(nb)]
            with open(self.path, "a", encoding="utf-8") as fh:
                fh.write("\n".join(rows) + "\n")
            self.sum, self.cnt, self.n = None, None, 0


def settle_steps(cfg: dict) -> int:
    """The slab's settle time in steps (``slab_box.txt``'s ``settle_steps``): the production starts there."""
    return int(round(float(cfg.get("settle_ns", 2.0)) * 1e6 / float(cfg.get("timestep", 1.0))))


def first_frame_step(cfg: dict) -> int:
    """The first step ``slab.dcd`` gets a frame at or after (OPENMM-2): the production's first, since the σ rerun, its
    check and the frame analyses (test area, isotropy) skip the settle part, so its frames only cost rerun time and
    disk; 0 with ``frames_in_settle`` (to view the slab settle), and for a folder written before OPENMM-2, which
    has no such key and keeps one series of frames from step 0."""
    return 0 if cfg.get("frames_in_settle", True) else settle_steps(cfg)


class Frames(Output):
    """Frames for OVITO and the σ rerun: ``slab.dcd`` every ``every`` steps (molecules whole, centres in the box), from
    step ``first`` on (``first_frame_step``). ``bulk.dcd`` and ``gas.dcd`` are the same for ``md.reweight``."""

    def __init__(self, path: Path, model: OE.LammpsModel, mols, every: int, dt_fs: float, first: int = 0,
                 what: str = "slab"):
        self.writer = dcd.DCDWriter(path, model.n_atoms, every, dt_fs * every / 1000.0,
                                    title=f"QuantaBench OpenMM engine: {what} frames every {every} steps")
        self.model, self.mols, self.every, self.first = model, mols, every, int(first)

    def _write(self, eng: Engine, step: int) -> None:
        if step < self.first:
            return
        nxt = self.writer.next_step()
        if nxt is not None and step != nxt:
            return
        st = eng.state(positions=True)
        box = eng.box_A(st)
        self.writer.write(step, wrap_molecules(eng.pos_A(st), box, self.model.masses, self.mols), box)

    def start(self, eng: Engine, step: int) -> None:
        if step % self.every == 0:
            self._write(eng, step)

    def after(self, eng: Engine, step: int) -> None:
        if step % self.every == 0:
            self._write(eng, step)


def sigma_tag(ev, every: int) -> str:
    """The ``# sigma_precision ...`` line of ``sigma_kb.txt`` / ``test_area.txt`` (``md.openmm_sigma.read_kb_precision``
    reads it): "double" or the run's precision, then where and how often."""
    return f"# sigma_precision {ev.precision} ({ev.sigma_label}); every {int(every)} steps\n"


class KBSampler(Output):
    """σ_inst = [U(+ε) − U(−ε)] / (2ε · 2A) every ``every`` steps (atoms moved with the box; the module docstring),
    evaluated by ``evaluator``: the run's ``Engine`` or a double-precision ``SigmaContext``. Below double precision
    ε is ``strain`` moved to where the two strained boxes round to float32 alike (``strain_for``, SIGMA-F32-1)."""

    def __init__(self, path: Path, eng: Engine, every: int, strain: float, fresh: bool, evaluator=None,
                 step: int | None = None):
        self.path, self.every, self.eps = path, int(every), float(strain)
        self.ev = evaluator if evaluator is not None else eng
        self._strains: dict[tuple[float, ...], float] = {}
        if fresh or not path.is_file():
            path.write_text(f"# Kirkwood-Buff sigma on the fly (QuantaBench OpenMM engine, {eng.platform} "
                            f"{eng.precision}): central difference of U over the area at constant volume, "
                            f"strain {self.eps:g}, atoms moved with the box\n"
                            + sigma_tag(self.ev, self.every)
                            + "# TimeStep sigma_mN_m dU_kcal (U(+eps) - U(-eps))\n", encoding="utf-8")
        elif step is not None:
            with open(path, "a", encoding="utf-8") as fh:        # a resumed segment says how it samples
                fh.write(f"# segment from step {int(step)}\n" + sigma_tag(self.ev, self.every))
        self.fh = open(path, "a", encoding="utf-8")  # noqa: SIM115

    def strain_for(self, box: Sequence[float]) -> float:
        """The strain of a sample in ``box`` (nm): ``strain`` in double precision; at single or mixed precision the
        nearby strain whose two strained boxes round to float32 alike (``float32_matched_strain``), found once per
        box and noted in the file (``# strain ...``)."""
        if str(self.ev.precision).lower() == "double":
            return self.eps
        key = tuple(float(v) for v in box)
        e = self._strains.get(key)
        if e is None:
            e = self._strains[key] = float32_matched_strain(key, self.eps)
            self.fh.write(f"# strain {e:.12g} in the box {key[0]:.12g} {key[1]:.12g} {key[2]:.12g} nm: {self.eps:g} "
                          "moved to where the strained boxes round to float32 alike (SIGMA-F32-1)\n")
        return e

    def sample(self, eng: Engine, step: int) -> None:
        st = eng.state(positions=True)
        x, box = eng.raw(st)
        ev = self.ev
        g = eng.strain_groups()
        e = self.strain_for(box)
        up = ev.energy_at(*strained(x, box, e, None), groups=g)
        um = ev.energy_at(*strained(x, box, -e, None), groups=g)
        if not ev.separate:
            eng.restore(st)
        area2 = 2.0 * box[0] * box[1] * 100.0                          # nm² -> Å², both interfaces
        du = (up - um) / OE.KCAL
        sig = du / (2.0 * e * area2) * KCAL_MOL_A2_TO_MN_M
        self.fh.write(f"{step} {sig:.8g} {du:.8g}\n")

    def start(self, eng: Engine, step: int) -> None:
        if step % self.every == 0:
            self.sample(eng, step)

    def after(self, eng: Engine, step: int) -> None:
        if step % self.every == 0:
            self.sample(eng, step)
            if step % (self.every * 50) == 0:
                self.fh.flush()

    def close(self) -> None:
        with contextlib.suppress(Exception):
            self.fh.flush()


def ta_tag(setting: dict | None, every: int) -> str:
    """The ``# ta_every ...`` line of ``test_area.txt`` (TA-DEFAULT; ``md.openmm_sigma.read_ta_setting`` reads it):
    the interval, whether it was set or the default, and why."""
    s = setting or {"every": int(every), "source": "set", "why": "as set (ta_every)"}
    fs = s.get("every_fs")
    fs = float(fs) if fs is not None else float(every)
    why = " ".join(str(s.get("why", "")).replace("σ", "sigma").split()).encode("ascii", "replace").decode("ascii")
    return f"# ta_every {int(s.get('every') or every)} steps ({fs:g} fs); {s.get('source', 'set')}; {why}\n"


class TestArea(Output):
    """Test-area samples (Gloor et al. 2005): ΔU(±ε) of the nonbonded groups with molecules moved as wholes, evaluated
    where the KB samples are (``evaluator``). ``setting``: ``openmm_engine.resolve_ta_every``'s record, written at
    the top (and, with ``step``, at a resumed segment's start) as a ``# ta_every ...`` line."""

    def __init__(self, path: Path, eng: Engine, model: OE.LammpsModel, mols, every: int, strain: float, fresh: bool,
                 evaluator=None, setting: dict | None = None, step: int | None = None):
        self.path, self.every, self.eps = path, int(every), float(strain)
        self.mols, self.masses = mols, model.masses
        self.ev = evaluator if evaluator is not None else eng
        self.groups = eng.strain_groups(OE.NONBONDED_ALL & set(eng.dyn_groups))     # MTS: the reciprocal group too
        if fresh or not path.is_file():
            path.write_text(f"# Test-area samples (QuantaBench OpenMM engine, {eng.platform} {eng.precision}): "
                            f"nonbonded energy change when the area grows by a factor (1 + eps) at constant volume, "
                            f"molecules moved as wholes, eps = +-{self.eps:g}; area A = Lx*Ly of one interface\n"
                            + sigma_tag(self.ev, self.every) + ta_tag(setting, self.every)
                            + "# TimeStep dU_plus_kcal dU_minus_kcal area_A2\n", encoding="utf-8")
        elif step is not None:
            with open(path, "a", encoding="utf-8") as fh:        # a resumed segment says how it samples
                fh.write(f"# segment from step {int(step)}\n" + sigma_tag(self.ev, self.every)
                         + ta_tag(setting, self.every))
        self.fh = open(path, "a", encoding="utf-8")  # noqa: SIM115

    def sample(self, eng: Engine, step: int) -> None:
        ev = self.ev
        if ev.separate:
            st = eng.state(positions=True)
            x, box = eng.raw(st)
            u0 = ev.energy_at(x, box, groups=self.groups)
        else:
            st = eng.state(positions=True, energy=True, groups=self.groups)
            x, box = eng.raw(st)
            u0 = st.getPotentialEnergy()._value
        com = molecule_com(x, self.masses, self.mols)
        up = ev.energy_at(*strained(x, box, self.eps, com), groups=self.groups)
        um = ev.energy_at(*strained(x, box, -self.eps, com), groups=self.groups)
        if not ev.separate:
            eng.restore(st)
        self.fh.write(f"{step} {(up - u0) / OE.KCAL:.8g} {(um - u0) / OE.KCAL:.8g} {box[0] * box[1] * 100:.6f}\n")

    def start(self, eng: Engine, step: int) -> None:
        if step % self.every == 0:
            self.sample(eng, step)

    def after(self, eng: Engine, step: int) -> None:
        if step % self.every == 0:
            self.sample(eng, step)

    def close(self) -> None:
        with contextlib.suppress(Exception):
            self.fh.flush()


# ------------------------------------------------------------------------------------------- command line
def main(argv: Sequence[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m quantabench.md.openmm_run")
    ap.add_argument("folder")
    ap.add_argument("--part", required=True, choices=["bulk", "slab", "gas", "flow", "solvation", "surface"])
    ap.add_argument("--log", required=True)
    ap.add_argument("--checkpoint")
    ap.add_argument("--platform", default="auto")
    ap.add_argument("--precision", default="auto")
    ap.add_argument("--device")
    ap.add_argument("--threads", type=int)
    ap.add_argument("--sigma-precision", choices=list(OE.SIGMA_PRECISIONS),
                    help="where σ samples are evaluated (default: the folder's sigma_precision, else auto)")
    args = ap.parse_args(argv)
    if args.threads:
        os.environ["OPENMM_CPU_THREADS"] = str(args.threads)
    r = Runner(Path(args.folder).resolve(), args.part, args.log, checkpoint=args.checkpoint, platform=args.platform,
               precision=args.precision, device=args.device, threads=args.threads,
               sigma_precision=args.sigma_precision)
    return r.go()


if __name__ == "__main__":
    sys.exit(main())
