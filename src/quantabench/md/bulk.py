"""A bulk liquid and the same molecule in the gas phase: density, heat of vaporization and more (SIM-2).

``write_bulk_liquid`` writes a run folder with two parts:

* **bulk** (``in.bulk``, the liquid slab's own bulk stages, ``md.liquid``): the packed box, minimize, warm-up, [a
  lattice start's compression], then NPT at T and P for ``equil_ns + production_ns``. The box is a cube.
* **gas** (``in.gas``): ``gas_copies`` copies of the molecule that do not see each other (LAMMPS: ``neigh_modify
  exclude molecule/inter``; OpenMM: only the pairs inside a molecule exist), with no cutoff that a molecule can reach
  and Langevin dynamics at T: the ideal gas at the same temperature, with the same force field.

The start (BULK-START-1). The gas copies start from the lowest conformer of QuantaBench's own search (MMFF94s), the
liquid from the same one or, where the molecule has a backbone torsion, from several. With ``conformers_from`` both
start from the conformers of a QuantaBench run folder instead, in the same shares. A ring may keep the shape it starts
in for the whole run, so it needs the right one, and the same one in the liquid and in the gas: otherwise ΔHvap would
hold the energy between the two shapes.

``md.bulk_analysis`` reads both: the density, ΔHvap = ⟨U⟩gas − ⟨U⟩liquid/N + RT, the cohesive energy density and the
solubility parameter, the thermal expansion and the compressibility from the NPT fluctuations.

The folder is one of ``md run`` (the run supervisor: pause, resume, the Jobs dock), on LAMMPS or OpenMM. Its
``liquid_setup.json`` has the liquid slab's layout with ``"kind": "bulk-liquid"``, a ``"gas"`` block and a
``"references"`` block, so the engines, the pre-flight checks and the blow-up guard read it as they read a slab's.

Long range. In a uniform liquid both treatments are sound: ``ewald`` (full long-range dispersion: LAMMPS' pppm/disp,
OpenMM's LJ-PME) and ``cutoff`` (an LJ cutoff with the homogeneous tail correction in the energy and the pressure).
``auto`` takes LJ-PME on OpenMM, the slabs' own setting, so a bulk run gives the density a slab of the same model would
have, and the cutoff with its tail on LAMMPS, where pppm/disp runs on the CPU only and is several times slower.
"""

from __future__ import annotations

import json
import math
from collections.abc import Mapping
from dataclasses import asdict, dataclass, replace
from datetime import datetime
from pathlib import Path

import numpy as np

from .. import __version__
from . import liquid as L
from . import sim
from .forcefield import TypedMolecule, choice_lines, molar_volume_A3

KIND = "bulk-liquid"
LIQUID_FRAMES, GAS_FRAMES = "bulk.dcd", "gas.dcd"      # with ``frames_ps`` (md.basis_sums reads them)
LONG_RANGE = ("auto", "ewald", "cutoff")
#: the box's edge is at least this much longer than twice the cutoff (Å), so the NPT may shrink it
BOX_MARGIN_A = 6.0
MIN_MOLECULES = 300
GAS_SPACING_MIN_A = 60.0
GAS_CUTOFF_MIN_A = 25.0


@dataclass
class BulkLiquidConfig:
    """The choices of a bulk-liquid run (times in ns or ps, lengths in Å, T in K, P in atm)."""

    temperature: float = 298.15
    pressure_atm: float = 1.0
    molecules: int | None = None             # None: at least MIN_MOLECULES and a box that clears the cutoff
    equil_ns: float = 0.5                    # NPT before the production; the analysis may find that it needs more
    production_ns: float = 5.0
    timestep: float = 1.0                    # fs; 2 only for molecules without hydrogen
    engine: str = "lammps"                   # lammps | openmm
    long_range: str = "auto"                 # auto | ewald | cutoff (module docstring)
    cutoff: float = 12.0
    density: float | None = None             # g/cm³ to pack at; None: the estimate
    packing: str = "auto"
    seed: int = 20261120
    conformers: int | str = "auto"           # the start's conformers, as md.liquid.LiquidSlabConfig (CONF-START-1)
    conformer_window: float = 3.0            # kcal/mol above the lowest conformer that the ensemble may take
    conformers_from: str = ""                # a QuantaBench run folder whose conformers the liquid and the gas start from
    stereo: str = "warn"                     # stereo the SMILES leaves open: warn | error (STEREO-1)
    # the gas phase
    gas: bool = True
    gas_copies: int = 64
    gas_equil_ps: float = 100.0
    gas_ns: float = 1.0                      # per copy: 64 copies x 1 ns
    # frames for md.reweight (OpenMM): ps between the frames of the liquid's production and of the gas; 0 = none
    frames_ps: float = 0.0
    # measured values the report compares with (optional)
    reference_density: float | None = None   # g/cm³
    reference_dhvap: float | None = None     # kJ/mol
    reference_note: str = ""

    def check(self) -> None:
        if self.long_range not in LONG_RANGE:
            raise ValueError(f"long range {self.long_range!r}: {', '.join(LONG_RANGE)}")
        if self.engine not in L.ENGINES:
            raise ValueError(f"engine {self.engine!r}: {' or '.join(L.ENGINES)}")
        for name in ("equil_ns", "production_ns", "temperature", "timestep", "cutoff"):
            if not float(getattr(self, name)) > 0:
                raise ValueError(f"{name} must be more than 0")
        if float(self.frames_ps) < 0:
            raise ValueError("frames_ps: 0 (no frames) or a time in ps")
        if self.frames_ps and self.engine != "openmm":
            raise ValueError("frames (for the force field's gradients) are saved by the OpenMM engine only")
        if self.gas and (int(self.gas_copies) < 1 or float(self.gas_ns) <= 0 or float(self.gas_equil_ps) < 0):
            raise ValueError("the gas phase needs at least one copy and a run time above 0")

    @property
    def method(self) -> str:
        """"ewald" or "cutoff" (``auto`` resolved for the engine)."""
        if self.long_range != "auto":
            return self.long_range
        return "ewald" if self.engine == "openmm" else "cutoff"

    @property
    def dispersion(self) -> str:
        return "ewald" if self.method == "ewald" else f"cutoff{float(self.cutoff):g}"


def n_molecules(tm: TypedMolecule, density: float, cfg: BulkLiquidConfig) -> int:
    """The molecules of the box: as set, or at least ``MIN_MOLECULES`` and enough for a cube that stays above twice
    the cutoff with ``BOX_MARGIN_A`` to spare."""
    if cfg.molecules:
        return int(cfg.molecules)
    edge = 2.0 * float(cfg.cutoff) + BOX_MARGIN_A
    return max(MIN_MOLECULES, int(math.ceil(edge**3 / molar_volume_A3(tm, density))))


def liquid_config(tm: TypedMolecule, density: float, cfg: BulkLiquidConfig) -> L.LiquidSlabConfig:
    """The ``LiquidSlabConfig`` whose bulk stages this run uses: a cube of ``n_molecules``; nothing of the slab."""
    cfg.check()
    n = n_molecules(tm, density, cfg)
    edge = (n * molar_volume_A3(tm, density)) ** (1.0 / 3.0)
    if edge <= 2.0 * float(cfg.cutoff) + 1.0:
        raise ValueError(f"{n} molecules make a {edge:.1f} Å box, too small for a {float(cfg.cutoff):g} Å cutoff "
                         f"(needs more than {2 * float(cfg.cutoff) + 1:g} Å): more molecules or a shorter cutoff")
    out = L.LiquidSlabConfig(temperature=float(cfg.temperature), pressure_atm=float(cfg.pressure_atm),
                             dispersion=cfg.dispersion, cutoff=float(cfg.cutoff), lateral=edge, n_molecules=n,
                             density=cfg.density, packing=cfg.packing, seed=int(cfg.seed), engine=cfg.engine,
                             bulk_ns=float(cfg.equil_ns) + float(cfg.production_ns), dump_every=0, frame_every=0,
                             kb_every=0, ta_every=0, reference_density=cfg.reference_density,
                             reference_note=cfg.reference_note, conformers=cfg.conformers,
                             conformer_window=float(cfg.conformer_window), conformers_from=str(cfg.conformers_from or ""),
                             stereo=cfg.stereo)
    if float(cfg.timestep) != float(out.timestep):
        out = L.at_timestep(out, float(cfg.timestep))
    if cfg.frames_ps:
        out = replace(out, frame_every=frame_steps(out, float(cfg.frames_ps)))
    return out


def frame_steps(cfg: L.LiquidSlabConfig, ps: float) -> int:
    """``ps`` between frames in steps. A frame falls on a row of the log, so that its energy can be checked
    (``md.basis_sums.check``), and a restart file on a frame."""
    dt = float(cfg.timestep)
    fits = [k * int(cfg.thermo_every) for k in range(1, int(cfg.restart_every) // int(cfg.thermo_every) + 1)
            if int(cfg.restart_every) % math.lcm(k * int(cfg.thermo_every), int(cfg.profile_freq)) == 0]
    steps = ps * 1000.0 / dt
    for f in fits:
        if abs(f - steps) < 0.5:
            return f
    raise ValueError(f"frames every {ps:g} ps do not fit the run's restart files: "
                     f"{', '.join(f'{f * dt / 1000:g}' for f in fits)} ps do")


# ------------------------------------------------------------------------------------------------ the gas phase
def molecule_span(tm: TypedMolecule) -> float:
    """An upper bound on the distance between two atoms of the molecule (Å): the longest bond path, stretched out."""
    n = tm.n_atoms
    nb: list[list[int]] = [[] for _ in range(n)]
    for i, j, _t in tm.bonds:
        nb[i].append(j)
        nb[j].append(i)
    longest = 0
    for s in range(n):
        seen, frontier, depth = {s}, [s], 0
        while frontier:
            frontier = [k for i in frontier for k in nb[i] if k not in seen and not seen.add(k)]
            depth += bool(frontier)
        longest = max(longest, depth)
    return 1.6 * longest + 2.0


def gas_record(tm: TypedMolecule, cfg: BulkLiquidConfig) -> dict | None:
    """The gas phase as ``liquid_setup.json`` records it (None without one)."""
    if not cfg.gas:
        return None
    rc = max(GAS_CUTOFF_MIN_A, math.ceil(molecule_span(tm)))
    return {"copies": int(cfg.gas_copies), "equil_ps": float(cfg.gas_equil_ps), "ns": float(cfg.gas_ns),
            "warmup_ps": 5.0, "cutoff_A": rc, "spacing_A": max(GAS_SPACING_MIN_A, 2.0 * rc + 10.0),
            "langevin_damp_fs": 100.0}


def gas_positions(tm: TypedMolecule, gas: Mapping, ensemble: L.ConformerEnsemble | None = None
                  ) -> tuple[np.ndarray, tuple[float, float, float]]:
    """(positions, box) of the copies on a cubic grid, each in ``tm.positions`` or, with ``ensemble``, in its conformers
    by their weights (``ensemble.counts``)."""
    n, a = int(gas["copies"]), float(gas["spacing_A"])
    k = int(math.ceil(n ** (1.0 / 3.0) - 1e-9))
    shapes, counts = ([tm.positions], [n]) if ensemble is None else (ensemble.positions, ensemble.counts(n))
    centred = [p - p.mean(axis=0) for p in shapes]
    cells = [(i, j, m) for i in range(k) for j in range(k) for m in range(k)][:n]
    pos = np.concatenate([centred[s] + a * (np.array(c, dtype=float) + 0.5)
                          for s, c in zip(np.repeat(np.arange(len(shapes)), counts), cells)])
    edge = max(k * a, 2.0 * float(gas["cutoff_A"]) + 5.0)
    return pos, (edge, edge, edge)


def start_notes(ensemble: L.ConformerEnsemble, n: int, gas: Mapping | None) -> list[str]:
    """What README.txt and the command say of a start from a run folder's conformers (``pack_box`` has said how many
    molecules each has when there are several)."""
    one = len(ensemble.positions) == 1
    out = [f"one conformer in all {n} molecules ({ensemble.method})"] if one else []
    out += ensemble.notes
    if gas:
        copies = "/".join(str(c) for c in ensemble.counts(int(gas["copies"])))
        out.append(f"the gas copies start from the same conformer{'' if one else f's, {copies}'}")
    return out


def gas_steps(cfg: L.LiquidSlabConfig, gas: Mapping) -> tuple[int, int, int]:
    """The gas phase's last steps: (warm-up, equilibration, production)."""
    dt = float(cfg.timestep)
    w = L._steps(float(gas["warmup_ps"]) * 1000.0 / (0.5 * dt))
    e = w + L._steps(float(gas["equil_ps"]) * 1000.0 / dt)
    return w, e, e + L._steps(float(gas["ns"]) * 1e6 / dt)


def gas_input(tm: TypedMolecule, cfg: L.LiquidSlabConfig, gas: Mapping) -> str:
    """``in.gas``: the non-interacting copies with Langevin dynamics. ``suffix off``: the GPU package builds its own
    neighbour lists, which cannot leave out the pairs between molecules, and the box is nearly empty anyway."""
    w, e, end = gas_steps(cfg, gas)
    lj, cl = tm.special_lj, tm.special_coul
    damp = float(gas["langevin_damp_fs"])
    out = [x for x in L._header(tm, cfg, f"gas phase, {gas['copies']} copies that do not interact")
           if not x.startswith("# dispersion variant")]
    out += ["log             log.gas", "suffix          off", ""]
    out += [f"variable T              index {cfg.temperature:g}       # K",
            f"variable dt             index {cfg.timestep:g}          # fs",
            f"variable seed           index {cfg.seed}",
            f"variable damp           index {damp:g}        # fs, Langevin",
            f"variable thermo_every   index {cfg.thermo_every}",
            f"variable pause_every    index {cfg.pause_every}       # steps between the checks for a STOP file",
            f"variable warmup_end     equal {w}", f"variable equil_end      equal {e}",
            f"variable gas_end        equal {end}", ""]
    out += ["units           real", "atom_style      full", "boundary        p p p"]
    for kind, terms in (("bond", tm.bonds), ("angle", tm.angles), ("dihedral", tm.dihedrals),
                        ("improper", tm.impropers)):
        if terms:
            out.append(f"{kind}_style{' ' * (10 - len(kind))}{tm.styles[kind]}")
    out += [f"special_bonds   lj {lj[0]:g} {lj[1]:g} {lj[2]:.10g} coul {cl[0]:g} {cl[1]:g} {cl[2]:.10g}",
            f"pair_style      lj/cut/coul/cut {float(gas['cutoff_A']):g}      # longer than the molecule: every pair "
            "inside it counts in full",
            f"pair_modify     mix {tm.mixing}",
            "read_data       gas.data", "include         ff.params", "neighbor        2.0 bin",
            "neigh_modify    exclude molecule/inter all delay 0 every 1 check yes    # no copy sees another one", ""]
    out += L.pause_lines()
    out += ["thermo_style    custom step time temp press pe ke etotal lx ly lz",
            "thermo          ${thermo_every}", "thermo_modify   flush yes", "",
            "# --- 1. minimize ---", "minimize        1.0e-6 1.0e-8 1000 10000", "reset_timestep  0", ""]
    out += L.guard_lines(cfg, warmup=True)
    out += ["# --- 2. warm-up at half the time step ---",
            "velocity        all create ${T} ${seed} dist gaussian mom yes rot no",
            "timestep        $(0.5*v_dt)", "fix             nve all nve",
            "fix             bath all langevin ${T} ${T} 50.0 $(v_seed+1)",
            "run             ${warmup_end} upto", *L.guard_check(cfg), L.pause_check("gas", "warmup_end"),
            "unfix           bath", *L.guard_after_warmup(cfg), "",
            "# --- 3. equilibration, then production: 1-ps averages of the temperature and the energy ---",
            "timestep        ${dt}", "fix             bath all langevin ${T} ${T} ${damp} $(v_seed+2)",
            "run             ${equil_end} upto", *L.guard_check(cfg), L.pause_check("gas", "equil_end"),
            "compute         qb_t all temp", "variable        qb_temp equal c_qb_t", "variable        qb_pe equal pe",
            "fix             gasavg all ave/time 100 10 1000 v_qb_temp v_qb_pe file gas_energy.txt",
            "run             ${gas_end} upto", *L.guard_check(cfg), L.pause_check("gas", "gas_end"),
            "unfix           gasavg", "write_data      gas_final.data nocoeff",
            'print           "QB_GAS done: gas_energy.txt written"', ""]
    return "\n".join(out) + "\n"


# ------------------------------------------------------------------------------------------------ the run record
def protocol_for(cfg: L.LiquidSlabConfig, compress: bool, gas: Mapping | None, equil_ns: float) -> sim.Protocol:
    """The parts as ``md.sim`` data: the slab protocol's bulk part, then the gas."""
    slab = L.protocol_for(cfg, compress)
    bulk = slab.part("bulk")
    for s in bulk.stages:
        if s.name == "npt":
            s.description = (f"NPT at {cfg.temperature:g} K, {cfg.pressure_atm:g} atm: {equil_ns:g} ns to equilibrate, "
                             f"{cfg.bulk_ns - equil_ns:g} ns of production")
    if cfg.frame_every:
        bulk.outputs.append(sim.OutputFile(LIQUID_FRAMES, "dcd", int(cfg.frame_every), rewrites_start=True))
    parts = [bulk]
    if gas:
        w, e, end = gas_steps(cfg, gas)
        dt = float(cfg.timestep)
        openmm = cfg.engine == "openmm"
        parts.append(sim.Part(
            "gas", "liquid_setup.json" if openmm else "in.gas", "log.gas", stages=[
                sim.Stage("minimize", "minimize", 0, 0, dt, "each copy"),
                sim.Stage("warmup", "nvt", 0, w, dt / 2, f"Langevin {gas['warmup_ps']:g} ps at {dt / 2:g} fs"),
                sim.Stage("equil", "nvt", w, e, dt, f"Langevin {gas['equil_ps']:g} ps"),
                sim.Stage("gas", "production", e, end, dt, f"Langevin {gas['ns']:g} ns x {gas['copies']} copies")],
            outputs=[sim.OutputFile("gas_energy.txt", "ave/time", 1000, rewrites_start=False),
                     *([sim.OutputFile(GAS_FRAMES, "dcd", int(cfg.frame_every), rewrites_start=True)]
                       if cfg.frame_every else [])],
            restart_files=["gas.state.a.xml", "gas.state.b.xml"] if openmm else [],
            resume="restart" if openmm else "rerun",      # LAMMPS: minutes, so a paused gas part starts again
            done_tag="QB_GAS done", product="gas_energy.txt", needs=["gas.data", "ff.params"]))
    return sim.Protocol(KIND, "Bulk liquid: density and heat of vaporization", parts, dispersion=cfg.dispersion,
                        restart_every=int(cfg.restart_every), pause_every=int(cfg.pause_every), guard=cfg.guard_record)


def run_record(tm: TypedMolecule, cfg: L.LiquidSlabConfig, meta: Mapping) -> sim.Run:
    """The ``md.sim.Run`` of a bulk-liquid folder, from its ``liquid_setup.json``."""
    base = L.run_record(tm, cfg, meta)
    gas = meta.get("gas")
    system = replace(base.system, name=f"{tm.name} bulk liquid", kind="bulk",
                     box={"edge_A": cfg.lateral, "packed_A": meta.get("box_packed_A"),
                          "target_A": meta.get("box_target_A")})
    checks = [c for c in base.parameterization.checks if "lateral" not in str(c.get("check"))]
    checks.append({"check": "box edge > 2 x cutoff + 1 Å", "ok": float(cfg.lateral) > 2 * float(cfg.cutoff) + 1})
    base.parameterization.checks = checks
    if isinstance(base.parameterization.physics.get("engine"), dict):         # OpenMM: nothing of the slab's σ
        for k in ("sigma", "sigma_precision", "ta_every", "test_area", "note"):
            base.parameterization.physics["engine"].pop(k, None)
    notes = [n for n in base.notes if not n.startswith("OpenMM engine: ")]
    if gas:
        notes.append(f"the gas phase: {gas['copies']} copies that do not interact, Langevin, {gas['ns']:g} ns each")
    return sim.Run(KIND, name=tm.name, system=system, parameterization=base.parameterization,
                   protocol=protocol_for(cfg, meta.get("packing") == "lattice", gas, float(meta["equil_ns"])),
                   engine=cfg.engine, variant=base.variant, notes=notes)


# ------------------------------------------------------------------------------------------------ the folder
@dataclass
class BulkSetup:
    out_dir: Path
    config: L.LiquidSlabConfig
    choices: BulkLiquidConfig
    n_molecules: int
    n_atoms: int
    box: tuple[float, float, float]
    density: float
    density_source: str
    packing: str
    gas: dict | None
    notes: list[str]
    findings: list
    files: list[Path]


def _readme(tm: TypedMolecule, s: BulkSetup) -> str:
    c, g = s.config, s.gas
    out = [f"QuantaBench {__version__}: bulk liquid of {tm.name}" + (" and its gas phase" if g else ""), "=" * 60, "",
           "WHAT THIS SIMULATES",
           f"  Liquid: {s.n_molecules} molecules of {tm.name} ({tm.smiles}), {s.n_atoms} atoms, M = {tm.mass:.3f} g/mol,",
           f"  packed ({s.packing}) at {s.density:.4f} g/cm3 ({s.density_source}), a cube of {s.box[0]:.2f} A.",
           f"  NPT at {c.temperature:g} K and {c.pressure_atm:g} atm: {s.choices.equil_ns:g} ns to equilibrate, "
           f"{s.choices.production_ns:g} ns of production, time step {c.timestep:g} fs.",
           "  Long range: " + ("full long-range dispersion (LAMMPS pppm/disp, OpenMM LJ-PME)" if s.choices.method == "ewald"
                              else f"LJ cutoff {float(c.cutoff):g} A with the homogeneous tail correction (valid in a "
                                   "uniform liquid)") + "; Coulomb: particle-mesh Ewald."]
    if g:
        out += [f"  Gas: {g['copies']} copies of the molecule that do not see each other, Langevin at {c.temperature:g} K, "
                f"{g['equil_ps']:g} ps + {g['ns']:g} ns.", "  No long-range method: every pair inside the molecule counts in "
                "full, none between molecules."]
    if s.choices.frames_ps:
        out += [f"  Frames every {s.choices.frames_ps:g} ps: {LIQUID_FRAMES}" + (f", {GAS_FRAMES}" if g else "")
                + " (md ff-gradients: how the results change with each parameter)."]
    out += ["", "WHAT IT GIVES (quantabench-cli md bulk-properties .)",
            "  The density; the heat of vaporization <U>gas - <U>liquid/N + RT; the cohesive energy density and the",
            "  Hildebrand solubility parameter; the thermal expansion and the isothermal compressibility from the NPT",
            "  fluctuations. bulk_properties.md and .json.", "",
            "WHAT IT LEAVES OUT",
            "  The heat of vaporization has no corrections for polarization, for quantum vibrations or for the vapour's",
            "  non-ideality (typically 1-2 kJ/mol together).", "",
            "FORCE FIELD", f"  {tm.label}.", *(f"  {x}" for x in choice_lines(tm)),
            f"  Mixing: {tm.mixing}. 1-4 scaling: LJ {tm.special_lj[2]:g}, Coulomb {tm.special_coul[2]:.6g}.",
            "  Every coefficient: ff.params; its source: liquid_setup.json."]
    if tm.overrides:
        out += ["  Overridden parameters:"] + [f"    {k}: {L.override_text(v)}" for k, v in tm.overrides.items()]
    out += ["  References:"] + [f"    - {r}" for r in tm.references]
    if tm.notes or s.notes:
        out += ["  Notes:"] + [f"    - {n}" for n in [*tm.notes, *s.notes]]
    out += ["", "HOW TO RUN", f"  quantabench-cli md run {s.out_dir.name}        (pause: md pause, continue: md resume)"]
    if c.engine == "lammps":
        out += ["  or by hand: lmp -in in.bulk" + (" && lmp -in in.gas" if g else "")]
    return "\n".join(out) + "\n"


def write_bulk_liquid(tm: TypedMolecule, out_dir: str | Path, config: BulkLiquidConfig | None = None, *,
                      density_estimate: float | None = None, density_source: str = "", force: bool = False) -> BulkSetup:
    """Write a runnable bulk-liquid folder for the typed molecule ``tm`` (module docstring). The pre-flight checks run
    first; an error raises ``preflight.PreflightError`` unless ``force``."""
    from . import preflight as PF

    ch = config or BulkLiquidConfig()
    tm.check()
    if abs(tm.net_charge) > 1e-6:
        raise ValueError("the molecule is not neutral")
    rho = ch.density or density_estimate
    if not rho:
        raise ValueError("no density to pack at: pass config.density or density_estimate")
    how = "given" if ch.density else (density_source or "estimate")
    cfg = liquid_config(tm, float(rho), ch).resolved()
    n, target = L.plan_box(tm, float(rho), cfg)
    gas = gas_record(tm, ch)
    base = {"kind": KIND, "n_molecules": n, "n_atoms": n * tm.n_atoms, "box_target_A": list(target),
            "density_pack_g_cm3": float(rho), "gas": gas, "equil_ns": float(ch.equil_ns)}
    PF.refuse(PF.check_liquid(tm, cfg, base, run=run_record(tm, cfg, base), folder=out_dir), force)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    pk = L.pack_box(tm, cfg, n, target, float(rho), out)
    given = pk.ensemble if cfg.conformers_from else None        # BULK-START-1: the gas in the liquid's own shapes
    if given is not None:
        pk.notes += start_notes(given, n, gas)
        if gas:
            pk.start["conformers"]["gas_copies"] = given.counts(int(gas["copies"]))
    inputs = {"in.bulk": L.bulk_input(tm, cfg, pk.compress_to, rho_ref=float(rho),
                                      compress_from=pk.box if pk.compress_to else None)}
    if gas:
        inputs["in.gas"] = gas_input(tm, cfg, gas)
    meta = {"generator": f"QuantaBench {__version__}", "created": datetime.now().isoformat(timespec="seconds"), **base,
            "config": asdict(cfg), "choices": asdict(ch), "long_range": dict(cfg.long_range), "counts": {},
            "box_packed_A": list(pk.box), "density_source": how, "packing": pk.packing,
            "min_intermolecular_contact_A": pk.contact, "notes": pk.notes, "start": pk.start,
            "references": {"density_g_cm3": ch.reference_density, "dHvap_kJ_mol": ch.reference_dhvap,
                           "note": ch.reference_note},
            "forcefield": {"key": tm.forcefield, "label": tm.label, **dict(tm.ff_choice), "options": dict(tm.options)},
            "molecule": tm.to_dict(), "type_ids": L._type_maps(tm)}
    run = run_record(tm, cfg, meta)
    findings = PF.check_liquid(tm, cfg, meta, inputs=inputs, run=run, folder=out)
    PF.refuse(findings, force)
    meta["counts"] = L.write_data(out / "system.data", tm, pk.positions, n, pk.box, f"{tm.name} liquid ({tm.forcefield})")
    L.write_ff_params(out / "ff.params", tm)
    if gas:
        pos, box = gas_positions(tm, gas, given)
        L.write_data(out / "gas.data", tm, pos, int(gas["copies"]), box, f"{tm.name} gas copies ({tm.forcefield})")
    for name, text in inputs.items():
        (out / name).write_text(text, encoding="utf-8")
    s = BulkSetup(out, cfg, ch, n, n * tm.n_atoms, tuple(target), float(rho), how, pk.packing, gas, pk.notes, findings, [])
    (out / "README.txt").write_text(_readme(tm, s), encoding="utf-8")
    (out / "liquid_setup.json").write_text(json.dumps(meta, indent=1) + "\n", encoding="utf-8")
    PF.store(run, findings).save(out)
    names = ["system.data", "ff.params", *inputs, *(["gas.data"] if gas else []), "README.txt", "liquid_setup.json",
             sim.RUN_FILE]
    s.files = [out / f for f in names]
    return s
