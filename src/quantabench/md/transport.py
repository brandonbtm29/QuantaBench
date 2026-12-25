"""The viscosity and the self-diffusion coefficient of a liquid (SIM-5): a bulk liquid that a weak force keeps flowing.

``write_transport`` writes a run folder with two parts:

* **bulk** (``in.bulk``, the liquid slab's own bulk stages, ``md.liquid``): the packed box, minimize, warm-up, [a lattice
  start's compression], then NPT at T and P. The box is about 2.8 times longer than wide. Its mean volume after the
  equilibration is the volume of the next part, since a viscosity changes by about 10 % when the density changes by 1 %.
* **flow** (``in.flow``): NVT with the acceleration a_x = A cos(2πz/Lz) on every atom, at three amplitudes A one after
  the other. The liquid answers with a flow of the same shape, u_x = V cos(2πz/Lz), and the balance of force and friction
  gives η = Aρ / (V k²), k = 2π/Lz (Gosling, McDonald and Singer 1973; Hess 2002). The thermostat sees the velocities
  without the flow. Meanwhile the molecules diffuse across the flow (y and z), which gives the self-diffusion coefficient.

Why this route: it needs no pressure tensor, so OpenMM and LAMMPS run the same method (LAMMPS: ``fix accelerate/cos`` and
``compute viscosity/cos`` of its MISC package; OpenMM: ``openmm_engine.flow_integrator``), and a few ns are enough, where
the Green-Kubo integral of a viscous liquid's stress takes tens. Why several amplitudes: a strong flow thins the liquid;
``md.transport_analysis`` checks that the results agree and else extrapolates them to A = 0. Why a long box: the
friction is measured at the wave length Lz, and only a long wave sees the viscosity of the bulk; and at Lz/Lx = 2.793 the
periodic images do not change the diffusion along y (Vögele and Hummer 2016).

The folder is one of ``md run`` (the supervisor: pause, resume, the Jobs dock). Between the parts the supervisor writes
``flow_start.data`` (``write_flow_start``: the bulk's last configuration at the mean volume).
"""

from __future__ import annotations

import json
import math
from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass, replace
from datetime import datetime
from pathlib import Path

import numpy as np

from .. import __version__
from . import liquid as L
from . import sim
from .forcefield import TypedMolecule, choice_lines

KIND = "liquid-transport"
LONG_RANGE = ("auto", "ewald", "cutoff")
#: the box is this much longer than wide (the ratio at which D along y has no finite-size error)
ASPECT = 2.7933596
#: its width is at least twice the cutoff and this much (Å), so the NPT may shrink it
BOX_MARGIN_A = 6.0
FLOW_FILE = "flow.txt"
COM_FILE = "molecule_yz.txt"
START_DATA = "flow_start.data"
BOX_JSON = "flow_box.json"
SAMPLE_EVERY = 100                       # steps between the rows of flow.txt (ten samples each)
NM_PS2 = 1.0e-5                          # 1 nm/ps² in Å/fs²
MIN_BOX_ROWS = 50


class TransportError(ValueError):
    """The folder is not ready for what was asked."""


@dataclass
class TransportConfig:
    """The choices of a transport run (times in ns or ps, lengths in Å, T in K, P in atm)."""

    temperature: float = 298.15
    pressure_atm: float = 1.0
    width: float | None = None               # the box's x and y edge; None: twice the cutoff + BOX_MARGIN_A
    length: float | None = None              # its z edge, the wave length of the flow; None: ASPECT x width
    equil_ns: float = 0.5                    # NPT that is dropped
    volume_ns: float = 1.0                   # NPT whose mean volume the flow part gets
    accelerations: tuple[float, ...] = (0.01, 0.015, 0.02)      # nm/ps²
    settle_ps: float = 100.0                 # after each change of the acceleration
    flow_ns: float = 2.0                     # production per acceleration
    com_every_ps: float = 2.0                # between the molecules' positions
    thermostat_ps: float = 0.2               # OpenMM's velocity rescaling
    timestep: float = 1.0                    # fs; 2 only for molecules without hydrogen
    engine: str = "lammps"                   # lammps | openmm
    long_range: str = "auto"                 # auto | ewald | cutoff (as md.bulk)
    cutoff: float = 12.0
    density: float | None = None             # g/cm³ to pack at; None: the estimate
    packing: str = "auto"
    seed: int = 20261224
    conformers: int | str = "auto"           # the start's conformers, as md.liquid.LiquidSlabConfig (CONF-START-1)
    stereo: str = "warn"                     # stereo the SMILES leaves open: warn | error (STEREO-1)
    # measured values the report compares with (optional)
    reference_viscosity: float | None = None     # mPa·s
    reference_diffusion: float | None = None     # 1e-9 m²/s
    reference_density: float | None = None       # g/cm³
    reference_note: str = ""

    def check(self) -> None:
        if self.long_range not in LONG_RANGE:
            raise ValueError(f"long range {self.long_range!r}: {', '.join(LONG_RANGE)}")
        if self.engine not in L.ENGINES:
            raise ValueError(f"engine {self.engine!r}: {' or '.join(L.ENGINES)}")
        for name in ("equil_ns", "volume_ns", "flow_ns", "settle_ps", "com_every_ps", "thermostat_ps", "temperature",
                     "timestep", "cutoff"):
            if not float(getattr(self, name)) > 0:
                raise ValueError(f"{name} must be more than 0")
        a = [float(x) for x in self.accelerations]
        if not a or min(a) <= 0 or len(set(a)) != len(a):
            raise ValueError("accelerations: one or more different values above 0 (nm/ps²)")
        if max(a) > 0.2:
            raise ValueError(f"an acceleration of {max(a):g} nm/ps² is far outside the linear range (0.005 to 0.05 is usual)")
        if self.width is not None and float(self.width) <= 2.0 * float(self.cutoff) + 1.0:
            raise ValueError(f"width {float(self.width):g} Å: more than {2 * float(self.cutoff) + 1:g} Å for a "
                             f"{float(self.cutoff):g} Å cutoff")
        if self.length is not None and float(self.length) < self.box[0]:
            raise ValueError(f"length {float(self.length):g} Å: at least the width ({self.box[0]:g} Å)")

    @property
    def box(self) -> tuple[float, float]:
        """(width, length) in Å at the packing density."""
        w = float(self.width) if self.width is not None else 2.0 * float(self.cutoff) + BOX_MARGIN_A
        return w, float(self.length) if self.length is not None else ASPECT * w

    @property
    def dispersion(self) -> str:
        """As ``md.bulk``: ``auto`` is full long-range dispersion on OpenMM, the cutoff with its tail on LAMMPS."""
        m = self.long_range if self.long_range != "auto" else ("ewald" if self.engine == "openmm" else "cutoff")
        return "ewald" if m == "ewald" else f"cutoff{float(self.cutoff):g}"


def liquid_config(cfg: TransportConfig) -> L.LiquidSlabConfig:
    """The ``LiquidSlabConfig`` whose bulk stages this run uses; nothing of the slab."""
    cfg.check()
    w, z = cfg.box
    out = L.LiquidSlabConfig(temperature=float(cfg.temperature), pressure_atm=float(cfg.pressure_atm),
                             dispersion=cfg.dispersion, cutoff=float(cfg.cutoff), lateral=w, slab_thickness=z,
                             density=cfg.density, packing=cfg.packing, seed=int(cfg.seed), engine=cfg.engine,
                             bulk_ns=float(cfg.equil_ns) + float(cfg.volume_ns), dump_every=0, frame_every=0, kb_every=0,
                             ta_every=0, reference_density=cfg.reference_density, reference_note=cfg.reference_note, conformers=cfg.conformers,
                             stereo=cfg.stereo)
    if float(cfg.timestep) != float(out.timestep):
        out = L.at_timestep(out, float(cfg.timestep))
    return out


def flow_record(cfg: TransportConfig, c: L.LiquidSlabConfig) -> dict:
    """The flow part as ``liquid_setup.json`` records it: the stages in steps and what each one is driven with."""
    dt = float(c.timestep)
    # whole blocks of samples, so every stage starts a new average
    settle = SAMPLE_EVERY * max(1, round(float(cfg.settle_ps) * 1000.0 / dt / SAMPLE_EVERY))
    prod = SAMPLE_EVERY * max(1, round(float(cfg.flow_ns) * 1e6 / dt / SAMPLE_EVERY))
    com = SAMPLE_EVERY * max(1, round(float(cfg.com_every_ps) * 1000.0 / dt / SAMPLE_EVERY))
    stages, at = [], 0
    for a in cfg.accelerations:
        stages.append({"acceleration_nm_ps2": float(a), "start": at, "settled": at + settle, "end": at + settle + prod})
        at += settle + prod
    return {"stages": stages, "sample_every": SAMPLE_EVERY, "com_every": com, "thermostat_ps": float(cfg.thermostat_ps),
            "settle_ps": settle * dt / 1000.0, "ns": prod * dt / 1e6}


# ------------------------------------------------------------------------------------------------ between the parts
def write_flow_start(folder: str | Path) -> dict:
    """``flow_start.data``: the bulk's last configuration (``bulk_final.data``, with its velocities), the molecules moved
    as wholes to the mean volume of the NPT after ``equil_ns``; the box and the density go to ``flow_box.json``."""
    from . import openmm_engine as OE
    from .bulk_analysis import mean_and_error
    from .openmm_run import molecule_com, write_data_like
    from .surface_tension import read_bulk_density

    folder = Path(folder)
    meta = sim.read_json(folder / "liquid_setup.json") or {}
    if meta.get("kind") != KIND:
        raise TransportError(f"{folder}: not a transport folder")
    if not (folder / "bulk_final.data").is_file():
        raise TransportError(f"{folder}: no bulk_final.data (the bulk part has not finished)")
    npt = next(s for s in sim.Run.load(folder).protocol.part("bulk").stages if s.kind == "npt")
    rows = read_bulk_density(folder / "bulk_density.txt")
    skip = npt.start + float(meta.get("equil_ns") or 0.0) * 1e6 / float(npt.timestep_fs)
    rows = rows[rows[:, 0] > skip] if len(rows) else rows
    if len(rows) < MIN_BOX_ROWS:
        raise TransportError(f"{folder}: only {len(rows)} density rows after the equilibration (at least {MIN_BOX_ROWS})")
    vol, vol_se = mean_and_error(rows[:, 2])
    model = OE.load_model(folder / "bulk_final.data", folder / "ff.params")
    old = np.asarray(model.box_len, dtype=float)
    x = model.positions - model.box_lo                                        # LAMMPS' barostat keeps the box's centre
    s = float((vol / np.prod(old)) ** (1.0 / 3.0))
    if not 0.9 < s < 1.1:
        raise TransportError(f"{folder}: the bulk's last box is {100 * (1 / s - 1):+.1f} % from its mean: not equilibrated")
    mols = model.molecules()
    com = molecule_com(x, model.masses, mols)
    box = old * s
    write_data_like(folder / "bulk_final.data", folder / START_DATA, x + com * (s - 1.0), model.velocities, box, 0, model,
                    "flow start, mean volume of the NPT")
    rho = model.total_mass / vol / 0.602214076
    out = {"box_A": [float(b) for b in box], "volume_A3": vol, "density_g_cm3": rho, "density_se": rho * vol_se / vol,
           "scale": s, "rows": int(len(rows))}
    (folder / BOX_JSON).write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    return out


def prepare(folder: str | Path, part: str) -> str:
    """What the supervisor does before a part starts: ``flow_start.data`` for the flow. A line for the log, or ""."""
    if part != "flow" or (Path(folder) / START_DATA).is_file():
        return ""
    b = write_flow_start(folder)
    return (f"The flow part starts at the bulk's mean volume: {b['density_g_cm3']:.4f} g/cm3, a box of "
            + " x ".join(f"{x:.2f}" for x in b["box_A"]) + " A")


# ------------------------------------------------------------------------------------------------ LAMMPS
def flow_input(tm: TypedMolecule, cfg: L.LiquidSlabConfig, flow: Mapping, checkpoint: sim.Checkpoint | None = None,
               seg: int = 1) -> str:
    """``in.flow``, or with a ``checkpoint`` the input of a later segment (as ``liquid.resume_input``)."""
    fresh = checkpoint is None
    stages = flow["stages"]
    out = L._header(tm, cfg, "viscosity and self-diffusion under a cosine acceleration, NVT"
                    + ("" if fresh else f": segment {seg}, continued from {checkpoint.file}"))
    out += [f"log             log.flow{'' if fresh else f'.seg{seg}'}", ""]
    out += L._variables(cfg)
    for i, s in enumerate(stages, 1):
        out += [f"variable a{i}             index {s['acceleration_nm_ps2'] * NM_PS2:.8g}     # A/fs2 "
                f"({s['acceleration_nm_ps2']:g} nm/ps2)",
                f"variable settle{i}_end    equal {s['settled']}", f"variable flow{i}_end      equal {s['end']}"]
    out.append("")
    if fresh:
        out += [*L._styles(tm, cfg, "bulk"), f"read_data       {START_DATA}"]
    elif checkpoint.kind == "restart":
        out += [f"read_restart    {checkpoint.file}", *L._pair_lines(tm, cfg, "bulk")]
    else:
        out += [*L._styles(tm, cfg, "bulk"), f"read_data       {checkpoint.file}",
                f"reset_timestep  {int(checkpoint.step)}"]
    out += ["include         ff.params", *L._kspace(tm, cfg),
            "neighbor        2.0 bin", "neigh_modify    delay 0 every 1 check yes", ""]
    out += L.pair_energy_guard()
    out += L.pause_lines()
    out += ["thermo_style    custom step time temp press pe ke etotal density lx ly lz",
            "thermo          ${thermo_every}", "thermo_modify   flush yes", "timestep        ${dt}", ""]
    out += L.guard_lines(cfg)
    out += L.guard_target(cfg, "${T}")
    mode = "file" if fresh else "append"
    out += ["# --- the flow's amplitude V (c_qb_cos[7], A/fs) and the temperature without the flow (c_qb_cos), which is the",
            "# one the thermostat sees ---",
            "compute         qb_cos all viscosity/cos",
            "fix             nvt all nvt temp ${T} ${T} ${tdamp}",
            "fix_modify      nvt temp qb_cos",
            f"fix             nodrift all momentum {cfg.momentum_every} linear 1 1 1",
            f"fix             flow all ave/time 10 10 {flow['sample_every']} c_qb_cos[7] c_qb_cos {mode} {FLOW_FILE}",
            "# --- the molecules' centres of mass, unwrapped, across the flow ---",
            "compute         qb_mol all chunk/atom molecule",
            "compute         qb_com all com/chunk qb_mol",
            f"fix             com all ave/time {flow['com_every']} 1 {flow['com_every']} c_qb_com[2] c_qb_com[3] mode vector "
            f"{mode} {COM_FILE}",
            f"restart         {cfg.restart_every} flow.restart.a flow.restart.b", ""]
    for i in range(1, len(stages) + 1):
        out.append(f"# --- acceleration {i}: settle, then production ---")
        if not fresh:
            out.append(f'if "$(step) >= ${{flow{i}_end}}" then "jump SELF qb_after_{i}"')
        out.append(f"fix             drive all accelerate/cos ${{a{i}}}")
        for end in (f"settle{i}_end", f"flow{i}_end"):
            if not fresh and end.startswith("settle"):
                out.append(f'if "$(step) >= ${{{end}}}" then "jump SELF qb_settled_{i}"')
            out += [f"run             ${{{end}}} upto", *L.guard_check(cfg), L.pause_check("flow", end)]
            if not fresh and end.startswith("settle"):
                out.append(f"label           qb_settled_{i}")
        out.append("unfix           drive")
        if not fresh:
            out.append(f"label           qb_after_{i}")
        out.append("")
    out += ["write_data      flow_final.data nocoeff", f'print           "QB_FLOW done: {FLOW_FILE} written"', ""]
    return "\n".join(out) + "\n"


def write_segment_input(folder: str | Path, checkpoint: sim.Checkpoint, seg: int) -> str:
    """``in.flow.seg<seg>`` (``liquid.write_segment_input`` calls this for the flow part); returns its name."""
    folder = Path(folder)
    tm, cfg, meta = L.load_folder(folder)
    name = f"in.flow.seg{seg}"
    (folder / name).write_text(flow_input(tm, cfg, meta["flow"], checkpoint, seg), encoding="utf-8")
    return name


# ------------------------------------------------------------------------------------------------ the run record
def protocol_for(cfg: L.LiquidSlabConfig, compress: bool, flow: Mapping, equil_ns: float) -> sim.Protocol:
    """The parts as ``md.sim`` data: the slab protocol's bulk part, then the flow."""
    bulk = L.protocol_for(cfg, compress).part("bulk")
    for s in bulk.stages:
        if s.name == "npt":
            s.description = (f"NPT at {cfg.temperature:g} K, {cfg.pressure_atm:g} atm: {equil_ns:g} ns to equilibrate, "
                             f"{cfg.bulk_ns - equil_ns:g} ns for the mean volume")
    dt, openmm = float(cfg.timestep), cfg.engine == "openmm"
    stages = []
    for i, s in enumerate(flow["stages"], 1):
        a = s["acceleration_nm_ps2"]
        stages += [sim.Stage(f"settle{i}", "nvt", s["start"], s["settled"], dt, f"NVT, {a:g} nm/ps2: the flow builds up"),
                   sim.Stage(f"flow{i}", "production", s["settled"], s["end"], dt, f"NVT {flow['ns']:g} ns at {a:g} nm/ps2")]
    part = sim.Part(
        "flow", "liquid_setup.json" if openmm else "in.flow", "log.flow", stages=stages,
        outputs=[sim.OutputFile(FLOW_FILE, "ave/time", SAMPLE_EVERY, rewrites_start=False),
                 sim.OutputFile(COM_FILE, "ave/chunk", int(flow["com_every"]), rewrites_start=not openmm)],
        restart_files=["flow.state.a.xml", "flow.state.b.xml"] if openmm else ["flow.restart.a", "flow.restart.b"],
        done_tag="QB_FLOW done", product=FLOW_FILE, needs=[START_DATA, "ff.params"])
    return sim.Protocol(KIND, "Liquid: viscosity and self-diffusion", [bulk, part], dispersion=cfg.dispersion,
                        restart_every=int(cfg.restart_every), pause_every=int(cfg.pause_every), guard=cfg.guard_record)


def run_record(tm: TypedMolecule, cfg: L.LiquidSlabConfig, meta: Mapping) -> sim.Run:
    """The ``md.sim.Run`` of a transport folder, from its ``liquid_setup.json``."""
    base = L.run_record(tm, cfg, meta)
    flow = meta["flow"]
    system = replace(base.system, name=f"{tm.name} liquid under a cosine acceleration", kind="bulk",
                     box={"width_A": cfg.lateral, "length_A": cfg.slab_thickness, "packed_A": meta.get("box_packed_A"),
                          "target_A": meta.get("box_target_A")})
    checks = [c for c in base.parameterization.checks if "lateral" not in str(c.get("check"))]
    checks.append({"check": "box width > 2 x cutoff + 1 Å", "ok": float(cfg.lateral) > 2 * float(cfg.cutoff) + 1})
    base.parameterization.checks = checks
    eng = base.parameterization.physics.get("engine")
    if isinstance(eng, dict):                                                  # OpenMM: nothing of the slab's σ
        for k in ("sigma", "sigma_precision", "ta_every", "test_area", "note"):
            eng.pop(k, None)
        eng["thermostat"] = (f"bulk: Langevin, friction {cfg.friction:g}/ps; flow: velocity rescaling without the flow "
                             f"(Bussi et al. 2007), {flow['thermostat_ps']:g} ps")
    notes = [n for n in base.notes if not n.startswith("OpenMM engine: ")]
    notes.append("the flow: a_x = A cos(2 pi z / Lz), A = "
                 + ", ".join(f"{s['acceleration_nm_ps2']:g}" for s in flow["stages"]) + f" nm/ps2, {flow['ns']:g} ns each")
    return sim.Run(KIND, name=tm.name, system=system, parameterization=base.parameterization,
                   protocol=protocol_for(cfg, meta.get("packing") == "lattice", flow, float(meta["equil_ns"])),
                   engine=cfg.engine, variant=base.variant, notes=notes)


# ------------------------------------------------------------------------------------------------ the folder
@dataclass
class TransportSetup:
    out_dir: Path
    config: L.LiquidSlabConfig
    choices: TransportConfig
    n_molecules: int
    n_atoms: int
    box: tuple[float, float, float]
    density: float
    density_source: str
    packing: str
    flow: dict
    notes: list[str]
    findings: list
    files: list[Path]


def _readme(tm: TypedMolecule, s: TransportSetup) -> str:
    c, f = s.config, s.flow
    acc = ", ".join(f"{x['acceleration_nm_ps2']:g}" for x in f["stages"])
    out = [f"QuantaBench {__version__}: viscosity and self-diffusion of {tm.name}", "=" * 60, "",
           "WHAT THIS SIMULATES",
           f"  Liquid: {s.n_molecules} molecules of {tm.name} ({tm.smiles}), {s.n_atoms} atoms, M = {tm.mass:.3f} g/mol,",
           f"  packed ({s.packing}) at {s.density:.4f} g/cm3 ({s.density_source}), a box of " +
           " x ".join(f"{x:.1f}" for x in s.box) + " A.",
           f"  1. bulk: NPT at {c.temperature:g} K and {c.pressure_atm:g} atm, {s.choices.equil_ns:g} ns to equilibrate and "
           f"{s.choices.volume_ns:g} ns for the mean volume.",
           f"  2. flow: NVT at that volume with a_x = A cos(2 pi z / Lz), A = {acc} nm/ps2, {f['settle_ps']:g} ps to settle",
           f"     and {f['ns']:g} ns of production each. Time step {c.timestep:g} fs.", "",
           "WHAT IT GIVES (quantabench-cli md transport-properties .)",
           "  The shear viscosity, A rho / (V k^2) from the amplitude V of the flow, at each A and at A = 0; the",
           "  self-diffusion coefficient from the molecules' displacements along y and z, corrected for the size of",
           "  the box. transport_properties.md and .json.", "",
           "WHAT IT LEAVES OUT",
           "  The viscosity is that of a wave as long as the box: a longer box (--length) shows whether it matters.", "",
           "FORCE FIELD", f"  {tm.label}.", *(f"  {x}" for x in choice_lines(tm)),
           f"  Mixing: {tm.mixing}. 1-4 scaling: LJ {tm.special_lj[2]:g}, Coulomb {tm.special_coul[2]:.6g}.",
           "  Every coefficient: ff.params; its source: liquid_setup.json."]
    if tm.overrides:
        out += ["  Overridden parameters:"] + [f"    {k}: {L.override_text(v)}" for k, v in tm.overrides.items()]
    out += ["  References:"] + [f"    - {r}" for r in tm.references]
    if tm.notes or s.notes:
        out += ["  Notes:"] + [f"    - {n}" for n in [*tm.notes, *s.notes]]
    out += ["", "HOW TO RUN", f"  quantabench-cli md run {s.out_dir.name}        (pause: md pause, continue: md resume)",
            "  Not by hand: between the two parts the run supervisor sets the box to the mean volume."]
    return "\n".join(out) + "\n"


def write_transport(tm: TypedMolecule, out_dir: str | Path, config: TransportConfig | None = None, *,
                    density_estimate: float | None = None, density_source: str = "", force: bool = False
                    ) -> TransportSetup:
    """Write a runnable transport folder for the typed molecule ``tm`` (module docstring). The pre-flight checks run
    first; an error raises ``preflight.PreflightError`` unless ``force``."""
    from . import preflight as PF

    ch = config or TransportConfig()
    tm.check()
    if abs(tm.net_charge) > 1e-6:
        raise ValueError("the molecule is not neutral")
    rho = ch.density or density_estimate
    if not rho:
        raise ValueError("no density to pack at: pass config.density or density_estimate")
    how = "given" if ch.density else (density_source or "estimate")
    cfg = liquid_config(ch).resolved()
    n, target = L.plan_box(tm, float(rho), cfg)
    flow = flow_record(ch, cfg)
    base = {"kind": KIND, "n_molecules": n, "n_atoms": n * tm.n_atoms, "box_target_A": list(target),
            "density_pack_g_cm3": float(rho), "flow": flow, "equil_ns": float(ch.equil_ns)}
    PF.refuse(PF.check_liquid(tm, cfg, base, run=run_record(tm, cfg, base), folder=out_dir), force)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    pk = L.pack_box(tm, cfg, n, target, float(rho), out)
    inputs = {"in.bulk": L.bulk_input(tm, cfg, pk.compress_to, rho_ref=float(rho),
                                      compress_from=pk.box if pk.compress_to else None),
              "in.flow": flow_input(tm, cfg, flow)}
    meta = {"generator": f"QuantaBench {__version__}", "created": datetime.now().isoformat(timespec="seconds"), **base,
            "config": asdict(cfg), "choices": asdict(ch), "long_range": dict(cfg.long_range), "counts": {},
            "box_packed_A": list(pk.box), "density_source": how, "packing": pk.packing,
            "min_intermolecular_contact_A": pk.contact, "notes": pk.notes, "start": pk.start,
            "references": {"viscosity_mPa_s": ch.reference_viscosity, "diffusion_1e9_m2_s": ch.reference_diffusion,
                           "density_g_cm3": ch.reference_density, "note": ch.reference_note},
            "forcefield": {"key": tm.forcefield, "label": tm.label, **dict(tm.ff_choice), "options": dict(tm.options)},
            "molecule": tm.to_dict(), "type_ids": L._type_maps(tm)}
    run = run_record(tm, cfg, meta)
    findings = PF.check_liquid(tm, cfg, meta, inputs=inputs, run=run, folder=out)
    PF.refuse(findings, force)
    meta["counts"] = L.write_data(out / "system.data", tm, pk.positions, n, pk.box, f"{tm.name} liquid ({tm.forcefield})")
    L.write_ff_params(out / "ff.params", tm)
    for name, text in inputs.items():
        (out / name).write_text(text, encoding="utf-8")
    s = TransportSetup(out, cfg, ch, n, n * tm.n_atoms, tuple(target), float(rho), how, pk.packing, flow, pk.notes,
                       findings, [])
    (out / "README.txt").write_text(_readme(tm, s), encoding="utf-8")
    (out / "liquid_setup.json").write_text(json.dumps(meta, indent=1) + "\n", encoding="utf-8")
    PF.store(run, findings).save(out)
    s.files = [out / f for f in ("system.data", "ff.params", *inputs, "README.txt", "liquid_setup.json", sim.RUN_FILE)]
    return s


# ------------------------------------------------------------------------------------------------ the box's own effect
def image_correction(box: Sequence[float]) -> np.ndarray:
    """How much the periodic images slow the diffusion down along x, y and z: D∞ = D + kT/(6πη) x this (1/length of
    ``box``'s unit). 2.8373/L in a cube (Dünweg and Kremer 1993; Yeh and Hummer 2004), and in any other box the Ewald
    sum of the Oseen tensor without its own term (Beenakker 1986), which Vögele and Hummer (2016) tabulate."""
    b = np.asarray(box, dtype=float)
    xi = 2.0 / b.min()
    c = np.full(3, -8.0 * xi / math.sqrt(math.pi))
    n = [int(math.ceil(6.0 / (xi * x))) for x in b]
    g = np.stack(np.meshgrid(*[np.arange(-m, m + 1) for m in n], indexing="ij"), axis=-1).reshape(-1, 3)
    x = g[np.any(g != 0, axis=1)] * b
    r = np.linalg.norm(x, axis=1)
    e = np.exp(-(xi * r) ** 2)
    erfc = np.array([math.erfc(v) for v in xi * r])
    f1 = erfc - 2.0 * xi * r / math.sqrt(math.pi) * e                          # f = r erfc(xi r) and its derivatives
    f2 = 4.0 * xi / math.sqrt(math.pi) * e * ((xi * r) ** 2 - 1.0)
    for a in range(3):
        u = (x[:, a] / r) ** 2
        c[a] += float(np.sum(f2 + 2.0 * f1 / r - u * f2 - (1.0 - u) * f1 / r))
    m = [int(math.ceil(12.0 * xi * v / (2.0 * math.pi))) for v in b]
    h = np.stack(np.meshgrid(*[np.arange(-k, k + 1) for k in m], indexing="ij"), axis=-1).reshape(-1, 3)
    k = h[np.any(h != 0, axis=1)] * (2.0 * math.pi / b)
    k2 = np.sum(k * k, axis=1)
    w = (8.0 * math.pi / k2**2 * (1.0 + k2 / (4.0 * xi**2) + k2**2 / (8.0 * xi**4)) * np.exp(-k2 / (4.0 * xi**2))
         / float(np.prod(b)))
    for a in range(3):
        c[a] += float(np.sum((k2 - k[:, a] ** 2) * w))
    return -0.75 * c
