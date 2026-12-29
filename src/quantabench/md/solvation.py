"""The free energy of solvation of a molecule in water or in another liquid (MD-FEP-1): one molecule in a box of the liquid, switched off
step by step.

``write_solvation`` writes a run folder with one part, **solvation** (OpenMM): the packed start is minimized, closed up under pressure and
equilibrated at T and P with the molecule fully there; then come the windows of ``md.alchemy.schedule``, first the molecule's charges and
then its Lennard-Jones energy with the liquid, each with a stretch to settle and one to sample. At every sample the energy at all the other
windows' switches goes into ``solvation.txt``, and ``md.solvation_analysis`` turns them into the free energy (``md solvation-energy``).

What it gives, for a force field that has the molecule:

* in water: ΔG(solv), log Kaw and Henry's constant;
* in octanol, hexadecane, ...: the same against that liquid, and with the run in water the partition coefficient between the two;
* in its own liquid: the vapour pressure over the liquid.

**The box.** The molecule lies in a layer of its own between layers of the liquid; the box's height closes the gaps (a barostat along z alone, as
beside another liquid in ``md.water_slab``), its width stays. The Lennard-Jones energy is cut at ``cutoff``, with the homogeneous tail correction
for the liquid; the molecule's own part beyond it is added at the end. Water and X-H bonds are rigid, so the step is 2 fs.

**Neutral molecules only.** The free energy of an ion depends on the size of the box and on conventions this does not set.
"""

from __future__ import annotations

import json
import math
from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass
from datetime import datetime
from pathlib import Path

import numpy as np

from .. import __version__
from . import alchemy as AL
from . import liquid as L
from . import openmm_engine as OE
from . import sim
from . import water as W
from .bulk import molecule_span
from .forcefield import (
    ForceFieldError,
    TypedMolecule,
    choice_lines,
    estimate_density,
    prepare_molecule,
    type_molecule,
)
from .openmm_run import WARMUP_Z_ATM
from .water_slab import (
    OIL_GAP,
    WATER_DENSITY,
    Component,
    pack_oil,
    rigid_record,
    slim,
    write_data,
    write_params,
)

KIND = "solvation"
PART = "solvation"
START_DATA = "solvation_start.data"
SAMPLES = "solvation.txt"
WARMUP_PS = 60.0
AVOGADRO_A3 = 0.602214076                  # molecules per Å³ for 1 g/cm³ and 1 g/mol
#: the box is at least this much wider than twice the cutoff, so that its height may breathe (Å)
BOX_MARGIN_A = 5.0
#: and at least this much wider than the molecule is long, so that it does not meet itself
ROOM_A = 14.0


@dataclass
class SolvationConfig:
    """The choices (Å, ns, ps, fs, K, atm)."""

    temperature: float = 298.15
    pressure_atm: float = 1.0
    water: str = W.DEFAULT                   # the water model; not used in another liquid
    edge: float | None = None                # the box's edge; None: by the cutoff and the molecule's length
    cutoff: float = 12.0
    timestep: float = 2.0
    warmup_ps: float = WARMUP_PS             # under pressure, to close the gaps of the packed start
    equil_ns: float = 0.5
    settle_ps: float = 100.0                 # of each window
    window_ns: float = 1.0                   # sampled in each window
    sample_ps: float = 1.0
    ewald_tolerance: float = 1.0e-4          # of the particle-mesh Ewald sum
    elec_steps: int = 0                      # 0: by the molecule (md.alchemy.schedule)
    vdw_steps: int = 0
    seed: int = 20261224
    reference_kcal: float | None = None      # a measured ΔG(solv), for the report
    reference_note: str = ""

    def check(self) -> None:
        W.model(self.water)
        for name in ("temperature", "cutoff", "timestep", "warmup_ps", "equil_ns", "settle_ps", "window_ns", "sample_ps", "ewald_tolerance"):
            if not float(getattr(self, name)) > 0:
                raise ValueError(f"{name} must be more than 0")
        if self.edge is not None and float(self.edge) < 2.0 * float(self.cutoff) + BOX_MARGIN_A:
            raise ValueError(f"an edge of {float(self.edge):g} Å is too short for a {float(self.cutoff):g} Å cutoff (at least "
                             f"{2 * float(self.cutoff) + BOX_MARGIN_A:g} Å)")
        if self.timestep > 2.0:
            raise ValueError("a time step over 2 fs is too long for the angles of the molecules")
        if self.elec_steps < 0 or self.vdw_steps < 0 or 0 < self.vdw_steps < 4:
            raise ValueError("steps: 0 for the default, else at least 1 for the charges and 4 for the Lennard-Jones energy")


@dataclass
class Solvent:
    """The liquid: a water model, or a molecule with the density (g/cm³) its layers are filled at."""

    tm: TypedMolecule
    density: float
    source: str = "given"
    water: str = ""                          # the model's key

    @property
    def name(self) -> str:
        return f"{W.model(self.water).label} water" if self.water else self.tm.name


def type_solute(smiles: str, name: str = "", ff: str | None = None, **kw) -> TypedMolecule:
    tm = type_molecule(smiles, name, ff or "oplsaa-pf", **kw)
    if tm.formal_charge:
        raise ForceFieldError(f"{tm.name} is an ion: only neutral molecules can be switched off here (docs/SOLVATION_MD.md)")
    return tm


def water_solvent(key: str = W.DEFAULT) -> Solvent:
    return Solvent(W.model(key).typed(), WATER_DENSITY, "water at 25 °C", key)


def type_solvent(smiles: str, name: str = "", ff: str | None = None, *, density: float | None = None, **kw) -> Solvent:
    """A liquid by its SMILES; without a ``density`` an estimate (the run finds its own)."""
    mol = kw.pop("mol", None) or prepare_molecule(smiles, seed=42)
    rho, how = (float(density), "given") if density else estimate_density(mol)
    tm = type_molecule(smiles, name, ff or "oplsaa-pf", mol=mol, **kw)
    if tm.formal_charge:
        raise ForceFieldError(f"{tm.name} is an ion, not a liquid")
    return Solvent(tm, float(rho), how)


def box_edge(solute: TypedMolecule, cfg: SolvationConfig) -> float:
    if cfg.edge is not None:
        return float(cfg.edge)
    return round(max(2.0 * float(cfg.cutoff) + BOX_MARGIN_A, min(molecule_span(solute), _length(solute) + 4.0) + ROOM_A), 1)


def _length(tm: TypedMolecule) -> float:
    d = tm.positions[:, None] - tm.positions[None]
    return float(np.sqrt((d**2).sum(-1)).max())


def count(solvent: Solvent, edge: float) -> int:
    mass = sum(solvent.tm.lj_types[t].mass for t in solvent.tm.atom_types)
    return max(1, round(solvent.density * AVOGADRO_A3 * edge**3 / mass))


def build(solute: TypedMolecule, solvent: Solvent, edge: float, n: int, seed: int) -> tuple[np.ndarray, tuple[float, float, float]]:
    """(positions, box): the molecule lying flat in a layer of its own, the liquid's layers above it."""
    rng = np.random.default_rng(seed)
    x = slim(solute, seed)
    x = x - x.mean(axis=0)
    if solute.n_atoms > 1:                                             # its longest axis along x, its thinnest along z
        _u, _s, vt = np.linalg.svd(x, full_matrices=False)
        x = x @ (vt.T if np.linalg.det(vt) > 0 else vt.T * np.array([1.0, 1.0, -1.0]))
    x = x + (0.5 * edge, 0.5 * edge, 0.0)
    x[:, 2] -= x[:, 2].min()
    base = float(x[:, 2].max()) + OIL_GAP
    if solvent.water:
        side = int(edge // 3.1)
        layers = math.ceil(n / side**2)
        sites = np.array([((i + 0.5) * edge / side, (j + 0.5) * edge / side, k * 3.1 + 1.0) for k in range(layers) for j in range(side)
                          for i in range(side)])
        keep = np.sort(np.concatenate([np.arange((layers - 1) * side**2),
                                       (layers - 1) * side**2 + rng.permutation(side**2)[:n - (layers - 1) * side**2]]))
        p0 = solvent.tm.positions
        rot = L.random_rotations(rng, n)
        y = np.concatenate([p0 @ r.T + s for r, s in zip(rot, sites[keep], strict=True)])
        tall = layers * 3.1 + 1.0
    else:
        y, tall = pack_oil(solvent.tm, n, edge, rng, seed)
    y = y + (0.0, 0.0, base)
    return np.concatenate([x, y]), (edge, edge, base + tall)


# ------------------------------------------------------------------------------------------------ the run record
def run_config(cfg: SolvationConfig, edge: float) -> L.LiquidSlabConfig:
    """The ``LiquidSlabConfig`` whose settings the OpenMM part reads."""
    dt = float(cfg.timestep)
    base = L.LiquidSlabConfig(engine="openmm", temperature=float(cfg.temperature), pressure_atm=float(cfg.pressure_atm),
                              dispersion=f"cutoff{float(cfg.cutoff):g}", cutoff=float(cfg.cutoff), lateral=edge, slab_thickness=edge,
                              kspace_accuracy=float(cfg.ewald_tolerance), bulk_ns=float(cfg.equil_ns), kb_every=0, ta_every=0, dump_every=0, frame_every=0, seed=int(cfg.seed))
    out = L.at_timestep(base, dt) if dt != 1.0 else base
    return L.replace(out, pause_every=None).resolved()


def kcal_per_log(kelvin: float) -> float:
    """RT ln 10 in kcal/mol: one unit of log Kaw."""
    return OE.BOLTZ_KCAL * kelvin * math.log(10.0)


def windows_for(cfg: SolvationConfig, smiles: str) -> dict:
    """``windows_record`` before the molecule has its force field (without a SMILES, for one of six heavy atoms)."""
    from rdkit import Chem, rdBase

    quiet = rdBase.BlockLogs()
    mol = Chem.MolFromSmiles(smiles) if smiles.strip() else None
    del quiet
    heavy = mol.GetNumHeavyAtoms() if mol is not None else 6
    return _windows(cfg, heavy, True, 0)


def windows_record(cfg: SolvationConfig, solute: TypedMolecule) -> dict:
    heavy = sum(e != "H" for e in solute.elements)
    return _windows(cfg, heavy, bool(np.abs(np.asarray(solute.charges)).max(initial=0.0) > 1e-9), solute.n_atoms)


def _windows(cfg: SolvationConfig, heavy: int, polar: bool, n_atoms: int) -> dict:
    """The windows as ``liquid_setup.json`` records them: the switches, and where each window starts, has settled and ends (steps)."""
    dt = float(cfg.timestep)
    every = max(1, round(float(cfg.sample_ps) * 1000.0 / dt / 50)) * 50
    settle = every * max(1, round(float(cfg.settle_ps) * 1000.0 / dt / every))
    prod = every * max(1, round(float(cfg.window_ns) * 1e6 / dt / every))
    warm = L._steps(float(cfg.warmup_ps) * 1000.0 / dt)
    at = warm + L._steps(float(cfg.equil_ns) * 1e6 / dt)
    stages = []
    for e, v in AL.schedule(heavy, int(cfg.elec_steps), int(cfg.vdw_steps), polar):
        stages.append({"lambda_elec": e, "lambda_vdw": v, "start": at, "settled": at + settle, "end": at + settle + prod})
        at += settle + prod
    return {"stages": stages, "sample_every": every, "warmup": warm, "solute_atoms": n_atoms, "ns": prod * dt / 1e6}


def protocol_for(c: L.LiquidSlabConfig, windows: Mapping) -> sim.Protocol:
    dt = float(c.timestep)
    first = windows["stages"][0]["start"]
    stages = [sim.Stage("minimize", "minimize", 0, 0, dt, "the packed start"),
              sim.Stage("warmup", "npt", 0, windows["warmup"], dt, f"{WARMUP_Z_ATM:g} atm along z to close the gaps, tightly thermostatted"),
              sim.Stage("equilibrate", "npt", windows["warmup"], first, dt, f"NPT at {c.temperature:g} K, {c.pressure_atm:g} atm: "
                                                                            f"{c.bulk_ns:g} ns with the molecule fully there")]
    n = len(windows["stages"])
    for i, w in enumerate(windows["stages"], 1):
        stages.append(sim.Stage(f"window{i}", "production", w["start"], w["end"], dt,
                                f"window {i} of {n}: charges {w['lambda_elec']:g}, Lennard-Jones {w['lambda_vdw']:g}"))
    part = sim.Part(PART, "liquid_setup.json", "log.solvation", stages=stages,
                    outputs=[sim.OutputFile(SAMPLES, "ave/time", int(windows["sample_every"]), rewrites_start=False)],
                    restart_files=[f"{PART}.state.a.xml", f"{PART}.state.b.xml"], done_tag="QB_SOLVATION done", product=SAMPLES,
                    needs=[START_DATA, "ff.params"])
    return sim.Protocol(KIND, "Free energy of solvation", [part], dispersion=c.dispersion, restart_every=int(c.restart_every),
                        pause_every=int(c.pause_every), guard=c.guard_record)


def run_record(comps: Sequence[Component], c: L.LiquidSlabConfig, meta: Mapping) -> sim.Run:
    mix = meta["molecule"]
    system = sim.System(name=meta["name"], kind="bulk", n_atoms=int(meta["n_atoms"]),
                        components=[{"name": x.tm.name, "smiles": x.tm.smiles, "count": x.count, "role": x.role,
                                     "atoms_per_molecule": x.tm.n_atoms} for x in comps],
                        box={"edge_A": c.lateral, "target_A": list(meta["box_target_A"]), "packed_A": list(meta["box_packed_A"])},
                        packing={"method": "grid", "density_g_cm3": meta["solvent"]["density_g_cm3"],
                                 "density_source": meta["solvent"]["density_source"], "seed": c.seed})
    par = sim.Parameterization(
        components=[{"component": x.tm.name, "forcefield": x.tm.forcefield, "label": x.tm.label, "resolution": "all-atom",
                     "overrides": list(x.tm.overrides), "charges": x.tm.forcefield, "options": dict(x.tm.options or {})} for x in comps],
        physics={"vdw": {"form": "LJ 12-6", "method": "cutoff", "cutoff_A": c.cutoff, "long_range": "homogeneous tail correction",
                         "switched": "soft core, α = 0.5"},
                 "coulomb": {"method": "PME", "accuracy": c.kspace_accuracy, "mesh": "OpenMM's choice"},
                 "mixing": mix["mixing"], "special_lj": list(mix["special_lj"]), "special_coul": list(mix["special_coul"]),
                 "constraints": "rigid water; X-H bonds",
                 "engine": {"name": "openmm", "platform": c.openmm_platform, "precision": c.openmm_precision,
                            "thermostat": f"Langevin, friction {c.friction:g}/ps", "barostat": "Monte Carlo along z"}},
        checks=[{"check": "neutral", "ok": abs(sum(x.count * x.tm.net_charge for x in comps)) < 1e-6},
                {"check": "box edge > 2 x cutoff", "ok": float(c.lateral) > 2 * float(c.cutoff) + 1}])
    n = len(meta["windows"]["stages"])
    return sim.Run(KIND, name=meta["name"], system=system, parameterization=par, protocol=protocol_for(c, meta["windows"]), engine="openmm",
                   notes=[f"{n} windows of {meta['windows']['ns']:g} ns"])


# ------------------------------------------------------------------------------------------------ the folder
@dataclass
class Plan:
    """Everything of a folder before it is written."""

    config: L.LiquidSlabConfig
    components: list[Component]
    positions: np.ndarray
    box: tuple[float, float, float]
    meta: dict
    run: sim.Run


@dataclass
class SolvationSetup:
    out_dir: Path
    config: L.LiquidSlabConfig
    choices: SolvationConfig
    components: list[Component]
    box: tuple[float, float, float]
    windows: dict
    notes: list[str]
    findings: list
    files: list[Path]

    @property
    def n_atoms(self) -> int:
        return sum(c.count * c.tm.n_atoms for c in self.components)

    @property
    def n_molecules(self) -> int:
        return sum(c.count for c in self.components)

    @property
    def total_ns(self) -> float:
        return self.windows["stages"][-1]["end"] * float(self.config.timestep) / 1e6


def plan(solute: TypedMolecule, solvent: Solvent, ch: SolvationConfig) -> Plan:
    ch.check()
    for tm in (solute, solvent.tm):
        tm.check()
    if solute.formal_charge:
        raise ForceFieldError(f"{solute.name} is an ion: only neutral molecules can be switched off here (docs/SOLVATION_MD.md)")
    if not solvent.water:
        rules = [(t.mixing, tuple(t.special_lj), tuple(t.special_coul)) for t in (solute, solvent.tm)]
        if rules[0] != rules[1]:
            raise ForceFieldError(f"{solute.name} ({solute.label}) and {solvent.name} ({solvent.tm.label}) follow different mixing or 1-4 "
                                  "rules: one force field for both")
    edge = box_edge(solute, ch)
    n = count(solvent, edge)
    pos, box = build(solute, solvent, edge, n, int(ch.seed))
    comps = [Component("solute", solute, 1), Component("water" if solvent.water else "solvent", solvent.tm, n, solute.n_atoms)]
    cfg = run_config(ch, edge)
    m = W.model(solvent.water or W.DEFAULT)
    name = f"{solute.name} in {solvent.name}"
    notes = list(dict.fromkeys([*solute.notes, *solvent.tm.notes]))
    meta = {"generator": f"QuantaBench {__version__}", "created": datetime.now().isoformat(timespec="seconds"), "kind": KIND, "name": name,
            "n_molecules": 1 + n, "n_atoms": len(pos), "box_target_A": [edge] * 3, "box_packed_A": [float(x) for x in box],
            "density_pack_g_cm3": solvent.density, "config": asdict(cfg), "choices": asdict(ch),
            "solute": {"name": solute.name, "smiles": solute.smiles},
            "solvent": {"name": solvent.name, "smiles": solvent.tm.smiles, "count": n, "water": solvent.water,
                        "density_g_cm3": solvent.density, "density_source": solvent.source,
                        "molar_mass": sum(solvent.tm.lj_types[t].mass for t in solvent.tm.atom_types)},
            "windows": windows_record(ch, solute), "components": [c.record() for c in comps], "rigid": rigid_record(comps, m),
            "long_range": dict(cfg.long_range), "molecule": solute.to_dict(), "notes": notes, "packing": "grid"}
    return Plan(cfg, comps, pos, box, meta, run_record(comps, cfg, meta))


def _readme(s: SolvationSetup, meta: Mapping) -> str:
    c, ch, w = s.config, s.choices, s.windows
    solute, solvent = s.components
    out = [f"QuantaBench {__version__}: {meta['name']}", "=" * 60, "", "WHAT THIS SIMULATES",
           f"  One {solute.tm.name} ({solute.tm.smiles}) among {solvent.count} molecules of {meta['solvent']['name']}, in a box {c.lateral:g} A",
           f"  wide. {len(w['stages'])} windows of {w['ns']:g} ns: first its charges go, then its Lennard-Jones energy with the liquid.",
           f"  {c.temperature:g} K, {c.pressure_atm:g} atm, {c.timestep:g} fs, {s.total_ns:g} ns in all.", "",
           "WHAT IT GIVES (quantabench-cli md solvation-energy .)",
           "  The free energy of moving the molecule from the gas into the liquid (1 mol/L in both), with its error, and from it",
           "  Henry's constant in water, a partition coefficient with a second run in another liquid, or the vapour pressure in its",
           "  own liquid.", "", "WHAT IT LEAVES OUT",
           "  Whatever the force field leaves out: the molecule does not become more polar in water.", "", "FORCE FIELDS"]
    for x in s.components:
        out += [f"  {x.tm.name}: {x.tm.label}", *(f"    {t}" for t in choice_lines(x.tm))]
    out += [f"  Mixing: {meta['molecule']['mixing']} for every pair, the water's oxygen included.",
            f"  Lennard-Jones cut at {ch.cutoff:g} A with the homogeneous tail correction; particle-mesh Ewald.",
            "  Every coefficient: ff.params; its source: liquid_setup.json.", "  References:"]
    out += [f"    - {r}" for r in dict.fromkeys(r for x in s.components for r in x.tm.references)]
    if s.notes:
        out += ["  Notes:", *(f"    - {n}" for n in s.notes)]
    out += ["", "HOW TO RUN", f"  quantabench-cli md run {s.out_dir.name}        (pause: md pause, continue: md resume)"]
    return "\n".join(out) + "\n"


def write_solvation(solute: TypedMolecule, solvent: Solvent, out_dir: str | Path, config: SolvationConfig | None = None, *,
                    force: bool = False) -> SolvationSetup:
    """Write a runnable folder. The pre-flight checks run before anything is written."""
    from . import preflight as PF

    ch = config or SolvationConfig()
    p = plan(solute, solvent, ch)
    findings = PF.check(p.run.system, p.run.parameterization, p.run.protocol, molecules=[c.tm for c in p.components],
                        config=asdict(p.config), setup=p.meta, engine="openmm", folder=out_dir, template=KIND)
    PF.refuse(findings, force)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    s = SolvationSetup(out, p.config, ch, p.components, p.box, p.meta["windows"], p.meta["notes"], findings, [])
    p.meta["counts"] = write_data(out / START_DATA, p.components, p.positions, p.box, p.meta["name"])
    write_params(out / "ff.params", p.components)
    (out / "README.txt").write_text(_readme(s, p.meta), encoding="utf-8")
    (out / "liquid_setup.json").write_text(json.dumps(p.meta, indent=1) + "\n", encoding="utf-8")
    PF.store(p.run, findings).save(out)
    s.files = [out / f for f in (START_DATA, "ff.params", "README.txt", "liquid_setup.json", sim.RUN_FILE)]
    return s
