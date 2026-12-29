"""One molecule crossing the surface of water: the free energy at every depth, and from it K_ia (MD-PMF-1).

``write_water_surface`` writes a run folder with one part, **surface** (OpenMM): a layer of rigid water with a vacuum on both sides, and the molecule
twice. A spring along z holds each copy at a height over the water's centre of mass, and window by window the height changes by ``spacing``: the
first copy goes from the vacuum over the upper surface down into the water, the second one from the water up through the lower surface. At every sample the
heights go into ``surface.txt``; ``md.water_surface_analysis`` joins the windows with MBAR into the free energy profile (``md surface-energy``).

What it gives, for a force field that has the molecule:

* how deep the well at the surface is, and where;
* **K_ia**, the air-water interfacial adsorption coefficient: the molecules on the surface over the concentration in the water, in the dilute limit;
* for a neutral molecule log Kaw as well, from the vacuum's side of the profile.

**Two copies in opposite directions** cost no more than one, because the box needs two surfaces anyway. They stay apart, one deep when the other is out, and they
are a test: a profile that depends on the direction has not settled.

**More copies.** ``per_side`` copies at each surface, far enough apart not to feel each other, share the heights: each does its own stretch, so the run is that many times
shorter in a box that much larger. A GPU does such a box nearly as fast.

**Ions.** An anion brings its counter-ion, which moves freely in the water. An ion does not leave the water for the vacuum, so its windows end ``height_ion`` over
the surface: K_ia needs no more. Everything else is as in ``md.water_slab``: LJ-PME, rigid water, X-H bonds rigid, 2 fs, NVT.

The method is that of Lemay et al. (2023), who came within 0.5 log units of the measured K_ia on average for ten molecules, four PFAS among them, with OPLS-AA
and SPC water; their log Kaw were much less reliable.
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
from . import liquid as L
from . import openmm_engine as OE
from . import sim
from . import water as W
from .forcefield import ForceFieldError, TypedMolecule, choice_lines
from .water_slab import (
    WATER_DENSITY,
    Component,
    _upright,
    fill_water,
    place_ions,
    rigid_record,
    slim,
    write_data,
    write_params,
)

KIND = "water-surface"
PART = "surface"
START_DATA = "surface_start.data"
SAMPLES = "surface.txt"
PULL_GROUP = 10                              # the springs' force group
#: copies at each surface -> where they stand (shares of the box's width): at the upper surface, at the lower one
PLACES = {1: (((0.25, 0.25),), ((0.75, 0.75),)),
          2: (((0.25, 0.25), (0.75, 0.75)), ((0.75, 0.25), (0.25, 0.75))),
          4: (tuple((x, y) for x in (0.125, 0.625) for y in (0.125, 0.625)), tuple((x, y) for x in (0.375, 0.875) for y in (0.375, 0.875)))}
AMU_A3 = 0.602214076                         # g/cm³ -> amu/Å³
REFERENCE = ("Lemay, Sontarp, Martinez et al. Molecular dynamics simulation prediction of the partitioning constants (KH, Kiw, Kia) of 82 legacy and "
             "emerging organic contaminants at the water-air interface. Environ. Sci. Technol. 2023, 57, 6296-6308. doi:10.1021/acs.est.3c00267")


@dataclass
class SurfaceConfig:
    """The choices (Å, ns, ps, fs, K, kcal/mol)."""

    temperature: float = 298.15
    water: str = W.DEFAULT
    lateral: float | None = None             # None: by the cutoff and the molecule's length
    thickness: float = 40.0                  # of the water
    vacuum: float = 20.0                     # beyond the highest place of the molecule
    depth: float = 13.0                      # the deepest window, under the surface
    height: float = 14.0                     # the highest window, over the surface
    height_ion: float = 6.0                  # ... of an ion
    spacing: float = 1.5                     # between windows
    spring: float | None = None              # kcal/mol/Å²; None: by the spacing, so that neighbours overlap
    per_side: int = 1                        # copies at each surface, which share the heights: PLACES
    cation: str = "Na"
    timestep: float = 2.0
    cutoff: float = 12.0
    warmup_ps: float = 20.0
    equil_ns: float = 0.3
    settle_ps: float = 200.0                 # of each window
    window_ns: float = 2.0                   # sampled in each window
    sample_ps: float = 0.2
    seed: int = 20261224
    reference_log_kia: float | None = None   # measured, K_ia in cm, for the report
    reference_note: str = ""

    def check(self) -> None:
        W.model(self.water)
        for name in ("temperature", "thickness", "vacuum", "depth", "height", "height_ion", "spacing", "timestep", "cutoff", "warmup_ps", "equil_ns", "settle_ps",
                     "window_ns", "sample_ps"):
            if not float(getattr(self, name)) > 0:
                raise ValueError(f"{name} must be more than 0")
        if self.spring is not None and not float(self.spring) > 0:
            raise ValueError("spring must be more than 0")
        if self.lateral is not None and float(self.lateral) <= 2.0 * float(self.cutoff) + 1.0:
            raise ValueError(f"a {float(self.lateral):g} Å wide box is too narrow for a {float(self.cutoff):g} Å cutoff (more than {2 * float(self.cutoff) + 1:g} Å)")
        if float(self.thickness) < 2.0 * float(self.depth):
            raise ValueError(f"{float(self.thickness):g} Å of water are too thin for windows {float(self.depth):g} Å deep (at least {2 * float(self.depth):g} Å)")
        if self.per_side not in PLACES:
            raise ValueError(f"per_side must be one of {', '.join(map(str, PLACES))}")
        if float(self.spacing) > 3.0:
            raise ValueError("windows more than 3 Å apart leave gaps")
        if self.timestep > 2.0:
            raise ValueError("a time step over 2 fs is too long for the angles of the molecules")


def spring_of(ch: SurfaceConfig) -> float:
    """A spring whose spread is 0.58 of the windows' distance, so that neighbours share about a third of their samples."""
    return float(ch.spring) if ch.spring else round(3.0 * OE.BOLTZ_KCAL * float(ch.temperature) / float(ch.spacing) ** 2, 3)


def lateral_of(tm: TypedMolecule, ch: SurfaceConfig) -> float:
    """The box's width: each copy at a surface has a square to itself, wider than the molecule by 16 Å and than two cutoffs by 4 Å."""
    d = tm.positions[:, None] - tm.positions[None]
    longest = float(np.sqrt((d**2).sum(-1)).max())
    apart = math.sqrt(ch.per_side)
    if ch.lateral is None:
        return round(apart * max(2.0 * float(ch.cutoff) + 4.0, longest + 16.0), 1)
    if ch.per_side > 1 and float(ch.lateral) / apart < longest + 8.0:
        raise ValueError(f"{float(ch.lateral):g} Å are too narrow for {ch.per_side} copies at each surface (at least {apart * (longest + 8.0):.0f} Å)")
    return float(ch.lateral)


# ------------------------------------------------------------------------------------------------ the start
def masses(tm: TypedMolecule) -> np.ndarray:
    return np.array([tm.lj_types[t].mass for t in tm.atom_types])


def windows_record(ch: SurfaceConfig, half: float, ion: bool, n_atoms: int) -> dict:
    """The windows as ``liquid_setup.json`` has them: for each the heights ``z`` of the copies over the water's centre (Å), those at the upper surface first, and the
    steps where it starts, has settled and ends. The copies at one surface share the heights, a stretch each; those at the upper one go down, the others up."""
    dt = float(ch.timestep)
    low, high = half - float(ch.depth), half + float(ch.height_ion if ion else ch.height)
    each = math.ceil(max(4, math.ceil((high - low) / float(ch.spacing) - 1e-6) + 1) / ch.per_side)
    up = [round(float(z), 4) for z in np.linspace(low, high, each * ch.per_side)]
    down = up[::-1]
    every = max(1, round(float(ch.sample_ps) * 1000.0 / dt / 50)) * 50
    settle = every * max(1, round(float(ch.settle_ps) * 1000.0 / dt / every))
    prod = every * max(1, round(float(ch.window_ns) * 1e6 / dt / every))
    warm = L._steps(float(ch.warmup_ps) * 1000.0 / dt)
    at = warm + L._steps(float(ch.equil_ns) * 1e6 / dt)
    stages = []
    for i in range(each):
        stages.append({"z": [way[j * each + i] for way in (down, up) for j in range(ch.per_side)], "start": at, "settled": at + settle, "end": at + settle + prod})
        at += settle + prod
    return {"stages": stages, "heights": up, "per_side": int(ch.per_side), "spring_kcal_A2": spring_of(ch), "sample_every": every, "warmup": warm, "atoms": n_atoms,
            "surface_A": half, "ns": prod * dt / 1e6}


def windows_for(ch: SurfaceConfig, smiles: str) -> dict:
    """The windows before the molecule is typed: only its charge counts."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles or "C")
    return windows_record(ch, 0.5 * float(ch.thickness), mol is not None and Chem.GetFormalCharge(mol) != 0, 0)


def build(comps: Sequence[Component], ch: SurfaceConfig, lx: float, heights: Sequence[float]) -> tuple[np.ndarray, np.ndarray]:
    """(positions, box): the copies at the ``heights`` of the first window, those of the lower surface upside down under the middle, the ions, and the water wherever
    nothing else is. Sets the water's ``count``."""
    rng = np.random.default_rng(int(ch.seed))
    half = 0.5 * float(ch.thickness)
    solute, water = comps[0], comps[-1]
    m = masses(solute.tm)
    up = _upright(solute.tm, slim(solute.tm, int(ch.seed)))
    up = up - np.average(up, axis=0, weights=m)
    parts = [up * np.array([1.0, side, side]) + (x * lx, y * lx, side * z)
             for side, places, zs in zip((1.0, -1.0), PLACES[ch.per_side], (heights[:ch.per_side], heights[ch.per_side:]), strict=True)
             for (x, y), z in zip(places, zs, strict=True)]
    solutes = np.concatenate(parts)
    ion = next((c for c in comps if c.role == "ion"), None)
    if ion is not None:
        parts += [p[None, :] for p in place_ions(ion.count, solutes, lx, half, rng)]
    filled, water.count = fill_water(np.concatenate(parts), lx, half, W.model(ch.water), water.tm, rng)
    pos = np.concatenate([*parts, filled])
    lz = 2.0 * (max(half, float(np.abs(solutes[:, 2]).max())) + float(ch.vacuum))
    at = 0
    for c in comps:
        c.first = at
        at += c.count * c.tm.n_atoms
    return pos + (0.0, 0.0, 0.5 * lz), np.array([lx, lx, lz])


# ------------------------------------------------------------------------------------------------ the springs
def add_pull(system, windows: Mapping, n_atoms: int):
    """The springs, on ``openmm_engine.build_system``'s system; returns their force, for ``hold``. A copy's height is its centre of mass over that of the water's
    oxygens, up for the copies at the upper surface and down for the others."""
    import openmm as mm

    force = mm.CustomCentroidBondForce(2, "0.5*k*(side*(z1 - z2) - z0)^2")
    force.addGlobalParameter("k", float(windows["spring_kcal_A2"]) * OE.KCAL * 100.0)             # kcal/mol/Å² -> kJ/mol/nm²
    force.addPerBondParameter("side")
    force.addPerBondParameter("z0")
    n, copies = int(windows["atoms"]), 2 * int(windows["per_side"])
    for i in range(copies):
        force.addGroup(list(range(i * n, (i + 1) * n)))
    water = force.addGroup(list(range(int(windows["water_first"]), n_atoms, int(windows["water_atoms"]))))
    for i, z in enumerate(windows["stages"][0]["z"]):
        force.addBond([i, water], [1.0 if 2 * i < copies else -1.0, float(z) / 10.0])
    force.setForceGroup(PULL_GROUP)
    system.addForce(force)
    return force


def hold(force, context, heights: Sequence[float]) -> None:
    """Move the springs to a window's ``z`` (Å)."""
    for i, z in enumerate(heights):
        groups, (side, _z0) = force.getBondParameters(i)
        force.setBondParameters(i, groups, [side, float(z) / 10.0])
    force.updateParametersInContext(context)


def heights_of(positions: np.ndarray, weights: np.ndarray, windows: Mapping) -> np.ndarray:
    """The copies' heights (Å) from the positions (Å, not wrapped along z); ``weights``: one molecule's masses."""
    n, half = int(windows["atoms"]), int(windows["per_side"])
    middle = positions[int(windows["water_first"])::int(windows["water_atoms"]), 2].mean()
    z = positions[:2 * half * n, 2].reshape(2 * half, n) @ (weights / weights.sum()) - middle
    z[half:] *= -1.0
    return z


# ------------------------------------------------------------------------------------------------ the run record
def run_config(ch: SurfaceConfig, lx: float) -> L.LiquidSlabConfig:
    dt = float(ch.timestep)
    base = L.LiquidSlabConfig(engine="openmm", temperature=float(ch.temperature), dispersion="ewald", cutoff=float(ch.cutoff), lateral=lx,
                              slab_thickness=float(ch.thickness), vacuum=float(ch.vacuum), settle_ns=float(ch.equil_ns), production_ns=float(ch.window_ns),
                              kb_every=0, ta_every=0, dump_every=0, frame_every=0, seed=int(ch.seed))
    out = L.at_timestep(base, dt) if dt != 1.0 else base
    return L.replace(out, pause_every=None).resolved()


def protocol_for(c: L.LiquidSlabConfig, windows: Mapping) -> sim.Protocol:
    dt = float(c.timestep)
    first = windows["stages"][0]["start"]
    stages = [sim.Stage("minimize", "minimize", 0, 0, dt, "the packed start"),
              sim.Stage("warmup", "nvt", 0, windows["warmup"], dt, f"NVT: {windows['warmup'] * dt / 1000:g} ps, tightly thermostatted, the molecules held in place"),
              sim.Stage("equilibrate", "nvt", windows["warmup"], first, dt, f"NVT at {c.temperature:g} K, the molecules held where the first window has them")]
    n = len(windows["stages"])
    for i, w in enumerate(windows["stages"], 1):
        at = [f"{z - windows['surface_A']:+.1f}" for z in w["z"]]
        k = len(at) // 2
        stages.append(sim.Stage(f"window{i}", "production", w["start"], w["end"], dt,
                                f"window {i} of {n}: held at {', '.join(at[:k])} Å from the upper surface and {', '.join(at[k:])} Å from the lower one"))
    part = sim.Part(PART, "liquid_setup.json", "log.surface", stages=stages,
                    outputs=[sim.OutputFile(SAMPLES, "ave/time", int(windows["sample_every"]), rewrites_start=False)],
                    restart_files=[f"{PART}.state.a.xml", f"{PART}.state.b.xml"], done_tag="QB_SURFACE done", product=SAMPLES,
                    needs=[START_DATA, "ff.params"])
    return sim.Protocol(KIND, "A molecule through the surface of water: free energy profile", [part], dispersion=c.dispersion,
                        restart_every=int(c.restart_every), pause_every=int(c.pause_every), guard=c.guard_record)


def run_record(comps: Sequence[Component], c: L.LiquidSlabConfig, meta: Mapping) -> sim.Run:
    mix = meta["molecule"]
    system = sim.System(name=meta["name"], kind="water-slab", n_atoms=int(meta["n_atoms"]),
                        components=[{"name": x.tm.name, "smiles": x.tm.smiles, "count": x.count, "role": x.role, "atoms_per_molecule": x.tm.n_atoms}
                                    for x in comps],
                        box={"lateral_A": c.lateral, "slab_thickness_A": c.slab_thickness, "vacuum_A": c.vacuum, "target_A": list(meta["box_target_A"])},
                        packing={"method": "grid", "density_g_cm3": WATER_DENSITY, "density_source": "water at 25 °C", "seed": c.seed})
    par = sim.Parameterization(
        components=[{"component": x.tm.name, "forcefield": x.tm.forcefield, "label": x.tm.label, "resolution": "all-atom", "overrides": list(x.tm.overrides),
                     "charges": x.tm.forcefield, "options": dict(x.tm.options or {})} for x in comps],
        physics={"vdw": {"form": "LJ 12-6", "method": "ewald", "cutoff_A": c.cutoff, "long_range": "LJ-PME"},
                 "coulomb": {"method": "PME", "accuracy": c.kspace_accuracy, "mesh": "OpenMM's choice"},
                 "mixing": mix["mixing"], "special_lj": list(mix["special_lj"]), "special_coul": list(mix["special_coul"]),
                 "constraints": "rigid water; X-H bonds; a spring along z on each copy",
                 "engine": {"name": "openmm", "platform": c.openmm_platform, "precision": c.openmm_precision,
                            "thermostat": f"Langevin, friction {c.friction:g}/ps", "vdw": "LJ-PME"}},
        checks=[{"check": "neutral", "ok": abs(sum(x.count * x.tm.net_charge for x in comps)) < 1e-6},
                {"check": "lateral box > 2 x cutoff + 1 Å", "ok": float(c.lateral) > 2 * float(c.cutoff) + 1}])
    n = len(meta["windows"]["stages"])
    return sim.Run(KIND, name=meta["name"], system=system, parameterization=par, protocol=protocol_for(c, meta["windows"]), engine="openmm",
                   notes=[f"{n} windows of {meta['windows']['ns']:g} ns, {2 * meta['windows']['per_side']} copies, half of them in the opposite direction"])


# ------------------------------------------------------------------------------------------------ the folder
@dataclass
class Plan:
    """Everything of a folder before it is written."""

    config: L.LiquidSlabConfig
    components: list[Component]
    positions: np.ndarray
    box: np.ndarray
    meta: dict
    run: sim.Run


@dataclass
class SurfaceSetup:
    out_dir: Path
    config: L.LiquidSlabConfig
    choices: SurfaceConfig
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


def plan(tm: TypedMolecule, ch: SurfaceConfig) -> Plan:
    ch.check()
    tm.check()
    if tm.formal_charge > 0:
        raise ForceFieldError(f"{tm.name} is a cation: it would need an anion as its counter-ion, which is not set up here")
    m = W.model(ch.water)
    lx, half = lateral_of(tm, ch), 0.5 * float(ch.thickness)
    windows = windows_record(ch, half, bool(tm.formal_charge), tm.n_atoms)
    comps = [Component("film", tm, 2 * ch.per_side)]
    if tm.formal_charge:
        comps.append(Component("ion", W.cation(ch.cation), -2 * ch.per_side * int(tm.formal_charge)))
    comps.append(Component("water", m.typed(), 0))
    pos, box = build(comps, ch, lx, windows["stages"][0]["z"])
    water = comps[-1]
    # where the surface is: as much water as there is, at its density in the bulk
    windows = windows_record(ch, water.count * water.tm.mass / (WATER_DENSITY * AMU_A3 * lx * lx) / 2.0, bool(tm.formal_charge), tm.n_atoms)
    windows |= {"water_first": water.first, "water_atoms": water.tm.n_atoms}
    cfg = run_config(ch, lx)
    notes = list(tm.notes)
    meta = {"generator": f"QuantaBench {__version__}", "created": datetime.now().isoformat(timespec="seconds"), "kind": KIND,
            "name": f"{tm.name} at the surface of {m.label} water", "n_molecules": sum(c.count for c in comps), "n_atoms": len(pos),
            "box_target_A": [float(x) for x in box], "box_packed_A": [float(x) for x in box], "config": asdict(cfg), "choices": asdict(ch),
            "solute": {"name": tm.name, "smiles": tm.smiles, "charge": int(tm.formal_charge), "molar_mass": tm.mass},
            "water": {"key": m.key, "label": m.label, "sites": m.sites, "surface_tension": m.surface}, "windows": windows,
            "components": [c.record() for c in comps], "rigid": rigid_record(comps, m), "long_range": dict(cfg.long_range), "molecule": tm.to_dict(),
            "notes": notes, "packing": "grid"}
    return Plan(cfg, comps, pos, box, meta, run_record(comps, cfg, meta))


def _readme(s: SurfaceSetup, meta: Mapping) -> str:
    c, w, tm = s.config, s.windows, s.components[0].tm
    ion = bool(tm.formal_charge)
    times = "twice" if w["per_side"] == 1 else f"{2 * w['per_side']} times"
    out = [f"QuantaBench {__version__}: {meta['name']}", "=" * 60, "", "WHAT THIS SIMULATES",
           f"  {c.slab_thickness:g} A of {meta['water']['label']} water in a {s.box[0]:g} x {s.box[1]:g} x {s.box[2]:.1f} A box with a vacuum on both sides, and",
           f"  {tm.name} ({tm.smiles}) {times}. A spring along z ({w['spring_kcal_A2']:g} kcal/mol/A2) holds each copy at a height, and in",
           f"  {len(w['stages'])} windows of {w['ns']:g} ns "
           + ("one goes from the vacuum into the water and the other the opposite way." if w["per_side"] == 1 else
              f"the {w['per_side']} at the upper surface go down, each its own stretch, and the {w['per_side']} at the lower one go up."),
           f"  NVT at {c.temperature:g} K, {c.timestep:g} fs, {s.total_ns:g} ns in all. Full long-range dispersion (LJ-PME).", "",
           "WHAT IT GIVES (quantabench-cli md surface-energy .)",
           "  The free energy at every depth, K_ia (the molecules on the surface over the concentration in the water, dilute)"
           + (" and its error." if ion else ","), *([] if ion else ["  and log Kaw from the side of the vacuum, with their errors."]), "", "WHAT IT LEAVES OUT",
           "  Other molecules on the surface: this is the dilute limit. " + ("Salt, beyond the one counter-ion each." if ion else ""),
           f"  The water model's own surface tension is {meta['water']['surface_tension']}.", "", "FORCE FIELDS"]
    for x in s.components:
        out += [f"  {x.tm.name}: {x.tm.label}", *(f"    {t}" for t in choice_lines(x.tm))]
    out += [f"  Mixing: {meta['molecule']['mixing']} for every pair, the water's oxygen included.",
            "  Every coefficient: ff.params; its source: liquid_setup.json.", "  References:", f"    - {REFERENCE} (the method)"]
    out += [f"    - {r}" for r in dict.fromkeys(r for x in s.components for r in x.tm.references)]
    if s.notes:
        out += ["  Notes:", *(f"    - {n}" for n in s.notes)]
    out += ["", "HOW TO RUN", f"  quantabench-cli md run {s.out_dir.name}        (pause: md pause, continue: md resume)"]
    return "\n".join(out) + "\n"


def write_water_surface(tm: TypedMolecule, out_dir: str | Path, config: SurfaceConfig | None = None, *, force: bool = False) -> SurfaceSetup:
    """Write a runnable folder. The pre-flight checks run before anything is written."""
    from . import preflight as PF

    ch = config or SurfaceConfig()
    p = plan(tm, ch)
    findings = PF.check(p.run.system, p.run.parameterization, p.run.protocol, molecules=[c.tm for c in p.components], config=asdict(p.config),
                        setup=p.meta, engine="openmm", folder=out_dir, template=KIND)
    PF.refuse(findings, force)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    s = SurfaceSetup(out, p.config, ch, p.components, tuple(float(x) for x in p.box), p.meta["windows"], p.meta["notes"], findings, [])
    p.meta["counts"] = write_data(out / START_DATA, p.components, p.positions, p.box, p.meta["name"])
    write_params(out / "ff.params", p.components)
    (out / "README.txt").write_text(_readme(s, p.meta), encoding="utf-8")
    (out / "liquid_setup.json").write_text(json.dumps(p.meta, indent=1) + "\n", encoding="utf-8")
    PF.store(p.run, findings).save(out)
    s.files = [out / f for f in (START_DATA, "ff.params", "README.txt", "liquid_setup.json", sim.RUN_FILE)]
    return s
