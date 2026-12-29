"""Water with a vacuum or another liquid on both sides, clean or with a film of a molecule on each surface (MD-WATER-1).

``write_water_slab`` writes a run folder with one part, **slab**: a layer of rigid water (``md.water``), on each of its two
surfaces the same number of molecules with their heads in the water and their tails out, and for an ion the counter-ions
under them. The run is NVT from a packed start: minimize, a short warm-up, then ``settle_ns + production_ns``.

What it gives (``md.water_slab_analysis``, ``md water-slab-properties``): the surface tension of the covered water at a chosen
surface area per molecule, and with a clean slab of the same water the surface pressure Π = σ(clean) − σ. Several areas make
the isotherm that Gibbs' and Langmuir's equations describe from the measured side. Also the profiles of the water, the heads,
the tails and the ions across the surface, how many molecules left it for the water, and how upright they stand.

The number of molecules on the surface is set, not found: this is the film at that coverage, not the coverage at a
concentration in the water. For short chains some go into the water, and the analysis counts them.

**The surface tension** comes from the test area alone (``openmm_run.TestArea``: molecules moved as wholes), because the water is
rigid: the pressure from moving every atom with the box, the other estimator of the liquid slabs, leaves out the forces that
hold a rigid molecule together. The two routes agree for rigid water when each is done right (Vega and de Miguel 2007).

**Force fields.** The molecule brings its own (``md.forcefield``: OPLS-AA/PF by default), and its mixing rule holds for the whole
box, the water's oxygen included. Sulfonates, fluorotelomer alcohols and other molecules with a published head are typed;
the force field refuses the rest with its reason. Counter-ions: OPLS-AA's Li⁺, Na⁺, K⁺.

**Another liquid instead of the vacuum** (``oil``; SIM-6): the same layer of water with a liquid that does not mix with it beyond
both surfaces, so the box holds two interfaces and no vapour. The result is the interfacial tension, by the same test area, and
with a film how much the molecule lowers it. The box keeps its width and breathes along z at the pressure (a barostat that
scales z alone and moves molecules as wholes), because the liquid starts loosely packed and must find its own density. What
dissolves into the other liquid in the run is what the force fields make of it; nothing is held back.

The engine is OpenMM: four-site water, rigid molecules and the test area in one run. Full long-range dispersion (LJ-PME)
always, which a surface needs. X-H bonds of the molecules are held rigid too, so the time step is 2 fs.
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
from . import sim
from . import water as W
from .forcefield import ForceFieldError, TypedMolecule, choice_lines, type_molecule
from .openmm_run import WARMUP_Z_ATM

KIND = "water-slab"
PART = "slab"
START_DATA = "slab_start.data"
WATER_DENSITY = 0.997                      # g/cm³ at 25 °C, to fill the layer
WARMUP_PS = 20.0
#: a fluorocarbon chain standing upright covers about this much surface (Å²): a denser film cannot stay flat
CHAIN_AREA = 28.0
HEAD_ELEMENTS = ("O", "N", "S", "P")
ROLES = ("film", "ion", "water", "oil")
OIL_GAP = 2.4                              # Å between the packed molecules of the other liquid, and to what lies next to it


@dataclass
class WaterSlabConfig:
    """The choices (Å, Å², ns, ps, fs, K)."""

    temperature: float = 298.15
    water: str = W.DEFAULT
    per_side: int = 0                        # molecules on each surface; or ``area`` per molecule
    area: float | None = None
    lateral: float = 40.0
    thickness: float = 50.0                  # of the water
    vacuum: float = 40.0                     # beyond the film, on each side; not used with another liquid there
    oil_thickness: float = 40.0              # of the other liquid, at its own density
    pressure_atm: float = 1.0                # with another liquid: along z
    cation: str = "Na"
    timestep: float = 2.0
    cutoff: float = 12.0
    settle_ns: float = 2.0
    production_ns: float = 8.0
    frames_ps: float = 10.0
    test_area_fs: float = 200.0
    seed: int = 20261224
    # what the report compares the tension of the clean interface with (mN/m); None: for clean water the measured one
    reference_tension: float | None = None
    reference_note: str = ""

    def check(self) -> None:
        W.model(self.water)
        if self.per_side < 0 or (self.area is not None and self.area <= 0):
            raise ValueError("molecules per side: 0 (clean water) or more; an area per molecule above 0")
        for name in ("temperature", "lateral", "thickness", "vacuum", "timestep", "cutoff", "settle_ns", "production_ns",
                     "frames_ps", "test_area_fs", "oil_thickness"):
            if not float(getattr(self, name)) > 0:
                raise ValueError(f"{name} must be more than 0")
        if self.lateral <= 2.0 * self.cutoff + 1.0:
            raise ValueError(f"a {self.lateral:g} Å wide box is too narrow for a {self.cutoff:g} Å cutoff "
                             f"(more than {2 * self.cutoff + 1:g} Å)")
        if self.timestep > 2.0:
            raise ValueError("a time step over 2 fs is too long for the angles of the molecules")

    def count(self) -> int:
        """Molecules on each surface: as set, or what ``area`` leaves room for."""
        return int(self.per_side) if self.area is None else max(1, round(self.lateral**2 / float(self.area)))


@dataclass
class Component:
    """One kind of molecule in the box: ``count`` copies, one after the other, from atom ``first`` on."""

    role: str                                # film | ion | water | oil
    tm: TypedMolecule
    count: int
    first: int = 0

    def record(self) -> dict:
        return {"role": self.role, "name": self.tm.name, "smiles": self.tm.smiles, "count": self.count, "first_atom": self.first,
                "atoms_per_molecule": self.tm.n_atoms, "molecule": self.tm.to_dict()}


# ------------------------------------------------------------------------------------------------ the data file
KINDS = (("bond", 2), ("angle", 3), ("dihedral", 4), ("improper", 4))


def type_ids(comps: Sequence[Component]) -> list[dict[str, dict[str, int]]]:
    """Per component, {"atom" | "bond" | ...: {type name: number}}, numbered through all components."""
    n = dict.fromkeys(("atom", "bond", "angle", "dihedral", "improper"), 0)
    out = []
    for c in comps:
        one = {}
        for kind, types in (("atom", c.tm.lj_types), *((k, getattr(c.tm, f"{k}_types")) for k, _ in KINDS)):
            one[kind] = {name: n[kind] + i for i, name in enumerate(types, start=1)}
            n[kind] += len(types)
        out.append(one)
    return out


def write_data(path: Path, comps: Sequence[Component], positions: np.ndarray, box: Sequence[float], title: str) -> dict:
    """A LAMMPS ``atom_style full`` data file of all components, in order; the section counts."""
    ids = type_ids(comps)
    atoms, terms = [], {k: [] for k, _ in KINDS}
    i = m = 0
    for c, tid in zip(comps, ids):
        t = [tid["atom"][a] for a in c.tm.atom_types]
        for _copy in range(c.count):
            m += 1
            for kind, k in KINDS:
                rows = terms[kind]
                for term in getattr(c.tm, f"{kind}s"):
                    rows.append(f"{len(rows) + 1} {tid[kind][term[k]]} " + " ".join(str(i + a + 1) for a in term[:k]))
            for a in range(c.tm.n_atoms):
                x, y, z = positions[i]
                atoms.append(f"{i + 1} {m} {t[a]} {c.tm.charges[a]:.8f} {x:.6f} {y:.6f} {z:.6f} 0 0 0")
                i += 1
    counts = {"atoms": len(atoms), **{f"{k}s": len(terms[k]) for k, _ in KINDS}}
    head = [f"{title} (QuantaBench {__version__}; atom_style full, units real)", "",
            *(f"{v} {k}" for k, v in counts.items()), ""]
    for kind in ("atom", *(k for k, _ in KINDS)):
        n = sum(len(t[kind]) for t in ids)
        if n:
            head.append(f"{n} {kind} types")
    head += ["", *(f"0.0 {box[d]:.8f} {c}lo {c}hi" for d, c in enumerate("xyz")), "", "Masses", ""]
    head += [f"{tid['atom'][k]} {t.mass:.5f} # {k}" for c, tid in zip(comps, ids) for k, t in c.tm.lj_types.items()]
    out = [*head, "", "Atoms # full", "", *atoms]
    for kind, _k in KINDS:
        if terms[kind]:
            out += ["", kind.capitalize() + "s", "", *terms[kind]]
    path.write_text("\n".join(out) + "\n", encoding="utf-8")
    return counts


def write_params(path: Path, comps: Sequence[Component]) -> None:
    """``ff.params`` of all components, each coefficient with its type's name; LigParGen's values with where they came from, the header
    LigParGen put on them and that they are for comparison (``md.ligpargen.comparison_lines``)."""
    from .ligpargen import comparison_lines

    out = [f"# Force-field coefficients (QuantaBench {__version__}). Units real (kcal/mol, Å, degrees).",
           "# Sources: README.txt and liquid_setup.json."]
    for c, tid in zip(comps, type_ids(comps)):
        out += ["", f"# {c.tm.name}: {c.tm.label}", *(f"# {x}" for x in comparison_lines(c.tm))]
        for k, t in c.tm.lj_types.items():
            out.append(f"pair_coeff {tid['atom'][k]} {tid['atom'][k]} {L._g(t.epsilon)} {L._g(t.sigma)}  # {k} {t.element}")
        for kind, _n in KINDS:
            for k, t in getattr(c.tm, f"{kind}_types").items():
                out.append(f"{kind}_coeff {tid[kind][k]} {L._coeff_text(t.style, t.coeffs)}  # {k}")
    path.write_text("\n".join(out) + "\n", encoding="utf-8")


def rigid_record(comps: Sequence[Component], model: W.WaterModel) -> dict:
    """The ``"rigid"`` record (``openmm_engine.rigid_model``): the water's bonds and angle, its charge site, and the X-H bonds
    of the other molecules."""
    bonds, angles, site = [], [], None
    for c, tid in zip(comps, type_ids(comps)):
        if c.role == "water":
            bonds.append(tid["bond"]["OW-HW"])
            angles += tid["angle"].values()
            if model.sites == 4:
                site = {"bond": tid["bond"]["OW-MW"], "w_O": 1.0 - 2.0 * model.w_H, "w_H": model.w_H}
            continue
        for i, j, t in c.tm.bonds:
            if "H" in (c.tm.elements[i], c.tm.elements[j]) and tid["bond"][t] not in bonds:
                bonds.append(tid["bond"][t])
    return {"bonds": sorted(bonds), "angles": sorted(angles), "site": site}


# ------------------------------------------------------------------------------------------------ the start
def head_atoms(tm: TypedMolecule) -> list[int]:
    """The polar end of the molecule: its O, N, S and P with the atoms bonded to them, except chain carbons that also carry F.
    A molecule without any (a perfluoroalkane): its first heavy atom."""
    polar = {i for i, e in enumerate(tm.elements) if e in HEAD_ELEMENTS}
    near = {i: set() for i in range(tm.n_atoms)}
    for i, j, _t in tm.bonds:
        near[i].add(j)
        near[j].add(i)
    fluorinated = {i for i in range(tm.n_atoms) if any(tm.elements[k] == "F" for k in near[i])}
    out = set(polar)
    for i in polar:
        out |= {k for k in near[i] if tm.elements[k] == "H" or (tm.elements[k] == "C" and k not in fluorinated)}
    return sorted(out) or [next(i for i, e in enumerate(tm.elements) if e != "H")]


def tail_end(tm: TypedMolecule, head: Sequence[int]) -> int:
    """The heavy atom farthest from the head along the bonds."""
    near = {i: [] for i in range(tm.n_atoms)}
    for i, j, _t in tm.bonds:
        near[i].append(j)
        near[j].append(i)
    seen, front, last = set(head), list(head), head[0]
    while front:
        front = [k for a in front for k in near[a] if k not in seen and not seen.add(k)]
        heavy = [a for a in front if tm.elements[a] not in ("H", "F")]
        last = heavy[0] if heavy else last
    return last


def slim(tm: TypedMolecule, seed: int = 42) -> np.ndarray:
    """The slimmest conformer (Å) when it stands on its head: the one whose heavy atoms lie closest to the line from the head
    to the tail's end, of QuantaBench's own conformer search. A film starts from stretched molecules, whatever the lowest
    conformer in the gas is; they bend as they like in the run."""
    if tm.n_atoms < 5:
        return tm.positions
    try:
        shapes = L.conformer_ensemble(tm, 30, window_kcal=8.0, seed=seed).positions
    except (ValueError, RuntimeError):
        shapes = []

    def radius(x: np.ndarray) -> float:
        up = _upright(tm, x)
        heavy = [i for i, e in enumerate(tm.elements) if e != "H"]
        return float(np.sqrt((up[heavy, :2] ** 2).sum(axis=1).mean()))

    return min([tm.positions, *shapes], key=radius)


def _upright(tm: TypedMolecule, x: np.ndarray | None = None) -> np.ndarray:
    """The molecule with its head's middle at the origin and its tail along +z."""
    head = head_atoms(tm)
    x = tm.positions if x is None else np.asarray(x, dtype=float)
    p = x - x[head].mean(axis=0)
    if tm.n_atoms == 1:
        return p * 0.0
    v = p[tail_end(tm, head)]
    n = np.linalg.norm(v)
    if n < 1e-6:
        return p
    v = v / n
    axis, c = np.cross(v, (0.0, 0.0, 1.0)), float(v[2])
    s = np.linalg.norm(axis)
    if s < 1e-9:
        return p * (1.0 if c > 0 else np.array([1.0, -1.0, -1.0]))
    k = axis / s
    cross = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return p @ (np.eye(3) + s * cross + (1.0 - c) * cross @ cross).T


def pack_oil(tm: TypedMolecule, count: int, lx: float, rng: np.random.Generator, seed: int) -> tuple[np.ndarray, float]:
    """``count`` molecules standing on a square grid in as many layers as they need, each turned about its long axis and half of them
    upside down: (positions with z from 0, the height they take). Looser than the liquid; the barostat closes it up."""
    x = slim(tm, seed)
    heavy = [i for i, e in enumerate(tm.elements) if e != "H"]
    x = x - x[heavy].mean(axis=0)
    if tm.n_atoms > 1:                                                 # the longest axis along z
        _u, _s, vt = np.linalg.svd(x, full_matrices=False)
        x = x @ vt.T[:, [1, 2, 0]] if len(vt) == 3 else x
        if np.linalg.det(vt) < 0:
            x = x * np.array([-1.0, 1.0, 1.0])
    x = x - np.array([*(0.5 * (x[:, :2].min(axis=0) + x[:, :2].max(axis=0))), x[:, 2].min()])
    wide = 2.0 * float(np.linalg.norm(x[:, :2], axis=1).max()) + OIL_GAP
    tall = float(x[:, 2].max()) + OIL_GAP
    side = int(lx // wide)
    if side < 1:
        raise ValueError(f"the other liquid's molecule is wider than the box ({wide:.0f} Å): a wider box")
    layers = math.ceil(count / side**2)
    sites = np.array([((i + 0.5) * lx / side, (j + 0.5) * lx / side, k * tall) for k in range(layers) for j in range(side)
                      for i in range(side)])
    top = sites[:, 2] == (layers - 1) * tall                           # the last layer is not full: its places spread out
    keep = np.concatenate([np.flatnonzero(~top), rng.permutation(np.flatnonzero(top))[:count - int((~top).sum())]])
    out = []
    for p in sites[np.sort(keep)]:
        a = rng.uniform(0, 2 * math.pi)
        r = np.array([[math.cos(a), -math.sin(a), 0], [math.sin(a), math.cos(a), 0], [0, 0, 1.0]])
        y = x @ r.T
        if rng.random() < 0.5:                                         # upside down, a half turn about x: the hand is kept
            y = y * np.array([1.0, -1.0, -1.0]) + (0.0, 0.0, tall - OIL_GAP)
        out.append(y + p)
    return np.concatenate(out), layers * tall


def _sites(n: int, width: float) -> np.ndarray:
    """``n`` places in a square of ``width`` x ``width``, evenly spread in staggered rows: (n, 2)."""
    rows = max(1, round(math.sqrt(n * 2.0 / math.sqrt(3.0))))
    rows += rows % 2 if rows > 1 else 0                              # an even number of rows staggers across the boundary
    per = [n // rows + (r < n % rows) for r in range(rows)]
    out = [((k + 0.25 + 0.5 * (r % 2)) / m * width, (r + 0.5) / rows * width) for r, m in enumerate(per) for k in range(m)]
    return np.array(out)


def place_ions(count: int, solutes: np.ndarray, lx: float, half: float, rng: np.random.Generator) -> list[np.ndarray]:
    """``count`` places for counter-ions, by turns under the upper and the lower surface of a layer of water ``half`` Å to each side of z = 0."""
    placed: list[np.ndarray] = []
    for k in range(count):
        side = 1.0 if k % 2 == 0 else -1.0
        for attempt in range(2000):
            p = np.array([*rng.uniform(0, lx, 2), side * (half - rng.uniform(4.0, 8.0))])
            gap = 4.0 if attempt < 1000 else 2.6
            if all(np.linalg.norm(_min_image(p - q, lx)) > gap for q in placed) and (
                    not len(solutes) or np.linalg.norm(_min_image(solutes - p, lx), axis=1).min() > 3.0):
                placed.append(p)
                break
        else:
            raise ValueError("no room for the counter-ions: a wider box or fewer molecules")
    return placed


def fill_water(others: np.ndarray, lx: float, half: float, model: W.WaterModel, tm: TypedMolecule, rng: np.random.Generator) -> tuple[np.ndarray, int]:
    """(positions, molecules) of the water between -``half`` and ``half`` on a grid with random orientations, wherever ``others`` leaves room."""
    want = round(WATER_DENSITY * 0.602214076 * lx * lx * 2.0 * half / tm.mass)
    nx = int(lx // 3.0)
    nz = max(1, math.ceil(want / nx**2))
    while (nx + 1) ** 2 * max(1, math.ceil(want / (nx + 1) ** 2)) >= want and lx / (nx + 1) > 2.75 and \
            2.0 * half / nz < lx / nx:                               # keep the grid's spacings alike along x and z
        nx += 1
        nz = max(1, math.ceil(want / nx**2))
    g = [(np.arange(nx) + 0.5) * lx / nx, (np.arange(nz) + 0.5) * 2.0 * half / nz - half]
    grid = np.array([(x, y, z) for z in g[1] for y in g[0] for x in g[0]])
    grid = grid[np.sort(rng.permutation(len(grid))[:want])]
    if len(others):
        free = np.array([np.linalg.norm(_min_image(others - p, lx), axis=1).min() > 2.6 for p in grid])
        grid = grid[free]
    p0 = model.positions() - np.average(model.positions(), axis=0, weights=[t.mass for t in
                                                                            (tm.lj_types[a] for a in tm.atom_types)])
    return (np.einsum("nij,aj->nai", L.random_rotations(rng, len(grid)), p0) + grid[:, None, :]).reshape(-1, 3), len(grid)


def build(comps: Sequence[Component], model: W.WaterModel, cfg: WaterSlabConfig) -> tuple[np.ndarray, np.ndarray]:
    """(positions, box) of the start: the film's heads just under each surface, the ions a few Å below them, the water on a
    grid with random orientations wherever nothing else is. Sets the water's ``count``."""
    from scipy.spatial import cKDTree

    rng = np.random.default_rng(int(cfg.seed))
    lx, half = float(cfg.lateral), 0.5 * float(cfg.thickness)
    film = next((c for c in comps if c.role == "film"), None)
    ion = next((c for c in comps if c.role == "ion"), None)
    parts: list[np.ndarray] = []
    reach = half
    if film is not None:
        up = _upright(film.tm, slim(film.tm, int(cfg.seed)))
        reach = max(half, half - 1.0 + float(up[:, 2].max()))
        per = film.count // 2
        turns = rng.uniform(0, 2 * math.pi) + np.arange(24) * 2 * math.pi / 24
        for side in (1.0, -1.0):
            standing: list[np.ndarray] = []
            for x, y in _sites(per, lx):
                best = None                                    # turned about its axis to where its neighbours leave most room
                for a in rng.permutation(turns):
                    r = np.array([[math.cos(a), -math.sin(a), 0], [math.sin(a), math.cos(a), 0], [0, 0, 1.0]])
                    p = up @ r.T
                    p = (p if side > 0 else p * np.array([1.0, -1.0, -1.0])) + (x, y, side * (half - 1.0))
                    near = [q for q in standing if np.linalg.norm(_min_image((q - p).mean(axis=0), lx)[:2]) < 14.0]
                    gap = min((np.linalg.norm(_min_image(q[:, None] - p[None], lx), axis=-1).min() for q in near), default=9.0)
                    if best is None or gap > best[0]:
                        best = (gap, p)
                    if not near:
                        break
                standing.append(best[1])
            parts += standing
    solutes = np.concatenate(parts) if parts else np.zeros((0, 3))
    if ion is not None:
        placed = place_ions(ion.count, solutes, lx, half, rng)
        parts += [p[None, :] for p in placed]
    water = next(c for c in comps if c.role == "water")
    filled, water.count = fill_water(np.concatenate(parts) if parts else np.zeros((0, 3)), lx, half, model, water.tm, rng)
    parts.append(filled)
    pos = np.concatenate(parts)
    lz = 2.0 * (reach + float(cfg.vacuum))
    oil = next((c for c in comps if c.role == "oil"), None)
    if oil is not None:                                             # from the top of the film round the boundary to its bottom
        more, tall = pack_oil(oil.tm, oil.count, lx, rng, int(cfg.seed))
        lz = 2.0 * (reach + OIL_GAP) + tall
        pos = np.concatenate([pos, more + (0.0, 0.0, reach + OIL_GAP)])
    at = 0
    for c in comps:
        c.first = at
        at += c.count * c.tm.n_atoms
    # a check that nothing sits on anything: the closest contact between two molecules
    mol = np.concatenate([np.repeat(np.arange(c.count), c.tm.n_atoms) + 10**7 * k for k, c in enumerate(comps)])
    shifted = pos + (0.0, 0.0, 0.5 * lz)
    wrapped = shifted % np.array([lx, lx, lz])
    near = cKDTree(wrapped, boxsize=[lx, lx, lz]).query_pairs(1.0, output_type="ndarray")
    if len(near) and np.any(mol[near[:, 0]] != mol[near[:, 1]]):
        d = wrapped[near[:, 0]] - wrapped[near[:, 1]]
        d = np.linalg.norm(d - np.round(d / [lx, lx, lz]) * [lx, lx, lz], axis=1)[mol[near[:, 0]] != mol[near[:, 1]]]
        if d.min() < 0.7:
            raise ValueError(f"two molecules start {d.min():.2f} Å apart: a larger area per molecule")
    return shifted, np.array([lx, lx, lz])


def _min_image(d: np.ndarray, lx: float) -> np.ndarray:
    d = np.array(d, dtype=float)
    d[..., :2] -= np.round(d[..., :2] / lx) * lx
    return d


# ------------------------------------------------------------------------------------------------ the run record
def slab_config(cfg: WaterSlabConfig, oil: bool = False) -> L.LiquidSlabConfig:
    """The ``LiquidSlabConfig`` whose settings the OpenMM slab part reads."""
    dt = float(cfg.timestep)
    base = L.LiquidSlabConfig(engine="openmm", temperature=float(cfg.temperature), dispersion="ewald", cutoff=float(cfg.cutoff),
                              lateral=float(cfg.lateral), slab_thickness=float(cfg.thickness), vacuum=float(cfg.vacuum),
                              settle_ns=float(cfg.settle_ns), production_ns=float(cfg.production_ns), kb_every=0, dump_every=0,
                              seed=int(cfg.seed))
    out = L.at_timestep(base, dt) if dt != 1.0 else base
    frame = int(out.profile_freq) * max(1, round(float(cfg.frames_ps) * 1000.0 / dt / int(out.profile_freq)))
    ta = max(1, round(float(cfg.test_area_fs) / dt))
    return L.replace(out, frame_every=frame, ta_every=ta, pause_every=None,
                     **({"pressure_atm": float(cfg.pressure_atm)} if oil else {})).resolved()


def warmup_ps(oil: float = 0.0) -> float:
    """The warm-up for ``oil`` Å of another liquid (0: none). Its start is about 2.5 times too loose: the molecules turn freely there,
    so the liquid does not remember how they were stacked, and the box closes up by a little under 1 Å per ps."""
    return max(WARMUP_PS, 3.0 * float(oil))


def protocol_for(c: L.LiquidSlabConfig, oil: float = 0.0) -> sim.Protocol:
    """``oil``: Å of another liquid beyond the water (0: a vacuum)."""
    dt = float(c.timestep)
    warm_ps = warmup_ps(oil)
    what = f"constant area, {c.pressure_atm:g} atm along z" if oil else "NVT"
    warm = L._steps(warm_ps * 1000.0 / dt)
    end = L._steps(float(c.settle_ns) * 1e6 / dt) + L._steps(float(c.production_ns) * 1e6 / dt)
    part = sim.Part(PART, "liquid_setup.json", "log.slab", stages=[
        sim.Stage("minimize", "minimize", 0, 0, dt, "the packed start"),
        sim.Stage("warmup", "nvt", 0, warm, dt, f"{f'Constant area, {WARMUP_Z_ATM:g} atm along z to close the gaps' if oil else 'NVT'}: "
                                                f"{warm_ps:g} ps, tightly thermostatted"),
        sim.Stage("nvt", "production", warm, end, dt, f"{what[0].upper()}{what[1:]}: {c.settle_ns:g} ns to settle (the warm-up included), "
                                                      f"{c.production_ns:g} ns of production")],
        outputs=[sim.OutputFile("test_area.txt", "ave/time", int(c.ta_every), rewrites_start=True),
                 sim.OutputFile("density_profile.txt", "ave/chunk", int(c.profile_freq), rewrites_start=False),
                 sim.OutputFile("slab.dcd", "dcd", int(c.frame_every), rewrites_start=True)],
        restart_files=["slab.state.a.xml", "slab.state.b.xml"], done_tag="QB_SLAB done", product="slab_final.data",
        needs=[START_DATA, "ff.params"])
    title = "Water and another liquid: interfacial tension" if oil else "Water with a film on both surfaces: surface tension"
    return sim.Protocol(KIND, title, [part], dispersion="ewald",
                        restart_every=int(c.restart_every), pause_every=int(c.pause_every), guard=c.guard_record)


def run_record(comps: Sequence[Component], c: L.LiquidSlabConfig, meta: Mapping) -> sim.Run:
    film, oil = (next((x for x in comps if x.role == r), None) for r in ("film", "oil"))
    name = meta["name"]
    system = sim.System(name=name, kind=KIND, n_atoms=int(meta["n_atoms"]),
                        components=[{"name": x.tm.name, "smiles": x.tm.smiles, "count": x.count, "role": x.role,
                                     "atoms_per_molecule": x.tm.n_atoms} for x in comps],
                        box={"lateral_A": c.lateral, "slab_thickness_A": c.slab_thickness, "vacuum_A": c.vacuum,
                             "target_A": list(meta["box_target_A"])},
                        packing={"method": "grid", "density_g_cm3": WATER_DENSITY, "density_source": "water at 25 °C",
                                 "seed": c.seed})
    mix = meta["molecule"]
    par = sim.Parameterization(
        components=[{"component": x.tm.name, "forcefield": x.tm.forcefield, "label": x.tm.label, "resolution": "all-atom",
                     "overrides": list(x.tm.overrides), "charges": x.tm.forcefield, "options": dict(x.tm.options or {})}
                    for x in comps],
        physics={"vdw": {"form": "LJ 12-6", "method": "ewald", "cutoff_A": c.cutoff, "long_range": "LJ-PME"},
                 "coulomb": {"method": "PME", "accuracy": c.kspace_accuracy, "mesh": "OpenMM's choice"},
                 "mixing": mix["mixing"], "special_lj": list(mix["special_lj"]), "special_coul": list(mix["special_coul"]),
                 "constraints": "rigid water; X-H bonds",
                 "engine": {"name": "openmm", "platform": c.openmm_platform, "precision": c.openmm_precision,
                            "thermostat": f"Langevin, friction {c.friction:g}/ps", "vdw": "LJ-PME",
                            "sigma": "test area, molecules moved as wholes", "sigma_precision": c.sigma_precision,
                            "ta_every": int(c.ta_every)}},
        checks=[{"check": "neutral", "ok": abs(sum(x.count * x.tm.net_charge for x in comps)) < 1e-6},
                {"check": "lateral box > 2 x cutoff + 1 Å", "ok": float(c.lateral) > 2 * float(c.cutoff) + 1}])
    notes = [f"{meta['water']['label']} water, rigid"]
    if film is not None:
        notes.append(f"{film.count // 2} {film.tm.name} on each surface: {meta['area_per_molecule_A2']:.1f} Å² each")
    if oil is not None:
        notes.append(f"{oil.count} {oil.tm.name} beyond both surfaces instead of a vacuum")
    return sim.Run(KIND, name=name, system=system, parameterization=par, protocol=protocol_for(c, float(meta["choices"]["oil_thickness"]) if oil else 0.0), engine="openmm",
                   notes=notes)


# ------------------------------------------------------------------------------------------------ the folder
@dataclass
class WaterSlabSetup:
    out_dir: Path
    config: L.LiquidSlabConfig
    choices: WaterSlabConfig
    components: list[Component]
    box: tuple[float, float, float]
    area: float | None                       # Å² per film molecule
    notes: list[str]
    findings: list
    files: list[Path]

    @property
    def n_atoms(self) -> int:
        return sum(c.count * c.tm.n_atoms for c in self.components)

    @property
    def n_molecules(self) -> int:
        return sum(c.count for c in self.components)


def type_film(smiles: str, name: str = "", ff: str | None = None, **kw) -> TypedMolecule:
    """The film's molecule, neutral or an anion. Without ``ff``: OPLS-AA/PF, as the ions and the heads need it."""
    tm = type_molecule(smiles, name, ff or "oplsaa-pf", ions=True, **kw)
    if tm.formal_charge > 0:
        raise ForceFieldError("a cation would need an anion as its counter-ion, which is not set up here")
    return tm


def type_oil(smiles: str, name: str = "", ff: str | None = None, *, density: float | None = None, **kw) -> Oil:
    """The other liquid, typed as ``type_film`` types a film; without a ``density``, an estimate (the run finds its own). A liquid
    with O-H or N-H groups is refused: it mixes with water or takes much of it up."""
    from .forcefield import estimate_density, prepare_molecule

    mol = kw.pop("mol", None) or prepare_molecule(smiles, seed=42)
    rho, how = (float(density), "given") if density else estimate_density(mol)
    tm = type_molecule(smiles, name, ff or "oplsaa-pf", mol=mol, **kw)
    polar = {tm.elements[a] for i, j, _t in tm.bonds for a, b in ((i, j), (j, i)) if tm.elements[b] == "H"} & {"O", "N"}
    if polar:
        raise ForceFieldError(f"{tm.name} has {' and '.join(sorted(polar))}-H groups: such a liquid mixes with water or takes much of "
                              "it up, and two flat layers do not describe that")
    return Oil(tm, float(rho), how)


def oil_count(tm: TypedMolecule, cfg: WaterSlabConfig, density: float) -> int:
    mass = sum(tm.lj_types[t].mass for t in tm.atom_types)
    return max(1, round(density * 0.602214076 * float(cfg.lateral) ** 2 * float(cfg.oil_thickness) / mass))


def components(film: TypedMolecule | None, cfg: WaterSlabConfig) -> list[Component]:
    out = []
    n = cfg.count()
    if film is not None and n:
        out.append(Component("film", film, 2 * n))
        q = -int(film.formal_charge)
        if q:
            out.append(Component("ion", W.cation(cfg.cation), 2 * n * q))
    out.append(Component("water", W.model(cfg.water).typed(), 0))
    return out


def _readme(s: WaterSlabSetup, meta: Mapping) -> str:
    c, ch = s.config, s.choices
    film, oil = (next((x for x in s.components if x.role == r), None) for r in ("film", "oil"))
    m = W.model(ch.water)
    out = [f"QuantaBench {__version__}: {meta['name']}", "=" * 60, "", "WHAT THIS SIMULATES",
           f"  A {c.slab_thickness:g} A layer of {m.label} water in a {s.box[0]:g} x {s.box[1]:g} x {s.box[2]:.1f} A box, with "
           + (f"{oil.tm.name} instead of a vacuum: two interfaces." if oil else "vacuum on both sides.")]
    if film is not None:
        out += [f"  {film.count // 2} {film.tm.name} ({film.tm.smiles}) on each surface: {s.area:.1f} A2 per molecule."]
    out += [f"  {x.count} {x.tm.name}" + (f" ({x.tm.smiles})" if x.role != "water" else "") for x in s.components]
    how = f"{c.pressure_atm:g} atm along z at a constant area," if oil else "NVT"
    out += [f"  {how} at {c.temperature:g} K, {c.timestep:g} fs: {c.settle_ns:g} ns to settle, {c.production_ns:g} ns of production.",
            "  Full long-range dispersion (LJ-PME) and particle-mesh Ewald.", "",
            "WHAT IT GIVES (quantabench-cli md water-slab-properties .)"]
    if oil:
        out += ["  The interfacial tension between water and " + oil.tm.name + " (test area, molecules moved as wholes), the",
                "  density of each liquid away from the interface, and the profiles across it."]
    else:
        out += ["  The surface tension (test area, molecules moved as wholes); beside a clean slab of the same water, the surface",
                "  pressure. Profiles of water, heads, tails and ions; how many molecules left the surface; how upright they stand."]
    out += ["", "WHAT IT LEAVES OUT"]
    if film is not None or oil is None:
        out.append("  The number of molecules on the surface is set, not found from a concentration in the water.")
    out += [f"  The water model's own surface tension is {m.surface}.", "", "FORCE FIELDS"]
    for x in s.components:
        out += [f"  {x.tm.name}: {x.tm.label}", *(f"    {t}" for t in choice_lines(x.tm))]
    mix = meta["molecule"]
    out += [f"  Mixing: {mix['mixing']} for every pair, the water's oxygen included.",
            "  Every coefficient: ff.params; its source: liquid_setup.json.", "  References:"]
    out += [f"    - {r}" for r in dict.fromkeys(r for x in s.components for r in x.tm.references)]
    if s.notes:
        out += ["  Notes:", *(f"    - {n}" for n in s.notes)]
    out += ["", "HOW TO RUN", f"  quantabench-cli md run {s.out_dir.name}        (pause: md pause, continue: md resume)"]
    return "\n".join(out) + "\n"


@dataclass
class Plan:
    """Everything of a folder before it is written."""

    config: L.LiquidSlabConfig
    components: list[Component]
    positions: np.ndarray
    box: np.ndarray
    area: float | None
    notes: list[str]
    meta: dict
    run: sim.Run


@dataclass
class Oil:
    """The other liquid: its molecule, the density (g/cm³) its layer is filled at, and where that is from."""

    tm: TypedMolecule
    density: float
    source: str = "given"


def plan(film: TypedMolecule | None, ch: WaterSlabConfig, oil: Oil | None = None) -> Plan:
    """The start built and the records made: ``film`` on both surfaces of the water, or clean water (None); ``oil``: another
    liquid beyond them instead of a vacuum."""
    ch.check()
    if film is not None and not ch.count():
        raise ValueError("how many molecules? --per-side N, or --area Å² per molecule")
    if film is None and (ch.per_side or ch.area):
        raise ValueError("molecules per side, but no molecule: --smiles")
    m = W.model(ch.water)
    comps = components(film, ch)
    if film is not None:
        film.check()
    if oil is not None:
        oil.tm.check()
        if not float(oil.density) > 0:
            raise ValueError("the other liquid's density must be more than 0")
        if 1000.0 * float(ch.settle_ns) <= warmup_ps(ch.oil_thickness):
            raise ValueError(f"the settling time has to be longer than the warm-up of {warmup_ps(ch.oil_thickness):g} ps")
        if film is not None:
            rules = [(t.mixing, tuple(t.special_lj), tuple(t.special_coul)) for t in (film, oil.tm)]
            if rules[0] != rules[1]:
                raise ForceFieldError(f"{film.name} ({film.label}) and {oil.tm.name} ({oil.tm.label}) follow different mixing or 1-4 "
                                      "rules: one force field for both")
        comps.append(Component("oil", oil.tm, oil_count(oil.tm, ch, float(oil.density))))
    pos, box = build(comps, m, ch)
    cfg = slab_config(ch, oil is not None)
    n = ch.count() if film is not None else 0
    area = ch.lateral**2 / n if n else None
    notes = list(film.notes) if film is not None else []
    if area is not None and area < CHAIN_AREA:
        notes.append(f"{area:.1f} Å² per molecule is less than an upright fluorocarbon chain covers (about {CHAIN_AREA:g} Å²): "
                     "the film will buckle or push molecules out")
    main = (film if film is not None else oil.tm if oil is not None else comps[-1].tm).to_dict()
    if film is None and oil is None:
        main["mixing"] = "arithmetic"                      # one Lennard-Jones type: the rule changes nothing, and runs faster
    name = f"{film.name} on {m.label} water" if film is not None else f"{m.label} water"
    if oil is not None:
        name = f"{film.name} between {m.label} water and {oil.tm.name}" if film is not None else f"{m.label} water and {oil.tm.name}"
        notes += [n for n in oil.tm.notes if n not in notes]
    meta = {"generator": f"QuantaBench {__version__}", "created": datetime.now().isoformat(timespec="seconds"), "kind": KIND,
            "name": name, "n_molecules": sum(c.count for c in comps), "n_atoms": len(pos), "box_target_A": [float(x) for x in box],
            "box_packed_A": [float(x) for x in box], "config": asdict(cfg), "choices": asdict(ch),
            "water": {"key": m.key, "label": m.label, "sites": m.sites, "surface_tension": m.surface},
            "oil": None if oil is None else {"name": oil.tm.name, "smiles": oil.tm.smiles, "count": comps[-1].count,
                                             "density_g_cm3": float(oil.density), "density_source": oil.source},
            "per_side": n, "area_per_molecule_A2": area, "components": [c.record() for c in comps],
            "rigid": rigid_record(comps, m), "long_range": dict(cfg.long_range), "molecule": main, "notes": notes,
            "packing": "grid"}
    return Plan(cfg, comps, pos, box, area, notes, meta, run_record(comps, cfg, meta))


def write_water_slab(film: TypedMolecule | None, out_dir: str | Path, config: WaterSlabConfig | None = None, *,
                     oil: Oil | None = None, force: bool = False) -> WaterSlabSetup:
    """Write a runnable folder: ``film`` on both surfaces of the water, or clean water (None), and ``oil`` beyond them or a
    vacuum. The pre-flight checks run before anything is written."""
    from . import preflight as PF

    ch = config or WaterSlabConfig()
    p = plan(film, ch, oil)
    findings = PF.check(p.run.system, p.run.parameterization, p.run.protocol, molecules=[c.tm for c in p.components],
                        config=asdict(p.config), setup=p.meta, engine="openmm", folder=out_dir, template=KIND)
    PF.refuse(findings, force)
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    s = WaterSlabSetup(out, p.config, ch, p.components, tuple(float(x) for x in p.box), p.area, p.notes, findings, [])
    p.meta["counts"] = write_data(out / START_DATA, p.components, p.positions, p.box, p.meta["name"])
    write_params(out / "ff.params", p.components)
    (out / "README.txt").write_text(_readme(s, p.meta), encoding="utf-8")
    (out / "liquid_setup.json").write_text(json.dumps(p.meta, indent=1) + "\n", encoding="utf-8")
    PF.store(p.run, findings).save(out)
    s.files = [out / f for f in (START_DATA, "ff.params", "README.txt", "liquid_setup.json", sim.RUN_FILE)]
    return s
