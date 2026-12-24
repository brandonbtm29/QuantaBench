"""How a simulated liquid and its surface are built (MD-STRUCT-1), from the frames a liquid slab saved; no new MD.

    r = analyze(folder)              # dict: neighbours, torsions, sizes, the surface; with the curves under "curves"
    write_report(folder, r)          # liquid_structure.md, .json and one CSV per kind of curve

* **Neighbours** in the middle of the slab: how many other molecules each one touches (two atoms closer than their van der Waals radii
  plus ``TOUCH``); radial distribution functions g(r) between the molecules' centres and between their atoms by element, other
  molecules only, with the first shell's distance and how many neighbours it holds.
* **Shape**: every backbone torsion's distribution and its share of gauche (|φ| < 120°), the end-to-end distance, the radius of gyration,
  the share of molecules with all torsions trans.
* **The surface**: how wide it is (from 90 to 10 % of the liquid's density), which groups the vapour sees, against a cut through the middle
  of the liquid, how the molecules lie there, and whether they are more bent than inside.

What the vapour sees is found as a probe falling straight down would: on a fine grid over the surface, the group of the first atom
met (van der Waals spheres). The same is done on a plane through the middle, where no group is preferred; the ratio is the
enrichment. The errors are standard errors from blocks of frames.

Only liquids of one kind of molecule. The slab lies across z with a vacuum on both sides.
"""

from __future__ import annotations

import csv
import json
import math
from collections.abc import Mapping, Sequence
from pathlib import Path

import numpy as np

from . import isotropy, sim
from .forcefield import TypedMolecule

JSON_NAME, REPORT_NAME = "liquid_structure.json", "liquid_structure.md"
R_MAX, DR = 15.0, 0.1                       # Å, of g(r)
SKIN = 10.0                                 # Å under the dividing surface that is not the interior
LAYER = 5.0                                 # Å around the dividing surface in which a molecule's centre makes it a surface molecule
GRID = 1.0                                  # Å, of the probe's grid
BIN_Z = 0.5
TOUCH = 0.6                                 # Å more than two van der Waals radii at which two atoms still touch
BLOCKS = 5
MAX_FRAMES = 200
AMU_A3 = 1.66053906660


class StructureError(ValueError):
    """The folder has nothing to analyze."""


# ------------------------------------------------------------------------------------------------ the molecule
def _rd(tm: TypedMolecule):
    """The molecule as RDKit draws it, its atoms in the force field's order; None when the two orders differ."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles(tm.smiles)
    if mol is None:
        return None
    mol = Chem.AddHs(mol)
    if [a.GetSymbol() for a in mol.GetAtoms()] != list(tm.elements):
        return None
    drawn = {frozenset((b.GetBeginAtomIdx(), b.GetEndAtomIdx())) for b in mol.GetBonds()}
    return mol if drawn == {frozenset(b[:2]) for b in tm.bonds} else None


def groups(tm: TypedMolecule) -> list[str]:
    """What each atom belongs to: "CF3", "CF2", "CH3", ... for a carbon with its H and halogens, else its element."""
    nb: dict[int, list[int]] = {i: [] for i in range(len(tm.elements))}
    for i, j, *_x in tm.bonds:
        nb[i].append(j)
        nb[j].append(i)
    small = ("H", "F", "Cl", "Br", "I")
    names = list(tm.elements)
    for i, e in enumerate(tm.elements):
        if e == "C":
            have = [tm.elements[k] for k in nb[i]]
            names[i] = "C" + "".join(s + (str(have.count(s)) if have.count(s) > 1 else "") for s in small if s in have)
        elif e in ("O", "N", "S") and "H" in (have := [tm.elements[k] for k in nb[i]]):
            names[i] = e + "H" + (str(have.count("H")) if have.count("H") > 1 else "")
    return [names[nb[i][0]] if e in small and len(nb[i]) == 1 else names[i] for i, e in enumerate(tm.elements)]


def torsions(tm: TypedMolecule) -> list[tuple[str, list[tuple[int, int, int, int]]]]:
    """The backbone torsions as (label, atoms of every one alike by symmetry). A torsion is about an acyclic single bond with a heavy
    atom on both sides that says which way the chain goes: carbon and oxygen before a lone halogen; the end of a CF3 says nothing."""
    from rdkit import Chem

    mol = _rd(tm)
    if mol is None:
        return []
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    dist = Chem.GetDistanceMatrix(mol)

    def beyond(at, other):
        heavy = [n.GetIdx() for n in at.GetNeighbors() if n.GetIdx() != other and n.GetAtomicNum() > 1]
        chain = [k for k in heavy if mol.GetAtomWithIdx(k).GetAtomicNum() not in (9, 17, 35, 53)]
        if chain:
            return max(chain, key=lambda k: (dist[other][[i for i in range(len(ranks)) if dist[other][i] > dist[k][i]]].max(), -k))
        return heavy[0] if len(heavy) == 1 else None

    out: dict[tuple, list] = {}
    for b in mol.GetBonds():
        if b.IsInRing() or b.GetBondType() != Chem.BondType.SINGLE:
            continue
        i, j = b.GetBeginAtom(), b.GetEndAtom()
        if 1 in (i.GetAtomicNum(), j.GetAtomicNum()):
            continue
        a, d = beyond(i, j.GetIdx()), beyond(j, i.GetIdx())
        if a is None or d is None:
            continue
        t = (a, i.GetIdx(), j.GetIdx(), d)
        key = min(tuple(ranks[k] for k in t), tuple(ranks[k] for k in reversed(t)))
        out.setdefault(key, []).append(t)
    return [("-".join(f"{mol.GetAtomWithIdx(k).GetSymbol()}{k + 1}" for k in ts[0]), ts) for ts in out.values()]


def dihedral(x: np.ndarray, atoms: Sequence[int]) -> np.ndarray:
    """φ in degrees of the four atoms in every molecule of ``x`` (molecules, atoms, 3)."""
    p = x[:, list(atoms)]
    b1, b2, b3 = p[:, 1] - p[:, 0], p[:, 2] - p[:, 1], p[:, 3] - p[:, 2]
    n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
    y = np.linalg.norm(b2, axis=1) * np.einsum("mi,mi->m", b1, n2)
    return np.degrees(np.arctan2(y, np.einsum("mi,mi->m", n1, n2)))


def _ends(tm: TypedMolecule) -> tuple[int, int] | None:
    """The two heavy atoms furthest apart along the bonds."""
    from rdkit import Chem

    mol = _rd(tm)
    heavy = [i for i, e in enumerate(tm.elements) if e not in ("H", "F")]
    if mol is None or len(heavy) < 3:
        return None
    d = Chem.GetDistanceMatrix(mol)[np.ix_(heavy, heavy)]
    i, j = np.unravel_index(int(np.argmax(d)), d.shape)
    return heavy[i], heavy[j]


def element_pairs(elements: Sequence[str]) -> list[tuple[str, str]]:
    """The pairs worth a g(r): heavy elements with each other, and H with F, O and N."""
    heavy = sorted({e for e in elements if e != "H"}, key=lambda e: ("CFONS".find(e) % 99, e))
    out = [(a, b) for i, a in enumerate(heavy) for b in heavy[i:]]
    return out + ([("H", e) for e in heavy if e in ("F", "O", "N")] if "H" in elements else [])


# ------------------------------------------------------------------------------------------------ per frame
def _counts(ref: np.ndarray, all_: np.ndarray, box: np.ndarray, edges: np.ndarray) -> np.ndarray:
    """How many atoms of ``all_`` lie in each shell around the atoms of ``ref``, periodic in x and y; an atom does not count itself (its
    distance is 0, which no shell holds)."""
    from scipy.spatial import cKDTree

    size = np.array([box[0], box[1], 0.0])

    def wrap(p):
        q = p.copy()
        q[:, :2] %= size[:2]
        q[:, :2][q[:, :2] >= size[:2]] = 0.0
        return q

    a, b = cKDTree(wrap(ref), boxsize=size), cKDTree(wrap(all_), boxsize=size)
    return np.diff(a.count_neighbors(b, edges)).astype(float)


def _touching(x: np.ndarray, radii: np.ndarray, box: np.ndarray, mine: np.ndarray) -> float:
    """How many other molecules a molecule of ``mine`` touches, on average (``x``: molecules, atoms, 3)."""
    from scipy.spatial import cKDTree

    n_mol, na = x.shape[:2]
    p = x.reshape(-1, 3).copy()
    p[:, :2] %= box[:2]
    p[:, :2][p[:, :2] >= box[:2]] = 0.0
    tree = cKDTree(p, boxsize=np.array([box[0], box[1], 0.0]))
    pairs = tree.query_pairs(2 * float(radii.max()) + TOUCH, output_type="ndarray")
    a, b = pairs[:, 0] // na, pairs[:, 1] // na
    other = a != b
    pairs, a, b = pairs[other], a[other], b[other]
    d = p[pairs[:, 0]] - p[pairs[:, 1]]
    d[:, :2] -= box[:2] * np.round(d[:, :2] / box[:2])
    near = np.einsum("ij,ij->i", d, d) < (radii[pairs[:, 0] % na] + radii[pairs[:, 1] % na] + TOUCH) ** 2
    met = np.unique(a[near] * n_mol + b[near])
    count = np.bincount(np.r_[met // n_mol, met % n_mol], minlength=n_mol)
    return float(count[mine].mean())


def _seen(x: np.ndarray, z: np.ndarray, radii: np.ndarray, kind: np.ndarray, box: np.ndarray, n_kinds: int) -> np.ndarray:
    """The share of the area each kind of group covers for a probe that falls along −z: ``x`` lateral positions, ``z`` heights."""
    nx, ny = max(4, round(box[0] / GRID)), max(4, round(box[1] / GRID))
    hx, hy = box[0] / nx, box[1] / ny
    top, who = np.full((nx, ny), -np.inf), np.full((nx, ny), -1)
    reach = int(math.ceil(radii.max() / min(hx, hy)))
    di, dj = np.meshgrid(np.arange(-reach, reach + 1), np.arange(-reach, reach + 1), indexing="ij")
    order = np.argsort(z)                                                     # high ones last, so they overwrite
    ci, cj = np.floor(x[:, 0] / hx).astype(int), np.floor(x[:, 1] / hy).astype(int)
    for k in order:
        gi, gj = ci[k] + di, cj[k] + dj
        d2 = (radii[k] ** 2 - ((gi + 0.5) * hx - x[k, 0]) ** 2 - ((gj + 0.5) * hy - x[k, 1]) ** 2)
        ok = d2 > 0
        ii, jj, h = gi[ok] % nx, gj[ok] % ny, z[k] + np.sqrt(d2[ok])
        better = h > top[ii, jj]
        top[ii[better], jj[better]] = h[better]
        who[ii[better], jj[better]] = kind[k]
    seen = np.bincount(who[who >= 0], minlength=n_kinds).astype(float)
    return seen / max(1.0, seen.sum())


# ------------------------------------------------------------------------------------------------ the analysis
def analyze(folder: str | Path, *, max_frames: int = MAX_FRAMES, r_max: float = R_MAX, progress=None, should_stop=None) -> dict:
    """See the module's docstring. ``max_frames``: spread evenly over the production."""
    folder = Path(folder).expanduser()
    meta = sim.read_json(folder / "liquid_setup.json")
    if not meta or not meta.get("molecule"):
        raise StructureError(f"{folder}: not a liquid slab folder")
    tm = TypedMolecule.from_dict(meta["molecule"])
    n_mol, na = int(meta["n_molecules"]), len(tm.elements)
    cfg = meta.get("config") or {}
    dt = float(cfg.get("timestep") or 1.0)
    first = round(1e6 * float(cfg.get("settle_ns") or 0.0) / dt)
    frames, steps = _frames(folder, first, max_frames)
    if not frames:
        raise StructureError(f"{folder}: no frames of the production (slab.dcd); it has not begun, or its frames were deleted")
    masses = np.array([tm.lj_types[t].mass for t in tm.atom_types])
    from rdkit import Chem

    table = Chem.GetPeriodicTable()
    vdw = np.array([table.GetRvdw(e) for e in tm.elements])
    names = groups(tm)
    kinds = list(dict.fromkeys(names))
    kind = np.array([kinds.index(g) for g in names])
    tors = torsions(tm)
    ends = _ends(tm)
    pairs = element_pairs(tm.elements)
    index = {e: np.flatnonzero(np.array(tm.elements) == e) for e in set(tm.elements)}
    edges = np.arange(0.0, r_max + DR / 2, DR)
    phi_edges = np.arange(0.0, 180.0 + 1e-9, 5.0)
    keys = ["centre", *("-".join(p) for p in pairs)]
    acc = {k: np.zeros((len(frames), len(edges) - 1)) for k in keys}          # counts per reference atom and per unit density
    per: dict[str, list] = {k: [] for k in ("gauche", "gauche_surface", "trans", "rg", "ends", "p2_in", "p2_surface", "rho", "half", "touching")}
    phis = [np.zeros(len(phi_edges) - 1) for _t in tors]
    seen_top, seen_cut = [], []
    prof: list[tuple[np.ndarray, np.ndarray]] = []
    for f, (_step, x, box) in enumerate(frames):
        if should_stop is not None and should_stop():
            raise StructureError("stopped")
        if progress is not None:
            progress(f, len(frames))
        x = np.asarray(x, float).reshape(n_mol, na, 3)
        com = np.einsum("a,mai->mi", masses, x) / masses.sum()
        z0 = isotropy._centre_z(com[:, 2], float(box[2]))
        x, com = x.copy(), com.copy()
        shift = (com[:, 2] - z0 + box[2] / 2) % box[2] - box[2] / 2 - com[:, 2]
        x[:, :, 2] += shift[:, None]
        com[:, 2] += shift
        area = float(box[0] * box[1])
        # the dividing surface: the liquid's density inside, and the slab as thick as its mass at that density
        half = 0.5 * float(np.ptp(np.quantile(com[:, 2], (0.02, 0.98))))
        for _i in range(3):
            core = max(3.0, half - SKIN)
            rho = float((np.abs(com[:, 2]) < core).sum()) / (2 * core * area)
            half = n_mol / (2 * rho * area)
        per["rho"].append(rho * masses.sum() * AMU_A3)
        per["half"].append(half)
        zmass = np.histogram(np.abs(x[:, :, 2]).ravel() - half, np.arange(-half, 20.0, BIN_Z) - (-half % BIN_Z),
                             weights=np.tile(masses, n_mol))
        prof.append((zmass[1], zmass[0] * AMU_A3 / (2 * area * BIN_Z)))
        # neighbours of what lies well inside
        inner = max(2.0, half - SKIN - r_max)
        ref = np.abs(com[:, 2]) < inner
        if ref.sum() >= 3 and half - SKIN > 3.0:
            acc["centre"][f] = _counts(com[ref], com, box, edges) / (ref.sum() * rho)
            flat = {e: x[:, idx].reshape(-1, 3) for e, idx in index.items()}
            for a, b in pairs:
                mine = np.abs(flat[a][:, 2]) < inner
                got = _counts(flat[a][mine], flat[b], box, edges)
                own = np.linalg.norm(x[:, index[a]][:, :, None] - x[:, index[b]][:, None], axis=-1)[
                    np.abs(x[:, index[a], 2]) < inner]                        # (reference atoms, atoms of b in its own molecule)
                got -= np.histogram(own[own > 0.0], edges)[0]
                acc[f"{a}-{b}"][f] = got / (mine.sum() * rho * len(index[b]))
            per["touching"].append(_touching(x, vdw, box, ref))
        # shape
        outer = np.abs(np.abs(com[:, 2]) - half) < LAYER
        inside = np.abs(com[:, 2]) < half - SKIN
        if tors:
            phi = np.array([[np.abs(dihedral(x, t)) for t in ts] for _l, ts in tors], dtype=object)
            bent = []
            for k in range(len(tors)):
                for p in phi[k]:
                    phis[k] += np.histogram(p[inside].astype(float), phi_edges)[0]
                    bent.append(np.asarray(p, float) < 120.0)
            bent = np.array(bent)
            per["gauche"].append(bent[:, inside].mean())
            per["gauche_surface"].append(bent[:, outer].mean() if outer.any() else np.nan)
            per["trans"].append((~bent[:, inside]).all(0).mean())
        d = x - com[:, None]
        per["rg"].append(float(np.sqrt((np.einsum("a,mai,mai->m", masses, d, d) / masses.sum())[inside]).mean()))
        if ends:
            v = x[:, ends[1]] - x[:, ends[0]]
            length = np.linalg.norm(v, axis=1)
            per["ends"].append(float(length[inside].mean()))
            p2 = 1.5 * (v[:, 2] / length) ** 2 - 0.5
            per["p2_in"].append(float(p2[inside].mean()))
            per["p2_surface"].append(float(p2[outer].mean()) if outer.any() else np.nan)
        # what the vapour sees, and a cut through the middle as the reference
        flat_x, flat_z = x.reshape(-1, 3)[:, :2] % box[:2], x[:, :, 2].ravel()
        rad, kin = np.tile(vdw, n_mol), np.tile(kind, n_mol)
        for sign in (1.0, -1.0):
            z = sign * flat_z
            near = z > half - 12.0
            seen_top.append(_seen(flat_x[near], z[near], rad[near], kin[near], box, len(kinds)))
            cut = (z < 0.0) & (z > -12.0)
            seen_cut.append(_seen(flat_x[cut], z[cut], rad[cut], kin[cut], box, len(kinds)))
    if progress is not None:
        progress(len(frames), len(frames))
    return _collect(folder, tm, meta, steps, dt, acc, edges, per, tors, phis, phi_edges, seen_top, seen_cut, kinds, prof, names)


def _frames(folder: Path, first: int, most: int):
    """At most ``most`` frames of the production, evenly spread."""
    from . import dcd

    path = folder / "slab.dcd"
    if path.is_file():
        steps = [s for s in dcd.frame_steps(path) if s >= first]
        if not steps:
            return [], []
        skip = len(dcd.frame_steps(path)) - len(steps)
        stride = max(1, math.ceil(len(steps) / most))
        return list(dcd.read_frames(path, start=skip, stride=stride)), steps[::stride]
    got = isotropy.slab_frames(folder, after=first - 1)
    if got is None:
        return [], []
    every = list(got[1])
    every = every[::max(1, math.ceil(len(every) / most))]
    return every, [f[0] for f in every]


def _mean(values: Sequence[float]) -> tuple[float, float]:
    """(mean, its standard error from ``BLOCKS`` blocks of frames)."""
    v = np.asarray(values, float)
    v = v[np.isfinite(v)]
    if not len(v):
        return math.nan, math.nan
    b = np.array([x.mean() for x in np.array_split(v, min(BLOCKS, len(v)))])
    return float(v.mean()), float(b.std(ddof=1) / math.sqrt(len(b))) if len(b) > 1 else math.nan


def first_shell(r: np.ndarray, g: np.ndarray, density: float) -> dict | None:
    """The first peak of g(r), the minimum after it, and the neighbours up to there (``density`` in 1/Å³)."""
    s = np.convolve(np.pad(g, 3, mode="edge"), np.ones(7) / 7, "valid")
    up = np.flatnonzero(s > 0.5)
    if not len(up) or s.max() < 1.02:
        return None
    k = int(up[0])
    while k + 1 < len(s) and s[k + 1] >= s[k]:
        k += 1
    # a shoulder is no peak: look for the highest point before the curve first falls under 1 again
    below = np.flatnonzero(s[k:] < 1.0)
    end = k + int(below[0]) if len(below) else len(s) - 1
    peak = up[0] + int(np.argmax(s[up[0]:end + 1])) if end > up[0] else k
    low = end
    while low + 1 < len(s) and s[low + 1] <= s[low]:
        low += 1
    n = float((4 * math.pi * r[:low + 1] ** 2 * g[:low + 1] * (r[1] - r[0])).sum() * density)
    return {"peak_A": float(r[peak]), "height": float(s[peak]), "minimum_A": float(r[low]), "neighbours": n}


def _collect(folder, tm, meta, steps, dt, acc, edges, per, tors, phis, phi_edges, seen_top, seen_cut, kinds, prof, names) -> dict:
    r = 0.5 * (edges[1:] + edges[:-1])
    shell = 4.0 / 3.0 * math.pi * np.diff(edges**3)
    rho_n = float(np.mean(per["rho"])) / (tm.mass * AMU_A3)
    rdf = {k: (v.mean(0) / shell) for k, v in acc.items()}
    out = {"folder": str(folder), "name": tm.name, "smiles": tm.smiles, "temperature_K": (meta.get("config") or {}).get("temperature"),
           "frames": len(steps), "from_ns": steps[0] * dt / 1e6, "to_ns": steps[-1] * dt / 1e6, "molecules": int(meta["n_molecules"])}
    mean = {k: _mean(v) for k, v in per.items()}
    out["density_g_cm3"] = mean["rho"]
    out["neighbours"] = {k: first_shell(r, g, rho_n * (1 if k == "centre" else tm.elements.count(k.split("-")[1]))) for k, g in rdf.items()}
    out["touching"] = mean["touching"] if per["touching"] else None
    out["shape"] = {"gauche": mean["gauche"] if tors else None, "all_trans": mean["trans"] if tors else None, "radius_of_gyration_A": mean["rg"],
                    "end_to_end_A": mean["ends"] if per["ends"] else None}
    out["torsions"] = []
    mid = 0.5 * (phi_edges[1:] + phi_edges[:-1])
    for (label, ts), h in zip(tors, phis, strict=True):
        share = h / max(1.0, h.sum())
        far = mid >= 120.0
        out["torsions"].append({"torsion": label, "alike": len(ts), "gauche": float(share[~far].sum()),
                                "trans_at_deg": float(mid[far][np.argmax(share[far])]), "gauche_at_deg": float(mid[~far][np.argmax(share[~far])])
                                if share[~far].sum() > 0.005 else None})
    # the profile, folded about the middle and laid on the dividing surface
    grid = np.arange(-20.0, 10.0 + 1e-9, BIN_Z)
    rows = [np.interp(grid, 0.5 * (e[1:] + e[:-1]), d) for e, d in prof]
    dens = np.mean(rows, axis=0)
    inside = float(np.mean(per["rho"]))
    width = _crossing(grid, dens, 0.1 * inside) - _crossing(grid, dens, 0.9 * inside)
    top, cut = np.array(seen_top), np.array(seen_cut)
    who = []
    for k, g in enumerate(kinds):
        a, ea = _mean(top[:, k])
        b, _eb = _mean(cut[:, k])
        who.append({"group": g, "share": a, "error": ea, "in_a_cut": b, "enrichment": a / b if b > 1e-6 else None,
                    "atoms_share": names.count(g) / len(names)})
    out["surface"] = {"width_10_90_A": float(width), "groups": sorted(who, key=lambda w: -w["share"]), "p2": mean["p2_surface"] if per["ends"] else None,
                      "p2_inside": mean["p2_in"] if per["ends"] else None, "gauche": mean["gauche_surface"] if tors else None,
                      "half_thickness_A": mean["half"][0]}
    out["curves"] = {"r_A": r.tolist(), "g": {k: v.tolist() for k, v in rdf.items()}, "phi_deg": mid.tolist(),
                     "torsions": {label: (h / max(1.0, h.sum()) / 5.0).tolist() for (label, _t), h in zip(tors, phis, strict=True)},
                     "depth_A": grid.tolist(), "density_g_cm3": dens.tolist()}
    return out


def _crossing(z: np.ndarray, d: np.ndarray, level: float) -> float:
    """Where the falling profile crosses the level, from outside in."""
    for k in range(len(z) - 1, 0, -1):
        if d[k - 1] >= level > d[k]:
            return float(z[k] - (level - d[k]) / (d[k - 1] - d[k]) * (z[k] - z[k - 1]))
    return math.nan


# ------------------------------------------------------------------------------------------------ the report
def _pm(pair, digits: int) -> str:
    if pair is None or not math.isfinite(pair[0]):
        return "n/a"
    return f"{pair[0]:.{digits}f}" + (f" ± {pair[1]:.{digits}f}" if math.isfinite(pair[1]) else "")


def format_report(r: Mapping) -> str:
    s, f = r["shape"], r["surface"]
    out = [f"# Structure of {r['name']} at {r['temperature_K']:g} K", "",
           f"From {r['frames']} frames between {r['from_ns']:.1f} and {r['to_ns']:.1f} ns, {r['molecules']} molecules; density inside "
           f"{_pm(r['density_g_cm3'], 4)} g/cm³. Errors are standard errors from blocks of frames.", "", "## Neighbours inside the liquid", "",
           *([f"Each molecule touches {_pm(r['touching'], 2)} others.", ""] if r["touching"] else []),
           "| Between | First peak (Å) | g there | First minimum (Å) | Neighbours up to it |", "|---|---|---|---|---|"]
    for k, n in r["neighbours"].items():
        name = "molecules (centres)" if k == "centre" else k.replace("-", "...")
        out.append(f"| {name} | " + ("no peak over 1 | | | |" if n is None else
                                     f"{n['peak_A']:.1f} | {n['height']:.2f} | {n['minimum_A']:.1f} | {n['neighbours']:.1f} |"))
    out += ["", "Other molecules only. Atoms by element; neighbours are atoms of the second element around one of the first.", "", "## Shape of the molecules",
            "", f"- Radius of gyration {_pm(s['radius_of_gyration_A'], 2)} Å"
            + (f", end to end {_pm(s['end_to_end_A'], 2)} Å" if s["end_to_end_A"] else "") + "."]
    if s["gauche"]:
        out += [f"- {100 * s['gauche'][0]:.1f} ± {100 * s['gauche'][1]:.1f} % of the backbone torsions are gauche; {100 * s['all_trans'][0]:.0f} % of the "
                "molecules have none.", "", "| Torsion | Alike | Gauche (%) | Trans at (°) | Gauche at (°) |", "|---|---|---|---|---|"]
        out += [f"| {t['torsion']} | {t['alike']} | {100 * t['gauche']:.1f} | {t['trans_at_deg']:.0f} | "
                + (f"{t['gauche_at_deg']:.0f} |" if t["gauche_at_deg"] is not None else "|") for t in r["torsions"]]
        out += ["", "Numbered as in the SMILES. Trans is |φ| over 120°; a perfluoroalkyl chain's trans lies near 165° (a helix), an alkyl chain's at 180°."]
    out += ["", "## The surface", "", f"- The density falls from 90 to 10 % within {f['width_10_90_A']:.1f} Å (capillary waves of this box included)."]
    if f["p2"]:
        lie = "lie flat" if f["p2"][0] < -0.05 else "stand up" if f["p2"][0] > 0.05 else "point every way"
        out.append(f"- Molecules within {LAYER:g} Å of it {lie}: P2 {_pm(f['p2'], 3)} (inside {_pm(f['p2_inside'], 3)}; 1 = upright, −0.5 = flat).")
    if f["gauche"] and s["gauche"]:
        out.append(f"- Gauche there {100 * f['gauche'][0]:.1f} ± {100 * f['gauche'][1]:.1f} %, inside {100 * s['gauche'][0]:.1f} %.")
    out += ["", "| Group | Of the area the vapour sees (%) | Of a cut through the middle (%) | Ratio |", "|---|---|---|---|"]
    out += [f"| {g['group']} | {100 * g['share']:.1f} ± {100 * g['error']:.1f} | {100 * g['in_a_cut']:.1f} | "
            + (f"{g['enrichment']:.2f} |" if g["enrichment"] is not None else "|") for g in f["groups"]]
    return "\n".join(out) + "\n"


def has_frames(folder: str | Path | None) -> bool:
    """Whether the folder is a slab of one liquid with frames to read."""
    if folder is None:
        return False
    from .simulate import folder_kind

    folder = Path(folder)
    return folder_kind(folder) == "liquid-slab" and any((folder / f).is_file() for f in ("slab.dcd", "slab.lammpstrj"))


def saved(folder: str | Path) -> dict | None:
    """The folder's own ``liquid_structure.json``, unless its frames are newer."""
    folder = Path(folder)
    path = folder / JSON_NAME
    r = sim.read_json(path)
    if not r or "curves" not in r or "touching" not in r:
        return None
    frames = folder / "slab.dcd"
    return r if not frames.is_file() or frames.stat().st_mtime <= path.stat().st_mtime else None


def write_report(folder: str | Path, r: Mapping) -> list[Path]:
    folder = Path(folder).expanduser()
    paths = [folder / REPORT_NAME, folder / JSON_NAME]
    paths[0].write_text(format_report(r), encoding="utf-8")
    paths[1].write_text(json.dumps(r, indent=1), encoding="utf-8")
    c = r["curves"]
    for name, x, ys in (("liquid_structure_rdf.csv", ("r_A", c["r_A"]), c["g"]), ("liquid_structure_torsions.csv", ("phi_deg", c["phi_deg"]), c["torsions"]),
                        ("liquid_structure_profile.csv", ("depth_A", c["depth_A"]), {"density_g_cm3": c["density_g_cm3"]})):
        if not ys:
            continue
        paths.append(folder / name)
        with open(paths[-1], "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow([x[0], *ys])
            w.writerows([f"{v:.6g}" for v in line] for line in zip(x[1], *ys.values(), strict=True))
    return paths


def format_table(results: Sequence[Mapping]) -> str:
    """Several liquids, one row each."""
    out = ["| Liquid | T (K) | Density (g/cm³) | Gauche (%) | Molecules touched | Surface width (Å) | Seen most by the vapour |", "|---|---|---|---|---|---|---|"]
    for r in results:
        s, f = r["shape"], r["surface"]
        top = max(f["groups"], key=lambda g: g["enrichment"] or 0.0)
        out.append(f"| {r['name']} | {r['temperature_K']:g} | {r['density_g_cm3'][0]:.4f} | " + (f"{100 * s['gauche'][0]:.1f}" if s["gauche"] else "")
                   + " | " + (f"{r['touching'][0]:.1f}" if r["touching"] else "")
                   + f" | {f['width_10_90_A']:.1f} | {top['group']}, {top['enrichment']:.2f} times a cut |")
    return "\n".join(out) + "\n"
