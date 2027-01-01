"""The energy of saved frames taken apart into the sums a force field's parameters multiply (FF-3; ``md.reweight``).

The energy of a frame is linear or quadratic in the parameters a refit changes:

* Lennard-Jones: Σ over the pairs of atom types (a, b) of A_ab R12_ab − B_ab R6_ab, with A = 4εσ¹², B = 4εσ⁶ of the pair
  and R12, R6 the sums of r⁻¹², r⁻⁶ over its pairs of atoms;
* Coulomb: Σ over the pairs of charge classes (c ≤ d) of q_c q_d P_cd, P the Ewald sum with unit charges;
* torsions: Σ over the classes of torsions of the coefficients times Σ cos(nφ), n = 1 to 6.

``liquid_frame`` and ``gas_frame`` compute these sums once. After that, the energy of the same frames with *any* values of
the parameters is a few products, so ``md.reweight`` can ask what a run would have given with other parameters, and how
fast its properties change with each of them, without running or re-evaluating anything.

The pairs are the force field's own: 1-2 and 1-3 pairs left out, 1-4 pairs scaled. In the liquid, Lennard-Jones pairs count
within the run's cutoff and the rest as the homogeneous tail (an LJ-PME run differs from that by a constant, which drops out
of differences), and the Coulomb energy is an Ewald sum. In the gas every pair inside the molecule counts in full, as in the
run. Bonds and angles are evaluated as well, with the run's own parameters, so that the sum of everything can be compared
with the energy the engine wrote: ``check`` does, and a mismatch stops the analysis instead of giving a wrong gradient.

Only numpy and scipy; frames are independent, so ``compute`` spreads them over processes.
"""

from __future__ import annotations

import json
import math
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from . import dcd, sim
from . import ring_types as RT
from .bulk import GAS_FRAMES, LIQUID_FRAMES
from .forcefield import TypedMolecule

COULOMB = 332.063713                       # kcal/mol Å / e², LAMMPS real units
N_COS = 6
EWALD_ARG = 3.2                            # alpha x rc: erfc(3.2) = 6e-6
FILE = "basis_sums.npz"
FILE_RINGS = "basis_sums_rings.npz"         # the same frames with the atoms of perfluorinated rings kept apart (md.ring_types)
VERSION = 1


class BasisError(ValueError):
    """Frames or a force field that cannot be taken apart."""


# ------------------------------------------------------------------------------------------------ the molecule
def _upper(n: int) -> tuple[np.ndarray, int]:
    """(index[a, b] of the unordered pair, number of pairs)."""
    idx = np.zeros((n, n), dtype=np.int64)
    k = 0
    for a in range(n):
        for b in range(a, n):
            idx[a, b] = idx[b, a] = k
            k += 1
    return idx, k


@dataclass
class Layout:
    """One molecule's atoms, pairs and torsions in the classes the sums are kept by."""

    types: list[str]                       # Lennard-Jones types
    type_of: np.ndarray                    # atom -> its place in ``types``
    classes: list[str]                     # charge classes: atoms of one type and charge, bonded to the same types
    class_of: np.ndarray
    quads: np.ndarray                      # (n, 4) distinct torsions
    quad_class: np.ndarray
    quad_names: list[str]
    lj_weight: np.ndarray                  # (atoms, atoms): 0 for 1-2 and 1-3, the 1-4 factor, 1
    q_weight: np.ndarray

    @property
    def n_atoms(self) -> int:
        return len(self.type_of)


def _bond_distance(n: int, bonds: Sequence) -> np.ndarray:
    """Bonds between two atoms, by the shortest path, 9 for more than 3."""
    d = np.full((n, n), 9, dtype=int)
    np.fill_diagonal(d, 0)
    nb: list[list[int]] = [[] for _ in range(n)]
    for i, j, _t in bonds:
        nb[i].append(j)
        nb[j].append(i)
    for s in range(n):
        front = [s]
        for k in (1, 2, 3):
            nxt = []
            for a in front:
                for b in nb[a]:
                    if d[s, b] == 9:
                        d[s, b] = k
                        nxt.append(b)
            front = nxt
    return d


def layout(tm: TypedMolecule) -> Layout:
    """The classes of ``tm`` as the run had it."""
    types = list(dict.fromkeys(tm.atom_types))
    type_of = np.array([types.index(t) for t in tm.atom_types])
    seen: dict[tuple, int] = {}
    names: list[str] = []
    class_of = []
    near: list[list[str]] = [[] for _ in tm.atom_types]
    for i, j, _t in tm.bonds:
        near[i].append(tm.atom_types[j])
        near[j].append(tm.atom_types[i])
    for t, q, nb in zip(tm.atom_types, tm.charges, near):
        key = (t, round(float(q), 6), tuple(sorted(nb)))                  # a charge moved along a bond keeps these alike
        if key not in seen:
            seen[key] = len(names)
            same = sum(k[0] == t for k in seen) - 1
            names.append(t if same == 0 else f"{t}#{same + 1}")
        class_of.append(seen[key])
    by_quad: dict[tuple, list[str]] = {}
    for *q, name in tm.dihedrals:
        by_quad.setdefault(tuple(q), []).append(name.split(":")[0])
    labels = {q: "|".join(sorted(set(v))) for q, v in by_quad.items()}
    qnames = list(dict.fromkeys(labels.values()))
    quads = np.array(list(by_quad), dtype=np.int64).reshape(-1, 4)
    d = _bond_distance(tm.n_atoms, tm.bonds)
    if any(tm.special_lj[:2]) or any(tm.special_coul[:2]):
        raise BasisError("1-2 or 1-3 pairs that count are not supported")
    lj = np.where(d < 3, 0.0, np.where(d == 3, tm.special_lj[2], 1.0))
    qw = np.where(d < 3, 0.0, np.where(d == 3, tm.special_coul[2], 1.0))
    return Layout(types, type_of, names, np.array(class_of), quads,
                  np.array([qnames.index(labels[tuple(q)]) for q in quads.tolist()], dtype=np.int64), qnames, lj, qw)


# ------------------------------------------------------------------------------------------------ geometry
def torsion_cosines(x: np.ndarray, quads: np.ndarray) -> np.ndarray:
    """cos φ of ``quads`` in ``x`` (..., atoms, 3): (..., torsions); trans is −1 (LAMMPS' and the force field's sign)."""
    a, b, c, d = (x[..., quads[:, k], :] for k in range(4))
    b1, b2, b3 = b - a, c - b, d - c
    n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
    den = np.linalg.norm(n1, axis=-1) * np.linalg.norm(n2, axis=-1)
    return np.clip((n1 * n2).sum(axis=-1) / np.maximum(den, 1e-12), -1.0, 1.0)


def chebyshev(c: np.ndarray, n: int = N_COS) -> np.ndarray:
    """cos(φ), cos(2φ), ... cos(nφ) from cos φ, stacked in front."""
    out = [c, 2.0 * c * c - 1.0]
    while len(out) < n:
        out.append(2.0 * c * out[-1] - out[-2])
    return np.stack(out[:n])


def bonded_energy(x: np.ndarray, tm: TypedMolecule) -> np.ndarray:
    """Bonds, angles and impropers (kcal/mol) per molecule, ``x`` (molecules, atoms, 3): what a refit here leaves alone."""
    e = np.zeros(x.shape[0])
    if tm.bonds:
        i, j = (np.array([b[k] for b in tm.bonds]) for k in (0, 1))
        kr = np.array([tm.bond_types[b[2]].coeffs[:2] for b in tm.bonds])
        r = np.linalg.norm(x[:, i] - x[:, j], axis=-1)
        e += (kr[:, 0] * (r - kr[:, 1]) ** 2).sum(axis=1)
    if tm.angles:
        i, j, k = (np.array([a[n] for a in tm.angles]) for n in range(3))
        kt = np.array([tm.angle_types[a[3]].coeffs[:2] for a in tm.angles])
        u, v = x[:, i] - x[:, j], x[:, k] - x[:, j]
        cos = (u * v).sum(-1) / (np.linalg.norm(u, axis=-1) * np.linalg.norm(v, axis=-1))
        e += (kt[:, 0] * (np.arccos(np.clip(cos, -1, 1)) - np.radians(kt[:, 1])) ** 2).sum(axis=1)
    if tm.impropers:
        if tm.styles.get("improper", "cvff") != "cvff":
            raise BasisError(f"improper style {tm.styles.get('improper')!r} is not supported")
        quads = np.array([t[:4] for t in tm.impropers])
        kdn = np.array([tm.improper_types[t[4]].coeffs[:3] for t in tm.impropers])
        cs = chebyshev(torsion_cosines(x, quads))
        n = kdn[:, 2].astype(int)
        cn = np.where(n == 0, 1.0, np.take_along_axis(cs, np.maximum(n - 1, 0)[None, None, :], axis=0)[0])
        e += (kdn[:, 0] * (1.0 + kdn[:, 1] * cn)).sum(axis=1)
    return e


def _torsion_sums(x: np.ndarray, lay: Layout) -> np.ndarray:
    """Σ cos(nφ) per molecule: (molecules, classes, N_COS)."""
    if not len(lay.quads):
        return np.zeros((x.shape[0], 0, N_COS))
    c = chebyshev(torsion_cosines(x, lay.quads))                                 # (n, molecules, torsions)
    one = np.eye(len(lay.quad_names))[lay.quad_class]                             # (torsions, classes)
    return np.moveaxis(c @ one, 0, -1)


# ------------------------------------------------------------------------------------------------ one frame
@dataclass
class Sums:
    """The sums of one frame (or of many, stacked): R12, R6 by pair of types, P by pair of charge classes, the torsions'
    cosines, the energy of bonds and angles, and the volume (0 for the gas)."""

    r12: np.ndarray
    r6: np.ndarray
    p: np.ndarray
    cos: np.ndarray
    bonded: np.ndarray
    volume: np.ndarray


def gas_frame(x: np.ndarray, tm: TypedMolecule, lay: Layout) -> Sums:
    """The sums of each isolated copy, ``x`` (copies, atoms, 3) with whole molecules."""
    i, j = np.triu_indices(lay.n_atoms, 1)
    wl, wq = lay.lj_weight[i, j], lay.q_weight[i, j]
    keep = (wl != 0) | (wq != 0)
    i, j, wl, wq = i[keep], j[keep], wl[keep], wq[keep]
    tix, nt = _upper(len(lay.types))
    cix, nc = _upper(len(lay.classes))
    r2 = ((x[:, i] - x[:, j]) ** 2).sum(-1)
    i6 = 1.0 / r2**3
    one_t = np.eye(nt)[tix[lay.type_of[i], lay.type_of[j]]] * wl[:, None]
    one_c = np.eye(nc)[cix[lay.class_of[i], lay.class_of[j]]] * wq[:, None]
    return Sums((i6 * i6) @ one_t, i6 @ one_t, (1.0 / np.sqrt(r2)) @ one_c, _torsion_sums(x, lay), bonded_energy(x, tm),
                np.zeros(x.shape[0]))


def _kvectors(box: np.ndarray, kmax: float) -> tuple[int, int, int]:
    return tuple(max(1, int(math.ceil(kmax * b / (2.0 * math.pi)))) for b in box)       # type: ignore[return-value]


def _reciprocal(x: np.ndarray, box: np.ndarray, classes: np.ndarray, n_classes: int, alpha: float,
                kmax: float) -> np.ndarray:
    """The reciprocal part of P_cd: (4π/V) Σ over half of k-space of exp(−k²/4α²)/k² Re(S_c S_d*) x (2 for c ≠ d)."""
    nx, ny, nz = _kvectors(box, kmax)
    phase = [2j * math.pi * x[:, d] / box[d] for d in range(3)]
    ex = np.exp(np.arange(0, nx + 1)[:, None] * phase[0])
    ey = np.exp(np.arange(-ny, ny + 1)[:, None] * phase[1])
    ez = np.exp(np.arange(-nz, nz + 1)[:, None] * phase[2])
    kx = np.arange(0, nx + 1) * 2 * math.pi / box[0]
    ky = np.arange(-ny, ny + 1) * 2 * math.pi / box[1]
    kz = np.arange(-nz, nz + 1) * 2 * math.pi / box[2]
    k2 = kx[:, None, None] ** 2 + ky[None, :, None] ** 2 + kz[None, None, :] ** 2
    w = np.where((k2 > 0) & (k2 <= kmax * kmax), np.exp(-k2 / (4 * alpha**2)) / np.where(k2 > 0, k2, 1.0), 0.0)
    w[1:] *= 2.0                                                    # kx > 0 stands for kx < 0 too
    w *= 2.0 * math.pi / float(np.prod(box))
    s = []
    for c in range(n_classes):
        a = np.flatnonzero(classes == c)
        exy = (ex[:, None, a] * ey[None, :, a]).reshape(-1, len(a))
        s.append((exy @ ez[:, a].T).reshape(nx + 1, 2 * ny + 1, 2 * nz + 1))
    idx, n = _upper(n_classes)
    out = np.zeros(n)
    for c in range(n_classes):
        for d in range(c, n_classes):
            out[idx[c, d]] = (1.0 if c == d else 2.0) * float((w * (s[c] * np.conj(s[d])).real).sum())
    return out


def liquid_frame(x: np.ndarray, box: np.ndarray, tm: TypedMolecule, lay: Layout, rc: float, *,
                 coulomb: bool = True) -> Sums:
    """The sums of one liquid frame: ``x`` (atoms, 3) with whole molecules, one after the other, in the box."""
    from scipy.spatial import cKDTree
    from scipy.special import erfc

    na = lay.n_atoms
    nm = len(x) // na
    box = np.asarray(box, dtype=float)
    if np.any(box < 2.0 * rc):
        raise BasisError(f"a box of {np.round(box, 1).tolist()} Å is smaller than twice the cutoff {rc:g} Å")
    w = x - np.floor(x / box) * box
    w[w >= box] = 0.0                                                # -1e-17 wraps to the box length itself
    pairs = cKDTree(w, boxsize=box).query_pairs(rc, output_type="ndarray")
    i, j = pairs[:, 0], pairs[:, 1]
    dr = w[i] - w[j]
    dr -= np.round(dr / box) * box
    r2 = (dr * dr).sum(axis=1)
    li, lj = i % na, j % na
    same = i // na == j // na
    wl = np.where(same, lay.lj_weight[li, lj], 1.0)
    tix, nt = _upper(len(lay.types))
    key = tix[lay.type_of[li], lay.type_of[lj]]
    i6 = wl / r2**3
    r6 = np.bincount(key, i6, nt)
    r12 = np.bincount(key, i6 / r2**3, nt)
    v = float(np.prod(box))
    count = np.bincount(lay.type_of, minlength=len(lay.types)) * float(nm)       # the tail: a uniform liquid beyond rc
    for a in range(len(lay.types)):
        for b in range(a, len(lay.types)):
            n = 2.0 * math.pi / v * count[a] * count[b] * (1.0 if a == b else 2.0)
            r6[tix[a, b]] += n / (3.0 * rc**3)
            r12[tix[a, b]] += n / (9.0 * rc**9)
    cix, nc = _upper(len(lay.classes))
    p = np.zeros(nc)
    if coulomb:
        alpha = EWALD_ARG / rc
        r = np.sqrt(r2)
        wq = np.where(same, lay.q_weight[li, lj], 1.0)
        ck = cix[lay.class_of[li], lay.class_of[lj]]
        p += np.bincount(ck, (erfc(alpha * r) - (1.0 - wq)) / r, nc)
        classes = np.tile(lay.class_of, nm)
        p += _reciprocal(w, box, classes, len(lay.classes), alpha, 2.0 * alpha * EWALD_ARG)
        n_c = np.bincount(classes, minlength=len(lay.classes))
        for c in range(len(lay.classes)):
            p[cix[c, c]] -= alpha / math.sqrt(math.pi) * n_c[c]
    mols = x.reshape(nm, na, 3)
    return Sums(r12, r6, p, _torsion_sums(mols, lay).sum(axis=0), np.array(bonded_energy(mols, tm).sum()), np.array(v))


# ------------------------------------------------------------------------------------------------ the energy
def lj_coefficients(tm: TypedMolecule, types: Sequence[str]) -> tuple[np.ndarray, np.ndarray]:
    """(A, B) of every unordered pair of ``types`` under ``tm``'s combining rule."""
    idx, n = _upper(len(types))
    a, b = np.zeros(n), np.zeros(n)
    for p, tp in enumerate(types):
        for q in range(p, len(types)):
            x, y = tm.lj_types[tp], tm.lj_types[types[q]]
            eps = math.sqrt(x.epsilon * y.epsilon)
            sig = math.sqrt(x.sigma * y.sigma) if tm.mixing == "geometric" else 0.5 * (x.sigma + y.sigma)
            if tm.mixing not in ("geometric", "arithmetic"):
                raise BasisError(f"combining rule {tm.mixing!r} is not supported")
            a[idx[p, q]], b[idx[p, q]] = 4.0 * eps * sig**12, 4.0 * eps * sig**6
    return a, b


def charge_products(tm: TypedMolecule, lay: Layout) -> np.ndarray:
    """q_c q_d of every unordered pair of charge classes, with ``tm``'s charges."""
    q = np.zeros(len(lay.classes))
    for c in range(len(lay.classes)):
        v = np.asarray(tm.charges)[lay.class_of == c]
        if np.ptp(v) > 1e-9:
            raise BasisError(f"the new charges tell atoms of {lay.classes[c]} apart, which the run's own did not")
        q[c] = v[0]
    idx, n = _upper(len(q))
    out = np.zeros(n)
    for c in range(len(q)):
        for d in range(c, len(q)):
            out[idx[c, d]] = q[c] * q[d]
    return out


def torsion_coefficients(tm: TypedMolecule, lay: Layout) -> tuple[np.ndarray, np.ndarray]:
    """(constant per torsion, coefficients of cos(nφ)) of every class of torsions under ``tm``."""
    style = tm.styles.get("dihedral", "opls")
    k = np.zeros((len(lay.quads), N_COS))
    const = np.zeros(len(lay.quads))
    where = {tuple(q): n for n, q in enumerate(lay.quads.tolist())}
    for *quad, name in tm.dihedrals:
        n = where.get(tuple(quad), where.get(tuple(quad[::-1])))
        if n is None:
            raise BasisError(f"the torsion {quad} is not one of the run's")
        c = tm.dihedral_types[name].coeffs
        if style == "opls":
            v = [0.5 * float(x) for x in c[:4]]
            const[n] += sum(v)
            k[n, 0] += v[0]
            k[n, 1] -= v[1]
            k[n, 2] += v[2]
            k[n, 3] -= v[3]
        elif style == "fourier":
            for t in range(0, len(c), 3):
                kk, m, d = float(c[t]), int(c[t + 1]), float(c[t + 2]) % 360.0
                if min(d, abs(d - 180.0), 360.0 - d) > 1e-6 or m > N_COS:
                    raise BasisError(f"torsion {name}: a phase of {d:g} degrees or a multiplicity of {m} is not supported")
                sign = -1.0 if abs(d - 180.0) < 1e-6 else 1.0
                const[n] += kk
                if m == 0:
                    const[n] += sign * kk
                else:
                    k[n, m - 1] += sign * kk
        else:
            raise BasisError(f"dihedral style {style!r} is not supported")
    nq = len(lay.quad_names)
    out, con = np.zeros((nq, N_COS)), np.zeros(nq)
    for c in range(nq):
        sel = lay.quad_class == c
        if np.ptp(k[sel], axis=0).max(initial=0.0) > 1e-9:
            raise BasisError(f"the new torsions tell {lay.quad_names[c]} apart, which the run's own did not")
        out[c], con[c] = k[sel][0], const[sel].sum()
    return con, out


def energy(s: Sums, tm: TypedMolecule, lay: Layout, molecules: int = 1) -> np.ndarray:
    """The potential energy (kcal/mol) of the frames of ``s`` with ``tm``'s parameters. ``molecules``: per frame."""
    a, b = lj_coefficients(tm, lay.types)
    con, k = torsion_coefficients(tm, lay)
    e = np.asarray(s.r12) @ a - np.asarray(s.r6) @ b + COULOMB * (np.asarray(s.p) @ charge_products(tm, lay))
    return e + molecules * con.sum() + (np.asarray(s.cos) * k).sum(axis=(-1, -2)) + s.bonded


# ------------------------------------------------------------------------------------------------ a run
def _load(folder: Path, ring_types: bool = False) -> tuple[TypedMolecule, dict]:
    """The molecule and the setup of a run folder. ``ring_types``: with the atoms of its perfluorinated rings as types of their own, which
    a run cannot have that gave the CF2 and the CF of one ring different Lennard-Jones values."""
    meta = sim.read_json(folder / "liquid_setup.json")
    if not meta or "molecule" not in meta:
        raise BasisError(f"{folder}: not a liquid folder")
    tm = TypedMolecule.from_dict(meta["molecule"])
    if ring_types:
        try:
            RT.split(tm)
        except ValueError as exc:
            raise BasisError(f"{folder}: this run cannot be read with ring types: {exc}") from exc
    return tm, meta


def has_ring_types(folder: str | Path) -> bool:
    """Whether the run in ``folder`` was made with types of their own for a ring (``md.ring_types``); False for what is no run folder."""
    meta = sim.read_json(Path(folder) / "liquid_setup.json") or {}
    return any(map(RT.is_ring_type, (meta.get("molecule") or {}).get("atom_types") or ()))


def _work(job: tuple) -> dict:
    """One process's share: ``(folder, part, frames, coulomb, ring_types)`` -> the stacked arrays."""
    folder, part, frames, coulomb, ring_types = job
    folder = Path(folder)
    tm, meta = _load(folder, ring_types)
    lay = layout(tm)
    rc = float((meta.get("config") or {}).get("cutoff") or 12.0)
    path = folder / (LIQUID_FRAMES if part == "liquid" else GAS_FRAMES)
    out: dict[str, list] = {k: [] for k in ("step", "r12", "r6", "p", "cos", "bonded", "volume")}
    for k in frames:
        step, x, box = next(dcd.read_frames(path, start=k))
        s = (liquid_frame(x, box, tm, lay, rc, coulomb=coulomb) if part == "liquid"
             else gas_frame(x.reshape(-1, lay.n_atoms, 3), tm, lay))
        out["step"].append(step)
        for key in ("r12", "r6", "p", "cos", "bonded", "volume"):
            out[key].append(getattr(s, key))
    return {k: np.array(v) for k, v in out.items()}


def compute(folder: str | Path, *, jobs: int = 1, stride: int = 1, progress: Callable[[int, int], None] | None = None,
            ring_types: bool = False) -> dict[str, np.ndarray]:
    """The sums of every saved frame of a bulk-liquid folder (``bulk.dcd``, ``gas.dcd``), from ``basis_sums.npz`` when it has
    them, else computed on ``jobs`` processes and kept there. ``ring_types``: for the molecule with ring types of its own, kept in
    ``basis_sums_rings.npz`` (a molecule without such a ring, or a run that had the types, has the one file only)."""
    folder = Path(folder)
    plain = _load(folder)[0]
    tm = _load(folder, ring_types)[0]
    ring_types = tm.atom_types != plain.atom_types
    file = folder / (FILE_RINGS if ring_types else FILE)
    if not (folder / LIQUID_FRAMES).is_file():
        raise BasisError(f"{folder}: no {LIQUID_FRAMES}: the run saved no frames (md bulk-liquid --frames-ps 5)")
    coulomb = bool(np.any(np.abs(tm.charges) > 1e-9))
    todo = [("liquid", list(range(0, dcd.read_header(folder / LIQUID_FRAMES).n_frames, stride)))]
    if (folder / GAS_FRAMES).is_file():
        todo.append(("gas", list(range(0, dcd.read_header(folder / GAS_FRAMES).n_frames, stride))))
    tag = json.dumps({"version": VERSION, "stride": stride, "frames": {p: len(f) for p, f in todo}}, sort_keys=True)
    old = _read(file)
    if old is not None and str(old.get("tag")) == tag:
        return old
    size = 8
    work = [(str(folder), part, frames[k:k + size], coulomb, ring_types) for part, frames in todo for k in range(0, len(frames), size)]
    total, done = sum(len(w[2]) for w in work), 0
    parts: list[dict] = []

    def took(r: dict) -> None:
        nonlocal done
        parts.append(r)
        done += len(r["step"])
        if progress:
            progress(done, total)

    if jobs > 1 and len(work) > 1:
        import multiprocessing as mp
        from concurrent.futures import ProcessPoolExecutor

        with ProcessPoolExecutor(min(jobs, len(work)), mp_context=mp.get_context("spawn")) as pool:
            for r in pool.map(_work, work):
                took(r)
    else:
        for w in work:
            took(_work(w))
    out: dict[str, np.ndarray] = {"tag": np.array(tag)}
    for part, _frames in todo:
        mine = [r for r, w in zip(parts, work) if w[1] == part]
        if mine:
            for key in mine[0]:
                out[f"{part}_{key}"] = np.concatenate([r[key] for r in mine])
    tmp = folder / (file.name + ".tmp.npz")
    np.savez_compressed(tmp, **out)
    tmp.replace(file)
    return out


def _read(path: Path) -> dict | None:
    try:
        with np.load(path, allow_pickle=False) as z:
            return {k: z[k] for k in z.files}
    except (OSError, ValueError, KeyError):
        return None


def sums_of(data: Mapping[str, np.ndarray], part: str, select=slice(None)) -> Sums:
    return Sums(*(np.asarray(data[f"{part}_{k}"])[select] for k in ("r12", "r6", "p", "cos", "bonded", "volume")))


def check(folder: str | Path, data: Mapping[str, np.ndarray], ring_types: bool = False) -> dict:
    """The energies the sums give with the run's own parameters against the ones the engine wrote at the same steps:
    {"liquid": {"n", "rms", "offset", "fluctuation"}, "gas": ...} in kcal/mol per molecule (a constant offset is harmless)."""
    from .bulk_analysis import _thermo

    folder = Path(folder)
    tm, meta = _load(folder, ring_types)
    lay = layout(tm)
    run = sim.Run.load(folder)
    out = {}
    for part, name, n in (("liquid", "bulk", int(meta["n_molecules"])),
                          ("gas", "gas", int((meta.get("gas") or {}).get("copies") or 0))):
        if f"{part}_step" not in data:
            continue
        th = _thermo(folder, run, name)
        if not th:
            continue
        mine = energy(sums_of(data, part), tm, lay, n if part == "liquid" else 1)
        mine = mine if part == "liquid" else mine.sum(axis=1)
        written = dict(zip(th["Step"].astype(int).tolist(), th["PotEng"].tolist()))
        both = [(m, written[int(s)]) for m, s in zip(mine, data[f"{part}_step"]) if int(s) in written]
        if len(both) < 5:
            continue
        a, b = np.array(both).T
        d = (a - b) / n
        out[part] = {"n": len(both), "offset": float(d.mean()), "rms": float(d.std()), "fluctuation": float(b.std() / n)}
    return out
