"""The energy of a molecule as one bond turns: a force field against a relaxed scan, term by term (FF-UI; ``ff torsion``).

A torsion parameter cannot be judged alone. When a bond turns, the bonds and angles give way, every torsion about the bond
changes together, and the pairs of atoms three and more bonds apart add their own energy. So the energy to compare with a
quantum chemistry scan is that of the whole molecule, relaxed with the one torsion held. This module computes it:

* ``GasModel``: a ``TypedMolecule`` in the gas phase, every pair inside the molecule counted in full, with analytic
  gradients in numpy and a minimizer that relaxes many geometries at one time. The terms and the pairs are the engines' own
  (``md.openmm_engine``, ``md.basis_sums``): 1-2 and 1-3 pairs left out, 1-4 pairs scaled, torsions with any phase.
* ``shipped`` and ``read_scans``: the reference scans, the perfluoroether ones that come with QuantaBench (FF-1g) or a file
  of the user's in the same JSON layout, checked before anything is computed with them.
* ``profile``: one scan with one set of parameters, in two ways. **At the reference's angles** each point is relaxed from the
  reference's geometry, so the rest of the molecule stays in the reference's conformer; this is the one to judge a torsion by. **The
  full circle** is the force field's own lowest energy at every angle, whatever conformer that is.
* ``table_text`` and ``figure``: the result for a person to read.

Angles are in degrees with the sign of IUPAC (trans 180, positive clockwise when seen along the bond), which is also that of LAMMPS
and OpenMM. Energies are kcal/mol; what people read takes a unit. Only numpy, scipy and RDKit; ``figure`` needs matplotlib.
"""

from __future__ import annotations

import functools
import json
import math
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from ..units import KCAL, KJ, KJ_PER_KCAL
from . import forcefield as F
from . import oplsaa_pf as PF
from .basis_sums import COULOMB, _bond_distance
from .forcefield import ForceFieldError, TypedMolecule

SHIPPED = Path(__file__).with_name("data") / "ether_torsions_qm.json"
#: how stiffly the scanned torsion is held, kcal/mol/rad² (20000 kJ/mol, as the refit of FF-1g). A torque of 10 kcal/mol/rad moves it by 0.1 degree
HOLD = 20000.0 / KJ_PER_KCAL
#: a point counts by exp(-E/WEIGHT_KCAL) of the reference, as in the refit (docs/FORCEFIELDS.md), in the shift that lays two profiles on each
#: other, and only there: the rms after it takes every point alike (``shape_error``)
WEIGHT_KCAL = 3.0
#: a relaxation ends when no component of the gradient is above this (kcal/mol/Å), which leaves the energy within about 1e-5 kcal/mol
GRADIENT = 2e-3
MAX_STEP = 0.15                            # Å: no atom moves further in one step
MAX_ITERATIONS = 600
MEMORY = 40                                # steps the minimizer remembers
#: a point of the full circle counts as lower when it is lower by this (kcal/mol)
LOWER = 1e-3
MAX_ROUNDS = 40
MIRROR = np.array([-1.0, 1.0, 1.0])
#: another torsion that turned further than this (degrees) is another conformer
TURNED = 60.0
#: a geometry this far above the lowest one (kcal/mol) has atoms on top of each other and is not worth relaxing
CLASH = 1000.0
#: numbers in the first Hessians of one batch: about 250 MB at the most
BATCH_NUMBERS = 30_000_000


class ProfileStopped(RuntimeError):
    """``stop()`` said to end."""


# ------------------------------------------------------------------------------------------------ the molecule in the gas phase
def dihedral(x: np.ndarray, quad: Sequence[int]) -> float:
    """The torsion angle of the atoms ``quad`` in ``x`` (atoms, 3), degrees, -180 to 180."""
    a, b, c, d = (np.asarray(x[int(i)], float) for i in quad)
    b1, b2, b3 = b - a, c - b, d - c
    n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
    return float(np.degrees(np.arctan2(np.linalg.norm(b2) * (b1 @ n2), n1 @ n2)))


def wrap(angle: float) -> float:
    """``angle`` in degrees between -180 and 180."""
    return (angle + 180.0) % 360.0 - 180.0


def torsion_series(style: str, coeffs: Sequence[float]) -> list[tuple[int, float, float]]:
    """(n, phase in degrees, K in kcal/mol) of a dihedral or improper type: E = Σ K [1 + cos(nφ - phase)]. A ``ValueError`` names a
    style that is not known."""
    c = [float(v) for v in coeffs]
    if style == "opls":                                               # V1..V4
        return [(n, 0.0 if n % 2 else 180.0, 0.5 * v) for n, v in enumerate(c[:4], 1) if v]
    if style == "fourier":                                            # K, n, phase each
        return [(int(c[q + 1]), c[q + 2], c[q]) for q in range(0, len(c) - 2, 3) if c[q]]
    if style in ("cvff", "harmonic"):                                 # K, d, n: E = K [1 + d cos(nφ)]
        k, d, n = c[:3]
        if abs(abs(d) - 1.0) > 1e-9:
            raise ValueError(f"{style} with d = {d:g}: only +1 and -1 are known")
        return [(int(n), 0.0 if d > 0 else 180.0, k)] if k else []
    raise ValueError(f"torsion style {style!r} is not one this model knows (opls, fourier, harmonic, cvff)")


def _dot(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return np.stack([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]])


#: numpy's linear algebra starts a thread on every core for a product of more numbers than this. For matrices as small as these that is slower
#: than one thread, and several times slower beside a simulation that keeps the cores busy, so the products below stay under it
ONE_THREAD = 250_000


def _squares(b: np.ndarray, k: np.ndarray) -> np.ndarray:
    """Σ k bᵀb over the terms: ``b`` (geometries, terms, n), ``k`` (terms, 1)."""
    m = max(1, ONE_THREAD // b.shape[-1] ** 2)
    out = np.zeros((len(b), b.shape[-1], b.shape[-1]))
    for t in range(0, b.shape[1], m):
        part = b[:, t:t + m]
        out += part.transpose(0, 2, 1) @ (k[t:t + m] * part)
    return out


def _inverse(a: np.ndarray, block: int = 9) -> np.ndarray:
    """The inverse of each symmetric positive definite matrix of ``a`` (many, n, n), by Gauss-Jordan elimination of ``block`` rows at a time."""
    a = a.copy()
    n = a.shape[-1]
    for i in range(0, n, block):
        j = min(i + block, n)
        p = a[:, i:j, i:j].copy()
        for q in range(j - i):
            d = 1.0 / p[:, q, q]
            row = p[:, q] * d[:, None]
            row[:, q] = d
            col = p[:, :, q].copy()
            col[:, q] = 0.0
            p[:, :, q] = 0.0
            p[:, q] = row
            p -= col[:, :, None] * row[:, None, :]
        rows = p @ a[:, i:j]
        rows[:, :, i:j] = p
        cols = a[:, :, i:j].copy()
        cols[:, i:j] = 0.0
        a[:, :, i:j] = 0.0
        a[:, i:j] = rows
        a -= cols @ rows
    return a


class GasModel:
    """One typed molecule in the gas phase with one torsion that can be held. Geometries are (atoms, 3) in Å, energies kcal/mol.

    Inside, a batch of geometries is one array with the component first, then the term, then the geometry, so that every
    numpy call works on all of them."""

    def __init__(self, tm: TypedMolecule, torsion: Sequence[int]):
        self.tm, self.n = tm, tm.n_atoms
        self.torsion = tuple(int(i) for i in torsion)
        if len(self.torsion) != 4 or len(set(self.torsion)) != 4 or not all(0 <= i < self.n for i in self.torsion):
            raise ValueError(f"the torsion {'-'.join(map(str, self.torsion))} is not four different atoms of the {self.n}, counted from 0")
        if tm.mixing not in ("geometric", "arithmetic"):
            raise ValueError(f"mixing rule {tm.mixing!r}: this model knows geometric and arithmetic")
        if any(tm.special_lj[:2]) or any(tm.special_coul[:2]):
            raise ValueError("pairs one or two bonds apart count in this force field, which this model does not know")
        for what, types in (("bond", tm.bond_types), ("angle", tm.angle_types)):
            if odd := sorted({t.style for t in types.values()} - {"harmonic"}):
                raise ValueError(f"{what} style {', '.join(map(repr, odd))} is not one this model knows (harmonic)")
        self.bi, self.bj = np.array([b[:2] for b in tm.bonds], dtype=np.int64).reshape(-1, 2).T
        self.kb, self.r0 = np.array([tm.bond_types[b[2]].coeffs[:2] for b in tm.bonds], float).reshape(-1, 2).T[:, :, None]
        self.ai, self.aj, self.ak = np.array([a[:3] for a in tm.angles], dtype=np.int64).reshape(-1, 3).T
        self.ka, th = np.array([tm.angle_types[a[3]].coeffs[:2] for a in tm.angles], float).reshape(-1, 2).T[:, :, None]
        self.th0 = np.radians(th)
        self._torsions()
        self._pairs()
        # which atom each row of the forces belongs to: +1 where it acts, -1 where it reacts
        q = self.quads
        plus = [self.bi, self.ai, self.ak, q[0], q[1], q[3], self.pi]
        minus = [self.bj, self.aj, self.aj, q[2], q[2], q[2], self.pj]
        rows = np.concatenate(plus + minus)
        m = len(rows) // 2
        self.scatter = csr_matrix((np.repeat([1.0, -1.0], m), (rows, np.tile(np.arange(m), 2))), shape=(self.n, m))
        self.near_atoms: list[list[int]] = [[] for _ in range(self.n)]
        for a, b in zip(self.bi.tolist(), self.bj.tolist()):
            self.near_atoms[a].append(b)
            self.near_atoms[b].append(a)
        for a, b in zip(self.torsion, self.torsion[1:]):
            if b not in self.near_atoms[a]:
                raise ValueError(f"the torsion {'-'.join(map(str, self.torsion))} is not a chain: atoms {a} and {b} are not bonded")
        #: the bond of the held torsion is in a ring, so it cannot turn a full circle
        self.in_ring = self._beyond(*self.torsion[1:3]) is None

    def _torsions(self) -> None:
        tm = self.tm
        rows: list[tuple] = []                                        # (quad, n, phase, K, name)
        for terms, types, what in ((tm.dihedrals, tm.dihedral_types, "torsion "), (tm.impropers, tm.improper_types, "")):
            series = {k: torsion_series(t.style, t.coeffs) for k, t in types.items()}
            rows += [(tuple(d[:4]), n, math.radians(p), k, what + str(d[4]).split(":")[0] if what else "impropers")
                     for d in terms for n, p, k in series[d[4]]]
        names = ["torsion " + str(k).split(":")[0] for k in tm.dihedral_types] + ["impropers"]
        self.names = list(dict.fromkeys(names))                       # every label, also one whose value is zero
        place = {q: i for i, q in enumerate(dict.fromkeys([self.torsion, *(r[0] for r in rows)]))}
        self.quads = np.array(list(place), dtype=np.int64).T          # the held one is the first
        self.tq = np.array([place[r[0]] for r in rows], dtype=np.int64)
        self.tn, self.tp, self.tk = np.array([r[1:4] for r in rows], float).reshape(-1, 3).T[:, :, None]
        self.of = np.array([self.names.index(r[4]) for r in rows], dtype=np.int64)
        self.quad_sum = csr_matrix((np.ones(len(rows)), (self.tq, np.arange(len(rows)))), shape=(len(place), len(rows)))
        # astype: without any term, every torsion zero, bincount counts in whole numbers
        self.stiff = np.bincount(self.tq, np.abs(self.tk[:, 0]) * self.tn[:, 0] ** 2, len(place)).astype(float)[:, None]
        self.stiff[0] += HOLD

    def _pairs(self) -> None:
        tm = self.tm
        i, j = np.triu_indices(self.n, 1)
        far = _bond_distance(self.n, tm.bonds)[i, j]
        self.pi, self.pj, far = i[far >= 3], j[far >= 3], far[far >= 3]
        self.near = far == 3
        eps, sig = (np.array([getattr(tm.lj_types[t], k) for t in tm.atom_types], float) for k in ("epsilon", "sigma"))
        e = np.sqrt(eps[self.pi] * eps[self.pj]) * np.where(self.near, tm.special_lj[2], 1.0)
        s = np.sqrt(sig[self.pi] * sig[self.pj]) if tm.mixing == "geometric" else 0.5 * (sig[self.pi] + sig[self.pj])
        q = np.asarray(tm.charges, float)
        self.a12, self.b6 = (4.0 * e * s**12)[:, None], (4.0 * e * s**6)[:, None]
        self.qq = (COULOMB * q[self.pi] * q[self.pj] * np.where(self.near, tm.special_coul[2], 1.0))[:, None]

    def _beyond(self, j: int, k: int) -> np.ndarray | None:
        """The atoms that turn about the bond j-k with ``k``'s end; None when the bond is in a ring."""
        seen, todo = {k}, [k]
        while todo:
            a = todo.pop()
            for b in self.near_atoms[a]:
                if b == j and a != k:
                    return None                                       # back at j the other way round
                if b not in seen and b != j:
                    seen.add(b)
                    todo.append(b)
        return np.array(sorted(seen - {k}), dtype=np.int64)

    # -------------------------------------------------------------------------------------------- energies
    def _terms(self, z: np.ndarray, phi0: np.ndarray | None, rows: bool = False):
        """Every term's energy and the gradient of ``z`` (geometries, 3 x atoms): (bonds, angles, torsions, LJ, Coulomb, held), gradient.
        ``rows``: the derivatives of the lengths and angles themselves instead."""
        x = np.ascontiguousarray(z.reshape(len(z), self.n, 3).T)      # (3, atoms, geometries)
        d = x[:, self.bi] - x[:, self.bj]
        r = np.sqrt(_dot(d, d))
        db = d / r
        dr = r - self.r0
        u, v = x[:, self.ai] - x[:, self.aj], x[:, self.ak] - x[:, self.aj]
        lu, lv = np.sqrt(_dot(u, u)), np.sqrt(_dot(v, v))
        u, v = u / lu, v / lv
        c = np.clip(_dot(u, v), -1.0, 1.0)
        sin = np.sqrt(np.maximum(1.0 - c * c, 1e-12))
        dt = np.arccos(c) - self.th0
        di, dk = (c * u - v) / (lu * sin), (c * v - u) / (lv * sin)
        p, q, s, t = (x[:, k] for k in self.quads)
        b1, b2, b3 = q - p, s - q, t - s
        n1, n2 = _cross(b1, b2), _cross(b2, b3)
        l2 = np.sqrt(_dot(b2, b2))
        phi = np.arctan2(l2 * _dot(b1, n2), _dot(n1, n2))
        dp, dm = -l2 / np.maximum(_dot(n1, n1), 1e-10) * n1, l2 / np.maximum(_dot(n2, n2), 1e-10) * n2
        dq = -dp - _dot(b1, b2) / l2**2 * dp + _dot(b3, b2) / l2**2 * dm
        if rows:
            return db, di, dk, dp, dq, dm
        arg = self.tn * phi[self.tq] - self.tp
        slope = self.quad_sum @ (-self.tk * self.tn * np.sin(arg))
        held = np.zeros(len(z))
        if phi0 is not None:
            w = (phi[0] - phi0 + math.pi) % (2.0 * math.pi) - math.pi
            held = 0.5 * HOLD * w * w
            slope[0] += HOLD * w
        rij = x[:, self.pi] - x[:, self.pj]
        i2 = 1.0 / _dot(rij, rij)
        i6 = i2 * i2 * i2
        lj, coul = (self.a12 * i6 - self.b6) * i6, self.qq * np.sqrt(i2)
        pull = (6.0 * self.b6 * i6 - 12.0 * self.a12 * i6 * i6 - coul) * i2
        f = np.concatenate([2.0 * self.kb * dr * db, 2.0 * self.ka * dt * di, 2.0 * self.ka * dt * dk, slope * dp, slope * dq, slope * dm, pull * rij], axis=1)
        grad = np.stack([self.scatter @ f[k] for k in range(3)])
        return (self.kb * dr * dr, self.ka * dt * dt, self.tk * (1.0 + np.cos(arg)), lj, coul, held), grad.T.reshape(len(z), -1)

    def _batch(self, x) -> np.ndarray:
        z = np.array(x, dtype=float)
        if z.shape[-2:] != (self.n, 3):
            raise ValueError(f"a geometry of {self.n} atoms is wanted, (atoms, 3) in Å")
        return z.reshape(-1, 3 * self.n)

    def energies(self, xs) -> np.ndarray:
        """The energy of each of ``xs`` (geometries, atoms, 3), kcal/mol."""
        e, _g = self._terms(self._batch(xs), None)
        return sum(v.sum(axis=0) for v in e[:5])

    def energy(self, x) -> float:
        """The energy of the geometry ``x``, kcal/mol, without the holding term."""
        return float(self.energies([x])[0])

    def gradient(self, x) -> np.ndarray:
        """dE/dx of the geometry ``x`` (atoms, 3), kcal/mol/Å."""
        return self._terms(self._batch(x), None)[1].reshape(self.n, 3)

    def parts(self, x) -> dict[str, float]:
        """The energy of ``x`` taken apart: bonds, angles, every torsion label ("torsion CT-CT-CT-CT"), impropers, and the pairs, those
        three bonds apart and the others. They sum to ``energy``."""
        (bonds, angles, series, lj, coul, _held), _g = self._terms(self._batch(x), None)
        out = {"bonds": float(bonds.sum()), "angles": float(angles.sum())}
        by_name = np.bincount(self.of, series[:, 0], len(self.names))
        out.update({k: float(v) for k, v in zip(self.names, by_name)})
        for name, e in (("Lennard-Jones", lj), ("Coulomb", coul)):
            out["1-4 " + name] = float(e[self.near].sum())
            out[name + " beyond 1-4"] = float(e[~self.near].sum())
        return out

    # -------------------------------------------------------------------------------------------- relaxation
    def turn(self, x: np.ndarray, phi: float, quad: Sequence[int] | None = None) -> np.ndarray:
        """``x`` with the torsion ``quad`` (default: the held one) turned to ``phi`` degrees and everything beyond its bond moved along
        as it is. A bond in a ring cannot be turned: ``x`` as it is."""
        x = np.array(x, dtype=float)
        quad = self.torsion if quad is None else quad
        side = self._beyond(int(quad[1]), int(quad[2]))
        a = math.radians(wrap(phi - dihedral(x, quad)))
        if side is None or abs(a) < 1e-9:
            return x
        j, k = x[int(quad[1])], x[int(quad[2])]
        axis = (k - j) / np.linalg.norm(k - j)
        v = x[side] - k
        x[side] = k + v * math.cos(a) + np.cross(axis, v) * math.sin(a) + np.outer(v @ axis, axis) * (1.0 - math.cos(a))
        return x

    def _first_hessian(self, z: np.ndarray) -> np.ndarray:
        """The inverse of a simple Hessian for each geometry: the bonds, angles and torsions as springs, and a weak one on every atom for the rest."""
        db, di, dk, dp, dq, dm = (v.T for v in self._terms(z, None, rows=True))        # (geometries, terms, 3)
        nb, na, nq = len(self.bi), len(self.ai), self.quads.shape[1]
        b = np.zeros((len(z), nb + na + nq, self.n, 3))
        t = np.arange(nb)
        b[:, t, self.bi], b[:, t, self.bj] = db, -db
        t = nb + np.arange(na)
        b[:, t, self.ai], b[:, t, self.ak], b[:, t, self.aj] = di, dk, -di - dk
        t = nb + na + np.arange(nq)
        for atoms, v in zip(self.quads, (dp, dq, -dp - dq - dm, dm)):
            b[:, t, atoms] = v
        b = b.reshape(len(z), -1, 3 * self.n)
        k = np.concatenate([2.0 * self.kb, 2.0 * self.ka, self.stiff])
        return _inverse(_squares(b, k) + 5.0 * np.eye(3 * self.n))

    def _minimize(self, z: np.ndarray, phi0: np.ndarray, stop: Callable[[], bool] | None) -> np.ndarray:
        """L-BFGS from ``_first_hessian`` on every geometry of ``z`` at one time, each with a step length of its own; one that has arrived
        leaves the batch."""
        done, at, z = z.copy(), np.arange(len(z)), z.copy()

        def held(z, phi0):
            e, g = self._terms(z, phi0)
            return sum(v.sum(axis=0) for v in e[:5]) + e[5], g

        def direction(g, first, past):
            q, back = g.copy(), []
            for s, y, rho in reversed(past):
                a = rho * (s * q).sum(axis=1)[:, None]
                back.append(a)
                q -= a * y
            q = np.einsum("bij,bj->bi", first, q)             # not @: that starts threads for a few thousand numbers
            for (s, y, rho), a in zip(past, reversed(back)):
                q += (a - rho * (y * q).sum(axis=1)[:, None]) * s
            longest = np.sqrt((q.reshape(len(q), -1, 3) ** 2).sum(axis=2).max(axis=1))
            return -q * np.minimum(1.0, MAX_STEP / np.maximum(longest, 1e-12))[:, None]

        e, g = held(z, phi0)
        first, past = self._first_hessian(z), []
        p, t = direction(g, first, past), np.ones(len(z))
        for _ in range(MAX_ITERATIONS):
            if stop is not None and stop():
                raise ProfileStopped("stopped")
            here = np.abs(g).max(axis=1) < GRADIENT
            if here.any():
                done[at[here]] = z[here]
                left = ~here
                if not left.any():
                    return done
                at, z, e, g, p, t, phi0, first = (v[left] for v in (at, z, e, g, p, t, phi0, first))
                past = [(s[left], y[left], rho[left]) for s, y, rho in past]
            new = z + t[:, None] * p
            e1, g1 = held(new, phi0)
            down = (g * p).sum(axis=1)
            good = e1 <= e + 1e-4 * t * down + 1e-9
            s, y = np.where(good[:, None], new - z, 0.0), np.where(good[:, None], g1 - g, 0.0)
            sy = (s * y).sum(axis=1)
            use = sy > 1e-10
            past = [*past[1 - MEMORY:], (s, y, np.where(use, 1.0 / np.where(use, sy, 1.0), 0.0)[:, None])]
            # too far: a shorter step, from the parabola through what is known; one that will not go down starts again from a fresh Hessian
            t = np.where(good, 1.0, t * np.clip(-0.5 * down * t / np.maximum(e1 - e - down * t, 1e-300), 0.1, 0.5))
            z, e, g = np.where(good[:, None], new, z), np.where(good, e1, e), np.where(good[:, None], g1, g)
            lost = t < 1e-7
            if lost.any():
                first[lost], t[lost] = self._first_hessian(z[lost]), 1.0
                for _s, _y, rho in past:
                    rho[lost] = 0.0
            p = np.where((good | lost)[:, None], direction(g, first, past), p)
        done[at] = z
        return done

    def relax_many(self, xs, phis: Sequence[float], stop: Callable[[], bool] | None = None) -> tuple[np.ndarray, np.ndarray]:
        """Each geometry of ``xs`` turned to its angle of ``phis`` (degrees) and relaxed with the torsion held there: (energies without the
        holding term, geometries). Much faster than one after the other."""
        z = np.array([self.turn(x, p) for x, p in zip(xs, phis)], dtype=float).reshape(-1, 3 * self.n)
        phi0 = np.radians(np.asarray(phis, float))
        size = max(1, BATCH_NUMBERS // (3 * self.n) ** 2)
        out = np.concatenate([self._minimize(z[k:k + size], phi0[k:k + size], stop) for k in range(0, len(z), size)]) if len(z) else z
        out = out.reshape(-1, self.n, 3)
        return (self.energies(out) if len(out) else np.zeros(0)), out

    def relax(self, x, phi: float) -> tuple[float, np.ndarray]:
        """``x`` relaxed with the torsion held at ``phi`` degrees: (energy without the holding term, geometry)."""
        e, y = self.relax_many([x], [phi])
        return float(e[0]), y[0]


def full_circle(model: GasModel, starts: Sequence[np.ndarray], step: float = 15.0, mirror: bool = True, others: Sequence[Sequence[int]] = (),
                stop: Callable[[], bool] | None = None) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """The lowest relaxed energy at every angle: (angles from -180 in equal steps, 180 left out; energies; geometries). As
    ``scripts/ether_torsions.py`` finds it: a sweep round the circle, here from each of ``starts`` and in both directions, then every point
    again from its neighbours and, with ``mirror``, from the mirror image of its twin at -φ, until none gets lower. ``mirror`` is for a
    molecule without a handed centre: the mirror image of any other is another molecule. ``others``: torsions of the bonds beside it, each
    tried with the opposite sign as well, because the senses in which two bonds turn combine to different conformers. This follows the
    conformers of ``starts``; it is not a conformer search."""
    n = max(6, round(360.0 / step))
    grid = -180.0 + 360.0 / n * np.arange(n)
    e, xs, name = np.full(n, np.inf), np.zeros((n, model.n, 3)), [0] * n
    count, tried = 0, set()

    def lower(where: Sequence[int], geometries: Sequence[np.ndarray]) -> set[int]:
        """Relax ``geometries`` at the points ``where`` and keep what is lower: the points that changed."""
        nonlocal count
        changed = set()
        if len(where):
            for i, v, y in zip(where, *model.relax_many(geometries, grid[list(where)], stop)):
                if v < e[i] - LOWER:
                    count += 1
                    e[i], xs[i], name[i] = v, y, count
                    changed.add(i)
        return changed

    def from_neighbours(fresh: set[int]) -> None:
        for _ in range(MAX_ROUNDS):
            where, geometries = [], []
            for i in range(n):
                for j, image in (((i - 1) % n, False), ((i + 1) % n, False), (-i % n, True)):
                    if j in fresh and (mirror or not image) and (i, name[j], image) not in tried:
                        tried.add((i, name[j], image))
                        where.append(i)
                        geometries.append(xs[j] * MIRROR if image else xs[j])
            fresh = lower(where, geometries)
            if not fresh:
                break

    first = [round((dihedral(x, model.torsion) + 180.0) * n / 360.0) % n for x in starts for _way in (1, -1)]
    ways, x = [1, -1] * len(starts), np.array([s for s in starts for _way in (1, -1)], dtype=float)
    for k in range(n):
        at = [(i + w * k) % n for i, w in zip(first, ways)]
        v, x = model.relax_many(x, grid[at], stop)
        for i, energy, y in zip(at, v, x):
            if energy < e[i] - LOWER:
                count += 1
                e[i], xs[i], name[i] = energy, y, count
    from_neighbours(set(range(n)))
    where, geometries = [], []
    for i in range(n):
        for quad in others:
            a = dihedral(xs[i], quad)
            if 5.0 < abs(a) < 175.0:
                x = model.turn(xs[i], -a, quad)
                if model.energy(x) < e[i] + CLASH:
                    where.append(i)
                    geometries.append(x)
    from_neighbours(lower(where, geometries))
    return grid, e, xs


# ------------------------------------------------------------------------------------------------ the reference scans
@dataclass(frozen=True)
class Scan:
    """One relaxed scan of one torsion: energies and geometries at its angles, atoms in the order of the SMILES (hydrogens last)."""

    name: str
    smiles: str
    torsion: tuple[int, int, int, int]                  # atoms, counted from 0
    phi: tuple[float, ...]                              # degrees, -180 to 180, ascending
    energy: tuple[float, ...]                           # kcal/mol, the lowest is 0
    xyz: np.ndarray = field(repr=False, compare=False)  # (points, atoms, 3) Å
    elements: tuple[str, ...]
    what: str                                           # "C-C-C-O"
    formula: str
    use: str                                            # "fit", "test" or ""
    in_fit: tuple[bool, ...]                            # the points a fit used


@dataclass(frozen=True)
class ScanFile:
    title: str
    level: str                                          # the method behind the energies and geometries
    note: str
    scans: dict[str, Scan]
    path: str = ""                                      # "" for the scans that come with QuantaBench


def _numbers(data: Mapping, key: str, where: str) -> np.ndarray:
    try:
        v = np.array(data[key], dtype=float)
    except (TypeError, ValueError):
        raise ValueError(f"{where}: {key} is not a list of numbers" + (" of one shape, points x atoms x 3" if key == "xyz" else "")) from None
    if not np.isfinite(v).all():
        raise ValueError(f"{where}: {key} has an entry that is not a number")
    return v


def _molecule(smiles: str, where: str):
    from rdkit import Chem

    mol = Chem.MolFromSmiles(str(smiles))
    if mol is None or not mol.GetNumAtoms():
        raise ValueError(f"{where}: cannot read the SMILES {smiles!r}")
    if len(Chem.GetMolFrags(mol)) != 1:
        raise ValueError(f"{where}: the SMILES {smiles!r} is more than one molecule")
    return Chem.AddHs(mol)


ORDER_HINT = "The atoms go in the order of the SMILES, the hydrogens after them, as RDKit adds them"


def _with_geometry(mol, x: np.ndarray):
    from rdkit import Chem

    out = Chem.Mol(mol)
    out.RemoveAllConformers()
    conf = Chem.Conformer(out.GetNumAtoms())
    conf.SetPositions(np.asarray(x, dtype=float))
    out.AddConformer(conf, assignId=True)
    return out


def _handed(mol) -> bool:
    """Whether the molecule has a handed centre, set or not, so that its mirror image is another molecule."""
    from rdkit import Chem

    return any(s.type == Chem.StereoType.Atom_Tetrahedral for s in Chem.FindPotentialStereo(Chem.Mol(mol)))


def _isomer(mol) -> str:
    """The SMILES with the handed centres as the coordinates have them. Double bonds are left out, because a scan may turn one; ``_scan`` and
    ``profile`` look at the others."""
    from rdkit import Chem

    out = Chem.Mol(mol)
    if out.GetNumConformers():
        Chem.AssignStereochemistryFrom3D(out, replaceExistingTags=True)
    for b in out.GetBonds():
        b.SetStereo(Chem.BondStereo.STEREONONE)
        b.SetBondDir(Chem.BondDir.NONE)
    return Chem.MolToSmiles(Chem.RemoveHs(out))


def _scan(name: str, d: Mapping, where: str) -> Scan:
    """One entry of a scan file, checked."""
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors

    if not isinstance(d, Mapping):
        raise ValueError(f"{where}: not an object with smiles, torsion, phi, energy_kcal, xyz and elements")
    if lost := [k for k in ("smiles", "torsion", "phi", "energy_kcal", "xyz", "elements") if k not in d]:
        raise ValueError(f"{where}: {', '.join(lost)} {'is' if len(lost) == 1 else 'are'} missing (there: {', '.join(map(str, d)) or 'nothing'})"
                         + (". energy_kcal is in kcal/mol: kJ/mol divided by 4.184" if "energy_kcal" in lost else ""))
    mol = _molecule(d["smiles"], where)
    want = [a.GetSymbol() for a in mol.GetAtoms()]
    got = [str(s) for s in d["elements"]] if isinstance(d["elements"], (list, tuple)) else []
    if got != want:
        if sorted(got) == sorted(want):
            why = f"the elements are those of the SMILES in another order. {ORDER_HINT}: {' '.join(want)}"
        else:
            why = f"the SMILES {d['smiles']} has {len(want)} atoms with its hydrogens ({' '.join(want)}), and elements lists {len(got)} ({' '.join(got) or 'none'})"
        raise ValueError(f"{where}: {why}")
    phi, energy, xyz = (_numbers(d, k, where) for k in ("phi", "energy_kcal", "xyz"))
    n = len(want)
    if phi.ndim != 1 or energy.ndim != 1 or not len(phi) == len(energy) == len(xyz):
        raise ValueError(f"{where}: {np.size(phi)} angles, {np.size(energy)} energies and {len(np.atleast_1d(xyz))} geometries; "
                         "there has to be one of each per point")
    if len(phi) < 2:
        raise ValueError(f"{where}: a scan needs two points or more")
    if xyz.shape != (len(phi), n, 3):
        raise ValueError(f"{where}: xyz is {' x '.join(map(str, xyz.shape))} numbers; {len(phi)} points of {n} atoms are {len(phi)} x {n} x 3")
    if np.ptp(energy) < 0.1 and abs(energy.min()) > 1.0:
        raise ValueError(f"{where}: the energies lie between {energy.min():.6g} and {energy.max():.6g}, which looks like total energies in hartree. "
                         "energy_kcal is in kcal/mol (1 hartree is 627.5095 kcal/mol)")
    t = d["torsion"]
    if not isinstance(t, (list, tuple)) or len(t) != 4 or any(isinstance(i, bool) or not isinstance(i, int) for i in t):
        raise ValueError(f"{where}: torsion is four atoms by their places, counted from 0, for example [0, 1, 4, 7]")
    text = "-".join(map(str, t))
    if bad := [i for i in t if not 0 <= i < n]:
        raise ValueError(f"{where}: torsion {text}: there is no atom {bad[0]}; the {n} atoms are counted from 0 to {n - 1}")
    for a, b in zip(t, t[1:]):
        if mol.GetBondBetweenAtoms(a, b) is None:
            shifted = all(i > 0 for i in t) and all(mol.GetBondBetweenAtoms(p - 1, q - 1) is not None for p, q in zip(t, t[1:]))
            raise ValueError(f"{where}: torsion {text} is not a chain of bonded atoms: {want[a]}{a} and {want[b]}{b} are not bonded in {d['smiles']}"
                             + (f". Atoms are counted from 0, and {'-'.join(str(i - 1) for i in t)} is one" if shifted else ""))
    if len(set(t)) != 4:
        raise ValueError(f"{where}: torsion {text} names an atom twice")
    table = Chem.GetPeriodicTable()
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        r = np.linalg.norm(xyz[:, i] - xyz[:, j], axis=1)
        near = table.GetRcovalent(want[i]) + table.GetRcovalent(want[j])
        if r.max() > 1.35 * near:
            raise ValueError(f"{where}: {want[i]}{i} and {want[j]}{j} are bonded in the SMILES and {r.max():.2f} Å apart in point {int(r.argmax()) + 1} of xyz. "
                             f"{ORDER_HINT}; coordinates are in Å")
        if r.min() < 0.6 * near:                                      # a triple bond is 0.79 of it
            raise ValueError(f"{where}: {want[i]}{i} and {want[j]}{j} are only {r.min():.2f} Å apart in point {int(r.argmin()) + 1} of xyz. "
                             "Coordinates are in Å: nanometres times 10")
        if b.GetStereo() in (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ) and {i, j} != set(t[1:3]):       # the scan may turn its own bond
            p, q = b.GetStereoAtoms()
            said, other = "EZ" if b.GetStereo() == Chem.BondStereo.STEREOE else "ZE"
            found = ["E" if abs(dihedral(x, (p, i, j, q))) > 90.0 else "Z" for x in xyz]
            if other in found:
                raise ValueError(f"{where}: the double bond {want[i]}{i}={want[j]}{j} is {said} in the SMILES and {other} in the geometry of "
                                 f"point {found.index(other) + 1}")
    phi = np.array([p if -180.0 <= p <= 180.0 else -wrap(-p) for p in phi])              # 270 is -90, and 540 is 180
    for k, (p, x) in enumerate(zip(phi, xyz), 1):
        a = dihedral(x, t)
        if abs(wrap(a - p)) > 5.0:
            raise ValueError(f"{where}: point {k} is given as {p:g} degrees, and in its geometry the torsion {text} is {a:.1f} degrees"
                             + (". The sign is the other way round (IUPAC: trans is 180, and clockwise is positive)" if abs(wrap(a + p)) <= 5.0 else ""))
    seen = {_isomer(_with_geometry(mol, x)) for x in xyz}
    if len(seen) > 1:
        raise ValueError(f"{where}: the points are not one molecule: a handed centre changes between them ({', '.join(sorted(seen))})")
    if not any(s["kind"] == "atom" for s in F.open_stereo(Chem.RemoveHs(mol))) and seen != {_isomer(mol)}:
        raise ValueError(f"{where}: the geometries are {seen.pop()}, another stereoisomer than the SMILES")
    in_fit = d.get("in_fit")
    if in_fit is None:
        in_fit = [False] * len(phi)
    if not isinstance(in_fit, (list, tuple)) or len(in_fit) != len(phi):
        raise ValueError(f"{where}: in_fit has to say true or false for each of the {len(phi)} points")
    order = np.argsort(phi, kind="stable")
    return Scan(str(name), str(d["smiles"]), tuple(t), tuple(float(phi[k]) for k in order), tuple(float(energy[k] - energy.min()) for k in order),
                xyz[order], tuple(want), str(d.get("what") or "-".join(want[i] for i in t)), str(d.get("formula") or rdMolDescriptors.CalcMolFormula(mol)),
                str(d.get("use") or ""), tuple(bool(in_fit[k]) for k in order))


def _read(path: Path) -> ScanFile:
    try:
        data = json.loads(path.read_text(encoding="utf-8-sig"))          # some Windows editors put a mark at the front
    except OSError as exc:
        raise ValueError(f"{path}: {exc.strerror or exc}") from None
    except ValueError as exc:                                         # not JSON, or not text
        raise ValueError(f"{path}: not a JSON file ({exc})") from None
    scans = data.get("scans") if isinstance(data, dict) else None
    if not isinstance(scans, dict) or not scans:
        raise ValueError(f'{path}: no scans. The file is {{"level": "the method", "scans": {{"A": {{"smiles": .., "torsion": [i, j, k, l], "phi": [..], '
                         '"energy_kcal": [..], "elements": [..], "xyz": [[[x, y, z], ..], ..]}}}')
    return ScanFile(str(data.get("title") or path.stem), str(data.get("level") or ""), str(data.get("note") or ""),
                    {str(k): _scan(str(k), d, f"{path.name}, scan {k}") for k, d in scans.items()}, str(path))


@functools.lru_cache(maxsize=1)
def _shipped() -> ScanFile:
    f = _read(SHIPPED)
    return ScanFile("Small perfluoroethers", f.level, f.note, f.scans, "")


def shipped() -> ScanFile:
    """The scans that come with QuantaBench: the perfluoroethers of the refit ``refit2026`` (FF-1g, docs/FORCEFIELDS.md)."""
    f = _shipped()
    return ScanFile(f.title, f.level, f.note, dict(f.scans), f.path)


def read_scans(path: str | Path) -> ScanFile:
    """The scans of a JSON file in the layout of the shipped one. A ``ValueError`` names the scan and what is wrong with it.

    ``{"title", "level", "note", "scans": {name: scan}}``, and each scan has ``smiles``; ``torsion``, four atoms counted from 0;
    ``phi`` in degrees; ``energy_kcal``, whatever its zero; ``elements`` and ``xyz`` (points x atoms x 3, Å), with the atoms in the order
    of the SMILES and the hydrogens after them. Optional: ``title``, ``level``, ``note``, and in a scan ``what``, ``formula``, ``use``, ``in_fit``."""
    return _read(Path(path).expanduser())


# ------------------------------------------------------------------------------------------------ a force field on a scan
@dataclass(frozen=True)
class ParameterSet:
    """Which parameters to draw: a force field ("" is the default one with its automatic fallback), its perfluoroether torsions ("" is
    the molecule's default) and what is replaced, as a dict or as a file (the dict counts when both are given). The last three are the
    options of ``forcefield.type_molecule`` and ``ff_compare.Choice`` with the same names."""

    label: str
    ff: str = ""
    ether_torsions: str = ""
    overrides: dict | None = None
    overrides_file: str = ""
    charges: str = "auto"
    fccf_torsion: str = "gromacs"
    ligpargen_charges: str = "raw"


@dataclass(frozen=True)
class Profile:
    """One scan with one set of parameters. Energies in kcal/mol."""

    set: ParameterSet
    label: str                                          # the force field in short words
    phi: tuple[float, ...]                              # the full circle, -180 to 180 with both ends; empty without it
    energy: tuple[float, ...]                           # its energies, the lowest is 0
    at_reference: tuple[float, ...]                     # at the scan's angles, relaxed from its geometries, the lowest is 0
    rms: float                                          # ``shape_error`` of at_reference against the scan
    worst: float
    highest: float                                      # the highest of at_reference and of the scan
    reference_highest: float
    terms: tuple[tuple[str, tuple[float, ...], str], ...]      # the torsion types about the scanned bond: label, coefficients, source
    tm: TypedMolecule = field(repr=False, compare=False)
    # what the full circle says at the scan's angles, relative to its own lowest point; empty without it. ``circle_rms`` is the rms of
    # the table in docs/FORCEFIELDS.md
    circle_at_reference: tuple[float, ...] = ()
    circle_rms: float | None = None
    uneven: float | None = None                         # the largest difference between +φ and -φ, for a molecule without a handed centre
    moved: tuple[str, ...] = ()                         # per point of the scan: the torsion that left the reference's conformer, or ""
    own_conformer: str = ""                             # the torsion in which the force field's lowest conformer is not the reference's, or ""
    own_lower: float = 0.0                              # how far the lowest point of the full circle is below that of at_reference
    in_ring: bool = False                               # the bond is in a ring, so there is no full circle


def shape_error(reference, energy) -> tuple[float, float]:
    """(rms, largest) difference of two profiles after the weighted mean difference is taken out, kcal/mol; a point weighs
    exp(-reference/``WEIGHT_KCAL``) in that mean."""
    a, b = np.asarray(reference, float), np.asarray(energy, float)
    w = np.exp(-(a - a.min()) / WEIGHT_KCAL)
    d = (b - a) - np.sum(w * (b - a)) / w.sum()
    return float(np.sqrt(np.mean(d**2))), float(np.abs(d).max())


def default_sets(scan: Scan) -> list[ParameterSet]:
    """What to draw when nobody chose: for a perfluoroether the published torsions and the refit, both with ``oplsaa-pf``; for any other
    molecule the default force field."""
    try:
        types = PF.assign(_molecule(scan.smiles, scan.name)).types
    except ValueError:
        types = []
    if PF.default_pfe_torsions(types) == PF.PFE_TORSIONS_DEFAULT:
        return [ParameterSet(f"published ({PF.PFE_TORSIONS_PUBLISHED})", F.FALLBACK_FF, PF.PFE_TORSIONS_PUBLISHED),
                ParameterSet(f"refit ({PF.PFE_TORSIONS_DEFAULT})", F.FALLBACK_FF, PF.PFE_TORSIONS_DEFAULT)]
    return [ParameterSet("default force field")]


@functools.lru_cache(maxsize=32)
def _prepared(smiles: str):
    return F.prepare_molecule(smiles)


def typed(scan: Scan, pset: ParameterSet) -> TypedMolecule:
    """The scan's molecule with the parameters of ``pset``, as a run gets them (an ion is allowed); ``ForceFieldError`` when the force
    field refuses it."""
    from . import simulate

    overrides = pset.overrides if pset.overrides is not None else simulate.read_overrides(pset.overrides_file)
    tm = F.type_molecule(scan.smiles, scan.formula, pset.ff or None, mol=_prepared(scan.smiles), overrides=overrides, ions=True,
                         ether_torsions=pset.ether_torsions or None, charges=pset.charges, fccf_torsion=pset.fccf_torsion,
                         ligpargen_charges=pset.ligpargen_charges)
    if tuple(tm.elements) != tuple(scan.elements):
        raise ForceFieldError(f"scan {scan.name}: the force field has the atoms in another order than the scan")
    return tm


def label_of(tm: TypedMolecule, pset: ParameterSet) -> str:
    """The force field of a typed molecule in short words, with what was replaced."""
    out = F.short_label(vars(tm))
    if tm.overrides:
        out += ", overrides " + (Path(pset.overrides_file).stem if pset.overrides_file and pset.overrides is None else "given")
    return out


def _watched(mol, tm: TypedMolecule, torsion: Sequence[int]) -> list[tuple[tuple[int, int, int, int], float]]:
    """One torsion for every other bond that can be in another conformer, and the turn after which it is the same again: a CF3 group
    looks the same after 120 degrees, a benzene ring after 180. A linear atom (a nitrile's, an alkyne's) has no torsion about its bonds: three
    atoms in a line leave the angle to rounding."""
    from rdkit import Chem

    rank = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    near: list[set[int]] = [set() for _ in range(tm.n_atoms)]
    for i, j, _t in tm.bonds:
        near[i].add(j)
        near[j].add(i)
    out = []
    for j, k, _t in tm.bonds:
        ends = (near[j] - {k}, near[k] - {j})
        linear = any(mol.GetAtomWithIdx(a).GetHybridization() == Chem.HybridizationType.SP for a in (j, k))
        if {j, k} == set(torsion[1:3]) or not all(ends) or linear:
            continue
        same = [len(e) if len({rank[a] for a in e}) == 1 else 1 for e in ends]
        # the most telling neighbour: one that goes on, then the heaviest
        i, m = (max(e, key=lambda a: (len(near[a]) > 1, mol.GetAtomWithIdx(a).GetAtomicNum(), -a)) for e in ends)
        if i != m:
            out.append(((i, j, k, m), 360.0 / math.lcm(*same)))
    return out


def _turned(x: np.ndarray, ref: np.ndarray, watched, elements: Sequence[str]) -> str:
    """The torsion that is in another state in ``x`` than in ``ref``, in words; "" when none is."""
    worst, text = TURNED, ""
    for quad, period in watched:
        a, b = dihedral(x, quad), dihedral(ref, quad)
        d = abs((a - b + period / 2.0) % period - period / 2.0)
        if d > worst:
            worst, text = d, f"{'-'.join(elements[i] for i in quad)} ({'-'.join(map(str, quad))}) at {round(a)}° instead of {round(b)}°"
    return text


def profile(scan: Scan, pset: ParameterSet, full: bool = True, step: float = 15.0, stop: Callable[[], bool] | None = None) -> Profile:
    """The force field of ``pset`` on ``scan``. ``full``: the full circle as well, a point every ``step`` degrees (to the nearest whole
    number of steps). ``ForceFieldError`` when the force field refuses the molecule, ``ProfileStopped`` soon after ``stop()`` is true."""
    if not 1.0 <= step <= 60.0:
        raise ValueError(f"a step of {step:g} degrees: 1 to 60")
    if stop is not None and stop():
        raise ProfileStopped("stopped")
    tm = typed(scan, pset)
    model = GasModel(tm, scan.torsion)
    mol = _molecule(scan.smiles, scan.name)
    angles = [dihedral(x, scan.torsion) for x in scan.xyz]            # the geometry's own, which is within a fraction of a degree of the scan's
    e, xs = model.relax_many(scan.xyz, angles, stop)
    watched = _watched(mol, tm, scan.torsion)
    rms, worst = shape_error(scan.energy, e)
    middle = {frozenset(scan.torsion[1:3])}
    labels = dict.fromkeys(d[4] for d in tm.dihedrals if frozenset(d[1:3]) in middle)
    out: dict = {"moved": tuple(_turned(x, r, watched, scan.elements) for x, r in zip(xs, scan.xyz)), "in_ring": model.in_ring}
    phi, circle = (), ()
    if full and not model.in_ring:
        handed = _handed(mol)
        starts = [xs[int(np.argmin(e))]]
        searched = np.asarray(tm.positions, float)                    # the lowest conformer of the search a run starts from
        double = [(q, period) for q, period in watched if mol.GetBondBetweenAtoms(*q[1:3]).GetBondTypeAsDouble() == 2.0]
        # not when it is another isomer, which a SMILES that leaves E or Z open allows
        if _isomer(_with_geometry(mol, scan.xyz[0])) == _isomer(_with_geometry(mol, searched)) and not _turned(searched, scan.xyz[0], double, scan.elements):
            starts.append(searched)
        ends = set(scan.torsion[1:3])
        beside = [q for q, period in watched if period == 360.0 and ends & set(q[1:3])]
        grid, ce, cx = full_circle(model, starts, step, not handed, beside, stop)
        lowest = float(ce.min())
        signs = (1.0,) if handed else (1.0, -1.0)                     # E(-φ) is E(φ) for the molecule, and the lower one counts
        ask = [(k, s * p) for k, p in enumerate(scan.phi) for s in signs]
        near = [int(np.argmin(np.abs([wrap(g - p) for g in grid]))) for _k, p in ask]
        at, _x = model.relax_many(cx[near], [p for _k, p in ask], stop)
        own = np.full(len(scan.phi), np.inf)
        for (k, p), i, v in zip(ask, near, at):
            own[k] = min(own[k], ce[i] if abs(wrap(grid[i] - p)) < 1e-6 else v)
        phi, circle = (*(float(g) for g in grid), 180.0), tuple(float(v - lowest) for v in (*ce, ce[0]))
        best = cx[int(np.argmin(ce))]
        images = [best] if handed else [best, best * MIRROR]
        lower = float(e.min()) - lowest
        if lower > 0.02 and all(_turned(b, x, watched, scan.elements) for b in images for x in xs):
            ref = xs[int(np.argmin(e))]
            out["own_conformer"] = min((_turned(b, ref, watched, scan.elements) for b in images), key=len)
        out.update(circle_at_reference=tuple(float(v - lowest) for v in own), circle_rms=shape_error(scan.energy, own)[0], own_lower=max(0.0, lower),
                   uneven=None if handed else float(np.abs(ce[1:] - ce[:0:-1]).max()))
    return Profile(pset, label_of(tm, pset), phi, circle, tuple(float(v) for v in e - e.min()), rms, worst, float(np.ptp(e)), float(max(scan.energy)),
                   tuple((str(k), tuple(float(c) for c in tm.dihedral_types[k].coeffs), tm.dihedral_types[k].source) for k in labels), tm, **out)


# ------------------------------------------------------------------------------------------------ for people
def _factor(energy: str) -> float:
    if energy not in (KJ, KCAL):
        raise ValueError(f"energies in {energy!r}: {KJ} or {KCAL}")
    return KJ_PER_KCAL if energy == KJ else 1.0


def terms_text(p: Profile, energy: str = KJ) -> list[tuple[str, str, str]]:
    """(label, values in words, source) of the torsion types about the scanned bond."""
    from .ff_compare import Cell, value_text

    return [(label, value_text(Cell(coeffs, p.tm.dihedral_types[label].style, "", source, 1, label, ()), energy), source) for label, coeffs, source in p.terms]


def remarks(scan: Scan, p: Profile, energy: str = KJ) -> list[str]:
    """What a reader has to know beside the numbers of ``p``, one sentence each; often none."""
    f = _factor(energy)
    out = []
    if moved := [(a, m) for a, m in zip(scan.phi, p.moved) if m]:
        out.append(f"At {', '.join(f'{a:g}°' for a, _m in moved)} the relaxation ended in another conformer than the scan's, so "
                   f"{'this point does' if len(moved) == 1 else 'these points do'} not test the torsion alone: {moved[0][1]}"
                   + (f" at {moved[0][0]:g}°" if len(moved) > 1 else "") + ".")
    if p.in_ring:
        out.append("The bond is in a ring, so there is no full circle.")
    if p.own_conformer:
        out.append(f"The force field's own lowest conformer is not the scan's, and lies {f * p.own_lower:.1f} {energy} lower: {p.own_conformer}. "
                   "The full circle follows that one.")
    elif p.own_lower > 0.1:
        low = p.phi[int(np.argmin(p.energy))]
        out.append(f"The lowest point of the full circle is at {low:.0f}°, {f * p.own_lower:.1f} {energy} below the lowest of the scan's angles.")
    if (p.uneven or 0.0) > 0.1:
        phases = any(phase % 180.0 for t in p.tm.dihedral_types.values() for _n, phase, _k in torsion_series(t.style, t.coeffs))
        why = ("its torsion terms with phase angles make them differ" if phases else "the search found another conformer on one side, so read the higher side with care")
        out.append(f"The energies at +φ and -φ differ by up to {f * p.uneven:.1f} {energy}. For this molecule they should be equal, and {why}.")
    return out


def _cut(text: str, width: int) -> str:
    return text if len(text) <= width else text[:width - 1].rstrip() + "…"


def _column_heads(labels: Sequence[str]) -> list[str]:
    """The labels cut to 40 characters, or in full where two different ones would then look the same."""
    out = [_cut(x, 40) for x in labels]
    return out if len(set(out)) == len(set(labels)) else list(labels)


def heading(scan: Scan) -> str:
    """"A: C-C-C-O in CF3CF2CF2OCF3, the torsion of atoms 1-4-7-10 (counted from 0), 9 points"."""
    n, used = len(scan.phi), sum(scan.in_fit)
    return (f"{scan.name}: {scan.what} in {scan.formula}, the torsion of atoms {'-'.join(map(str, scan.torsion))} (counted from 0), {n} points"
            + (f", {'all' if used == n else used} used in the fit" if used else ", not used in the fit" if scan.use == "test" else ""))


def table_text(scan: Scan, profiles: Sequence[Profile], energy: str = KJ) -> str:
    """The profiles of one scan as text: the energies at the scan's angles, how far they are off, the full circle, and the torsions behind them."""
    f, d = _factor(energy), 1 if energy == KJ else 2
    names = _column_heads([p.set.label for p in profiles])
    widths = [8, *(max(8, len(x)) for x in names)]
    first = 22

    def line(name: str, cells: Sequence[str]) -> str:
        return ("  " + name.ljust(first) + "  ".join(c.rjust(w) for c, w in zip(cells, widths))).rstrip()

    def row(name: str, scan_value: float | None, values: Sequence[float | None], digits: int = d) -> str:
        return line(name, ["" if v is None else f"{f * v:.{digits}f}" for v in (scan_value, *values)])

    out = [heading(scan), "", f"Relaxed from the scan's geometries, {energy}, each column from its own lowest point:", line("angle", ["scan", *names])]
    for k, (a, e) in enumerate(zip(scan.phi, scan.energy)):
        cells = [f"{f * p.at_reference[k]:.{d}f}" + ("*" if p.moved and p.moved[k] else "") for p in profiles]
        out.append(line(f"{a:g}°", [f"{f * e:.{d}f}", *cells]))
    out += [row("highest", max(scan.energy), [p.highest for p in profiles]), row("rms from the scan", None, [p.rms for p in profiles], 2),
            row("largest difference", None, [p.worst for p in profiles], 2),
            "  (rms and largest difference are taken after the column is shifted to fit the scan best, the low energies counting most in that shift)"]
    if any(p.phi for p in profiles):
        out += ["", "The full circle, the lowest energy the force field has at each angle, whatever the conformer:",
                row("highest", None, [max(p.energy) if p.phi else None for p in profiles]), row("rms from the scan", None, [p.circle_rms for p in profiles], 2)]
    if notes := [f"  {p.set.label}: {r}" for p in profiles for r in remarks(scan, p, energy)]:
        out += ["", "Notes" + (" (* marks a point that left the scan's conformer):" if any(any(p.moved) for p in profiles) else ":"), *notes]
    out += ["", "The torsions about this bond:"]
    shown: dict[tuple, str] = {}
    for p in profiles:
        rows = terms_text(p, energy)
        first_with = shown.setdefault(tuple(r[:2] for r in rows), p.set.label)
        out.append(f"  {p.set.label}: {p.label}" + (f", the same as {first_with}" if first_with != p.set.label else ""))
        if first_with != p.set.label:
            continue
        a, b = (max((len(r[k]) for r in rows), default=0) for k in (0, 1))
        out += [f"    {label.ljust(a)}  {value.ljust(b)}  {_cut(source, 90)}".rstrip() for label, value, source in rows]
    return "\n".join(out) + "\n"


def summary_text(items: Sequence[tuple[Scan, Sequence[Profile]]], energy: str = KJ) -> str:
    """Several scans at a glance: the highest energy of each, in the scan and with every parameter set, and how far the set is off."""
    f, d = _factor(energy), 1 if energy == KJ else 2
    labels = list(dict.fromkeys(p.set.label for _s, profiles in items for p in profiles))
    head = ["scan", "torsion", "in the scan", *_column_heads(labels)]
    rows = []
    for s, profiles in items:
        by = {p.set.label: f"{f * p.highest:.{d}f} (rms {f * p.rms:.{d}f})" for p in profiles}
        rows.append([s.name, f"{s.what} in {s.formula}" + ("" if any(s.in_fit) or s.use != "test" else ", not fitted"), f"{f * max(s.energy):.{d}f}",
                     *(by.get(x, "") for x in labels)])
    width = [max(len(r[i]) for r in [head, *rows]) for i in range(len(head))]
    return "\n".join([f"The highest energy at the angles of each scan, {energy}, and how far a parameter set is off (rms):",
                      *("  " + "  ".join(c.ljust(w) if i < 2 else c.rjust(w) for i, (c, w) in enumerate(zip(r, width))).rstrip() for r in [head, *rows])]) + "\n"


def to_json(scan: Scan, profiles: Sequence[Profile]) -> dict:
    """The same as data. Energies in kcal/mol, whatever unit the text has."""
    return {"scan": scan.name, "what": scan.what, "formula": scan.formula, "smiles": scan.smiles, "torsion": list(scan.torsion), "energy_unit": KCAL,
            "phi": list(scan.phi), "energy": list(scan.energy), "in_fit": list(scan.in_fit),
            "profiles": [{"label": p.set.label, "forcefield": p.tm.forcefield, "forcefield_label": p.label, "ether_torsions": p.tm.options.get("ether_torsions", ""),
                          "overrides": sorted(p.tm.overrides), "at_reference": list(p.at_reference), "rms": p.rms,
                          "largest_difference": p.worst, "highest": p.highest, "moved": list(p.moved),
                          "circle": {"phi": list(p.phi), "energy": list(p.energy), "at_reference": list(p.circle_at_reference), "rms": p.circle_rms,
                                     "uneven": p.uneven, "lower_by": p.own_lower, "conformer": p.own_conformer} if p.phi else None,
                          "terms": [{"label": k, "style": p.tm.dihedral_types[k].style, "coeffs": list(c), "source": s} for k, c, s in p.terms],
                          "remarks": remarks(scan, p, KCAL)} for p in profiles]}


#: line colours and dash patterns of the figure, in the order of the parameter sets
LINES = (("#2a78d6", "-"), ("#eb6834", (0, (5, 2))), ("#1baf7a", (0, (6, 2, 1.5, 2))), ("#b36bd4", (0, (1.5, 1.5))),
         ("#c99a00", (0, (8, 3))), ("#d55181", (0, (3, 1.5))))


def _panel(ax, scan: Scan, profiles: Sequence[Profile], energy: str, look: Mapping[str, tuple]) -> None:
    from matplotlib.transforms import ScaledTranslation

    f = _factor(energy)
    phi, e = np.array(scan.phi), f * np.array(scan.energy)
    top = max(4.0 * e.max(), f * 1.0)                                 # a set that goes far beyond the scan leaves the frame, and the key says how far
    for p in profiles:
        color, dash = look[p.set.label]
        high = f * max([*p.energy, *p.at_reference])
        label = f"{p.set.label}: rms {f * p.rms:.{1 if energy == KJ else 2}f} {energy}" + (f", highest {high:.0f}" if high > top else "")
        if p.phi:
            ax.plot(p.phi, f * np.array(p.energy), color=color, ls=dash, lw=1.6, label=label)
        ax.plot(phi, f * np.array(p.at_reference), ls="none", marker="o", ms=4, color=color, label=None if p.phi else label)
    ax.plot(phi, e, "o", ms=6.5, mfc="none", mec="black", mew=1.3, label="scan", zorder=5)
    lows = [0.0, *(f * v for p in profiles for v in p.at_reference)]
    highs = [e.max(), *(f * v for p in profiles for v in (*p.energy, *p.at_reference))]
    ax.set_ylim(min(lows) - 0.05 * min(top, max(highs)), min(top, 1.06 * max(highs)))
    ax.set_xlim(-185, 185)
    ax.set_xticks(range(-180, 181, 60))
    ax.set_title(f"{scan.name}: {scan.what} in {scan.formula}", fontsize=10, loc="left")
    ax.set_xlabel("Torsion angle (degrees)", fontsize=9)
    ax.set_ylabel(f"Energy ({energy})", fontsize=9)
    ax.tick_params(labelsize=8, direction="out")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    under = ax.transAxes + ScaledTranslation(0, -0.42, ax.figure.dpi_scale_trans)       # below the axis label, however high the panel is
    ax.legend(fontsize=8, frameon=False, loc="upper left", bbox_to_anchor=(0, 0), bbox_transform=under, borderaxespad=0, handlelength=2.6)


def need_matplotlib():
    """matplotlib's ``Figure``, or a ``RuntimeError`` that says how to get it. No pyplot: a window may draw from any thread."""
    try:
        from matplotlib.figure import Figure
    except ImportError:
        raise RuntimeError("a figure needs matplotlib, which is not installed: pip install matplotlib") from None
    return Figure


def figures(items: Sequence[tuple[Scan, Sequence[Profile]]], path: str | Path, energy: str = KJ) -> None:
    """One picture with a panel per scan, in the format of ``path``'s ending. Open circles: the scan. Lines: the full circle of each parameter
    set. Dots: the same set relaxed from the scan's geometries, which the rms belongs to. ``RuntimeError`` without matplotlib."""
    figure_of = need_matplotlib()
    items = list(items)
    if not items:
        raise ValueError("no scan to draw")
    labels = dict.fromkeys(p.set.label for _s, profiles in items for p in profiles)
    look = {label: LINES[k % len(LINES)] for k, label in enumerate(labels)}               # the same in every panel, also where a set was refused
    columns = 2 if len(items) == 4 else min(3, len(items))
    rows = math.ceil(len(items) / columns)
    longest = max(len(p) for _s, p in items) + 1
    fig = figure_of(figsize=(4.4 * columns, (3.1 + 0.17 * longest) * rows), layout="constrained")
    axes = fig.subplots(rows, columns, squeeze=False)
    for ax, (scan, profiles) in zip(axes.flat, items):
        _panel(ax, scan, profiles, energy, look)
    for ax in list(axes.flat)[len(items):]:
        ax.axis("off")
    fig.savefig(Path(path).expanduser(), dpi=200)


def figure(scan: Scan, profiles: Sequence[Profile], path: str | Path, energy: str = KJ) -> None:
    """``figures`` for one scan."""
    figures([(scan, profiles)], path, energy)
