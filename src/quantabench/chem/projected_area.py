"""Projected areas of a molecule's van der Waals surface: the shadow it casts on a plane.

Seen along a direction d, each atom's sphere (radius r_i) projects to a disc of radius r_i around the atom's
projection, so the shadow is a union of discs. Its area A(d) is computed exactly, with no grid: the boundary of a
union of discs is made of circle arcs, and Green's theorem turns the area into a sum over the exposed arcs,

    A = 1/2 ∮ (x dy - y dx) = 1/2 Σ_arcs [r² Δθ + r x_c (sin θ2 - sin θ1) - r y_c (cos θ2 - cos θ1)]

Circle i is cut where it crosses another circle, and a piece is exposed when its midpoint lies in no other disc.
A single sphere gives π r² to rounding; two crossing discs give the lens formula.

Orientations. A(d) = A(-d), so directions cover a hemisphere:

- ``mean``: the average of A over ``n_directions`` points of a Fibonacci lattice on the hemisphere (an equal-area
  set, so the plain average is the quadrature). Against 20,000 directions the 128-point mean is within 0.02 % for
  PFOA, PFOS, GenX and perfluoro-n-octane, and within 0.2 % of the exact mean of a two-sphere dumbbell.
- ``min`` and ``max``: the smallest and largest A over the lattice and the three principal axes, then a compass search
  on the sphere from the two best directions of each (eight tilted directions per round, the tilt halved when none is
  better, down to ``SEARCH_TOL_RAD``). The lattice points are about 13° apart. Against 20,000 directions the min and
  max of those molecules agree to 0.1 % (the search finds slightly lower minima than the dense sample).
- ``axis1``, ``axis2``, ``axis3``: A seen along the principal axes of the atom positions (eigenvectors of their
  gyration tensor, not mass-weighted), 1 the longest. ``axis1`` is a rod's end-on view, ``axis3`` the face-on view
  of a flat molecule.

A union of spheres does not cast the shadow of its convex hull (two overlapping spheres leave a waist), so Cauchy's
formula (mean shadow = convex area / 4) is no check here. Cost: about 0.05-0.1 s per conformer of a PFAS of 20-30
atoms.

Radii are the run's (``descriptors.SurfaceOptions``: Bondi by default, Settings > Surfaces & radii), with no probe.
"""

from __future__ import annotations

import numpy as np

#: Directions on the hemisphere for the mean and the starting points of the min and max searches.
N_DIRECTIONS = 128

#: The min and max searches stop when their step is below this angle (rad, about 0.06°). Near a smooth extremum the
#: area changes with the square of the angle; at a cusp (atoms that line up exactly, in symmetric molecules) it
#: changes linearly, and the error left there is about 0.01 % (SF6's minimum down a 2-fold axis).
SEARCH_TOL_RAD = 1e-3

#: Keys of ``projected_areas`` (Å²); the descriptor columns are these with ``_best`` and ``_boltz`` added.
KEYS = ("proj_area_min_A2", "proj_area_max_A2", "proj_area_mean_A2",
        "proj_area_axis1_A2", "proj_area_axis2_A2", "proj_area_axis3_A2")

#: Labels for tables and the monolayer calculator.
LABELS = {
    "proj_area_min_A2": "Projected area, minimum",
    "proj_area_max_A2": "Projected area, maximum",
    "proj_area_mean_A2": "Projected area, mean over orientations",
    "proj_area_axis1_A2": "Projected area along the long principal axis",
    "proj_area_axis2_A2": "Projected area along the middle principal axis",
    "proj_area_axis3_A2": "Projected area along the short principal axis",
}

# elements of one (directions x circles x circles) block, to keep memory near 30 MB
_BLOCK = 1_000_000
# distances and radii closer than this (Å) count as equal
_EPS = 1e-9


def hemisphere_directions(n: int = N_DIRECTIONS) -> np.ndarray:
    """``n`` unit vectors on the hemisphere z > 0 from a Fibonacci lattice (z equally spaced: equal areas)."""
    n = max(1, int(n))
    i = np.arange(n) + 0.5
    z = i / n
    phi = i * np.pi * (3.0 - np.sqrt(5.0))
    s = np.sqrt(1.0 - z * z)
    return np.column_stack([s * np.cos(phi), s * np.sin(phi), z])


def principal_axes(positions) -> np.ndarray:
    """Rows: the principal axes of the atom positions (gyration tensor), the longest first."""
    pos = np.asarray(positions, float).reshape(-1, 3)
    x = pos - pos.mean(0)
    w, v = np.linalg.eigh(x.T @ x)
    return v[:, np.argsort(w)[::-1]].T


def _bases(dirs: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Two unit vectors spanning the plane normal to each direction (rows of ``dirs``)."""
    d = dirs / np.linalg.norm(dirs, axis=1, keepdims=True)
    helper = np.where(np.abs(d[:, :1]) < 0.9, np.array([[1.0, 0.0, 0.0]]), np.array([[0.0, 1.0, 0.0]]))
    u = np.cross(d, helper)
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    return u, np.cross(d, u)


def _union_areas(xy: np.ndarray, r: np.ndarray) -> np.ndarray:
    """Areas (D,) of the unions of discs with centres ``xy`` (D, N, 2) and radii ``r`` (N,).

    Each circle's crossings with the others cut it into pieces; a piece is exposed when no other disc covers it.
    The cover count along a circle comes from the sorted crossing angles (+1 where a covering arc starts, -1 where
    it ends), so the cost is O(D N m log m) for m crossing circles."""
    n_dir, n = xy.shape[:2]
    disc = np.pi * r * r
    if n == 1:
        return np.full(n_dir, disc[0])
    diff = xy[:, None, :, :] - xy[:, :, None, :]                 # [k, i, j] = c_j - c_i
    dist = np.hypot(diff[..., 0], diff[..., 1])
    ri, rj = r[:, None], r[None, :]
    idx = np.arange(n)
    other = idx[None, :] != idx[:, None]
    same = (dist <= _EPS) & (np.abs(ri - rj) <= _EPS)
    # circle i inside disc j hides all of it (of two identical circles the one with the lower index stays)
    hidden = ((dist + ri <= rj + _EPS) & other & ~(same & (idx[None, :] > idx[:, None]))).any(-1)
    cross = (dist < ri + rj - _EPS) & (dist > np.abs(ri - rj) + _EPS)
    m = int(cross.sum(-1).max())
    if m == 0:
        return np.where(hidden, 0.0, disc[None, :]).sum(-1)
    order = np.argsort(~cross, axis=-1, kind="stable")[..., :m]   # the crossing circles first

    def take(a):
        return np.take_along_axis(a, order, axis=-1)

    cr, d, rr = take(cross), take(dist), r[order]
    r_i = r[None, :, None]
    with np.errstate(invalid="ignore", divide="ignore"):
        cos_al = np.where(cr, (r_i * r_i + d * d - rr * rr) / (2.0 * r_i * d), 1.0)
    alpha = np.arccos(np.clip(cos_al, -1.0, 1.0))
    phi = np.arctan2(take(diff[..., 1]), take(diff[..., 0]))
    two_pi = 2.0 * np.pi
    start = np.mod(phi - alpha, two_pi)
    end = np.mod(phi + alpha, two_pi)
    c0 = (cr & (start > end)).sum(-1)                             # arcs that cover angle 0 (they wrap around)
    ang = np.concatenate([np.where(cr, start, two_pi), np.where(cr, end, two_pi)], axis=-1)
    sgn = np.concatenate([cr.astype(np.int64), -cr.astype(np.int64)], axis=-1)
    o = np.argsort(ang, axis=-1, kind="stable")
    ang = np.take_along_axis(ang, o, axis=-1)
    sgn = np.take_along_axis(sgn, o, axis=-1)
    zero = np.zeros(ang.shape[:2] + (1,))
    cover = c0[..., None] + np.concatenate([zero.astype(np.int64), np.cumsum(sgn, axis=-1)], axis=-1)
    # pieces k = 0 .. 2m of each circle run from cut k to cut k + 1, the cuts being 0, the sorted angles and 2π
    a = np.concatenate([zero, ang], axis=-1)
    b = np.concatenate([ang, zero + two_pi], axis=-1)
    sin_c, cos_c = np.sin(ang), np.cos(ang)
    sin_a, sin_b = np.concatenate([zero, sin_c], axis=-1), np.concatenate([sin_c, zero], axis=-1)
    cos_a, cos_b = np.concatenate([zero + 1.0, cos_c], axis=-1), np.concatenate([cos_c, zero + 1.0], axis=-1)
    exposed = (cover == 0) & (b > a) & ~hidden[..., None]
    cx, cy = xy[..., 0][..., None], xy[..., 1][..., None]
    piece = r_i * r_i * (b - a) + r_i * cx * (sin_b - sin_a) - r_i * cy * (cos_b - cos_a)
    return 0.5 * np.where(exposed, piece, 0.0).sum(axis=(1, 2))


def areas(positions, radii, directions) -> np.ndarray:
    """Projected areas (Å²) of the spheres ``positions`` (N, 3), ``radii`` (N,) seen along each of ``directions``."""
    pos = np.asarray(positions, float).reshape(-1, 3)
    r = np.asarray(radii, float).reshape(-1)
    dirs = np.atleast_2d(np.asarray(directions, float))
    if not len(r):
        return np.zeros(len(dirs))
    pos = pos - pos.mean(0)
    u, v = _bases(dirs)
    step = max(1, _BLOCK // (len(r) * len(r)))
    out = np.empty(len(dirs))
    for k in range(0, len(dirs), step):
        xy = np.stack([pos @ u[k:k + step].T, pos @ v[k:k + step].T], axis=-1).transpose(1, 0, 2)
        out[k:k + step] = _union_areas(xy, r)
    return out


def _search(pos, r, starts: np.ndarray, values: np.ndarray, signs: np.ndarray, step: float = 0.1,
            tol: float = SEARCH_TOL_RAD, max_rounds: int = 40) -> np.ndarray:
    """Compass search on the sphere from each of ``starts`` (S, 3): every round tries 8 directions tilted by
    ``step`` around the current one, the ring turned a little each round (all starts in one ``areas`` call), moves to
    the best if it improves and halves the step if not, until the step is below ``tol`` (rad). ``signs`` +1 looks
    for a minimum, -1 for a maximum. Returns the final areas (S,)."""
    cur, val = np.array(starts, float), np.array(values, float)
    steps = np.full(len(cur), float(step))
    for n in range(max_rounds):
        live = steps >= tol
        if not live.any():
            break
        psi = (np.arange(8) + 0.381966 * n) * (np.pi / 4)     # the ring turns each round: no valley stays between
        u, v = _bases(cur[live])
        t = np.tan(steps[live])[:, None, None]
        cand = cur[live][:, None, :] + t * (np.cos(psi)[None, :, None] * u[:, None, :]
                                            + np.sin(psi)[None, :, None] * v[:, None, :])
        cand /= np.linalg.norm(cand, axis=-1, keepdims=True)
        got = areas(pos, r, cand.reshape(-1, 3)).reshape(-1, 8)
        sg = signs[live][:, None]
        k = np.argmin(sg * got, axis=1)
        best = got[np.arange(len(k)), k]
        better = sg[:, 0] * best < sg[:, 0] * val[live] - 1e-12
        rows = np.flatnonzero(live)
        cur[rows[better]] = cand[better, k[better]]
        val[rows[better]] = best[better]
        steps[rows[~better]] *= 0.5
    return val


def projected_areas(positions, radii, n_directions: int = N_DIRECTIONS, refine: bool = True) -> dict:
    """``proj_area_min_A2``, ``_max_``, ``_mean_``, ``_axis1_``, ``_axis2_``, ``_axis3_`` (Å²) of one conformer
    (module docstring). ``refine=False`` keeps the sampled min and max."""
    pos = np.asarray(positions, float).reshape(-1, 3)
    r = np.asarray(radii, float).reshape(-1)
    if not len(r):
        return dict.fromkeys(KEYS, 0.0)
    lattice = hemisphere_directions(n_directions)
    axes = principal_axes(pos)
    dirs = np.vstack([lattice, axes])
    a = areas(pos, r, dirs)
    lo, hi = float(a.min()), float(a.max())
    if refine and len(r) > 1:
        k = np.concatenate([np.argsort(a)[:2], np.argsort(-a)[:2]])
        found = _search(pos, r, dirs[k], a[k], np.array([1.0, 1.0, -1.0, -1.0]))
        lo, hi = min(lo, float(found[:2].min())), max(hi, float(found[2:].max()))
    ax = a[len(lattice):]
    return {"proj_area_min_A2": lo, "proj_area_max_A2": hi, "proj_area_mean_A2": float(a[:len(lattice)].mean()),
            "proj_area_axis1_A2": float(ax[0]), "proj_area_axis2_A2": float(ax[1]), "proj_area_axis3_A2": float(ax[2])}
