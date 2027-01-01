"""What all the bulk-liquid runs of a refit say together: a surrogate of the simulations, and the force field that fits best (FF-3;
``md ff-surrogate``).

``md.reweight`` looks at one round: straight lines from the newest runs, and a step. A refit leaves more behind: every run with
other parameters, also the ones that missed, says what the density and the heat of vaporization are at one point of the parameters'
space, and with saved frames also how fast they change there. This module learns both properties of every liquid from all of these
runs and searches for the parameters in what it has learned.

* **The surrogate** is a Gaussian process per liquid and property (``fit``): a straight line whose slopes the runs decide, plus a smooth
  deviation from it. It takes values and slopes, each with its statistical error, and gives a value with an error anywhere
  (Befort 2021 and Carlozo 2026 do this without the slopes). Parameters are counted in the prior widths of ``md.reweight.PRIOR``,
  from the force field without overrides.
* **The cross-check** (``left_out``): every run predicted from the others. A surrogate that fails it is not to be used, and the
  report says so.
* **The best force field** (``best``): the smallest expected Σ((y − measured)/tolerance)² + Σ x², shared by all the liquids. The
  expectation counts the surrogate's own error, so it does not wander off to where nothing has been run.
* **The runs to do next** (``proposals``): the best set first; then sets that could still be better given the surrogate's error
  there, each time as if the one before had come out as expected.
"""

from __future__ import annotations

import itertools
import json
import math
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from . import basis_sums as B
from . import bulk_analysis as A
from . import reweight as R
from . import ring_types as RT
from .forcefield import (
    ETHER_BACKENDS,
    OPLS_BACKENDS,
    ForceFieldError,
    TypedMolecule,
    recorded_ether_torsions,
    type_molecule,
)

Parameter = R.Parameter
PROPERTIES = R.PROPERTIES
#: a run's error is taken as at least this, a fraction of the density and kJ/mol: blocks of a short run see too little of it
FLOOR = {"density": 0.0005, "dHvap": 0.05}
#: one unit of each property in the kernel: 1 % of the density, 1 kJ/mol
UNIT = {"density": 0.01, "dHvap": 1.0}
#: the straight line's prior: the value and each slope per prior width, in units
LEVEL, SLOPE = 30.0, 10.0
#: what the deviation from the line may be: its size in units and its length in prior widths, with log-normal priors
SIZES, LENGTHS = np.geomspace(0.05, 12.0, 14), np.geomspace(1.0, 12.0, 9)
SIZE_PRIOR, LENGTH_PRIOR = (1.0, 1.2), (4.0, 0.6)
MAX_MOVE = 3.0
SAME = 1e-6


class SurrogateError(R.ReweightError):
    """Runs that cannot be learned from together."""


# ------------------------------------------------------------------------------------------------ the runs
@dataclass
class Run:
    """One finished bulk-liquid run: its force field, its values, and its slopes where it kept frames."""

    name: str
    tm: TypedMolecule
    temperature: float
    values: dict[str, float]
    errors: dict[str, float]
    measured: dict[str, float] = field(default_factory=dict)
    slopes: Callable[[Sequence[Parameter]], dict] | None = None        # {parameter: (slope, error) by property}
    protocol: str = ""

    @property
    def liquid(self) -> str:
        return f"{self.tm.name}" + ("" if abs(self.temperature - 298.15) < 0.2 else f" at {self.temperature:g} K")

    @property
    def key(self) -> tuple[str, float]:
        return self.tm.smiles, round(self.temperature, 1)


def read(folder: str | Path, *, jobs: int = 1, stride: int = 1, progress=None, force: bool = False, ring_types: bool = False) -> Run:
    """A folder of ``md bulk-liquid``: with its slopes when it has frames (``--frames-ps``), its averages otherwise. ``ring_types``:
    as ``reweight.load``."""
    folder = Path(folder)
    tm, meta = B._load(folder, ring_types)
    cfg = meta.get("config") or {}
    protocol = f"{cfg.get('long_range')}, {float(cfg.get('cutoff') or 0):g} Å"
    if (folder / B.LIQUID_FRAMES).is_file():
        data = R.load(folder, jobs=jobs, stride=stride, progress=progress, force=force, ring_types=ring_types)

        def slopes(params):
            return {g.parameter: (g.slope, g.error) for g in R.gradients(data, params)}

        return Run(data.name, data.tm, data.temperature, data.values, data.errors, data.measured, slopes, protocol)
    r = A.analyze(folder)
    values, errors = {"density": r["density_g_cm3"]}, {"density": r["density_se"]}
    if "dHvap_kJ_mol" in r:
        values["dHvap"], errors["dHvap"] = r["dHvap_kJ_mol"], r["dHvap_se"]
    ref = r.get("reference") or {}
    return Run(folder.resolve().name, tm, r["temperature_K"], values, errors,
               {k: float(ref[k]["measured"]) for k in PROPERTIES if ref.get(k)}, None, protocol)


def plain(runs: Sequence[Run]) -> TypedMolecule:
    """The molecule of ``runs`` as the force field gives it, without overrides: typed again, or taken from a run that has none."""
    for r in runs:
        if not r.tm.overrides:
            return r.tm
    tm = runs[0].tm
    if tm.forcefield in OPLS_BACKENDS:
        kw = {"fccf_torsion": tm.options["fccf_torsion"]} if tm.options.get("fccf_torsion") else {}
        if tm.forcefield in ETHER_BACKENDS and (ether := recorded_ether_torsions(tm)):
            kw["ether_torsions"] = ether                        # the set the runs had, not today's default
        if tm.forcefield == "oplsaa-any":                       # the same charge scheme again (md.ff_any)
            kw["charges"] = (tm.options.get("charges") or {}).get("requested", "auto")
        try:
            new = type_molecule(tm.smiles, tm.name, tm.forcefield, **kw)
        except ForceFieldError as exc:
            raise SurrogateError(f"{runs[0].name}: {exc}") from exc
        if RT.has(tm):
            RT.split(new)
        same_q = (new.options.get("charges") or {}).get("label") == (tm.options.get("charges") or {}).get("label")
        if new.elements == tm.elements and new.atom_types == tm.atom_types and same_q:
            return new
    raise SurrogateError(f"{runs[0].name}: all runs of {tm.name} have overrides, and its force field cannot be typed again here. Add one "
                         "run without overrides")


def differences(base: TypedMolecule, tm: TypedMolecule) -> dict[Parameter, float]:
    """The parameters in which ``tm`` differs from ``base``, with ``tm``'s values (a charge: what is moved along a kind of bond)."""
    if base.atom_types != tm.atom_types:
        raise SurrogateError(f"{tm.name}: two runs give its atoms different types")
    params = R.parameters(base)
    out = {}
    for p in params:
        if p.kind != "charge":
            a, b = p.value(base), p.value(tm)
            if abs(a - b) > SAME * max(1.0, abs(a)):
                out[p] = b
    dq = np.array(tm.charges, float) - np.array(base.charges, float)
    if np.abs(dq).max() > 1e-5:
        along = [p for p in params if p.kind == "charge"]
        cols = np.array([np.array(R.changed(base, {p: 0.01}).charges) - np.array(base.charges) for p in along]).T / 0.01
        found = None
        for n in range(1, min(3, len(along)) + 1):                   # the fewest kinds of bond that explain the charges
            for pick in itertools.combinations(range(len(along)), n):
                x, *_ = np.linalg.lstsq(cols[:, pick], dq, rcond=None)
                miss = np.abs(cols[:, pick] @ x - dq).max()
                if miss < 2e-4 and (found is None or miss < found[0] - 1e-6):
                    found = (miss, pick, x)
            if found:
                break
        if not found:
            raise SurrogateError(f"{tm.name}: the changed charges are not a move along up to three kinds of bond" + (
                ". With ring types a charge moves along every C-F bond of a ring alike, which changes a CF2 twice as much as a CF. A run that "
                "changed only one of them, or both by the same amount, cannot go together with the others"
                if any(RT.is_ring_type(t) and abs(x) > 1e-5 for t, x in zip(base.atom_types, dq)) else ""))
        out.update({along[i]: float(x) for i, x in zip(found[1], found[2]) if abs(x) > 1e-5})
    return out


@dataclass
class Space:
    """The parameters that are searched, each from the force field's value in steps of its prior width."""

    parameters: list[Parameter]
    base: np.ndarray
    width: np.ndarray

    def x(self, values: Mapping[Parameter, float]) -> np.ndarray:
        return np.array([(values.get(p, b) - b) / w for p, b, w in zip(self.parameters, self.base, self.width)])

    def values(self, x: np.ndarray) -> dict[Parameter, float]:
        return {p: float(b + w * v) for p, b, w, v in zip(self.parameters, self.base, self.width, x)}


# ------------------------------------------------------------------------------------------------ the Gaussian process
@dataclass
class Data:
    """What one liquid's runs say about one property, in the kernel's units: values ``y`` at ``x``, slopes ``g`` (nan: none)."""

    x: np.ndarray                                                     # (runs, parameters)
    y: np.ndarray
    ey: np.ndarray
    g: np.ndarray                                                     # (runs, parameters)
    eg: np.ndarray

    def without(self, i: int) -> Data:
        k = np.arange(len(self.y)) != i
        return Data(self.x[k], self.y[k], self.ey[k], self.g[k], self.eg[k])

    def plus(self, x: np.ndarray, y: float, ey: float) -> Data:
        nan = np.full((1, self.x.shape[1]), np.nan)
        return Data(np.vstack([self.x, x]), np.append(self.y, y), np.append(self.ey, ey), np.vstack([self.g, nan]),
                    np.vstack([self.eg, nan]))


def _kernel(a: np.ndarray, b: np.ndarray, size: float, length: float, da: bool, db: bool) -> np.ndarray:
    """Covariances between the property (and with ``da``, ``db`` its slopes) at the rows of ``a`` and ``b``; the slopes follow the
    values, run by run."""
    n, m, d = len(a), len(b), a.shape[1]
    diff = a[:, None, :] - b[None, :, :]
    s = size**2 * np.exp(-0.5 * (diff**2).sum(axis=2) / length**2)
    top = LEVEL**2 + SLOPE**2 * a @ b.T + s
    if not da and not db:
        return top
    out = np.zeros((n * (1 + d * da), m * (1 + d * db)))
    out[:n, :m] = top
    if db:                                                            # value of a, slope at b
        out[:n, m:] = (SLOPE**2 * a[:, None, :] + s[:, :, None] * diff / length**2).reshape(n, m * d)
    if da:
        out[n:, :m] = (SLOPE**2 * b[None, :, :] - s[:, :, None] * diff / length**2).transpose(0, 2, 1).reshape(n * d, m)
    if da and db:
        eye = np.eye(d)
        both = (SLOPE**2 * eye + s[:, :, None, None] * (eye / length**2 - diff[:, :, :, None] * diff[:, :, None, :] / length**4))
        out[n:, m:] = both.transpose(0, 2, 1, 3).reshape(n * d, m * d)
    return out


@dataclass
class Process:
    """A fitted Gaussian process of one property of one liquid."""

    data: Data
    centre: float
    size: float
    length: float
    keep: np.ndarray = field(repr=False, default=None)
    chol: np.ndarray = field(repr=False, default=None)
    alpha: np.ndarray = field(repr=False, default=None)
    evidence: float = 0.0

    def __post_init__(self) -> None:
        d = self.data
        obs = np.concatenate([d.y - self.centre, d.g.ravel()])
        err = np.concatenate([d.ey, d.eg.ravel()])
        self.keep = np.isfinite(obs) & np.isfinite(err)
        k = _kernel(d.x, d.x, self.size, self.length, True, True)[np.ix_(self.keep, self.keep)]
        k[np.diag_indices_from(k)] += err[self.keep] ** 2 + 1e-9
        self.chol = np.linalg.cholesky(k)
        z = np.linalg.solve(self.chol, obs[self.keep])
        self.alpha = np.linalg.solve(self.chol.T, z)
        self.evidence = float(-0.5 * z @ z - np.log(np.diag(self.chol)).sum())

    def at(self, x: np.ndarray) -> tuple[float, float]:
        """(value, standard error) at ``x``, in the kernel's units."""
        x = np.atleast_2d(x)
        k = _kernel(x, self.data.x, self.size, self.length, False, True)[:, self.keep]
        v = np.linalg.solve(self.chol, k.T)
        var = _kernel(x, x, self.size, self.length, False, False)[0, 0] - float((v**2).sum())
        return float(self.centre + (k @ self.alpha)[0]), math.sqrt(max(var, 0.0))


def _process(data: Data, size: float | None = None, length: float | None = None) -> Process:
    """The Gaussian process of ``data``; without ``size`` and ``length`` those that explain it best (the evidence times the priors)."""
    centre = float(np.average(data.y, weights=1.0 / data.ey**2))
    if size is not None:
        return Process(data, centre, size, length)

    def score(p: Process) -> float:
        a = (math.log(p.size / SIZE_PRIOR[0]) / SIZE_PRIOR[1]) ** 2 + (math.log(p.length / LENGTH_PRIOR[0]) / LENGTH_PRIOR[1]) ** 2
        return p.evidence - 0.5 * a

    return max((Process(data, centre, float(s), float(w)) for s in SIZES for w in LENGTHS), key=score)


# ------------------------------------------------------------------------------------------------ all the liquids
@dataclass
class Liquid:
    """One liquid at one temperature: its runs and a surrogate per property."""

    name: str
    base: TypedMolecule
    runs: list[Run]
    mine: np.ndarray                                                  # which of the space's parameters it has
    processes: dict[str, Process]
    unit: dict[str, float]
    measured: dict[str, float]

    def at(self, x: np.ndarray) -> dict[str, tuple[float, float]]:
        out = {}
        for k, p in self.processes.items():
            y, e = p.at(np.asarray(x)[self.mine])
            out[k] = (y * self.unit[k], e * self.unit[k])
        return out


@dataclass
class Surrogate:
    space: Space
    liquids: list[Liquid]
    tolerance: dict[str, float]
    fixed: dict[Parameter, float]                                     # overridden in every run alike, and not searched
    notes: list[str] = field(default_factory=list)

    def scale(self, liquid: Liquid, prop: str) -> float:
        t = self.tolerance[prop]
        return t * liquid.measured[prop] if prop == "density" else t

    def misfit(self, x: np.ndarray, bold: float = 0.0) -> float:
        """The expected Σ((y − measured)/tolerance)² at ``x``; ``bold`` > 0: what it would be if the surrogate erred to our advantage
        by that many of its standard errors."""
        total = 0.0
        for q in self.liquids:
            for k, (y, e) in q.at(x).items():
                if k in q.measured:
                    s, d = self.scale(q, k), y - q.measured[k]
                    total += (max(0.0, abs(d) - bold * e) / s) ** 2 + (0.0 if bold else (e / s) ** 2)
        return total


def build(runs: Sequence[Run], patterns: Sequence[str] = (), *, priors: Mapping[str, float] | None = None,
          tolerance: Mapping[str, float] | None = None) -> Surrogate:
    """The surrogate of ``runs``. The parameters are those that differ among the runs, or the ones ``patterns`` names (those that differ
    must be among them, and the others need runs with frames)."""
    if not runs:
        raise SurrogateError("no runs")
    groups: dict[tuple, list[Run]] = {}
    for r in runs:
        groups.setdefault(r.key, []).append(r)
    if why := R.mixed_ether_torsions(runs):
        raise SurrogateError(why)
    notes = []
    if len({r.protocol for r in runs}) > 1:
        notes.append("The runs differ in their cutoff or their long-range part (" + "; ".join(sorted({r.protocol for r in runs}))
                     + "). Their densities differ for that reason too.")
    bases = {k: plain(g) for k, g in groups.items()}
    diffs = {id(r): differences(bases[r.key], r.tm) for r in runs}
    every: list[Parameter] = []
    for b in bases.values():
        every += [p for p in R.parameters(b) if p not in every]
    vary, fixed = [], {}
    for p in every:
        seen = [diffs[id(r)].get(p, p.value(bases[r.key])) for r in runs if p in set(R.parameters(bases[r.key]))]
        if max(seen) - min(seen) > SAME * max(1.0, abs(seen[0])):
            vary.append(p)
        elif any(p in diffs[id(r)] for r in runs):
            fixed[p] = seen[0]
    chosen = R.select(every, patterns) if patterns else vary
    if not chosen:
        raise SurrogateError("the runs all have the same force field: name the parameters to learn (--params), from runs with frames")
    if lost := [p.name for p in vary if p not in chosen]:
        raise SurrogateError(f"the runs also differ in {', '.join(lost)}: add them to --params")
    fixed = {p: v for p, v in fixed.items() if p not in chosen}
    bases = {k: R.changed(b, {p: v for p, v in fixed.items() if p in set(R.parameters(b))}) if fixed else b for k, b in bases.items()}
    table = {**R.PRIOR, **(priors or {})}
    base, width = np.zeros(len(chosen)), np.zeros(len(chosen))
    for i, p in enumerate(chosen):
        have = [b for b in bases.values() if p in set(R.parameters(b))]
        v = [p.value(b) for b in have]
        if max(v) - min(v) > SAME * max(1.0, abs(v[0])):
            raise SurrogateError(f"{p.name} is {min(v):g} in one liquid's force field and {max(v):g} in another's: it cannot be shared")
        base[i], width[i] = v[0], p.step(have[0], table)
        if not width[i] > 0:
            raise SurrogateError(f"{p.name}: a prior width of 0")
    space = Space(chosen, base, width)
    liquids = []
    for key, group in groups.items():
        have = set(R.parameters(bases[key]))
        mine = np.array([p in have for p in chosen])
        own = [p for p in chosen if p in have]
        measured = {}
        for r in group:
            for k, v in r.measured.items():
                if abs(measured.setdefault(k, v) - v) > 1e-9:
                    raise SurrogateError(f"{group[0].liquid}: its runs name two measured values of the {k}")
        xs = np.array([space.x({**diffs[id(r)]})[mine] for r in group])
        slopes = [r.slopes(own) if r.slopes and own else {} for r in group]
        props, units = {}, {}
        for k in PROPERTIES:
            use = [i for i, r in enumerate(group) if k in r.values]
            if not use:
                continue
            mean = float(np.mean([group[i].values[k] for i in use]))
            u = units[k] = UNIT[k] * (mean if k == "density" else 1.0)
            floor = FLOOR[k] * (mean if k == "density" else 1.0)
            w = width[mine]
            g, eg = np.full((len(use), len(own)), np.nan), np.full((len(use), len(own)), np.nan)
            for a, i in enumerate(use):
                for j, p in enumerate(own):
                    if p in slopes[i] and k in slopes[i][p][0]:
                        g[a, j], eg[a, j] = slopes[i][p][0][k] * w[j] / u, max(slopes[i][p][1][k] * w[j], 0.2 * floor) / u
            data = Data(xs[use], np.array([group[i].values[k] for i in use]) / u,
                        np.array([max(group[i].errors[k], floor) for i in use]) / u, g, eg)
            props[k] = _process(data)
        liquids.append(Liquid(group[0].liquid, bases[key], group, mine, props, units, measured))
    if not any(k in q.processes for q in liquids for k in q.measured):
        notes.append("No run names a measured density or heat of vaporization (md bulk-liquid --density-ref, --dhvap-ref, --refs measured), so "
                     "there is nothing to fit to.")
    return Surrogate(space, liquids, {**R.TOLERANCE, **(tolerance or {})}, fixed, notes)


# ------------------------------------------------------------------------------------------------ the cross-check
def left_out(s: Surrogate) -> list[dict]:
    """Every run's values predicted from the other runs of its liquid (with the same size and length of the deviation)."""
    rows = []
    for q in s.liquids:
        for k, p in q.processes.items():
            use = [r for r in q.runs if k in r.values]
            if len(use) < 2:
                continue
            for i, r in enumerate(use):
                rest = p.data.without(i)
                slopes = int(np.isfinite(rest.g).any(axis=1).sum())
                y, e = _process(rest, p.size, p.length).at(p.data.x[i])
                ey = float(p.data.ey[i])
                rows.append({"liquid": q.name, "run": r.name, "property": k, "simulated": r.values[k], "error": ey * q.unit[k],
                             "predicted": y * q.unit[k], "predicted_error": e * q.unit[k], "from": len(use) - 1, "with_slopes": slopes,
                             "z": (y - float(p.data.y[i])) / math.hypot(e, ey)})
    return rows


def verdict(s: Surrogate, rows: Sequence[Mapping]) -> tuple[bool, str]:
    """Is the surrogate good enough to search in? Judged by its misses, in units of the fit's tolerance."""
    if not rows:
        return False, "Every liquid has one run only, so nothing checks the surrogate: it is a straight line."
    miss = []
    for r in rows:
        tol = s.tolerance[r["property"]] * (r["simulated"] if r["property"] == "density" else 1.0)
        miss.append((r["predicted"] - r["simulated"]) / math.hypot(tol, r["error"]))
    far = float(np.sqrt(np.mean(np.square(miss))))
    z = float(np.sqrt(np.mean(np.square([r["z"] for r in rows]))))
    text = f"Left out one at a time, the runs come back within {far:.1f} times the fit's tolerance (root mean square)"
    if far > 2.0:
        return False, text + ". That is too far to search in: more runs near the best set, or fewer parameters."
    if z > 2.0:
        return True, text + f", but {z:.1f} times further off than the surrogate claims: its errors are too small."
    return True, text + ", as the surrogate's own errors say."


# ------------------------------------------------------------------------------------------------ the search
def _minimum(f, starts: Sequence[np.ndarray], bound: np.ndarray) -> np.ndarray:
    from scipy.optimize import minimize

    found = [minimize(f, np.clip(x, -bound, bound), method="L-BFGS-B", bounds=[(-b, b) for b in bound]) for x in starts]
    return min(found, key=lambda r: r.fun).x


def reach(s: Surrogate, max_move: float | None = None) -> np.ndarray:
    """How far each parameter may go, in prior widths: ``max_move``, by default ``MAX_MOVE`` or as far as a run has been."""
    d = len(s.space.parameters)
    if max_move is not None:
        return np.full(d, float(max_move))
    return np.maximum(MAX_MOVE, np.abs(np.array(_done(s))).max(axis=0))


def _done(s: Surrogate) -> list[np.ndarray]:
    """The force field and the runs, as points of the space."""
    d = len(s.space.parameters)
    out = [np.zeros(d)]
    for q in s.liquids:
        for p in q.processes.values():
            for row in p.data.x:
                x = np.zeros(d)
                x[q.mine] = row
                out.append(x)
    return [np.array(x) for x in dict.fromkeys(tuple(np.round(x, 6)) for x in out)]


def _starts(s: Surrogate, bound: np.ndarray, n: int = 12) -> list[np.ndarray]:
    rng = np.random.default_rng(7)
    return _done(s) + [0.7 * bound * rng.uniform(-1.0, 1.0, len(bound)) for _ in range(n)]


@dataclass
class Best:
    x: np.ndarray
    error: np.ndarray                                                 # per parameter, in prior widths
    misfit: tuple[float, float]                                       # expected, at the force field and here
    edge: list[Parameter]                                             # parameters that ended at the largest move allowed


def best(s: Surrogate, max_move: float | None = None) -> Best:
    """The parameters with the smallest expected misfit, held to the force field by the priors."""
    if not any(k in q.processes for q in s.liquids for k in q.measured):
        raise SurrogateError(s.notes[-1])

    def f(x: np.ndarray) -> float:
        return s.misfit(x) + float(x @ x)

    bound = reach(s, max_move)
    x = _minimum(f, _starts(s, bound), bound)
    d, h = len(x), 0.05
    hess = np.zeros((d, d))
    for i in range(d):
        for j in range(i, d):
            a, b = np.eye(d)[i] * h, np.eye(d)[j] * h
            hess[i, j] = hess[j, i] = (f(x + a + b) - f(x + a - b) - f(x - a + b) + f(x - a - b)) / (4 * h * h)
    w, v = np.linalg.eigh(hess / 2.0)                                 # f is a sum of squares: half its curvature is the inverse variance
    cov = (v / np.maximum(w, 0.5)) @ v.T
    edge = [p for p, a, m in zip(s.space.parameters, x, bound) if abs(a) > m * 0.999]
    return Best(x, np.sqrt(np.diag(cov)), (s.misfit(np.zeros(d)), s.misfit(x)), edge)


def proposals(s: Surrogate, b: Best, n: int, max_move: float | None = None, bold: float = 1.5, apart: float = 0.4) -> list[np.ndarray]:
    """``n`` sets to run next: the best one, then the most promising ones given the surrogate's error, at least ``apart`` prior widths from
    every run and from each other."""
    out, bound = [b.x], reach(s, max_move)
    now = s
    while len(out) < n:
        x = out[-1]
        liquids = []
        for q in now.liquids:
            procs = {}
            for k, p in q.processes.items():
                y, _e = p.at(x[q.mine])
                procs[k] = _process(p.data.plus(x[q.mine], y, float(np.median(p.data.ey))), p.size, p.length)
            liquids.append(Liquid(q.name, q.base, q.runs, q.mine, procs, q.unit, q.measured))
        now = Surrogate(s.space, liquids, s.tolerance, s.fixed, s.notes)
        done = _done(now)

        def f(x, now=now, done=done) -> float:
            near = min(float(np.linalg.norm(x - p)) for p in done)
            return now.misfit(x, bold) + 0.25 * float(x @ x) + 1e3 * max(0.0, apart - near) ** 2

        out.append(_minimum(f, _starts(now, bound), bound))
    return out


def overrides(q: Liquid, s: Surrogate, x: np.ndarray, source: str) -> dict:
    """The ``--overrides`` of a run of ``q``'s molecule at ``x``, with what all its runs overrode."""
    have = set(R.parameters(q.base))
    return R.next_overrides(SimpleNamespace(tm=q.base), {p: v for p, v in s.space.values(x).items() if p in have}, source)


# ------------------------------------------------------------------------------------------------ the report
def _name(k: str) -> str:
    return "density" if k == "density" else "heat of vaporization"


def _digits(k: str) -> int:
    return 4 if k == "density" else 2


def report(s: Surrogate, rows: Sequence[Mapping], b: Best | None, sets: Sequence[np.ndarray] = (), files: Sequence[str] = ()) -> str:
    n = sum(len(q.runs) for q in s.liquids)
    par = s.space.parameters
    good, text = verdict(s, rows)
    out = [f"# {n} run{'s' * (n != 1)} of {len(s.liquids)} liquid{'s' * (len(s.liquids) != 1)}, and the force field they point to", ""]
    out += [t + "\n" for t in s.notes]
    if b is not None:
        if not good:
            out += ["**Not to be used yet.** " + text, ""]
        out += ["## The best set", "", "| Parameter | Force field | Best | Change |", "|---|---|---|---|"]
        for i, p in enumerate(par):
            v, w, e = s.space.base[i], s.space.width[i], b.error[i]
            to = v + b.x[i] * w
            change = (f"{100 * (to / v - 1):+.1f} ± {100 * e * w / abs(v):.1f} %" if p.kind in ("epsilon", "sigma")
                      else f"{to - v:+.4f} ± {e * w:.4f} {p.unit}")
            out.append(f"| `{p.name}` | {'0' if p.kind == 'charge' else f'{v:.5g}'} | {to:.5g} | {change} |")
        out += ["", "A charge counts what is moved along that kind of bond. ± is what the measured values, the runs' errors and the prior leave open.", "",
                "| Liquid | Property | Measured | Force field | Best set |", "|---|---|---|---|---|"]
        zero = np.zeros(len(par))
        for q in s.liquids:
            a, z = q.at(b.x), q.at(zero)
            for k in q.processes:
                d = _digits(k)
                m = q.measured.get(k)
                out.append(f"| {q.name} | {_name(k)} ({R.UNITS[k]}) | {'' if m is None else f'{m:.{d}f}'} | {z[k][0]:.{d}f} ± {z[k][1]:.{d}f} | "
                           f"{a[k][0]:.{d}f} ± {a[k][1]:.{d}f} |")
        out += ["", f"Misfit (squares over the tolerances): {b.misfit[0]:.1f} with the force field, {b.misfit[1]:.1f} expected with the best set, for "
                f"{sum(k in q.processes for q in s.liquids for k in q.measured)} measured values and {len(par)} parameters."]
        if b.edge:
            out.append(f"{', '.join(f'`{p.name}`' for p in b.edge)} ended at the largest move allowed (--max-move): the measured values pull further "
                       "than a refit should go, which speaks against the form of the force field or the choice of parameters.")
        out.append("")
    if len(sets) > 1:
        out += ["## The runs to do next", "", "| Set | " + " | ".join(f"`{p.name}`" for p in par) + " |", "|---|" + "---|" * len(par)]
        out += [f"| {i}{' (the best)' if i == 1 else ''} | " + " | ".join(f"{v:.5g}" for v in s.space.values(x).values()) + " |"
                for i, x in enumerate(sets, 1)]
        out += ["", "The others are where the surrogate is least sure and could still be wrong in our favour."]
    if files:
        out += ["", "Overrides for `md bulk-liquid --overrides`: " + ", ".join(f"`{f}`" for f in files) + "."]
    out += ["", "## Does the surrogate know the runs it has not seen?", "", text]
    if rows:
        out += ["", "| Liquid | Run | Property | Simulated | From the others |", "|---|---|---|---|---|"]
        for r in rows:
            d = _digits(r["property"])
            out.append(f"| {r['liquid']} | {r['run']} | {_name(r['property'])} | {r['simulated']:.{d}f} ± {r['error']:.{d}f} | "
                       f"{r['predicted']:.{d}f} ± {r['predicted_error']:.{d}f} |")
    slopes = [r.name for q in s.liquids for r in q.runs if r.slopes is None]
    if slopes:
        out += ["", f"Without frames, so without slopes: {', '.join(slopes)}. `--frames-ps 5` in the next runs makes each count for as many runs as there "
                "are parameters."]
    if s.fixed:
        out += ["", "The same in every run, and kept: " + ", ".join(f"`{p.name}` = {v:.5g}" for p, v in s.fixed.items()) + "."]
    return "\n".join(out).replace("\n\n\n", "\n\n") + "\n"


def to_json(s: Surrogate, rows: Sequence[Mapping], b: Best | None, sets: Sequence[np.ndarray] = ()) -> str:
    good, text = verdict(s, rows)
    d: dict = {"parameters": [{"name": p.name, "unit": p.unit, "force_field": float(v), "prior_width": float(w)}
                              for p, v, w in zip(s.space.parameters, s.space.base, s.space.width)],
               "liquids": [{"name": q.name, "smiles": q.base.smiles, "runs": [r.name for r in q.runs], "measured": q.measured,
                            "deviation": {k: {"size": p.size * q.unit[k], "length": p.length} for k, p in q.processes.items()}} for q in s.liquids],
               "cross_check": list(rows), "usable": good, "verdict": text, "notes": s.notes,
               "fixed": {p.name: v for p, v in s.fixed.items()}}
    if b is not None:
        d["best"] = {"values": {p.name: v for p, v in s.space.values(b.x).items()},
                     "errors": {p.name: float(e * w) for p, e, w in zip(s.space.parameters, b.error, s.space.width)},
                     "misfit_force_field": b.misfit[0], "misfit_best": b.misfit[1], "at_the_limit": [p.name for p in b.edge],
                     "expected": {q.name: {k: {"value": y, "error": e} for k, (y, e) in q.at(b.x).items()} for q in s.liquids}}
        d["next"] = [{p.name: v for p, v in s.space.values(x).items()} for x in sets]
    return json.dumps(d, indent=1, ensure_ascii=False)
