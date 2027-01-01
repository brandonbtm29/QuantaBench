"""What a bulk-liquid run says about its force field: how fast the density and the heat of vaporization change with each
parameter, what other values would have given, and the next set to try (FF-3).

One run with saved frames (``md bulk-liquid --frames-ps 5``) holds this information already. ``md.basis_sums`` gives the energy
of every frame with any values of the parameters, and the rest is statistical mechanics:

* **gradients** (``gradients``; ``md ff-gradients``): for a property that averages A(x, λ) in the NPT ensemble,
  d⟨A⟩/dλ = ⟨∂A/∂λ⟩ − β(⟨A ∂U/∂λ⟩ − ⟨A⟩⟨∂U/∂λ⟩). With A the density, and the energies of the liquid and the gas for ΔHvap.
* **reweighting** (``reweight``; ``md ff-reweight``): averages with the weights exp(−β[U(x, λ') − U(x, λ)]) (Zwanzig 1954).
  Exact, but the weights soon fall on a few frames: ``effective`` counts how many are left, and below ``MIN_EFFECTIVE``
  the straight line of the gradients is the number to read.
* **a fit step** (``fit_step``; ``md ff-step``): the change of a few parameters, shared by several liquids, that brings all
  their densities and heats of vaporization closest to the measured ones, held back by a prior width per parameter, as
  ForceBalance does (Wang 2014). It moves each parameter by at most ``max_move`` prior widths and writes the overrides of
  the next run of every liquid: the step comes from straight lines, so the next runs are its test.

Parameters are named by what they are: ``epsilon:TYPE`` (kcal/mol), ``sigma:TYPE`` (Å), ``charge:A/B`` (e, moved from every atom
of type B to every atom of type A bonded to it; the molecule stays neutral by construction), ``V1:LABEL`` to ``V4:LABEL``
(kcal/mol; OPLS torsions) and ``K1:LABEL`` to ``K6:LABEL`` (Fourier torsions). ``epsilon:ring6_C`` and the like are the atoms of a
perfluorinated ring on their own (``md.ring_types``).

Every error is a standard error from a jackknife over ``N_BLOCKS`` blocks of time.
"""

from __future__ import annotations

import copy
import fnmatch
import json
import math
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import basis_sums as B
from . import bulk_analysis as A
from . import ring_types as RT
from .forcefield import ForceFieldError, TypedMolecule, recorded_ether_torsions

N_BLOCKS = 20
MIN_FRAMES = 40
MIN_EFFECTIVE = 50.0
#: the sums' energies may differ from the engine's by this much of the energy's own fluctuation, and at least by this
#: (kcal/mol per molecule; a constant offset does not count)
CHECK_SHARE, CHECK_FLOOR = 0.05, 2e-4
PROPERTIES = ("density", "dHvap")
UNITS = {"density": "g/cm³", "dHvap": "kJ/mol"}
#: the step a table quotes a gradient for: 1 % of ε and σ, 0.01 e, 0.1 kcal/mol
SHOW = {"epsilon": 0.01, "sigma": 0.01, "charge": 0.01, "torsion": 0.1}
#: how far a fit may be expected to move a parameter (a standard deviation): fractions of ε and σ, e, kcal/mol
PRIOR = {"epsilon": 0.10, "sigma": 0.01, "charge": 0.03, "torsion": 0.3}
#: how closely a fit is asked to match, on top of the runs' errors: a fraction of the density, kJ/mol of ΔHvap
TOLERANCE = {"density": 0.005, "dHvap": 0.5}


class ReweightError(ValueError):
    """A folder, a parameter or a target that does not work."""


# ------------------------------------------------------------------------------------------------ parameters
@dataclass(frozen=True)
class Parameter:
    """One number of the force field."""

    kind: str                              # epsilon | sigma | charge | torsion
    target: str                            # the atom type, "A/B", or the torsion's label
    term: int = 0                          # torsions: which V or K
    letter: str = ""                       # torsions: V (OPLS, half the coefficient times 1 ± cos) or K (Fourier)

    @property
    def name(self) -> str:
        return f"{self.letter}{self.term}:{self.target}" if self.kind == "torsion" else f"{self.kind}:{self.target}"

    @property
    def unit(self) -> str:
        return {"epsilon": "kcal/mol", "sigma": "Å", "charge": "e", "torsion": "kcal/mol"}[self.kind]

    def value(self, tm: TypedMolecule) -> float:
        """Its value in ``tm`` (a moved charge: 0, the run's own charges)."""
        if self.kind in ("epsilon", "sigma"):
            return float(getattr(tm.lj_types[self.target], self.kind))
        if self.kind == "charge":
            return 0.0
        return _torsion_terms(tm, self.target).get(self.term, (0.0, 0.0))[0]

    def step(self, tm: TypedMolecule, table: Mapping[str, float]) -> float:
        """``table``'s entry for this kind in the parameter's own unit (ε and σ: a fraction of the value)."""
        s = float(table[self.kind])
        return s * abs(self.value(tm)) if self.kind in ("epsilon", "sigma") else s


def _labels(tm: TypedMolecule) -> list[str]:
    return list(dict.fromkeys(k.split(":")[0] for k in tm.dihedral_types))


def _torsion_terms(tm: TypedMolecule, label: str) -> dict[int, tuple[float, float]]:
    """{n: (coefficient, phase)} of the torsion ``label``."""
    keys = [k for k in tm.dihedral_types if k.split(":")[0] == label]
    if tm.styles.get("dihedral", "opls") == "opls":
        c = tm.dihedral_types[keys[0]].coeffs
        return {n: (float(c[n - 1]), 0.0) for n in range(1, 5)}
    out: dict[int, tuple[float, float]] = {}
    for k in keys:
        c = tm.dihedral_types[k].coeffs
        for t in range(0, len(c), 3):
            n = int(c[t + 1])
            if n in out and out[n][1] != float(c[t + 2]):
                raise ReweightError(f"torsion {label}: two terms with n = {n} and different phases")
            out[n] = (out.get(n, (0.0, 0.0))[0] + float(c[t]), float(c[t + 2]))
    return out


def parameters(tm: TypedMolecule) -> list[Parameter]:
    """Every parameter of ``tm`` that a refit may change: ε and σ of the types that have them, a charge along each kind of
    bond between different types, the torsions' coefficients."""
    out = [Parameter(kind, t) for t in dict.fromkeys(tm.atom_types) if tm.lj_types[t].epsilon > 0
           for kind in ("epsilon", "sigma")]
    pairs = {}
    for i, j, _t in tm.bonds:
        a, b = tm.atom_types[i], tm.atom_types[j]
        if a != b:
            if tm.charges[i] > tm.charges[j]:
                a, b = b, a                                    # to the more negative atom, as a bond's polarity reads
            pairs.setdefault(frozenset((a, b)), (a, b))
    out += [Parameter("charge", f"{a}/{b}") for a, b in pairs.values()]
    opls = tm.styles.get("dihedral", "opls") == "opls"
    for label in _labels(tm):
        terms = range(1, 5) if opls else sorted(n for n in _torsion_terms(tm, label) if n)
        out += [Parameter("torsion", label, n, "V" if opls else "K") for n in terms]
    return out


def select(params: Sequence[Parameter], patterns: Iterable[str]) -> list[Parameter]:
    """The parameters whose names match a pattern (``*`` and ``?`` as in file names); a pattern that matches none is an
    error."""
    out: list[Parameter] = []
    for pat in patterns:
        hit = [p for p in params if fnmatch.fnmatchcase(p.name, pat)]
        if not hit:
            raise ReweightError(f"no parameter {pat!r} (there are: {', '.join(p.name for p in params)})")
        out += [p for p in hit if p not in out]
    return out


def overrides_for(tm: TypedMolecule, changes: Mapping[Parameter, float], source: str = "") -> dict:
    """The ``--overrides`` of ``tm`` with the parameters at the new values of ``changes`` (a charge: how much is moved)."""
    lj: dict[str, dict] = {}
    q = np.array(tm.charges, dtype=float)
    moved = False
    torsions: dict[str, dict[int, float]] = {}
    for p, value in changes.items():
        if p.kind in ("epsilon", "sigma"):
            if p.target not in tm.lj_types or not value > 0:
                raise ReweightError(f"{p.name} = {value:g}: " + ("must be more than 0" if p.target in tm.lj_types else
                                                                  "this molecule has no such type"))
            lj.setdefault(p.target, {})[p.kind] = float(value)
        elif p.kind == "charge":
            a, _, b = p.target.partition("/")
            hit = False
            for i, j, _t in tm.bonds:
                for x, y in ((i, j), (j, i)):
                    if tm.atom_types[x] == a and tm.atom_types[y] == b:
                        q[x] += value
                        q[y] -= value
                        hit = moved = True
            if not hit:
                raise ReweightError(f"{p.name}: this molecule has no bond between {a} and {b}")
        else:
            if p.target not in _labels(tm):
                raise ReweightError(f"{p.name}: this molecule has no such torsion")
            torsions.setdefault(p.target, {})[p.term] = float(value)
    out: dict = {"source": source or "force field reweighting"}
    if lj:
        out["lj"] = lj
    if moved:
        out["charges"] = {"atoms": [float(x) for x in q]}
    for label, new in torsions.items():
        terms = {**_torsion_terms(tm, label)}
        if tm.styles.get("dihedral", "opls") == "opls":
            val: list = [new.get(n, terms[n][0]) for n in range(1, 5)]
        else:
            val = [[new.get(n, k), n, d] for n, (k, d) in sorted(terms.items())]
        out.setdefault("dihedrals", {})[label] = val
    return out


def changed(tm: TypedMolecule, changes: Mapping[Parameter, float]) -> TypedMolecule:
    """A copy of ``tm`` with the parameters at their new values, through the same ``apply_overrides`` as a new run's."""
    out = copy.deepcopy(tm)
    try:
        out.apply_overrides(overrides_for(tm, changes))
    except ForceFieldError as exc:
        raise ReweightError(str(exc)) from exc
    return out


# ------------------------------------------------------------------------------------------------ one run
@dataclass
class RunData:
    """A finished bulk-liquid run with its sums: what the functions below take."""

    name: str
    tm: TypedMolecule
    molecules: int
    temperature: float
    liquid: B.Sums
    gas: B.Sums | None                     # (frames, copies) in front
    values: dict[str, float]               # the run's own density and ΔHvap, from all of its samples
    errors: dict[str, float]
    measured: dict[str, float] = field(default_factory=dict)
    check: dict = field(default_factory=dict)
    folder: Path | None = None
    layout: B.Layout | None = None

    def __post_init__(self) -> None:
        self.layout = self.layout or B.layout(self.tm)

    @property
    def beta(self) -> float:
        return 1.0 / (A.KT_KCAL * self.temperature)

    @property
    def density(self) -> np.ndarray:
        return self.tm.mass * self.molecules / 0.602214076 / np.asarray(self.liquid.volume)

    def energies(self, tm: TypedMolecule) -> tuple[np.ndarray, np.ndarray | None]:
        """(liquid frames, gas frames x copies) of the potential energy with ``tm``'s parameters, kcal/mol."""
        u = B.energy(self.liquid, tm, self.layout, self.molecules)
        return u, (None if self.gas is None else B.energy(self.gas, tm, self.layout, 1))


def load(folder: str | Path, *, jobs: int = 1, stride: int = 1, progress=None, force: bool = False, ring_types: bool = False) -> RunData:
    """A run folder's data; the sums are computed when they are not there yet. The energies from the sums must agree with
    the engine's own (``CHECK_SHARE``), unless ``force``. ``ring_types``: the atoms of a perfluorinated ring have types of their own
    (``md.ring_types``), also when the run was made without them."""
    folder = Path(folder)
    r = A.analyze(folder)
    data = B.compute(folder, jobs=jobs, stride=stride, progress=progress, ring_types=ring_types)
    chk = B.check(folder, data, ring_types)
    bad = [f"{p}: {c['rms']:.4f} against a fluctuation of {c['fluctuation']:.4f} kcal/mol per molecule"
           for p, c in chk.items() if c["rms"] > max(CHECK_FLOOR, CHECK_SHARE * c["fluctuation"])]
    if bad and not force:
        raise ReweightError(f"{folder}: the energies from the frames do not follow the engine's own ({'; '.join(bad)}): "
                            "the model of this run is not one that can be taken apart")
    tm, meta = B._load(folder, ring_types)
    from . import sim

    npt = next(s for s in sim.Run.load(folder).protocol.part("bulk").stages if s.kind == "npt")
    keep = (data["liquid_step"] - npt.start) * float(npt.timestep_fs) * 1e-6 > r["dropped_ns"]
    if keep.sum() < MIN_FRAMES:
        raise ReweightError(f"{folder}: {int(keep.sum())} frames after the equilibration, at least {MIN_FRAMES} are needed")
    values, errors = {"density": r["density_g_cm3"]}, {"density": r["density_se"]}
    gas = None
    if "gas_step" in data and "dHvap_kJ_mol" in r:
        gas = B.sums_of(data, "gas")
        values["dHvap"], errors["dHvap"] = r["dHvap_kJ_mol"], r["dHvap_se"]
    ref = r.get("reference") or {}
    measured = {k: float(ref[k]["measured"]) for k in PROPERTIES if ref.get(k)}
    return RunData(folder.resolve().name, tm, int(meta["n_molecules"]), r["temperature_K"], B.sums_of(data, "liquid", keep),
                   gas, values, errors, measured, chk, folder)


# ------------------------------------------------------------------------------------------------ averages
def _blocks(n: int) -> list[np.ndarray]:
    """For each block of time, the frames without it."""
    parts = np.array_split(np.arange(n), min(N_BLOCKS, n))
    return [np.setdiff1d(np.arange(n), p, assume_unique=True) for p in parts]


def _jackknife(f, n: int) -> tuple[np.ndarray, np.ndarray]:
    """(f of every frame, its standard error) for ``f`` that takes the frames to use."""
    full = np.asarray(f(np.arange(n)), dtype=float)
    parts = np.array([f(k) for k in _blocks(n)], dtype=float)
    m = len(parts)
    return full, np.sqrt((m - 1) / m * ((parts - parts.mean(axis=0)) ** 2).sum(axis=0))


def _slope(a: np.ndarray, u: np.ndarray, beta: float, a_l: np.ndarray | float = 0.0) -> float:
    """d⟨a⟩/dλ = ⟨a_λ⟩ − β cov(a, u) for ``u`` = ∂U/∂λ."""
    return float(np.mean(a_l) - beta * (np.mean(a * u) - np.mean(a) * np.mean(u)))


@dataclass
class Gradient:
    """dA/dλ of one parameter, per its own unit, with standard errors."""

    parameter: Parameter
    value: float                           # the parameter's value in the run
    show: float                            # the step a table quotes
    slope: dict[str, float]
    error: dict[str, float]


def gradients(run: RunData, params: Sequence[Parameter] | None = None) -> list[Gradient]:
    """The gradients of the run's density and ΔHvap by ``params`` (default: all)."""
    params = parameters(run.tm) if params is None else params
    rho, beta, n = run.density, run.beta, run.molecules
    u0, g0 = run.energies(run.tm)
    out = []
    for p in params:
        v = p.value(run.tm)
        d = {"epsilon": 1e-3, "sigma": 1e-4, "charge": 1e-4, "torsion": 1e-3}[p.kind]
        d *= abs(v) if p.kind in ("epsilon", "sigma") else 1.0
        up, gp = run.energies(changed(run.tm, {p: v + d}))
        um, gm = run.energies(changed(run.tm, {p: v - d}))
        ul = (up - um) / (2.0 * d)

        def liquid(k, ul=ul):
            return [_slope(rho[k], ul[k], beta), _slope(u0[k], ul[k], beta, ul[k]) / n]

        (s_rho, s_ul), (e_rho, e_ul) = _jackknife(liquid, len(rho))
        slope, error = {"density": s_rho}, {"density": e_rho}
        if g0 is not None:
            gl = (gp - gm) / (2.0 * d)
            (s_ug,), (e_ug,) = _jackknife(lambda k, gl=gl: [_slope(g0[k], gl[k], beta, gl[k])], len(g0))
            slope["dHvap"] = (s_ug - s_ul) * A.KCAL
            error["dHvap"] = math.hypot(e_ug, e_ul) * A.KCAL
        out.append(Gradient(p, v, p.step(run.tm, SHOW), {k: float(x) for k, x in slope.items()},
                            {k: float(x) for k, x in error.items()}))
    return out


def _weights(du: np.ndarray, beta: float) -> np.ndarray:
    x = -beta * (du - du.min())
    w = np.exp(x - x.max())
    return w / w.sum()


def effective(w: np.ndarray) -> float:
    """Kish's effective number of samples of the weights ``w``."""
    return float(np.sum(w) ** 2 / np.sum(np.square(w)))


def reweight(run: RunData, changes: Mapping[Parameter, float]) -> dict:
    """The run's properties at other parameters: ``{"values", "errors", "linear", "effective", "frames", "trusted"}``. The
    change comes from the frames, the starting point from all of the run's samples."""
    new = changed(run.tm, changes)
    rho, beta, n = run.density, run.beta, run.molecules
    u0, g0 = run.energies(run.tm)
    u1, g1 = run.energies(new)

    def liquid(k):
        w = _weights(u1[k] - u0[k], beta)
        return [w @ rho[k] - rho[k].mean(), (w @ u1[k] - u0[k].mean()) / n]

    (d_rho, d_ul), (e_rho, e_ul) = _jackknife(liquid, len(rho))
    shift, error = {"density": float(d_rho)}, {"density": float(e_rho)}
    n_eff = {"liquid": effective(_weights(u1 - u0, beta))}
    frames = {"liquid": len(rho)}
    if g0 is not None:
        def gas(k):
            w = _weights((g1[k] - g0[k]).ravel(), beta)
            return [w @ g1[k].ravel() - g0[k].mean()]

        (d_ug,), (e_ug,) = _jackknife(gas, len(g0))
        shift["dHvap"] = float(d_ug - d_ul) * A.KCAL
        error["dHvap"] = math.hypot(e_ug, e_ul) * A.KCAL
        n_eff["gas"] = effective(_weights((g1 - g0).ravel(), beta))
        frames["gas"] = int(g0.size)
    line = {k: run.values[k] for k in shift}
    for g in gradients(run, list(changes)):
        for k in line:
            line[k] += g.slope[k] * (changes[g.parameter] - g.value)
    return {"values": {k: run.values[k] + s for k, s in shift.items()},
            "errors": {k: math.hypot(run.errors[k], error[k]) for k in shift}, "shift": shift, "shift_errors": error,
            "linear": line, "effective": n_eff, "frames": frames, "trusted": min(n_eff.values()) >= MIN_EFFECTIVE}


# ------------------------------------------------------------------------------------------------ the fit step
@dataclass
class Step:
    """One step of a fit: new values, what they should give, and how much of it the data decided."""

    parameters: list[Parameter]
    old: np.ndarray
    new: np.ndarray
    prior: np.ndarray
    decided: np.ndarray                    # per parameter: 0 = the prior alone, 1 = the data alone
    limited: bool                          # held back to ``max_move`` prior widths
    rows: list[dict]                       # one per run and property: now, measured, predicted
    chi2: tuple[float, float]              # the misfit before and after (straight lines), without the prior


def mixed_ether_torsions(runs: Sequence) -> str:
    """Why ``runs`` (each with ``name`` and ``tm``) cannot be fitted together: two of them have one molecule with different
    perfluoroether torsions, that is with two force fields. "" when they can."""
    from .own_runs import _key

    seen: dict[str, tuple[str, str]] = {}
    for r in runs:
        ether = recorded_ether_torsions(r.tm)
        name, first = seen.setdefault(_key(r.tm.smiles) or r.tm.smiles, (r.name, ether))           # however the SMILES is written
        if ether != first:
            return (f"{name} has the perfluoroether torsions {first or 'none'} and {r.name} has {ether or 'none'}: two force fields for one liquid. "
                    "Fit runs with one set, and set up the next ones with --ether-torsions")
    return ""


def fit_step(runs: Sequence[RunData], params: Sequence[Parameter], *, priors: Mapping[str, float] | None = None,
             tolerance: Mapping[str, float] | None = None, max_move: float = 1.0) -> Step:
    """The step of ``params``, shared by ``runs``, to the smallest Σ((y + JΔ − measured)/s)² + Σ(Δ/prior)², s² = the
    tolerance² + the run's error², each Δ at most ``max_move`` prior widths (then the prior is tightened for all)."""
    table = {**PRIOR, **(priors or {})}
    tol = {**TOLERANCE, **(tolerance or {})}
    params = list(params)
    if not params:
        raise ReweightError("no parameter to fit")
    if why := mixed_ether_torsions(runs):
        raise ReweightError(why)
    old = np.full(len(params), np.nan)
    prior = np.zeros(len(params))
    jac, res, rows = [], [], []
    for run in runs:
        have = set(parameters(run.tm))
        mine = [p for p in params if p in have]
        for p in mine:
            i, v = params.index(p), p.value(run.tm)
            if math.isnan(old[i]):
                old[i], prior[i] = v, p.step(run.tm, table)
            elif abs(v - old[i]) > 1e-6 * max(1.0, abs(v)):
                raise ReweightError(f"{p.name} is {old[i]:g} in one run and {v:g} in {run.name}: a shared parameter needs "
                                    "one value")
        grads = {g.parameter: g for g in gradients(run, mine)} if mine else {}
        for k in PROPERTIES:
            if k not in run.values or k not in run.measured:
                continue
            s = math.hypot(tol[k] * run.measured[k] if k == "density" else tol[k], run.errors[k])
            jac.append([grads[p].slope[k] / s if p in grads else 0.0 for p in params])
            res.append((run.values[k] - run.measured[k]) / s)
            rows.append({"run": run.name, "property": k, "now": run.values[k], "error": run.errors[k],
                         "measured": run.measured[k], "scale": s})
    if not rows:
        raise ReweightError("no run has a measured density or heat of vaporization to fit to (md bulk-liquid --density-ref, "
                            "--dhvap-ref)")
    lost = [p.name for p, v in zip(params, old) if math.isnan(v)]
    if lost:
        raise ReweightError(f"none of the runs has {', '.join(lost)}")
    j, r = np.array(jac) * prior, np.array(res)
    if np.any(prior <= 0):
        raise ReweightError("a prior width of 0: " + ", ".join(p.name for p, w in zip(params, prior) if w <= 0))

    def solve(mu: float) -> np.ndarray:
        return -np.linalg.solve(j.T @ j + mu * np.eye(len(params)), j.T @ r)

    x, limited = solve(1.0), False
    if np.abs(x).max() > max_move:
        limited = True
        lo, hi = 1.0, 2.0
        while np.abs(solve(hi)).max() > max_move:
            lo, hi = hi, 2.0 * hi
        for _ in range(60):
            mid = math.sqrt(lo * hi)
            lo, hi = (mid, hi) if np.abs(solve(mid)).max() > max_move else (lo, mid)
        x = solve(hi)
    cov = np.linalg.inv(j.T @ j + np.eye(len(params)))
    after = r + j @ x
    for row, a in zip(rows, after):
        row["predicted"] = row["measured"] + float(a) * row["scale"]
    new = old + x * prior
    step = Step(params, old, new, prior, 1.0 - np.diag(cov), limited, rows, (float(r @ r), float(after @ after)))
    for run in runs:
        ch = step_changes(step, run)
        if not ch:
            continue
        w = reweight(run, ch)
        for row in rows:
            if row["run"] == run.name:
                row.update(reweighted=w["values"][row["property"]], effective=min(w["effective"].values()),
                           trusted=w["trusted"])
    return step


def step_changes(step: Step, run: RunData) -> dict[Parameter, float]:
    """The step's new values of the parameters that ``run``'s molecule has."""
    have = set(parameters(run.tm))
    return {p: float(v) for p, v in zip(step.parameters, step.new) if p in have}


def next_overrides(run: RunData, changes: Mapping[Parameter, float], source: str) -> dict:
    """The complete ``--overrides`` of the next run of the same molecule: ``changes`` and what this run overrode."""
    new = changed(run.tm, changes)
    out: dict = {"source": source}
    if ether := recorded_ether_torsions(run.tm):
        out["ether_torsions"] = ether                                # the next run gets this set, whatever the default is
    base = overrides_for(run.tm, changes, source)
    lj = {t: {"epsilon": round(new.lj_types[t].epsilon, 8), "sigma": round(new.lj_types[t].sigma, 8)}
          for t in new.lj_types if t in run.tm.overrides or t in base.get("lj", {}) or RT.is_ring_type(t)}
    # a ring's types always, also as they were: without their names the file gives the molecule none, and opls_965 means the ring's F too
    if lj:
        out["lj"] = lj
    if "charges" in base or any(k.startswith("charge") for k in run.tm.overrides):
        q = [round(float(x), 8) for x in new.charges]
        out["charges"] = {"atoms": q}
    old = {k.removeprefix("dihedral ") for k in run.tm.overrides if k.startswith("dihedral ")}
    dih = {}
    for label in _labels(new):
        if label in old or label in base.get("dihedrals", {}) or "-".join(label.split("-")[::-1]) in old:
            t = _torsion_terms(new, label)
            dih[label] = ([round(t[n][0], 8) for n in range(1, 5)] if new.styles.get("dihedral", "opls") == "opls"
                          else [[round(k, 8), n, d] for n, (k, d) in sorted(t.items())])
    if dih:
        out["dihedrals"] = dih
    return out


# ------------------------------------------------------------------------------------------------ reports
def _charges_text(tm: TypedMolecule, p: Parameter) -> str:
    """"-0.120 / +0.240": the charges at both ends of a bond, as they are."""
    ends = []
    for t in p.target.split("/"):
        q = sorted({round(float(c), 4) for c, k in zip(tm.charges, tm.atom_types) if k == t})
        ends.append(f"{q[0]:+.3f}" + ("..." if len(q) > 1 else ""))
    return " / ".join(ends)


def value_text(tm: TypedMolecule, p: Parameter) -> str:
    return _charges_text(tm, p) if p.kind == "charge" else f"{p.value(tm):.5g}"


def step_text(p: Parameter) -> str:
    return "+1 %" if p.kind in ("epsilon", "sigma") else f"{SHOW[p.kind]:+g} {p.unit}"


def gradients_report(run: RunData, grads: Sequence[Gradient], n_best: int | None = None) -> str:
    """The Markdown table of ``md ff-gradients``, the strongest first (by both properties, each on the fit's scale)."""
    def strength(g: Gradient) -> float:
        s = abs(g.slope["density"] * g.show / (TOLERANCE["density"] * run.values["density"]))
        return math.hypot(s, g.slope.get("dHvap", 0.0) * g.show / TOLERANCE["dHvap"])

    rho = run.values["density"]
    out = [f"# {run.tm.name}: how its density and heat of vaporization change with the force field", "",
           f"From {len(run.density)} frames of `{run.name}` at {run.temperature:g} K. Now: density {rho:.4f} ± "
           f"{run.errors['density']:.4f} g/cm³" + (f", heat of vaporization {run.values['dHvap']:.2f} ± "
                                                   f"{run.errors['dHvap']:.2f} kJ/mol" if "dHvap" in run.values else "")
           + ".", "",
           "| Parameter | Now | Change | Density (%) | Heat of vaporization (kJ/mol) |", "|---|---|---|---|---|"]
    for g in sorted(grads, key=strength, reverse=True)[:n_best]:
        a = 100.0 * g.show / rho
        h = (f"{g.slope['dHvap'] * g.show:+.3f} ± {g.error['dHvap'] * g.show:.3f}" if "dHvap" in g.slope else "-")
        out.append(f"| `{g.parameter.name}` | {value_text(run.tm, g.parameter)} | {step_text(g.parameter)} | "
                   f"{g.slope['density'] * a:+.3f} ± {g.error['density'] * a:.3f} | {h} |")
    out += ["", "± is one standard error. `charge:A/B` moves charge from every B atom to every A atom bonded to it; \"now\" "
            "shows the charges of A and B."]
    return "\n".join(out) + "\n"


def reweight_report(run: RunData, changes: Mapping[Parameter, float], r: Mapping) -> str:
    out = [f"# {run.tm.name}: `{run.name}` with other parameters", ""]
    for p, v in changes.items():
        now = "0 (the run's charges)" if p.kind == "charge" else f"{p.value(run.tm):.5g}"
        out.append(f"- `{p.name}`: {now} → {v:.5g} {p.unit}")
    out += ["", "| Property | The run | Reweighted | Straight line | Measured |", "|---|---|---|---|---|"]
    for k, digits in (("density", 4), ("dHvap", 2)):
        if k in r["values"]:
            m = run.measured.get(k)
            out.append(f"| {'Density' if k == 'density' else 'Heat of vaporization'} ({UNITS[k]}) | "
                       f"{run.values[k]:.{digits}f} ± {run.errors[k]:.{digits}f} | {r['values'][k]:.{digits}f} ± "
                       f"{r['errors'][k]:.{digits}f} | {r['linear'][k]:.{digits}f} | {'' if m is None else f'{m:.{digits}f}'} |")
    e, f = r["effective"], r["frames"]
    out += ["", "Effective samples: " + ", ".join(f"{e[k]:.0f} of {f[k]} ({k})" for k in e) + "."]
    if not r["trusted"]:
        out.append(f"Fewer than {MIN_EFFECTIVE:.0f}: the weights sit on a few frames, so read the straight line, and only as a "
                   "direction. A new run at these values settles it.")
    return "\n".join(out) + "\n"


def step_report(step: Step, runs: Sequence[RunData]) -> str:
    out = ["# The next force field to try", "",
           "| Parameter | Now | Next | Change | Decided by the data |", "|---|---|---|---|---|"]
    for i, p in enumerate(step.parameters):
        d = step.new[i] - step.old[i]
        if p.kind == "charge":
            run = next(r for r in runs if p in parameters(r.tm))
            now, new = _charges_text(run.tm, p), _charges_text(changed(run.tm, step_changes(step, run)), p)
        else:
            now, new = f"{step.old[i]:.5g}", f"{step.new[i]:.5g}"
        rel = f"{100 * d / step.old[i]:+.2f} %" if p.kind in ("epsilon", "sigma") else f"{d:+.4f} {p.unit}"
        out.append(f"| `{p.name}` | {now} | {new} | {rel} | {100 * step.decided[i]:.0f} % |")
    out += ["", "| Run | Property | Now | Measured | Expected | Reweighted |", "|---|---|---|---|---|---|"]
    for r in step.rows:
        k = r["property"]
        dg = 4 if k == "density" else 2
        w = "" if "reweighted" not in r else (f"{r['reweighted']:.{dg}f}" if r["trusted"] else
                                              f"({r['reweighted']:.{dg}f})")
        out.append(f"| {r['run']} | {'density' if k == 'density' else 'heat of vaporization'} ({UNITS[k]}) | "
                   f"{r['now']:.{dg}f} ± {r['error']:.{dg}f} | {r['measured']:.{dg}f} | {r['predicted']:.{dg}f} | {w} |")
    a, b = step.chi2
    out += ["", f"Misfit (sum of squares over the tolerances): {a:.2f} now, {b:.2f} expected, {len(step.rows)} measured "
            f"values, {len(step.parameters)} parameters.",
            "\"Expected\" follows straight lines from these runs; \"Reweighted\" is their frames with new weights, in brackets "
            f"when fewer than {MIN_EFFECTIVE:.0f} frames carry them. The next runs are the test."]
    if step.limited:
        out.append("The step was held back to the largest move allowed: another round will go further.")
    if len(step.rows) < len(step.parameters):
        out.append("There are fewer measured values than parameters, so the priors decide part of the step.")
    return "\n".join(out) + "\n"


def step_json(step: Step) -> str:
    d = {"parameters": [{"name": p.name, "old": float(o), "new": float(n), "prior": float(w), "decided_by_data": float(c)}
                        for p, o, n, w, c in zip(step.parameters, step.old, step.new, step.prior, step.decided)],
         "limited": step.limited, "chi2_now": step.chi2[0], "chi2_expected": step.chi2[1], "rows": step.rows}
    return json.dumps(d, indent=1, ensure_ascii=False, default=lambda x: x.item() if hasattr(x, "item") else str(x))
