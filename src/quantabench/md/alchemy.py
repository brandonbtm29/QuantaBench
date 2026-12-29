"""One molecule switched off in a liquid (MD-FEP-1): the OpenMM system with its two switches, and the free energy from the samples.

**The switches.** ``decouple(system, model, phys, n)`` changes the system that ``openmm_engine.build_system`` made: the first ``n`` atoms, the
solute, see the rest of the box through

* ``lambda_elec``, which scales the solute's charges (as they enter the particle-mesh Ewald sum), and
* ``lambda_vdw``, which takes away its Lennard-Jones energy with the rest through a soft core (Beutler et al. 1994):
  U = 4ελ [1/(α(1−λ) + (r/σ)⁶)² − 1/(α(1−λ) + (r/σ)⁶)], α = 0.5, so that nothing diverges while the molecule fades.

With both at 1 it is the system as it was, less the solute's Lennard-Jones energy beyond the cutoff (``tail_kcal``, added at the end).
The energy inside the solute is never switched (its pairs become bonds with the full Lennard-Jones and Coulomb energy), so at 0 the molecule is
in the gas phase, and one simulation gives the whole free energy of solvation: no second one in a vacuum is needed.

**The samples.** At every sample the energy at all the other stages' switches is evaluated as well. ``mbar`` combines them all (Shirts and Chodera
2008): f minimizes a convex function, and its curvature gives the error. ``inefficiency`` says how many samples in a row count as one.

numpy only, except ``decouple``.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import replace

import numpy as np

from . import openmm_engine as OE

ELEC, VDW = "lambda_elec", "lambda_vdw"
SOFTCORE_GROUP, INSIDE_GROUP = 8, 9
ALPHA = 0.5
#: an energy difference (kcal/mol) as good as infinite: two atoms on top of each other
WALL = 1.0e6


class AlchemyError(ValueError):
    """A system or a set of samples that this cannot treat."""


# ------------------------------------------------------------------------------------------------ the stages
def schedule(n_heavy: int, elec: int = 0, vdw: int = 0, polar: bool = True) -> list[tuple[float, float]]:
    """(lambda_elec, lambda_vdw) of each stage: the charges first, then the Lennard-Jones energy. ``elec`` and ``vdw``: how many steps each takes;
    0 chooses them by the molecule's size. ``polar``: False for a molecule without charges. The last steps are closer, where the cavity closes."""
    elec = (elec or 5) if polar else 0
    vdw = vdw or min(24, 9 + math.ceil(0.75 * n_heavy))
    first = [(1.0 - i / elec, 1.0) for i in range(elec)]
    x = np.linspace(1.0, 0.0, vdw + 1)
    second = [(0.0, float(round(v, 4))) for v in 0.7 * x + 0.3 * x**2]
    return [(round(a, 4), b) for a, b in first] + second


# ------------------------------------------------------------------------------------------------ the system
def liquid_physics(model: OE.LammpsModel, phys: OE.Physics, n: int) -> OE.Physics:
    """The physics to build the system with before ``decouple``. Water has one kind of atom with a Lennard-Jones energy, so its own mixing rule
    does not matter, and OpenMM's quick force does what else needs the table; the solute's pairs are the soft core's either way."""
    kinds = {t for t in np.unique(model.types[n:]) if model.pair[int(t)][0] > 0.0}
    return replace(phys, mixing="arithmetic") if len(kinds) == 1 and not model.pair_ij else phys


def decouple(system, model: OE.LammpsModel, phys: OE.Physics, n: int) -> None:
    """Give the first ``n`` atoms their two switches (module docstring). ``phys``: the run's own, whatever ``liquid_physics`` built with."""
    import openmm as mm

    if phys.lj != "cutoff":
        raise AlchemyError("the solute's Lennard-Jones energy can only be switched with a plain cutoff, not with LJ-PME")
    forces = [system.getForce(i) for i in range(system.getNumForces())]
    nb = next(f for f in forces if isinstance(f, mm.NonbondedForce))
    table = next((f for f in forces if isinstance(f, mm.CustomNonbondedForce) and f.getForceGroup() == OE.GROUPS["lj"]), None)
    # inside the solute: bonds, never switched
    inside = mm.CustomBondForce("qq/r + a/r^12 - b/r^6")
    for name in ("qq", "a", "b"):
        inside.addPerBondParameter(name)
    q = model.charges
    for i, j, one_four in OE.molecule_pairs(model, [np.arange(n)]):
        e, s = OE._mixed(model, int(model.types[i]), int(model.types[j]), phys.mixing)
        s6 = (s / 10.0) ** 6
        fq, fl = (float(phys.special_coul[2]), float(phys.special_lj[2])) if one_four else (1.0, 1.0)
        inside.addBond(i, j, [OE.COULOMB_KJ_NM * float(q[i]) * float(q[j]) * fq, 4.0 * e * OE.KCAL * s6 * s6 * fl, 4.0 * e * OE.KCAL * s6 * fl])
    inside.setForceGroup(INSIDE_GROUP)
    inside.setUsesPeriodicBoundaryConditions(True)
    system.addForce(inside)
    # ... and no pair of them anywhere else
    there = {}
    for k in range(nb.getNumExceptions()):
        i, j, *_ = nb.getExceptionParameters(k)
        there[(min(i, j), max(i, j))] = k
    fresh = []
    for i in range(n):
        for j in range(i + 1, n):
            if (i, j) in there:
                nb.setExceptionParameters(there[(i, j)], i, j, 0.0, 0.1, 0.0)
            else:
                nb.addException(i, j, 0.0, 0.1, 0.0)
                fresh.append((i, j))
    # its charges
    nb.addGlobalParameter(ELEC, 1.0)
    for i in range(n):
        charge, _s, _e = nb.getParticleParameters(i)
        nb.setParticleParameters(i, 0.0, 0.1, 0.0)                    # its Lennard-Jones is the soft core's
        nb.addParticleParameterOffset(ELEC, i, charge, 0.0, 0.0)
    if table is not None:                                              # a type that sees nothing
        funcs = [table.getTabulatedFunction(k) for k in range(table.getNumTabulatedFunctions())]
        size = funcs[0].getFunctionParameters()[0]
        for f in funcs:
            nx, ny, values = f.getFunctionParameters()
            old = np.array(values).reshape((nx, ny), order="F")
            new = np.zeros((nx + 1, ny + 1))
            new[:nx, :ny] = old
            f.setFunctionParameters(nx + 1, ny + 1, new.ravel(order="F").tolist())
        for i in range(n):
            table.setParticleParameters(i, [float(size)])
        for i, j in fresh:
            table.addExclusion(i, j)
    # the soft core between the solute and the rest
    utypes = sorted(set(model.types.tolist()))
    index = {t: k for k, t in enumerate(utypes)}
    m = len(utypes)
    eps, sig = np.zeros((m, m)), np.ones((m, m))
    for a, ta in enumerate(utypes):
        for b, tb in enumerate(utypes):
            e, s = OE._mixed(model, ta, tb, phys.mixing)
            if e > 0.0 and s > 0.0:
                eps[a, b], sig[a, b] = 4.0 * e * OE.KCAL, s / 10.0
    soft = mm.CustomNonbondedForce(f"{VDW}*eps4(type1, type2)*x*(x - 1); x = 1/({ALPHA}*(1 - {VDW}) + (r/sig(type1, type2))^6)")
    soft.addGlobalParameter(VDW, 1.0)
    soft.addTabulatedFunction("eps4", mm.Discrete2DFunction(m, m, eps.ravel(order="F").tolist()))
    soft.addTabulatedFunction("sig", mm.Discrete2DFunction(m, m, sig.ravel(order="F").tolist()))
    soft.addPerParticleParameter("type")
    for t in model.types:
        soft.addParticle([float(index[int(t)])])
    soft.addInteractionGroup(range(n), range(n, model.n_atoms))
    soft.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic)
    soft.setCutoffDistance(phys.cutoff_A / 10.0)
    soft.setUseSwitchingFunction(False)
    soft.setUseLongRangeCorrection(False)
    for k in range(nb.getNumExceptions()):                             # every platform wants the same exclusions in all of them
        i, j, *_ = nb.getExceptionParameters(k)
        soft.addExclusion(i, j)
    soft.setForceGroup(SOFTCORE_GROUP)
    system.addForce(soft)


def tail_kcal(model: OE.LammpsModel, phys: OE.Physics, n: int, volume_A3: float) -> float:
    """The solute's Lennard-Jones energy with the rest beyond the cutoff (kcal/mol), the liquid taken as uniform there."""
    rc = float(phys.cutoff_A)
    here, around = np.unique(model.types[:n], return_counts=True), np.unique(model.types[n:], return_counts=True)
    total = 0.0
    for ta, na in zip(*here, strict=True):
        for tb, nb in zip(*around, strict=True):
            e, s = OE._mixed(model, int(ta), int(tb), phys.mixing)
            total += na * nb * 16.0 * math.pi * e * (s**12 / (9.0 * rc**9) - s**6 / (3.0 * rc**3))
    return float(total / volume_A3)


# ------------------------------------------------------------------------------------------------ the free energy
def inefficiency(x: Sequence[float]) -> float:
    """How many samples in a row count as one (1 = all independent): 1 + 2 Σ of the autocorrelation until it first crosses 0."""
    x = np.asarray(x, dtype=float)
    n = len(x)
    d = x - x.mean()
    var = float(d @ d) / n if n else 0.0
    if n < 4 or var <= 0.0:
        return 1.0
    g = 1.0
    for t in range(1, n - 1):
        c = float(d[:-t] @ d[t:]) / ((n - t) * var)
        if c <= 0.0:
            break
        g += 2.0 * c * (1.0 - t / n)
    return max(1.0, g)


def _logsumexp(a: np.ndarray, axis: int) -> np.ndarray:
    top = a.max(axis=axis, keepdims=True)
    return (top + np.log(np.exp(a - top).sum(axis=axis, keepdims=True))).squeeze(axis)


def mbar(u: np.ndarray, counts: Sequence[int], times: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
    """(f, covariance) for ``u[k, n]``, the reduced energy of sample n at stage k; the samples of stage 0 first, then those of stage 1, ...

    ``times``: how often each column of ``u`` was sampled, over all stages (default once each); their order is then free.

    f_k = −ln Z_k with f_0 = 0. The covariance's difference c·C·c is the variance of f_i − f_j (asymptotic, for independent samples)."""
    u = np.asarray(u, dtype=float)
    n_k = np.asarray(counts, dtype=float)
    m = np.ones(u.shape[-1]) if times is None else np.asarray(times, dtype=float)
    if u.shape != (len(n_k), len(m)) or abs(m.sum() - n_k.sum()) > 0.5 or (n_k < 1).any() or not (m > 0).all():
        raise AlchemyError("every stage needs samples, evaluated at every stage")
    u = u - u.min(axis=0, keepdims=True)
    logn, logm = np.log(n_k), np.log(m)
    f = np.zeros(len(n_k))

    def weights(f):
        a = logn[:, None] + f[:, None] - u
        return np.exp(a - _logsumexp(a, 0)[None, :])                  # p[k, n]: the chance that sample n came from stage k

    for _ in range(50):                                                # self-consistent steps bring it near
        a = logn[:, None] + f[:, None] - u
        new = -_logsumexp(logm - u - _logsumexp(a, 0)[None, :], 1)
        new -= new[0]
        done = np.abs(new - f).max() < 1e-3
        f = new
        if done:
            break

    def objective(f):
        return float(m @ _logsumexp(logn[:, None] + f[:, None] - u, 0) - n_k @ f)

    value = objective(f)
    for _ in range(200):                                               # then Newton's
        p = weights(f)
        grad = p @ m - n_k
        if np.abs(grad[1:]).max(initial=0.0) < 1e-8 * n_k.sum():
            break
        hess = np.diag(p @ m) - (p * m) @ p.T
        step = np.zeros(len(f))
        step[1:] = np.linalg.lstsq(hess[1:, 1:], -grad[1:], rcond=1e-12)[0]
        scale = 1.0
        while scale > 1e-6 and not (trial := objective(f + scale * step)) <= value + 1e-12:
            scale *= 0.5
        if scale <= 1e-6:
            break
        f, value = f + scale * step, trial
    p = weights(f)
    cov = np.linalg.pinv(np.diag(n_k) - (p * m) @ p.T, rcond=1e-10) - np.diag(1.0 / n_k)
    return f - f[0], cov


def difference(cov: np.ndarray, i: int, j: int) -> float:
    """The standard error of f_j − f_i."""
    return math.sqrt(max(0.0, float(cov[i, i] + cov[j, j] - 2.0 * cov[i, j])))


def overlap(u: np.ndarray, counts: Sequence[int], f: np.ndarray) -> np.ndarray:
    """O[i, j]: the chance that a sample of stage i would be put down to stage j. Neighbours should share more than about 0.03."""
    n_k = np.asarray(counts, dtype=float)
    a = np.log(n_k)[:, None] + f[:, None] - (u - u.min(axis=0, keepdims=True))
    p = np.exp(a - _logsumexp(a, 0)[None, :])
    edges = np.concatenate([[0], np.cumsum(n_k)]).astype(int)
    return np.array([p[:, edges[i]:edges[i + 1]].mean(axis=1) for i in range(len(n_k))])
