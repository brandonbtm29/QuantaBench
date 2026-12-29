"""Surface tension and densities from a liquid-slab run of ``md.liquid`` (MD-2).

``analyze(folder)`` reads ``slab_box.txt``, ``pressure_tensor.txt``, ``density_profile.txt``, ``bulk_density.txt``
and the logs, and returns a report dict; ``write_report`` saves it as ``surface_tension.json`` and
``surface_tension.md`` in the folder. ``quantabench-cli md surface-tension DIR`` does both.

The estimator (Kirkwood & Buff, J. Chem. Phys. 1949, 17, 338): for a slab with two interfaces normal to z,

    σ = (Lz / 2) · ⟨Pzz − (Pxx + Pyy) / 2⟩

with Lz the whole box (liquid and vacuum). LAMMPS ``real`` units give pressures in atm and lengths in Å, and
1 atm·Å = 101325 Pa × 1e-10 m = 1.01325e-5 N/m = 0.0101325 mN/m (``ATM_A_TO_MN_M``).

Errors: the samples (every 10 fs) are strongly correlated, so the standard error comes from block averages,
1 ns blocks by default as the plan asks (at least 4 blocks: shorter runs get 4 equal blocks and a note). Two
checks go with it: the statistical inefficiency g (Chodera et al. 2007's estimator, the number of correlated
samples per independent one) and its standard error σ_x·√(g/N), and the Flyvbjerg-Petersen blocking curve
(J. Chem. Phys. 1989, 91, 461), whose plateau is the same quantity estimated another way.

Densities: each 10-ps density profile is centred on the slab's centre of mass (a circular mean over the periodic
box, so a slab that drifts or crosses the boundary is still found), the centred profiles of the production run are
averaged, and ρ(z) = ½(ρl+ρv) − ½(ρl−ρv)·tanh(2(|z−zc|−z0)/d) is fitted: ρl the liquid plateau, ρv the vapour,
z0 the Gibbs dividing surface, d the interface width (10-90 % width = 1.0986·d). The plateau is also averaged
directly over the slab's middle (|z−zc| < z0 − 2d), and compared with the bulk NPT density: a slab whose middle is
not at the bulk density is too thin or not equilibrated.

Isotropy (SLAB-START-1, ``md.isotropy``): the nematic order S of the molecules' axes after the bulk NPT (with the
alignment to the start lattice's axes) and per production block in the slab's centre and its two interfacial layers,
next to each block's σ, each compared with the isotropic baseline for its number of molecules; ``warn`` lines when the
bulk or the slab's centre is ordered or the centre's S trends (``analyze(isotropy=False)`` skips the frames).

LJ tail (cutoff variants): a slab run with a plain LJ cutoff misses the dispersion beyond rc, and LAMMPS' tail
correction assumes a uniform density, so the slab runs without it. ``lj_tail_sigma`` adds it afterwards as
Tsige & Grest (J. Phys. Chem. C 2008, 112, 5029) did, with the mean-field result for a tanh profile
(Blokhuis et al., Mol. Phys. 1995, 85, 665; Chapela et al., J. Chem. Soc. Faraday Trans. 2 1977, 73, 1133):

    σ_tail = 12π Σᵢⱼ εᵢⱼ σᵢⱼ⁶ Δρᵢ Δρⱼ ∫₀¹ ds ∫_rc^∞ dr coth(rs/w) (3s³ − s) r⁻³

over the LJ site types i, j (Δρᵢ: liquid minus vapour number density of type i, from the fitted plateau), with
w = d/2 for the fitted ρ ∝ tanh(2(z − z0)/d), i.e. ρ ∝ tanh((z − z0)/w). A sharp interface (w → 0) gives the
upper bound (3π/2) Σ εσ⁶ΔρΔρ / rc², which is reported too. The correction does not undo the slab's own lower
density (a truncated liquid is less cohesive than the bulk run, which had the uniform tail), so a corrected cutoff σ
is a check against the full-dispersion (ewald) variant, not a replacement for it.
"""

from __future__ import annotations

import json
import math
import re
import warnings
from dataclasses import asdict, dataclass
from datetime import datetime
from pathlib import Path

import numpy as np

from .. import __version__

#: 1 atm·Å in mN/m: 101325 Pa × 1e-10 m = 1.01325e-5 N/m
ATM_A_TO_MN_M = 0.0101325
#: tanh profile: the 10-90 % width is atanh(0.8) · d = 1.0986 d for ρ ∝ tanh(2(z − z0)/d)
TANH_10_90 = math.atanh(0.8)
#: Which σ an OpenMM run's report leads with (``analyze(estimator=)``, ``md surface-tension --sigma-estimator``):
#: "on-the-fly" (the default: the run's own samples, mean and statistical error as measured), "corrected" (the same
#: minus the frame check's measured offset, the errors combined) or "rerun" (the saved frames evaluated again in double
#: precision, 25-50x fewer samples). Brandon (2026-11-29): no constant is added to σ unless asked for.
ESTIMATORS = ("on-the-fly", "corrected", "rerun")
#: The frame check (on the fly − rerun on the same frames) is a systematic term reported beside σ; its line is ``ok``
#: when the offset is below this fraction of σ's statistical error, or below ``FRAME_CHECK_REL`` of σ, else ``warn``
FRAME_CHECK_STAT = 0.5
FRAME_CHECK_REL = 0.01
#: Which error bar is σ's ``sem_mN_m``, the one the report leads with (SIGMA-ERR-1; ``analyze(error=)``, ``md
#: surface-tension --sigma-error``, the setting ``engines.md_sigma_error``): "blocks" (the default: blocks of
#: ``block_ns``, 1 ns), "half-blocks" (blocks half as long, 0.5 ns by default: twice as many, so a steadier error bar
#: when the correlations die out well inside them) or "plateau" (the plateau of the Flyvbjerg-Petersen blocking curve,
#: ``blocking_plateau``). All three are stored in every report; old readers keep reading ``sem_mN_m``.
ERROR_BARS = ("blocks", "half-blocks", "plateau")
#: Levels of the blocking curve with fewer blocks than this are left out of the plateau (their SEM is too uncertain;
#: the same bound as ``md.preflight.check_analysis``)
PLATEAU_MIN_BLOCKS = 16
#: 1 kcal/mol/Å² in mN/m: 4184 J / N_A / 1e-20 m²
KCAL_MOL_A2_TO_MN_M = 4184.0 / 6.02214076e23 / 1e-20 * 1e3
AVOGADRO = 6.02214076e23


# ------------------------------------------------------------------------------------------------ readers
def read_slab_box(path: str | Path) -> dict[str, float]:
    """``slab_box.txt`` (``QB_SLAB lx .. ly .. lz ..``) as a dict of numbers."""
    tok = Path(path).read_text(encoding="utf-8").split()
    out = {}
    for k, v in zip(tok[1::2], tok[2::2]):
        try:
            out[k] = float(v)
        except ValueError:
            pass
    return out


def merge_steps(a: np.ndarray) -> np.ndarray:
    """Rows merged by their step (first column): the last occurrence of a step wins, in step order. A file appended
    to by resumed segments (SIM-1) has no repeats once the supervisor cut it, but a hand-made resume may."""
    if a.ndim != 2 or len(a) < 2:
        return a
    steps = a[:, 0]
    if np.all(np.diff(steps) > 0):
        return a
    _u, last = np.unique(steps[::-1], return_index=True)
    return a[len(a) - 1 - last]


def read_pressure_tensor(path: str | Path) -> np.ndarray:
    """Rows (step, Pxx, Pyy, Pzz) of ``pressure_tensor.txt`` (atm), merged by step."""
    a = np.loadtxt(path, comments="#", ndmin=2)
    if a.shape[1] < 4:
        raise ValueError(f"{path}: expected 4 columns (step, Pxx, Pyy, Pzz)")
    return merge_steps(a[:, :4])


def read_profiles(path: str | Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``fix ave/chunk`` output: (steps (nblocks,), bin centres (nbins,), density (nblocks, nbins))."""
    steps, blocks = [], []
    z = None
    rows: list[list[float]] = []
    want = 0
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        t = s.split()
        if want == 0:
            steps.append(int(float(t[0])))
            want = int(float(t[1]))
            rows = []
            continue
        rows.append([float(x) for x in t])
        want -= 1
        if want == 0:
            r = np.array(rows)
            if z is None:
                z = r[:, 1]
            if len(r) == len(z):
                blocks.append(r[:, -1])
            else:
                steps.pop()
    if z is None or not blocks:
        return np.array([], dtype=int), np.array([]), np.zeros((0, 0))
    n = min(len(steps), len(blocks))
    st, bl = np.array(steps[:n]), np.array(blocks[:n])
    if n > 1 and not np.all(np.diff(st) > 0):            # merged by step, the last block of a step wins
        _u, last = np.unique(st[::-1], return_index=True)
        keep = n - 1 - last
        st, bl = st[keep], bl[keep]
    return st, z, bl


def read_bulk_density(path: str | Path) -> np.ndarray:
    """Rows (step, density g/cm³, volume Å³, lx, ly, lz, pe) of ``bulk_density.txt`` (none yet: shape (0, 0))."""
    with warnings.catch_warnings():          # a run shorter than the first 1-ps average leaves only the header
        warnings.simplefilter("ignore", UserWarning)
        return merge_steps(np.loadtxt(path, comments="#", ndmin=2))


def log_performance(path: str | Path) -> list[float]:
    """The ``Performance: X ns/day`` values of a LAMMPS log, in order."""
    try:
        text = Path(path).read_text(encoding="utf-8", errors="replace")
    except OSError:
        return []
    return [float(m) for m in re.findall(r"Performance:\s*([0-9.eE+-]+)\s*ns/day", text)]


# ----------------------------------------------------------------------------------------------- statistics
@dataclass
class BlockAverage:
    mean: float
    sem: float
    n_blocks: int
    block_size: int                      # samples per block
    block_means: list[float]


def block_average(x: np.ndarray, block_size: int) -> BlockAverage:
    """Mean and its standard error from non-overlapping blocks of ``block_size`` samples (a trailing partial
    block is dropped from the error, not from the mean)."""
    x = np.asarray(x, dtype=float)
    nb = len(x) // max(1, int(block_size))
    if nb < 2:
        return BlockAverage(float(x.mean()) if len(x) else math.nan, math.nan, nb, int(block_size), [])
    means = x[: nb * block_size].reshape(nb, block_size).mean(axis=1)
    return BlockAverage(float(x.mean()), float(means.std(ddof=1) / math.sqrt(nb)), nb, int(block_size),
                        [float(m) for m in means])


def statistical_inefficiency(x: np.ndarray, mintime: int = 3) -> float:
    """g = 1 + 2 Σ_t (1 − t/N) C(t), summed until the normalized autocorrelation C(t) first drops to zero or
    below after ``mintime`` lags (the estimator of Chodera et al., J. Chem. Theory Comput. 2007, 3, 26, also in
    pymbar). Computed with an FFT, so millions of samples are fine. g ≥ 1."""
    x = np.asarray(x, dtype=float)
    n = len(x)
    if n < 4:
        return math.nan
    dx = x - x.mean()
    var = float(dx @ dx) / n
    if var == 0:
        return 1.0
    f = np.fft.rfft(dx, n=2 * n)
    acf = np.fft.irfft(f * np.conj(f))[:n] / (np.arange(n, 0, -1) * var)
    t = np.arange(1, n - 1)
    stop = np.nonzero((acf[1:n - 1] <= 0) & (t > mintime))[0]
    end = int(stop[0]) if len(stop) else len(t)          # lags 1 .. end (the first non-positive one excluded)
    g = 1.0 + 2.0 * float(np.sum(acf[1:end + 1] * (1.0 - t[:end] / n)))
    return max(1.0, g)


def blocking_curve(x: np.ndarray) -> list[tuple[int, float, float]]:
    """Flyvbjerg-Petersen: (block length in samples, SEM, its uncertainty) as pairs of neighbours are averaged
    repeatedly; the SEM rises and levels off at the true standard error."""
    x = np.asarray(x, dtype=float)
    out = []
    size = 1
    while len(x) >= 4:
        n = len(x)
        s = float(np.sqrt(x.var(ddof=1) / n)) if n > 1 else math.nan
        out.append((size, s, s / math.sqrt(2.0 * (n - 1))))
        x = 0.5 * (x[: n // 2 * 2 : 2] + x[1 : n // 2 * 2 : 2])
        size *= 2
    return out


#: The plateau rule of ``blocking_plateau``, as the report states it
PLATEAU_RULE = (f"of the levels with at least {PLATEAU_MIN_BLOCKS} blocks, from the first one where the curve stops "
                "falling on, the first level that every longer level's SEM stays below, give or take that longer "
                "level's own uncertainty")


def blocking_plateau(curve: list[tuple[int, float, float]], n: int,
                     min_blocks: int = PLATEAU_MIN_BLOCKS) -> dict | None:
    """The plateau of a ``blocking_curve`` of ``n`` samples, by a simple rule (``PLATEAU_RULE``): only levels with at
    least ``min_blocks`` blocks count; skip the dip that a σ series' short-time anticorrelation makes before the curve
    rises (start at the first level whose next level is not lower by more than that level's uncertainty); the plateau
    is the first level k from there with SEM_j < SEM_k + err_j for every longer level j, i.e. the curve does not rise
    past it by more than the noise of the longer blocks (a pause in the rise that the curve leaves later is not a
    plateau). Returns {"level", "block_samples", "n_blocks", "sem", "sem_err"}, or None when even the second-longest
    level is passed (the run is too short for its correlations) or there are fewer than two levels."""
    good = [(k, int(size), float(s), float(e)) for k, (size, s, e) in enumerate(curve)
            if n // max(1, int(size)) >= min_blocks and math.isfinite(s) and math.isfinite(e)]
    start = next((i for i in range(len(good) - 1) if good[i + 1][2] >= good[i][2] - good[i + 1][3]), None)
    if start is None:
        return None
    for i in range(start, len(good) - 1):
        k, size, s, e = good[i]
        if all(sj < s + ej for _kj, _size, sj, ej in good[i + 1:]):
            return {"level": k, "block_samples": size, "n_blocks": n // size, "sem": s, "sem_err": e}
    return None


#: ``ERROR_BARS`` -> the stats key that holds it
_ERROR_KEYS = {"blocks": "sem_blocks_mN_m", "half-blocks": "sem_half_blocks_mN_m", "plateau": "sem_plateau_mN_m"}


def error_bars(x: np.ndarray, per_block: int, sample_ps: float, curve: list | None = None) -> dict:
    """The three error bars of the mean of a series ``x`` (``ERROR_BARS``): blocks of ``per_block`` samples, blocks
    half as long, and the blocking plateau (``curve``: its ``blocking_curve``, computed when not given). ``sample_ps``:
    the time between samples. Keys go into a σ stats dict; ``use_error_bar`` then picks the headline."""
    x = np.asarray(x, dtype=float)
    ba = block_average(x, per_block)
    per_half = max(1, int(per_block) // 2)
    bh = block_average(x, per_half)
    plat = blocking_plateau(blocking_curve(x) if curve is None else curve, len(x))
    return {"sem_blocks_mN_m": ba.sem, "sem_half_blocks_mN_m": bh.sem, "n_half_blocks": bh.n_blocks,
            "half_block_ns": per_half * sample_ps / 1e3,
            "sem_plateau_mN_m": plat["sem"] if plat else math.nan,
            "blocking_plateau": ({"block_ps": plat["block_samples"] * sample_ps, "n_blocks": plat["n_blocks"],
                                  "sem_mN_m": plat["sem"], "sem_err": plat["sem_err"], "rule": PLATEAU_RULE}
                                 if plat else None)}


def use_error_bar(stats: dict, error: str = "blocks") -> dict:
    """Make ``error`` (``ERROR_BARS``) the stats' ``sem_mN_m``, the headline error, and record it in ``error_bar``.
    A plateau the curve does not reach (or a missing value) falls back to the blocks: ``error_bar`` then says
    "blocks" and ``error_bar_asked`` what was asked for. Returns ``stats``."""
    if error not in ERROR_BARS:
        raise ValueError(f"error bar {error!r}: {', '.join(ERROR_BARS)}")
    v = stats.get(_ERROR_KEYS[error])
    if v is None or not math.isfinite(float(v)):
        stats["error_bar_asked"] = error
        error = "blocks"
        v = stats.get("sem_blocks_mN_m", stats.get("sem_mN_m"))
    else:
        stats.pop("error_bar_asked", None)
    stats["sem_mN_m"] = v
    stats["error_bar"] = error
    return stats


def error_bar_label(stats: dict, error: str | None = None) -> str:
    """How the report names an error bar of a stats dict: "10 blocks of 1 ns", "20 blocks of 0.5 ns" or "blocking
    plateau at 164 ps, 61 blocks" (``error``: one of ``ERROR_BARS``; default: the stats' headline)."""
    error = error or stats.get("error_bar") or "blocks"
    if error == "half-blocks" and stats.get("n_half_blocks"):
        return f"{stats['n_half_blocks']} blocks of {stats['half_block_ns']:.3g} ns"
    if error == "plateau" and stats.get("blocking_plateau"):
        p = stats["blocking_plateau"]
        return f"blocking plateau at {p['block_ps']:.3g} ps, {p['n_blocks']} blocks"
    return f"{stats.get('n_blocks')} blocks of {_f(stats.get('block_ns'), '.3g')} ns"


def sigma_series(p: np.ndarray, lz: float) -> np.ndarray:
    """σ (mN/m) per sample from rows (step, Pxx, Pyy, Pzz) in atm and the box length Lz in Å."""
    return 0.5 * lz * (p[:, 3] - 0.5 * (p[:, 1] + p[:, 2])) * ATM_A_TO_MN_M


# ---------------------------------------------------------------------------------------------- profiles
def profile_centre(z: np.ndarray, rho: np.ndarray, zlo: float, lz: float) -> float:
    """Centre of mass of a profile in a periodic box: the circular mean of z weighted by density."""
    th = 2.0 * math.pi * (np.asarray(z) - zlo) / lz
    a = math.atan2(float(np.sum(rho * np.sin(th))), float(np.sum(rho * np.cos(th))))
    return zlo + (a % (2.0 * math.pi)) * lz / (2.0 * math.pi)


def centred_profiles(z: np.ndarray, rho: np.ndarray, zlo: float, lz: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Each block rolled by whole bins so its centre sits at the box middle. Returns (distance of each bin from
    the middle, signed (nbins,), rolled profiles (nblocks, nbins), centres per block (nblocks,))."""
    nb = len(z)
    dz = lz / nb
    mid = zlo + 0.5 * lz
    centres = np.array([profile_centre(z, r, zlo, lz) for r in rho])
    rolled = np.array([np.roll(r, int(round((mid - c) / dz))) for r, c in zip(rho, centres)])
    return z - mid, rolled, centres


def unwrap_centres(c: np.ndarray, lz: float) -> np.ndarray:
    if len(c) == 0:
        return c
    d = np.diff(c)
    d -= lz * np.round(d / lz)
    return np.concatenate([[c[0]], c[0] + np.cumsum(d)])


def fit_tanh(dist: np.ndarray, rho: np.ndarray) -> dict[str, float] | None:
    """Fit ρ(|z|) = ½(ρl+ρv) − ½(ρl−ρv)·tanh(2(|z| − z0)/d) to a centred, symmetric profile."""
    from scipy.optimize import curve_fit

    r = np.abs(dist)
    if rho.max() <= 0:
        return None

    def f(x, rl, rv, z0, d):
        return 0.5 * (rl + rv) - 0.5 * (rl - rv) * np.tanh(2.0 * (x - z0) / d)

    rl0 = float(np.median(rho[r < max(2.0, 0.2 * r.max())])) if np.any(r < max(2.0, 0.2 * r.max())) else float(rho.max())
    half = r[rho > 0.5 * rl0]
    z00 = float(half.max()) if len(half) else 0.25 * float(r.max())
    try:
        p, cov = curve_fit(f, r, rho, p0=[rl0, 0.0, z00, 5.0], maxfev=20000)
    except (RuntimeError, ValueError):
        return None
    err = np.sqrt(np.diag(cov)) if np.all(np.isfinite(cov)) else [math.nan] * 4
    return {"rho_liquid": float(p[0]), "rho_vapour": float(p[1]), "z0": float(p[2]), "d": abs(float(p[3])),
            "width_10_90": abs(float(p[3])) * TANH_10_90,
            "err_rho_liquid": float(err[0]), "err_z0": float(err[2]), "err_d": float(err[3])}


# ------------------------------------------------------------------------------------------- the LJ tail
@dataclass
class LJType:
    """One LAMMPS atom type of the run: its LJ ε (kcal/mol) and σ (Å), mass (g/mol) and number of atoms."""
    index: int
    eps: float
    sigma: float
    mass: float
    count: int
    label: str = ""


def tail_integral(rc: float, w: float, n: int = 96) -> float:
    """I(rc, w) = ∫₀¹ ds ∫_rc^∞ dr coth(rs/w) (3s³ − s) / r³ (Å⁻²), for ρ ∝ tanh((z − z0)/w); w = 0: the sharp
    interface, 1/(8 rc²). With t = rc/r the integrand is smooth on (0, 1]², so Gauss-Legendre in s and t suffices."""
    if rc <= 0:
        raise ValueError("the cutoff must be positive")
    if w <= 0:
        return 1.0 / (8.0 * rc * rc)
    x, wq = np.polynomial.legendre.leggauss(n)
    u, wu = 0.5 * (x + 1.0), 0.5 * wq
    s, t = np.meshgrid(u, u, indexing="ij")
    coth = 1.0 / np.tanh(rc * s / (w * t))
    f = t * coth * (3.0 * s**3 - s)
    return float((wu[:, None] * wu[None, :] * f).sum() / (rc * rc))


def _mixed(a: LJType, b: LJType, mixing: str) -> tuple[float, float]:
    eps = math.sqrt(a.eps * b.eps)
    sig = 0.5 * (a.sigma + b.sigma) if mixing == "arithmetic" else math.sqrt(a.sigma * b.sigma)
    return eps, sig


def lj_tail_sigma(types: list[LJType], rho_liquid: float, rho_vapour: float, rc: float, w: float, *,
                  mixing: str = "geometric", pairs: dict[tuple[int, int], tuple[float, float]] | None = None) -> float:
    """The LJ surface tension beyond the cutoff ``rc`` (Å), in mN/m, for a pure liquid whose atoms are ``types``
    (counts over the whole system: only their ratios matter), at liquid and vapour mass densities ``rho_liquid`` and
    ``rho_vapour`` (g/cm³) and tanh width ``w`` (Å, ρ ∝ tanh((z − z0)/w)). ``pairs``: explicit (i, j) -> (ε, σ)
    coefficients that replace the mixing rule. See the module docstring."""
    mass = sum(t.count * t.mass for t in types)
    if mass <= 0 or rho_liquid <= rho_vapour:
        return 0.0
    per_atom = (rho_liquid - max(rho_vapour, 0.0)) * AVOGADRO * 1e-24 / mass   # Δρ of a type, per atom of it, Å⁻³
    total = 0.0
    for a in types:
        for b in types:
            key = (min(a.index, b.index), max(a.index, b.index))
            eps, sig = (pairs or {}).get(key) or _mixed(a, b, mixing)
            total += eps * sig**6 * (a.count * per_atom) * (b.count * per_atom)
    return 12.0 * math.pi * total * tail_integral(rc, w) * KCAL_MOL_A2_TO_MN_M


def _data_types(path: Path) -> tuple[dict[int, float], dict[int, int]]:
    """Masses and atom counts per type from a LAMMPS data file (Atoms styles full, molecular, charge, atomic)."""
    masses: dict[int, float] = {}
    counts: dict[int, int] = {}
    section, col = "", 2
    for line in path.read_text(encoding="utf-8").splitlines():
        text = line.split("#", 1)[0].strip()
        head = line.strip()
        if not text:
            continue
        word = text.split()[0]
        if word.isalpha() or word[0].isalpha():
            section = word
            if section == "Atoms":
                style = head.split("#", 1)[1].strip().split()[0] if "#" in head else "full"
                col = 1 if style in ("atomic", "charge") else 2
            continue
        tok = text.split()
        if section == "Masses" and len(tok) >= 2:
            masses[int(tok[0])] = float(tok[1])
        elif section == "Atoms" and len(tok) > col:
            t = int(tok[col])
            counts[t] = counts.get(t, 0) + 1
    return masses, counts


def read_lj_types(folder: str | Path) -> tuple[list[LJType], str, dict[tuple[int, int], tuple[float, float]]] | None:
    """The LJ types of a slab folder: ``pair_coeff`` lines of ``ff.params``, the mixing rule of ``in.slab``
    (LAMMPS' default: geometric) and the masses and counts of ``bulk_final.data`` (else ``system.data``).
    None when something is missing or the pair style is not plain 12-6 LJ."""
    folder = Path(folder)
    ff, data = folder / "ff.params", next((folder / n for n in ("bulk_final.data", "system.data")
                                           if (folder / n).is_file()), None)
    if not ff.is_file() or data is None:
        return None
    slab = folder / "in.slab"
    mixing = "geometric"
    if slab.is_file():
        text = slab.read_text(encoding="utf-8")
        style = re.search(r"^\s*pair_style\s+(\S+)", text, re.M)
        if style and not style.group(1).startswith("lj/cut"):
            return None
        mix = re.search(r"^\s*pair_modify\s.*\bmix\s+(geometric|arithmetic|sixthpower)", text, re.M)
        if mix:
            mixing = mix.group(1)
    if mixing == "sixthpower":
        return None
    own: dict[int, tuple[float, float, str]] = {}
    pairs: dict[tuple[int, int], tuple[float, float]] = {}
    for line in ff.read_text(encoding="utf-8").splitlines():
        body, _, comment = line.partition("#")
        tok = body.split()
        if len(tok) >= 5 and tok[0] == "pair_coeff":
            try:
                i, j, eps, sig = int(tok[1]), int(tok[2]), float(tok[3]), float(tok[4])
            except ValueError:
                return None                      # wildcards or another style's coefficients
            if i == j:
                own[i] = (eps, sig, comment.strip())
            else:
                pairs[(min(i, j), max(i, j))] = (eps, sig)
    masses, counts = _data_types(data)
    if not own or not counts or any(t not in own or t not in masses for t in counts):
        return None
    types = [LJType(t, own[t][0], own[t][1], masses[t], n, own[t][2]) for t, n in sorted(counts.items())]
    return types, mixing, pairs


# ------------------------------------------------------------------------------------------------- analysis
def _segments(folder: Path) -> list[dict]:
    """The segments of the folder's run.json (SIM-1): part, machine, variant, threads, steps, ns/day, exit."""
    p = folder / "run.json"
    try:
        run = json.loads(p.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return []
    keys = ("n", "part", "machine", "variant", "threads", "first_step", "last_step", "ns", "ns_per_day", "status")
    return [{k: s.get(k) for k in keys} for s in run.get("segments", [])]


def _setup(folder: Path) -> dict:
    p = folder / "liquid_setup.json"
    return json.loads(p.read_text(encoding="utf-8")) if p.is_file() else {}


def sim_engine(folder: Path) -> str:
    """The engine of a run folder's run.json ("lammps" when there is none)."""
    try:
        return json.loads((Path(folder) / "run.json").read_text(encoding="utf-8")).get("engine") or "lammps"
    except (OSError, ValueError):
        return "lammps"


def _ta_every_fs(folder: Path, dt: float) -> float:
    """fs between the run's on-the-fly test-area samples: the ``# ta_every`` line of ``test_area.txt`` (TA-DEFAULT:
    the default's interval is decided at run time), else the folder's ``ta_every`` (a file from before)."""
    from . import openmm_sigma as OS

    setting = OS.read_ta_setting(folder)
    if setting and setting.get("every"):
        return float(setting["every"]) * dt
    cfg = _setup(folder).get("config", {})
    ta = cfg.get("ta_every")
    return float(ta if isinstance(ta, (int, float)) and ta > 0 else 1) * dt


def ta_setting_text(setting: dict | None) -> str:
    """The on-the-fly test-area interval for the report: "every 200 fs, the default on a GPU with FP64" or "every 50
    fs, as set" (TA-DEFAULT); "" when the file does not say (before TA-DEFAULT)."""
    if not setting or not setting.get("every"):
        return ""
    fs = f"every {float(setting['every_fs']):g} fs"
    if setting.get("source") == "default":
        return f"{fs}, the default on a GPU with FP64"
    return f"{fs}, as set (--ta-every {int(setting['every'])})"


def _sigma_stats(steps: np.ndarray, sig: np.ndarray, dt: float, skip_steps: int, block_ns: float, min_blocks: int,
                 notes: list[str], error: str = "blocks") -> dict:
    """Block average, statistical inefficiency and blocking curve of a σ series (steps, mN/m) after ``skip_steps``,
    with the three error bars (``error_bars``) and ``error`` as ``sem_mN_m`` (``use_error_bar``)."""
    keep = steps >= skip_steps
    st, x = steps[keep], sig[keep]
    if len(x) < 8:
        raise ValueError(f"only {len(x)} σ samples after the first {skip_steps * dt / 1e6:g} ns: the production run "
                         "has not started (or use --skip-ns)")
    every = float(np.median(np.diff(st))) if len(st) > 1 else 1.0
    dt_sample_ns = every * dt / 1e6
    span_ns = (st[-1] - st[0] + every) * dt / 1e6
    per_block = int(round(block_ns / dt_sample_ns))
    nb = len(x) // max(1, per_block)
    if nb < min_blocks:
        per_block = max(1, len(x) // min_blocks)
        notes.append(f"production is {span_ns:.3g} ns: fewer than {min_blocks} blocks of {block_ns:g} ns, so "
                     f"{min_blocks} blocks of {per_block * dt_sample_ns:.3g} ns were used (a rough error bar)")
    ba = block_average(x, per_block)
    g = statistical_inefficiency(x)
    sem_g = float(x.std(ddof=1) * math.sqrt(g / len(x)))
    curve = blocking_curve(x)
    half = len(x) // 2
    out = {"mean_mN_m": ba.mean, "sem_mN_m": ba.sem, "n_blocks": ba.n_blocks,
           "block_ns": per_block * dt_sample_ns, "block_means_mN_m": ba.block_means,
           "statistical_inefficiency": g, "correlation_time_ps": 0.5 * (g - 1.0) * dt_sample_ns * 1e3,
           "sem_from_inefficiency_mN_m": sem_g, "n_samples": int(len(x)), "sample_every_fs": every * dt,
           "production_ns": span_ns, "first_half_mN_m": float(x[:half].mean()), "second_half_mN_m": float(x[half:].mean()),
           "blocking_curve": [{"block_ps": s * dt_sample_ns * 1e3, "sem_mN_m": e, "sem_err": u} for s, e, u in curve]}
    out.update(error_bars(x, per_block, dt_sample_ns * 1e3, curve))         # SIGMA-ERR-1
    use_error_bar(out, error)
    settle = sig[steps < skip_steps]
    if len(settle):
        out["settle_mean_mN_m"] = float(settle.mean())
    return out


def frame_check(check: dict, kb_stats: dict) -> dict:
    """The frame check as a systematic term beside the on-the-fly σ: the offset (on the fly − double-precision rerun on
    the same frames) with its error, its size against σ and σ's statistical error, what it means (the samples'
    precision bias, or an OpenMM-vs-LAMMPS difference when both evaluations are double precision), and ``ok`` (below
    ``FRAME_CHECK_STAT`` x the statistical error or ``FRAME_CHECK_REL`` of σ). ``strict_ok``: compare_series' own
    verdict (within 0.1 mN/m + 2 SE), which decides whether the frames may be thinned."""
    off, ose = float(check["mean_diff_mN_m"]), float(check["sem_diff_mN_m"])
    sigma, stat = float(kb_stats["mean_mN_m"]), float(kb_stats.get("sem_mN_m") or math.nan)
    rel = off / sigma if sigma else math.nan
    ratio = abs(off) / stat if stat and math.isfinite(stat) else math.nan
    prec = str(kb_stats.get("sigma_precision") or "")
    if prec == "double":
        meaning = ("an OpenMM-vs-LAMMPS implementation difference: both evaluate the same frames in double precision")
    elif prec in ("single", "mixed"):
        meaning = f"the bias of the run's {prec}-precision samples against double precision"
    elif prec.startswith("mixed segments"):
        meaning = "segments sampled at different precisions: precision bias and implementation difference together"
    else:
        meaning = ("the samples' precision is not recorded (a file from before GPU-SCREEN-2): a precision bias or an "
                   "implementation difference")
    ok = (math.isfinite(ratio) and ratio < FRAME_CHECK_STAT) or (math.isfinite(rel) and abs(rel) < FRAME_CHECK_REL)
    return {"offset_mN_m": off, "offset_sem_mN_m": ose, "n": int(check["n"]), "rms_diff_mN_m": check.get("rms_diff_mN_m"),
            "relative": rel, "of_stat_error": ratio, "precision": prec, "meaning": meaning, "ok": bool(ok),
            "strict_ok": bool(check.get("ok"))}


def frame_check_line(fc: dict) -> dict:
    """The report's ok/warn line for ``frame_check``."""
    detail = (f"on the fly − rerun = {fc['offset_mN_m']:+.3f} ± {fc['offset_sem_mN_m']:.3f} mN/m over {fc['n']} frames "
              f"({fc['relative']:+.1%} of σ, {fc['of_stat_error']:.2f} x its statistical error; rms "
              f"{_f(fc.get('rms_diff_mN_m'), '.2f')}): {fc['meaning']}")
    if fc["ok"]:
        detail += "; small next to σ's statistical error"
    else:
        detail += (f"; more than {FRAME_CHECK_STAT:g} x the statistical error and {FRAME_CHECK_REL:.0%} of σ: compare σ "
                   "with the rerun's (the secondary line), or report it corrected (--sigma-estimator corrected)")
    return {"check": "on-the-fly sigma vs the double-precision rerun", "ok": fc["ok"], "warn": not fc["ok"],
            "detail": detail}


def corrected_by_offset(kb_stats: dict, check: dict) -> dict:
    """The on-the-fly σ statistics minus the frame check's mean offset (means, block means, halves); the standard
    errors combine the series' and the offset's in quadrature. ``estimator`` "corrected"; ``uncorrected_mean_mN_m``
    and ``offset_mN_m`` / ``offset_sem_mN_m`` keep what was done. Stored in every report with a frame check; the
    headline only with ``estimator="corrected"``."""
    off, ose = float(check["mean_diff_mN_m"]), float(check["sem_diff_mN_m"])
    out = dict(kb_stats)
    for k in ("mean_mN_m", "first_half_mN_m", "second_half_mN_m", "settle_mean_mN_m"):
        if k in out and out[k] is not None:
            out[k] = float(out[k]) - off
    out["block_means_mN_m"] = [float(b) - off for b in kb_stats.get("block_means_mN_m") or []]
    for k in ("sem_mN_m", "sem_from_inefficiency_mN_m", *_ERROR_KEYS.values()):
        if k in out and out[k] is not None and math.isfinite(float(out[k])):
            out[k] = math.hypot(float(out[k]), ose)
    out.update(estimator="corrected", uncorrected_mean_mN_m=kb_stats["mean_mN_m"],
               uncorrected_sem_mN_m=kb_stats["sem_mN_m"], offset_mN_m=off, offset_sem_mN_m=ose,
               source=f"{kb_stats.get('source', 'on the fly')}, corrected by the frame check "
                      f"({off:+.3f} ± {ose:.3f} mN/m)")
    return out


def error_setting() -> str:
    """The headline error bar the settings ask for (``engines.md_sigma_error``, SIGMA-ERR-1): one of ``ERROR_BARS``,
    "blocks" when unset, unknown or unreadable. ``md surface-tension`` without ``--sigma-error`` and the Simulate
    panel use it."""
    try:
        from .. import settings as settings_mod

        value = str(settings_mod.load().engines.md_sigma_error or "blocks").strip().lower()
    except Exception:  # noqa: BLE001 - a broken settings file never stops an analysis
        return "blocks"
    return value if value in ERROR_BARS else "blocks"


def analyze(folder: str | Path, *, skip_ns: float | None = None, block_ns: float = 1.0,
            min_blocks: int = 4, isotropy: bool = True, estimator: str = "on-the-fly",
            error: str = "blocks") -> dict:
    """The surface tension, densities and checks of a finished (or running) slab folder. ``isotropy``: also the
    molecules' order after the bulk and per production block (``md.isotropy``; reads the saved frames).
    ``estimator``: which σ leads an OpenMM run's report (``ESTIMATORS``); ``sigma_estimator`` records the one used.
    ``error``: which error bar is each σ's ``sem_mN_m`` (``ERROR_BARS``; the others are stored beside it);
    ``sigma_error`` records the one asked for, each σ's ``error_bar`` the one used."""
    if estimator not in ESTIMATORS:
        raise ValueError(f"estimator {estimator!r}: {', '.join(ESTIMATORS)}")
    if error not in ERROR_BARS:
        raise ValueError(f"error bar {error!r}: {', '.join(ERROR_BARS)}")
    folder = Path(folder)
    setup = _setup(folder)
    cfg = setup.get("config", {})
    notes: list[str] = []
    checks: list[dict] = []
    box = read_slab_box(folder / "slab_box.txt")
    lz, zlo = box["lz"], box["zlo"]
    dt = box.get("dt", cfg.get("timestep", 1.0))
    settle_steps = box.get("settle_steps", round(cfg.get("settle_ns", 2.0) * 1e6 / dt))
    skip_steps = settle_steps if skip_ns is None else round(skip_ns * 1e6 / dt)
    openmm = (sim_engine(folder) == "openmm")
    out: dict = {"folder": str(folder), "generator": f"QuantaBench {__version__}",
                 "analyzed": datetime.now().isoformat(timespec="seconds"),
                 "molecule": setup.get("molecule", {}).get("name"), "smiles": setup.get("molecule", {}).get("smiles"),
                 "forcefield": setup.get("molecule", {}).get("label"), "dispersion": cfg.get("dispersion"),
                 "temperature_K": box.get("T", cfg.get("temperature")), "cutoff_A": box.get("rc", cfg.get("cutoff")),
                 "n_molecules": setup.get("n_molecules"), "box_A": [box.get("lx"), box.get("ly"), lz],
                 "bulk_lz_A": box.get("bulk_lz"), "timestep_fs": dt, "skip_ns": skip_steps * dt / 1e6}

    # --- σ from the pressure tensor (an OpenMM run: its rerun, and its on-the-fly samples; OPENMM-1) ---
    pt_path = folder / "pressure_tensor.txt"
    kb = None
    if (folder / "sigma_kb.txt").is_file():
        from . import openmm_sigma as OS

        kb = OS.read_kb(folder)
    rerun_stats = None
    p = None
    if pt_path.is_file():
        p = read_pressure_tensor(pt_path)
        if (p[:, 0] >= skip_steps).sum() >= 8 or kb is None:
            rerun_stats = _sigma_stats(p[:, 0], sigma_series(p, lz), dt, skip_steps, block_ns, min_blocks, notes,
                                       error)
            prod = p[p[:, 0] >= skip_steps]
            rerun_stats["pressure_atm"] = {"Pxx": float(prod[:, 1].mean()), "Pyy": float(prod[:, 2].mean()),
                                           "Pzz": float(prod[:, 3].mean())}
    elif kb is None:
        raise FileNotFoundError(f"{pt_path}: no pressure tensor (an OpenMM run: md surface-tension reruns its frames)")
    kb_stats = None
    if kb is not None and (kb[:, 0] >= skip_steps).sum() >= 8:
        kb_stats = _sigma_stats(kb[:, 0], kb[:, 1], dt, skip_steps, block_ns, min_blocks, [], error)
        kb_stats["source"] = "on the fly, the run's own engine (sigma_kb.txt)"
        from . import openmm_sigma as OS

        prec = OS.read_kb_precision(folder)          # GPU-SCREEN-2: where the samples were evaluated
        if prec:
            kb_stats["sigma_precision"] = prec["precision"]
            kb_stats["sigma_precision_segments"] = prec["segments"]
            if prec["precision"] == "double":
                kb_stats["source"] = "on the fly in double precision (sigma_kb.txt)"
            elif not prec["precision"].startswith("mixed segments"):
                kb_stats["source"] = f"on the fly at the run's {prec['precision']} precision (sigma_kb.txt)"
            else:
                notes.append(f"the on-the-fly σ samples were evaluated at different precisions in different segments "
                             f"({prec['precision'][len('mixed segments: '):]}): a run resumed on another machine")
        if rerun_stats is not None:
            from . import openmm_sigma as OS

            rs = {int(s): v for s, v in zip(p[:, 0], sigma_series(p, lz))}
            kb_stats["check"] = OS.compare_series(kb, rs, skip_steps)
    if openmm:
        out["engine"] = "openmm"
    if kb_stats is None and rerun_stats is None:
        raise ValueError(f"fewer than 8 σ samples after the first {skip_steps * dt / 1e6:g} ns: the production run "
                         "has not started (or use --skip-ns)")
    # Brandon (2026-11-29): σ is the on-the-fly mean as measured; the frame check is a systematic term beside it, the
    # corrected value is stored, and it or the rerun lead the report only when asked for (``estimator``)
    chk0 = (kb_stats or {}).get("check")
    if kb_stats is not None and chk0:
        fc = frame_check(chk0, kb_stats)
        out["sigma_frame_check"] = fc
        out["sigma_corrected"] = corrected_by_offset(kb_stats, chk0)
        checks.append(frame_check_line(fc))
    if kb_stats is None:
        main = rerun_stats
        main["estimator"] = "rerun" if openmm else "pressure tensor"
        if openmm:
            main["source"] = "rerun of the saved frames in double precision (pressure_tensor.txt)"
        if estimator != "on-the-fly":
            notes.append(f"--sigma-estimator {estimator}: the run has no on-the-fly samples, so σ is the "
                         f"{main['estimator']}'s")
    elif estimator == "rerun" and rerun_stats is not None:
        main = rerun_stats
        main["estimator"] = "rerun"
        main["source"] = "rerun of the saved frames in double precision (pressure_tensor.txt), as asked"
        out["sigma_on_the_fly"] = kb_stats
    elif estimator == "corrected" and "sigma_corrected" in out:
        main = out["sigma_corrected"]
        out["sigma_on_the_fly"] = kb_stats
        out["sigma_rerun"] = {**rerun_stats, "source": "rerun of the saved frames in double precision"}
    else:
        main = kb_stats
        main["estimator"] = "on-the-fly" if chk0 else "on-the-fly, unchecked"
        if rerun_stats is not None:
            out["sigma_rerun"] = {**rerun_stats, "source": "rerun of the saved frames in double precision"}
        if estimator != "on-the-fly":
            notes.append(f"--sigma-estimator {estimator}: no {'frame check' if estimator == 'corrected' else 'rerun'} "
                         "yet, so σ is the on-the-fly samples'")
        if not chk0:
            notes.append("σ from the run's on-the-fly samples, not yet checked against a double-precision rerun of "
                         "its frames (md surface-tension reruns them)")
    if rerun_stats is not None and "pressure_atm" in rerun_stats and "pressure_atm" not in main:
        main["pressure_atm"] = rerun_stats["pressure_atm"]
    out["sigma"] = main
    out["sigma_estimator"] = main.get("estimator", "")
    out["sigma_error"] = error                      # SIGMA-ERR-1: the error bar asked for; main["error_bar"]: the one used
    if main.get("error_bar_asked"):
        notes.append(f"--sigma-error {error}: the blocking curve has no plateau with at least {PLATEAU_MIN_BLOCKS} "
                     f"blocks (still rising: the run is short for its correlations), so σ's error bar comes from the "
                     f"{error_bar_label(main, 'blocks')}")
    ba_mean, ba_sem = main["mean_mN_m"], main["sem_mN_m"]
    if main["n_blocks"] >= 2 and abs(main["first_half_mN_m"] - main["second_half_mN_m"]) > 3 * max(ba_sem, 1e-9) * math.sqrt(2):
        checks.append({"check": "sigma drift", "ok": False,
                       "detail": f"first half {main['first_half_mN_m']:.2f}, second half "
                                 f"{main['second_half_mN_m']:.2f} mN/m: not converged or not equilibrated"})
    min_ns = 7.0
    checks.append({"check": "production length", "ok": main["production_ns"] >= min_ns,
                   "detail": f"{main['production_ns']:.3g} ns (Tsige & Grest 2008 needed at least 7 ns for "
                             "perfluoroalkanes)"})
    if openmm and (folder / "test_area.txt").is_file():
        from . import openmm_sigma as OS

        ta = OS.test_area_sigma(folder, float(out.get("temperature_K") or 298.15), skip_steps,
                                block=max(1, int(main["n_samples"] / max(1, main["n_blocks"]) * main["sample_every_fs"]
                                                 / max(1.0, _ta_every_fs(folder, dt)))), error=error, dt_fs=dt)
        if ta:
            out["sigma_test_area"] = ta
    ta_frames = test_area_on_frames(folder, main)          # md test-area's σ on the saved frames (SIGMA-TA)
    if ta_frames:
        out["sigma_test_area_frames"] = ta_frames

    # --- densities from the profiles ---
    prof_path = folder / "density_profile.txt"
    if prof_path.is_file():
        steps, z, rho = read_profiles(prof_path)
        keep = steps > skip_steps
        if keep.sum() >= 1:
            dist, rolled, centres = centred_profiles(z, rho[keep], zlo, lz)
            avg = rolled.mean(axis=0)
            fit = fit_tanh(dist, avg)
            dens: dict = {"n_profiles": int(keep.sum()), "bin_A": float(np.median(np.diff(z))),
                          "profile_z_A": [float(v) for v in dist], "profile_g_cm3": [float(v) for v in avg]}
            if fit:
                dens["tanh_fit"] = fit
                inner = np.abs(dist) < fit["z0"] - 2.0 * fit["d"]
                outer = np.abs(dist) > fit["z0"] + 3.0 * fit["d"]
                if inner.sum() >= 3:
                    per_block_plateau = rolled[:, inner].mean(axis=1)
                    dens["plateau_g_cm3"] = float(per_block_plateau.mean())
                    dens["plateau_sem_g_cm3"] = (float(per_block_plateau.std(ddof=1) / math.sqrt(len(per_block_plateau)))
                                                 if len(per_block_plateau) > 1 else math.nan)
                    dens["plateau_width_A"] = float(2.0 * (fit["z0"] - 2.0 * fit["d"]))
                else:
                    notes.append("no bulk-like plateau: the slab is thinner than its two interfaces")
                if outer.sum() >= 3:
                    dens["vapour_g_cm3"] = float(avg[outer].mean())
                dens["slab_thickness_gibbs_A"] = 2.0 * fit["z0"]
            uc = unwrap_centres(centres, lz)
            dens["centre_drift_A"] = float(uc[-1] - uc[0]) if len(uc) > 1 else 0.0
            dens["centre_max_excursion_A"] = float(np.max(np.abs(uc - uc[0]))) if len(uc) else 0.0
            out["density"] = dens
            checks.append({"check": "slab drift", "ok": dens["centre_max_excursion_A"] < 5.0,
                           "detail": f"centre moved {dens['centre_drift_A']:+.2f} Å (max {dens['centre_max_excursion_A']:.2f} Å)"})
        else:
            notes.append("no density profile after the settle time yet (profiles are written every 10 ps)")
    # --- bulk ---
    bulk_path = folder / "bulk_density.txt"
    if bulk_path.is_file():
        b = read_bulk_density(bulk_path)
        if len(b) >= 4:
            second = b[len(b) // 2:, 1]
            bb = block_average(second, max(1, len(second) // 5))
            out["bulk"] = {"density_g_cm3": float(second.mean()), "sem_g_cm3": bb.sem,
                           "last_half_ns": float((b[-1, 0] - b[len(b) // 2, 0]) * dt / 1e6),
                           "box_A": [float(b[len(b) // 2:, k].mean()) for k in (3, 4, 5)]}
    if "bulk" in out and "density" in out and "plateau_g_cm3" in out["density"]:
        rb, rp = out["bulk"]["density_g_cm3"], out["density"]["plateau_g_cm3"]
        rel = (rp - rb) / rb
        out["density"]["plateau_vs_bulk"] = rel
        checks.append({"check": "slab centre at the bulk density", "ok": abs(rel) < 0.01,
                       "detail": f"plateau {rp:.4f} vs bulk NPT {rb:.4f} g/cm3 ({rel:+.2%})"})
    # --- isotropy (SLAB-START-1): the bulk's order after its NPT, the slab's per production block ---
    if isotropy:
        _isotropy(folder, out, main, checks, notes, skip_steps=skip_steps, dt=dt, bulk_lz=box.get("bulk_lz"))
    # --- did the backbone torsions move (CONF-CHECK-1)? the start against the end of the slab ---
    try:
        from . import torsion_states as TS

        ts = TS.folder_check(folder)
        if ts:
            out["torsion_states"] = ts
            checks.extend(TS.check_lines(ts))
    except Exception as exc:  # noqa: BLE001 - a check never stops the analysis
        notes.append(f"backbone torsions not compared ({type(exc).__name__}: {exc})")
    # --- references and cost ---
    ref_s, ref_d = cfg.get("reference_sigma"), cfg.get("reference_density")
    if ref_s:
        out["reference"] = {"sigma_mN_m": ref_s, "note": cfg.get("reference_note", ""),
                            "sigma_diff_mN_m": ba_mean - ref_s, "sigma_rel": (ba_mean - ref_s) / ref_s}
    if ref_d and "bulk" in out:
        out.setdefault("reference", {"note": cfg.get("reference_note", "")})["density_g_cm3"] = ref_d
        out["reference"]["density_rel"] = (out["bulk"]["density_g_cm3"] - ref_d) / ref_d
    perf = {stage: log_performance(folder / f"log.{stage}") for stage in ("bulk", "slab")}
    out["performance_ns_day"] = {k: (v[-1] if v else None) for k, v in perf.items()}
    segs = _segments(folder)
    if segs:             # a run of segments (SIM-1): each one's speed, and the stage's from its longest segment
        out["segments"] = segs
        for stage in ("bulk", "slab"):
            mine = [s for s in segs if s["part"] == stage and s.get("ns_per_day")]
            if mine:
                out["performance_ns_day"][stage] = max(mine, key=lambda s: s.get("ns") or 0.0)["ns_per_day"]
    if (cfg.get("dispersion") or "").startswith("cutoff"):
        fit = out.get("density", {}).get("tanh_fit")
        lj = read_lj_types(folder) if fit and out.get("cutoff_A") else None
        if lj:
            types, mixing, pairs = lj
            rc, w = float(out["cutoff_A"]), 0.5 * fit["d"]
            rl, rv = fit["rho_liquid"], max(fit["rho_vapour"], 0.0)
            tail = lj_tail_sigma(types, rl, rv, rc, w, mixing=mixing, pairs=pairs)
            sharp = lj_tail_sigma(types, rl, rv, rc, 0.0, mixing=mixing, pairs=pairs)
            out["sigma"]["tail"] = {"mN_m": tail, "sharp_interface_mN_m": sharp, "w_A": w, "rc_A": rc,
                                    "mixing": mixing, "rho_liquid_g_cm3": rl, "rho_vapour_g_cm3": rv,
                                    "method": "mean-field LJ tail for a tanh profile (Blokhuis et al. 1995)"}
            out["sigma"]["corrected_mN_m"] = ba_mean + tail
            if ref_s:
                out["reference"]["sigma_corrected_rel"] = (ba_mean + tail - ref_s) / ref_s
            notes.append(f"plain LJ cutoff at {rc:g} Å, no tail correction in the slab: the LJ beyond rc adds "
                         f"{tail:.2f} mN/m (sharp interface {sharp:.2f}), computed afterwards from the fitted profile. "
                         "It does not undo the slab's lower density, so compare with the ewald variant")
        else:
            notes.append(f"plain LJ cutoff at {out['cutoff_A']:g} Å without a tail correction in the slab: σ is biased "
                         "low (Ismail et al. 2007: up to 20 % at 12 Å for alkanes); compare with the ewald variant")
    out["checks"] = checks
    out["notes"] = notes
    return out


def test_area_on_frames(folder: str | Path, main: dict) -> dict | None:
    """The test-area σ that ``md test-area`` wrote for ``folder`` (``test_area.json``, SIGMA-TA: on the saved frames, in
    double precision), with its difference from this report's σ (``main``); None when there is none or it is unreadable.
    Both are the raw σ of the run's potential (a cutoff run's LJ tail is added to neither)."""
    try:
        ta = json.loads((Path(folder) / "test_area.json").read_text(encoding="utf-8"))
        s = ta["sigma"]
        mean, sem = float(s["mean_mN_m"]), float(s["sem_mN_m"])
    except (OSError, ValueError, KeyError, TypeError):
        return None
    pm = next((c for c in ta.get("checks") or [] if str(c.get("check", "")).startswith("the +dA")), None)
    out = {"mean_mN_m": mean, "sem_mN_m": sem, "n_frames": int(s.get("n_frames") or 0), "epsilon": ta.get("epsilon"),
           "engine": ta.get("engine"), "analyzed": ta.get("analyzed"),
           "plus_minus_ok": None if pm is None else bool(pm.get("ok"))}
    m_sem = main.get("sem_mN_m")
    if math.isfinite(sem) and m_sem is not None and math.isfinite(float(m_sem)):
        out["vs_sigma"] = {"diff_mN_m": mean - float(main["mean_mN_m"]), "sem_mN_m": math.hypot(sem, float(m_sem))}
    return out


def _isotropy(folder: Path, out: dict, main: dict, checks: list, notes: list, *, skip_steps: int, dt: float,
              bulk_lz: float | None) -> None:
    """``md.isotropy``'s bulk and slab checks into the report (a failure is a note: σ never depends on it)."""
    from . import isotropy as ISO

    try:
        bulk = ISO.read_bulk_isotropy(folder)
        if bulk:
            out["isotropy_bulk"] = bulk
            checks.append(ISO.bulk_check(bulk))
    except Exception as exc:  # noqa: BLE001 - a check never stops the analysis
        notes.append(f"bulk isotropy not computed ({type(exc).__name__}: {exc})")
    try:
        fit = (out.get("density") or {}).get("tanh_fit") or {}
        slab = ISO.slab_isotropy(folder, skip_steps=int(skip_steps), block_steps=int(round(main["block_ns"] * 1e6 / dt)),
                                 n_blocks=int(main["n_blocks"]), dt_fs=dt, z0=fit.get("z0"), d=fit.get("d"),
                                 bulk_lz=bulk_lz, sigma_blocks=main.get("block_means_mN_m") or ())
        if slab:
            out["isotropy_slab"] = slab
            checks.extend(slab["checks"])
    except Exception as exc:  # noqa: BLE001
        notes.append(f"slab isotropy not computed ({type(exc).__name__}: {exc})")


def _jsonable(o):
    if isinstance(o, np.generic):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    return asdict(o)


def _origin(ref: dict, key: str) -> str:
    """"measured" for a value from the measured-data look-up, by the folder's note; else "reference value given at set-up"."""
    from ..chem import measured as MS

    return MS.reference_label(str(ref.get("note") or ""), key)


def write_report(folder: str | Path, result: dict) -> tuple[Path, Path]:
    folder = Path(folder)
    js = folder / "surface_tension.json"
    js.write_text(json.dumps(result, indent=1, default=_jsonable) + "\n", encoding="utf-8")
    md = folder / "surface_tension.md"
    md.write_text(format_report(result), encoding="utf-8")
    return js, md


def _f(x, fmt: str = ".3f") -> str:
    return "n/a" if x is None or (isinstance(x, float) and not math.isfinite(x)) else format(x, fmt)


def error_bar_name(stats: dict, error: str | None = None) -> str:
    """Short name of an error bar for the report: "1-ns blocks", "0.5-ns blocks" or "blocking plateau"."""
    error = error or stats.get("error_bar") or "blocks"
    if error == "plateau":
        return "blocking plateau"
    ns = stats.get("half_block_ns" if error == "half-blocks" else "block_ns")
    return f"{_f(ns, '.3g')}-ns blocks"


def error_bars_text(stats: dict, *, others_only: bool = False) -> str:
    """The error bars of a σ stats dict (SIGMA-ERR-1) for the report, the headline's first and marked unless
    ``others_only``: "**0.63** (10 blocks of 1 ns); 0.55 (20 blocks of 0.5 ns); 1.26 ± 0.12 (blocking plateau at 164
    ps, 61 blocks)". "" for a dict from before SIGMA-ERR-1."""
    if "sem_blocks_mN_m" not in stats:
        return ""
    head = stats.get("error_bar") or "blocks"
    parts = []
    for e in sorted(ERROR_BARS, key=lambda e: e != head):
        if others_only and e == head:
            continue
        v = stats.get(_ERROR_KEYS[e])
        if e == "plateau" and not stats.get("blocking_plateau"):
            parts.append(f"no blocking plateau (the curve still rises at its longest blocks, {PLATEAU_MIN_BLOCKS} or "
                         "more of them)")
            continue
        val = _f(v, ".2f")
        if e == "plateau":
            val += f" ± {_f(stats['blocking_plateau'].get('sem_err'), '.2f')}"
        if e == head and not others_only:
            val = f"**{val}**"
        parts.append(f"{val} ({error_bar_label(stats, e)})")
    return "; ".join(parts)


def format_report(r: dict) -> str:
    s = r["sigma"]
    fc = r.get("sigma_frame_check")
    bar = "" if (s.get("error_bar") or "blocks") == "blocks" else f", {error_bar_name(s)}"
    summary = [f"- σ = {s['mean_mN_m']:.2f} ± {_f(s['sem_mN_m'], '.2f')} mN/m (stat{bar}; "
               f"{r.get('sigma_estimator') or 'σ'})"
               + (f"; frame check: on the fly − rerun = {fc['offset_mN_m']:+.3f} ± {fc['offset_sem_mN_m']:.3f} "
                  f"({fc['relative']:+.1%})" if fc else "")]
    L = [f"# Surface tension: {r.get('molecule')} ({r.get('dispersion')})", "",
         f"- Force field: {r.get('forcefield')}",
         f"- {r.get('n_molecules')} molecules, T = {r.get('temperature_K')} K, cutoff {r.get('cutoff_A')} Å, box "
         f"{' x '.join(_f(v, '.2f') for v in r['box_A'])} Å",
         f"- Production: {s['production_ns']:.3g} ns after skipping {r['skip_ns']:.3g} ns; "
         f"{s['n_samples']} samples every {s['sample_every_fs']:g} fs", *summary, "",
         "| quantity | value |", "|---|---|",
         f"| **σ (mN/m)** | **{s['mean_mN_m']:.2f} ± {_f(s['sem_mN_m'], '.2f')}** ({error_bar_label(s)}) |",
         *([f"| error bars of σ (the headline's first; --sigma-error) | {error_bars_text(s)} |"]
           if "sem_blocks_mN_m" in s else []),
         f"| SEM from the statistical inefficiency | {_f(s['sem_from_inefficiency_mN_m'], '.2f')} (g = "
         f"{_f(s['statistical_inefficiency'], '.1f')}, τ = {_f(s['correlation_time_ps'], '.2f')} ps) |",
         f"| first / second half | {s['first_half_mN_m']:.2f} / {s['second_half_mN_m']:.2f} |"]
    if s.get("pressure_atm"):
        L.append(f"| ⟨Pxx⟩, ⟨Pyy⟩, ⟨Pzz⟩ (atm) | {s['pressure_atm']['Pxx']:.1f}, {s['pressure_atm']['Pyy']:.1f}, "
                 f"{s['pressure_atm']['Pzz']:.1f} |")
    if r.get("engine") == "openmm":           # OPENMM-1: where σ came from, and the other estimates
        L.insert(L.index("|---|---|") + 1, f"| engine | OpenMM; σ: {s.get('source', '')} |")
        if fc:
            L.append(f"| frame check, a systematic term (not in σ) | on the fly − rerun = {fc['offset_mN_m']:+.3f} ± "
                     f"{fc['offset_sem_mN_m']:.3f} mN/m ({fc['relative']:+.1%} of σ, {fc['of_stat_error']:.2f} x its "
                     f"statistical error): {fc['meaning']} |")
        corr = r.get("sigma_corrected")
        if corr and r.get("sigma_estimator") != "corrected":
            L.append(f"| σ corrected by the frame check (not the headline; --sigma-estimator corrected) | "
                     f"{corr['mean_mN_m']:.2f} ± {_f(corr['sem_mN_m'], '.2f')} |")
        if s.get("offset_mN_m") is not None:
            L.append(f"| σ on the fly before the correction | {s['uncorrected_mean_mN_m']:.2f} ± "
                     f"{_f(s['uncorrected_sem_mN_m'], '.2f')} (offset {s['offset_mN_m']:+.3f} ± "
                     f"{s['offset_sem_mN_m']:.3f} subtracted, as asked: --sigma-estimator corrected) |")
        ta_when = ta_setting_text((r.get("sigma_test_area") or {}).get("setting"))
        for key, label in (("sigma_rerun", "σ from the double-precision rerun of the frames"),
                           ("sigma_on_the_fly", f"σ on the fly (not the headline: --sigma-estimator "
                                                f"{r.get('sigma_estimator')})"),
                           ("sigma_test_area", "σ by test-area (second estimate"
                                               + (f"; {ta_when}" if ta_when else "") + ")")):
            x = r.get(key)
            if x:
                more = error_bars_text(x, others_only=True)       # SIGMA-ERR-1
                more = f", {error_bar_label(x)}; other error bars: {more}" if more else ""
                L.append(f"| {label} | {x['mean_mN_m']:.2f} ± {_f(x['sem_mN_m'], '.2f')} ({x['n_samples']} samples"
                         f"{more}) |")
        chk = s.get("check") or (r.get("sigma_on_the_fly") or {}).get("check")
        if chk:
            L.append(f"| on the fly − rerun, same frames | {chk['mean_diff_mN_m']:+.3f} ± {chk['sem_diff_mN_m']:.3f} mN/m "
                     f"({chk['n']} frames, rms {chk['rms_diff_mN_m']:.2f}) |")
        fr = r.get("frames") or {}
        if fr.get("thinned"):
            L.append(f"| saved frames (slab.dcd) | every {fr['frame_keep_every']}th kept after the check passed: "
                     f"{fr['frames_before']:,} → {fr['frames_after']:,} ({fr['bytes_before'] / 1e6:,.0f} → "
                     f"{fr['bytes_after'] / 1e6:,.0f} MB) |")
    if "tail" in s:
        t = s["tail"]
        L.insert(L.index("|---|---|") + 2,
                 f"| σ + LJ tail beyond {t['rc_A']:g} Å (mN/m) | {s['corrected_mN_m']:.2f} (tail +{t['mN_m']:.2f}, "
                 f"w = {t['w_A']:.1f} Å; sharp interface +{t['sharp_interface_mN_m']:.2f}) |")
    taf = r.get("sigma_test_area_frames")
    if taf:
        vs = taf.get("vs_sigma")
        pm = {True: "; ± agree", False: "; **± disagree**"}.get(taf.get("plus_minus_ok"), "")
        L.append(f"| σ by test-area on the saved frames (md test-area, ε {_f(taf.get('epsilon'), 'g')}, "
                 f"{taf.get('engine')}) | {taf['mean_mN_m']:.2f} ± {_f(taf['sem_mN_m'], '.2f')} ({taf['n_frames']} "
                 f"frames{pm})" + (f"; test area − σ = {vs['diff_mN_m']:+.2f} ± {vs['sem_mN_m']:.2f}" if vs else "")
                 + " |")
    b = r.get("bulk")
    if b:
        L.append(f"| bulk NPT density (g/cm³) | {b['density_g_cm3']:.4f} ± {_f(b['sem_g_cm3'], '.4f')} |")
    d = r.get("density")
    if d:
        if "plateau_g_cm3" in d:
            L.append(f"| slab plateau density (g/cm³) | {d['plateau_g_cm3']:.4f} ({_f(d.get('plateau_vs_bulk'), '+.2%')} "
                     f"vs bulk; plateau {d['plateau_width_A']:.1f} Å wide) |")
        if "vapour_g_cm3" in d:
            L.append(f"| vapour density (g/cm³) | {d['vapour_g_cm3']:.2e} |")
        if "tanh_fit" in d:
            t = d["tanh_fit"]
            L.append(f"| tanh fit: ρl, z0, 10-90 width | {t['rho_liquid']:.4f} g/cm³, {t['z0']:.1f} Å, "
                     f"{t['width_10_90']:.1f} Å |")
        L.append(f"| slab drift (Å) | {d['centre_drift_A']:+.2f} (max {d['centre_max_excursion_A']:.2f}) |")
    ref = r.get("reference")
    if ref and "sigma_mN_m" in ref:
        corr = f"; with the tail {ref['sigma_corrected_rel']:+.1%}" if "sigma_corrected_rel" in ref else ""
        L.append(f"| σ to compare with (mN/m), {_origin(ref, 'surface_tension')} | {ref['sigma_mN_m']} ({ref['sigma_rel']:+.1%}{corr}) |")
    if ref and "density_g_cm3" in ref:
        L.append(f"| density to compare with (g/cm³), {_origin(ref, 'density')} | {ref['density_g_cm3']} (bulk {ref['density_rel']:+.1%}) |")
    if ref and (ref.get("note") or "").strip():
        L.append(f"| where these are from | {ref['note']} |")
    perf = r.get("performance_ns_day", {})
    if any(perf.values()):
        L.append(f"| speed (ns/day) | bulk {_f(perf.get('bulk'), '.2f')}, slab {_f(perf.get('slab'), '.2f')} |")
    segs = [s for s in r.get("segments", []) if s.get("last_step") is not None]
    if len(segs) > 1:
        L.append("| segments | " + "; ".join(
            f"{s['part']} {s['first_step']:,}-{s['last_step']:,} {s.get('variant') or ''} x {s.get('threads')} on "
            f"{s.get('machine')}: {_f(s.get('ns_per_day'), '.2f')} ns/day" for s in segs) + " |")
    L += ["", "## Checks", ""]
    L += [f"- {'ok' if c['ok'] else ('**warn**' if c.get('warn') else '**check**')}: {c['check']}: {c['detail']}"
          for c in r.get("checks", [])]
    if r.get("isotropy_slab"):
        from . import isotropy as ISO

        L += ["", "## Isotropy (SLAB-START-1)", "", *ISO.format_slab_table(r["isotropy_slab"])]
    if r.get("notes"):
        L += ["", "## Notes", ""] + [f"- {n}" for n in r["notes"]]
    L += ["", f"σ = (Lz/2)·⟨Pzz − (Pxx+Pyy)/2⟩ (Kirkwood & Buff 1949); 1 atm·Å = {ATM_A_TO_MN_M} mN/m. "
          f"{r['generator']}, {r['analyzed']}.", ""]
    return "\n".join(L)
