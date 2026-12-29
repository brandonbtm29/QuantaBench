"""Surface tension against concentration: how much of a surfactant is at the surface of water, and at which concentration (ISO-1).

    data = read_csv("pfoa.csv")                              # columns such as "c (mM)" and "surface tension (mN/m)"
    fit = fit_isotherm(data, ions=2, model="langmuir")       # Fit: maximum excess, area per molecule, K, CMC, their errors
    fit.area_at(1e-3); fit.concentration_at_area(60.0)       # between concentration and coverage
    compare_films(fit, read_films(["pfbs-60", ...]))         # MD films on water beside the measured curve

**The equations.** Gibbs: the surface excess Γ = −(1/nRT) dσ/d ln c, with n = 1 for a neutral surfactant or an ionic one in much added
salt, and n = 2 for a 1:1 ionic surfactant alone. Three isotherms, each with its equation of state, θ = Γ/Γm:

- ``langmuir`` (Szyszkowski): Kc = θ/(1−θ), σ0 − σ = nRTΓm ln(1 + Kc). Sites that do not feel each other.
- ``volmer``: Kc = y exp(y) with y = θ/(1−θ), σ0 − σ = nRTΓm y. Molecules that move freely and take room: the area per molecule at
  which the pressure rises without limit is nearer their own size.
- ``frumkin``: Kc = θ/(1−θ) exp(−2aθ), σ0 − σ = −nRTΓm [ln(1−θ) + aθ²]. a > 0: the molecules attract each other; a = 0 is Langmuir's.
  a stays under 2, where a real film would condense.

Above the critical micelle concentration (CMC) the free surfactant and σ stay put: with ``cmc="auto"`` a plateau is part of the fit when
the data show one (at least two points on it, and Akaike's criterion better by more than 4).

**The area is a slope.** Any good fit has the surface tension right; the surface excess is its slope, and the largest excess lies beyond
the data. The report therefore also has the area at the top of the curve from the points alone, by a parabola in ln c through those with
more than a third of the largest pressure (``slope_area``; within 5 % on exact Langmuir curves), and says when another equation fits as
well and has another area. For 9 mmol/L ammonium perfluorooctanoate, Wang and Niven's Langmuir curve (2021) has 33.6 mN/m, as measured
(33.5), but 55 Å² per molecule, where neutrons saw 47 ± 2 (Ottewill and Ottewill 1998).

**The errors** are standard errors from the scatter of the points around the fit, carried to the derived numbers by 500 draws.
They say nothing of impurities, a wrong n, or a surface that had not come to rest, which are the usual troubles of such data.

**MD films.** ``md.water_slab`` sets the coverage and gives the surface pressure; nothing there says which concentration makes that
coverage. A measured isotherm does: ``compare_films`` puts each film's area per molecule on the fitted curve and gives the concentration
that would make it, and the pressure the measured curve has there.
"""

from __future__ import annotations

import csv
import math
import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

R = 8.31446261815324
AVOGADRO = 6.02214076e23
WATER_MOLAR = 55.35                          # mol/L at 25 °C
MODELS = ("langmuir", "volmer", "frumkin")
NAMES = {"langmuir": "Langmuir's isotherm (Szyszkowski)", "volmer": "Volmer's isotherm", "frumkin": "Frumkin's isotherm"}
#: concentration units -> mol/L; the mass units need the molar mass
MOLAR = {"mol/l": 1.0, "m": 1.0, "mmol/l": 1e-3, "mm": 1e-3, "mol/m3": 1e-3, "umol/l": 1e-6, "um": 1e-6, "nmol/l": 1e-9, "nm": 1e-9}
MASS = {"g/l": 1.0, "mg/l": 1e-3, "ppm": 1e-3, "ug/l": 1e-6, "ppb": 1e-6, "ng/l": 1e-9, "ppt": 1e-9}
A_MAX = 1.99
MIN_POINTS = 4


class IsothermError(ValueError):
    """The data cannot be read or fitted."""


# ------------------------------------------------------------------------------------------------ the data
@dataclass
class Data:
    c: np.ndarray                            # mol/L, above 0
    sigma: np.ndarray                        # mN/m
    sigma0: float | None = None              # of the liquid without surfactant, when the data have it
    unit: str = "mol/L"                      # as it was given
    name: str = ""
    notes: list[str] = field(default_factory=list)


def _unit(text: str) -> str:
    """The unit as ``MOLAR`` and ``MASS`` write it: "mmol·dm⁻³", "mmol L-1" and "mmol/L" are one."""
    u = re.sub(r"[\s·⋅*^]+", "", str(text)).translate(str.maketrans("µμ³⁻−¹", "uu3--1")).lower()
    u = re.sub(r"(?<=[a-z])/?dm-?3$", "/l", u)
    return re.sub(r"(?<=[a-z])l-1$", "/l", re.sub(r"(?<=[a-z])m-3$", "/m3", u))


def to_molar(values, unit: str, molar_mass: float | None = None) -> np.ndarray:
    """Concentrations in mol/L. "M" and "mM" are molar; the case decides nothing else ("nm" is nmol/L here)."""
    u = _unit(unit)
    v = np.asarray(values, dtype=float)
    if u in MOLAR:
        return v * MOLAR[u]
    if u in MASS:
        if not molar_mass or molar_mass <= 0:
            raise IsothermError(f"concentrations in {unit} need the molar mass (g/mol)")
        return v * MASS[u] / float(molar_mass)
    raise IsothermError(f"unknown concentration unit {unit!r}: mol/L, mM, uM, nM, mol/m3, g/L, mg/L, ug/L or ng/L")


def _header_unit(header: str) -> str:
    """The unit in a column's title: "c (mM)", "conc [mg/L]", "c_mM", "" when it has none."""
    for t in [*re.findall(r"[(\[]([^)\]]+)[)\]]", header), re.split(r"[_/ ,]", header, maxsplit=1)[-1], header.rsplit("_", 1)[-1]]:
        if _unit(t) in MOLAR or _unit(t) in MASS:
            return t.strip()
    return ""


_SIGMA = re.compile(r"sigma|gamma|σ|γ|surface.?tension|mn/?m\b|\bst\b", re.I)
_CONC = re.compile(r"conc|^c\b|^c[_ (\[]|\bmol|\b[munµμ]?m\b|g/l", re.I)


def read_csv(path: str | Path, *, concentration: str = "", tension: str = "", unit: str = "", molar_mass: float | None = None) -> Data:
    """A table with a column of concentrations and one of surface tensions (mN/m), found by their titles or named. A row at
    concentration 0 is the liquid alone."""
    path = Path(path).expanduser()
    text = path.read_text(encoding="utf-8-sig", errors="replace")
    return read_text(text, name=path.stem, concentration=concentration, tension=tension, unit=unit, molar_mass=molar_mass)


def read_text(text: str, *, name: str = "", concentration: str = "", tension: str = "", unit: str = "",
              molar_mass: float | None = None) -> Data:
    """``read_csv`` of the table's text (comma, semicolon, tab or space between the columns), pasted from a spreadsheet for example."""
    lines = [x for x in text.splitlines() if x.strip() and not x.lstrip().startswith("#")]
    if len(lines) < 2:
        raise IsothermError("no table: a line of column titles and one line per point")
    sep = next((s for s in ("\t", ";", ",") if s in lines[0]), None)
    rows = [next(csv.reader([x], delimiter=sep)) if sep else x.split() for x in lines]
    head = [h.strip() for h in rows[0]]

    def number(x) -> float:
        try:
            return float(str(x).strip().replace(",", "." if sep != "," else ""))
        except ValueError:
            return math.nan

    if all(not math.isnan(number(h)) for h in head if h):                 # no titles
        if not unit:
            raise IsothermError("the columns have no titles: give the concentrations' unit")
        head = ["c", "surface tension", *(f"column {i}" for i in range(3, len(head) + 1))]
    else:
        rows = rows[1:]

    def find(given: str, rule, what: str, taken: str = "") -> str:
        if given:
            hit = next((h for h in head if h.lower() == given.strip().lower()), None)
            if hit is None:
                raise IsothermError(f"no column {given!r}: the table has {', '.join(head)}")
            return hit
        hits = [h for h in head if h != taken and rule.search(h)]
        if not hits:
            raise IsothermError(f"no column looks like {what}: name one of {', '.join(head)}")
        return hits[0]

    s_col = find(tension, _SIGMA, "a surface tension")
    c_col = find(concentration, _CONC, "a concentration", s_col)
    u = unit or _header_unit(c_col)
    if not u:
        raise IsothermError(f"which unit has the column {c_col!r}? Put it in the title, such as c (mM), or name it")
    i, j = head.index(c_col), head.index(s_col)
    given = [r for r in rows if len(r) > max(i, j) and (r[i].strip() or r[j].strip())]
    pairs = [(a, b) for r in given if not (math.isnan(a := number(r[i])) or math.isnan(b := number(r[j])))]
    notes = [f"{n} line{'s' * (n > 1)} without two numbers left out"] if (n := len(given) - len(pairs)) else []
    if any(a < 0 for a, _ in pairs):
        raise IsothermError("a concentration is below 0")
    zero = [b for a, b in pairs if a == 0]
    some = sorted((a, b) for a, b in pairs if a > 0)
    if len(some) < MIN_POINTS:
        raise IsothermError(f"{len(some)} points with a concentration above 0: at least {MIN_POINTS}")
    c = to_molar([a for a, _ in some], u, molar_mass)
    sigma = np.array([b for _, b in some])
    if sigma.max() < 1.0:
        raise IsothermError("the surface tensions look like N/m: give them in mN/m")
    return Data(c, sigma, float(np.mean(zero)) if zero else None, u, name, notes)


# ------------------------------------------------------------------------------------------------ the equations
def coverage(kc, a: float = 0.0, model: str = "frumkin") -> np.ndarray:
    """θ at K c. Frumkin's equation by Newton's method; with a = 0 it is Langmuir's."""
    kc = np.asarray(kc, dtype=float)
    if model == "volmer":
        from scipy.special import lambertw

        y = lambertw(kc).real
        return y / (1.0 + y)
    if a == 0.0:
        return kc / (1.0 + kc)
    lo, hi = np.full_like(kc, -60.0), np.full_like(kc, 60.0)                  # y = ln θ/(1−θ), where the equation is smooth
    want = np.log(np.maximum(kc, 1e-300))
    y = np.clip(want, -50.0, 50.0)
    for _ in range(60):                                                       # Newton's step, halving where it leaves the bracket
        theta = 1.0 / (1.0 + np.exp(-y))
        miss = y - 2.0 * a * theta - want
        lo, hi = np.where(miss < 0, y, lo), np.where(miss < 0, hi, y)
        if np.all(np.abs(miss) < 1e-12):
            break
        new = y - miss / (1.0 - 2.0 * a * theta * (1.0 - theta))
        y = np.where((new > lo) & (new < hi), new, 0.5 * (lo + hi))
    return 1.0 / (1.0 + np.exp(-y))


def concentration(theta, a: float = 0.0, model: str = "frumkin") -> np.ndarray:
    """K c at the coverage θ: ``coverage`` turned round."""
    theta = np.asarray(theta, dtype=float)
    y = theta / (1.0 - theta)
    return y * np.exp(y) if model == "volmer" else y * np.exp(-2.0 * a * theta)


def pressure(theta, gamma_max: float, a: float, nrt: float, model: str = "frumkin") -> np.ndarray:
    """σ0 − σ (mN/m) at the coverage θ; ``gamma_max`` in mol/m², ``nrt`` in J/mol."""
    theta = np.asarray(theta, dtype=float)
    reduced = theta / (1.0 - theta) if model == "volmer" else -np.log1p(-theta) - a * theta**2
    with np.errstate(over="ignore"):
        return nrt * gamma_max * 1000.0 * reduced


# ------------------------------------------------------------------------------------------------ the fit
@dataclass
class Fit:
    model: str
    ions: float
    temperature_K: float
    sigma0: float
    gamma_max: float                         # mol/m²
    K: float                                 # L/mol
    a: float                                 # Frumkin's interaction; 0 for Langmuir's
    cmc: float | None                        # mol/L
    rms: float                               # mN/m
    n_points: int
    errors: dict[str, float]                 # one standard error of the numbers in ``numbers()``
    data: Data
    notes: list[str] = field(default_factory=list)
    slope_area: tuple[float, float] | None = None      # Å² at the CMC (or the highest concentration) from the slope alone, and its error
    aicc: float = math.nan                   # Akaike's criterion for few points, to compare fits of the same points

    @property
    def nrt(self) -> float:
        return self.ions * R * self.temperature_K

    def coverage_at(self, c) -> np.ndarray:
        c = np.asarray(c, dtype=float)
        return coverage(self.K * (np.minimum(c, self.cmc) if self.cmc else c), self.a, self.model)

    def sigma_at(self, c) -> np.ndarray:
        return self.sigma0 - pressure(self.coverage_at(c), self.gamma_max, self.a, self.nrt, self.model)

    def area_at(self, c) -> np.ndarray:
        """Å² per molecule at the concentration."""
        return 1e20 / (AVOGADRO * self.gamma_max * self.coverage_at(c))

    def pressure_at_area(self, area) -> np.ndarray:
        """The surface pressure (mN/m) at an area per molecule (Å²); nan where it is denser than the fit allows."""
        theta = 1e20 / (AVOGADRO * self.gamma_max * np.asarray(area, dtype=float))
        with np.errstate(all="ignore"):
            return np.where(theta < 1.0, pressure(np.minimum(theta, 1.0 - 1e-12), self.gamma_max, self.a, self.nrt, self.model), np.nan)

    def concentration_at_area(self, area) -> np.ndarray:
        """mol/L that makes this area per molecule; nan where it is denser than the fit allows."""
        theta = 1e20 / (AVOGADRO * self.gamma_max * np.asarray(area, dtype=float))
        with np.errstate(all="ignore"):
            return np.where(theta < 1.0, concentration(np.minimum(theta, 1.0 - 1e-12), self.a, self.model) / self.K, np.nan)

    def concentration_at_pressure(self, pi: float) -> float | None:
        """mol/L that lowers the surface tension by ``pi`` mN/m, None when the fit does not get there before the CMC."""
        lo, hi = 0.0, 1.0 - 1e-9
        for _ in range(60):                                                   # θ first, then c from θ
            t = 0.5 * (lo + hi)
            lo, hi = (t, hi) if pressure(t, self.gamma_max, self.a, self.nrt, self.model) < pi else (lo, t)
        t = 0.5 * (lo + hi)
        if t <= 0.0 or t >= 1.0 - 1e-8:
            return None
        with np.errstate(over="ignore"):
            c = float(concentration(t, self.a, self.model)) / self.K
        return None if self.cmc and c > self.cmc * (1.0 + 1e-9) else c

    def numbers(self) -> dict[str, float | None]:
        """What the fit says, in the units people use."""
        c20 = self.concentration_at_pressure(20.0)
        top = self.cmc or float(self.data.c.max())
        out = {"gamma_max_umol_m2": 1e6 * self.gamma_max, "area_min_A2": 1e20 / (AVOGADRO * self.gamma_max), "K_L_mol": self.K,
               "frumkin_a": self.a if self.model == "frumkin" else None, "cmc_mM": None if self.cmc is None else 1e3 * self.cmc,
               "sigma_cmc_mN_m": None if self.cmc is None else float(self.sigma_at(self.cmc)),
               "area_top_A2": float(self.area_at(top)),
               "area_slope_A2": self.slope_area[0] if self.slope_area else None, "pC20": None if c20 is None else -math.log10(c20),
               "log_kia_cm": math.log10(0.1 * self.gamma_max * self.K),                    # Γ/c as c goes to 0, for all three equations
               "dG_ads_kJ_mol": -1e-3 * R * self.temperature_K * math.log(self.K * WATER_MOLAR) if self.ions == 1 else None}
        return out

    def to_dict(self) -> dict:
        return {"model": self.model, "ions": self.ions, "temperature_K": self.temperature_K, "sigma0_mN_m": self.sigma0, "rms_mN_m": self.rms,
                "points": self.n_points, **self.numbers(), "errors": dict(self.errors), "notes": list(self.notes)}


def _solve(c, s, sigma0, nrt, model: str, with_cmc: bool, starts=None):
    """(best least-squares result, its parameters as (ln Γm, ln K[, a][, ln cmc])) over several starts."""
    from scipy.optimize import least_squares

    frumkin = model == "frumkin"

    def unpack(x):
        a = float(x[2]) if frumkin else 0.0
        return math.exp(x[0]), math.exp(x[1]), a, (math.exp(x[-1]) if with_cmc else None)

    def miss(x):
        g, k, a, cmc = unpack(x)
        cc = np.minimum(c, cmc) if with_cmc else c
        return sigma0 - pressure(np.minimum(coverage(k * cc, a, model), 1.0 - 1e-13), g, a, nrt, model) - s

    lc = np.log(c)
    slope = max(np.max(-np.diff(s) / np.maximum(np.diff(lc), 1e-9)) if len(c) > 1 else 1.0, 0.5) * 1e-3 / nrt      # mol/m²
    lower = [math.log(1e-8), lc[0] * -1 - 25.0]
    upper = [math.log(1e-4), lc[0] * -1 + 25.0]
    if frumkin:
        lower.append(-15.0)
        upper.append(A_MAX)
    if with_cmc:
        lower.append(lc[0])
        upper.append(lc[-1])
    best = None
    for x0 in starts if starts is not None else [
            [math.log(np.clip(g * slope, 2e-8, 5e-5)), -q, *([0.0] if frumkin else []), *([m] if with_cmc else [])]
            for g in (0.7, 1.4) for q in np.quantile(lc, (0.1, 0.5, 0.9))
            for m in (np.quantile(lc, (0.5, 0.7, 0.85)) if with_cmc else (0.0,))]:
        x0 = np.clip(x0, np.array(lower) + 1e-9, np.array(upper) - 1e-9)
        try:
            r = least_squares(miss, x0, bounds=(lower, upper), x_scale="jac", max_nfev=150)
        except (ValueError, FloatingPointError):
            continue
        if best is None or r.cost < best.cost:
            best = r
    if best is None:
        raise IsothermError("the fit did not work: are the columns the right ones?")
    return best, unpack


def _aicc(r, n: int) -> float:
    k = len(r.x) + 1
    return n * math.log(max(2.0 * r.cost / n, 1e-12)) + 2 * k + (2 * k * (k + 1) / (n - k - 1) if n > k + 1 else math.inf)


def fit_isotherm(data: Data, *, ions: float = 1.0, model: str = "auto", temperature: float = 298.15, sigma0: float | None = None,
                 cmc: str | float | None = "auto", seed: int = 1) -> Fit:
    """``model``: "auto" takes Langmuir's unless another is clearly better (Akaike's criterion by more than 4). ``ions``: Gibbs' n
    (module docstring). ``sigma0``: of the liquid alone; else the data's own, else that of water. ``cmc``: "auto",
    None for no plateau, or a value (mol/L) above which the points are left out."""
    if model == "auto":
        return _choose(data, {"ions": ions, "temperature": temperature, "sigma0": sigma0, "cmc": cmc, "seed": seed})
    if model not in MODELS:
        raise IsothermError(f"unknown model {model!r}: auto, {' or '.join(MODELS)}")
    if not 0.5 <= ions <= 4:
        raise IsothermError("Gibbs' n is 1 (neutral, or ionic in much salt) or 2 (a 1:1 ionic surfactant alone)")
    notes = list(data.notes)
    s0 = sigma0 if sigma0 is not None else data.sigma0
    if s0 is None:
        from ..md.water import surface_tension

        s0 = float(surface_tension(temperature))
        notes.append(f"the surface tension without surfactant is water's, {s0:.2f} mN/m")
    c, s = data.c, data.sigma
    if isinstance(cmc, int | float) and not isinstance(cmc, bool):
        keep = c <= float(cmc)
        c, s = c[keep], s[keep]
    n = len(c)
    need = 2 + (model == "frumkin")
    if n < need + 2:
        raise IsothermError(f"{n} points are too few for {need} parameters and an error")
    if s0 - s.min() < 2.0:
        raise IsothermError(f"the surface tension falls by only {s0 - s.min():.1f} mN/m: too little to fit an isotherm")
    nrt = ions * R * temperature
    r, unpack = _solve(c, s, s0, nrt, model, False)
    chosen = False
    if cmc == "auto" and n >= need + 3:
        r2, unpack2 = _solve(c, s, s0, nrt, model, True)
        above = int((c > unpack2(r2.x)[3] * 1.0001).sum())
        if above >= 2 and _aicc(r2, n) < _aicc(r, n) - 4.0:
            r, unpack, chosen = r2, unpack2, True
    g, k, a, m = unpack(r.x)
    if isinstance(cmc, int | float) and not isinstance(cmc, bool):
        m = float(cmc)
    fit = Fit(model, ions, temperature, float(s0), g, k, a, m, math.sqrt(2.0 * r.cost / n), n, {}, data, notes, aicc=_aicc(r, n))
    fit.errors = _errors(fit, r, unpack, seed)
    fit.slope_area = slope_area(data, fit.sigma0, nrt, fit.cmc)
    if fit.slope_area:
        fit.errors["area_slope_A2"] = fit.slope_area[1]
    _judge(fit, chosen)
    return fit


def _choose(data: Data, options: dict) -> Fit:
    """Langmuir's equation unless another fits clearly better; those that fit as well and have another area are named in the notes."""
    fits = [fit_isotherm(data, model="langmuir", **options)]
    for m in MODELS[1:]:
        try:
            fits.append(fit_isotherm(data, model=m, **options))
        except IsothermError:
            continue                                                          # too few points for one parameter more
    best = min(fits, key=lambda f: f.aicc)
    out = best if best.aicc < fits[0].aicc - 4.0 else fits[0]
    if out is not fits[0]:
        out.notes.append(f"{NAMES[out.model]}, because Langmuir's fits clearly worse ({fits[0].rms:.2f} mN/m around it)")
    top = out.cmc or float(data.c.max())
    for f in fits:
        there, mine = float(f.area_at(top)), float(out.area_at(top))
        far = abs(there / mine - 1.0) > 0.05 or abs(f.gamma_max / out.gamma_max - 1.0) > 0.15
        if f is not out and f.aicc < out.aicc + 4.0 and far:
            out.notes.append(f"{NAMES[f.model]} fits these points as well, with {there:.0f} Å² per molecule there instead of {mine:.0f}, and "
                             f"{1e20 / (AVOGADRO * f.gamma_max):.0f} Å² at the least instead of {1e20 / (AVOGADRO * out.gamma_max):.0f}")
    return out


def slope_area(data: Data, sigma0: float, nrt: float, cmc: float | None = None) -> tuple[float, float] | None:
    """(Å² per molecule, its standard error) at the CMC or the highest concentration, from a parabola of σ in ln c through the points
    under the CMC with more than a third of the largest pressure. None with fewer than 5 of them or no slope."""
    pi = sigma0 - data.sigma
    use = (pi > pi.max() / 3.0) & ((data.c <= cmc * 1.0001) if cmc else True)
    n = int(use.sum())
    if n < 5:
        return None
    top = math.log(cmc or data.c.max())
    x = np.log(data.c[use]) - top                                              # so the slope there is one coefficient
    a = np.vander(x, 3)
    coef, _res, rank, _sv = np.linalg.lstsq(a, data.sigma[use], rcond=None)
    if rank < 3 or coef[1] >= 0:
        return None
    var = float(((a @ coef - data.sigma[use]) ** 2).sum()) / (n - 3) * np.linalg.inv(a.T @ a)[1, 1]
    area = 1e20 * nrt / (AVOGADRO * -coef[1] * 1e-3)
    return area, area * math.sqrt(var) / -coef[1]


def _errors(fit: Fit, r, unpack, seed: int) -> dict[str, float]:
    """Standard errors of ``Fit.numbers`` by drawing the parameters from their covariance."""
    dof = max(1, fit.n_points - len(r.x))
    try:
        cov = np.linalg.inv(r.jac.T @ r.jac) * (2.0 * r.cost / dof)
        draws = np.random.default_rng(seed).multivariate_normal(r.x, cov, size=500, method="eigh")
    except (np.linalg.LinAlgError, ValueError):
        return {}
    got: dict[str, list[float]] = {}
    for x in np.clip(draws, -700, 700):
        g, k, a, m = unpack(x)
        if a >= 2.0:
            continue
        one = Fit(fit.model, fit.ions, fit.temperature_K, fit.sigma0, g, k, a, m if m is not None else fit.cmc, 0.0, 0, {}, fit.data)
        for key, v in one.numbers().items():
            if v is not None and math.isfinite(v):
                got.setdefault(key, []).append(v)
    return {k: float(np.subtract(*np.percentile(v, (84.135, 15.865))) / 2.0) for k, v in got.items() if len(v) > 50}


def _judge(fit: Fit, plateau: bool) -> None:
    """What the reader should know about this fit."""
    top = float(fit.coverage_at(fit.cmc or fit.data.c.max()))
    if top < 0.6:
        fit.notes.append(f"the highest concentration covers only {100 * top:.0f} % of the fit's full surface, so the maximum excess is an "
                         "extrapolation")
    e = fit.errors.get("gamma_max_umol_m2")
    if e and e > 0.25 * 1e6 * fit.gamma_max:
        fit.notes.append("the maximum excess is uncertain by more than a quarter: more points where the surface tension falls steeply")
    area = 1e20 / (AVOGADRO * fit.gamma_max)
    if area < 18.0:
        fit.notes.append(f"{area:.0f} Å² per molecule is less than any chain covers: is n right, and is the surfactant pure?")
    if fit.slope_area and abs(fit.slope_area[0] / float(fit.area_at(fit.cmc or fit.data.c.max())) - 1.0) > 0.1:
        fit.notes.append(f"the area per molecule is less sure than its error: {float(fit.area_at(fit.cmc or fit.data.c.max())):.0f} Å² by this equation, "
                         f"{fit.slope_area[0]:.0f} by the slope of the points alone")
    if plateau and float(fit.data.sigma[fit.data.c < fit.cmc].min(initial=math.inf)) < float(fit.sigma_at(fit.cmc)) - 1.0:
        fit.notes.append("the surface tension dips before its plateau, which usually means a more surface-active impurity")
    if fit.model == "frumkin" and fit.a > 1.9:
        fit.notes.append("the attraction is at its limit: the film would condense, which this equation does not describe")


# ------------------------------------------------------------------------------------------------ MD films beside it
@dataclass
class Film:
    name: str
    area: float                              # Å² per molecule in the film
    pressure: float                          # mN/m
    se: float | None = None
    temperature_K: float | None = None


def read_films(folders: Sequence[str | Path]) -> list[Film]:
    """The films of ``md water-slab`` folders with a report that has the surface pressure (``md water-slab-properties FILM CLEAN``)."""
    from ..md import sim
    from ..md.water_slab_analysis import JSON_NAME

    out = []
    for f in folders:
        f = Path(f).expanduser()
        r = sim.read_json(f / JSON_NAME)
        if not r:
            raise IsothermError(f"{f}: no {JSON_NAME}: run md water-slab-properties on the film and the clean water first")
        if not r.get("per_side"):
            continue                                                          # the clean water itself
        if r.get("pressure_mN_m") is None:
            raise IsothermError(f"{f}: no surface pressure in the report: give md water-slab-properties the clean water's folder too")
        film = (r.get("structure") or {}).get("film") or {}
        out.append(Film(str(r.get("name") or f.name), float(film.get("area_per_molecule_A2") or r["area_per_molecule_A2"]),
                        float(r["pressure_mN_m"]), r.get("pressure_se"), r.get("temperature_K")))
    return sorted(out, key=lambda x: -x.area)


def compare_films(fit: Fit, films: Sequence[Film]) -> list[dict]:
    """One row per film: the concentration that makes its coverage by the measured isotherm, and the pressure measured there."""
    rows = []
    for f in films:
        there, c = float(fit.pressure_at_area(f.area)), float(fit.concentration_at_area(f.area))
        rows.append({"film": f.name, "area_A2": f.area, "pressure_mN_m": f.pressure, "pressure_se": f.se,
                     "measured_pressure_mN_m": None if math.isnan(there) else there, "concentration_mM": None if math.isnan(c) else 1e3 * c,
                     "beyond_cmc": bool(fit.cmc and not math.isnan(c) and c > fit.cmc)})
    return rows


# ------------------------------------------------------------------------------------------------ the report
LABELS = (("gamma_max_umol_m2", "Maximum surface excess", "µmol/m²", 2), ("area_min_A2", "Smallest area per molecule", "Å²", 1),
          ("K_L_mol", "Adsorption constant K", "L/mol", 3), ("frumkin_a", "Interaction a (above 0: attraction)", "", 2),
          ("cmc_mM", "Critical micelle concentration", "mmol/L", 3), ("sigma_cmc_mN_m", "Surface tension there", "mN/m", 1),
          ("area_top_A2", "Area per molecule there", "Å²", 1), ("area_slope_A2", "The same from the slope alone", "Å²", 1), ("pC20", "pC20 (−log c for 20 mN/m less)", "", 2),
          ("log_kia_cm", "log K_ia (surface excess over concentration, dilute)", "K_ia in cm", 2),
          ("dG_ads_kJ_mol", "Free energy of adsorption, mole fraction scale", "kJ/mol", 1))


def number_text(value: float, error: float | None, digits: int) -> str:
    if error is not None and error > 0:
        d = max(0, min(6, 1 - math.floor(math.log10(error))))
        return f"{value:,.{d}f} ± {error:,.{d}f}"
    return f"{value:,.{digits}f}" if abs(value) < 1e4 else f"{value:,.0f}"


def rows(fit: Fit) -> list[tuple[str, str, str]]:
    """(what, value with its error, unit) for a table."""
    got = fit.numbers()
    out = []
    for key, label, unit, d in LABELS:
        if got.get(key) is None:
            continue
        if key == "area_top_A2" and fit.cmc is None:
            label = "Area per molecule at the highest concentration"
        out.append((label, number_text(got[key], fit.errors.get(key), d), unit))
    return out


def format_report(fit: Fit, films: Sequence[Mapping] = ()) -> str:
    out = [f"# Surface tension isotherm{f' of {fit.data.name}' if fit.data.name else ''} at {fit.temperature_K:g} K", "",
           f"{NAMES[fit.model]}, Gibbs' n = {fit.ions:g}, {fit.n_points} points, σ0 = {fit.sigma0:.2f} mN/m. The points scatter by {fit.rms:.2f} mN/m around it.",
           "", "| | Value | Unit |", "|---|---|---|", *(f"| {a} | {b} | {c} |" for a, b, c in rows(fit))]
    if films:
        out += ["", "| Simulated film | Area (Å²) | Π simulated (mN/m) | Π measured there | Concentration that makes it (mmol/L) |", "|---|---|---|---|---|"]
        for f in films:
            c = f["concentration_mM"]
            out.append(f"| {f['film']} | {f['area_A2']:.1f} | {number_text(f['pressure_mN_m'], f['pressure_se'], 1)} | "
                       + ("denser than the fit allows |  |" if c is None else
                          f"{f['measured_pressure_mN_m']:.1f} | {c:.3g}" + (" (above the CMC)" if f["beyond_cmc"] else "") + " |"))
    out += ["", "± is one standard error from the scatter of the points."]
    if fit.notes:
        out += ["", *(f"- {n[0].upper()}{n[1:]}" + ("" if n.endswith("?") else ".") for n in fit.notes)]
    return "\n".join(out) + "\n"


def curve(fit: Fit, n: int = 200) -> list[tuple[float, float, float]]:
    """(mol/L, mN/m, Å² per molecule) along the fit, over the data's range and half a decade below it."""
    lo, hi = math.log10(fit.data.c.min()) - 0.5, math.log10(fit.data.c.max())
    c = np.logspace(lo, hi, n)
    return list(zip(c.tolist(), fit.sigma_at(c).tolist(), fit.area_at(c).tolist()))
