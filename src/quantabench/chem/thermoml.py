"""Measured properties of a pure compound from NIST's ThermoML Archive (DATA-1).

The archive (https://trc.nist.gov/ThermoML/, NIST Thermodynamics Research Center) holds the numerical data of the
articles of five journals (J. Chem. Eng. Data, J. Chem. Thermodyn., Fluid Phase Equilib., Thermochim. Acta, Int. J.
Thermophys.), 2003 to 2019, with an uncertainty for each value. It is the place to look for the numbers a liquid
simulation is judged by: density, surface tension, heat of vaporization, vapour pressure, viscosity.

CONTRACT:

    client = ThermoMLClient(cache=None, offline=False)            # one request at a time, answers cached on disk
    res = client.measurements(inchikey, ["density", ...])         # Result: records, articles found and read
    estimate(res.records, "density", 298.15) -> Estimate | None   # one value at T from every source, with their spread
    parse_article(doc, inchikey) -> [Measurement]                 # one archive JSON document
    identify(text) -> (inchikey, smiles, how)                     # SMILES, InChIKey, or a name or CAS RN (PubChem)

How it asks. ``/ThermoML-API/objects?query=...&ids`` finds the articles that name the compound (its standard InChIKey)
and, per property, the property's own phrase; ``/ThermoML/<doi>.json`` is an article's data. A common solvent is in
hundreds of articles, so each property reads at most ``max_articles`` and the result says how many there were.

What it keeps. Only data sets of the pure compound (or, for the interfacial tension against water, of the compound and water
alone, with nothing dissolved in either), in their stated phase, in the unit ``PROPERTIES`` gives, with the
temperature, the pressure (none: along the saturation line), the standard uncertainty (the archive's expanded one, at
95 %, halved), the sample's purity, the method and the article. Other mixture data are left out.

One value at T (``estimate``). Each article gives its own: at the temperature when it was measured there (0.2 K), else
from a line through its points within ``WINDOW_K`` (against 1/T and in logarithms for the vapour pressure and the
viscosity), never more than ``REACH_K`` outside its range. The value is the median over the articles, the spread half
the range between them: the articles disagree by more than their stated uncertainties often enough that the spread is
the number to look at. Two properties are also derived where nobody measured them: the heat of vaporization from the
slope of the vapour pressures (Clausius-Clapeyron, an ideal vapour) and the thermal expansion from the slope of the
densities; both say so.
"""

from __future__ import annotations

import contextlib
import json
import logging
import math
import re
import sqlite3
import statistics
import threading
import urllib.parse
from collections.abc import Callable, Iterable, Sequence
from dataclasses import asdict, dataclass, field
from pathlib import Path

from .pubchem import USER_AGENT, RateLimiter, ResponseCache, Transport, urllib_transport

_log = logging.getLogger(__name__)

API = "https://trc.nist.gov/ThermoML-API/objects"
ARTICLE = "https://trc.nist.gov/ThermoML"
PREFIX = "20.5000.trc.thermoml/"
SITE = "https://trc.nist.gov/ThermoML/"
ATTRIBUTION = "NIST/TRC ThermoML Archive (trc.nist.gov/ThermoML), articles of 2003 to 2019"
RATE = 3.0                       # requests per second
RETRY_STATUSES = (429, 500, 502, 503, 504)
MAX_ARTICLES = 40                # per property
ENOUGH_ARTICLES = 5              # with this many, a property's other names (a density as a molar volume) are not asked
WINDOW_K = 20.0                  # points this near the temperature shape an article's line
REACH_K = 2.0                    # how far outside its measured range an article may be asked
SAME_K = 0.2
AMBIENT_KPA = 101.325
AMBIENT_TOL_KPA = 25.0
R_KJ = 8.31446261815324e-3


class ThermoMLError(Exception):
    """The archive could not be asked, or its answer not read."""


class NotCached(ThermoMLError):
    """Offline and not in the cache."""


# ------------------------------------------------------------------------------------------------ the properties
@dataclass(frozen=True)
class Property:
    key: str
    label: str
    unit: str
    names: dict                              # ThermoML ePropName -> factor to ``unit``, or a function of (value, M)
    digits: int = 3
    phase: str = "Liquid"                    # "" = any (a transition temperature)
    log: bool = False                        # smooth in ln y against 1/T
    at_temperature: bool = True              # False: a transition point, one number
    partner: str = ""                        # InChIKey of the other compound of a pair ("" = the pure compound)
    elsewhere: str = ""                      # not in this archive: "henry" (Sander's compilation), "iupac" (its pKa tables) or "pubchem" (its experimental records)

    @property
    def words(self) -> str:
        """The label inside a sentence."""
        return self.label[0].lower() + self.label[1:]

    @property
    def phrase(self) -> str:
        """What the archive is searched for: the property's name without its unit."""
        return next(iter(self.names)).rsplit(",", 1)[0]


WATER = "XLYOFNOQVPJJNP-UHFFFAOYSA-N"


def _per_mole(v: float, m: float | None) -> float | None:            # molar volume, m³/mol -> g/cm³
    return m / (v * 1e6) if m and v else None


PROPERTIES: dict[str, Property] = {p.key: p for p in (
    Property("density", "Density", "g/cm³", {"Mass density, kg/m3": 1e-3, "Specific volume, m3/kg": lambda v, m: 1e-3 / v,
                                             "Molar volume, m3/mol": _per_mole,
                                             "Amount density, mol/m3": lambda v, m: v * m * 1e-6 if m else None}, 4),
    Property("surface_tension", "Surface tension", "mN/m", {"Surface tension liquid-gas, N/m": 1e3}, 2),
    Property("interfacial_tension_water", "Interfacial tension against water", "mN/m", {"Interfacial tension, N/m": 1e3}, 2,
             partner=WATER),
    Property("heat_of_vaporization", "Heat of vaporization", "kJ/mol",
             {"Molar enthalpy of vaporization or sublimation, kJ/mol": 1.0}, 2),
    Property("vapor_pressure", "Vapour pressure", "kPa", {"Vapor or sublimation pressure, kPa": 1.0}, 3, log=True),
    Property("viscosity", "Viscosity", "mPa·s", {"Viscosity, Pa*s": 1e3}, 3, log=True),
    Property("thermal_expansion", "Thermal expansion", "10⁻³/K", {"Isobaric coefficient of expansion, 1/K": 1e3}, 3),
    Property("compressibility", "Isothermal compressibility", "1/GPa", {"Isothermal compressibility, 1/kPa": 1e6}, 3),
    Property("heat_capacity", "Heat capacity (constant pressure)", "J/mol/K",
             {"Molar heat capacity at constant pressure, J/K/mol": 1.0,
              "Specific heat capacity at constant pressure, J/K/kg": lambda v, m: v * m * 1e-3 if m else None,
              "Molar heat capacity at saturation pressure, J/K/mol": 1.0}, 1),
    Property("thermal_conductivity", "Thermal conductivity", "W/m/K", {"Thermal conductivity, W/m/K": 1.0}, 4),
    Property("self_diffusion", "Self-diffusion coefficient", "10⁻⁹ m²/s", {"Self diffusion coefficient, m2/s": 1e9}, 3,
             log=True),
    Property("speed_of_sound", "Speed of sound", "m/s", {"Speed of sound, m/s": 1.0}, 1),
    Property("refractive_index", "Refractive index (Na D)", "", {"Refractive index (Na D-line)": 1.0}, 4),
    Property("relative_permittivity", "Relative permittivity (static)", "",
             {"Relative permittivity at zero frequency": 1.0}, 3),
    Property("boiling_point", "Normal boiling point", "K", {"Normal boiling temperature, K": 1.0}, 2, "", False, False),
    Property("melting_point", "Normal melting point", "K", {"Normal melting temperature, K": 1.0}, 2, "", False, False),
    Property("critical_temperature", "Critical temperature", "K", {"Critical temperature, K": 1.0}, 2, "", False, False),
    Property("critical_pressure", "Critical pressure", "MPa", {"Critical pressure, kPa": 1e-3}, 3, "", False, False),
    Property("log_kaw", "Air/water partition coefficient (log Kaw)", "", {}, 2, "", elsewhere="henry"),
    Property("log_kow", "Octanol/water partition coefficient (log Kow)", "", {}, 2, "", False, False, elsewhere="pubchem"),
    Property("water_solubility", "Solubility in water", "mg/L", {}, 0, "", log=True, elsewhere="pubchem"),
    Property("pka", "First acid dissociation constant (pKa)", "", {}, 2, "", elsewhere="iupac"),
    Property("pkah", "pKa of the conjugate acid (of a base)", "", {}, 2, "", elsewhere="iupac"),
)}
#: what a liquid simulation is compared with
DEFAULT_KEYS = ("density", "surface_tension", "heat_of_vaporization", "vapor_pressure", "viscosity")
_BY_NAME = {name: (p, f) for p in PROPERTIES.values() for name, f in p.names.items()}
#: the properties another one can be worked out from when it was not measured
DERIVED = {"heat_of_vaporization": "vapor_pressure", "thermal_expansion": "density"}


def property_keys(names: Iterable[str]) -> list[str]:
    """Keys of ``PROPERTIES`` for what a user wrote ("density", "surface tension", "sigma"); raises ``ValueError``."""
    alias = {"sigma": "surface_tension", "st": "surface_tension", "dhvap": "heat_of_vaporization", "hvap":
             "heat_of_vaporization", "vapour_pressure": "vapor_pressure", "bp": "boiling_point", "mp": "melting_point",
             "tc": "critical_temperature", "pc": "critical_pressure", "cp": "heat_capacity", "rho": "density",
             "ift": "interfacial_tension_water", "interfacial_tension": "interfacial_tension_water",
             "diffusion": "self_diffusion", "kaw": "log_kaw", "henry": "log_kaw", "henrys_law_constant": "log_kaw",
             "kow": "log_kow", "logkow": "log_kow", "logp": "log_kow", "log_p": "log_kow", "pkbh": "pkah", "pkb": "pkah", "base_strength": "pkah", "solubility": "water_solubility", "aqueous_solubility": "water_solubility", "permittivity": "relative_permittivity", "nd": "refractive_index"}
    out: list[str] = []
    for n in names:
        k = re.sub(r"[\s-]+", "_", str(n).strip().lower())
        k = alias.get(k, k)
        if k == "all":
            return list(PROPERTIES)
        if k not in PROPERTIES:
            raise ValueError(f"unknown property {n!r} (choose from {', '.join(PROPERTIES)}, or all)")
        if k not in out:
            out.append(k)
    return out


# ------------------------------------------------------------------------------------------------ one measurement
@dataclass
class Measurement:
    property: str
    value: float
    unit: str
    temperature_K: float | None
    pressure_kPa: float | None               # None: none given (along the saturation line)
    uncertainty: float | None                # one standard uncertainty, in ``unit``
    phase: str
    method: str
    purity: str
    doi: str
    year: str
    journal: str
    title: str
    authors: str
    compound: str

    def to_dict(self) -> dict:
        return asdict(self)

    @property
    def source(self) -> str:
        """"Dias et al. 2005"."""
        return f"{self.authors} {self.year}".strip() or self.doi


def _first(d) -> object:
    """The value of a ThermoML choice element (its one key beside ``tml_elements``)."""
    return next((v for k, v in (d or {}).items() if k != "tml_elements"), None)


def _authors(citation: dict) -> str:
    names = citation.get("sAuthor") or []
    names = [names] if isinstance(names, str) else list(names)
    last = [re.split(r"[,\[]", str(n))[0].strip() for n in names]
    if not last:
        return ""
    return last[0] if len(last) == 1 else f"{last[0]} and {last[1]}" if len(last) == 2 else f"{last[0]} et al."


#: the archive's method codes met most often, in words
_METHODS = {"VIBTUB": "Vibrating tube", "RINGTE": "Ring tensiometer", "CCELL": "Closed cell (static)", "PYC": "Pycnometer",
            "CAPTUB": "Capillary tube", "CAPILRISE": "Capillary rise", "EBULLIO": "Ebulliometer", "PENDROP": "Pendant drop"}


def _method(group: dict) -> str:
    """The measuring method in words ("VIBTUB:UFactor:4" -> "Vibrating tube")."""
    text = str(group.get("eMethodName") or group.get("sMethodName") or "").split(":UFactor", 1)[0].strip()
    return _METHODS.get(text, text)


def _purity(compound: dict, sample: int | None) -> str:
    """The stated purity of the sample used, after its last purification step."""
    for s in compound.get("Sample") or []:
        if sample is not None and s.get("nSampleNm") != sample:
            continue
        steps = s.get("purity") or []
        for p in reversed(steps):
            for key, what in (("nPurityMol", "mol %"), ("nPurityMass", "wt %"), ("nPurityVol", "vol %")):
                if p.get(key) is not None:
                    return f"{p[key]:g} {what}" if isinstance(p[key], int | float) else f"{p[key]} {what}"
    return ""


def molar_mass(formula: str) -> float | None:
    """g/mol of a ThermoML formula ("C6F14"); None when it cannot be read."""
    from rdkit import Chem

    table = Chem.GetPeriodicTable()
    parts = re.findall(r"([A-Z][a-z]?)(\d*)", formula or "")
    if not parts or "".join(a + b for a, b in parts) != (formula or ""):
        return None
    try:
        return sum(table.GetAtomicWeight("H" if a == "D" else a) * int(b or 1) for a, b in parts)
    except RuntimeError:
        return None


def parse_article(doc: dict, inchikey: str) -> list[Measurement]:
    """Every value of ``PROPERTIES`` that the article ``doc`` (the archive's JSON) gives for the pure compound, or for it and
    the property's ``partner``."""
    cit = doc.get("Citation") or {}
    comp = next((c for c in doc.get("Compound") or [] if c.get("sStandardInChIKey") == inchikey), None)
    if comp is None:
        return []
    org = (comp.get("RegNum") or {}).get("nOrgNum")
    key_of = {(c.get("RegNum") or {}).get("nOrgNum"): str(c.get("sStandardInChIKey") or "") for c in doc.get("Compound") or []}
    mass = molar_mass(str(comp.get("sFormulaMolec") or ""))
    common = comp.get("sCommonName") or [""]
    name = common if isinstance(common, str) else str(common[0])
    head = {"doi": str(cit.get("sDOI") or ""), "year": str(cit.get("yrPubYr") or ""),
            "journal": str(cit.get("sPubName") or ""), "title": str(cit.get("sTitle") or ""),
            "authors": _authors(cit), "compound": name}
    out: list[Measurement] = []
    for data in doc.get("PureOrMixtureData") or []:
        comps = data.get("Component") or []
        own = next((c for c in comps if (c.get("RegNum") or {}).get("nOrgNum") == org), None)
        if own is None or len(comps) > 2:
            continue
        partner = next((key_of.get((c.get("RegNum") or {}).get("nOrgNum"), "?") for c in comps if c is not own), "")
        purity = _purity(comp, own.get("nSampleNm"))
        props = {}
        for p in data.get("Property") or []:
            group = _first((p.get("Property-MethodID") or {}).get("PropertyGroup")) or {}
            hit = _BY_NAME.get(str(group.get("ePropName")))
            if hit and hit[0].partner == partner and str(p.get("ePresentation") or "Direct value, X").startswith("Direct value"):
                phase = str((p.get("PropPhaseID") or {}).get("ePropPhase") or "")
                props[p.get("nPropNumber")] = (*hit, phase, _method(group))
        if not props:
            continue
        fixed, variables = {}, {}
        for c in data.get("Constraint") or []:
            fixed[str(_first((c.get("ConstraintID") or {}).get("ConstraintType")))] = c.get("nConstraintValue")
        for v in data.get("Variable") or []:
            variables[v.get("nVarNumber")] = str(_first((v.get("VariableID") or {}).get("VariableType")))
        if partner and {*fixed, *variables.values()} - {"Temperature, K", "Pressure, kPa"}:
            continue                                         # a pair at a composition of its own: not the two liquids at rest
        for row in data.get("NumValues") or []:
            state = dict(fixed)
            for v in row.get("VariableValue") or []:
                state[variables.get(v.get("nVarNumber"), "")] = v.get("nVarValue")
            for pv in row.get("PropertyValue") or []:
                hit = props.get(pv.get("nPropNumber"))
                raw = pv.get("nPropValue")
                if hit is None or raw is None:
                    continue
                m = _measurement(hit, float(raw), _expanded(pv), mass, state, purity, head)
                if m is not None:
                    out.append(m)
    return out


def _expanded(pv: dict) -> float | None:
    """The expanded uncertainty (95 %) of a value: the combined one, else the property's own."""
    for block, key in (("CombinedUncertainty", "nCombExpandUncertValue"), ("PropUncertainty", "nExpandUncertValue")):
        u = pv.get(block)
        for x in (u if isinstance(u, list) else [u]):
            if isinstance(x, dict) and x.get(key) is not None:
                return float(x[key])
    return None


def _measurement(hit, raw: float, expanded: float | None, mass, state: dict, purity: str, head: dict):
    prop, factor, phase, method = hit
    if prop.phase and phase and phase != prop.phase:
        return None
    conv = (lambda v: factor(v, mass)) if callable(factor) else (lambda v: v * factor)
    try:
        value = conv(raw)
        if value is None or not math.isfinite(value):
            return None
        u = None if expanded is None else abs(conv(raw + 0.5 * expanded) - value)
    except (ZeroDivisionError, TypeError):
        return None
    t, p = state.get("Temperature, K"), state.get("Pressure, kPa")
    return Measurement(prop.key, float(value), prop.unit, None if t is None else float(t), None if p is None else float(p),
                       u, phase, method, purity, **head)


# ------------------------------------------------------------------------------------------------ one value at T
@dataclass
class SourceValue:
    """One article's value at the temperature asked for."""

    value: float
    uncertainty: float | None
    points: int
    how: str                                 # "measured" | "line" | "point"
    source: str
    doi: str
    purity: str = ""
    method: str = ""


@dataclass
class Estimate:
    property: str
    label: str
    value: float
    unit: str
    temperature_K: float | None
    spread: float | None                     # half the range over the articles; None for one article
    uncertainty: float | None                # the median article's own standard uncertainty
    sources: list[SourceValue] = field(default_factory=list)
    derived: str = ""                        # "" = measured, else how it was worked out
    of: str = "article"                      # what ``sources`` counts: "article", or "source" (chem.compiled)

    def to_dict(self) -> dict:
        return asdict(self)

    @property
    def error(self) -> float | None:
        """What to quote beside the value: the larger of the spread and the stated uncertainty."""
        got = [x for x in (self.spread, self.uncertainty) if x is not None]
        return max(got) if got else None

    def text(self) -> str:
        prop = PROPERTIES[self.property]
        err = f" ± {shown(self.error, prop)}" if self.error is not None else ""
        n = len(self.sources)
        return (f"{shown(self.value, prop)}{err}{' ' + self.unit if self.unit else ''} ({n} {self.of}{'s' if n != 1 else ''}"
                + (f"; {self.derived}" if self.derived else "") + ")")


def shown(value: float, prop: Property, more: int = 0) -> str:
    """The number with the property's digits; three significant ones where a property spans decades and those would hide it
    (a vapour pressure of 0.0000324 kPa, a solubility of 0.66 mg/L)."""
    d = prop.digits
    if (prop.log or d == 0) and value and abs(value) < 10.0 ** (2 - d):
        return f"{value:.{3 + more}g}"
    return f"{value:.{d + more}f}" if d else f"{value:.0f}"


def is_ambient(m: Measurement) -> bool:
    """Near atmospheric pressure, or along the saturation line."""
    return m.pressure_kPa is None or abs(m.pressure_kPa - AMBIENT_KPA) <= AMBIENT_TOL_KPA


def _line(ts: Sequence[float], ys: Sequence[float], t: float, log: bool) -> tuple[float, float]:
    """(value, slope dy/dT) at ``t`` of the least-squares line through the points (ln y against 1/T with ``log``)."""
    xs = [1.0 / x for x in ts] if log else list(ts)
    vs = [math.log(y) for y in ys] if log else list(ys)
    n = len(xs)
    mx, mv = sum(xs) / n, sum(vs) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    b = sum((x - mx) * (v - mv) for x, v in zip(xs, vs)) / sxx
    x0 = 1.0 / t if log else t
    v0 = mv + b * (x0 - mx)
    if not log:
        return v0, b
    return math.exp(v0), -b * math.exp(v0) / (t * t)


def _source_value(points: list[Measurement], prop: Property, t: float) -> SourceValue | None:
    """One article's value at ``t`` (module docstring)."""
    pts = [m for m in points if m.temperature_K is not None and (not prop.log or m.value > 0)]
    if not pts:
        return None
    ts = [m.temperature_K for m in pts]
    if not min(ts) - REACH_K <= t <= max(ts) + REACH_K:
        return None
    ref = min(pts, key=lambda m: abs(m.temperature_K - t))
    base = {"source": ref.source, "doi": ref.doi, "purity": ref.purity, "method": ref.method}
    same = [m for m in pts if abs(m.temperature_K - t) <= SAME_K]
    if same:
        us = [m.uncertainty for m in same if m.uncertainty is not None]
        return SourceValue(statistics.fmean(m.value for m in same), statistics.fmean(us) if us else None, len(same),
                           "measured", **base)
    near = [m for m in pts if abs(m.temperature_K - t) <= WINDOW_K]
    if len({round(m.temperature_K, 1) for m in near}) >= 2:
        v, _b = _line([m.temperature_K for m in near], [m.value for m in near], t, prop.log)
        return SourceValue(v, ref.uncertainty, len(near), "line", **base)
    if abs(ref.temperature_K - t) <= REACH_K:
        return SourceValue(ref.value, ref.uncertainty, 1, "point", **base)
    return None


def _derived_value(points: list[Measurement], key: str, t: float) -> SourceValue | None:
    """An article's heat of vaporization or thermal expansion from the slope of its own data around ``t``."""
    pts = [m for m in points if m.temperature_K is not None and abs(m.temperature_K - t) <= WINDOW_K and m.value > 0]
    if len({round(m.temperature_K, 1) for m in pts}) < 3 or not min(m.temperature_K for m in pts) <= t <= max(
            m.temperature_K for m in pts):
        return None
    log = key == "heat_of_vaporization"
    y, slope = _line([m.temperature_K for m in pts], [m.value for m in pts], t, log)
    value = R_KJ * t * t * slope / y if log else -1e3 * slope / y
    m = min(pts, key=lambda q: abs(q.temperature_K - t))
    return SourceValue(value, None, len(pts), "line", m.source, m.doi, m.purity, m.method)


def _combine(prop: Property, t: float | None, got: list[SourceValue], derived: str = "") -> Estimate | None:
    if not got:
        return None
    got = sorted(got, key=lambda s: s.value)
    mid = statistics.median(s.value for s in got)
    near = min(got, key=lambda s: abs(s.value - mid))
    spread = 0.5 * (got[-1].value - got[0].value) if len(got) > 1 else None
    return Estimate(prop.key, prop.label, mid, prop.unit, t, spread, near.uncertainty, got, derived)


def estimate(records: Iterable[Measurement], key: str, temperature_K: float = 298.15) -> Estimate | None:
    """One value of ``key`` at ``temperature_K`` near atmospheric (or the saturation) pressure from every article that
    has it, or None; derived from another property where nobody measured it (``Estimate.derived``)."""
    prop = PROPERTIES[key]
    by_doi: dict[str, list[Measurement]] = {}
    recs = [r for r in records if is_ambient(r)]
    for r in recs:
        if r.property == key:
            by_doi.setdefault(r.doi, []).append(r)
    if not prop.at_temperature:
        got = [SourceValue(statistics.fmean(m.value for m in ms), ms[0].uncertainty, len(ms), "measured", ms[0].source, doi,
                           ms[0].purity, ms[0].method) for doi, ms in by_doi.items()]
        return _combine(prop, None, got)
    got = [s for ms in by_doi.values() if (s := _source_value(ms, prop, temperature_K)) is not None]
    if got or key not in DERIVED:
        return _combine(prop, temperature_K, got)
    src: dict[str, list[Measurement]] = {}
    for r in recs:
        if r.property == DERIVED[key]:
            src.setdefault(r.doi, []).append(r)
    got = [s for ms in src.values() if (s := _derived_value(ms, key, temperature_K)) is not None]
    how = ("from the slope of the vapour pressures (Clausius-Clapeyron)" if key == "heat_of_vaporization" else
           "from the slope of the densities")
    return _combine(prop, temperature_K, got, how)


# ------------------------------------------------------------------------------------------------ the client
@dataclass
class Result:
    inchikey: str
    records: list[Measurement] = field(default_factory=list)
    found: dict[str, int] = field(default_factory=dict)          # property -> articles that name both
    read: dict[str, int] = field(default_factory=dict)           # property -> articles read
    failed: list[str] = field(default_factory=list)              # DOIs that could not be read

    @property
    def articles(self) -> int:
        return len({r.doi for r in self.records})

    def notes(self) -> list[str]:
        out = [f"{PROPERTIES[k].words}: {self.read[k]} of {n} articles read" for k, n in self.found.items()
               if n > self.read.get(k, 0)]
        if self.failed:
            out.append(f"{len(self.failed)} article(s) could not be read: {', '.join(self.failed[:3])}")
        return out


def default_cache_path() -> Path:
    from .pubchem import default_cache_path as pubchem_path

    return pubchem_path().parent.parent / "thermoml" / "thermoml_cache.sqlite"


class ThermoMLClient:
    """The archive's API with an on-disk cache of its answers (the archive no longer changes). Thread-safe."""

    def __init__(self, cache: str | Path | ResponseCache | bool | None = None, offline: bool = False,
                 rate: float = RATE, transport: Transport | None = None, sleep: Callable[[float], None] | None = None,
                 timeout: float = 40.0, max_retries: int = 3, log: Callable[[str], None] | None = None):
        if isinstance(cache, ResponseCache):
            self.cache: ResponseCache | None = cache
        elif cache is False:
            self.cache = None
        else:
            try:
                self.cache = ResponseCache(cache if cache not in (None, True) else default_cache_path())
            except (OSError, sqlite3.Error) as exc:
                (log or _log.warning)(f"ThermoML cache not available ({exc}); continuing without it")
                self.cache = None
        if offline and self.cache is None:
            raise ValueError("offline mode needs a cache")
        self.offline, self.transport = offline, transport or urllib_transport
        self.limiter = RateLimiter(min(rate, RATE), sleep=sleep)
        self.timeout, self.max_retries, self.log = timeout, max_retries, log or _log.info
        self.requests = 0
        self._lock = threading.RLock()

    def get_json(self, url: str) -> dict | None:
        """The JSON at ``url``, from the cache when it has it; None for a 404."""
        with self._lock:
            key = f"GET {url}"
            hit = self.cache.get(key) if self.cache is not None else None
            if hit is None:
                if self.offline:
                    raise NotCached(f"not in the cache (offline): {url}")
                hit = self._fetch(url)
                if hit[0] in (200, 404) and self.cache is not None:
                    self.cache.put(key, url, *hit)
        status, body = hit
        if status == 404:
            return None
        if status != 200:
            raise ThermoMLError(f"the ThermoML Archive answered HTTP {status}: {url}")
        try:
            return json.loads(body.decode("utf-8"))
        except ValueError as exc:
            if self.cache is not None:                    # a half answer must not stay
                with contextlib.suppress(Exception):
                    self.cache.put(key, url, 0, b"")
            raise ThermoMLError(f"the ThermoML Archive's answer is not JSON: {url}") from exc

    def _fetch(self, url: str) -> tuple[int, bytes]:
        last = ""
        for attempt in range(self.max_retries + 1):
            self.limiter.wait()
            try:
                r = self.transport("GET", url, None, {"User-Agent": USER_AGENT, "Accept": "application/json"}, self.timeout)
            except OSError as exc:
                last = f"{type(exc).__name__}: {exc}"
            else:
                self.requests += 1
                if r.status not in RETRY_STATUSES:
                    return r.status, r.body
                last = f"HTTP {r.status}"
            if attempt < self.max_retries:
                self.log(f"ThermoML: {last}; trying again")
                self.limiter.pause(2.0 ** (attempt + 1))
        raise ThermoMLError(f"the ThermoML Archive cannot be reached ({last})")

    def search(self, inchikey: str, phrase: str = "", limit: int = MAX_ARTICLES, partner: str = "") -> tuple[list[str], int]:
        """(DOIs of at most ``limit`` articles, how many there are) that name the compound, the phrase and the ``partner``."""
        q = " AND ".join(f'"{x}"' for x in (inchikey, phrase, partner) if x)
        d = self.get_json(f"{API}?query={urllib.parse.quote(q)}&ids&pageNum=0&pageSize={int(limit)}") or {}
        ids = [str(x) for x in d.get("results") or []]
        return [x.removeprefix(PREFIX) for x in ids], int(d.get("size") or 0)

    def article(self, doi: str) -> dict | None:
        return self.get_json(f"{ARTICLE}/{urllib.parse.quote(doi, safe='/().;:-_')}.json")

    def measurements(self, inchikey: str, keys: Sequence[str] = DEFAULT_KEYS, *, max_articles: int = MAX_ARTICLES,
                     progress: Callable[[int, int], None] | None = None, should_stop: Callable[[], bool] | None = None
                     ) -> Result:
        """Every value of the properties ``keys`` for the pure compound."""
        res = Result(inchikey)
        want = list(dict.fromkeys([*keys, *(DERIVED[k] for k in keys if k in DERIVED)]))
        dois: dict[str, None] = {}
        for k in want:
            if PROPERTIES[k].elsewhere:
                continue
            total, seen = 0, 0
            for name in PROPERTIES[k].names:
                if total >= ENOUGH_ARTICLES:            # the other ways to write it (a molar volume) add little then
                    break
                got, n = self.search(inchikey, name.rsplit(",", 1)[0], max_articles, PROPERTIES[k].partner)
                dois.update(dict.fromkeys(got))
                total, seen = total + n, seen + len(got)
            if k in keys or total:
                res.found[k], res.read[k] = total, seen
        for i, doi in enumerate(dois):
            if should_stop is not None and should_stop():
                break
            if progress is not None:
                progress(i, len(dois))
            try:
                doc = self.article(doi)
            except NotCached:
                raise
            except ThermoMLError as exc:
                self.log(str(exc))
                res.failed.append(doi)
                continue
            if doc:
                res.records += [m for m in parse_article(doc, inchikey) if m.property in want]
        if progress is not None:
            progress(len(dois), len(dois))
        return res

    def close(self) -> None:
        if self.cache is not None:
            self.cache.close()


# ------------------------------------------------------------------------------------------------ which compound
_INCHIKEY = re.compile(r"[A-Z]{14}-[A-Z]{10}-[A-Z]")


def identify(text: str, lookup: Callable[[str], dict] | None = None) -> tuple[str, str, str]:
    """(standard InChIKey, SMILES, how) of an InChIKey, a SMILES, or a name or CAS RN (PubChem's name index,
    ``chem.pubchem.lookup``); raises ``ValueError``."""
    from rdkit import Chem, RDLogger

    text = str(text or "").strip()
    if _INCHIKEY.fullmatch(text):
        return text, "", "InChIKey"
    RDLogger.DisableLog("rdApp.error")
    try:
        mol = Chem.MolFromSmiles(text) if text and not re.search(r"\s", text) else None
    finally:
        RDLogger.EnableLog("rdApp.error")
    how = "SMILES"
    if mol is None:
        if lookup is None:
            from .pubchem import lookup as lookup_name

            lookup = lookup_name
        try:
            hit = lookup(text)
        except Exception as exc:
            raise ValueError(f"{text!r} is not a SMILES, and PubChem does not know it as a name ({exc})") from exc
        mol = Chem.MolFromSmiles(str(hit.get("smiles") or ""))
        if mol is None:
            raise ValueError(f"PubChem gave no readable structure for {text!r}")
        how = f"PubChem CID {hit.get('cid')}"
    key = Chem.MolToInchiKey(mol)
    if not key:
        raise ValueError(f"no InChIKey for {text!r}")
    return key, Chem.MolToSmiles(mol), how


CSV_FIELDS = tuple(Measurement.__dataclass_fields__)


def write_csv(path: str | Path, records: Iterable[Measurement]) -> Path:
    import csv

    path = Path(path)
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=CSV_FIELDS)
        w.writeheader()
        w.writerows(r.to_dict() for r in records)
    return path
