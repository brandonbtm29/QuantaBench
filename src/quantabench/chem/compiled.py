"""Measured properties as handbooks compiled them (DATA-1), from Caleb Bell's ``thermo`` and ``chemicals`` packages (MIT).

They carry published correlations and tables by CAS RN, offline: NIST REFPROP's and Mulero and Cachadiña's surface
tensions, Jasper's (Lange's Handbook), Somayajulu's, the VDI Heat Atlas, Perry's Handbook (DIPPR), the CRC Handbook,
Landolt-Börnstein, NIST WebBook's Antoine constants, Zábranský's heat capacities, CoolProp's equations of state, and
the critical and transition points of several of them. ``pip install "quantabench[data]"``; without the packages
``available()`` says so and nothing else changes.

CONTRACT:

    available() -> (bool, why)
    estimates(inchikey, keys, temperature_K=298.15) -> [thermoml.Estimate]    # one per property that has a value

Only what was fitted to measurements counts: group contributions and corresponding states (Joback, Wilson-Jasperson, ...)
are left out, and so is a correlation outside its stated temperature range. Two forms of one source (the VDI Heat
Atlas' table and its equation) count once. The value is the median of the sources and the spread half their range, as for
the articles of ``chem.thermoml``. The sources are not independent: most go back to the same few measurements.
"""

from __future__ import annotations

import functools
import logging
import math

from .thermoml import PROPERTIES, Estimate, SourceValue, _combine

_log = logging.getLogger(__name__)
ATTRIBUTION = "compiled correlations of the chemicals and thermo Python packages (Caleb Bell, MIT)"
INSTALL = 'pip install "quantabench[data]"'

#: thermo's property classes, and the factor from SI to PROPERTIES' unit (None: a molar volume, through the molar mass)
_CLASSES = {"density": ("VolumeLiquid", None), "surface_tension": ("SurfaceTension", 1e3),
            "heat_of_vaporization": ("EnthalpyVaporization", 1e-3), "vapor_pressure": ("VaporPressure", 1e-3),
            "viscosity": ("ViscosityLiquid", 1e3), "heat_capacity": ("HeatCapacityLiquid", 1.0),
            "thermal_conductivity": ("ThermalConductivityLiquid", 1.0),
            "relative_permittivity": ("PermittivityLiquid", 1.0)}
_POINTS = {"boiling_point": ("Tb", 1.0), "melting_point": ("Tm", 1.0), "critical_temperature": ("Tc", 1.0),
           "critical_pressure": ("Pc", 1e-6)}
#: a method's source in words; the first whose name starts so wins. None: an estimate, left out
_SOURCES = (("JOBACK", None), ("WILSON_JASPERSON", None), ("FEDORS", None), ("REFPROP", "NIST REFPROP"),
            ("JASPER", "Jasper 1972 (Lange's Handbook)"), ("SOMAYAJULU", "Somayajulu 1988"), ("VDI", "VDI Heat Atlas"),
            ("DIPPR_PERRY", "Perry's Handbook (DIPPR)"), ("HEOS", "CoolProp equation of state"),
            ("COOLPROP", "CoolProp equation of state"), ("CRC", "CRC Handbook"), ("GHARAGHEIZI", "Gharagheizi 2012"),
            ("ANTOINE_WEBBOOK", "NIST WebBook"), ("WEBBOOK", "NIST WebBook"), ("ANTOINE_POLING", "Poling et al. 2001"),
            ("WAGNER_POLING", "Poling et al. 2001"), ("POLING", "Poling et al. 2001"), ("WAGNER_MCGARRY", "McGarry 1983"),
            ("LANDOLT", "Landolt-Börnstein"), ("ZABRANSKY", "Zábranský et al. 1996"), ("DUTT_PRASAD", "Dutt and Prasad"),
            ("VISWANATH", "Viswanath and Natarajan 1989"), ("COMMON_CHEMISTRY", "CAS Common Chemistry"),
            ("WIKIDATA", "Wikidata"), ("YAWS", "Yaws"), ("OPEN_NTBKM", "Bradley's open melting points"),
            ("IUPAC", "IUPAC critical data"), ("PINAMARTINES", "Pina-Martinez et al. 2019"), ("PSRK", "PSRK tables"),
            ("PD", "Passut and Danner 1973"), ("MATTHEWS", "Matthews 1972"),
            ("Fit 20", "chemicals' fit to several sources"))


@functools.lru_cache(maxsize=1)
def available() -> tuple[bool, str]:
    try:
        import chemicals  # noqa: F401
        import thermo  # noqa: F401
    except ImportError as exc:
        return False, f"{exc.name or 'thermo'} is not installed ({INSTALL})"
    return True, ""


def source_of(method: str) -> str | None:
    """The source of a method in words, None for one that is an estimate."""
    return next((words for start, words in _SOURCES if method.startswith(start)), method.replace("_", " ").capitalize())


@functools.lru_cache(maxsize=256)
def _chemical(inchikey: str):
    from chemicals import identifiers

    try:
        return identifiers.search_chemical(f"InChIKey={inchikey}")
    except ValueError:
        return None


def cas_of(inchikey: str) -> str:
    """The CAS RN the packages file the compound under, "" when they do not know it."""
    c = _chemical(inchikey) if available()[0] else None
    return str(getattr(c, "CASs", "") or "")


@functools.lru_cache(maxsize=512)
def _property(cls: str, cas: str):
    import thermo

    return getattr(thermo, cls)(CASRN=cas)


def _at_temperature(key: str, cas: str, mw: float, t: float) -> dict[str, float]:
    """source -> value at ``t``."""
    cls, factor = _CLASSES[key]
    prop = _property(cls, cas)
    out: dict[str, list[float]] = {}
    for method in sorted(prop.all_methods):
        words = source_of(method)
        if words is None:
            continue
        try:
            if not prop.test_method_validity(t, method):
                continue
            v = prop.calculate(t, method)
        except Exception as exc:  # noqa: BLE001 - a table that cannot answer here has no value
            _log.debug("%s %s of %s: %s", cls, method, cas, exc)
            continue
        if v is None or isinstance(v, complex) or not math.isfinite(v) or v <= 0:
            continue
        out.setdefault(words, []).append(mw / v * 1e-6 if factor is None else v * factor)
    return {w: sum(vs) / len(vs) for w, vs in out.items()}


def _point(key: str, cas: str) -> dict[str, float]:
    import chemicals

    name, factor = _POINTS[key]
    fn, methods = getattr(chemicals, name), getattr(chemicals, f"{name}_methods")
    out: dict[str, float] = {}
    for method in methods(cas):
        words = source_of(method)
        v = fn(cas, method=method) if words else None
        if v is not None and math.isfinite(v):
            out.setdefault(words, float(v) * factor)
    return out


def _refractive(cas: str, t: float) -> dict[str, float]:
    from chemicals import refractivity

    n, at = refractivity.RI(cas)
    return {"CRC Handbook": float(n)} if n is not None and at is not None and abs(at - t) <= 5.0 else {}


def estimates(inchikey: str, keys, temperature_K: float = 298.15) -> list[Estimate]:
    """What the compilations have for the compound (see the module docstring)."""
    if not available()[0]:
        return []
    c = _chemical(inchikey)
    if c is None:
        return []
    cas, out = str(c.CASs), []
    for key in keys:
        try:
            if key in _CLASSES:
                got, at = _at_temperature(key, cas, float(c.MW), temperature_K), temperature_K
            elif key in _POINTS:
                got, at = _point(key, cas), None
            elif key == "refractive_index":
                got, at = _refractive(cas, temperature_K), temperature_K
            else:
                continue
        except Exception as exc:  # noqa: BLE001 - one broken table must not lose the others
            _log.info("no compiled %s of %s: %s", key, cas, exc)
            continue
        est = _combine(PROPERTIES[key], at, [SourceValue(v, None, 0, "compiled", w, "") for w, v in got.items()])
        if est is not None:
            est.of = "source"
            out.append(est)
    return out
