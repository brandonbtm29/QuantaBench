"""What this computer's finished MD runs say about a molecule (SHEET-1): the reports in the folders under a runs folder, found by structure.

    find(root, "FC(F)(F)...", 298.15)  -> {"density": Value, "surface_tension": Value, ...}

Only reads ``run.json``, ``liquid_setup.json`` and the reports (``*.json``) that ``md surface-tension``, ``bulk-properties``, ``transport-properties``,
``solvation-energy`` and ``surface-energy`` wrote; nothing is analyzed here. Several runs of one liquid are averaged; the error is the larger of their mean's scatter and the runs'
own errors. A run that is not finished, or that is more than ``NEAR_K`` from the temperature, does not count.
"""

from __future__ import annotations

import math
import statistics
from collections.abc import Callable
from dataclasses import dataclass, field
from pathlib import Path

from . import sim
from .simulate import _md_folders

NEAR_K = 2.0
#: the reports and the numbers in them: file -> ((property, path to the value, path to its standard error), ...)
REPORTS: dict[str, tuple[tuple[str, tuple[str, ...], tuple[str, ...]], ...]] = {
    "surface_tension.json": (("surface_tension", ("sigma", "mean_mN_m"), ("sigma", "sem_mN_m")),
                             ("density", ("bulk", "density_g_cm3"), ("bulk", "sem_g_cm3"))),
    "bulk_properties.json": (("density", ("density_g_cm3",), ("density_se",)), ("heat_of_vaporization", ("dHvap_kJ_mol",), ("dHvap_se",))),
    "transport_properties.json": (("viscosity", ("viscosity", "eta_mPa_s"), ("viscosity", "eta_se")),
                                  ("self_diffusion", ("diffusion", "D_1e9_m2_s"), ("diffusion", "D_se"))),
    "solvation_energy.json": (("log_kaw", ("log_kaw",), ("error",)),),
    "surface_energy.json": (("log_kia", ("log_kia",), ("log_kia_error",)),),
}


@dataclass
class Value:
    value: float
    error: float | None
    runs: list[str] = field(default_factory=list)             # folder names
    forcefields: list[str] = field(default_factory=list)

    @property
    def text(self) -> str:
        """"OPLS-AA/PF, 3 runs"."""
        n = len(self.runs)
        return f"{', '.join(self.forcefields) or 'MD'}, " + (f"{n} runs" if n > 1 else f"run {self.runs[0]}")


def _key(smiles: str, in_water: bool = False) -> str:
    from rdkit import Chem, rdBase

    quiet = rdBase.BlockLogs()
    try:
        mol = Chem.MolFromSmiles(smiles or "")
        if in_water and mol is not None:                                   # a strong acid as its ion, which is what a run at the surface has
            from ..chem.surface_activity import in_water as ionized

            mol = ionized(mol)[0]
        return Chem.MolToInchiKey(mol) if mol is not None else ""
    finally:
        del quiet


def _at(data, path: tuple[str, ...]) -> float | None:
    for k in path:
        data = data.get(k) if isinstance(data, dict) else None
    return float(data) if isinstance(data, int | float) and not isinstance(data, bool) and math.isfinite(data) else None


def find(root: str | Path, smiles: str, temperature_K: float = 298.15, *, depth: int = 3, should_stop: Callable[[], bool] | None = None) -> dict[str, Value]:
    """{property (a key of ``chem.thermoml.PROPERTIES``, or "log_kia"): its ``Value``} of the molecule from the runs at most ``depth`` levels under ``root``."""
    root, want, wet = Path(root).expanduser(), _key(smiles), _key(smiles, True)
    got: dict[str, list[tuple[float, float | None, str, str]]] = {}
    if not want or not root.is_dir():
        return {}
    keys: dict[str, str] = {}
    for folder in sorted(_md_folders(root, depth, should_stop)):
        if should_stop is not None and should_stop():
            break
        names = [n for n in REPORTS if (folder / n).is_file()]
        if not names or (sim.read_json(folder / sim.RUN_FILE) or {}).get("state") != "done":
            continue
        meta = sim.read_json(folder / "liquid_setup.json") or {}
        kind = meta.get("kind") or "liquid-slab"
        if kind == "water-slab" or (kind == "solvation" and not (meta.get("solvent") or {}).get("water")):
            continue                                                       # a film's surface tension, or a molecule in another liquid
        about = meta.get("solute") if kind in ("solvation", "water-surface") else meta.get("molecule")
        its = str((about or {}).get("smiles") or "")
        if its not in keys:
            keys[its] = _key(its)
        kelvin = _at(meta, ("config", "temperature"))
        if keys[its] != (wet if kind == "water-surface" else want) or (kelvin is not None and abs(kelvin - temperature_K) > NEAR_K):
            continue
        ff = str((meta.get("molecule") or {}).get("label") or "").split(" (")[0].split(":")[0].strip()
        for name in names:
            report = sim.read_json(folder / name) or {}
            for prop, value, error in REPORTS[name]:
                if (v := _at(report, value)) is None:
                    continue
                e = _at(report, error)
                if prop == "log_kaw" and e is not None:                    # the report's error is the free energy's, in kcal/mol
                    e /= 1.987204259e-3 * (kelvin or 298.15) * math.log(10.0)
                got.setdefault(prop, []).append((v, e, folder.name, ff))
    return {k: _mean(rows) for k, rows in got.items()}


def _mean(rows: list[tuple[float, float | None, str, str]]) -> Value:
    values = [r[0] for r in rows]
    own = [r[1] for r in rows if r[1] is not None]
    inside = math.sqrt(sum(e * e for e in own)) / len(own) if own else None
    between = statistics.stdev(values) / math.sqrt(len(values)) if len(values) > 1 else None
    errors = [e for e in (inside, between) if e is not None]
    return Value(statistics.fmean(values), max(errors) if errors else None, [r[2] for r in rows], list(dict.fromkeys(r[3] for r in rows if r[3])))
