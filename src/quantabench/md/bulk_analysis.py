"""Density, heat of vaporization and more from a bulk-liquid run (``md.bulk``; ``quantabench-cli md bulk-properties``).

From the bulk part's production (NPT):

* the **density** and the molar volume (``bulk_density.txt``, 1-ps averages);
* the **isothermal compressibility** κT = (⟨V²⟩ − ⟨V⟩²) / (kT⟨V⟩) and the **thermal expansion** αP = (⟨VW⟩ − ⟨V⟩⟨W⟩) /
  (kT²⟨V⟩), W = U + PV, from the instantaneous values of the thermo rows (the 1-ps averages would damp the fluctuations).
  The kinetic energy is left out of W: it is independent of the volume, so it would only add noise.

With the gas part:

* the **heat of vaporization** ΔHvap = ⟨U⟩gas − ⟨U⟩liquid/N + RT (an ideal vapour whose volume dwarfs the liquid's);
* the **cohesive energy density** (ΔHvap − RT) / Vm and its root, the **Hildebrand solubility parameter**.

ΔHvap has no corrections: not for the energy it costs to polarize the molecule in the liquid (fixed charges hold the
liquid's polarization in the gas as well), not for quantum vibrations, not for the vapour's non-ideality.

Equilibration: the first ``equil_ns`` of the NPT are dropped, and more when the density or the energy settled later
(``preflight.equilibration_start``, Chodera 2016), which the report then says. Every error bar is a standard error: the
larger of the one from ten blocks and the one from the statistical inefficiency; for κT and αP a jackknife over ten blocks.
"""

from __future__ import annotations

import json
import math
from collections.abc import Mapping, Sequence
from pathlib import Path

import numpy as np

from . import sim
from . import telemetry as T
from .bulk import KIND
from .preflight import equilibration_start
from .surface_tension import block_average, merge_steps, read_bulk_density, statistical_inefficiency

R_KJ = 8.31446261815324e-3                 # kJ/mol/K
KCAL = 4.184
KT_KCAL = 0.0019872042586408               # kcal/mol/K
ATM_A3_TO_KCAL = 1.4583972574e-5           # atm Å³ -> kcal/mol
KCAL_MOL_A3_TO_GPA = 6.947695457           # kcal/mol/Å³ -> GPa
N_BLOCKS = 10
MIN_ROWS = 50
JSON_NAME = "bulk_properties.json"
REPORT_NAME = "bulk_properties.md"


class BulkAnalysisError(ValueError):
    """The folder has nothing to analyze (yet)."""


def mean_and_error(x) -> tuple[float, float]:
    """The mean and its standard error: the larger of ten blocks' and the one from the statistical inefficiency."""
    x = np.asarray(x, dtype=float)
    n = len(x)
    if n < 2:
        return (float(x.mean()) if n else math.nan), math.nan
    b = block_average(x, max(1, n // N_BLOCKS)).sem
    g = statistical_inefficiency(x)
    s = math.sqrt(float(x.var(ddof=1)) * g / n) if math.isfinite(g) else math.nan
    good = [v for v in (b, s) if math.isfinite(v)]
    return float(x.mean()), max(good) if good else math.nan


def fluctuation_properties(volume_A3, energy_kcal, temperature: float, pressure_atm: float = 1.0) -> dict:
    """κT (1/GPa) and αP (1/K) with jackknife errors, from instantaneous NPT volumes (Å³) and potential energies
    (kcal/mol) of the whole box."""
    v = np.asarray(volume_A3, dtype=float)
    w = np.asarray(energy_kcal, dtype=float) + pressure_atm * ATM_A3_TO_KCAL * v
    kt = KT_KCAL * temperature

    def both(vv, ww) -> tuple[float, float]:
        m = vv.mean()
        kappa = ((vv - m) ** 2).mean() / (kt * m) / KCAL_MOL_A3_TO_GPA        # Å³/(kcal/mol) -> 1/GPa
        alpha = ((vv - m) * (ww - ww.mean())).mean() / (kt * temperature * m)
        return kappa, alpha

    k, a = both(v, w)
    parts = np.array_split(np.arange(len(v)), N_BLOCKS)
    jk = np.array([both(np.delete(v, i), np.delete(w, i)) for i in parts])
    se = np.sqrt((N_BLOCKS - 1) / N_BLOCKS * ((jk - jk.mean(axis=0)) ** 2).sum(axis=0))
    return {"kappa_T_per_GPa": float(k), "kappa_T_se": float(se[0]), "alpha_P_per_K": float(a),
            "alpha_P_se": float(se[1]), "samples": int(len(v))}


def _thermo(folder: Path, run: sim.Run, part: str) -> dict[str, np.ndarray]:
    """{column: values} of the part's thermo rows, by step, later segments replacing earlier ones."""
    logs = [s.log for s in run.segments if s.part == part and s.log] or [run.protocol.part(part).log]
    rows: dict[int, dict[str, float]] = {}
    for name in dict.fromkeys(logs):
        for head, block in T.read_thermo(folder / name):
            i = head.index("Step")
            for r in block:
                rows[int(r[i])] = dict(zip(head, r))
    if not rows:
        return {}
    steps = sorted(rows)
    cols = [c for c in rows[steps[-1]] if all(c in rows[s] for s in steps)]
    return {c: np.array([rows[s][c] for s in steps]) for c in cols}


def _reference(value: float, se: float, ref) -> dict | None:
    if ref is None:
        return None
    ref = float(ref)
    return {"measured": ref, "difference": value - ref, "percent": 100.0 * (value / ref - 1.0),
            "sigmas": abs(value - ref) / se if se and math.isfinite(se) else None}


def analyze(folder: str | Path, *, skip_ns: float | None = None) -> dict:
    """Every property of a bulk-liquid folder that its outputs allow (module docstring); raises ``BulkAnalysisError``
    when the NPT has too few rows. ``skip_ns``: drop exactly this much of the NPT instead of ``equil_ns``."""
    folder = Path(folder)
    meta = sim.read_json(folder / "liquid_setup.json") or {}
    if meta.get("kind") not in (KIND, "liquid-slab"):
        raise BulkAnalysisError(f"{folder}: not a liquid folder (no liquid_setup.json)")
    run = sim.Run.load(folder)
    cfg = meta.get("config") or {}
    temp = float(cfg.get("temperature", 298.15))
    p_atm = float(cfg.get("pressure_atm", 1.0))
    part = run.protocol.part("bulk")
    npt = next(s for s in part.stages if s.kind == "npt")
    dt = float(npt.timestep_fs)
    n = int(meta["n_molecules"])
    mol = meta["molecule"]
    mass = float(sum(mol["lj_types"][t]["mass"] for t in mol["atom_types"]))
    path = folder / "bulk_density.txt"
    rows = read_bulk_density(path) if path.is_file() else np.zeros((0, 0))
    rows = rows[rows[:, 0] > npt.start] if len(rows) else rows
    if len(rows) < MIN_ROWS:
        raise BulkAnalysisError(f"{folder}: only {len(rows)} density rows in the NPT (at least {MIN_ROWS}): the run is "
                                "not far enough")
    ns = (rows[:, 0] - npt.start) * dt * 1e-6
    notes: list[str] = []
    asked = float(meta.get("equil_ns") or 0.0) if skip_ns is None else float(skip_ns)
    settled = max(ns[equilibration_start(rows[:, 1])[0]], ns[equilibration_start(rows[:, 6])[0]])
    start = asked
    if skip_ns is None and settled > asked:
        start = float(settled)
        notes.append(f"the density or the energy settled only after {settled:.2f} ns, so {settled:.2f} ns are dropped "
                     f"instead of {asked:g}")
    if len(rows[ns > start]) < MIN_ROWS:
        raise BulkAnalysisError(f"{folder}: {ns[-1]:.2f} ns of NPT, {start:g} of them dropped: too little is left")
    prod = rows[ns > start]
    rho, rho_se = mean_and_error(prod[:, 1])
    u_liq, u_liq_se = (v / n for v in mean_and_error(prod[:, 6]))
    vm = mass / rho                                                          # cm³/mol
    out: dict = {"kind": "bulk-properties", "folder": str(folder.name), "name": mol.get("name"), "smiles": mol.get("smiles"),
                 "forcefield": mol.get("label"), "engine": run.engine, "temperature_K": temp, "pressure_atm": p_atm,
                 "molecules": n, "molar_mass": mass, "npt_ns": float(ns[-1]), "dropped_ns": start,
                 "finished": bool(run.part_done("bulk")),
                 "density_g_cm3": rho, "density_se": rho_se, "molar_volume_cm3": vm, "molar_volume_se": vm * rho_se / rho,
                 "U_liquid_kJ_mol": u_liq * KCAL, "U_liquid_se": u_liq_se * KCAL, "notes": notes}
    try:                                      # CONF-CHECK-1: did the backbone torsions move during the NPT?
        from . import torsion_states as TS

        ts = TS.folder_check(folder)
        if ts:
            out["torsion_states"] = ts
            line = TS.check_lines(ts)[0]
            if not line["ok"]:
                notes.append("warning, " + line["check"] + ": " + line["detail"])
    except Exception as exc:  # noqa: BLE001 - a check never stops the analysis
        notes.append(f"backbone torsions not compared ({type(exc).__name__}: {exc})")
    th = _thermo(folder, run, "bulk")
    if th and "Density" in th and "PotEng" in th:
        keep = (th["Step"] - npt.start) * dt * 1e-6 > start
        if keep.sum() >= MIN_ROWS:
            box_mass = mass * n / 0.602214076                                # g/mol -> g/cm³ x Å³
            out["fluctuations"] = fluctuation_properties(box_mass / th["Density"][keep], th["PotEng"][keep], temp, p_atm)
            out["temperature_mean_K"] = float(th["Temp"][keep].mean())
    refs = meta.get("references") or {}
    ref_rho = refs.get("density_g_cm3") or cfg.get("reference_density")
    out["reference"] = {"density": _reference(rho, rho_se, ref_rho), "dHvap": None,
                        "note": refs.get("note") or cfg.get("reference_note") or ""}
    gas = _gas(folder, run, meta)
    if gas is None:
        if meta.get("gas"):
            notes.append("the gas phase has not run yet: no heat of vaporization")
        return out
    rt = R_KJ * temp
    dh = gas["U_kJ_mol"] - out["U_liquid_kJ_mol"] + rt
    dh_se = math.hypot(gas["U_se"], out["U_liquid_se"])
    ced = (dh - rt) / vm * 1000.0                                            # kJ/cm³ -> MPa
    ced_se = 1000.0 * math.hypot(dh_se / vm, (dh - rt) / vm * rho_se / rho)
    out.update(gas=gas, dHvap_kJ_mol=dh, dHvap_se=dh_se, cohesive_energy_density_MPa=ced, cohesive_energy_density_se=ced_se)
    if ced > 0:
        d = math.sqrt(ced)
        out.update(solubility_parameter_MPa05=d, solubility_parameter_se=ced_se / (2.0 * d))
    out["reference"]["dHvap"] = _reference(dh, dh_se, refs.get("dHvap_kJ_mol"))
    if abs(gas["temperature_K"] / temp - 1.0) > 0.02:
        notes.append(f"the gas phase averaged {gas['temperature_K']:.1f} K, not {temp:g} K")
    return out


def _gas(folder: Path, run: sim.Run, meta: Mapping) -> dict | None:
    g = meta.get("gas")
    path = folder / "gas_energy.txt"
    if not g or not path.is_file():
        return None
    a = np.loadtxt(path, comments="#", ndmin=2)
    if len(a) < 20:
        return None
    a = merge_steps(a)
    stage = run.protocol.part("gas").stages[-1]
    a = a[a[:, 0] > stage.start]
    u, se = mean_and_error(a[:, 2] / int(g["copies"]) * KCAL)
    return {"U_kJ_mol": u, "U_se": se, "temperature_K": float(a[:, 1].mean()), "copies": int(g["copies"]),
            "ns": float((a[-1, 0] - stage.start) * stage.timestep_fs * 1e-6), "finished": bool(run.part_done("gas"))}


# ------------------------------------------------------------------------------------------------ the report
def _pm(value, se, digits: int, unit: str = "") -> str:
    if value is None or not math.isfinite(value):
        return "-"
    err = f" ± {se:.{digits}f}" if se is not None and math.isfinite(se) else ""
    return f"{value:.{digits}f}{err}{' ' + unit if unit else ''}"


def reference_foot(ref: Mapping, keys: Mapping[str, str]) -> list[str]:
    """The lines under a report's table that say where each value to compare with is from: looked up (measured, with its source) or
    given at set-up. ``keys``: the report's name of a value -> the property (``chem.thermoml.PROPERTIES``)."""
    from ..chem import measured as MS

    have = [prop for name, prop in keys.items() if ref.get(name)]
    if not have:
        return []
    return ["", *MS.reference_foot(str(ref.get("note") or ""), have)]


def against_text(ref: Mapping, name: str, prop: str, digits: int) -> str:
    """"measured 0.6548 (+0.3 %)" or "given 0.65 (+1.0 %)" for a report's table: never "measured" for a number typed in at set-up."""
    from ..chem import measured as MS

    x = ref.get(name)
    if not x:
        return ""
    word = "measured" if MS.looked_up(str(ref.get("note") or ""), prop) else "given"
    return f"{word} {x['measured']:.{digits}f} ({x['percent']:+.1f} %)"


def table_rows(r: Mapping) -> list[tuple[str, str, str]]:
    """(property, value ± error, the value to compare with and the difference) rows."""
    ref = r.get("reference") or {}

    def against(key: str, digits: int) -> str:
        return against_text(ref, key, {"density": "density", "dHvap": "heat_of_vaporization"}[key], digits)

    rows = [("Density (g/cm³)", _pm(r["density_g_cm3"], r["density_se"], 4), against("density", 4)),
            ("Molar volume (cm³/mol)", _pm(r["molar_volume_cm3"], r["molar_volume_se"], 2), "")]
    if "dHvap_kJ_mol" in r:
        rows += [("Heat of vaporization (kJ/mol)", _pm(r["dHvap_kJ_mol"], r["dHvap_se"], 2), against("dHvap", 2)),
                 ("Cohesive energy density (MPa)", _pm(r["cohesive_energy_density_MPa"], r["cohesive_energy_density_se"], 1),
                  "")]
        if "solubility_parameter_MPa05" in r:
            rows.append(("Solubility parameter (MPa^0.5)",
                         _pm(r["solubility_parameter_MPa05"], r["solubility_parameter_se"], 2), ""))
    f = r.get("fluctuations")
    if f:
        rows += [("Thermal expansion (10⁻³/K)", _pm(1e3 * f["alpha_P_per_K"], 1e3 * f["alpha_P_se"], 2), ""),
                 ("Isothermal compressibility (1/GPa)", _pm(f["kappa_T_per_GPa"], f["kappa_T_se"], 2), "")]
    return rows


def format_report(r: Mapping) -> str:
    """The Markdown report (``bulk_properties.md``)."""
    done = "" if r["finished"] and (r.get("gas") or {}).get("finished", True) else " The run is not finished."
    out = [f"# {r['name']}: bulk liquid at {r['temperature_K']:g} K and {r['pressure_atm']:g} atm", "",
           f"{r['molecules']} molecules, {r['npt_ns']:.2f} ns of NPT with the first {r['dropped_ns']:.2f} ns dropped, "
           f"{r['engine']}. {r['forcefield']}.{done}", "",
           "| Property | Simulated | To compare with (difference) |", "|---|---|---|"]
    out += [f"| {a} | {b} | {c} |" for a, b, c in table_rows(r)]
    out += reference_foot(r.get("reference") or {}, {"density": "density", "dHvap": "heat_of_vaporization"})
    out += ["", "± is one standard error. The heat of vaporization has no corrections for polarization, quantum vibrations "
            "or the vapour's non-ideality."]
    if r.get("notes"):
        out += [""] + [f"- {n}" for n in r["notes"]]
    return "\n".join(out) + "\n"


def write_report(folder: str | Path, r: Mapping) -> tuple[Path, Path]:
    folder = Path(folder)
    sim.write_json_atomic(folder / JSON_NAME, dict(r))
    (folder / REPORT_NAME).write_text(format_report(r), encoding="utf-8")
    return folder / REPORT_NAME, folder / JSON_NAME


def compare_lines(results: Sequence[Mapping]) -> list[str]:
    """One line per run, for several folders at once (``md bulk-properties A B C``)."""
    head = f"{'run':32s} {'density g/cm3':>18s} {'vs meas.':>9s} {'dHvap kJ/mol':>16s} {'vs meas.':>9s}"
    out = [head, "-" * len(head)]
    for r in results:
        ref = r.get("reference") or {}
        pct = [(f"{x['percent']:+.1f} %" if x else "") for x in (ref.get("density"), ref.get("dHvap"))]
        out.append(f"{str(r['folder'])[:32]:32s} {_pm(r['density_g_cm3'], r['density_se'], 4):>18s} {pct[0]:>9s} "
                   f"{_pm(r.get('dHvap_kJ_mol'), r.get('dHvap_se'), 2):>16s} {pct[1]:>9s}")
    return out


def to_json(results: Sequence[Mapping]) -> str:
    return json.dumps(list(results) if len(results) != 1 else results[0], indent=1)
