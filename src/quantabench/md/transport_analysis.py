"""The viscosity and the self-diffusion coefficient from a transport run (``md.transport``; ``quantabench-cli md
transport-properties``; SIM-5).

**Viscosity.** At each acceleration A the flow's amplitude V, averaged after the settling time, gives
η = Aρ / (V k²), k = 2π/Lz (Hess 2002). Between the results of different A:

* they agree within their errors: the flow was weak enough, and the headline is their mean, weighted by their errors;
* they change with A (the slope against A² is more than ``SLOPE_SIGMAS`` standard errors from zero): the flow thinned
  the liquid, and the headline is the straight line's value at A = 0, with its larger error.

**Self-diffusion.** The mean square displacement of the molecules' centres of mass along y and z, the directions the flow
does not carry them (the whole liquid's drift taken out), at every lag, averaged over all starting times. A line is fitted
from the lag where the molecules have moved by their own diameter, the cube root of the volume per molecule, up to
``WINDOW`` times that lag. Its error comes from the spread of the molecules' own slopes. Then the slowing-down by the
periodic images is added back for each direction (``transport.image_correction``), which needs the viscosity.

The report says so when the molecules have not moved by their own diameter in a quarter of a stage: then the number is
from molecules that still rattle in their cages, and too high.
"""

from __future__ import annotations

import json
import math
from collections.abc import Mapping, Sequence
from pathlib import Path

import numpy as np

from . import sim
from . import transport as TR
from .bulk_analysis import _pm, _reference, against_text, mean_and_error, reference_foot
from .surface_tension import merge_steps

KB = 1.380649e-23                          # J/K
JSON_NAME = "transport_properties.json"
REPORT_NAME = "transport_properties.md"
MIN_ROWS = 50
SLOPE_SIGMAS = 2.0
WINDOW = 4.0


class TransportAnalysisError(ValueError):
    """The folder has nothing to analyze (yet)."""


# ------------------------------------------------------------------------------------------------ viscosity
def viscosity(acceleration_nm_ps2: float, v_A_fs: float, density_g_cm3: float, box_z_A: float) -> float:
    """η = Aρ / (V k²) in mPa·s."""
    k = 2.0 * math.pi / (box_z_A * 1e-10)
    return 1e3 * acceleration_nm_ps2 * 1e15 * density_g_cm3 * 1e3 / (v_A_fs * 1e5 * k * k)


def combine(a: Sequence[float], eta: Sequence[float], se: Sequence[float]) -> dict:
    """The viscosity from its values at the accelerations ``a`` (module docstring)."""
    x, y, s = (np.asarray(v, dtype=float) for v in (a, eta, se))
    w = 1.0 / s**2
    mean, mean_se = float((w * y).sum() / w.sum()), float(w.sum() ** -0.5)
    out = {"eta_mPa_s": mean, "eta_se": mean_se, "how": "one acceleration" if len(x) == 1 else "mean",
           "mean_mPa_s": mean, "mean_se": mean_se}
    if len(x) < 2:
        return out
    q = x**2
    qm = (w * q).sum() / w.sum()
    sqq = (w * (q - qm) ** 2).sum()
    slope, slope_se = float((w * (q - qm) * y).sum() / sqq), float(sqq**-0.5)
    zero, zero_se = float(mean - slope * qm), float(math.hypot(mean_se, qm * slope_se))
    out.update(slope=slope, slope_se=slope_se, zero_mPa_s=zero, zero_se=zero_se)
    if abs(slope) > SLOPE_SIGMAS * slope_se:
        out.update(eta_mPa_s=zero, eta_se=zero_se, how="extrapolated")
    else:                                                      # wider when the values scatter more than their errors say
        birge = math.sqrt(float((w * (y - mean) ** 2).sum()) / (len(x) - 1))
        out["eta_se"] = mean_se * max(1.0, birge)
    return out


# ------------------------------------------------------------------------------------------------ diffusion
def read_centres(path: str | Path) -> tuple[np.ndarray, np.ndarray]:
    """(steps, centres) of ``molecule_yz.txt``: centres[frame, molecule] = (y, z) in Å. An unfinished last frame is left
    out; of a step that is there twice the last one counts."""
    with open(path, encoding="utf-8", errors="replace") as fh:
        text = "".join(line for line in fh if not line.startswith("#"))
    v = np.array(text.split(), dtype=float)
    if len(v) < 2:
        return np.zeros(0), np.zeros((0, 0, 2))
    n = int(v[1])
    m = len(v) // (2 + 3 * n)
    v = v[: m * (2 + 3 * n)].reshape(m, 2 + 3 * n)
    if not np.all(v[:, 1] == n):
        raise TransportAnalysisError(f"{path}: the frames do not all have {n} molecules")
    v = merge_steps(v)
    return v[:, 0], v[:, 2:].reshape(len(v), n, 3)[:, :, 1:]


def msd(x: np.ndarray) -> np.ndarray:
    """The mean square displacement of every column of ``x`` (frames, columns) at every lag, over all starting frames
    (Calandrini et al. 2011: by Fourier transform)."""
    x = np.asarray(x, dtype=float) - np.mean(x, axis=0)
    n = len(x)
    f = np.fft.rfft(x, n=2 * n, axis=0)
    ac = np.fft.irfft(f * np.conj(f), n=2 * n, axis=0)[:n]                       # sum over t of x(t) x(t + lag)
    count = (n - np.arange(n))[:, None]
    sq = x**2
    total = 2.0 * sq.sum(axis=0)
    drop = np.concatenate([np.zeros((1, x.shape[1])), np.cumsum(sq[:-1] + sq[::-1][:-1], axis=0)])
    return (total - drop - 2.0 * ac) / count


def diffusion(t_ps: np.ndarray, c_A: np.ndarray, diameter_A: float) -> dict:
    """D along y and z (1e-9 m²/s, without the box's correction) from evenly spaced centres (frames, molecules, 2)."""
    c = c_A - c_A.mean(axis=1, keepdims=True)
    n, m = c.shape[:2]
    dt = float(np.median(np.diff(t_ps)))
    all_ = msd(c.reshape(n, 2 * m)).reshape(n, m, 2)
    mean3 = 1.5 * all_.mean(axis=1).sum(axis=1)                                  # as if in three directions
    last = max(4, n // 4)
    past = np.flatnonzero(mean3[:last] >= diameter_A**2)
    reached = len(past) > 0
    i0 = max(1, int(past[0])) if reached else max(1, last // 2)
    i1 = min(max(int(math.ceil(WINDOW * i0)), i0 + 5), n // 2) if reached else last
    lag = np.arange(i0, i1 + 1) * dt
    u = lag - lag.mean()
    slope = (u[:, None, None] * all_[i0:i1 + 1]).sum(axis=0) / (u**2).sum()      # Å²/ps per molecule and direction
    d = slope / 2.0 * 10.0                                                       # Å²/ps -> 1e-9 m²/s
    # the drift's removal takes 1/m of the motion away
    d *= m / (m - 1.0)
    return {"D_1e9_m2_s": d.mean(axis=0).tolist(), "D_se": (d.std(axis=0, ddof=1) / math.sqrt(m)).tolist(),
            "lag_ps": [float(lag[0]), float(lag[-1])], "reached": reached,
            "moved_A": float(math.sqrt(mean3[last - 1])), "diameter_A": float(diameter_A)}


# ------------------------------------------------------------------------------------------------ the run
def analyze(folder: str | Path) -> dict:
    """Everything a transport folder's outputs allow (module docstring); ``TransportAnalysisError`` when no stage has
    enough samples yet."""
    from ..dist.campaign import pool

    folder = Path(folder)
    meta = sim.read_json(folder / "liquid_setup.json") or {}
    if meta.get("kind") != TR.KIND:
        raise TransportAnalysisError(f"{folder}: not a transport folder (md transport writes one)")
    box = sim.read_json(folder / TR.BOX_JSON)
    if not box or not (folder / TR.FLOW_FILE).is_file():
        raise TransportAnalysisError(f"{folder}: the flow part has not run yet")
    run = sim.Run.load(folder)
    cfg, mol = meta.get("config") or {}, meta["molecule"]
    temp, dt = float(cfg.get("temperature", 298.15)), float(cfg.get("timestep", 1.0))
    rows = np.loadtxt(folder / TR.FLOW_FILE, comments="#", ndmin=2)
    rows = merge_steps(rows) if len(rows) else np.zeros((0, 3))
    b, rho = [float(x) for x in box["box_A"]], float(box["density_g_cm3"])
    k = 2.0 * math.pi / b[2]
    steps, centres = (read_centres(folder / TR.COM_FILE) if (folder / TR.COM_FILE).is_file()
                      else (np.zeros(0), np.zeros((0, 0, 2))))
    diameter = (float(np.prod(b)) / int(meta["n_molecules"])) ** (1.0 / 3.0)
    notes: list[str] = []
    stages = []
    for s in meta["flow"]["stages"]:
        r = rows[(rows[:, 0] > s["settled"]) & (rows[:, 0] <= s["end"])]
        if len(r) < MIN_ROWS:
            continue
        v, v_se = mean_and_error(r[:, 1])
        a = float(s["acceleration_nm_ps2"])
        if v <= 0 or v < 3.0 * v_se:
            notes.append(f"at {a:g} nm/ps² the flow does not rise out of the thermal noise: a longer run or a stronger one")
            continue
        eta = viscosity(a, v, rho, b[2])
        st = {"acceleration_nm_ps2": a, "ns": len(r) * TR.SAMPLE_EVERY * dt * 1e-6, "V_m_s": v * 1e5, "V_se": v_se * 1e5,
              "eta_mPa_s": eta, "eta_se": eta * v_se / v, "shear_rate_per_s": v * k * 1e15,
              "temperature_K": float(r[:, 2].mean())}
        sel = (steps >= s["settled"]) & (steps <= s["end"])
        if sel.sum() >= 20:
            st["diffusion"] = diffusion(steps[sel] * dt * 1e-3, centres[sel], diameter)
        stages.append(st)
    if not stages:
        raise TransportAnalysisError(f"{folder}: no acceleration has {MIN_ROWS} samples of a flow after its settling time"
                                     + (f" ({notes[0]})" if notes else ""))
    eta = combine([s["acceleration_nm_ps2"] for s in stages], [s["eta_mPa_s"] for s in stages], [s["eta_se"] for s in stages])
    if eta["how"] == "extrapolated":
        notes.append("the viscosity changes with the acceleration, so the headline is the value at zero acceleration"
                     + ("; weaker accelerations would need less of that" if eta["slope"] < 0 else ""))
    hot = [s for s in stages if abs(s["temperature_K"] / temp - 1.0) > 0.01]
    if hot:
        notes.append("the flow heated the liquid: " + ", ".join(f"{s['temperature_K']:.1f} K at {s['acceleration_nm_ps2']:g} "
                                                                "nm/ps²" for s in hot) + f" instead of {temp:g} K")
    out: dict = {"kind": "transport-properties", "folder": folder.name, "name": mol.get("name"), "smiles": mol.get("smiles"),
                 "forcefield": mol.get("label"), "engine": run.engine, "temperature_K": temp,
                 "pressure_atm": float(cfg.get("pressure_atm", 1.0)), "molecules": int(meta["n_molecules"]), "box_A": b,
                 "density_g_cm3": rho, "density_se": float(box["density_se"]), "stages": stages, "viscosity": eta,
                 "finished": bool(run.part_done("flow")), "notes": notes}
    ds = [s["diffusion"] for s in stages if s.get("diffusion")]
    if ds and eta["eta_mPa_s"] > 0:
        out["diffusion"] = _diffusion(ds, b, eta, temp, pool)
        if not all(d["reached"] for d in ds):
            notes.append(f"the molecules moved {min(d['moved_A'] for d in ds):.1f} Å in a quarter of a stage, less than their "
                         f"own diameter ({diameter:.1f} Å): the self-diffusion coefficient is too high; run longer stages")
    refs = meta.get("references") or {}
    out["reference"] = {"viscosity": _reference(eta["eta_mPa_s"], eta["eta_se"], refs.get("viscosity_mPa_s")),
                        "diffusion": (_reference(out["diffusion"]["D_1e9_m2_s"], out["diffusion"]["D_se"],
                                                 refs.get("diffusion_1e9_m2_s")) if "diffusion" in out else None),
                        "density": _reference(rho, float(box["density_se"]), refs.get("density_g_cm3")),
                        "note": refs.get("note") or ""}
    return out


def _diffusion(ds: Sequence[Mapping], box: Sequence[float], eta: Mapping, temp: float, pool) -> dict:
    """The stages' coefficients pooled for y and z, corrected for the box, and their mean."""
    per = [pool((d["D_1e9_m2_s"][i], d["D_se"][i]) for d in ds) for i in (0, 1)]
    image = TR.image_correction(box)[1:]                                         # 1/Å, along y and z
    unit = KB * temp / (6.0 * math.pi * eta["eta_mPa_s"] * 1e-3) * 1e10 * 1e9    # m²/s per 1/Å, in 1e-9 m²/s
    add = [float(unit * x) for x in image]
    fixed = [p["mean"] + c for p, c in zip(per, add)]
    rel = float(eta["eta_se"]) / float(eta["eta_mPa_s"])
    se = 0.5 * math.sqrt(per[0]["se"] ** 2 + per[1]["se"] ** 2 + (rel * (add[0] + add[1])) ** 2)
    return {"D_1e9_m2_s": 0.5 * (fixed[0] + fixed[1]), "D_se": se, "box_y": per[0]["mean"], "box_z": per[1]["mean"],
            "box_y_se": per[0]["se"], "box_z_se": per[1]["se"], "correction_y": add[0], "correction_z": add[1],
            "y": fixed[0], "z": fixed[1], "lag_ps": ds[0]["lag_ps"]}


# ------------------------------------------------------------------------------------------------ the report
#: the report's name of a value to compare with -> the property it is (``chem.thermoml.PROPERTIES``)
REFERENCE_KEYS = {"viscosity": "viscosity", "diffusion": "self_diffusion", "density": "density"}


def table_rows(r: Mapping) -> list[tuple[str, str, str]]:
    """(property, value ± error, the value to compare with and the difference) rows."""
    ref = r.get("reference") or {}

    def against(key: str, digits: int) -> str:
        return against_text(ref, key, REFERENCE_KEYS[key], digits)

    e = r["viscosity"]
    rows = [("Viscosity (mPa·s)", _pm(e["eta_mPa_s"], e["eta_se"], 3), against("viscosity", 3))]
    if "diffusion" in r:
        d = r["diffusion"]
        rows.append(("Self-diffusion coefficient (10⁻⁹ m²/s)", _pm(d["D_1e9_m2_s"], d["D_se"], 3), against("diffusion", 3)))
    return rows + [("Density (g/cm³)", _pm(r["density_g_cm3"], r["density_se"], 4), against("density", 4))]


def format_report(r: Mapping) -> str:
    """The Markdown report (``transport_properties.md``)."""
    b = r["box_A"]
    out = [f"# {r['name']}: viscosity and self-diffusion at {r['temperature_K']:g} K and {r['pressure_atm']:g} atm", "",
           f"{r['molecules']} molecules in a box of {b[0]:.1f} x {b[1]:.1f} x {b[2]:.1f} Å, {r['engine']}. {r['forcefield']}."
           + ("" if r["finished"] else " The run is not finished."), "",
           "| Property | Simulated | To compare with (difference) |", "|---|---|---|"]
    out += [f"| {a} | {v} | {c} |" for a, v, c in table_rows(r)]
    out += reference_foot(r.get("reference") or {}, REFERENCE_KEYS)
    e = r["viscosity"]
    out += ["", "## Viscosity", "", "| Acceleration (nm/ps²) | ns | Flow (m/s) | Shear rate (1/s) | T (K) | η (mPa·s) |",
            "|---|---|---|---|---|---|"]
    out += [f"| {s['acceleration_nm_ps2']:g} | {s['ns']:.2f} | {_pm(s['V_m_s'], s['V_se'], 2)} | {s['shear_rate_per_s']:.2g} | "
            f"{s['temperature_K']:.1f} | {_pm(s['eta_mPa_s'], s['eta_se'], 3)} |" for s in r["stages"]]
    if "zero_mPa_s" in e:
        out += ["", f"At zero acceleration (a line in A²): {_pm(e['zero_mPa_s'], e['zero_se'], 3)}; mean: "
                    f"{_pm(e['mean_mPa_s'], e['mean_se'], 3)}. "
                + ("The values change with the acceleration, so the extrapolated one counts." if e["how"] == "extrapolated"
                   else "The values agree within their errors, so the mean counts.")]
    out += ["", f"This is the viscosity for a wave of {b[2]:.0f} Å. A longer box (`--length`) shows whether that matters."]
    if "diffusion" in r:
        d = r["diffusion"]
        out += ["", "## Self-diffusion", "", "| Direction | In the box | Box correction | Corrected |", "|---|---|---|---|"]
        out += [f"| {x} | {_pm(d[f'box_{x}'], d[f'box_{x}_se'], 3)} | {d[f'correction_{x}']:+.3f} | {d[x]:.3f} |" for x in "yz"]
        out += ["", f"In 10⁻⁹ m²/s, fitted from {d['lag_ps'][0]:.0f} to {d['lag_ps'][1]:.0f} ps."]
    out += ["", "± is one standard error."]
    if r.get("notes"):
        out += [""] + [f"- {n}" for n in r["notes"]]
    return "\n".join(out) + "\n"


def write_report(folder: str | Path, r: Mapping) -> tuple[Path, Path]:
    folder = Path(folder)
    sim.write_json_atomic(folder / JSON_NAME, dict(r))
    (folder / REPORT_NAME).write_text(format_report(r), encoding="utf-8")
    return folder / REPORT_NAME, folder / JSON_NAME


def compare_lines(results: Sequence[Mapping]) -> list[str]:
    """One line per run, for several folders at once."""
    head = f"{'run':32s} {'viscosity mPa s':>17s} {'vs meas.':>9s} {'D 1e-9 m2/s':>17s} {'vs meas.':>9s}"
    out = [head, "-" * len(head)]
    for r in results:
        ref = r.get("reference") or {}
        pct = [(f"{x['percent']:+.1f} %" if x else "") for x in (ref.get("viscosity"), ref.get("diffusion"))]
        e, d = r["viscosity"], r.get("diffusion") or {}
        out.append(f"{str(r['folder'])[:32]:32s} {_pm(e['eta_mPa_s'], e['eta_se'], 3):>17s} {pct[0]:>9s} "
                   f"{_pm(d.get('D_1e9_m2_s'), d.get('D_se'), 3):>17s} {pct[1]:>9s}")
    return out


def to_json(results: Sequence[Mapping]) -> str:
    return json.dumps(list(results) if len(results) != 1 else results[0], indent=1)
