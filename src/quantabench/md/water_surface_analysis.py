"""The free energy profile through the surface of water from a run of ``md.water_surface`` (MD-PMF-1): ``surface.txt`` -> K_ia, log Kaw and their errors.

    r = analyze(folder)                       # Result
    write_report(folder, r)                   # surface_energy.md, .json and surface_profile.csv

**The profile.** Each window's settling stretch is left out. MBAR joins the windows of all copies (the springs are the only difference between them), the springs
are taken back sample by sample, and the histogram of the heights is the profile w(z), 0 deep in the water.

**K_ia** = ∫ (exp(-w/RT) - 1) dz in the water + ∫ exp(-w/RT) dz over it, up to where the windows end: the surface excess over the concentration in the water, with the
surface where the water at its bulk density would end (Gibbs' dividing surface). For a neutral molecule what is simply gas is taken off, and the plateau over the
surface gives log Kaw.

**The error** is the scatter of ``BLOCKS`` profiles, each from one part of every window, or half the difference between the two directions where that is more. The checks, each a line in the report: neighbouring windows
overlap; the profile is flat deep in the water; the copies that went down and those that went up agree.
"""

from __future__ import annotations

import csv
import json
import math
from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

from . import alchemy as AL
from . import openmm_engine as OE
from . import water_surface as WS

KB = OE.BOLTZ_KCAL
BIN, FINE = 0.2, 0.01                        # Å: of the profile, and of the heights that MBAR sees
FLAT = 3.0                                   # Å of the profile that count as the bulk, at its deep end, and as the gas, at the other
BLOCKS = 4
MIN_OVERLAP = 0.03
REPORT, RESULT, PROFILE = "surface_energy.md", "surface_energy.json", "surface_profile.csv"


class SurfaceError(ValueError):
    """The folder has nothing to analyse, or not enough."""


@dataclass
class Result:
    name: str
    solute: str                              # SMILES
    charge: int
    water: str                               # the water model's key
    temperature: float
    well_kcal: float                         # the lowest point of the profile, below the bulk water
    well_error: float
    well_at: float                           # Å over the surface
    log_kia: float | None                    # K_ia in cm; None where nothing gathers at the surface
    log_kia_error: float | None
    kia_cm: float
    kia_error: float
    gas_kcal: float | None                   # the gas over the bulk water: minus the free energy of solvation (1 mol/L in both)
    gas_error: float | None
    log_kaw: float | None
    log_kaw_error: float | None
    directions: tuple[float, float] | None   # the well from the copy that went down and from the one that went up
    overlaps: list[float]                    # of neighbouring windows, from the deep end
    done: int
    total: int
    ns: float
    copies: int
    profile: list[tuple[float, float, float]]          # Å over the surface, w and its error (kcal/mol)
    forcefield: str = ""
    reference: float | None = None
    reference_note: str = ""
    estimate: float | None = None            # chem.surface_activity's
    warnings: list[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        return asdict(self)


def read_samples(path: str | Path) -> np.ndarray:
    """(step, window, the height of each copy) of every line of ``surface.txt``; a half-written last row is dropped."""
    lines = [line.split() for line in Path(path).read_text(encoding="utf-8").splitlines() if not line.startswith("#")]
    rows = [[float(x) for x in t] for t in lines if len(t) == len(lines[0]) >= 4]
    if not rows:
        raise SurfaceError(f"{path}: no samples yet")
    return np.array(list({r[0]: r for r in rows}.values()))                        # a run that went on from an older checkpoint wrote some steps twice


def _weights(z: list[np.ndarray], centres: np.ndarray, k: float, beta: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(heights, the weight of the samples there without the springs, the windows' overlap matrix) for the samples of each window. The springs' energy depends on
    the height alone, so the samples are counted at heights ``FINE`` apart, which makes MBAR quick for any number of them."""
    counts = np.array([len(x) for x in z])
    at, times = np.unique(np.round(np.concatenate(z) / FINE).astype(int), return_counts=True)
    at = at * FINE
    u = 0.5 * beta * k * (at[None] - centres[:, None]) ** 2
    f, _cov = AL.mbar(u, counts, times)
    a = np.log(counts)[:, None] + f[:, None] - u
    total = AL._logsumexp(a, 0)
    p = np.exp(a - total)
    return at, times * np.exp(total.min() - total), (p * times) @ p.T / counts[:, None]


def _profile(z: list[np.ndarray], centres, k: float, kt: float, edges: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(w in kcal/mol at the bins, 0 as the mean density of the deep end; overlap); inf where no sample fell."""
    every, weight, shared = _weights(z, centres, k, 1.0 / kt)
    h, _e = np.histogram(every, bins=edges, weights=weight)
    mid = 0.5 * (edges[1:] + edges[:-1])
    deep = h[mid < edges[0] + FLAT]
    if not deep.sum() > 0:
        raise SurfaceError("no sample deep in the water: the windows are too short for the molecule to settle there (--window-ns)")
    with np.errstate(divide="ignore"):
        return -kt * np.log(h / deep.mean()), shared


def _numbers(w: np.ndarray, mid: np.ndarray, kt: float, charged: bool) -> dict:
    """What a profile says; ``mid`` counts from the surface."""
    c = np.exp(-w / kt)                                                           # the concentration over that in the bulk
    inner = mid < 0
    gas = 0.0 if charged else float(c[mid > mid[-1] - FLAT].mean())
    excess = BIN * (float((c[inner] - 1.0).sum()) + float((c[~inner] - gas).sum()))
    i = int(np.argmin(np.convolve(np.where(np.isfinite(w), w, 99.0), np.ones(3) / 3.0, mode="same")[1:-1])) + 1
    return {"kia": excess * 1e-8, "well": float(w[max(0, i - 1):i + 2].mean()), "at": float(mid[i]), "gas": None if charged or gas <= 0 else -kt * math.log(gas)}


def by_height(data: np.ndarray, win: Mapping) -> tuple[list[np.ndarray], list[np.ndarray], int]:
    """(the settled samples of the copies going down, of those going up, each a list by height from the deep end; how many windows have enough)."""
    n, each, half = len(win["heights"]), len(win["stages"]), int(win["per_side"])
    down: list[np.ndarray] = [np.zeros(0)] * n
    up: list[np.ndarray] = [np.zeros(0)] * n
    done = 0
    for i, s in enumerate(win["stages"]):
        mine = data[(data[:, 1] == i) & (data[:, 0] > s["settled"])]
        if len(mine) < 4 * BLOCKS:
            break
        for j in range(half):
            down[n - 1 - j * each - i], up[j * each + i] = mine[:, 2 + j], mine[:, 2 + half + j]
        done += 1
    return down, up, done


def so_far(meta: Mapping, data: np.ndarray) -> tuple[np.ndarray, np.ndarray, int] | int:
    """For the plot of a run that goes on: (height over the surface, free energy, windows done), or the windows done alone as long as some height has no copy."""
    win = meta["windows"]
    down, up, done = by_height(data, win)
    both = [np.concatenate([a, b]) for a, b in zip(down, up, strict=True)]
    if any(len(x) == 0 for x in both):
        return done
    centres = np.array(win["heights"], dtype=float)
    edges = _edges(centres)
    w, _shared = _profile(both, centres, float(win["spring_kcal_A2"]), KB * float(meta["config"]["temperature"]), edges)
    return 0.5 * (edges[1:] + edges[:-1]) - float(win["surface_A"]), w, done


def _edges(centres: np.ndarray) -> np.ndarray:
    return np.arange(centres[0] - 0.5 * BIN, centres[-1] + 0.5 * BIN + 1e-9, BIN)


def analyze(folder: str | Path) -> Result:
    folder = Path(folder)
    meta = OE.read_setup(folder)
    if meta.get("kind") != WS.KIND:
        raise SurfaceError(f"{folder}: not a folder of md water-surface")
    if not (folder / WS.SAMPLES).is_file():
        raise SurfaceError(f"{folder}: no {WS.SAMPLES} yet (quantabench-cli md run {folder})")
    data = read_samples(folder / WS.SAMPLES)
    win, cfg = meta["windows"], meta["config"]
    kt, surface, k = KB * float(cfg["temperature"]), float(win["surface_A"]), float(win["spring_kcal_A2"])
    centres = np.array(win["heights"], dtype=float)
    n, each, half = len(centres), len(win["stages"]), int(win["per_side"])
    down, up, done = by_height(data, win)
    both = [np.concatenate([a, b]) for a, b in zip(down, up, strict=True)]
    if done < each and any(len(x) == 0 for x in both):
        raise SurfaceError(f"{folder}: {done} of {each} windows have samples; every height needs a copy that was there, so at least {math.ceil(each / 2)}")
    edges = _edges(centres)
    mid = 0.5 * (edges[1:] + edges[:-1]) - surface
    charged = bool(meta["solute"]["charge"])
    w, shared = _profile(both, centres, k, kt, edges)
    best = _numbers(w, mid, kt, charged)

    def part(x: np.ndarray, b: int) -> np.ndarray:
        cut = [len(x) * j // BLOCKS for j in (b, b + 1)]
        return x[cut[0]:cut[1]]

    blocks, profiles = [], []
    for b in range(BLOCKS):
        wb, _s = _profile([np.concatenate([part(a, b), part(c, b)]) for a, c in zip(down, up, strict=True)], centres, k, kt, edges)
        profiles.append(wb)
        blocks.append(_numbers(wb, mid, kt, charged))

    ways = [_numbers(_profile(x, centres, k, kt, edges)[0], mid, kt, charged) for x in (down, up)] if done == each else []

    def error(get) -> float | None:
        values, two = [get(x) for x in blocks], [get(x) for x in ways]
        if any(v is None for v in values + two):
            return None
        return max(float(np.std(values, ddof=1) / math.sqrt(BLOCKS)), 0.5 * abs(two[0] - two[1]) if two else 0.0)

    def log_of(x: dict) -> float | None:
        return math.log10(x["kia"]) if x["kia"] > 0 else None

    with np.errstate(invalid="ignore"):
        scatter = np.std(np.array(profiles), axis=0, ddof=1) / math.sqrt(BLOCKS)
    kia, kia_err = best["kia"], error(lambda x: x["kia"])
    log_kia, log_err = log_of(best), error(log_of)
    gas = best["gas"]
    gas_err = error(lambda x: x["gas"]) if gas is not None else None
    from ..chem import surface_activity as S

    try:
        estimate = S.estimate(meta["solute"]["smiles"], kelvin=float(cfg["temperature"])).log_kia
    except ValueError:
        estimate = None
    choices = meta["choices"]
    rt = kt * math.log(10.0)
    r = Result(meta["name"], meta["solute"]["smiles"], int(meta["solute"]["charge"]), meta["water"]["key"], float(cfg["temperature"]), best["well"],
               error(lambda x: x["well"]), best["at"], log_kia if log_err is not None and log_err < 0.5 else None, log_err, kia, kia_err, gas, gas_err,
               None if gas is None else -gas / rt, None if gas_err is None else gas_err / rt,
               tuple(x["well"] for x in ways) if ways else None,
               [float(min(shared[j, j + 1], shared[j + 1, j])) for j in range(n - 1)], done, each, float(data[-1, 0]) * float(cfg["timestep"]) / 1e6, 2 * half,
               [(round(float(a), 3), round(float(b), 4), round(float(c), 4)) for a, b, c in zip(mid, w, scatter, strict=True) if math.isfinite(b)],
               str(meta["molecule"].get("label") or ""), choices.get("reference_log_kia"), choices.get("reference_note") or "", estimate)
    r.warnings = _checks(r, w, mid)
    return r


def _checks(r: Result, w: np.ndarray, mid: np.ndarray) -> list[str]:
    out = []
    if r.done < r.total:
        out.append(f"only {r.done} of {r.total} windows have samples: some heights rest on one copy")
    if thin := [j for j, o in enumerate(r.overlaps, 1) if o < MIN_OVERLAP]:
        out.append(f"windows {', '.join(f'{j}/{j + 1}' for j in thin)} from the deep end share less than {MIN_OVERLAP:.0%} of their samples: closer windows "
                   "(--spacing)")
    deep = mid < mid[0] + FLAT
    half = len(w[deep]) // 2
    tilt = float(w[deep][half:].mean() - w[deep][:half].mean())
    if abs(tilt) > max(0.3, 3.0 * r.well_error):
        out.append(f"the profile still changes by {abs(tilt):.1f} kcal/mol at its deep end: longer windows (--window-ns) or deeper ones (--depth, --thickness)")
    if r.directions and abs(r.directions[0] - r.directions[1]) > 0.8:
        out.append(f"the well is {-r.directions[0]:.1f} kcal/mol deep on the way into the water and {-r.directions[1]:.1f} on the way out: "
                   "not settled, longer windows (--window-ns, --settle-ps)")
    return out


# ------------------------------------------------------------------------------------------------ the report
def headline(r: Result) -> str:
    if r.log_kia is None:
        out = f"no adsorption beyond the error: K_ia {r.kia_cm:.1e} ± {r.kia_error:.0e} cm"
    else:
        out = f"log K_ia {r.log_kia:.2f}" + (f" ± {r.log_kia_error:.2f}" if r.log_kia_error is not None else "") + " (K_ia in cm)"
    out += f", {-r.well_kcal:.1f} ± {r.well_error:.1f} kcal/mol below the bulk water at its lowest, {abs(r.well_at):.1f} Å {'over' if r.well_at >= 0 else 'under'} the surface"
    if r.log_kaw is not None:
        out += f"; log Kaw {r.log_kaw:.2f}" + (f" ± {r.log_kaw_error:.2f}" if r.log_kaw_error is not None else "")
    return out


def reference_label(note: str) -> str:
    """"measured" for a value from the look-up (Brusseau 2019, named in the note), else "reference value given at set-up"."""
    from ..chem import measured as MS

    return MS.reference_label(note, "log_kia")


def lines(r: Result) -> list[str]:
    out = [f"{r.name}: {headline(r)}", f"  {r.temperature:g} K, {r.done} of {r.total} windows, {r.ns:.2f} ns, {r.copies} copies"]
    if r.directions:
        out.append(f"  the well on the way into the water {r.directions[0]:.2f}, on the way out {r.directions[1]:.2f} kcal/mol")
    if r.reference is not None:
        out.append(f"  {reference_label(r.reference_note)}, log K_ia {r.reference:.2f}" + (f" ({r.log_kia - r.reference:+.2f})" if r.log_kia is not None else "")
                   + (f": {r.reference_note}" if r.reference_note else ", no source noted"))
    if r.estimate is not None:
        out.append(f"  estimated from its size and charge: {r.estimate:.1f}")
    return out + [f"  warning: {w}" for w in r.warnings]


def chart(r: Result, width: int = 640, height: int = 300) -> str:
    """The profile as SVG."""
    pts = [(z, w, e) for z, w, e in r.profile if w < max(8.0, (r.gas_kcal or 0.0) + 2.0)]
    lo_x, hi_x = pts[0][0], pts[-1][0]
    lo_y = math.floor(min(w for _z, w, _e in pts) - 0.3)
    hi_y = math.ceil(max(w for _z, w, _e in pts) + 0.3)
    left, right, top, bottom = 56, 12, 12, 44

    def x(v):
        return left + (v - lo_x) / (hi_x - lo_x) * (width - left - right)

    def y(v):
        return top + (hi_y - v) / (hi_y - lo_y) * (height - top - bottom)

    step = 1 if hi_y - lo_y <= 8 else 2 if hi_y - lo_y <= 16 else 5
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" font-family="sans-serif" font-size="12">',
           f'<rect width="{width}" height="{height}" fill="white"/>',
           f'<rect x="{x(lo_x):.1f}" y="{top}" width="{x(0) - x(lo_x):.1f}" height="{height - top - bottom}" fill="#dcebf7"/>']
    for v in range(lo_y, hi_y + 1, step):
        out.append(f'<line x1="{left}" x2="{width - right}" y1="{y(v):.1f}" y2="{y(v):.1f}" stroke="{"#888" if v == 0 else "#ddd"}"/>'
                   f'<text x="{left - 6}" y="{y(v) + 4:.1f}" text-anchor="end" fill="#444">{v}</text>')
    for v in range(math.ceil(lo_x / 5) * 5, math.floor(hi_x / 5) * 5 + 1, 5):
        out.append(f'<text x="{x(v):.1f}" y="{height - bottom + 16}" text-anchor="middle" fill="#444">{v}</text>')
    band = [f"{x(z):.1f},{y(w + e):.1f}" for z, w, e in pts] + [f"{x(z):.1f},{y(w - e):.1f}" for z, w, e in reversed(pts)]
    out += [f'<polygon points="{" ".join(band)}" fill="#1f77b4" fill-opacity="0.25"/>',
            f'<polyline points="{" ".join(f"{x(z):.1f},{y(w):.1f}" for z, w, _e in pts)}" fill="none" stroke="#1f77b4" stroke-width="2"/>',
            f'<text x="{(left + width - right) / 2:.0f}" y="{height - 8}" text-anchor="middle" fill="#222">Height over the surface of the water (Å)</text>',
            f'<text transform="translate(14 {(top + height - bottom) / 2:.0f}) rotate(-90)" text-anchor="middle" fill="#222">Free energy (kcal/mol)</text>',
            f'<text x="{x(lo_x) + 6:.1f}" y="{height - bottom - 6}" fill="#33607f">water</text></svg>']
    return "\n".join(out) + "\n"


def report(r: Result) -> str:
    out = [f"# {r.name}: free energy through the surface", "", f"**{headline(r)[0].upper()}{headline(r)[1:]}**, at {r.temperature:g} K in the dilute limit.", "",
           "![The free energy against the height over the surface](surface_profile.svg)", "", "| | Value |", "|---|---:|",
           f"| Lowest free energy (kcal/mol) | {r.well_kcal:.2f} ± {r.well_error:.2f} |", f"| at this height over the surface (Å) | {r.well_at:.1f} |",
           f"| K_ia (cm) | {r.kia_cm:.2e} ± {r.kia_error:.1e} |"]
    if r.log_kia is not None:
        out.append(f"| log K_ia | {r.log_kia:.2f}" + (f" ± {r.log_kia_error:.2f}" if r.log_kia_error is not None else "") + " |")
    if r.reference is not None:
        out.append(f"| log K_ia, {reference_label(r.reference_note)}{f' ({r.reference_note})' if r.reference_note else ', no source noted'} | {r.reference:.2f} |")
    if r.estimate is not None:
        out.append(f"| estimated from size and charge | {r.estimate:.1f} |")
    if r.gas_kcal is not None:
        out.append(f"| Gas over bulk water (kcal/mol) | {r.gas_kcal:.2f}" + (f" ± {r.gas_error:.2f}" if r.gas_error is not None else "") + " |")
        out.append(f"| log Kaw | {r.log_kaw:.2f}" + (f" ± {r.log_kaw_error:.2f}" if r.log_kaw_error is not None else "") + " |")
    out += ["", f"{r.forcefield}. {r.done} of {r.total} windows, {r.ns:.2f} ns; {r.copies} copies of the molecule, half of them going into the water and half coming out."]
    if r.directions:
        out.append(f"The well on the way in: {r.directions[0]:.2f}, on the way out: {r.directions[1]:.2f} kcal/mol.")
    if r.warnings:
        out += ["", *(f"- **Check:** {w}" for w in r.warnings)]
    out += ["", f"Overlap of neighbouring windows, from the deep end: {', '.join(f'{o:.2f}' for o in r.overlaps)}.", "",
            "MBAR over all windows (Shirts and Chodera 2008); ± is the standard error from four parts of every window, or half the difference between "
            "the two directions where that is more, for this force field. The surface is where the "
            "water at its bulk density would end. The profile: surface_profile.csv."]
    return "\n".join(out) + "\n"


def write_report(folder: str | Path, r: Result) -> list[Path]:
    folder = Path(folder)
    (folder / REPORT).write_text(report(r), encoding="utf-8")
    (folder / RESULT).write_text(json.dumps(r.to_dict(), indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    (folder / "surface_profile.svg").write_text(chart(r), encoding="utf-8")
    with open(folder / PROFILE, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["height_over_surface_A", "free_energy_kcal_mol", "standard_error"])
        w.writerows(r.profile)
    return [folder / REPORT, folder / RESULT, folder / PROFILE]


__all__: Sequence[str] = ("Result", "SurfaceError", "analyze", "chart", "headline", "lines", "report", "write_report")
