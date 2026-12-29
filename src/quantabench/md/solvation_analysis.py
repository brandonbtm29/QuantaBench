"""The free energy of solvation from a run of ``md.solvation`` (MD-FEP-1): ``solvation.txt`` -> ΔG(solv) with its error, and what follows from
it.

    r = analyze(folder)                       # Result
    write_report(folder, r)                   # solvation_energy.md and .json
    partition(water, octanol)                 # log K between two runs of one molecule

**The estimate.** Each window's settling stretch is left out, and of as many samples in a row as count as one (``alchemy.inefficiency`` of the
energy towards its neighbours) one is kept. MBAR joins all windows. The solute's Lennard-Jones energy beyond the cutoff is added as if the liquid
were uniform there. ΔG(solv) is for 1 mol/L in the gas and in the liquid at the run's temperature.

**The checks**, each a line in the report: neighbouring windows share enough samples (overlap at least ``MIN_OVERLAP``); the first and the second half
of every window agree within their errors; each window has enough independent samples.

What follows: log Kaw = ΔG / (RT ln 10) in water and Henry's constant; log K between two liquids from the difference of two runs; in its own liquid the
vapour pressure p = ρRT exp(ΔG/RT), ρ the liquid's molecules per volume.
"""

from __future__ import annotations

import json
import math
from collections.abc import Sequence
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

from . import alchemy as AL
from . import openmm_engine as OE
from . import solvation as SV
from .forcefield import recorded_ether_torsions, run_label

KB = OE.BOLTZ_KCAL                           # kcal/mol/K
R = 8.31446261815324                         # J/mol/K
MIN_OVERLAP, MIN_SAMPLES = 0.03, 20
REPORT, RESULT = "solvation_energy.md", "solvation_energy.json"


class SolvationError(ValueError):
    """The folder has nothing to analyse, or not enough."""


@dataclass
class Window:
    charges: float
    vdw: float
    samples: int
    inefficiency: float                      # samples in a row that count as one
    dG_kcal: float | None = None             # to the next window
    error: float | None = None
    overlap: float | None = None             # with the next window


@dataclass
class Result:
    name: str
    solute: str                              # SMILES
    solvent: str
    solvent_smiles: str
    water: str                               # the water model's key, "" in another liquid
    temperature: float
    dG_kcal: float                           # of solvation, 1 mol/L in both
    error: float
    electrostatic: float                     # its parts: the charges ...
    vdw: float                               # ... the Lennard-Jones energy within the cutoff and the cavity
    tail: float                              # ... and beyond the cutoff
    halves: tuple[float, float] | None       # from each window's first and second half
    windows: list[Window]
    done: int                                # windows finished
    total: int
    density: float                           # g/cm³ of the box
    ns: float
    forcefield: str = ""
    ether_torsions: str = ""                 # the molecule's perfluoroether torsion set (FF-1g), "" without one
    log_kaw: float | None = None             # in water
    vapour_pressure_Pa: float | None = None  # in its own liquid
    vapour_pressure_error: float | None = None   # as a factor
    reference: float | None = None
    reference_note: str = ""
    warnings: list[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        return asdict(self)


def read_samples(path: str | Path) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """(step, window, volume, dU[sample, window]) of ``solvation.txt``; a half-written last row is dropped."""
    rows = []
    width = None
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        t = line.split()
        width = width or len(t)
        if len(t) == width:
            rows.append([float(x) for x in t])
    if not rows:
        raise SolvationError(f"{path}: no samples yet")
    a = np.array(rows)
    return a[:, 0].astype(int), a[:, 1].astype(int), a[:, 2], a[:, 3:]


def _estimate(parts: Sequence[np.ndarray], beta: float) -> tuple[np.ndarray, np.ndarray, np.ndarray, list[int]]:
    """MBAR over the windows' samples (each ``dU[sample, window]`` in kcal/mol): (f, covariance, u, counts)."""
    counts = [len(p) for p in parts]
    u = beta * np.concatenate(parts).T
    f, cov = AL.mbar(u, counts)
    return f, cov, u, counts


def analyze(folder: str | Path, *, settled: bool = True) -> Result:
    folder = Path(folder)
    meta = OE.read_setup(folder)
    if meta.get("kind") != SV.KIND:
        raise SolvationError(f"{folder}: not a folder of md solvation")
    if not (folder / SV.SAMPLES).is_file():
        raise SolvationError(f"{folder}: no {SV.SAMPLES} yet (quantabench-cli md run {folder})")
    step, window, volume, du = read_samples(folder / SV.SAMPLES)
    stages, n_all = meta["windows"]["stages"], len(meta["windows"]["stages"])
    cfg = meta["config"]
    T = float(cfg["temperature"])
    kt = KB * T
    parts, g, vol, windows = [], [], [], []
    for k, s in enumerate(stages):
        mine = (window == k) & (step > (s["settled"] if settled else s["start"]))
        d, v = du[mine], volume[mine]
        if len(d) < 4:
            break
        toward = [x for x in (k - 1, k + 1) if 0 <= x < n_all]
        gk = max(AL.inefficiency(np.clip(d[:, x], -20 * kt, 20 * kt)) for x in toward)
        keep = d[np.unique(np.round(np.arange(0.0, len(d) - 0.5, gk)).astype(int))]
        parts.append(keep)
        g.append(gk)
        vol.append(float(v.mean()))
        windows.append(Window(s["lambda_elec"], s["lambda_vdw"], len(keep), round(gk, 2)))
    if len(parts) < 2:
        raise SolvationError(f"{folder}: {len(parts)} of {n_all} windows have samples; the free energy needs them all")
    n = len(parts)
    parts = [p[:, :n] for p in parts]
    f, cov, u, counts = _estimate(parts, 1.0 / kt)
    shared = AL.overlap(u, counts, f)
    for k in range(n - 1):
        windows[k].dG_kcal = -(f[k + 1] - f[k]) * kt                   # of putting it back: solvation's sign
        windows[k].error = AL.difference(cov, k, k + 1) * kt
        windows[k].overlap = float(min(shared[k, k + 1], shared[k + 1, k]))
    last_charged = max((k for k in range(n) if stages[k]["lambda_vdw"] == 1.0), default=0)
    elec, vdw = -(f[last_charged] - f[0]) * kt, -(f[n - 1] - f[last_charged]) * kt
    model = OE.load_model(folder / SV.START_DATA, folder / "ff.params")
    phys = OE.physics_from_setup(meta, "bulk")
    n_solute = int(meta["windows"]["solute_atoms"])
    tail = AL.tail_kcal(model, phys, n_solute, vol[0])
    total, error = elec + vdw + tail, AL.difference(cov, 0, n - 1) * kt
    halves = None
    if min(len(p) for p in parts) >= 8:
        half = [_estimate([p[: len(p) // 2] for p in parts], 1 / kt)[0], _estimate([p[len(p) // 2:] for p in parts], 1 / kt)[0]]
        halves = tuple(float(-(x[-1] - x[0]) * kt + tail) for x in half)
    solute = float(model.masses[:n_solute].sum())
    rho = (model.total_mass - solute) / vol[n - 1] / SV.AVOGADRO_A3            # the liquid alone, once the molecule is gone
    r = Result(meta["name"], meta["solute"]["smiles"], meta["solvent"]["name"], meta["solvent"]["smiles"], meta["solvent"].get("water") or "", T,
               total, error, elec, vdw, tail, halves, windows, n, n_all, rho, float(step[-1]) * float(cfg["timestep"]) / 1e6,
               run_label(meta), recorded_ether_torsions(meta.get("molecule") or {}), reference=meta["choices"].get("reference_kcal"),
               reference_note=meta["choices"].get("reference_note") or "")
    rtln10 = kt * math.log(10.0)
    if n < n_all:
        r.warnings.append(f"only {n} of {n_all} windows have samples: the molecule is not switched off yet, and the numbers are not its free energy")
    else:
        if r.water:
            r.log_kaw = total / rtln10
        elif _same(r.solute, r.solvent_smiles):
            conc = rho * 1e6 / float(meta["solvent"]["molar_mass"])           # mol/m³
            r.vapour_pressure_Pa = conc * R * T * math.exp(total / kt)
            r.vapour_pressure_error = math.exp(error / kt)
    r.warnings += _checks(r)
    return r


def _checks(r: Result) -> list[str]:
    out = []
    thin = [k for k, w in enumerate(r.windows[:-1], 1) if w.overlap is not None and w.overlap < MIN_OVERLAP]
    if thin:
        out.append(f"windows {', '.join(f'{k}/{k + 1}' for k in thin)} share less than {MIN_OVERLAP:.0%} of their samples: more windows there "
                   "(--vdw-steps, --elec-steps)")
    few = [k for k, w in enumerate(r.windows, 1) if w.samples < MIN_SAMPLES]
    if few:
        out.append(f"fewer than {MIN_SAMPLES} independent samples in window{'s' if len(few) > 1 else ''} {', '.join(map(str, few))}: longer windows "
                   "(--window-ns)")
    if r.halves is not None and abs(r.halves[0] - r.halves[1]) > 3.0 * math.sqrt(2.0) * math.sqrt(2.0) * max(r.error, 0.02):
        out.append(f"the two halves of the windows differ by {abs(r.halves[0] - r.halves[1]):.2f} kcal/mol, more than their error: not settled")
    return out


def _same(a: str, b: str) -> bool:
    from rdkit import Chem

    x, y = Chem.MolFromSmiles(a), Chem.MolFromSmiles(b)
    return x is not None and y is not None and Chem.MolToSmiles(x) == Chem.MolToSmiles(y)


def partition(a: Result, b: Result) -> tuple[float, float]:
    """(log K, error) of one molecule between the liquids of two runs, concentration in b's over that in a's: with water first and octanol second
    it is log Kow (for octanol without its water)."""
    if not _same(a.solute, b.solute):
        raise SolvationError(f"{a.name} and {b.name}: two different molecules")
    if abs(a.temperature - b.temperature) > 0.5:
        raise SolvationError(f"{a.name} at {a.temperature:g} K and {b.name} at {b.temperature:g} K: one temperature for both")
    if a.ether_torsions != b.ether_torsions:
        raise SolvationError(f"{a.name} has the perfluoroether torsions {a.ether_torsions} and {b.name} has {b.ether_torsions}: one force field for "
                             "both (--ether-torsions)")
    k = KB * a.temperature * math.log(10.0)
    return (a.dG_kcal - b.dG_kcal) / k, math.hypot(a.error, b.error) / k


# ------------------------------------------------------------------------------------------------ the report
def headline(r: Result) -> str:
    out = f"ΔG(solv) {r.dG_kcal:.2f} ± {r.error:.2f} kcal/mol"
    if r.log_kaw is not None:
        out += f", log Kaw {r.log_kaw:.2f} ± {r.error / (KB * r.temperature * math.log(10.0)):.2f}"
    if r.vapour_pressure_Pa is not None:
        out += f", vapour pressure {_pressure(r.vapour_pressure_Pa)} (within a factor of {r.vapour_pressure_error:.2f})"
    return out


def _pressure(pa: float) -> str:
    return f"{pa / 1000:.3g} kPa" if pa >= 100 else f"{pa:.3g} Pa"


def reference_label(note: str) -> str:
    """"measured" for a value from the look-up (Sander's compilation, named in the note), else "reference value given at set-up"."""
    from ..chem import measured as MS

    return MS.reference_label(note, "log_kaw")


def lines(r: Result) -> list[str]:
    out = [f"{r.name}: {headline(r)}",
           f"  charges {r.electrostatic:+.2f}, Lennard-Jones and cavity {r.vdw:+.2f}, beyond the cutoff {r.tail:+.2f} kcal/mol",
           f"  {r.temperature:g} K, {r.done} of {r.total} windows, {r.ns:.2f} ns; the liquid {r.density:.3f} g/cm³"]
    if r.halves:
        out.append(f"  first halves of the windows {r.halves[0]:.2f}, second halves {r.halves[1]:.2f} kcal/mol")
    if r.reference is not None:
        out.append(f"  {reference_label(r.reference_note)} {r.reference:.2f} kcal/mol ({r.dG_kcal - r.reference:+.2f})"
                   + (f": {r.reference_note}" if r.reference_note else ", no source noted"))
    return out + [f"  warning: {w}" for w in r.warnings]


def report(r: Result) -> str:
    out = [f"# {r.name}: free energy of solvation", "", f"**{headline(r)}** at {r.temperature:g} K, 1 mol/L in the gas and in the liquid.", ""]
    out += ["| Part | kcal/mol |", "|---|---:|", f"| charges | {r.electrostatic:.2f} |", f"| Lennard-Jones energy and cavity | {r.vdw:.2f} |",
            f"| Lennard-Jones beyond the cutoff | {r.tail:.2f} |", f"| **ΔG(solv)** | **{r.dG_kcal:.2f} ± {r.error:.2f}** |"]
    if r.reference is not None:
        out.append(f"| {reference_label(r.reference_note)}{f' ({r.reference_note})' if r.reference_note else ', no source noted'} | {r.reference:.2f} |")
    out += ["", f"{r.forcefield}. Solvent: {r.solvent}, {r.density:.3f} g/cm³ in this run. {r.done} of {r.total} windows, {r.ns:.2f} ns in all."]
    if r.halves:
        out.append(f"From the first halves of the windows {r.halves[0]:.2f}, from the second halves {r.halves[1]:.2f} kcal/mol.")
    if r.warnings:
        out += ["", *(f"- **Check:** {w}" for w in r.warnings)]
    out += ["", "| Window | charges | Lennard-Jones | independent samples | one counts for | ΔG to the next | error | overlap with the next |",
            "|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for k, w in enumerate(r.windows, 1):
        out.append(f"| {k} | {w.charges:g} | {w.vdw:g} | {w.samples} | {w.inefficiency:.1f} | "
                   + ("| | |" if w.dG_kcal is None else f"{w.dG_kcal:.3f} | {w.error:.3f} | {w.overlap:.2f} |"))
    out += ["", "MBAR over all windows (Shirts and Chodera 2008); the error is statistical, for this force field. The window's ΔG is of putting the "
            "molecule back."]
    return "\n".join(out) + "\n"


def write_report(folder: str | Path, r: Result) -> list[Path]:
    folder = Path(folder)
    (folder / REPORT).write_text(report(r), encoding="utf-8")
    (folder / RESULT).write_text(json.dumps(r.to_dict(), indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    return [folder / REPORT, folder / RESULT]
