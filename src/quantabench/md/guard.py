"""The blow-up guard's checks that the run supervisor makes from an engine's own files (GUARD-2, OPENMM-2).

SLAB-START-1 put a blow-up guard into a liquid slab's runs (``md.liquid.LiquidSlabConfig.guard``, on by default):
OpenMM's runner checks every thermo row itself (``md.openmm_run.thermo_problem``: the temperature against the
thermostat's, the potential energy's jump from the row before) and the bulk's end; LAMMPS' inputs check the
temperature with ``fix halt`` and the bulk's end. A LAMMPS input cannot keep the row before, so the energy's jump is
checked here, by the supervisor, from the log as LAMMPS writes it, and the bulk's end is checked against the NPT's own
density plateau for both engines:

* ``ThermoGuard`` (LAMMPS): each thermo row of a segment's log (``md.telemetry.LogTail`` hands the rows over as they
  are written): a temperature or potential energy that is not finite, or a potential energy that moved by more than
  ``pe_kt`` kT per atom (at the thermostat's temperature then, ``thermostat_T``) since the row before. Rows without
  dynamics (a minimization, a ``run 0`` before the velocities exist: temperature 0) are passed over, and the step
  counter starting again (``reset_timestep``) starts the comparison again. The supervisor then stops LAMMPS and marks
  the segment failed with ``QB_ERROR``.
* ``plateau_problem`` (both engines, after the bulk part, before the slab): the mean density of the NPT's last tenth
  against the median of its second half before that (``bulk_density.txt``'s 1-ps blocks); a bulk whose end has left
  its own plateau by more than ``plateau`` (relative) is not handed to the slab.

Calibrated on healthy runs (read-only, 2026-12-02): FF-1's LAMMPS bulks of ~2,000 atoms, the OpenMM C8F18 controls
and chain slabs of 10,000-40,000 atoms. Their largest jump was 1.3-1.6 kT per atom (the warm-up's first ps, as a
minimized box takes up energy), every other one below 0.11; the last tenth's mean was within 1.2 % of the plateau.
The C8F18 bulk that blew up with finite energies (l4x, 2026-11-29) jumped by ~2e16 kT per atom at its step 248,000,
and its last tenth sat 13.5 % below its (spoilt) plateau.

A run that blew up is started over, not resumed (``START_OVER``): ``md resume`` continues from the last checkpoint,
which can already hold the blow-up (l4x's did). Pure Python, as ``md.supervisor``.
"""

from __future__ import annotations

import math
import statistics
from collections.abc import Callable, Sequence
from pathlib import Path

KB_KCAL = 0.0019872043          # kcal/mol/K
#: the potential energy may move by at most this many kT per atom between two thermo rows (both engines)
PE_JUMP_KT = 100.0
#: the NPT's last tenth must lie within this fraction of its own density plateau
PLATEAU_TOL = 0.05
#: fewer 1-ps blocks than this in the NPT (a test protocol): no plateau to compare with
MIN_PLATEAU_BLOCKS = 50
#: what the supervisor says after a blow-up, instead of "continue with md resume"
START_OVER = ("the run blew up: start it over from a new folder (quantabench-cli md liquid-slab ... -o NEWDIR), "
              "not with md resume, which continues from the last checkpoint, and that can already hold the blow-up")


def settings(protocol_guard: dict | None, engine: str, cfg: dict | None = None) -> dict | None:
    """The supervisor's guard settings for a liquid slab ({"pe_kt", "plateau"}; None: off), from run.json's
    ``protocol.guard`` record, else (a folder written before the guard recorded itself) from its config: on for
    OpenMM (whose runner applies its defaults to such folders), off for LAMMPS (whose inputs have no guard)."""
    rec = protocol_guard or {}
    cfg = cfg or {}
    if rec:
        if not rec.get("on"):
            return None
        pe = rec.get("energy_kt_per_atom")
        tol = rec.get("bulk_end_plateau_tolerance")
    elif engine == "openmm" and cfg.get("guard", True):
        pe, tol = cfg.get("guard_pe_kt"), cfg.get("guard_bulk_plateau")
    else:
        return None
    return {"pe_kt": float(pe) if pe else PE_JUMP_KT, "plateau": float(tol) if tol else PLATEAU_TOL}


def thermostat_T(stage, step: int, cfg: dict) -> float | None:
    """The thermostat's temperature (K) at ``step`` of ``stage`` (``md.sim.Stage``): ``anneal_temperature`` in the
    melt-and-cool's anneal, its linear ramp in the cool, else the run's temperature."""
    T = cfg.get("temperature")
    T = float(T) if T is not None else None
    Ta = cfg.get("anneal_temperature")
    if stage is None or Ta is None or T is None:
        return T
    if stage.name == "anneal":
        return float(Ta)
    if stage.name == "cool" and stage.end > stage.start:
        f = min(max((int(step) - stage.start) / (stage.end - stage.start), 0.0), 1.0)
        return float(Ta) + (T - float(Ta)) * f
    return T


class ThermoGuard:
    """The energy check of a LAMMPS segment's thermo rows (the module docstring). ``row(header, values)`` for each
    row as it is read; ``problem`` is the first trip (None: none)."""

    def __init__(self, n_atoms: int, pe_kt: float, target_T: Callable[[int], float | None]):
        self.n_atoms = int(n_atoms or 0)
        self.pe_kt = float(pe_kt)
        self.target_T = target_T
        self.prev: tuple[int, float] | None = None       # (step, pe) of the last dynamics row
        self.problem: str | None = None
        self.rows = 0

    def row(self, header: Sequence[str], values: Sequence[float]) -> str | None:
        if self.problem is not None or "Temp" not in header or "PotEng" not in header:
            return None
        step = int(values[0])
        temp = float(values[header.index("Temp")])
        pe = float(values[header.index("PotEng")])
        self.rows += 1
        if not (math.isfinite(temp) and math.isfinite(pe)):
            self.problem = f"the temperature or the energy is not finite at step {step} (T {temp}, pe {pe})"
            return self.problem
        if temp <= 0.0:                     # a minimization or a run 0 before the velocities: no dynamics
            self.prev = None
            return None
        if self.prev is not None and step < self.prev[0]:      # reset_timestep: a new stretch of dynamics
            self.prev = None
        if self.prev is not None and self.n_atoms:
            T = self.target_T(step) or temp
            limit = self.pe_kt * self.n_atoms * KB_KCAL * float(T)
            if abs(pe - self.prev[1]) > limit:
                self.problem = (f"potential energy {self.prev[1]:.6g} -> {pe:.6g} kcal/mol between steps "
                                f"{self.prev[0]} and {step} (more than {self.pe_kt:g} kT per atom)")
                return self.problem
        self.prev = (step, pe)
        return None


def read_density_blocks(path: str | Path) -> list[tuple[int, float]]:
    """The bulk NPT's density blocks (step, g/cm³) of ``bulk_density.txt`` (``fix ave/time`` rows, or OpenMM's in
    the same layout), by step, the last row of a step kept (a resumed segment rewrites its start)."""
    rows: dict[int, float] = {}
    try:
        text = Path(path).read_text(encoding="utf-8", errors="replace")
    except OSError:
        return []
    for line in text.splitlines():
        tok = line.split()
        if len(tok) < 2 or tok[0].startswith("#"):
            continue
        try:
            rows[int(float(tok[0]))] = float(tok[1])
        except ValueError:
            continue
    return sorted(rows.items())


def plateau_problem(blocks: Sequence[tuple[int, float]], tol: float = PLATEAU_TOL,
                    min_blocks: int = MIN_PLATEAU_BLOCKS) -> tuple[str | None, dict]:
    """(why the bulk's end is off its own plateau or None, the numbers): the mean of the last tenth of ``blocks``
    against the median of the second half before it. Fewer than ``min_blocks`` blocks: not checked (None, {})."""
    vals = [float(v) for _s, v in blocks]
    k = len(vals)
    if k < max(int(min_blocks), 10):
        return None, {}
    tail = vals[k - max(1, k // 10):]
    window = vals[k // 2: k - len(tail)]
    if not window:
        return None, {}
    if not all(math.isfinite(v) for v in (*window, *tail)):
        return "its density is not finite", {"blocks": k}
    plateau = statistics.median(window)
    if plateau <= 0:
        return f"its density plateau is {plateau:g} g/cm3", {"blocks": k}
    end = statistics.fmean(tail)
    ratio = end / plateau
    out = {"blocks": k, "plateau_g_cm3": plateau, "end_g_cm3": end, "ratio": ratio, "tolerance": float(tol),
           "tail_blocks": len(tail), "window_blocks": len(window)}
    if abs(ratio - 1.0) > float(tol):
        return (f"its density over the NPT's last {len(tail)} density blocks averaged {end:.4g} g/cm3, {ratio:.3f} x "
                f"the NPT's own plateau {plateau:.4g} (more than {float(tol):.0%} off)"), out
    return None, out


def is_blowup(error: str | None) -> bool:
    """Whether a segment's error is a blow-up (the guard's, either engine's, or OpenMM's non-finite energy)."""
    e = (error or "").lower()
    return "blow-up guard" in e or "blew up" in e
