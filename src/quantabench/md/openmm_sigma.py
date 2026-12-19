"""σ of an OpenMM liquid-slab run in double precision (OPENMM-1): a rerun of its saved frames.

An OpenMM run on an Apple GPU integrates in single precision, and the pressure tensor such a GPU gives by finite
differences is off by up to ~80 bar per sample (19 mN/m in one sample's σ: Runs/mac-gpu-2026-11-23). So the
pressure tensor σ comes from is not taken from the run: ``rerun`` evaluates the run's saved frames (``slab.dcd``)
again on the CPU in double precision and writes ``pressure_tensor.txt`` (step, Pxx, Pyy, Pzz in atm), the file
``md surface-tension`` reads for a LAMMPS run, with the Kirkwood-Buff estimator unchanged:

``lammps`` (where QuantaBench finds an ``lmp``; the default)
    LAMMPS ``rerun`` of the frames with the run's own model (``in.rerun``: the slab's styles, ``slab_start.data``,
    ``ff.params``, its k-space), ``compute pressure NULL virial``: what ``in.slab`` averages, minus the kinetic part,
    with the Coulomb k-space at least as accurate as ``RERUN_KSPACE_ACCURACY`` (1e-6, the default since
    2026-11-24; pilot B's 1e-5 biases σ by a few tenths of a mN/m). Frames go to LAMMPS as text dumps in chunks of
    ``CHUNK`` frames, deleted afterwards.
``openmm`` / ``openmm-reference``
    OpenMM's CPU platform (single-precision arithmetic with double accumulation; it agrees with the Reference
    platform's double precision to ~0.1 bar here) or its Reference platform (double, slow): each diagonal component
    as a central difference of the energy over an atomic strain of that axis, with the cutoff shift of
    ``md.openmm_engine.add_cutoff_shift`` (the mechanical virial, as LAMMPS'). Runs in the OpenMM environment.

The kinetic part of the pressure is the same in the three directions on average and cancels in σ; the file adds
its equipartition value (N − 1)·kT/V to each diagonal component, so the averages printed match a LAMMPS run's.

How many frames: σ's samples are nearly uncorrelated beyond ~20 fs (bond vibrations dominate the virial), so the
error bar shrinks with the number of frames. Pilot B's own 10-fs series, thinned (``thinning_table``), gives 0.30
mN/m from every 10 fs, 0.38 every 50 fs, 0.81 every 100 fs and 2.9 every 1 ps over 10 ns. Frames every 1 ps (117 KB
each for 9,780 atoms) are cheap to keep but 10 times less precise than pilot B; the run's on-the-fly samples
(``sigma_kb.txt``, every 20 fs by default, ``md.openmm_run``) carry the precision, and this rerun checks them for
bias at the steps both have (``compare_series``). When they pass, σ is reported from them (Brandon, 2026-11-24).

Once that check has passed, the frames have done their job: ``thin_frames`` keeps every ``frame_keep_every``-th
(10 by default; Brandon, 2026-11-24) for viewing and later checks and deletes the rest. It never runs before the
slab part has finished, every frame has its row in ``pressure_tensor.txt`` and the check has passed;
``pressure_tensor.txt`` keeps all its rows, so the analysis gives the same numbers afterwards.
"""

from __future__ import annotations

import contextlib
import math
import os
import subprocess
import sys
from collections.abc import Callable, Sequence
from pathlib import Path

import numpy as np

from . import dcd

CHUNK = 200                                        # frames per LAMMPS rerun process
#: the rerun's Coulomb k-space accuracy: never coarser than this. At pilot B's 1e-5 (the cutoff default until
#: 2026-11-24), LAMMPS' PPPM virial was off by +0.36 mN/m in σ on a frame of pilot B (C6F14, 16 Å) and +0.9 mN/m
#: on a small hexane slab (8 Å), against 1e-6 / 1e-7 (within 0.01 of each other) and OpenMM's PME, which agree;
#: 1e-6 is converged there (on 2,501 frames of pilot B: +0.252 ± 0.004 at 1e-5).
RERUN_KSPACE_ACCURACY = 1e-6
KCAL_MOL_A3_TO_ATM = 4184.0 / 6.02214076e23 / 1e-30 / 101325.0
BOLTZ_KCAL = 0.0019872043
PT_FILE = "pressure_tensor.txt"
FRAMES = "slab.dcd"
#: what ``thin_frames`` did (JSON): the rerun keeps the rows of the frames it deleted
THINNED_FILE = "slab_frames_thinned.json"
METHODS = ("auto", "lammps", "openmm", "openmm-reference", "none")


def _noop(_msg: str) -> None:
    pass


def is_openmm_run(folder: str | Path) -> bool:
    folder = Path(folder)
    try:
        import json

        return json.loads((folder / "run.json").read_text(encoding="utf-8")).get("engine") == "openmm"
    except (OSError, ValueError):
        return (folder / FRAMES).is_file() and (folder / "slab_start.data").is_file()


def done_steps(folder: str | Path) -> list[int]:
    p = Path(folder) / PT_FILE
    if not p.is_file():
        return []
    out = []
    for line in p.read_text(encoding="utf-8", errors="replace").splitlines():
        s = line.split()
        if s and s[0].lstrip("-").isdigit():
            out.append(int(s[0]))
    return out


def pending_frames(folder: str | Path) -> int:
    folder = Path(folder)
    if not (folder / FRAMES).is_file():
        return 0
    have = set(done_steps(folder))
    return sum(1 for s in dcd.frame_steps(folder / FRAMES) if s not in have)


def _header(folder: Path, how: str) -> None:
    p = folder / PT_FILE
    if not p.is_file() or p.stat().st_size == 0:
        p.write_text(f"# Pressure tensor of the saved frames ({FRAMES}), {how}: virial in double precision plus the "
                     "equipartition kinetic part (N-1)kT/V on each diagonal component (QuantaBench OpenMM engine)\n"
                     "# TimeStep c_thermo_press[1] c_thermo_press[2] c_thermo_press[3]\n", encoding="utf-8")


def _kinetic_atm(n_atoms: int, T: float, box: Sequence[float]) -> float:
    return (n_atoms - 1) * BOLTZ_KCAL * T / float(np.prod(box)) * KCAL_MOL_A3_TO_ATM


def _cut_after(folder: Path, step: int) -> None:
    """Drop rows past ``step`` (a rerun of a run that was cut back on resume)."""
    from . import sim

    sim.cut_at(folder / PT_FILE, "ave/time", step, keep_step=True)


def rerun(folder: str | Path, method: str = "auto", *, threads: int | None = None,
          echo: Callable[[str], None] = _noop, lammps: str | None = None,
          kspace_accuracy: float | None = None) -> dict:
    """Evaluate the frames not yet in ``pressure_tensor.txt`` (``method``: see the module docstring) and append
    them. Returns {"method", "frames", "done", "seconds"}; "method" is "none" when nothing was to do."""
    import time

    folder = Path(folder)
    if method not in METHODS:
        raise ValueError(f"rerun method {method!r}: {', '.join(METHODS)}")
    if not (folder / FRAMES).is_file():
        raise FileNotFoundError(f"{folder}: no {FRAMES} (the run saved no frames: frame_every 0?)")
    steps = dcd.frame_steps(folder / FRAMES)
    if steps:                         # rows past the last frame: a run cut back on resume (not frames thinned away)
        _cut_after(folder, max(steps[-1], int(thinned(folder).get("last_step") or 0)))
    have = set(done_steps(folder))
    todo = [s for s in steps if s not in have]
    if not todo or method == "none":
        return {"method": "none", "frames": 0, "done": len(have), "seconds": 0.0}
    if method == "auto":
        from . import bench

        info, _why = bench.find_lammps() if lammps is None else (lammps, "")
        method = "lammps" if info else "openmm"
    t0 = time.time()
    from .. import job_progress as JP

    # the progress record (JOBS-PROGRESS-1): progress.rerun.json beside the MD run's own progress.json. An OpenMM
    # rerun runs in a process of its own, which writes the record itself while it runs (no heartbeat from here)
    child = method != "lammps"
    writer = JP.Writer(JP.path_for(folder, "rerun"), "rerun", name=folder.name, unit="frames", total=len(steps),
                       done=len(have), rate_unit="frames/min", stage=f"double-precision rerun ({method})",
                       heartbeat_s=0 if child else JP.HEARTBEAT_S).start()
    counter = JP.CountProgress(writer, len(steps), len(have))
    try:
        if method == "lammps":
            _rerun_lammps(folder, todo, threads=threads, echo=echo, lammps=lammps, kspace_accuracy=kspace_accuracy,
                          on_frames=lambda n: counter.step(len(have) + n))
        else:
            _rerun_openmm_process(folder, "Reference" if method == "openmm-reference" else "CPU", threads=threads,
                                  echo=echo)
    except BaseException as exc:
        writer.finish("stopped" if isinstance(exc, KeyboardInterrupt) else "failed",
                      error=f"{type(exc).__name__}: {exc}", done=len(done_steps(folder)))
        raise
    _sort_rows(folder)
    n_done = len(done_steps(folder))
    writer.finish("done", done=n_done, message=f"{len(todo)} frames in {time.time() - t0:.0f} s")
    return {"method": method, "frames": len(todo), "done": n_done, "seconds": time.time() - t0}


def thinned(folder: str | Path) -> dict:
    """``thin_frames``' record of ``folder`` ({} when its frames were not thinned)."""
    import json

    try:
        out = json.loads((Path(folder) / THINNED_FILE).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}
    return out if isinstance(out, dict) else {}


def thin_frames(folder: str | Path, check: dict | None, keep_every: int | None = None) -> dict:
    """Keep every ``keep_every``-th frame of ``slab.dcd`` (default: the setup's ``frame_keep_every``, 10) and delete
    the rest, but only when nothing still needs them: the slab part has finished, every frame has its row in
    ``pressure_tensor.txt``, and ``check`` (``compare_series``' result, from ``surface_tension.analyze``) passed.
    Returns {"thinned": bool, "why": ..., and when thinned "frames_before", "frames_after", "bytes_before",
    "bytes_after", "every_steps"}."""
    import json
    from datetime import datetime

    from . import sim

    folder = Path(folder)
    path = folder / FRAMES

    def no(why: str) -> dict:
        return {"thinned": False, "why": why}

    if not path.is_file():
        return no(f"no {FRAMES}")
    try:
        cfg = json.loads((folder / "liquid_setup.json").read_text(encoding="utf-8")).get("config") or {}
    except (OSError, ValueError):
        cfg = {}
    keep = int(cfg.get("frame_keep_every", 10) if keep_every is None else keep_every)
    if keep <= 1:
        return no("frame_keep_every is off: every frame stays")
    h = dcd.read_header(path)
    every = int(cfg.get("frame_every") or h.every) * keep
    if h.every >= every:
        rec = thinned(folder)
        return {"thinned": True, "why": "thinned earlier", **rec} if rec else \
            no(f"frames every {h.every:,} steps already")
    try:
        if not sim.Run.load(folder).part_done("slab"):
            return no("the slab part has not finished")
    except sim.RunError as exc:
        return no(f"no finished run record ({exc})")
    if pending_frames(folder):
        return no(f"{pending_frames(folder)} frames are not in {PT_FILE} yet")
    if not check or not check.get("ok"):
        return no("the on-the-fly σ has not passed its check against the double-precision rerun")
    steps = dcd.frame_steps(path)
    size = path.stat().st_size
    before, after = dcd.thin(path, every)
    rec = {"date": datetime.now().isoformat(timespec="seconds"), "frame_keep_every": keep, "every_steps": every,
           "frames_before": before, "frames_after": after, "bytes_before": size, "bytes_after": path.stat().st_size,
           "last_step": steps[-1] if steps else 0,
           "check": {k: check.get(k) for k in ("n", "mean_diff_mN_m", "sem_diff_mN_m", "ok")}}
    (folder / THINNED_FILE).write_text(json.dumps(rec, indent=1) + "\n", encoding="utf-8")
    return {"thinned": True, "why": "the σ check passed", **rec}


def _sort_rows(folder: Path) -> None:
    p = folder / PT_FILE
    lines = p.read_text(encoding="utf-8").splitlines()
    head = [x for x in lines if x.startswith("#")]
    rows = {}
    for x in lines:
        if x and not x.startswith("#"):
            rows[int(x.split()[0])] = x
    p.write_text("\n".join([*head, *(rows[k] for k in sorted(rows))]) + "\n", encoding="utf-8")


# ------------------------------------------------------------------------------------------- LAMMPS
def rerun_input(folder: str | Path, dump_name: str) -> str:
    """The LAMMPS input that evaluates the frames of ``dump_name`` with the slab's own model."""
    from . import liquid as L

    tm, cfg, _meta = L.load_folder(folder)
    lines = ["# QuantaBench (OPENMM-1): the virial pressure tensor of an OpenMM run's frames, in double precision",
             *L._variables(cfg), *L._styles(tm, cfg, "slab"), "read_data       slab_start.data",
             "include         ff.params", *L._kspace(tm, cfg),
             "neighbor        2.0 bin", "neigh_modify    delay 0 every 1 check yes",
             "compute         qb_pvir all pressure NULL virial",
             "thermo_style    custom step c_qb_pvir[1] c_qb_pvir[2] c_qb_pvir[3] pe",
             "thermo_modify   format float %.12g norm no",
             "thermo          1",
             f"rerun           {dump_name} dump x y z box yes"]
    return "\n".join(lines) + "\n"


def _write_dump(path: Path, frames, ids: np.ndarray) -> None:
    with open(path, "w", encoding="ascii") as fh:
        for step, x, box in frames:
            fh.write(f"ITEM: TIMESTEP\n{step}\nITEM: NUMBER OF ATOMS\n{len(ids)}\nITEM: BOX BOUNDS pp pp pp\n"
                     f"0 {box[0]:.8f}\n0 {box[1]:.8f}\n0 {box[2]:.8f}\nITEM: ATOMS id x y z\n")
            np.savetxt(fh, np.column_stack([ids, x]), fmt=["%d", "%.5f", "%.5f", "%.5f"])


def _thermo_rows(log: Path) -> list[list[float]]:
    rows, on = [], False
    for line in log.read_text(encoding="utf-8", errors="replace").splitlines():
        w = line.split()
        if w[:1] == ["Step"]:
            on = True
            continue
        if line.startswith("Loop time"):
            on = False
        if on and len(w) == 5 and w[0].isdigit():
            try:
                rows.append([float(v) for v in w])
            except ValueError:
                continue
    return rows


def _rerun_lammps(folder: Path, todo: list[int], *, threads: int | None, echo, lammps: str | None,
                  kspace_accuracy: float | None = None, on_frames: Callable[[int], None] | None = None) -> None:
    from ..chem import external
    from . import bench
    from . import openmm_engine as OE

    info = bench.find_lammps()[0] if lammps is None else None
    exe = lammps or (info.path if info else None)
    if not exe:
        raise RuntimeError("no LAMMPS found for the rerun (or use --rerun openmm)")
    n = max(1, int(threads or 2))
    args = ["-sf", "omp", "-pk", "omp", str(n)] if info is not None and info.has("OPENMP") else []
    model = OE.load_model(folder / "slab_start.data", folder / "ff.params")
    cfg = OE.read_setup(folder).get("config") or {}
    T = float(cfg.get("temperature", 298.15))
    kacc = (float(kspace_accuracy) if kspace_accuracy else
            min(float(cfg.get("kspace_accuracy") or RERUN_KSPACE_ACCURACY), RERUN_KSPACE_ACCURACY))
    args += ["-var", "kacc", f"{kacc:g}"]
    _header(folder, f"LAMMPS rerun, Coulomb k-space accuracy {kacc:g}")
    want = set(todo)
    frames = [f for f in dcd.read_frames(folder / FRAMES) if f[0] in want]
    work = folder / "rerun.tmp"
    work.mkdir(exist_ok=True)
    (work / "in.rerun").write_text(rerun_input(folder, "frames.lammpstrj"), encoding="utf-8")
    for name in ("slab_start.data", "ff.params"):
        (work / name).write_bytes((folder / name).read_bytes())
    boxes = {s: b for s, _x, b in frames}
    try:
        for k in range(0, len(frames), CHUNK):
            part = frames[k:k + CHUNK]
            _write_dump(work / "frames.lammpstrj", part, model.ids)
            res = external.run_program([exe, "-nocite", "-log", "log.rerun", "-screen", "none", *args, "-in",
                                        "in.rerun"], work, threads=n, log_name="screen.rerun.txt", check=False,
                                       timeout=24 * 3600.0)
            rows = _thermo_rows(work / "log.rerun")
            text = (work / "log.rerun").read_text(encoding="utf-8", errors="replace")
            # the rows decide, not the exit code alone: an MPI build of LAMMPS can end with a signal after it has
            # finished and written everything (seen on macOS: exit -15 after "Total wall time")
            if len(rows) < len(part) or (res.returncode != 0 and "Total wall time" not in text):
                tail = text.splitlines()[-5:]
                raise RuntimeError(f"LAMMPS rerun failed (exit {res.returncode}): {' | '.join(tail)}")
            with open(folder / PT_FILE, "a", encoding="utf-8") as fh:
                for r in rows:
                    s = int(r[0])
                    if s not in want:
                        continue
                    pk = _kinetic_atm(model.n_atoms, T, boxes[s])
                    fh.write(f"{s} {r[1] + pk:.10g} {r[2] + pk:.10g} {r[3] + pk:.10g}\n")
            echo(f"  rerun: {min(k + CHUNK, len(frames))} / {len(frames)} frames (LAMMPS, {n} threads)")
            if on_frames is not None:
                on_frames(min(k + CHUNK, len(frames)))
    finally:
        for p in sorted(work.glob("*")):
            with contextlib.suppress(OSError):
                p.unlink()
        with contextlib.suppress(OSError):
            work.rmdir()


# ------------------------------------------------------------------------------------------- OpenMM
def _rerun_openmm_process(folder: Path, platform: str, *, threads: int | None, echo) -> None:
    from . import openmm_engine as OE

    py, why = OE.find_openmm_python()
    if py is None:
        raise RuntimeError(why)
    n = max(1, int(threads or 2))
    cmd = [py, "-m", "quantabench.md.openmm_sigma", "rerun-openmm", str(folder), "--platform", platform,
           "--threads", str(n)]
    echo(f"  rerun: OpenMM {platform} platform, {n} threads ({py})")
    out = subprocess.run(cmd, env=OE.openmm_env(py, n), capture_output=True, text=True,  # noqa: S603
                         timeout=7 * 86400)
    if out.returncode != 0:
        raise RuntimeError(f"OpenMM rerun failed: {(out.stderr or out.stdout).strip().splitlines()[-1:]}")


def rerun_openmm(folder: str | Path, platform: str = "CPU", threads: int = 2, strain: float = 1e-4,
                 echo: Callable[[str], None] = print) -> int:
    """In the OpenMM environment: the diagonal virial of each pending frame by central differences of the energy
    (with the cutoff shift), on ``platform``; appends to ``pressure_tensor.txt``. Returns the frames done."""
    import openmm as mm

    from . import openmm_engine as OE

    folder = Path(folder)
    model = OE.load_model(folder / "slab_start.data", folder / "ff.params")
    meta = OE.read_setup(folder)
    T = float((meta.get("config") or {}).get("temperature", 298.15))
    phys = OE.physics_from_setup(meta, "slab")
    system = OE.build_system(model, phys)
    OE.add_cutoff_shift(system, model, phys)
    ctx = OE.make_context(system, mm.VerletIntegrator(0.001), platform, threads=threads,
                          precision="double" if platform != "CPU" else None)
    have = set(done_steps(folder))
    _header(folder, f"OpenMM {platform} platform, central differences")
    n = 0
    from .. import job_progress as JP

    all_steps = dcd.frame_steps(folder / FRAMES)
    writer = JP.Writer(JP.path_for(folder, "rerun"), "rerun", name=folder.name, unit="frames", total=len(all_steps),
                       done=len(have), rate_unit="frames/min", stage=f"double-precision rerun (OpenMM {platform})")
    counter = JP.CountProgress(writer, len(all_steps), len(have))
    with writer, open(folder / PT_FILE, "a", encoding="utf-8") as fh:
        for step, x, box in dcd.read_frames(folder / FRAMES):
            if step in have:
                continue
            xn, bn = x / 10.0, box / 10.0
            p = []
            for axis in range(3):
                e = []
                for sgn in (1.0, -1.0):
                    s = np.ones(3)
                    s[axis] += sgn * strain
                    b = bn * s
                    ctx.setPeriodicBoxVectors(mm.Vec3(b[0], 0, 0), mm.Vec3(0, b[1], 0), mm.Vec3(0, 0, b[2]))
                    ctx.setPositions(xn * s)
                    e.append(ctx.getState(getEnergy=True).getPotentialEnergy()._value / OE.KCAL)
                dudeps = (e[0] - e[1]) / (2.0 * strain)               # kcal/mol
                p.append(-dudeps / float(np.prod(box)) * KCAL_MOL_A3_TO_ATM)
            pk = _kinetic_atm(model.n_atoms, T, box)
            fh.write(f"{step} {p[0] + pk:.10g} {p[1] + pk:.10g} {p[2] + pk:.10g}\n")
            n += 1
            counter.step(len(have) + n)
            if n % 200 == 0:
                fh.flush()
                echo(f"  rerun: {n} frames (OpenMM {platform})")
    return n


# ------------------------------------------------------------------------------------------- analysis helpers
def read_kb(folder: str | Path) -> np.ndarray | None:
    """Rows (step, σ_inst mN/m) of ``sigma_kb.txt``, merged by step, or None."""
    p = Path(folder) / "sigma_kb.txt"
    if not p.is_file():
        return None
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        a = np.loadtxt(p, comments="#", ndmin=2)
    if a.size == 0 or a.shape[1] < 2:
        return None
    from .surface_tension import merge_steps

    return merge_steps(a[:, :2])


def read_kb_precision(folder: str | Path, name: str = "sigma_kb.txt") -> dict | None:
    """Where the on-the-fly σ samples were evaluated (GPU-SCREEN-2): the ``# sigma_precision ...`` lines that
    ``md.openmm_run`` writes at the top of ``sigma_kb.txt`` and at each segment's start: {"precision": "double" (all
    segments), a run precision, or "mixed segments: ..."; "segments": [{"from_step", "precision", "where",
    "every"}]}. None for a file from before GPU-SCREEN-2 (its samples are at the run's precision: the header's)."""
    import re

    p = Path(folder) / name
    if not p.is_file():
        return None
    segs: list[dict] = []
    start = 0
    with open(p, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith("#"):
                continue
            m = re.match(r"# segment from step (\d+)", line)
            if m:
                start = int(m.group(1))
                continue
            m = re.match(r"# sigma_precision (\w+) \((.*)\); every (\d+) steps", line)
            if m:
                segs.append({"from_step": start, "precision": m.group(1), "where": m.group(2),
                             "every": int(m.group(3))})
    if not segs:
        return None
    kinds = sorted({x["precision"] for x in segs})
    return {"precision": kinds[0] if len(kinds) == 1 else "mixed segments: " + ", ".join(kinds), "segments": segs}


def read_ta_setting(folder: str | Path) -> dict | None:
    """How often the run sampled the test area on the fly, and why (TA-DEFAULT): the ``# ta_every ...`` lines that
    ``md.openmm_run.TestArea`` writes at the top of ``test_area.txt`` and at each resumed segment's start. {"every",
    "every_fs", "source": "default" or "set", "why"} of the slab's start, with "segments" (each line, with its
    "from_step") when there is more than one. None for a file from before TA-DEFAULT (or no file)."""
    import re

    p = Path(folder) / "test_area.txt"
    if not p.is_file():
        return None
    segs: list[dict] = []
    start = 0
    with open(p, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith("#"):
                continue
            m = re.match(r"# segment from step (\d+)", line)
            if m:
                start = int(m.group(1))
                continue
            m = re.match(r"# ta_every (\d+) steps \(([^ ]+) fs\); (\w+); (.*)$", line.rstrip("\n"))
            if m:
                segs.append({"from_step": start, "every": int(m.group(1)), "every_fs": float(m.group(2)),
                             "source": m.group(3), "why": m.group(4).strip()})
    if not segs:
        return None
    out = {k: segs[0][k] for k in ("every", "every_fs", "source", "why")}
    if len(segs) > 1:
        out["segments"] = segs
    return out


def compare_series(kb: np.ndarray, rerun_sigma: dict[int, float], skip_steps: int) -> dict | None:
    """The on-the-fly samples against the double-precision rerun at the steps both have (production only):
    {"n", "mean_diff_mN_m" (on-the-fly − rerun), "sem_diff_mN_m", "rms_diff_mN_m", "max_abs_diff_mN_m", "ok"}.
    ok: the mean difference is within 0.1 mN/m plus twice its standard error."""
    d = [(row[1] - rerun_sigma[int(row[0])]) for row in kb if int(row[0]) in rerun_sigma and row[0] >= skip_steps]
    if len(d) < 10:
        return None
    x = np.array(d)
    mean, sem = float(x.mean()), float(x.std(ddof=1) / math.sqrt(len(x)))
    return {"n": len(x), "mean_diff_mN_m": mean, "sem_diff_mN_m": sem, "rms_diff_mN_m": float(np.sqrt((x * x).mean())),
            "max_abs_diff_mN_m": float(np.abs(x).max()), "ok": abs(mean) <= 0.1 + 2.0 * sem}


def test_area_sigma(folder: str | Path, T: float, skip_steps: int, block: int, *, error: str = "blocks",
                    dt_fs: float = 1.0) -> dict | None:
    """σ from the on-the-fly test-area samples ``test_area.txt`` (Gloor et al. 2005): σ± = −kT ln⟨exp(−ΔU±/kT)⟩ /
    (±ε·2A), the mean of the two, with block errors over ``block`` samples (at least 4 blocks). The estimator is
    ``md.test_area.estimate``, the one the test area of the saved frames uses (``quantabench-cli md test-area``,
    SIGMA-TA), so the two are the same number on the same samples. SIGMA-ERR-1: also the error from blocks half as
    long and the blocking plateau of the samples' linearized σ (``md.test_area.linearized``); ``error`` picks the one
    that is ``sem_mN_m`` (``md.surface_tension.ERROR_BARS``). ``dt_fs``: the time step, for the plateau's block
    length in ps."""
    from . import surface_tension as ST
    from . import test_area as TA

    got = TA.read_on_the_fly(folder)
    if got is None:
        return None
    eps, a = got
    a = a[a[:, 0] >= skip_steps]
    if len(a) < 8:
        return None
    nb = min(max(4, len(a) // max(1, block)), len(a))
    est = TA.estimate(a, eps, T, 1.0, n_blocks=nb)
    out = {"mean_mN_m": est["mean_mN_m"], "sem_mN_m": est["sem_mN_m"], "n_blocks": est["n_blocks"],
           "n_samples": est["n_frames"], "strain": eps, "sigma_plus_mN_m": est["sigma_plus_mN_m"],
           "sigma_minus_mN_m": est["sigma_minus_mN_m"], "diff_mN_m": est["diff_mN_m"],
           "diff_sem_mN_m": est["diff_sem_mN_m"],
           "method": "test-area (Gloor et al. 2005), molecules moved as wholes, nonbonded energy (on the fly)"}
    every_ps = est["frame_every_ps"] * dt_fs              # estimate() was given a time step of 1 fs
    out["block_ns"] = est["n_frames"] / max(1, est["n_blocks"]) * every_ps / 1e3
    half = TA.estimate(a, eps, T, 1.0, n_blocks=min(2 * nb, len(a)))
    plat = ST.blocking_plateau(ST.blocking_curve(TA.linearized(a, eps, T)), len(a))
    out.update(sem_blocks_mN_m=est["sem_mN_m"], sem_half_blocks_mN_m=half["sem_mN_m"], n_half_blocks=half["n_blocks"],
               half_block_ns=est["n_frames"] / max(1, half["n_blocks"]) * every_ps / 1e3,
               sem_plateau_mN_m=plat["sem"] if plat else math.nan,
               blocking_plateau=({"block_ps": plat["block_samples"] * every_ps, "n_blocks": plat["n_blocks"],
                                  "sem_mN_m": plat["sem"], "sem_err": plat["sem_err"], "rule": ST.PLATEAU_RULE,
                                  "series": "the samples' σ linearized (delta method)"} if plat else None))
    ST.use_error_bar(out, error)
    setting = read_ta_setting(folder)              # TA-DEFAULT: how often, and whether it was the default
    if setting:
        out["setting"] = setting
    return out


def thinning_table(steps: np.ndarray, sigma: np.ndarray, dt_fs: float, factors: Sequence[int] = (1, 2, 5, 10, 20,
                                                                                                  50, 100)
                   ) -> list[dict]:
    """Block errors (10 blocks) of a σ series thinned by each factor: how often frames must be saved."""
    every = float(np.median(np.diff(steps))) * dt_fs if len(steps) > 1 else dt_fs
    out = []
    for f in factors:
        x = sigma[::f]
        if len(x) < 20:
            break
        m = len(x) // 10
        b = x[:m * 10].reshape(10, m).mean(axis=1)
        out.append({"every_fs": every * f, "n": int(len(x)), "block_sem_mN_m": float(b.std(ddof=1) / math.sqrt(10))})
    return out


def _main(argv: Sequence[str] | None = None) -> int:
    import argparse

    ap = argparse.ArgumentParser(prog="python -m quantabench.md.openmm_sigma")
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("rerun-openmm")
    r.add_argument("folder")
    r.add_argument("--platform", default="CPU")
    r.add_argument("--threads", type=int, default=2)
    args = ap.parse_args(argv)
    os.environ.setdefault("OPENMM_CPU_THREADS", str(args.threads))
    rerun_openmm(args.folder, args.platform, args.threads)
    return 0


if __name__ == "__main__":
    sys.exit(_main())
