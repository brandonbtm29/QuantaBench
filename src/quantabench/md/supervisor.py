"""The MD run supervisor (SIM-1): runs a run folder's protocol as segments, one LAMMPS process at a time.

    quantabench-cli md run DIR [--variant auto|cpu|gpu] [--threads N] [--detach]
    quantabench-cli md status DIR [--json]
    quantabench-cli md pause DIR [--now]
    quantabench-cli md resume DIR [--variant ...] [--threads N] [--detach]

``Supervisor(folder).run()`` takes the folder's ``run.json`` (``md.sim``), and for each part not yet done (the liquid
slab's bulk, then its slab; the steered pull's one part) starts one engine process, a *segment*, through
``chem.external.run_program``: at the run priority, within a thread budget, killed with its whole process tree if
the supervisor stops. While it runs, the supervisor reads the segment's log (``md.telemetry``) and writes
``progress.json`` every few seconds: the part and stage, the step, ns done of ns in all, ns/day over the last
minutes, the ETA, alerts. When the process ends it records the segment (machine, LAMMPS build, variant, threads,
first and last step, ns/day, exit) in ``run.json``, and goes on with the next part, or stops:

* **paused** (``md pause``: a file named STOP; the inputs' ``fix halt`` ends the run at the next multiple of
  ``pause_every`` steps and writes ``<part>.pause.restart`` and ``<part>.pause.data``);
* **stopped** (``md pause --now``: after ``GRACE_S`` with STOP in place LAMMPS is stopped; or the supervisor was told
  to stop): the next segment starts from the newest periodic restart file;
* **failed** (an ERROR, ``QB_ERROR``, a non-zero exit, or an input that ended without its done tag);
* **done**, after the last part.

Pre-flight checks (SIM-3, ``md.preflight``): before the first segment of a run the supervisor checks the folder (with
the engine it found) and refuses to start on an error (``md run --ignore-preflight`` starts anyway); the findings go
into ``run.json``. When a part ends it checks the part's outputs (the bulk density's drift and equilibration), and a
LAMMPS slab's k-space meshes once LAMMPS has printed them; these go into ``progress.json``'s alerts and ``run.json``
and never stop the run, except an error in the checks after the bulk, which stops it before the slab
(Brandon, 2026-12-02: ``md resume`` continues; ``--ignore-preflight`` skips the stop).

The blow-up guard's checks that need the run's history are the supervisor's (``md.guard``, GUARD-2 / OPENMM-2): a
LAMMPS liquid slab's thermo rows are checked as they are read (``ThermoGuard``: a potential energy that jumps by more
than the folder's ``guard_pe_kt`` kT per atom from one row to the next, or a value that is not finite), and LAMMPS is
stopped and the segment failed with ``QB_ERROR``; after a liquid slab's bulk part (both engines) the NPT's last tenth
must lie on its own density plateau, or the segment fails and ``bulk_final.data`` is renamed
``bulk_final.rejected.data``, so no slab starts from it. A run that blew up is not offered ``md resume``: the message
says to start it over (``md.guard.START_OVER``).

``md resume`` (``Supervisor(..., resume=True)``) removes STOP and continues: from the newest checkpoint that this
machine and build may use (``choose_checkpoint``: a binary restart file written by this LAMMPS here, else the pause
data file, which any machine can read), after cutting the part's outputs at that step (``md.sim.cut_outputs``), with
an input written for the segment (``md.liquid.resume_input``). A part that resumes by "rerun" starts again.

The supervisor holds ``supervisor.lock`` in the folder while it runs, so two cannot run one folder. It never runs in
the GUI process: the GUI starts it as a process of its own (``start_detached``), so closing the window leaves the run
going, and it follows ``progress.json`` and ``run.json`` (``read_status``).
"""

from __future__ import annotations

import contextlib
import json
import os
import signal
import subprocess
import sys
import threading
import time
from collections.abc import Callable
from pathlib import Path

from .. import job_progress as JP
from . import guard as G
from . import sim
from . import telemetry as T

#: the templates whose folder is a liquid (``liquid_setup.json``): the slab (md.liquid) and the bulk (md.bulk)
LIQUIDS = ("liquid-slab", "bulk-liquid", "liquid-transport", "water-slab", "solvation", "water-surface")
GRACE_S = 30.0                  # "Stop now": the STOP file's chance to end the run cleanly before LAMMPS is stopped
PROGRESS_EVERY_S = 2.0
STALE_S = 300.0                 # a heartbeat this old from another machine: that supervisor is gone
ENGINE_TIMEOUT_S = 365 * 86400.0   # no engine time limit for MD (the settings' per-program limit is for builds)
ACCELERATORS = ("auto", "cpu", "gpu", "kokkos")
DETACHED_ENV = "QUANTABENCH_MD_DETACHED"     # set for a supervisor started by start_detached (its stdout is the log)
STARTED_BY_ENV = "QUANTABENCH_MD_STARTED_BY"  # "window", "queue" or "campaign": who starts, stops and resumes the run (``run_by``)


def _log_line(folder: Path, text: str, echo: Callable[[str], None] | None) -> None:
    line = f"{time.strftime('%Y-%m-%d %H:%M:%S')} {text}"
    with contextlib.suppress(OSError), open(folder / sim.SUPERVISOR_LOG, "a", encoding="utf-8") as fh:
        fh.write(line + "\n")
    if echo is not None:
        echo(text)


def machine_name() -> str:
    try:
        from ..dist import profile

        return profile.machine_name()
    except Exception:  # noqa: BLE001 - a name is only a label
        import socket

        return socket.gethostname().split(".")[0].lower()


# ------------------------------------------------------------------------------------------- the run record
def load_run(folder: str | Path, *, save: bool = True) -> sim.Run:
    """The folder's ``run.json``; for an MD folder written before SIM-1, one built from its setup JSON (``legacy``:
    its inputs have no STOP lines) and saved."""
    folder = Path(folder)
    if (folder / sim.RUN_FILE).is_file():
        return sim.Run.load(folder)
    if (folder / "liquid_setup.json").is_file() and (folder / "in.slab").is_file():
        from . import liquid as L

        tm, cfg, meta = L.load_folder(folder)
        run = L.run_record(tm, cfg, meta, legacy=True)
    elif (folder / "smd_setup.json").is_file() and (folder / "in.smd").is_file():
        from . import lammps as M

        meta = json.loads((folder / "smd_setup.json").read_text(encoding="utf-8"))
        from dataclasses import fields

        known = {f.name for f in fields(M.SMDConfig)}
        cfg = M.SMDConfig(**{k: v for k, v in (meta.get("config") or {}).items() if k in known})
        run = M.smd_run_record(cfg, int(meta.get("smd_steps") or cfg.smd_steps), int(meta.get("n_atoms") or 0),
                               int(meta.get("n_surface") or 0), meta.get("molecules") or [],
                               float(meta.get("net_charge") or 0.0), meta.get("box") or [], "steered pull", [])
        run.legacy = True
        run.notes.append("in.smd written before SIM-1: no STOP lines, so 'md pause' stops it at once")
    else:
        raise sim.RunError(f"{folder}: not an MD run folder (no run.json, liquid_setup.json or smd_setup.json)")
    if save:
        run.save(folder)
    return run


# ------------------------------------------------------------------------------------------- the lock
def _pid_alive(pid: int | None, create_time: float | None = None) -> bool:
    if not pid:
        return False
    try:
        import psutil

        p = psutil.Process(int(pid))
        if create_time and abs(p.create_time() - float(create_time)) > 2.0:
            return False                      # the pid was reused
        return p.status() != psutil.STATUS_ZOMBIE
    except Exception:  # noqa: BLE001 - gone, or not ours to see
        return False


def lock_holder(folder: str | Path) -> dict | None:
    """The live supervisor of ``folder`` ({"pid", "machine", "started", ...}), or None. A lock from another machine
    counts while its heartbeat in ``progress.json`` is fresher than ``STALE_S``."""
    folder = Path(folder)
    info = sim.read_json(folder / sim.LOCK_FILE)
    if not info:
        return None
    if info.get("machine") == machine_name():
        return info if _pid_alive(info.get("pid"), info.get("create_time")) else None
    prog = sim.read_json(folder / sim.PROGRESS_FILE) or {}
    beat = float(prog.get("heartbeat") or 0.0)
    return info if time.time() - beat < STALE_S else None


def started_by(folder: str | Path) -> str:
    """The "by" in the lock of the run that goes on in ``folder``, whichever computer runs it: see ``run_by``. "" when nobody does."""
    holder = lock_holder(folder)
    return "" if holder is None else str(holder.get("by") or "?")


def run_by(folder: str | Path) -> str:
    """Who has started the run that goes on in ``folder`` on this computer: "window", "queue", "campaign" or "hand" (typed in a terminal);
    "?" for a program that was started before an update, which does not say; "elsewhere" when another computer runs it; "" when nobody does.
    The pause of a computer stops only a run of the one that asks, who also resumes it."""
    holder = lock_holder(folder)
    if holder is None:
        return ""
    return "elsewhere" if holder.get("machine", machine_name()) != machine_name() else str(holder.get("by") or "?")


@contextlib.contextmanager
def held_lock(folder: Path, force: bool = False):
    path = folder / sim.LOCK_FILE
    # a window, queue or agent that runs since before an update sets DETACHED_ENV alone, and starts the new code: it does not say who it is
    by = os.environ.get(STARTED_BY_ENV) or ("?" if os.environ.get(DETACHED_ENV) else "hand")
    me = {"pid": os.getpid(), "machine": machine_name(), "started": sim.now_iso(), "by": by}
    with contextlib.suppress(Exception):
        import psutil

        me["create_time"] = psutil.Process().create_time()
    for _attempt in range(2):
        try:
            fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        except FileExistsError:
            holder = lock_holder(folder)
            if holder is not None and not force:
                where = "here" if holder.get("machine") == me["machine"] else f"on {holder.get('machine')}"
                raise sim.RunError(f"{folder}: a supervisor already runs it {where} (pid {holder.get('pid')}, since "
                                   f"{holder.get('started')})") from None
            with contextlib.suppress(OSError):
                path.unlink()             # stale: its supervisor is gone
            continue
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            json.dump(me, fh)
        break
    else:
        raise sim.RunError(f"{folder}: could not take {sim.LOCK_FILE}")
    try:
        yield me
    finally:
        with contextlib.suppress(OSError):
            info = sim.read_json(path) or {}
            if info.get("pid") == me["pid"] and info.get("machine") == me["machine"]:
                path.unlink()


# ------------------------------------------------------------------------------------------- STOP
def read_stop(folder: str | Path) -> str | None:
    """None (no STOP file), "pause" or "now"."""
    p = Path(folder) / sim.STOP_FILE
    try:
        text = p.read_text(encoding="utf-8", errors="replace")
    except FileNotFoundError:
        return None
    except OSError:
        return "pause"
    return "now" if text.strip().lower().startswith("now") else "pause"


def request_pause(folder: str | Path, now: bool = False) -> str:
    """``md pause``: create STOP. Refused when no supervisor runs the folder (a STOP left behind would end the next
    run at its first check); then the run is already stopped."""
    folder = Path(folder)
    if lock_holder(folder) is None:
        st = read_status(folder)
        raise sim.RunError(f"{folder}: not running ({st.get('state')}); nothing to pause")
    (folder / sim.STOP_FILE).write_text(("now" if now else "pause") + f" {sim.now_iso()}\n", encoding="utf-8")
    return (f"Stopping now: the run gets {GRACE_S:.0f} s to end at a pause point, then LAMMPS is stopped"
            if now else "Pausing at the next pause point (a checkpoint is written there)")


def clear_stop(folder: str | Path) -> bool:
    p = Path(folder) / sim.STOP_FILE
    if p.exists():
        with contextlib.suppress(OSError):
            p.unlink()
            return True
    return False


# ------------------------------------------------------------------------------------------- the engine
def find_engine(path: str | None = None):
    """(LammpsInfo, why not): the LAMMPS this machine runs (``md.bench.find_lammps``), or the one at ``path``."""
    from . import bench

    if path:
        from .. import proctree

        probe = proctree.run_probe([path, "-h"], timeout=120)
        h = bench.parse_lmp_help(probe.text or "")
        if not h["version"] and not h["packages"]:
            return None, f"{path} -h did not print a LAMMPS version"
        return bench.LammpsInfo(path, "given", h["version"], h["packages"], h["accelerators"], h["gpu_present"]), ""
    return bench.find_lammps()


def build_record(info) -> dict:
    gpu = (info.accelerators or {}).get("GPU", {})
    return {"version": info.version, "path": info.path, "source": info.source, "packages": list(info.packages),
            "gpu_api": gpu.get("api", ""), "gpu_precision": gpu.get("precision", "")}


def choose_accelerator(run: sim.Run, info, requested: str | None) -> tuple[str, str]:
    """(accelerator, why) for the next segment: "cpu", "gpu", "kokkos", or "none" (the input sets its own: a steered
    pull written with ``gpu``). ``requested``: None/"auto", an accelerator, or a variant name ("gpu-cutoff16")."""
    from . import bench
    from . import long_range as LR

    req = (requested or "").strip().lower() or "auto"
    if run.template == "smd":
        if run.variant == "gpu":
            return "none", "in.smd sets the GPU package itself"
        return "cpu", "the rigid pull runs on the CPU"
    disp = run.protocol.dispersion or "ewald"
    if "-" in req:
        v = bench.parse_variant(req)
        if v.dispersion != bench.parse_variant(f"cpu-{disp}").dispersion:
            raise sim.RunError(f"variant {requested!r}: this folder's dispersion is {disp} (its inputs set it)")
        req = v.accelerator
    if req not in ACCELERATORS:
        raise sim.RunError(f"variant {requested!r}: {', '.join(ACCELERATORS)} (or a name like gpu-{disp})")
    if req == "auto":
        req = run.variant or "auto"
    if req == "auto":
        ok, why = bench.can_run(info, bench.Variant("gpu", bench.parse_variant(f"cpu-{disp}").dispersion))
        if ok and LR._gpu_check_failed():
            ok, why = False, "this machine's GPU variants failed the CPU/GPU pressure check (machines --bench md)"
        if ok:
            return "gpu", f"LAMMPS here has the GPU package and a GPU, and {disp} has GPU styles"
        return "cpu", f"CPU: {why}" if why else "CPU"
    ok, why = bench.can_run(info, bench.Variant(req, bench.parse_variant(f"cpu-{disp}").dispersion))
    if not ok:
        raise sim.RunError(f"{req}: {why}")
    return req, "as asked"


# ------------------------------------------------------------------------------------------- OpenMM (OPENMM-1)
class OpenMMInfo:
    """The OpenMM environment a run uses: its Python, where it was found, and what ``describe_platforms`` saw."""

    def __init__(self, path: str, source: str, desc: dict):
        self.path, self.source, self.desc = path, source, desc
        self.version = str(desc.get("version", ""))

    def precisions(self, platform: str) -> list[str]:
        for p in self.desc.get("platforms", []):
            if p["name"].lower() == platform.lower():
                return list(p.get("precisions") or [])
        return []


def find_openmm() -> tuple[OpenMMInfo | None, str]:
    """(OpenMMInfo, why not): the OpenMM Python (``md.openmm_engine.find_openmm_python``) and its platforms."""
    from . import openmm_engine as OE

    py, how = OE.find_openmm_python()
    if py is None:
        return None, how
    desc = OE.probe_platforms(py)
    if desc.get("error"):
        return None, desc["error"]
    return OpenMMInfo(py, how, desc), ""


OPENMM_PLATFORMS = ("CUDA", "HIP", "OpenCL", "CPU", "Reference")


def choose_openmm_platform(folder: Path, info: OpenMMInfo, requested: str | None) -> tuple[str, str]:
    """("Platform:precision", why) for an OpenMM segment. ``requested`` (``--variant``): auto, gpu, cpu, or a platform
    name with an optional precision ("opencl", "opencl-mixed", "cuda-single"); auto takes the folder's
    ``openmm_platform``/``openmm_precision`` settings, else the fastest GPU platform at mixed precision where it has
    it (single on Apple GPUs), else the CPU."""
    from . import openmm_engine as OE

    cfg = (sim.read_json(Path(folder) / "liquid_setup.json") or {}).get("config") or {}
    req = (requested or "").strip().lower() or "auto"
    plat, prec = "", ""
    if req == "auto":
        plat = str(cfg.get("openmm_platform") or "auto")
        prec = str(cfg.get("openmm_precision") or "auto")
        plat = "" if plat.lower() == "auto" else plat
        prec = "" if prec.lower() == "auto" else prec
    elif req == "gpu":
        plat = next((p for p in ("CUDA", "HIP", "OpenCL") if info.precisions(p)), "")
        if not plat:
            raise sim.RunError("gpu: OpenMM sees no usable GPU platform here (quantabench-cli doctor)")
    else:
        name, _, prec = req.partition("-")
        plat = next((p for p in OPENMM_PLATFORMS if p.lower() == name), "")
        if not plat:
            raise sim.RunError(f"variant {requested!r}: auto, gpu, cpu, or an OpenMM platform "
                               f"({', '.join(p.lower() for p in OPENMM_PLATFORMS)}) with an optional -single, "
                               "-mixed or -double")
    if not plat:
        plat, best_prec = OE.best_platform(info.desc)
        why = "the fastest platform OpenMM has here"
        if plat in ("CPU", "Reference"):
            why += ("; no GPU platform, so OpenMM runs on the CPU, much slower than LAMMPS there (md run --engine "
                    "lammps before the run starts)")
    else:
        best_prec = ""
        why = "as asked"
    usable = info.precisions(plat)
    if not usable:
        raise sim.RunError(f"{plat}: OpenMM cannot use it here (quantabench-cli doctor lists its platforms)")
    if plat in ("CPU", "Reference"):
        return f"{plat}:{usable[0]}", why
    prec = prec or best_prec or ("mixed" if "mixed" in usable else usable[0])
    if prec not in usable:
        raise sim.RunError(f"{plat} has no {prec} precision here ({', '.join(usable)}"
                           + ("; Apple GPUs have no FP64" if prec in ("mixed", "double") else "") + ")")
    return f"{plat}:{prec}", why


def choose_sigma_precision(folder: Path, info: OpenMMInfo, accel: str) -> str:
    """Where the slab's σ samples are evaluated (GPU-SCREEN-2; ``md.openmm_engine.sigma_precision``): "double" (a
    second double-precision context, where this GPU platform has verified FP64) or "run" (the run's own context and
    precision), from the folder's ``sigma_precision`` (default auto)."""
    from . import openmm_engine as OE

    cfg = (sim.read_json(Path(folder) / "liquid_setup.json") or {}).get("config") or {}
    plat, _, prec = accel.partition(":")
    try:
        return OE.sigma_precision(cfg.get("sigma_precision") or "auto", plat, prec, OE.has_fp64(info.desc, plat))
    except ValueError as exc:
        raise sim.RunError(str(exc)) from None


def choose_ta_every(folder: Path, accel: str, sigma: str | None, fresh: bool = True) -> dict:
    """How often the slab segment about to start samples the test area on the fly (TA-DEFAULT;
    ``md.openmm_engine.resolve_ta_every``): the folder's ``ta_every`` as set (0 = off), or the default for this
    platform and where its σ samples go (``choose_sigma_precision``: every 200 fs in the double-precision context of a
    GPU with FP64, else off). ``fresh``: the slab starts from its beginning; a resumed segment's default does not start
    the samples mid-run. ``md.openmm_run`` makes the same decision from the same inputs (``Runner.ta_setting``)."""
    from . import openmm_engine as OE

    folder = Path(folder)
    cfg = (sim.read_json(folder / "liquid_setup.json") or {}).get("config") or {}
    started = None if fresh else (folder / "test_area.txt").is_file()
    try:
        plat, _, prec = accel.partition(":")
        return OE.resolve_ta_every(cfg.get("ta_every"), plat, sigma or "run",
                                   float(cfg.get("timestep") or 1.0), started=started, precision=prec)
    except (TypeError, ValueError) as exc:
        raise sim.RunError(f"{folder}: {exc}") from None


def ta_build_record(ta: dict) -> dict:
    """The test-area fields of a slab segment's ``build`` in run.json (TA-DEFAULT): ``ta_every`` (steps, 0 = off),
    ``ta_every_fs``, ``ta_source`` ("default" or "set") and ``ta_why``."""
    return {"ta_every": int(ta["every"]), "ta_every_fs": float(ta["every_fs"]), "ta_source": ta["source"],
            "ta_why": ta["why"]}


def openmm_build_record(info: OpenMMInfo, accel: str, sigma: str | None = None, folder: Path | None = None) -> dict:
    """The segment's ``build``: OpenMM's version, platform, precision and device, and (``sigma``) where its σ samples
    are evaluated and how often: {"sigma_precision": "double" or the run's precision, "sigma_every": steps}."""
    plat, _, prec = accel.partition(":")
    devices = next((p.get("devices") for p in info.desc.get("platforms", []) if p["name"] == plat), []) or []
    rec = {"engine": "openmm", "version": info.version, "path": info.path, "source": info.source,
           "platform": plat, "precision": prec, "device": ", ".join(devices)}
    if sigma:
        cfg = ((sim.read_json(Path(folder) / "liquid_setup.json") or {}).get("config") or {}) if folder else {}
        ke = int(cfg.get("kb_every") or 0)
        rec["sigma_precision"] = "double" if sigma == "double" else (prec or "run")
        rec["sigma_context"] = "separate (double)" if sigma == "double" else "the run's"
        if ke:
            rec["sigma_every"] = int(cfg.get("kb_every_double") or ke) if sigma == "double" else ke
        if int(cfg.get("mts_every") or 1) > 1:          # MTS-1: the slab's NVT only
            rec["mts_every"] = int(cfg["mts_every"])
            rec["mts_split"] = str(cfg.get("mts_split") or "nonbonded")
        if cfg.get("mts_source"):                       # MTS-2: who chose it (also when it is off), and why
            rec["mts_source"], rec["mts_why"] = str(cfg["mts_source"]), str(cfg.get("mts_why") or "")
    return rec


def openmm_command(info: OpenMMInfo, part: str, log_name: str, accel: str, threads: int, checkpoint: str | None,
                   sigma: str | None = None) -> tuple[list[str], int, dict]:
    """(command, CPU threads, environment) of an OpenMM segment (``md.openmm_run``). On macOS it runs under
    ``caffeinate -i -s``, so the Mac does not sleep while it runs (on battery the lid still sends it to sleep)."""
    from ..chem import external
    from . import openmm_engine as OE

    plat, _, prec = accel.partition(":")
    n = max(1, int(threads))
    cmd = [info.path, "-m", "quantabench.md.openmm_run", ".", "--part", part, "--log", log_name,
           "--platform", plat, "--precision", prec or "auto", "--threads", str(n)]
    if checkpoint:
        cmd += ["--checkpoint", checkpoint]
    if sigma:
        cmd += ["--sigma-precision", sigma]
    if sys.platform == "darwin" and Path("/usr/bin/caffeinate").is_file():
        cmd = ["/usr/bin/caffeinate", "-i", "-s", *cmd]
    extra = {k: v for k, v in OE.openmm_env(info.path, n).items() if k in ("PYTHONPATH", "PYTHONSAFEPATH", "OPENMM_CPU_THREADS",
                                                                         "PYTHONUNBUFFERED")}
    return cmd, n, external.program_env(n, extra)


def choose_openmm_checkpoint(folder: str | Path, run: sim.Run, part: sim.Part, unrecorded: bool = False
                             ) -> sim.Checkpoint:
    """Where the next OpenMM segment of ``part`` starts: the furthest of its state XML files (the pause one, the
    periodic ones) within the part. They are portable (any machine, platform or OpenMM build reads them).
    ``unrecorded``: the part has results but no segment in run.json (``unrecorded_results``); then only a checkpoint
    that fits the outputs counts (``fits_outputs``)."""
    from . import openmm_run as OR

    folder = Path(folder)
    if not run.part_segments(part.name) and not unrecorded:
        return sim.Checkpoint("start")
    cands: list[tuple[int, int, sim.Checkpoint]] = []
    for pref, name in ((1, OR.pause_file(part.name)), *((0, n) for n in OR.state_files(part.name))):
        s = OR.xml_step(folder / name)
        if s is not None and part.first_step <= s <= part.last_step and (not unrecorded or fits_outputs(folder, part, s)):
            cands.append((s, pref, sim.Checkpoint("xml", name, s)))
    if not cands:
        return sim.Checkpoint("start")
    return max(cands, key=lambda c: (c[0], c[1]))[2]


# ------------------------------------------------------------------------------------------- results without a record
def unrecorded_results(folder: str | Path, run: sim.Run, part: sim.Part) -> dict:
    """What ``part`` has in the folder although run.json records no segment of it: {"outputs": {file: (rows, last
    step)}, "checkpoints": {file: step}}, both empty for a folder that has not run. This happens when the engine was
    started by hand instead of through ``md run``, or when run.json was replaced. A file that holds nothing beyond
    the part's first step does not count: starting again loses nothing of it."""
    from . import openmm_run as OR

    folder = Path(folder)
    out: dict = {"outputs": {}, "checkpoints": {}}
    if run.part_segments(part.name):
        return out
    for o in part.outputs:
        rows, last, _every = sim.output_reach(folder / o.name, o.kind)
        if last is not None and last > part.first_step:
            out["outputs"][o.name] = (rows, last)
    if run.engine == "openmm":
        found = {n: OR.xml_step(folder / n) for n in (OR.pause_file(part.name), *OR.state_files(part.name))}
    else:
        found = {n: sim.restart_step(folder / n) for n in (part.pause_restart, *part.restart_files)}
        found[part.pause_data] = sim.data_step(folder / part.pause_data)
    out["checkpoints"] = {n: s for n, s in found.items() if s is not None and part.first_step < s <= part.last_step}
    return out


def fits_outputs(folder: str | Path, part: sim.Part, step: int) -> bool:
    """Whether a checkpoint at ``step`` can belong to the outputs in the folder: every output that has rows must
    reach the checkpoint, give or take one of its own intervals. An output that stops well before the checkpoint
    comes from another run, and continuing would leave a gap in it."""
    for o in part.outputs:
        rows, last, every = sim.output_reach(Path(folder) / o.name, o.kind)
        if rows and last is not None and last < step - max(int(o.every or 0), every):
            return False
    return True


def describe_unrecorded(found: dict) -> str:
    said = [f"{name} with {rows:,} rows up to step {last:,}" for name, (rows, last) in found["outputs"].items()]
    said += [f"the checkpoint {name} at step {step:,}" for name, step in found["checkpoints"].items()]
    return ", ".join(said)


def engine_command(info, input_name: str, accelerator: str, threads: int, log_name: str | None
                   ) -> tuple[list[str], int, str]:
    """(command, CPU threads, short label). ``log_name`` None: the input opens its own log."""
    from . import bench

    if accelerator == "none":
        args, n, label = [], 1, "input"
    else:
        args, n, label = bench.accelerator_args(info, accelerator, threads)
    cmd = [info.path, "-nocite", "-log", log_name or "none", *args, "-in", input_name]
    return cmd, n, label


def _input_has_log(path: Path) -> bool:
    with contextlib.suppress(OSError):
        for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
            if line.strip().startswith("log ") or line.strip() == "log":
                return True
    return False


# ------------------------------------------------------------------------------------------- checkpoints
def choose_checkpoint(folder: str | Path, run: sim.Run, part: sim.Part, machine: str, build: dict,
                      unrecorded: bool = False) -> sim.Checkpoint:
    """Where the next segment of ``part`` starts: the furthest checkpoint this machine and build may read. Binary
    restart files (the pause restart, the periodic ones) only when the last segment of the part that ran ran here
    with this LAMMPS; the pause data file always (portable). A "rerun" part, or a part with no checkpoint, starts
    from its beginning. ``unrecorded``: the part has results but no segment in run.json (``unrecorded_results``);
    then only a checkpoint that fits the outputs counts, and a binary restart is tried, since nothing says which
    LAMMPS wrote it. If this LAMMPS cannot read it, the segment fails after the outputs were cut to the checkpoint's
    step, and they keep every row up to there."""
    folder = Path(folder)
    segs = run.part_segments(part.name)
    if part.resume == "rerun" or (not segs and not unrecorded):
        return sim.Checkpoint("start")
    ran = [s for s in segs if s.last_step is not None or s.status != "running"]
    binary_ok = (bool(ran) and ran[-1].same_build(machine, build)) or (unrecorded and not segs)
    fits = (lambda s: fits_outputs(folder, part, s)) if unrecorded and not segs else (lambda s: True)
    cands: list[tuple[int, int, sim.Checkpoint]] = []       # (step, preference, checkpoint)
    if binary_ok:
        for name in [part.pause_restart, *part.restart_files]:
            s = sim.restart_step(folder / name)
            if s is not None and part.first_step <= s <= part.last_step and fits(s):
                cands.append((s, 2, sim.Checkpoint("restart", name, s)))
    s = sim.data_step(folder / part.pause_data)
    if s is not None and part.first_step <= s <= part.last_step and fits(s):
        cands.append((s, 1, sim.Checkpoint("data", part.pause_data, s)))
    if not cands:
        return sim.Checkpoint("start")
    return max(cands, key=lambda c: (c[0], c[1]))[2]


# ------------------------------------------------------------------------------------------- status
def md_stages(run: sim.Run, current_part: str | None = None, step: int | None = None,
              settle_ns: float = 0.0) -> list[dict]:
    """The run's parts as progress stages (``job_progress``): ns done of ns, and state ("done", "running", "to do").
    A liquid slab's slab part is shown as its settle time and its production (``settle_ns``: the first ns of the slab,
    which the analysis skips)."""
    out: list[dict] = []
    for p in run.protocol.parts:
        if run.part_done(p.name):
            ns, state = p.ns, "done"
        elif p.name == current_part:
            ns, state = p.ns_at(step), "running"
        else:
            ns = p.ns_at(run._resume_step(p))
            state = "paused" if ns > 0 else "to do"
        if settle_ns > 0 and p.name == "slab" and p.ns > settle_ns:
            settle = min(ns, settle_ns)
            prod = max(0.0, ns - settle_ns)
            s_state = "done" if settle >= settle_ns - 1e-9 else state
            p_state = state if (ns > settle_ns or state == "done") else "to do"
            out.append({"name": "slab: settle", "done": round(settle, 6), "total": round(settle_ns, 6), "unit": "ns",
                        "state": s_state})
            out.append({"name": "slab: production", "done": round(prod, 6), "total": round(p.ns - settle_ns, 6),
                        "unit": "ns", "state": p_state})
        else:
            out.append({"name": p.name, "done": round(ns, 6), "total": round(p.ns, 6), "unit": "ns", "state": state})
    return out


def read_status(folder: str | Path) -> dict:
    """What ``md status`` and the GUI show: ``run.json``'s state and segments, ``progress.json``'s latest numbers,
    and whether a supervisor is alive. A run whose state says running with no live supervisor is reported as
    "stopped" (``"stale": True``)."""
    folder = Path(folder)
    out: dict = {"folder": str(folder)}
    try:
        run = load_run(folder, save=False)
    except sim.RunError as exc:
        return {**out, "state": "unknown", "error": str(exc)}
    prog = sim.read_json(folder / sim.PROGRESS_FILE) or {}
    holder = lock_holder(folder)
    state = run.state
    alive = holder is not None
    if state in ("running", "pausing") and not alive:
        state, out["stale"] = "stopped", True
    elif alive and prog.get("state") in ("running", "pausing"):
        state = prog["state"]
    out.update(state=state, alive=alive, name=run.name, template=run.template, legacy=run.legacy,
               ns_total=run.ns_total, segments=[s.__dict__ for s in run.segments],
               parts=[{"name": p.name, "done": run.part_done(p.name), "ns": p.ns} for p in run.protocol.parts])
    if holder:
        out["supervisor"] = holder
    with contextlib.suppress(Exception):            # results of a run that run.json does not record (unrecorded_results)
        part = run.next_part()
        if part is not None and not alive and part.resume != "rerun":
            found = unrecorded_results(folder, run, part)
            if found["outputs"] or found["checkpoints"]:
                out["unrecorded"] = {"part": part.name, "text": describe_unrecorded(found)}
    with contextlib.suppress(Exception):            # SIM-3: what the pre-flight checks found (run.json)
        from . import preflight as PF

        found = PF.stored(run)
        if found:
            out["preflight"] = {"summary": PF.summary(found), "alerts": PF.alert_lines(found)}
    if alive and prog:
        out["progress"] = prog
        out["ns_done"] = prog.get("ns_done")
    else:
        out["ns_done"] = run.ns_done()
    out["stop_requested"] = read_stop(folder)
    return out


def blowup_error(st: dict) -> str:
    """A failed run's last failed segment's error when it was a blow-up (``md.guard.is_blowup``), else "" (``st``:
    ``read_status``). ``md status`` then says to start it over, ``md resume`` refuses it without ``--after-blowup``
    and the Jobs dock's Resume asks first (Brandon, 2026-12-02)."""
    if st.get("state") != "failed":
        return ""
    err = next((s.get("error") for s in reversed(st.get("segments") or []) if s.get("status") == "failed"), "") or ""
    return err if G.is_blowup(err) else ""


def format_status(st: dict) -> str:
    if st.get("state") == "unknown":
        return st.get("error", "unknown")
    L = [f"{st.get('name') or st['folder']}: {st['state']}"
         + (" (no supervisor is running it: md resume continues)" if st.get("stale") else "")]
    if blowup_error(st):
        L.append(f"  {G.START_OVER} (md resume --after-blowup continues anyway)")
    if st.get("unrecorded"):
        u = st["unrecorded"]
        L.append(f"  part {u['part']} has results that run.json does not record ({u['text']}): md resume continues from "
                 "the newest checkpoint that fits them, md run refuses")
    p = st.get("progress") or {}
    done, total = st.get("ns_done") or 0.0, st.get("ns_total") or 0.0
    line = f"  {done:.3g} / {total:.3g} ns"
    if p:
        line += f" · part {p.get('part')} ({p.get('stage')}) step {p.get('step'):,}" if p.get("step") is not None \
            else f" · part {p.get('part')}"
        if p.get("ns_per_day"):
            line += f" · {p['ns_per_day']:.3g} ns/day"
        if p.get("eta_text"):
            line += f" · ETA {p['eta_text']}"
        if p.get("machine"):
            line += f" · on {p['machine']}, {p.get('variant', '')} x {p.get('threads', '')} threads"
    L.append(line)
    for a in p.get("alerts") or []:
        L.append(f"  alert: {a}")
    pf = st.get("preflight") or {}
    if pf:
        L.append(f"  pre-flight: {pf.get('summary')} (quantabench-cli md check {st['folder']})")
        for a in pf.get("alerts") or []:
            if a not in (p.get("alerts") or []):
                L.append(f"    {a}")
    if st.get("stop_requested"):
        L.append(f"  STOP requested ({st['stop_requested']})")
    for part in st.get("parts", []):
        L.append(f"  part {part['name']}: {'done' if part['done'] else 'to do'} ({part['ns']:.3g} ns)")
    for s in st.get("segments", []):
        speed = f"{s['ns_per_day']:.3g} ns/day" if s.get("ns_per_day") else "-"
        steps = f"{s.get('first_step')}-{s.get('last_step')}" if s.get("last_step") is not None else "-"
        start = (s.get("start") or {}).get("kind", "start")
        L.append(f"  segment {s['n']} ({s['part']}): {s['status']}, steps {steps}, from {start}, {s.get('variant')} "
                 f"x {s.get('threads')} on {s.get('machine')}, {speed}" + (f"; {s['error']}" if s.get("error") else ""))
    return "\n".join(L)


# ------------------------------------------------------------------------------------------- the supervisor
class Supervisor:
    def __init__(self, folder: str | Path, *, variant: str | None = None, threads: int | None = None,
                 lammps: str | None = None, priority: str | None = None, resume: bool = False,
                 echo: Callable[[str], None] | None = print, should_stop: Callable[[], bool] | None = None,
                 grace_s: float = GRACE_S, progress_every_s: float = PROGRESS_EVERY_S, force: bool = False,
                 ignore_preflight: bool = False, after_blowup: bool = False):
        self.folder = Path(folder).resolve()
        self.variant = variant
        self.threads = threads
        self.lammps_path = lammps
        self.priority = priority
        self.resume = resume
        self.echo = echo
        self.external_stop = should_stop
        self.grace_s = float(grace_s)
        self.progress_every_s = float(progress_every_s)
        self.force = force
        self.ignore_preflight = bool(ignore_preflight)
        self.after_blowup = bool(after_blowup)    # md resume --after-blowup: continue a run that blew up anyway
        self.check_alerts: list[str] = []      # SIM-3: the after-the-fact checks' errors and warnings (progress.json)
        self.machine = machine_name()
        self.run_record: sim.Run | None = None
        self.sigma: str | None = None           # OpenMM: where σ samples are evaluated ("double" | "run"; GPU-SCREEN-2)
        self._started_iso = sim.now_iso()
        self._settle: float | None = None

    def log(self, text: str) -> None:
        _log_line(self.folder, text, self.echo)

    # ------------------------------------------------------------------ the loop
    def run(self) -> sim.Run:
        folder = self.folder
        if not folder.is_dir():
            raise sim.RunError(f"{folder}: no such folder")
        with held_lock(folder, self.force):
            run = load_run(folder)
            self.run_record = run
            if run.state == "done" and run.next_part() is None:
                self.log("The run is already done.")
                return run
            if run.segments and not self.resume and run.state not in ("written", "queued"):
                raise sim.RunError(f"{folder}: this run was started before ({run.state}); continue it with "
                                   "quantabench-cli md resume")
            if self.resume and run.state == "failed":
                err = next((s.error for s in reversed(run.segments) if s.status == "failed"), "") or ""
                if G.is_blowup(err):
                    if not self.after_blowup:
                        raise sim.RunError(f"{folder}: {G.START_OVER}. md resume --after-blowup continues anyway")
                    self.log("Resuming a run that blew up (--after-blowup): from its newest checkpoint, which can "
                             f"already hold the blow-up ({err})")
            first = run.next_part()
            if first is not None:             # before anything in the folder is touched: refuse, or go on below
                self._unrecorded_start(run, first, {}, tell=False)
            if clear_stop(folder):
                self.log("Removed a STOP file left from before.")
            if not run.segments:
                self._preflight(run)
            if run.engine == "openmm":
                info, why = find_openmm()
                if info is None:
                    raise sim.RunError(f"OpenMM: {why}")
                accel, why_accel = choose_openmm_platform(folder, info, self.variant)
                self.sigma = choose_sigma_precision(folder, info, accel)
                build = openmm_build_record(info, accel, self.sigma, folder)
                threads = int(self.threads or (self._default_threads() if accel.startswith("CPU") else 1))
                where = ("on the GPU, which has FP64" if accel.split(":")[0] in ("CUDA", "HIP", "OpenCL") else
                         "on OpenMM's Reference platform")
                what = (f"OpenMM {info.version} ({info.path}), {accel} ({why_accel}); σ samples "
                        + (f"in double precision (a second context {where})" if self.sigma == "double" else
                           "at the run's precision"))
            else:
                info, why = find_engine(self.lammps_path)
                if info is None:
                    raise sim.RunError(f"LAMMPS: {why}")
                build = build_record(info)
                accel, why_accel = choose_accelerator(run, info, self.variant)
                threads = int(self.threads or self._default_threads())
                what = f"LAMMPS {info.version} ({info.path}), {accel} ({why_accel})"
            level = self._priority_level()
            self.log(f"Run {run.name or folder.name} ({run.template}) on {self.machine}: {what}, {threads} threads, "
                     f"priority {level}")
            if not run.segments and run.engine != "openmm":
                self._engine_review(run, info)
            from .. import priority as prio_mod

            with prio_mod.children_at(level):
                while True:
                    part = run.next_part()
                    if part is None:
                        run.state = "done"
                        run.save(folder)
                        self._progress(run, None, None, state="done", message="done")
                        self.log("Done.")
                        return run
                    self._prepare(run, part)
                    missing = [n for n in part.needs if not (folder / n).is_file()]
                    if missing:
                        run.state = "failed"
                        run.save(folder)
                        raise sim.RunError(f"part {part.name}: {', '.join(missing)} missing")
                    seg = self._segment(run, part, info, build, accel, threads)
                    if seg.status == "done" and run.template in LIQUIDS and part.name == "bulk":
                        self._bulk_end_check(run, part, seg)
                    if seg.status != "done":
                        run.state = {"paused": "paused", "stopped": "stopped"}.get(seg.status, "failed")
                        run.save(folder)
                        self._progress(run, part, seg, state=run.state, message=seg.error or seg.status)
                        # a blow-up is started over, not resumed (GUARD-2 / OPENMM-2: md.guard.START_OVER)
                        self.log(f"Segment {seg.n} ({part.name}) {seg.status}"
                                 + (f": {seg.error}" if seg.error else "")
                                 + (f"; {G.START_OVER}" if seg.status == "failed" and G.is_blowup(seg.error) else
                                    "; continue with: quantabench-cli md resume " + str(folder)
                                    if run.state in sim.RESUMABLE else ""))
                        return run
                    if run.template in LIQUIDS and part.name == "bulk":
                        self._bulk_isotropy()
                    stop_why = self._after_part(run, part)
                    if stop_why:                      # SIM-3: an error after the bulk stops it before the slab
                        run.state = "stopped"
                        run.save(folder)
                        self._progress(run, None, None, state="stopped", message=stop_why)
                        self.log(stop_why)
                        return run

    def _prepare(self, run: sim.Run, part: sim.Part) -> None:
        """What a part needs made from the one before it (``md.transport.prepare``: the box at the mean volume)."""
        if run.template != "liquid-transport":
            return
        from . import transport as TR

        try:
            line = TR.prepare(self.folder, part.name)
        except (TR.TransportError, ValueError, OSError, KeyError) as exc:
            run.state = "failed"
            run.save(self.folder)
            raise sim.RunError(f"part {part.name}: {exc}") from exc
        if line:
            self.log(line)

    # ------------------------------------------------------------------ pre-flight checks (SIM-3)
    def _preflight(self, run: sim.Run) -> None:
        """The folder's pre-flight checks before its first segment: logged and stored in run.json; an error stops
        here (``sim.RunError``) unless ``ignore_preflight``. A check that cannot run never stops a run."""
        from . import preflight as PF

        try:
            findings = PF.check_folder(self.folder, run=run, after=False)
        except Exception as exc:  # noqa: BLE001 - the checks never stop a run by failing themselves
            self.log(f"Pre-flight checks: not run ({type(exc).__name__}: {exc})")
            return
        for line in PF.format_findings(findings):
            self.log(line)
        errs = PF.errors(findings)
        if errs and self.ignore_preflight:
            self.log(f"Pre-flight: {len(errs)} error(s) overridden (--ignore-preflight)")
        PF.store(run, findings, overridden=self.ignore_preflight)
        run.save(self.folder)
        if errs and not self.ignore_preflight:
            text = "; ".join(f"{f.title}: {f.message}" for f in errs)
            self.log(f"Pre-flight: refused to start ({len(errs)} error(s)); quantabench-cli md check "
                     f"{self.folder} lists them; md run --ignore-preflight starts anyway")
            raise sim.RunError(f"pre-flight check: {text} (quantabench-cli md check {self.folder}; md run "
                               "--ignore-preflight starts anyway)")

    def _engine_review(self, run: sim.Run, info) -> None:
        """The LAMMPS build's packages against the inputs' styles (``preflight.check_engine``): logged and stored;
        a warning, never a stop (LAMMPS itself stops at a style it lacks)."""
        from . import preflight as PF

        try:
            found = PF.check_engine(run, info, PF.folder_inputs(self.folder, run))
        except Exception as exc:  # noqa: BLE001
            self.log(f"Engine review: not run ({type(exc).__name__}: {exc})")
            return
        for f in found:
            self.log(f"Engine review: {f.severity}: {f.message}")
        if found:
            with contextlib.suppress(Exception):
                PF.store(run, found)
                run.save(self.folder)

    def _after_part(self, run: sim.Run, part: sim.Part) -> str:
        """The checks of a part's outputs once it is done (``preflight.after_part``): logged, stored in run.json, and
        their errors and warnings kept as alerts in progress.json. Returns why the run stops here, or "": an error
        after the bulk stops the run before the slab (Brandon, 2026-12-02), unless ``ignore_preflight``; anything
        else, and a check that cannot run, never stops it."""
        from . import preflight as PF

        try:
            found = PF.after_part(self.folder, run, part)
        except Exception as exc:  # noqa: BLE001 - a check never stops a run
            self.log(f"Checks after part {part.name}: not run ({type(exc).__name__}: {exc})")
            return ""
        if not found:
            return ""
        for f in found:
            self.log(f"Check after part {part.name}: {f.severity}: {f.title}: {f.message}")
        self.check_alerts = [a for a in self.check_alerts if not a.startswith(f"[{part.name}] ")] + [
            f"[{part.name}] {a}" for a in PF.alert_lines(found)]
        with contextlib.suppress(Exception):
            PF.store(run, found)
            run.save(self.folder)
        errs = [f for f in found if f.severity == "error"]
        nxt = run.next_part()
        if not errs or part.name != "bulk" or nxt is None:
            return ""
        what = "; ".join(f"{f.title}: {f.message}" for f in errs)
        if self.ignore_preflight:
            self.log(f"Checks after the bulk: {len(errs)} error(s) overridden (--ignore-preflight): {what}")
            return ""
        return (f"Stopped before the {nxt.name}: the checks after the bulk found {len(errs)} error(s): {what}. "
                f"Look at them (md status, supervisor.log); quantabench-cli md resume {self.folder} continues with "
                f"the {nxt.name} (--ignore-preflight skips this stop)")

    def _live_kspace_check(self, run: sim.Run, part: sim.Part, log_name: str) -> None:
        """A LAMMPS slab's k-space meshes, read from its log once the production run has set up (SIM-3)."""
        from . import preflight as PF

        try:
            found = PF.kspace_log(self.folder, run, part, log_name)
        except Exception:  # noqa: BLE001 - a check never stops a run
            return
        for f in found:
            if f.severity != "ok":
                self.log(f"Check of {log_name}: {f.severity}: {f.message}")
        self.check_alerts = [a for a in self.check_alerts if not a.startswith(f"[{part.name}] ")] + [
            f"[{part.name}] {a}" for a in PF.alert_lines(found)]

    def _bulk_isotropy(self) -> None:
        """SLAB-START-1: the molecules' order after the bulk NPT (``md.isotropy``) into isotropy.json and the log. A
        check: it never stops the run."""
        try:
            from . import isotropy as ISO

            r = ISO.write_bulk_isotropy(self.folder)
            if r is not None:
                c = ISO.bulk_check(r)
                self.log(f"Bulk isotropy ({ISO.ISOTROPY_FILE}): {'ok' if c['ok'] else 'warn'}: {c['detail']}")
        except Exception as exc:  # noqa: BLE001 - a check never stops a run
            self.log(f"Bulk isotropy: not computed ({type(exc).__name__}: {exc})")

    # ------------------------------------------------------------------ the blow-up guard (md.guard)
    def _setup_config(self) -> dict:
        """A liquid folder's config (``liquid_setup.json``), {} for other folders."""
        return (sim.read_json(self.folder / "liquid_setup.json") or {}).get("config") or {}

    def _guard_settings(self, run: sim.Run) -> dict | None:
        if run.template not in LIQUIDS:
            return None
        return G.settings(run.protocol.guard, run.engine, self._setup_config())

    def _thermo_guard(self, run: sim.Run, part: sim.Part) -> G.ThermoGuard | None:
        """GUARD-2: the energy check of a LAMMPS liquid slab's thermo rows, as the log is read (OpenMM's runner
        checks its own rows, ``md.openmm_run.thermo_problem``)."""
        gs = self._guard_settings(run) if run.engine != "openmm" else None
        if gs is None:
            return None
        cfg = self._setup_config()
        return G.ThermoGuard(int(run.system.n_atoms or 0), gs["pe_kt"],
                             lambda step: G.thermostat_T(part.stage_at(step), step, cfg))

    def _bulk_end_check(self, run: sim.Run, part: sim.Part, seg: sim.Segment) -> None:
        """OPENMM-2: before the slab starts, the bulk NPT's last tenth against its own density plateau
        (``md.guard.plateau_problem``; both engines, whose own checks of the bulk's end compare with the packing
        density). A bulk that left its plateau fails the segment, and its ``bulk_final.data`` is renamed, so no slab
        starts from it; the run is to be started over."""
        gs = self._guard_settings(run)
        if gs is None:
            return
        blocks = G.read_density_blocks(self.folder / "bulk_density.txt")
        why, nums = G.plateau_problem(blocks, gs["plateau"])
        if not nums:
            self.log(f"Bulk end: {len(blocks)} density blocks in the NPT, fewer than {G.MIN_PLATEAU_BLOCKS}: no "
                     "plateau check")
            return
        if why is None:
            self.log(f"Bulk end: the NPT's last {nums['tail_blocks']} density blocks at {nums['end_g_cm3']:.4g} "
                     f"g/cm3, {nums['ratio']:.4f} x its plateau {nums['plateau_g_cm3']:.4g} (within "
                     f"{gs['plateau']:.0%}): ok")
            return
        product = part.product or "bulk_final.data"
        src = self.folder / product
        dst = src.with_name(f"{src.stem}.rejected{src.suffix}")
        moved = False
        for _attempt in range(10):
            try:
                os.replace(src, dst)
                moved = True
                break
            except FileNotFoundError:
                break
            except OSError:              # held open for a moment (a sync client, a virus scan)
                time.sleep(0.5)
        seg.status = "failed"
        seg.error = (f"QB_ERROR: blow-up guard: the bulk's end: {why}; not handed to the slab ("
                     + (f"{product} renamed {dst.name})" if moved else f"{product} could not be renamed)"))
        run.save(self.folder)

    def _default_threads(self) -> int:
        from . import bench

        return bench.default_threads()

    def _priority_level(self) -> str:
        from .. import priority as prio_mod

        if self.priority:
            return prio_mod.normalize(self.priority)
        try:
            from .. import settings as settings_mod

            return settings_mod.load().priority_for()
        except Exception:  # noqa: BLE001 - defaults without settings
            return prio_mod.DEFAULT_PRIORITY

    def _unrecorded_start(self, run: sim.Run, part: sim.Part, build: dict, tell: bool = True) -> sim.Checkpoint | None:
        """The checkpoint to continue from when ``part`` has results that run.json records no segment of
        (``unrecorded_results``); None for a part that has none. Such a part is never started again over its
        results: ``md run`` is refused, and so is ``md resume`` when no checkpoint fits the outputs."""
        folder = self.folder
        found = unrecorded_results(folder, run, part)
        if part.resume == "rerun" or not (found["outputs"] or found["checkpoints"]):
            return None                       # a "rerun" part always starts again and writes its files anew
        what = f"{folder}: part {part.name} has results that run.json does not record ({describe_unrecorded(found)})"
        if not self.resume:
            raise sim.RunError(f"{what}. md run would start the part again and overwrite them, so nothing was "
                               "changed. Continue it with quantabench-cli md resume, or set the run up again in a "
                               "new folder")
        ckpt = (choose_openmm_checkpoint(folder, run, part, True) if run.engine == "openmm"
                else choose_checkpoint(folder, run, part, self.machine, build, True))
        if ckpt.kind == "start":
            raise sim.RunError(f"{what}, and no checkpoint that fits them. Resuming would start the part again and "
                               "overwrite them, so nothing was changed. Analyse what is there, or set the run up "
                               "again in a new folder")
        if tell:
            self.log(f"Part {part.name}: run.json records no segment of it, but the folder has "
                     f"{describe_unrecorded(found)}. Continuing from {ckpt.file} (step {ckpt.step:,}), the newest "
                     "checkpoint that fits the outputs")
        return ckpt

    # ------------------------------------------------------------------ one segment
    def _segment(self, run: sim.Run, part: sim.Part, info, build: dict, accel: str, threads: int) -> sim.Segment:
        from ..chem import external
        from ..chem.optimize import Cancelled

        folder = self.folder
        n = len(run.segments) + 1
        openmm = run.engine == "openmm"
        ckpt = self._unrecorded_start(run, part, build)
        loose = ckpt is not None
        if ckpt is None:
            ckpt = (choose_openmm_checkpoint(folder, run, part) if openmm
                    else choose_checkpoint(folder, run, part, self.machine, build))
        if ckpt.kind == "start":
            input_name = part.input
            log_name = part.log
            if run.part_segments(part.name):
                self.log(f"Part {part.name}: no checkpoint to continue from; it starts again")
        else:
            cut = sim.cut_outputs(folder, part, int(ckpt.step))
            if any(cut.values()):
                self.log(f"Part {part.name}: outputs cut at step {ckpt.step:,} before resuming ("
                         + ", ".join(f"{k} -{v}" for k, v in cut.items() if v) + ")")
            input_name = part.input if openmm else self._write_segment_input(run, part, ckpt, n)
            log_name = f"log.{part.name}.seg{n}"
        env = None
        disp = run.protocol.dispersion
        if openmm:
            cmd, used_threads, env = openmm_command(info, part.name, log_name, accel, threads,
                                                    ckpt.file if ckpt.kind != "start" else None,
                                                    self.sigma)
            variant = f"openmm-{accel.lower().replace(':', '-')}"
        else:
            has_log = _input_has_log(folder / input_name)
            cmd, used_threads, label = engine_command(info, input_name, accel, threads, None if has_log else log_name)
            variant = f"{accel}-{disp}" if disp and accel != "none" else accel
        if openmm and run.template == "liquid-slab" and part.name == "slab":
            # TA-DEFAULT: the test-area interval this segment takes (md.openmm_run decides the same), in its build
            ta = choose_ta_every(folder, accel, self.sigma, fresh=ckpt.kind == "start")
            build = {**build, **ta_build_record(ta)}
            self.log(f"Test-area samples ({ta['source']}): {ta['why']}")
        seg = sim.Segment(n=n, part=part.name, machine=self.machine, platform=sys.platform, build=build,
                          variant=variant, threads=used_threads,
                          command=[Path(cmd[0]).name, *cmd[1:]], input=input_name, log=log_name,
                          screen=f"screen.{part.name}.seg{n}.txt",
                          start={**ckpt.__dict__, **({"unrecorded": True} if loose else {})}, started=sim.now_iso(),
                          first_step=None)
        run.segments.append(seg)
        run.state = "running"
        run.save(folder)
        self.log(f"Segment {n}: part {part.name} from "
                 + (f"{ckpt.kind} {ckpt.file} (step {ckpt.step:,})" if ckpt.kind != "start" else "its start")
                 + f": {' '.join(seg.command)}")
        guard = self._thermo_guard(run, part)          # GUARD-2: LAMMPS' thermo rows, as they are read
        tail = T.LogTail(folder / log_name, on_row=guard.row if guard is not None else None)
        meter = T.SpeedMeter()
        t0 = time.time()
        stop = {"seen": None, "why": "", "last": 0.0, "pid": None, "blowup": ""}
        # SIM-3: a LAMMPS slab's meshes, once its production run has printed them (a thermo row past the start)
        kcheck = {"due": part.name == "slab" and not openmm, "from": int(ckpt.step or 0) if ckpt.kind != "start" else 0}

        def should_stop() -> bool:
            now = time.time()
            if self.external_stop is not None and self.external_stop():
                stop["why"] = "the supervisor was told to stop"
                return True
            req = read_stop(folder)
            if req == "now":
                stop["seen"] = stop["seen"] or now
                if now - stop["seen"] >= self.grace_s:
                    stop["why"] = "stopped now (md pause --now)"
                    return True
            if now - stop["last"] >= self.progress_every_s:
                stop["last"] = now
                tail.poll()
                meter.add(tail.state.last_step, now)
                if stop["pid"] is None:
                    stop["pid"] = _engine_pid(info.path)
                    seg.pid = stop["pid"]
                if kcheck["due"] and tail.state.last_step is not None and tail.state.last_step > kcheck["from"]:
                    kcheck["due"] = False
                    self._live_kspace_check(run, part, log_name)
                self._progress(run, part, seg, tail=tail, meter=meter,
                               state="pausing" if req else "running")
                if guard is not None and guard.problem:
                    stop["blowup"] = guard.problem
                    return True
            return False

        def guard_error() -> str:
            return f"QB_ERROR: blow-up guard: {guard.problem} (the run supervisor, from the log)"

        returncode, error = None, ""
        try:
            res = external.run_program(cmd, folder, threads=used_threads, env=env, log_name=seg.screen,
                                       should_stop=should_stop, check=False, timeout=ENGINE_TIMEOUT_S, poll_s=0.25)
            returncode = res.returncode
        except Cancelled:
            if stop["blowup"]:
                seg.status, error = "failed", guard_error()
            else:
                seg.status = "stopped"
                error = stop["why"] or "stopped"
        except external.ExternalProgramError as exc:
            seg.status = "failed"
            error = str(exc).splitlines()[0]
        except BaseException:
            seg.status, seg.error, seg.ended = "stopped", "the supervisor stopped", sim.now_iso()
            run.state = "stopped"
            with contextlib.suppress(Exception):
                run.save(folder)
            raise
        tail.poll()
        state = tail.state
        if seg.status == "running" and guard is not None and guard.problem and not state.errors:
            seg.status, error = "failed", guard_error()          # in the rows read after the engine had ended
        if guard is not None and guard.problem and error == guard_error():
            with contextlib.suppress(OSError), open(folder / log_name, "a", encoding="utf-8") as fh:
                fh.write("\n" + error + "\n")                     # the log says it too, as the engines' checks do
        seg.ended = sim.now_iso()
        seg.wall_s = round(time.time() - t0, 1)
        seg.returncode = returncode
        seg.first_step = state.first_step
        seg.last_step = state.paused_step if state.paused_step is not None else state.last_step
        best = state.best_run
        if best:
            seg.ns_per_day = best.get("ns_per_day")
            seg.steps_per_s = best.get("timesteps_per_s")
        if seg.first_step is not None and seg.last_step is not None:
            seg.ns = round(part.ns_at(seg.last_step) - part.ns_at(seg.first_step), 6)
            if seg.ns_per_day is None and seg.ns and seg.wall_s:       # stopped: no Performance line; wall time
                seg.ns_per_day = round(seg.ns / (seg.wall_s / 86400.0), 4)
        if seg.status == "running":
            if state.paused_step is not None and returncode == 0:
                seg.status = "paused"
                if openmm:
                    from . import openmm_run as OR

                    seg.end = {"kind": "xml", "file": OR.pause_file(part.name), "step": state.paused_step}
                elif part.resume != "rerun":
                    seg.end = {"kind": "restart", "file": part.pause_restart, "data": part.pause_data,
                               "step": state.paused_step}
            elif part.done_tag and state.has_tag(part.done_tag) and returncode == 0:
                seg.status = "done"
            elif part.done_tag and state.has_tag(part.done_tag) and _finished_then_signalled(returncode, state,
                                                                                              folder / seg.screen):
                # OPENMM-2: an MPI build of LAMMPS (the PyPI wheel's MPICH on macOS) can end with a signal in
                # MPI_Finalize after its input has run to the end; the log decides, as md.openmm_sigma's rerun does
                seg.status = "done"
                self.log(f"Segment {seg.n} ({part.name}): {'OpenMM' if openmm else 'LAMMPS'} ended with signal "
                         f"{-int(returncode)} after its input had run to the end ({part.done_tag}, 'Total wall "
                         "time'): done")
            else:
                seg.status = "failed"
                errs = state.errors or T.summarize_log(folder / seg.screen).errors
                error = (errs[-1] if errs else f"{'OpenMM' if openmm else 'LAMMPS'} exited with code {returncode}"
                         + ("" if returncode else f" before {part.done_tag or 'the end of its input'}"))
        seg.error = error
        if seg.status in ("paused", "stopped"):
            clear_stop(folder)
        run.save(folder)
        return seg

    def _write_segment_input(self, run: sim.Run, part: sim.Part, ckpt: sim.Checkpoint, n: int) -> str:
        if run.template in LIQUIDS:
            from . import liquid as L

            return L.write_segment_input(self.folder, part.name, ckpt, n)
        raise sim.RunError(f"{run.template}: no segment inputs (it resumes by running again)")

    # ------------------------------------------------------------------ progress.json
    def _progress(self, run: sim.Run, part: sim.Part | None, seg: sim.Segment | None, *, tail=None, meter=None,
                  state: str = "running", message: str = "") -> None:
        step = tail.state.last_step if tail is not None else None
        stage = part.stage_at(step) if part is not None and step is not None else None
        dt = float(stage.timestep_fs) if stage else 1.0
        sps = meter.steps_per_s() if meter is not None else None
        left = run.steps_left(part.name if part else None, step)
        eta = T.eta_seconds(left, sps)
        prog = {"state": state, "part": part.name if part else None, "stage": stage.name if stage else None,
                "segment": seg.n if seg else None, "step": step,
                "part_end": part.last_step if part else None,
                "ns_done": round(run.ns_done(part.name if part else None, step), 6), "ns_total": run.ns_total,
                "steps_per_s": sps, "ns_per_day": meter.ns_per_day(dt) if meter is not None else None,
                "eta_s": eta, "eta_text": T.format_eta(eta),
                "machine": self.machine, "variant": seg.variant if seg else "", "threads": seg.threads if seg else 0,
                "engine_pid": seg.pid if seg else None, "supervisor_pid": os.getpid(),
                "updated": sim.now_iso(), "heartbeat": time.time(), "message": message,
                "alerts": (T.alerts(tail.state, target_T=self._target_T(run) if stage is not None and stage.kind in
                                    ("npt", "production") else None, running=True) if tail is not None else [])
                + list(self.check_alerts)}
        if run.ns_total:
            prog["fraction"] = prog["ns_done"] / run.ns_total
        # the shared progress record (JOBS-PROGRESS-1, ``job_progress``): the same numbers under the common names
        prog.update(schema=JP.SCHEMA, kind="md", name=run.name or self.folder.name, done=prog["ns_done"],
                    total=run.ns_total, unit="ns", rate=prog["ns_per_day"], rate_unit="ns/day",
                    eta_note="" if eta is not None else (JP.ESTIMATING if state == "running" else ""),
                    started=self._started_iso, heartbeat_s=self.progress_every_s, pid=os.getpid(), host=self.machine,
                    error=message if state == "failed" else "",
                    stages=md_stages(run, part.name if part else None, step, self._settle_ns(run)))
        with contextlib.suppress(OSError):
            sim.write_json_atomic(self.folder / sim.PROGRESS_FILE, prog)

    def _settle_ns(self, run: sim.Run) -> float:
        """A liquid slab's settle time at the start of its slab part (``liquid_setup.json``), else 0."""
        if self._settle is None:
            self._settle = 0.0
            with contextlib.suppress(Exception):
                if run.template == "liquid-slab":
                    meta = sim.read_json(self.folder / "liquid_setup.json") or {}
                    self._settle = float((meta.get("config") or {}).get("settle_ns") or 0.0)
        return self._settle

    def _target_T(self, run: sim.Run) -> float | None:
        with contextlib.suppress(Exception):
            if run.template in LIQUIDS:
                meta = sim.read_json(self.folder / "liquid_setup.json") or {}
                return float((meta.get("config") or {}).get("temperature"))
        return None


def _finished_then_signalled(returncode: int | None, state, screen: Path) -> bool:
    """Whether an engine that ended with a signal (a negative return code: POSIX only) had run its input to the end:
    LAMMPS' "Total wall time" in its log or on its screen. The caller has seen the part's done tag."""
    if returncode is None or returncode >= 0:
        return False
    if getattr(state, "wall_time", ""):
        return True
    try:
        return "Total wall time" in screen.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return False


def _engine_pid(exe: str) -> int | None:
    """The pid of the LAMMPS process this supervisor started (a child or grandchild), for the record."""
    with contextlib.suppress(Exception):
        import psutil

        name = Path(exe).name.lower()
        for p in psutil.Process().children(recursive=True):
            with contextlib.suppress(Exception):
                if p.name().lower().startswith(name.split(".")[0]):
                    return p.pid
    return None


# ------------------------------------------------------------------------------------------- detached start
def supervisor_command(folder: str | Path, *, resume: bool = False, variant: str | None = None,
                       threads: int | None = None, lammps: str | None = None, priority: str | None = None,
                       ignore_preflight: bool = False, after_blowup: bool = False) -> list[str]:
    cmd = [sys.executable, "-m", "quantabench", "md", "resume" if resume else "run", str(Path(folder).resolve())]
    if ignore_preflight:
        cmd.append("--ignore-preflight")
    if after_blowup and resume:
        cmd.append("--after-blowup")
    if variant:
        cmd += ["--variant", variant]
    if threads:
        cmd += ["--threads", str(int(threads))]
    if lammps:
        cmd += ["--lammps", lammps]
    if priority:
        cmd += ["--priority", priority]
    return cmd


def start_detached(folder: str | Path, *, resume: bool = False, variant: str | None = None,
                   threads: int | None = None, lammps: str | None = None, priority: str | None = None,
                   ignore_preflight: bool = False, after_blowup: bool = False, by: str = "hand") -> subprocess.Popen:
    """Start the supervisor as a process of its own that outlives the caller (the GUI, a terminal): no console
    window, its own process group, out of the caller's job object where Windows allows it; its output is appended to
    ``supervisor.log`` in the folder. ``by``: for ``run_by``."""
    folder = Path(folder).resolve()
    cmd = supervisor_command(folder, resume=resume, variant=variant, threads=threads, lammps=lammps, priority=priority,
                             ignore_preflight=ignore_preflight, after_blowup=after_blowup)
    out = open(folder / sim.SUPERVISOR_LOG, "a", encoding="utf-8")  # noqa: SIM115 - handed to the child
    env = {**os.environ, "PYTHONUNBUFFERED": "1", DETACHED_ENV: "1", STARTED_BY_ENV: by}   # its own lines go to the log once
    kwargs: dict = {"cwd": str(folder), "stdin": subprocess.DEVNULL, "stdout": out, "stderr": subprocess.STDOUT,
                    "close_fds": True, "env": env}
    try:
        if sys.platform == "win32":
            flags = (getattr(subprocess, "DETACHED_PROCESS", 0x8) | getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0x200)
                     | getattr(subprocess, "CREATE_NO_WINDOW", 0x08000000))
            try:
                # CREATE_BREAKAWAY_FROM_JOB (0x01000000): not ended with the caller's job
                return subprocess.Popen(cmd, creationflags=flags | 0x01000000, **kwargs)  # noqa: S603
            except OSError:              # the caller's job forbids breaking away: the run then ends with that job
                return subprocess.Popen(cmd, creationflags=flags, **kwargs)  # noqa: S603
        return subprocess.Popen(cmd, start_new_session=True, **kwargs)  # noqa: S603
    finally:
        out.close()


def wait_started(folder: str | Path, proc: subprocess.Popen | None = None, timeout: float = 30.0) -> bool:
    """True once a supervisor holds the folder's lock (or the run already finished), False if ``proc`` died first."""
    t0 = time.time()
    while time.time() - t0 < timeout:
        if lock_holder(folder) is not None:
            return True
        if proc is not None and proc.poll() is not None:
            return False
        time.sleep(0.2)
    return False


def install_signal_handlers() -> None:
    """SIGTERM (and SIGBREAK on Windows) end the supervisor like Ctrl+C, so it stops LAMMPS and records the segment."""
    if threading.current_thread() is not threading.main_thread():
        return

    def handler(signum, _frame):
        raise KeyboardInterrupt(f"signal {signum}")

    for name in ("SIGTERM", "SIGBREAK"):
        sig = getattr(signal, name, None)
        if sig is not None:
            with contextlib.suppress(OSError, ValueError):
                signal.signal(sig, handler)
