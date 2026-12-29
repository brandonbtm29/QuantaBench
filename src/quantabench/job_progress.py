"""One progress file for every kind of job (JOBS-PROGRESS-1): its schema, a throttled atomic writer, the ETA
estimators, and the reader that finds runs started outside the app.

Every long job writes a small JSON record next to its results, so that the Jobs dock (``gui.job_monitor``), a
terminal (``python -m quantabench.job_progress DIR``) and another machine (through the synced Runs folder) can tell
where it is without asking the process that runs it:

    kind        where the file is                             unit        written by
    md          <run folder>/progress.json                    ns          md.supervisor (SIM-1; its own fields kept)
    batch       <run folder>/progress.json                    molecules   chem.jobs.run_resumable (GUI, CLI, worker)
    batch-run   <batch folder>/progress.json                  molecules   dist.batch.run_batch (``batch run``: its
                                                                          phases as stages)
    rerun       <MD folder>/progress.rerun.json               frames      md.openmm_sigma.rerun (the double-precision
                                                                          rerun of md surface-tension)
    test-area   <MD folder>/progress.test-area.json           frames      md.test_area.compute (md test-area)
    md-bench    <log folder>/progress/md-bench-<host>-<pid>.json  variants  md.bench.run_md_benchmark
    bench       <log folder>/progress/bench-<host>-<pid>.json     engines   dist.profile.benchmark

A job that shares its folder with another one (a rerun or a test-area beside the MD run that made the frames) writes
``progress.<kind>.json``, so the two never overwrite each other's record. Benchmarks have no run folder: they write
into this computer's log folder (``app_log.log_dir``), where only this computer's app looks.

The record (``SCHEMA`` 1; readers ignore keys they do not know, and every key is optional but ``kind``)::

    schema      1
    kind        "md" | "batch" | "batch-run" | "rerun" | "test-area" | "md-bench" | "bench"
    name        what the job is (the run folder's name, the job's label)
    state       "running" | "pausing" | "paused" | "stopped" | "done" | "failed" | "cancelled" | "interrupted"
    stage       where it is now ("slab: nvt", "PFOS: conformers", "gpu-cutoff16")
    done, total how far, in ``unit`` (total None: not known)
    unit        "ns" | "molecules" | "frames" | "variants" | "engines"
    rate        speed in ``rate_unit`` ("ns/day", "molecules/h", "frames/min", ...), or None
    eta_s       seconds left, or None while there is not enough data
    eta_text    eta_s for people ("3 h 40 min", "~25 min"); "" when unknown
    eta_note    how the ETA was made, or "estimating..." while it is not known
    started     ISO time the job started; ``updated``: ISO time of this record
    heartbeat   Unix time of this record; ``heartbeat_s``: the writer rewrites it at least this often while the
                process lives (a job whose heartbeat is older than ``stale_after`` is "stalled")
    pid, host   the process that writes it and its machine (``dist.profile.machine_name``)
    message     a line for people; ``error``: why it failed
    stages      [{"name", "done", "total", "unit", "state"}]: the parts of an MD run (bulk, slab), ...
    items       {id: {"stage", "since", "expected_s"?}}: the molecules a batch is running now (one per lane),
                with the CREST cost model's expected seconds for a CREST stage (``dist.threads``, a fitted scale)

MD's ``progress.json`` (``md.supervisor``) keeps all its earlier fields (part, step, ns_done, ns_total, ns_per_day,
eta_text, machine, supervisor_pid, heartbeat, alerts, ...) and adds these; ``read`` also understands one written
before them.

ETAs never pretend: ``format_eta`` rounds to what the data can say and marks a rough one "~"; with too little data
the record says "estimating..." and gives no number. ``BatchEta`` weighs the molecules left by the CREST cost model
(SCHED-2: atoms and rotatable bonds) when the batch may run CREST, and before this call has finished enough molecules
uses the throughput of the earlier calls of the same run folder (TELEM's ``telemetry_runs``); ``RateEta`` is the
rate over the last minutes (frames, benchmark variants).

Pure Python and standard library only (``psutil`` if present): the OpenMM environment's subprocesses import it too.
"""

from __future__ import annotations

import contextlib
import json
import math
import os
import re
import sys
import threading
import time
from collections import deque
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import asdict, dataclass, field
from datetime import datetime
from pathlib import Path

SCHEMA = 1
FILE = "progress.json"
KINDS = ("md", "batch", "batch-run", "rerun", "test-area", "md-bench", "bench")
KIND_LABELS = {"md": "MD run", "batch": "batch", "batch-run": "staged batch", "rerun": "frame rerun",
               "test-area": "test-area σ", "md-bench": "MD benchmark", "bench": "benchmark", "chain": "command chain"}
#: kinds that own their folder and write ``progress.json``; the others write ``progress.<kind>.json``
OWN_FOLDER = ("md", "batch", "batch-run")
RUNNING = ("running", "pausing")
FINISHED = ("done", "failed", "cancelled", "interrupted", "paused", "stopped", "ended")
ESTIMATING = "estimating..."
WRITE_EVERY_S = 2.0            # at most one write per this many seconds (a state change is written at once)
HEARTBEAT_S = 60.0             # a live writer rewrites its record at least this often
STALE_MIN_S = 300.0            # no heartbeat for this long (at least): stalled
LOCAL_DIR = "progress"         # in the app's log folder: the records of jobs without a run folder
RUN_STATUS = "run_status.txt"  # a command chain's own start / exit lines (scripts under Runs/)
LOOSE_KEEP_S = 7 * 86400.0     # finished loose records older than this are removed by the next writer


def now_iso(t: float | None = None) -> str:
    return datetime.fromtimestamp(time.time() if t is None else t).astimezone().isoformat(timespec="seconds")


def machine_name() -> str:
    try:
        from .dist import profile

        return profile.machine_name()
    except Exception:  # noqa: BLE001 - a name is only a label (the OpenMM environment may lack the app's packages)
        import socket

        return socket.gethostname().split(".")[0].lower()


def file_for(kind: str) -> str:
    return FILE if kind in OWN_FOLDER else f"progress.{kind}.json"


def path_for(folder: str | Path, kind: str) -> Path:
    return Path(folder) / file_for(kind)


def local_dir() -> Path:
    """This computer's folder for the records of jobs that have no run folder (benchmarks)."""
    from . import app_log

    return app_log.log_dir() / LOCAL_DIR


def loose_path(kind: str) -> Path:
    return local_dir() / f"{kind}-{machine_name()}-{os.getpid()}.json"


# ============================================================================================ formatting
def format_eta(seconds: float | None, rough: bool = False) -> str:
    """Seconds left for people, rounded to what an estimate can say: "< 1 min", "12 min", "~25 min",
    "3 h 40 min", "2.5 days". ``rough``: few data points, marked "~" (and rounded coarser)."""
    if seconds is None or not math.isfinite(seconds) or seconds < 0:
        return ""
    tilde = "~" if rough else ""
    if seconds < 60:
        return "< 1 min"
    minutes = seconds / 60.0
    if minutes < 20:
        return f"{tilde}{max(1, round(minutes))} min"
    if minutes < 90:
        return f"{tilde}{int(5 * round(minutes / 5))} min"
    if seconds < 2 * 86400:
        step = 10 if (rough or seconds >= 3 * 3600) else 5
        total = int(step * round(minutes / step))
        h, m = divmod(total, 60)
        return f"{tilde}{h} h" + (f" {m:02d} min" if m else "")
    return f"{tilde}{seconds / 86400:.1f} days"


def format_rate(rate: float | None, unit: str) -> str:
    """"21 ns/day", "38 molecules/h", "2.4 frames/s" (three significant figures at most)."""
    if rate is None or not math.isfinite(rate) or rate <= 0:
        return ""
    return f"{rate:.3g} {unit}"


def format_amount(x: float | None) -> str:
    if x is None:
        return "?"
    if float(x).is_integer():
        return f"{int(x):,}"
    return f"{x:.3g}"


def progress_text(rec: Mapping, with_rate: bool = True, with_eta: bool = True) -> str:
    """"12 / 40 molecules · 38 molecules/h · ETA ~2 h 10 min" from a record (``read``)."""
    done, total, unit = rec.get("done"), rec.get("total"), rec.get("unit") or ""
    if total:
        text = f"{format_amount(done or 0)} / {format_amount(total)}" + (f" {unit}" if unit else "")
    elif done:
        text = f"{format_amount(done)}" + (f" {unit}" if unit else "")
    else:
        text = KIND_LABELS.get(rec.get("kind", ""), rec.get("kind", "") or "job")
    live = rec.get("state") in RUNNING
    if with_rate and live:
        rate = format_rate(rec.get("rate"), rec.get("rate_unit") or "")
        if rate:
            text += f" · {rate}"
    if with_eta and live:
        if rec.get("eta_text"):
            text += f" · ETA {rec['eta_text']}"
        elif total:
            text += f" · {rec.get('eta_note') or ESTIMATING}"
    return text


def fraction(rec: Mapping) -> float | None:
    try:
        done, total = float(rec.get("done") or 0.0), float(rec.get("total") or 0.0)
    except (TypeError, ValueError):
        return None
    if total <= 0:
        return None
    return max(0.0, min(1.0, done / total))


# ============================================================================================ ETA estimators
class RateEta:
    """Progress over the last ``window_s`` of (time, done) samples: the rate, and the ETA of what is left. No
    estimate before ``min_s`` seconds and ``min_done`` units of progress; "rough" (~) before ``sure_done`` units."""

    def __init__(self, window_s: float = 900.0, min_s: float = 20.0, min_done: float = 1.0,
                 sure_done: float | None = None, now: float | None = None, start: float = 0.0):
        self.window_s = float(window_s)
        self.min_s = float(min_s)
        self.min_done = float(min_done)
        self.sure_done = sure_done
        self.samples: deque = deque()
        self.first = None
        self.add(start, now)

    def add(self, done: float, now: float | None = None) -> None:
        t = time.time() if now is None else float(now)
        done = float(done)
        if self.samples and done < self.samples[-1][1]:          # the counter went back: start again
            self.samples.clear()
            self.first = None
        if self.first is None:
            self.first = (t, done)
        if self.samples and done == self.samples[-1][1]:
            return
        self.samples.append((t, done))
        while len(self.samples) > 2 and t - self.samples[1][0] > self.window_s:
            self.samples.popleft()

    def rate(self, now: float | None = None) -> float | None:
        """Units per second, or None while there is too little data."""
        if self.first is None or len(self.samples) < 2:
            return None
        (t0, d0), (t1, d1) = self.samples[0], self.samples[-1]
        if d1 - self.first[1] < self.min_done or t1 - self.first[0] < self.min_s or t1 <= t0 or d1 <= d0:
            return None
        return (d1 - d0) / (t1 - t0)

    def eta(self, done: float, total: float | None, now: float | None = None) -> tuple[float | None, str, bool]:
        """(seconds left, how it was made, rough)."""
        if not total:
            return None, "", False
        r = self.rate(now)
        if r is None:
            return None, ESTIMATING, False
        progressed = self.samples[-1][1] - (self.first[1] if self.first else 0.0)
        rough = self.sure_done is not None and progressed < self.sure_done
        return max(0.0, (float(total) - float(done)) / r), "rate over the last minutes", rough


class BatchEta:
    """The ETA of a batch from the molecules this call has finished, each weighted by its expected cost
    (``weights``: id -> cost, e.g. the CREST cost model's atoms^p x (1 + rotors)^r; 1 each without), so that the
    largest molecules, which the lanes start first, do not make the rest look slow. Before ``min_items`` have
    finished and ``min_s`` has passed, ``prior_rate`` (molecules/s of the earlier calls of this run folder, from its
    telemetry) gives a rough one; else "estimating...". Fewer than ``sure_items`` finished: rough (~)."""

    def __init__(self, todo: Sequence[str], weights: Mapping[str, float] | None = None, *,
                 prior_rate: float | None = None, prior_note: str = "", min_items: int = 3, min_s: float = 60.0,
                 sure_items: int = 10, now: float | None = None):
        self.t0 = time.time() if now is None else float(now)
        self.weights = {str(i): max(1e-9, float((weights or {}).get(i, 1.0) or 1.0)) for i in todo}
        self.left = dict(self.weights)
        self.done_w = 0.0
        self.n_done = 0
        self.prior_rate = prior_rate if prior_rate and prior_rate > 0 else None
        self.prior_note = prior_note
        self.min_items, self.min_s, self.sure_items = int(min_items), float(min_s), int(sure_items)
        self.weighted = bool(weights) and len({round(v, 9) for v in self.weights.values()}) > 1

    def finished(self, item: str, now: float | None = None) -> None:
        w = self.left.pop(str(item), None)
        if w is None:
            return
        self.done_w += w
        self.n_done += 1

    def forget(self, items: Iterable[str]) -> None:
        """Molecules that will not finish here (handed to another machine)."""
        for i in items:
            self.left.pop(str(i), None)

    def rate(self, now: float | None = None) -> float | None:
        """Molecules per second finished by this call (None before any)."""
        t = (time.time() if now is None else float(now)) - self.t0
        if self.n_done < 1 or t <= 0:
            return None
        return self.n_done / t

    def estimate(self, now: float | None = None) -> tuple[float | None, str, bool]:
        """(seconds left, how it was made, rough)."""
        t = (time.time() if now is None else float(now)) - self.t0
        n_left = len(self.left)
        if n_left == 0:
            return 0.0, "", False
        if self.n_done >= self.min_items and t >= self.min_s and self.done_w > 0:
            per_w = t / self.done_w
            note = (f"from {self.n_done} molecules"
                    + (", weighted by the CREST cost model" if self.weighted else ""))
            return sum(self.left.values()) * per_w, note, self.n_done < self.sure_items
        if self.prior_rate:
            return n_left / self.prior_rate, self.prior_note or "from the earlier parts of this run", True
        return None, ESTIMATING, False


class BatchProgress:
    """A batch's record, kept from its ``progress(i, n, stage, mol_id)`` callback (``chem.jobs.run_resumable``):
    the molecules done, the ones running now with their stage and since when (``items``), the rate and the ETA
    (``BatchEta``). ``expected(mol_id, stage)``: seconds a stage is expected to take (the CREST cost model), or None.
    ``wrap(progress)`` returns a callback that does this and then calls ``progress``."""

    MAX_ITEMS = 16

    def __init__(self, writer: Writer, eta: BatchEta, total: int, done_before: int = 0,
                 expected: Callable[[str, str], float | None] | None = None):
        self.writer = writer
        self.eta = eta
        self.total = int(total)
        self.done = int(done_before)
        self.items: dict[str, dict] = {}
        self.expected = expected
        self._update()

    def __call__(self, i: int, n: int, stage: str, mol_id: str) -> None:
        try:
            now = time.time()
            if n:
                self.total = int(n)
            if stage in ("ok", "failed"):
                self.items.pop(mol_id, None)
                self.eta.finished(mol_id, now)
                self.done = max(self.done, int(i))
            elif stage in ("cancelled", "queued"):
                self.items.pop(mol_id, None)
            else:
                item = self.items.get(mol_id)
                if item is None or item.get("stage") != stage:
                    item = {"stage": stage, "since": round(now, 1)}
                    exp = self.expected(mol_id, stage) if self.expected is not None else None
                    if exp:
                        item["expected_s"] = round(float(exp), 1)
                    if len(self.items) < self.MAX_ITEMS or mol_id in self.items:
                        self.items[mol_id] = item
            self._update(now)
        except Exception:  # noqa: BLE001, S110 - progress must never stop a batch
            pass

    def _update(self, now: float | None = None) -> None:
        eta_s, note, rough = self.eta.estimate(now)
        rate = self.eta.rate(now)
        self.writer.set_eta(eta_s if self.items or self.done < self.total else None, note, rough)
        if len(self.items) == 1:
            (mol, item), = self.items.items()
            stage = f"{mol}: {item['stage']}"
        else:
            stage = f"{len(self.items)} molecules running" if self.items else ""
        self.writer.update(done=self.done, total=self.total, stage=stage, items=dict(self.items),
                           rate=None if rate is None else round(rate * 3600.0, 3), rate_unit="molecules/h")

    def wrap(self, progress: Callable[[int, int, str, str], None]) -> Callable[[int, int, str, str], None]:
        def both(i: int, n: int, stage: str, mol_id: str) -> None:
            self(i, n, stage, mol_id)
            progress(i, n, stage, mol_id)

        return both

    def finish(self, state: str, error: str = "", message: str = "", done: int | None = None) -> None:
        if done is not None:
            self.done = int(done)
        self.writer.finish(state, error=error, message=message, done=self.done, total=self.total, items={},
                           stage="")


class CountProgress:
    """A job counted in units (frames, benchmark variants): ``step(done)`` writes the count with the rate over the
    last minutes and the ETA (``RateEta``). ``rate_scale``: units per second -> the record's ``rate_unit`` (60 for
    "frames/min"; 0: no rate shown)."""

    def __init__(self, writer: Writer, total: float | None, done: float = 0.0, *, rate_scale: float = 60.0,
                 min_s: float = 20.0, sure: float | None = None):
        self.writer = writer
        self.total = total
        self.done = float(done)
        self.rate_scale = float(rate_scale)
        self.meter = RateEta(min_s=min_s, sure_done=sure, start=self.done)

    def step(self, done: float, stage: str | None = None, **fields) -> None:
        try:
            self.done = float(done)
            self.meter.add(self.done)
            eta_s, note, rough = self.meter.eta(self.done, self.total)
            self.writer.set_eta(eta_s, note, rough)
            r = self.meter.rate()
            if stage is not None:
                fields["stage"] = stage
            self.writer.update(done=self.done, total=self.total,
                               rate=None if (r is None or not self.rate_scale) else round(r * self.rate_scale, 3),
                               **fields)
        except Exception:  # noqa: BLE001, S110 - progress must never stop a job
            pass


# ============================================================================================ writing
def write_atomic(path: str | Path, data: Mapping) -> bool:
    """Write JSON through a temporary file and a rename, so a reader (or SyncThing) never sees half of it. Never
    raises: a record that cannot be written is skipped (the job goes on)."""
    path = Path(path)
    try:
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_name(path.name + f".{os.getpid()}.{threading.get_ident()}.tmp")
        tmp.write_text(json.dumps(dict(data), indent=1, default=str) + "\n", encoding="utf-8")
    except OSError:
        return False
    for attempt in range(20):
        try:
            os.replace(tmp, path)
            return True
        except PermissionError:          # Windows: a reader has the file open for a moment
            if attempt == 19:
                break
            time.sleep(0.05)
        except OSError:
            break
    with contextlib.suppress(OSError):
        tmp.unlink()
    return False


class Writer:
    """A job's progress record (module docstring), written at most every ``every_s`` seconds (state changes and
    ``force`` at once) and rewritten every ``heartbeat_s`` by a daemon thread while the job lives (``start``), so a
    reader can tell a long step from a dead process. As a context manager: started on entry; an exception ends the
    record "failed" with its message (Ctrl+C: "stopped"), a clean exit "done" unless ``finish`` was called.

    Never raises from ``update`` or ``finish``: progress must not end a job."""

    def __init__(self, path: str | Path, kind: str, *, name: str = "", unit: str = "", total: float | None = None,
                 done: float = 0.0, rate_unit: str = "", stage: str = "", every_s: float = WRITE_EVERY_S,
                 heartbeat_s: float = HEARTBEAT_S, extra: Mapping | None = None):
        self.path = Path(path)
        self.every_s = float(every_s)
        self.heartbeat_s = float(heartbeat_s)
        now = time.time()
        self.record: dict = {"schema": SCHEMA, "kind": kind, "name": name or self.path.parent.name,
                             "state": "running", "stage": stage, "done": done, "total": total, "unit": unit,
                             "rate": None, "rate_unit": rate_unit, "eta_s": None, "eta_text": "",
                             "eta_note": ESTIMATING if total else "", "started": now_iso(now),
                             "updated": now_iso(now), "heartbeat": now, "heartbeat_s": self.heartbeat_s,
                             "pid": os.getpid(), "host": machine_name(), "message": "", "error": ""}
        if extra:
            self.record.update(extra)
        self._lock = threading.Lock()
        self._last = 0.0
        self._dirty = False
        self._stop = threading.Event()
        self._thread: threading.Thread | None = None
        self.finished = False

    # ------------------------------------------------------------------ writing
    def _write(self) -> None:
        now = time.time()
        self.record["updated"] = now_iso(now)
        self.record["heartbeat"] = now
        write_atomic(self.path, self.record)
        self._last = now
        self._dirty = False

    def update(self, force: bool = False, **fields) -> None:
        """Merge ``fields`` into the record and write it when due."""
        try:
            with self._lock:
                if self.finished:
                    return
                state_changed = "state" in fields and fields["state"] != self.record.get("state")
                self.record.update(fields)
                self._dirty = True
                if force or state_changed or time.time() - self._last >= self.every_s:
                    self._write()
        except Exception:  # noqa: BLE001, S110 - never fatal for the job
            pass

    def set_eta(self, eta_s: float | None, note: str = "", rough: bool = False) -> None:
        """Set ``eta_s``/``eta_text``/``eta_note`` (not written until the next ``update``)."""
        self.record["eta_s"] = None if eta_s is None else round(float(eta_s), 1)
        self.record["eta_text"] = format_eta(eta_s, rough) if eta_s is not None else ""
        self.record["eta_note"] = note if eta_s is not None else (note or ESTIMATING)

    def finish(self, state: str = "done", error: str = "", message: str = "", **fields) -> None:
        try:
            with self._lock:
                if self.finished:
                    return
                self.record.update(fields)
                self.record.update(state=state, error=(error or "").splitlines()[0][:500] if error else "",
                                   message=message or self.record.get("message", ""), eta_s=None, eta_text="",
                                   eta_note="", rate=self.record.get("rate"))
                self.finished = True
                self._write()
        except Exception:  # noqa: BLE001, S110 - never fatal for the job
            pass
        finally:
            self._stop.set()

    # ------------------------------------------------------------------ the heartbeat
    def start(self) -> Writer:
        """Write the first record and start the heartbeat thread."""
        with self._lock:
            self._write()
        if self.heartbeat_s > 0 and self._thread is None:
            self._thread = threading.Thread(target=self._beat, name=f"progress-{self.record['kind']}", daemon=True)
            self._thread.start()
        return self

    def _beat(self) -> None:
        """Writes what ``update`` held back (throttled) once it is due, and the heartbeat."""
        tick = max(0.2, min(self.every_s, self.heartbeat_s))
        while not self._stop.wait(tick):
            try:
                with self._lock:
                    if self.finished:
                        return
                    since = time.time() - self._last
                    if (self._dirty and since >= self.every_s) or since >= self.heartbeat_s:
                        self._write()
            except Exception:  # noqa: BLE001, S110 - a missed heartbeat is not worth an error
                pass

    def close(self) -> None:
        self._stop.set()

    def __enter__(self) -> Writer:
        return self.start()

    def __exit__(self, exc_type, exc, _tb) -> None:
        if not self.finished:
            if exc_type is None:
                self.finish("done")
            elif issubclass(exc_type, KeyboardInterrupt):
                self.finish("stopped", message="stopped (Ctrl+C or a signal)")
            else:
                self.finish("failed", error=f"{exc_type.__name__}: {exc}")
        self.close()


def loose_writer(kind: str, **kw) -> Writer:
    """A ``Writer`` for a job without a run folder (a benchmark), in this computer's log folder; finished records
    older than a week are removed on the way."""
    prune_loose()
    return Writer(loose_path(kind), kind, **kw)


def prune_loose(now: float | None = None) -> int:
    now = time.time() if now is None else now
    n = 0
    with contextlib.suppress(OSError):
        for p in local_dir().glob("*.json"):
            with contextlib.suppress(OSError):
                if now - p.stat().st_mtime > LOOSE_KEEP_S:
                    p.unlink()
                    n += 1
    return n


# ============================================================================================ reading
READ_TRIES = 5              # Windows refuses a read in the instant the writer swaps the file
READ_WAIT_S = 0.02


def read_json(path: str | Path) -> dict | None:
    """The dictionary in a JSON file, or None. A file that another process is just replacing is tried again: on Windows that read
    fails with a PermissionError, and a running job would drop out of the Jobs dock until the next look."""
    for attempt in range(READ_TRIES):
        try:
            data = json.loads(Path(path).read_text(encoding="utf-8-sig"))
        except PermissionError:
            if attempt + 1 < READ_TRIES:
                time.sleep(READ_WAIT_S)
        except (OSError, ValueError):
            return None
        else:
            return data if isinstance(data, dict) else None
    return None


def normalize(rec: Mapping, path: str | Path | None = None) -> dict:
    """A record with the shared fields filled in, also for an MD ``progress.json`` written before them."""
    out = dict(rec)
    kind = out.get("kind") or ("md" if ("ns_total" in out or "ns_done" in out) else "")
    if not kind and path is not None:
        m = re.match(r"progress\.(.+)\.json$", Path(path).name)
        kind = m.group(1) if m else ""
    out["kind"] = kind or "job"
    if kind == "md":
        out.setdefault("done", out.get("ns_done"))
        out.setdefault("total", out.get("ns_total"))
        out.setdefault("unit", "ns")
        if out.get("rate") is None and out.get("ns_per_day"):
            out["rate"], out["rate_unit"] = out.get("ns_per_day"), "ns/day"
        out.setdefault("host", out.get("machine"))
        out.setdefault("pid", out.get("supervisor_pid"))
        if out.get("part"):            # MD's "stage" is the stage of the part ("nvt"): show both
            out["stage"] = f"{out['part']}" + (f": {out['stage']}" if out.get("stage") else "")
        if out.get("eta_s") is None and not out.get("eta_text"):
            out.setdefault("eta_note", ESTIMATING if out.get("state") in RUNNING else "")
    out.setdefault("state", "unknown")
    out.setdefault("name", Path(path).parent.name if path is not None else "")
    if path is not None:
        out["file"] = str(path)
    return out


def read(path: str | Path) -> dict | None:
    """The record of a progress file (``normalize``d), or None when there is none or it cannot be read."""
    rec = read_json(path)
    return normalize(rec, path) if rec is not None else None


def read_folder(folder: str | Path) -> list[dict]:
    """Every progress record of a folder: ``progress.json`` first, then ``progress.<kind>.json``."""
    folder = Path(folder)
    out = []
    for p in sorted(folder.glob("progress*.json"), key=lambda p: (p.name != FILE, p.name)):
        if p.name == FILE or re.match(r"progress\.[\w-]+\.json$", p.name):
            rec = read(p)
            if rec is not None:
                out.append(rec)
    return out


def stale_after(rec: Mapping) -> float:
    try:
        beat = float(rec.get("heartbeat_s") or 0.0)
    except (TypeError, ValueError):
        beat = 0.0
    return max(STALE_MIN_S, 5.0 * beat)


def pid_alive(pid) -> bool | None:
    """True / False for a pid on this computer; None when it cannot be told (no psutil)."""
    try:
        pid = int(pid)
    except (TypeError, ValueError):
        return None
    if pid <= 0:
        return None
    try:
        import psutil
    except ImportError:
        return None
    try:
        return psutil.Process(pid).status() != psutil.STATUS_ZOMBIE
    except Exception:  # noqa: BLE001 - gone, or not ours to see
        return False


def judge(rec: Mapping, now: float | None = None, here: str | None = None,
          alive: Callable[[object], bool | None] = pid_alive) -> tuple[str, str]:
    """What a reader should show: (state, reason). A running record whose heartbeat is older than ``stale_after``
    is "stalled"; one written on this computer by a process that is gone is "stopped"."""
    now = time.time() if now is None else now
    state = str(rec.get("state") or "unknown")
    if state not in RUNNING:
        return state, str(rec.get("error") or "")
    here = machine_name() if here is None else here
    host = rec.get("host")
    if host and host == here and rec.get("pid") is not None:
        ok = alive(rec.get("pid"))
        if ok is False:
            return "stopped", "its process is no longer running (closed, crashed or the computer restarted)"
    try:
        beat = float(rec.get("heartbeat") or 0.0)
    except (TypeError, ValueError):
        beat = 0.0
    if beat and now - beat > stale_after(rec):
        return "stalled", f"no update for {format_eta(now - beat).lstrip('~')}"
    return state, ""


# ============================================================================================ run_status.txt
@dataclass
class ChainStatus:
    """A command chain's ``run_status.txt``: "start [name] TIME ..." and "exit [name] TIME CODE" lines (either order
    of time and code; the code may be missing)."""

    started: str = ""
    ended: str = ""
    code: int | None = None
    has_exit: bool = False
    starts: int = 0


_TIME = re.compile(r"^\d{4}-\d{2}-\d{2}T\d{2}:\d{2}(:\d{2})?")


def read_run_status(path: str | Path) -> ChainStatus | None:
    try:
        text = Path(path).read_text(encoding="utf-8-sig", errors="replace")
    except OSError:
        return None
    st = ChainStatus()
    for line in text.splitlines():
        words = line.strip().lstrip("﻿").split()
        if not words or words[0].lower() not in ("start", "exit"):
            continue
        stamp = next((w for w in words[1:] if _TIME.match(w)), "")
        if words[0].lower() == "start":
            st = ChainStatus(started=stamp, starts=st.starts + 1)       # a restart: the newest start counts
        else:
            code = next((w for w in words[1:] if re.fullmatch(r"-?\d+", w)), None)
            st.has_exit, st.ended, st.code = True, stamp, int(code) if code is not None else None
    return st if st.starts or st.has_exit else None


def _iso_epoch(text: str) -> float | None:
    if not text:
        return None
    t = text.strip()
    m = re.match(r"(.*[T ]\d{2}:\d{2}(:\d{2})?)([+-]\d{2})(\d{2})$", t)
    if m:                                          # -0500 -> -05:00 (Python 3.11 reads both, older ones not)
        t = f"{m.group(1)}{m.group(3)}:{m.group(4)}"
    try:
        return datetime.fromisoformat(t).timestamp()
    except ValueError:
        return None


# ============================================================================================ runs started elsewhere
@dataclass
class Found:
    """A run found outside the app's own queue: from its folder's progress record(s), a chain's run_status.txt or a
    worker's job list. ``state`` is what to show (``judge``)."""

    key: str                       # unique: the record's path, or "worker:<machine>:<job id>"
    folder: str = ""
    kind: str = "job"
    name: str = ""
    state: str = "unknown"
    reason: str = ""
    machine: str = ""
    source: str = "file"           # "file" | "run_status" | "jobs" | "worker"
    done: float | None = None
    total: float | None = None
    unit: str = ""
    text: str = ""                 # progress_text
    eta_text: str = ""
    stage: str = ""
    updated: float = 0.0           # Unix time of the newest information
    pid: int | None = None
    stages: list = field(default_factory=list)
    remote_id: str = ""
    record: dict = field(default_factory=dict, repr=False)

    @property
    def fraction(self) -> float | None:
        return fraction({"done": self.done, "total": self.total})

    @property
    def live(self) -> bool:
        return self.state in RUNNING or self.state == "stalled"

    def to_dict(self) -> dict:
        d = asdict(self)
        d.pop("record", None)
        return d


def _found_from_record(rec: dict, now: float, here: str) -> Found:
    state, reason = judge(rec, now, here)
    try:
        updated = float(rec.get("heartbeat") or 0.0) or (_iso_epoch(str(rec.get("updated") or "")) or 0.0)
    except (TypeError, ValueError):
        updated = 0.0
    shown = {**rec, "state": state}
    return Found(key=str(rec.get("file") or ""), folder=str(Path(rec.get("file") or ".").parent), kind=rec["kind"],
                 name=str(rec.get("name") or ""), state=state, reason=reason or str(rec.get("error") or ""),
                 machine=str(rec.get("host") or ""), done=rec.get("done"), total=rec.get("total"),
                 unit=str(rec.get("unit") or ""), text=progress_text(shown), eta_text=str(rec.get("eta_text") or ""),
                 stage=str(rec.get("stage") or ""), updated=updated, pid=rec.get("pid"),
                 stages=list(rec.get("stages") or []), record=rec)


def _newest_mtime(folder: Path, names: Iterable[str]) -> float:
    best = 0.0
    for n in names:
        with contextlib.suppress(OSError):
            best = max(best, (folder / n).stat().st_mtime)
    return best


def _from_run_status(folder: Path, names: set[str], now: float, quiet_s: float) -> Found | None:
    st = read_run_status(folder / RUN_STATUS)
    if st is None:
        return None
    logs = [n for n in names if n.endswith((".log", ".out", ".err", ".txt", ".json"))]
    newest = _newest_mtime(folder, logs)
    f = Found(key=str(folder / RUN_STATUS), folder=str(folder), kind="chain", name=folder.name, source="run_status",
              updated=newest or (_iso_epoch(st.ended or st.started) or 0.0))
    if st.has_exit:
        f.updated = _iso_epoch(st.ended) or f.updated
        if st.code == 0:
            f.state = "done"
        elif st.code is None:
            f.state, f.reason = "ended", "the exit code was not recorded"
        else:
            f.state, f.reason = "failed", f"exit code {st.code}"
    else:
        f.state = "running" if newest and now - newest < quiet_s else "stalled"
        if f.state == "stalled":
            f.reason = "started, no exit line, and no file in the folder changed for " + (
                format_eta(now - newest) if newest else "a long time")
    f.text = {"done": "finished", "failed": "failed", "ended": "ended"}.get(f.state, "started " + st.started[:16])
    return f


def _from_job_table(folder: Path, now: float) -> Found | None:
    """A batch folder written before progress records (or by an older QuantaBench) that a process holds."""
    try:
        from .chem import jobs as jobs_mod

        st = jobs_mod.open_run(folder)
    except Exception:  # noqa: BLE001 - a table being written, an older schema: nothing to show
        return None
    state = "running" if st.active else ("stopped" if st.interrupted else "ended")
    rec = {"kind": "batch", "state": state, "done": st.finished, "total": st.total, "unit": "molecules"}
    return Found(key=str(folder / "jobs.sqlite"), folder=str(folder), kind="batch", name=folder.name, state=state,
                 reason="" if st.active else ("its process is gone; quantabench-cli build --resume continues it"
                                              if st.interrupted else ""),
                 source="jobs", done=st.finished, total=st.total, unit="molecules",
                 text=progress_text(rec), updated=_newest_mtime(folder, ("jobs.sqlite", "jobs.sqlite-wal")),
                 record=rec)


def _md_end(f: Found, folder: Path) -> None:
    """An MD record whose supervisor is gone: what its ``run.json`` says the run ended as (a supervisor that failed
    before its first segment leaves progress.json "running")."""
    run = read_json(folder / "run.json") or {}
    state = run.get("state")
    if state in ("done", "failed", "paused", "stopped"):
        segs = run.get("segments") or []
        err = (segs[-1].get("error") if segs and isinstance(segs[-1], dict) else "") or ""
        f.state = state
        f.reason = err if state == "failed" else ("md resume continues it" if state in ("paused", "stopped") else "")
        f.text = progress_text({**f.record, "state": state})


SKIP_DIRS = {"__pycache__", "figures", "frames", "logs", "Logs"}


def scan(roots: Iterable[str | Path], *, max_depth: int = 3, max_dirs: int = 4000, time_budget_s: float = 4.0,
         recent_s: float = 24 * 3600.0, quiet_s: float = 1800.0, now: float | None = None, here: str | None = None,
         skip: Iterable[str | Path] = (), loose: bool = True) -> list[Found]:
    """Runs under ``roots`` (the output folder, the Runs folder) and in this computer's loose records: every
    progress record, a chain's ``run_status.txt`` where no record says more, and a batch folder whose job table a
    process holds (``jobs.lock``) but that has no record. Read-only. A run that has ended, or stalled, is listed
    for ``recent_s`` after its last update; a running one always. ``skip``: folders the caller follows itself.

    The walk stops at run folders (``run.json`` or ``jobs.sqlite``: their subfolders are per-molecule files), skips
    hidden folders, goes ``max_depth`` levels down and gives up after ``max_dirs`` folders or ``time_budget_s``."""
    now = time.time() if now is None else now
    here = machine_name() if here is None else here
    skipped = {os.path.normcase(os.path.abspath(str(p))) for p in skip}
    t_end = time.monotonic() + time_budget_s
    out: dict[str, Found] = {}
    seen_dirs = 0
    todo: deque = deque((Path(r), 0) for r in roots if r and Path(r).is_dir())

    def keep(f: Found) -> bool:          # a stalled run is shown as long as an ended one (a chain left days ago: not)
        return f.state in RUNNING or bool(f.updated and now - f.updated < recent_s)

    while todo and seen_dirs < max_dirs and time.monotonic() < t_end:
        folder, depth = todo.popleft()
        seen_dirs += 1
        try:
            with os.scandir(folder) as it:
                entries = [(e.name, e.is_dir(follow_symlinks=False)) for e in it]
        except OSError:
            continue
        names = {n for n, d in entries if not d}
        mine = os.path.normcase(os.path.abspath(str(folder))) in skipped
        records = sorted(n for n in names if n == FILE or re.match(r"progress\.[\w-]+\.json$", n))
        found_here: list[Found] = []
        if not mine:
            for n in records:
                rec = read(folder / n)
                if rec is not None:
                    found_here.append(_found_from_record(rec, now, here))
            if found_here and found_here[0].kind == "md" and found_here[0].state in ("stalled", "stopped") \
                    and "run.json" in names:
                _md_end(found_here[0], folder)
            chain = _from_run_status(folder, names, now, quiet_s) if RUN_STATUS in names else None
            if chain is not None:
                if found_here:          # the record says more; the chain's exit line tells a dead run's end
                    main = found_here[0]
                    if main.state in ("stalled", "stopped") and chain.state in ("done", "failed", "ended"):
                        main.state, main.reason = chain.state, chain.reason or main.reason
                        main.text = progress_text({**main.record, "state": chain.state})
                else:
                    found_here.append(chain)
            if not records and "jobs.sqlite" in names and "jobs.lock" in names:
                job = _from_job_table(folder, now)
                if job is not None:
                    found_here.append(job)
        for f in found_here:
            if keep(f):
                out[f.key] = f
        if depth >= max_depth or "run.json" in names or "jobs.sqlite" in names:
            continue
        for n, is_dir in entries:
            if is_dir and not n.startswith((".", "_")) and n not in SKIP_DIRS:
                todo.append((folder / n, depth + 1))
    if loose:
        with contextlib.suppress(OSError):
            for p in sorted(local_dir().glob("*.json")):
                rec = read(p)
                if rec is None:
                    continue
                f = _found_from_record(rec, now, here)
                f.folder = ""
                if keep(f):
                    out[f.key] = f
    return sorted(out.values(), key=lambda f: (not f.live, -f.updated))


# ============================================================================================ workers' jobs
WORKER_STATES = {"queued": "queued", "running": "running", "paused": "paused", "done": "done", "failed": "failed",
                 "cancelled": "cancelled", "interrupted": "interrupted"}


def found_from_worker_job(machine: str, job: Mapping, now: float | None = None) -> Found:
    """A worker's job (``GET /v1/jobs``: state, counts, progress) as a ``Found``."""
    now = time.time() if now is None else now
    counts = job.get("counts") or {}
    total = sum(int(v) for k, v in counts.items() if k != "moved" and isinstance(v, (int, float))) or \
        int(job.get("n_inputs") or 0) or None
    done = int(counts.get("ok", 0)) + int(counts.get("failed", 0))
    prog = job.get("progress") or {}
    state = WORKER_STATES.get(str(job.get("state") or ""), str(job.get("state") or "unknown"))
    stage = f"{prog.get('molecule')}: {prog.get('stage')}" if prog.get("molecule") and state == "running" else ""
    rec = {"kind": "batch", "state": state, "done": done, "total": total, "unit": "molecules"}
    live = job.get("progress_record") if isinstance(job.get("progress_record"), dict) else None
    if live and state == "running":       # the worker's own record (rate, ETA, molecules running): JOBS-PROGRESS-1
        rec.update({k: live.get(k) for k in ("rate", "rate_unit", "eta_text", "eta_note", "items")})
        stage = str(live.get("stage") or stage)
    updated = _iso_epoch(str(job.get("finished") or job.get("started") or job.get("created") or "")) or 0.0
    if state in RUNNING:
        updated = now
    return Found(key=f"worker:{machine}:{job.get('id')}", folder=str(job.get("run_folder") or ""), kind="batch",
                 name=str(job.get("label") or job.get("id") or ""), state=state, reason=str(job.get("error") or ""),
                 machine=machine, source="worker", done=done, total=total, unit="molecules",
                 text=progress_text(rec), eta_text=str(rec.get("eta_text") or ""), stage=stage, updated=updated,
                 remote_id=str(job.get("id") or ""), record=rec)


def poll_workers(token: str | None = None, timeout: float = 2.5, recent_s: float = 24 * 3600.0,
                 now: float | None = None) -> tuple[list[Found], dict[str, str]]:
    """Every reachable worker's jobs that run, wait or ended within ``recent_s`` (``dist.client``), and
    {machine: why} for the workers that did not answer. Network calls: run it off the GUI thread."""
    from .dist import client

    now = time.time() if now is None else now
    if token is None:
        from . import settings as settings_mod

        token = settings_mod.load().dist.worker_token
    refs = client.discover(token=token, timeout=timeout)
    out: list[Found] = []
    errors: dict[str, str] = {}
    for name, ref in refs.items():
        if ref.info is None:
            errors[name] = ref.error or "no answer"
            continue
        machine = str(ref.info.get("name") or name)
        try:
            jobs = client.WorkerClient(ref.url, token, timeout).jobs()
        except Exception as exc:  # noqa: BLE001 - one worker's error must not hide the others
            errors[name] = str(exc).splitlines()[0] if str(exc) else type(exc).__name__
            continue
        for job in jobs or []:
            f = found_from_worker_job(machine, job, now)
            if f.live or f.state == "queued" or (f.updated and now - f.updated < recent_s):
                out.append(f)
    return out, errors


def merge_found(folders: Sequence[Found], workers: Sequence[Found]) -> list[Found]:
    """Folder records and worker jobs as one list: a worker job whose run folder was also found (synced here)
    keeps the worker's state and takes the folder's path and record (stages, ETA)."""
    by_name: dict[str, Found] = {}
    for f in folders:
        if f.kind == "batch" and f.folder:
            by_name.setdefault(Path(f.folder).name, f)
    used: set[str] = set()
    out: list[Found] = []
    for w in workers:
        f = by_name.get(Path(w.folder).name) if w.folder else None
        if f is not None:
            used.add(f.key)
            w.folder = f.folder
            if f.state in RUNNING and w.state in RUNNING:
                w.text, w.eta_text, w.stages, w.stage = f.text, f.eta_text, f.stages, f.stage or w.stage
        out.append(w)
    out += [f for f in folders if f.key not in used]
    return sorted(out, key=lambda f: (not f.live, f.state != "queued", -f.updated))


# ============================================================================================ command line
def _main(argv: Sequence[str] | None = None) -> int:
    import argparse

    ap = argparse.ArgumentParser(prog="python -m quantabench.job_progress",
                                 description="Show the progress records of run folders (and the folders under them)")
    ap.add_argument("folders", nargs="+")
    ap.add_argument("--depth", type=int, default=3)
    ap.add_argument("--hours", type=float, default=24.0, help="finished runs updated within this many hours")
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args(argv)
    found = scan(args.folders, max_depth=args.depth, recent_s=args.hours * 3600.0, loose=False)
    if args.json:
        print(json.dumps([f.to_dict() for f in found], indent=1, default=str))
        return 0
    for f in found:
        print(f"{f.name} [{KIND_LABELS.get(f.kind, f.kind)}] {f.state}{' on ' + f.machine if f.machine else ''}: "
              f"{f.text}" + (f" ({f.reason})" if f.reason else "") + (f"  {f.folder}" if f.folder else ""))
    if not found:
        print("No runs found.")
    return 0


if __name__ == "__main__":
    sys.exit(_main())
