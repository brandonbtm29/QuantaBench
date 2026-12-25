"""The run queue (RUN-QUEUE-1): MD run folders worked through one after another on one computer, with the window closed.

    add(["runs/ether_r1", "runs/ether_r2"])          # this computer's queue
    start()                                          # a process of its own; it goes on when the window closes
    overview()                                       # what the Run queue dock and ``md queue`` show

Each computer has one queue, a folder ``run_queue/<computer>`` in the settings folder. When computers share the settings folder
(SyncThing, a network drive), each of them can look at the others' queues and change them. Two files, so that nothing is written from
two sides:

* ``queue.json``: what is wanted. The runs in their order, whether the queue is paused, what to do after a failed run. Written by the
  window and by ``md queue``, on whatever computer; never by the queue's own process.
* ``state.json``: what happened. The run that goes on now, and per run when it started and ended and how it came out. Written only by the
  queue's process (``Worker``), on the computer the queue belongs to.

A run is an ordinary run folder (``md setup``, Simulate's **Write**), started as ``md run`` starts it, or ``md resume`` when it has a
checkpoint. After a run its analysis is made (``simulate.ANALYSES``: ``md surface-tension`` for a slab, ``md bulk-properties`` for a bulk
liquid). One MD run at a time: the queue waits while another one goes on this computer, started from the window or a campaign.

* **Pause**: the current run finishes and no other starts. **Pause now** also asks the current run to stop at its next pause point.
  **Resume** goes on, with a paused run first where it stands in the list.
* A run that somebody pauses by itself (Jobs dock, ``md pause``) holds the queue until Resume: it is not started again behind their back.
* A run that ends without finishing (the computer was switched off) is resumed, up to ``MAX_STARTS`` times. One that fails or blows up is
  not: the next run starts, or the queue holds when ``on_failure`` is "stop".

Folders are kept with ``~`` for the home folder (``settings.portable``), so that a queue made on one computer finds them on another.
"""

from __future__ import annotations

import contextlib
import json
import os
import re
import subprocess
import sys
import time
import uuid
from collections.abc import Callable, Iterable, Mapping
from dataclasses import asdict, dataclass, field, fields
from pathlib import Path

from . import sim

FOLDER = "run_queue"
QUEUE_FILE, STATE_FILE, LOG_FILE, OUT_FILE = "queue.json", "state.json", "queue.log", "queue.out"
SCHEMA = 1
MAX_STARTS = 6              # a run that keeps ending without finishing or failing is given up after this many starts
QUICK_S = 180.0             # ... and after two starts that ended within this time
POLL_S = 10.0               # how often the queue's process looks at the run, and at queue.json
BEAT_S = 30.0               # how often it writes state.json while nothing changes
STALE_S = 300.0             # another computer's process is taken for gone when its state.json is older than this
FREE_CHECKS = 2             # looks that must find no other MD run before the next one starts
ON_FAILURE = ("continue", "stop")
#: what a run in the queue can be; "missing": its folder is not here
STATES = ("waiting", "running", "paused", "done", "failed", "missing")
FINISHED = ("done", "failed")


class QueueError(ValueError):
    """What was asked cannot be done; the text says why."""


# ------------------------------------------------------------------------------------------------ the two files
@dataclass
class Entry:
    """One run of the queue."""

    folder: str                        # portable: "~/..." under the home folder
    id: str = field(default_factory=lambda: uuid.uuid4().hex[:8])
    variant: str = ""                  # the engine variant ("" = ``md run`` chooses)
    priority: str = ""                 # ("" = the settings')
    analyze: bool = True               # make the run's analysis when it is done
    code: str = ""                     # a folder with a frozen ``quantabench`` to run with, or ""
    added: str = ""
    added_from: str = ""

    @property
    def path(self) -> Path:
        return Path(self.folder).expanduser()

    @property
    def name(self) -> str:
        return re.split(r"[\\/]", self.folder.rstrip("\\/"))[-1]


@dataclass
class Queue:
    """``queue.json``."""

    machine: str
    runs: list[Entry] = field(default_factory=list)
    paused: bool = False
    changed: str = ""                  # who paused or resumed it last, and when
    resumes: int = 0                   # counts Resume; one after a hold lets the queue go on (``Worker``)
    on_failure: str = "continue"

    def entry(self, key: str) -> Entry:
        """The run with this id, folder name, or number in the list (1 is the first)."""
        key = str(key).strip()
        for e in self.runs:
            if e.id == key:
                return e
        named = [e for e in self.runs if e.name == Path(key).name]
        if len(named) == 1:
            return named[0]
        if len(named) > 1:
            raise QueueError(f"{len(named)} runs in the queue are called {key}: use the id ({', '.join(e.id for e in named)})")
        if key.isdigit() and 1 <= int(key) <= len(self.runs):
            return self.runs[int(key) - 1]
        raise QueueError(f"no run {key} in the queue")


def _pick(cls, d: Mapping):
    names = {f.name for f in fields(cls)}
    return {k: v for k, v in d.items() if k in names}


def machine_name() -> str:
    from . import supervisor as SV

    return SV.machine_name()


def _safe(machine: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]", "_", machine) or "computer"


def root() -> Path:
    from .. import settings

    return settings.settings_dir() / FOLDER


def queue_dir(machine: str | None = None) -> Path:
    return root() / _safe(machine or machine_name())


def machines() -> list[str]:
    """This computer, then every other one with a queue."""
    here = machine_name()
    out = [here]
    with contextlib.suppress(OSError):
        for p in sorted(root().iterdir()):
            if (p / QUEUE_FILE).is_file():
                name = str((sim.read_json(p / QUEUE_FILE) or {}).get("machine") or p.name)
                if name not in out and _safe(name) != _safe(here):
                    out.append(name)
    return out


def load(machine: str | None = None) -> Queue:
    machine = machine or machine_name()
    path = queue_dir(machine) / QUEUE_FILE
    if not path.is_file():
        return Queue(machine)
    d = None
    for _ in range(5):                 # another computer's copy, or the window, may be replacing it
        d = sim.read_json(path)
        if d is not None:
            break
        time.sleep(0.05)
    if not isinstance(d, dict):
        raise QueueError(f"{path} cannot be read")
    q = Queue(**{**_pick(Queue, d), "machine": machine, "runs": [Entry(**_pick(Entry, e)) for e in d.get("runs") or [] if e.get("folder")]})
    q.on_failure = q.on_failure if q.on_failure in ON_FAILURE else "continue"
    return q


def save(q: Queue) -> None:
    folder = queue_dir(q.machine)
    folder.mkdir(parents=True, exist_ok=True)
    sim.write_json_atomic(folder / QUEUE_FILE, {"schema": SCHEMA, **asdict(q)})


def load_state(machine: str | None = None) -> dict:
    d = sim.read_json(queue_dir(machine) / STATE_FILE)
    return d if isinstance(d, dict) else {}


def conflicts(machine: str | None = None) -> list[Path]:
    """SyncThing's copies of a file that two computers changed at the same time."""
    folder = queue_dir(machine)
    return sorted(folder.glob("*.sync-conflict-*")) if folder.is_dir() else []


# ------------------------------------------------------------------------------------------------ changing the queue
def _stamp() -> str:
    return f"{sim.now_iso()} on {machine_name()}"


def frozen_code(folder: Path) -> str:
    """The ``code`` folder beside the run, or beside its parent, when it holds a ``quantabench`` (a set of runs that stays on one version)."""
    for up in (folder, folder.parent, folder.parent.parent):
        if (up / "code" / "quantabench" / "__init__.py").is_file():
            return str(up / "code")
    return ""


def add(folders: Iterable[str | Path], machine: str | None = None, *, first: bool = False, variant: str = "", priority: str = "",
        analyze: bool = True, code: str | None = None) -> list[Entry]:
    """Put run folders at the end of the queue (``first``: before the runs that wait). ``code``: None looks for a frozen copy beside the
    runs (``frozen_code``), "" uses the QuantaBench that works the queue."""
    from .. import settings

    q = load(machine)
    state = load_state(q.machine)
    have = {settings.portable(e.path): e for e in q.runs}
    new = []
    for f in folders:
        path = Path(f).expanduser().resolve()
        if not sim.is_run_folder(path):
            raise QueueError(f"{path} is no run folder (no {sim.RUN_FILE})")
        key = settings.portable(path)
        old = have.get(key)
        if old is not None:
            if entry_state(old, state)["state"] not in FINISHED:
                raise QueueError(f"{path.name} is in the queue already")
            q.runs.remove(old)                      # queued again: its old line goes
        frozen = frozen_code(path) if code is None else code
        e = Entry(folder=key, variant=variant, priority=priority, analyze=analyze, code=settings.portable(frozen) if frozen else "",
                  added=sim.now_iso(), added_from=machine_name())
        have[key] = e
        new.append(e)
    at = len(q.runs)
    if first:
        at = next((i for i, e in enumerate(q.runs) if entry_state(e, state)["state"] not in FINISHED and not is_running(e, state, q.machine)), at)
    q.runs[at:at] = new
    save(q)
    return new


def remove(keys: Iterable[str], machine: str | None = None) -> list[Entry]:
    """Take runs off the list. Their folders stay as they are; the run that goes on now cannot be taken off."""
    q = load(machine)
    state = load_state(q.machine)
    gone = [q.entry(k) for k in keys]
    for e in gone:
        if is_running(e, state, q.machine):
            raise QueueError(f"{e.name} is running: pause the queue now first")
    q.runs = [e for e in q.runs if e not in gone]
    save(q)
    return gone


def move(key: str, to: int, machine: str | None = None) -> int:
    """Put a run at place ``to`` (1 is the top). A run cannot go above the one that runs now or the finished ones. Returns its place."""
    q = load(machine)
    state = load_state(q.machine)
    e = q.entry(key)

    def past(x: Entry) -> bool:
        return entry_state(x, state)["state"] in FINISHED or is_running(x, state, q.machine)

    if past(e):
        raise QueueError(f"{e.name} does not wait any more")
    rest = [x for x in q.runs if x is not e]
    floor = max((i + 1 for i, x in enumerate(rest) if past(x)), default=0)
    at = min(max(int(to) - 1, floor), len(rest))
    rest.insert(at, e)
    q.runs = rest
    save(q)
    return at + 1


def clear_finished(machine: str | None = None) -> int:
    q = load(machine)
    state = load_state(q.machine)
    keep = [e for e in q.runs if entry_state(e, state)["state"] not in FINISHED]
    n = len(q.runs) - len(keep)
    if n:
        q.runs = keep
        save(q)
    return n


def set_on_failure(what: str, machine: str | None = None) -> None:
    if what not in ON_FAILURE:
        raise QueueError(f"after a failed run: {' or '.join(ON_FAILURE)}, not {what!r}")
    q = load(machine)
    q.on_failure = what
    save(q)


def retry(key: str, machine: str | None = None) -> Entry:
    """Let a failed run wait again. A run that blew up cannot go on from its checkpoint: build it again with another seed."""
    q = load(machine)
    e = q.entry(key)
    s = entry_state(e, load_state(q.machine))
    if s["state"] != "failed":
        raise QueueError(f"{e.name} has not failed ({s['state']})")
    if s.get("blew_up"):
        raise QueueError(f"{e.name} blew up, and would again from the same start: write it again with another seed")
    e.id = uuid.uuid4().hex[:8]        # its record belongs to the old id
    save(q)
    return e


def pause(machine: str | None = None, now: bool = False) -> list[str]:
    """No new run starts; with ``now`` the current one stops at its next pause point, with a checkpoint."""
    from . import supervisor as SV

    q = load(machine)
    q.paused, q.changed = True, f"paused {_stamp()}"
    save(q)
    state = load_state(q.machine)
    cur = next((e for e in q.runs if is_running(e, state, q.machine)), None)
    if cur is None:
        return ["The queue is paused."]
    if not now:
        return [f"The queue is paused: {cur.name} finishes, no other run starts."]
    try:
        return [f"The queue is paused. {cur.name}: {SV.request_pause(cur.path)}"]
    except sim.RunError as exc:
        return [f"The queue is paused. {exc}"]


def resume(machine: str | None = None, start_here: bool = True) -> list[str]:
    """Let the queue go on. On this computer its process is started when none runs (``start_here``)."""
    q = load(machine)
    q.paused, q.resumes, q.changed = False, q.resumes + 1, f"resumed {_stamp()}"
    save(q)
    if q.machine != machine_name():
        if worker_alive(q.machine):
            return [f"The queue of {q.machine} goes on as soon as the change has reached it."]
        return [f"The queue of {q.machine} is not at work: start it there (Run queue > Start, or quantabench-cli md queue start)."]
    if not start_here or worker_alive():
        return ["The queue goes on."]
    return [start()]


# ------------------------------------------------------------------------------------------------ looking at it
def worker_alive(machine: str | None = None, state: Mapping | None = None) -> bool:
    """Whether the queue's process works: its pid on this computer, a fresh ``state.json`` from another one."""
    from . import supervisor as SV

    state = load_state(machine) if state is None else state
    w = state.get("worker") or {}
    if not w or w.get("ended"):
        return False
    if (machine or machine_name()) == machine_name():
        return SV._pid_alive(w.get("pid"), w.get("create_time"))
    return time.time() - float(state.get("beat") or 0.0) < STALE_S


def entry_state(e: Entry, state: Mapping) -> dict:
    """{"state", "started", "ended", "error", "result", "starts"} of one run, from ``state.json``."""
    r = dict((state.get("runs") or {}).get(e.id) or {})
    r.setdefault("state", "waiting")
    if r["state"] == "stopped":             # it ended without finishing: it is resumed when its turn comes
        r["state"] = "waiting"
    return r


def is_running(e: Entry, state: Mapping, machine: str | None = None) -> bool:
    """Whether the queue runs it now: its record says so, and the queue's process or the run's supervisor lives."""
    from . import supervisor as SV

    if entry_state(e, state)["state"] != "running":
        return False
    return worker_alive(machine, state) or SV.lock_holder(e.path) is not None


def _work(folder: Path) -> tuple[float, float, float]:
    """(atom steps left, atom steps in all, ns in all) of a run folder."""
    from . import supervisor as SV

    run = SV.load_run(folder, save=False)
    atoms = float(run.system.n_atoms or 0)
    left = sum(n for n, _dt in run.steps_left())
    total = sum(s.steps for p in run.protocol.parts for s in p.stages if s.steps)
    return atoms * left, atoms * total, run.ns_total


def _speed(state: Mapping) -> float | None:
    """Atom steps per hour of the last runs this queue finished in one go (their median): everything in a run counts, also its analysis."""
    seen = [float(r["speed"]) for r in (state.get("runs") or {}).values() if r.get("speed")]
    seen += [float(x) for x in state.get("speeds") or []]
    seen = sorted(seen[-7:])
    return seen[len(seen) // 2] if seen else None


def overview(machine: str | None = None) -> dict:
    """Everything the dock and ``md queue`` show of one queue, read from the files. ``rows``: one dictionary per run with its state, what it
    is, the ns done and in all, and the expected start and end (Unix times; None when the speed is not known yet)."""
    from . import simulate as SIM
    from . import supervisor as SV

    q = load(machine)
    state = load_state(q.machine)
    alive = worker_alive(q.machine, state)
    speed = _speed(state)
    rows, clock = [], time.time()
    known = True                            # the ends of all runs before this one are known
    for i, e in enumerate(q.runs):
        s = entry_state(e, state)
        row = {"id": e.id, "n": i + 1, "name": e.name, "folder": str(e.path), "state": s["state"], "kind": "", "ns_done": None, "ns_total": None,
               "started": s.get("started"), "ended": s.get("ended"), "starts": int(s.get("starts") or 0), "error": s.get("error") or "",
               "result": s.get("result") or "", "analysis": s.get("analysis") or "", "variant": e.variant, "priority": e.priority,
               "analyze": e.analyze, "code": e.code, "added": e.added, "start_at": None, "end_at": None}
        st: dict = {}
        if sim.is_run_folder(e.path):
            with contextlib.suppress(Exception):
                st = SV.read_status(e.path)
            row["kind"] = SIM.folder_kind(e.path) or str(st.get("template") or "")
            row["ns_done"], row["ns_total"] = st.get("ns_done"), st.get("ns_total")
        elif s["state"] not in FINISHED:
            row["state"] = "missing"
        prog = st.get("progress") or {}
        if row["state"] == "running" and not alive and not st.get("alive"):
            row["state"] = "waiting"                         # the queue's process and the run are gone: it is resumed later
        if row["state"] == "running":
            row["where"] = str(prog.get("part") or s.get("doing") or "")
            row["ns_day"] = prog.get("ns_per_day")
            eta = prog.get("eta_s")
            known = eta is not None
            if known:
                clock = time.time() + float(eta)
                row["end_at"] = clock
        elif row["state"] in ("waiting", "paused"):
            if known and speed:
                with contextlib.suppress(Exception):
                    left, _total, _ns = _work(e.path)
                    row["start_at"], clock = clock, clock + 3600.0 * left / speed
                    row["end_at"] = clock
            known = known and row["end_at"] is not None
        rows.append(row)
    waiting = [r for r in rows if r["state"] in ("waiting", "paused")]
    running = next((r for r in rows if r["state"] == "running"), None)
    hold = _hold(q, state)
    if running:
        what = "pausing" if q.paused else "working"
    elif q.paused or (hold and waiting):
        what = "paused"
    elif waiting:
        what = "waiting" if alive else "not started"
    else:
        what = "empty" if not rows else "finished"
    end = clock if known and speed and waiting and not q.paused and not hold and (alive or running) else (running or {}).get("end_at")
    return {"machine": q.machine, "here": q.machine == machine_name(), "folder": str(queue_dir(q.machine)), "what": what, "alive": alive,
            "paused": q.paused, "hold": hold, "changed": q.changed, "on_failure": q.on_failure, "doing": state.get("doing") or "", "rows": rows,
            "counts": {s: sum(r["state"] == s for r in rows) for s in STATES}, "end_at": end if waiting or running else None,
            "conflicts": [p.name for p in conflicts(q.machine)]}


def _hold(q: Queue, state: Mapping) -> str:
    """Why the queue's process waits for Resume, or "" (it was not asked to go on since)."""
    h = state.get("hold") or {}
    return str(h.get("why") or "") if h and int(h.get("resumes", -1)) == q.resumes else ""


def clock_text(t: float | None, now: float | None = None) -> str:
    """"15:40", "Sat 03:10", "Jan 4 03:10"."""
    if not t:
        return ""
    now = time.time() if now is None else now
    a, b = time.localtime(t), time.localtime(now)
    if a[:3] == b[:3]:
        return time.strftime("%H:%M", a)
    return time.strftime("%a %H:%M", a) if 0 <= t - now < 6 * 86400 else time.strftime("%b ", a) + f"{a.tm_mday} " + time.strftime("%H:%M", a)


def headline(ov: Mapping) -> str:
    """The queue in one line."""
    c, what = ov["counts"], ov["what"]
    left = c["waiting"] + c["paused"]
    run = next((r for r in ov["rows"] if r["state"] == "running"), None)
    waits = f"{left} run{'' if left == 1 else 's'} wait{'s' if left == 1 else ''}"
    if what in ("working", "pausing"):
        head = f"{run['name']} is running" + (f", {run['ns_done']:.3g} of {run['ns_total']:.3g} ns" if run.get("ns_total") else "")
        head += f"; {waits}" if left else "; it is the last one"
        if what == "pausing":
            head += ". The queue is paused and stops after it"
    elif what == "paused":
        head = f"Paused, {waits}" + (f": {ov['hold']}" if ov["hold"] else "")
    elif what == "waiting":
        head = waits[0].upper() + waits[1:] + (f": {ov['doing']}" if ov["doing"] else "")
    elif what == "not started":
        head = f"Not at work, {waits}. Start runs them one after another, also with this window closed"
    elif what == "finished":
        head = "All runs are done" if not c["failed"] and not c["missing"] else "Nothing waits any more"
    else:
        head = "No run in the queue"
    if c["failed"]:
        head += f"; {c['failed']} failed"
    if ov.get("end_at"):
        head += f"; all done about {clock_text(ov['end_at'])}"
    return head + "."


# ------------------------------------------------------------------------------------------------ the queue's process
def _child_env(e: Entry) -> dict:
    env = {**os.environ, "PYTHONUNBUFFERED": "1", "PYTHONIOENCODING": "utf-8"}
    if e.code:
        code = Path(e.code).expanduser()
        if not (code / "quantabench" / "__init__.py").is_file():
            raise QueueError(f"{code} has no quantabench folder")
        env["PYTHONPATH"], env["PYTHONDONTWRITEBYTECODE"] = str(code), "1"
    return env


def run_command(e: Entry, resuming: bool) -> list[str]:
    from ..dist import campaign as C

    cmd = [C.child_python(), "-m", "quantabench", "md", "resume" if resuming else "run", str(e.path)]
    if e.variant:
        cmd += ["--variant", e.variant]
    if e.priority:
        cmd += ["--priority", e.priority]
    return cmd


def analyze(folder: str | Path) -> str:
    """The run's analysis, and its result in one line ("" for a kind without one)."""
    from . import simulate as SIM

    how = SIM.ANALYSES.get(SIM.folder_kind(folder))
    if how is None or not how.has_outputs(folder):
        return ""
    return str(how.line(how.analyze(folder)))


class Worker:
    """The queue's process on this computer. The arguments stand in for the real thing in tests: ``launch(entry, resuming)`` returns an
    object with ``poll()``; ``busy()`` says whether another MD run goes on."""

    def __init__(self, *, stay: bool = False, launch: Callable | None = None, busy: Callable[[], bool] | None = None,
                 analysis: Callable[[Path], str] = analyze, clock: Callable[[], float] = time.time,
                 sleep: Callable[[float], None] = time.sleep, echo: Callable[[str], None] | None = print, poll_s: float = POLL_S):
        from ..dist import campaign as C

        self.machine = machine_name()
        self.dir = queue_dir()
        self.stay, self.poll_s, self.echo = stay, float(poll_s), echo
        self.launch, self.busy, self.analysis = launch or self._launch, busy or C.gpu_busy, analysis
        self.clock, self.sleep = clock, sleep
        self.state = load_state()
        self.state.setdefault("runs", {})
        self._said, self._beat = "", 0.0

    # ------------------------------------------------------------------ records
    def log(self, text: str) -> None:
        line = f"{sim.now_iso()}  {text}"
        with contextlib.suppress(OSError), open(self.dir / LOG_FILE, "a", encoding="utf-8") as fh:
            fh.write(line + "\n")
        if self.echo:
            self.echo(line)

    def write(self) -> None:
        self._beat = self.clock()
        self.state.update(schema=SCHEMA, machine=self.machine, beat=time.time(), updated=sim.now_iso())
        with contextlib.suppress(OSError):          # a reader holds it open: the next beat writes it
            sim.write_json_atomic(self.dir / STATE_FILE, self.state)

    def beat(self) -> None:
        if self.clock() - self._beat >= BEAT_S:
            self.write()

    def doing(self, text: str) -> None:
        """What the queue waits for; logged when it changes."""
        if text != self._said:
            self._said = text
            self.state["doing"] = text
            if text:
                self.log(text)
            self.write()

    def note(self, e: Entry, **kw) -> dict:
        rec = self.state["runs"].setdefault(e.id, {"name": e.name})
        rec.update(kw)
        self.write()
        return rec

    # ------------------------------------------------------------------ the loop
    @contextlib.contextmanager
    def _lock(self):
        if worker_alive():
            raise QueueError(f"the queue is at work already (pid {(self.state.get('worker') or {}).get('pid')})")
        me = {"pid": os.getpid(), "started": sim.now_iso()}
        with contextlib.suppress(Exception):
            import psutil

            me["create_time"] = psutil.Process().create_time()
        self.dir.mkdir(parents=True, exist_ok=True)
        self.state["worker"] = me
        self.write()
        time.sleep(0.05)
        if (load_state().get("worker") or {}).get("pid") != os.getpid():
            raise QueueError("another process has just started the queue")
        try:
            yield
        finally:
            self.state["worker"] = {**me, "ended": sim.now_iso()}
            self.state["doing"] = ""
            self.write()

    def work(self) -> None:
        """Run what waits. Ends when nothing does (``stay``: goes on looking for new runs); stays while the queue is paused."""
        with self._lock():
            self.log(f"the queue is at work (pid {os.getpid()})")
            free = 0
            while True:
                try:
                    q = load()
                except QueueError as exc:
                    self.doing(str(exc))
                    self.sleep(self.poll_s)
                    continue
                self._forget(q)
                e = self._next(q)
                if e is None and not self.stay:
                    break
                hold = _hold(q, self.state)
                if e is None:
                    self.doing("waiting for new runs")
                elif q.paused:
                    self.doing(f"paused ({q.changed})" if q.changed else "paused")
                elif hold:
                    self.doing(f"holding: {hold}")
                elif self.busy():
                    free = 0
                    self.doing("waiting for another MD run on this computer to end")
                else:
                    free += 1
                    if free >= FREE_CHECKS:
                        free = 0
                        self.doing("")
                        self.do(e, q)
                        continue
                self.beat()
                self.sleep(self.poll_s)
            self.log("nothing waits any more: the queue's process ends")

    def _forget(self, q: Queue) -> None:
        """Drop the records of runs that are off the list; the speeds of the last ones are kept for the estimates."""
        ids = {e.id for e in q.runs}
        gone = [k for k in self.state["runs"] if k not in ids]
        if gone:
            speeds = [self.state["runs"].pop(k).get("speed") for k in gone]
            self.state["speeds"] = [*(self.state.get("speeds") or []), *[s for s in speeds if s]][-7:]
            self.write()

    def _next(self, q: Queue) -> Entry | None:
        """The first run that is not finished; one whose folder is not here (yet) is passed over."""
        for e in q.runs:
            if entry_state(e, self.state)["state"] not in FINISHED and sim.is_run_folder(e.path):
                return e
        return None

    # ------------------------------------------------------------------ one run
    def _launch(self, e: Entry, resuming: bool):
        from ..dist import campaign as C

        out = open(e.path / sim.SUPERVISOR_LOG, "a", encoding="utf-8")  # noqa: SIM115 - handed to the child
        try:
            from . import supervisor as SV

            return subprocess.Popen(run_command(e, resuming), cwd=str(e.path), stdin=subprocess.DEVNULL, stdout=out,  # noqa: S603
                                    stderr=subprocess.STDOUT, env={**_child_env(e), SV.DETACHED_ENV: "1"},
                                    start_new_session=sys.platform != "win32", **C._popen_flags())
        finally:
            out.close()

    def do(self, e: Entry, q: Queue) -> None:
        from . import supervisor as SV

        st = SV.read_status(e.path)
        rec = self.state["runs"].get(e.id) or {}
        if st.get("state") == "done":
            self.log(f"{e.name}: done already")
            return self._finish(e, st)
        if SV.blowup_error(st):
            return self._fail(e, q, f"it blew up before it came into the queue: {SV.blowup_error(st)}", blew_up=True)
        starts, quick = int(rec.get("starts") or 0), int(rec.get("quick") or 0)
        if starts >= MAX_STARTS or quick >= 2:
            return self._fail(e, q, f"it ended within minutes {quick} times" if quick >= 2 else f"started {starts} times without finishing")
        resuming = bool(st.get("segments") or st.get("unrecorded"))      # results that run.json does not record: md run refuses them
        SV.clear_stop(e.path)
        t0, left = self.clock(), None
        with contextlib.suppress(Exception):
            left = _work(e.path)[0]
        self.note(e, state="running", started=rec.get("started") or sim.now_iso(), ended="", starts=starts + 1, error="", doing="")
        self.log(f"{e.name}: md {'resume' if resuming else 'run'}")
        try:
            proc = self.launch(e, resuming)
        except (OSError, QueueError) as exc:
            return self._fail(e, q, f"it did not start: {exc}")
        while proc.poll() is None:
            self.beat()
            self.sleep(self.poll_s)
        took = self.clock() - t0
        st = SV.read_status(e.path)
        how = st.get("state")
        self.log(f"{e.name}: {how} after {took / 3600.0:.2f} h (exit {proc.poll()})")
        if how == "done":
            return self._finish(e, st, took=took, work=left)
        if how == "paused":
            self.note(e, state="paused")
            now = load()
            if not now.paused:                       # somebody paused this run, not the queue: ask before it goes on
                self.state["hold"] = {"why": f"{e.name} was paused by itself. Resume continues it", "resumes": now.resumes}
                self.write()
            return None
        if how == "failed" or proc.poll() not in (0, None) and not st.get("segments"):
            return self._fail(e, q, self._why(e, st), blew_up=bool(SV.blowup_error(st)))
        self.note(e, state="stopped", quick=quick + 1 if took < QUICK_S else quick)
        return None

    def _why(self, e: Entry, st: Mapping) -> str:
        segs = st.get("segments") or []
        text = (segs[-1].get("error") if segs else "") or st.get("error") or ""
        if not text:
            with contextlib.suppress(OSError):
                tail = (e.path / sim.SUPERVISOR_LOG).read_text(encoding="utf-8", errors="replace").strip().splitlines()
                text = tail[-1] if tail else ""
        return (text or "it ended without a word")[:400]

    def _finish(self, e: Entry, st: Mapping, took: float | None = None, work: float | None = None) -> None:
        kw: dict = {}
        if took and work:
            kw["speed"] = work / (took / 3600.0)
        if e.analyze:
            self.note(e, doing="analysis")
            self.log(f"{e.name}: analysis")
            try:
                kw["result"] = self.analysis(e.path)
            except Exception as exc:  # noqa: BLE001 - the run is fine; its analysis can be made again by hand
                kw["analysis"] = f"the analysis failed: {type(exc).__name__}: {exc}"[:400]
                self.log(f"{e.name}: {kw['analysis']}")
        self.note(e, state="done", ended=sim.now_iso(), doing="", **kw)
        if kw.get("result"):
            self.log(f"{e.name}: {kw['result']}")

    def _fail(self, e: Entry, q: Queue, why: str, blew_up: bool = False) -> None:
        self.note(e, state="failed", ended=sim.now_iso(), error=why, blew_up=blew_up)
        self.log(f"{e.name}: failed: {why}")
        now = q
        with contextlib.suppress(QueueError):
            now = load()
        if now.on_failure == "stop" and self._next(now) is not None:
            self.state["hold"] = {"why": f"{e.name} failed. Resume goes on with the next run", "resumes": now.resumes}
            self.write()


def worker_command(stay: bool = False) -> list[str]:
    from ..dist import campaign as C

    return [C.child_python(), "-m", "quantabench", "md", "queue", "work", *(["--stay"] if stay else [])]


def start(stay: bool = False) -> str:
    """Start this computer's queue in a process of its own, which goes on when the window or the terminal closes."""
    if worker_alive():
        return "The queue is at work already."
    folder = queue_dir()
    folder.mkdir(parents=True, exist_ok=True)
    kwargs: dict = {"cwd": str(folder), "stdin": subprocess.DEVNULL, "stderr": subprocess.STDOUT, "close_fds": True,
                    "env": {**os.environ, "PYTHONUNBUFFERED": "1", "PYTHONIOENCODING": "utf-8"}}
    with open(folder / OUT_FILE, "a", encoding="utf-8") as out:
        if sys.platform == "win32":
            flags = 0x08000000 | 0x200          # CREATE_NO_WINDOW, CREATE_NEW_PROCESS_GROUP
            try:
                p = subprocess.Popen(worker_command(stay), stdout=out, creationflags=flags | 0x01000000, **kwargs)  # noqa: S603
            except OSError:                     # the caller's job forbids breaking away: the queue then ends with that job
                p = subprocess.Popen(worker_command(stay), stdout=out, creationflags=flags, **kwargs)  # noqa: S603
        else:
            p = subprocess.Popen(worker_command(stay), stdout=out, start_new_session=True, **kwargs)  # noqa: S603
    t0 = time.time()
    while time.time() - t0 < 30.0:
        if worker_alive():
            return "The queue is at work."
        if p.poll() is not None:
            if (load_state().get("worker") or {}).get("ended"):
                return "The queue had nothing to do."
            raise QueueError(f"the queue did not start: see {folder / OUT_FILE}")
        time.sleep(0.2)
    return "The queue is starting."


def log_tail(machine: str | None = None, n: int = 200) -> list[str]:
    try:
        with open(queue_dir(machine) / LOG_FILE, "rb") as fh:
            fh.seek(0, os.SEEK_END)
            fh.seek(max(0, fh.tell() - 64 * 1024))
            return fh.read().decode("utf-8", errors="replace").splitlines()[-n:]
    except OSError:
        return []


def to_json(ov: Mapping) -> str:
    return json.dumps(ov, indent=1, default=str)
