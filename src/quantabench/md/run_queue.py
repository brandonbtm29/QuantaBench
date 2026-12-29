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
* **By the clock** (RUN-QUEUE-2): the queue keeps to the hours its computer may work (the Time window in Machines, or hours of its own), and
  can be told once to pause at a time and to go on at a time. When it is time, the current run stops with a checkpoint (or finishes first,
  ``finish_first``), and later goes on from there. ``blocked`` works this out from ``queue.json`` and the clock alone, so the window, the
  command line and the queue's process agree. **Resume** outside the hours holds until they end the next time.
* **The pause of the computer**, and of every computer (PAUSE-1, ``dist.pause``), holds the queue like its own pause does, beside the
  worker and the campaigns. It is a second layer: the queue's own pause, its hours and its times stay as they are, and count again when
  the computer goes on. ``overview`` has it under ``computer``; ``paused`` and ``rest`` are the queue's own.
* A run that somebody pauses by itself (Jobs dock, ``md pause``) holds the queue until Resume, by hand or at the time that was set to go on:
  it is not started again behind their back.
* A run that ends before it simulates anything (no OpenMM, a broken setup) has failed, with the program's last line as the reason, also
  one that was to go on from its checkpoint; Try again lets it wait once more.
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
from datetime import UTC, datetime, timedelta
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
HOURS_MACHINE, HOURS_ANY = "machine", "any"     # follow the computer's Time window (Machines) | work at any hour; or "HH:MM-HH:MM"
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
    # by the clock (RUN-QUEUE-2), times in seconds since 1970
    hours: str = HOURS_MACHINE         # HOURS_MACHINE | HOURS_ANY | "HH:MM-HH:MM" in the local time of the queue's computer
    pause_at: float | None = None      # pause once at this time
    resume_at: float | None = None     # go on once at this time
    finish_first: bool = False         # when it is time, the current run finishes (False: it stops with a checkpoint)
    set_at: float = 0.0                # when somebody last pressed Pause or Resume: newer than an hour's end, it wins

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
    for key in ("pause_at", "resume_at", "set_at"):
        with contextlib.suppress(TypeError, ValueError):
            setattr(q, key, float(getattr(q, key)))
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
    q.paused, q.changed, q.set_at = True, f"paused {_stamp()}", time.time()
    _drop_past(q)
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
    q.paused, q.resumes, q.changed, q.set_at = False, q.resumes + 1, f"resumed {_stamp()}", time.time()
    _drop_past(q)
    save(q)
    still = computer_pause(q.machine)
    idle = f"The queue of {q.machine} is not at work: start it there (Run queue > Start, or quantabench-cli md queue start)."
    if still["paused"]:
        from ..dist import pause as P

        out = [f"The queue's own pause is lifted, but it waits: {still['why']} ({P.resume_command(still, q.machine)})."]
        if q.machine != machine_name():
            out += [] if worker_alive(q.machine) else [idle]
        elif start_here and not worker_alive():
            out.append(start())             # so that it goes on with the computer
        return out
    if q.machine != machine_name():
        return [f"The queue of {q.machine} goes on as soon as the change has reached it." if worker_alive(q.machine) else idle]
    if not start_here or worker_alive():
        return ["The queue goes on."]
    return [start()]


def computer_pause(machine: str | None = None) -> dict:
    """The pause of the computer the queue belongs to, or of every computer (``dist.pause.state``)."""
    from ..dist import pause as P

    return P.state(None if machine in (None, machine_name()) else machine)


# ------------------------------------------------------------------------------------------------ by the clock
def parse_time(text: str, now: float | None = None) -> float:
    """"11:00" (the next one), "2027-01-02 08:00" or "+3h" / "+90m" from now, as seconds since 1970, in this computer's local time."""
    now = time.time() if now is None else now
    raw = str(text or "").strip()
    m = re.fullmatch(r"\+\s*(\d+(?:\.\d+)?)\s*(h|m|min)", raw)
    if m:
        t = now + float(m.group(1)) * (3600.0 if m.group(2) == "h" else 60.0)
        if t > now:
            return t
    m = re.fullmatch(r"(\d{1,2}):(\d{2})", raw)
    if m and int(m.group(1)) < 24 and int(m.group(2)) < 60:
        day = datetime.fromtimestamp(now).replace(hour=int(m.group(1)), minute=int(m.group(2)), second=0, microsecond=0)
        return (day if day.timestamp() > now else day + timedelta(days=1)).timestamp()
    with contextlib.suppress(ValueError):
        t = datetime.fromisoformat(raw).timestamp()
        if ":" in raw:
            if t <= now:
                raise QueueError(f"{raw} is over")
            return t
    raise QueueError(f"{raw!r} is no time: write 11:00, 2027-01-02 08:00 or +3h")


def check_hours(text: str) -> str:
    """``text`` as the queue keeps it: "machine", "any" or "HH:MM-HH:MM"."""
    from ..dist import control

    raw = str(text or "").strip().lower()
    if raw in (HOURS_MACHINE, HOURS_ANY):
        return raw
    try:
        return control.window_text(control.parse_window(raw)) or HOURS_ANY
    except ValueError as exc:
        raise QueueError(str(exc)) from exc


@dataclass(frozen=True)
class Hours:
    """The hours a queue may work: minutes after midnight on its own computer, whose clock is ``offset`` seconds ahead of UTC (None: as here)."""

    start: int
    end: int
    offset: float | None = None

    @property
    def text(self) -> str:
        from ..dist import control

        there = self.offset is not None and self.offset != utc_offset()
        return control.window_text((self.start, self.end)) + (" there" if there else "")

    def _day(self, t: float) -> datetime:
        return datetime.fromtimestamp(t) if self.offset is None else datetime.fromtimestamp(t + self.offset, UTC).replace(tzinfo=None)

    def _time(self, d: datetime) -> float:
        return d.timestamp() if self.offset is None else d.replace(tzinfo=UTC).timestamp() - self.offset

    def open(self, t: float) -> bool:
        from ..dist import control

        return control.in_window((self.start, self.end), self._day(t))

    def _at(self, minute: int, t: float, after: bool) -> float:
        day = self._day(t).replace(hour=minute // 60, minute=minute % 60, second=0, microsecond=0)
        for shift in (0, 1, 2):
            x = self._time(day + timedelta(days=shift if after else -shift))
            if x > t if after else x <= t:
                return x
        return t

    def next_start(self, t: float) -> float:
        return self._at(self.start, t, True)

    def next_end(self, t: float) -> float:
        return self._at(self.end, t, True)

    def last_end(self, t: float) -> float:
        return self._at(self.end, t, False)


def utc_offset(t: float | None = None) -> float:
    """How far this computer's clock is ahead of UTC, in seconds."""
    return float(time.localtime(t).tm_gmtoff or 0)


def hours_of(q: Queue, state: Mapping | None = None) -> Hours | None:
    """The hours this queue may work; None for any hour. Another computer may be in another time zone: its queue's process says so."""
    from .. import settings
    from ..dist import control

    text = "" if q.hours == HOURS_ANY else q.hours
    if q.hours == HOURS_MACHINE:
        text = ""
        with contextlib.suppress(Exception):
            text = settings.load().machine_control_for(q.machine).get("window") or ""
    try:
        win = control.parse_window(text)
    except ValueError:                  # a typing mistake in the settings file: no hours
        return None
    if win is None:
        return None
    off = None if q.machine == machine_name() else (load_state(q.machine) if state is None else state).get("utc_offset")
    return Hours(*win, offset=None if off is None else float(off))


def blocked(q: Queue, now: float | None = None, hours: Hours | None | str = "") -> dict:
    """Whether the queue rests at ``now``: {"paused", "why", "until", "by", "since"}. ``by``: "user", "time" (``pause_at``) or "hours";
    ``until``: when it goes on by itself, None when only Resume does it. ``hours``: ``hours_of(q)``, when the caller has them already."""
    now = time.time() if now is None else now
    hours = hours_of(q) if hours == "" else hours
    paused, by, since = q.paused, "user", q.set_at
    for t, value in sorted((t, v) for t, v in ((q.pause_at, True), (q.resume_at, False)) if t and q.set_at < t <= now):
        paused, by, since = value, "time", t
    if paused:
        why = (q.changed or "paused") if by == "user" else f"paused at {clock_text(since, now)}, as set"
        return {"paused": True, "why": why, "until": q.resume_at if q.resume_at and q.resume_at > now else None, "by": by, "since": since}
    if hours is not None and not hours.open(now) and since <= hours.last_end(now):
        return {"paused": True, "why": f"outside its hours, {hours.text}", "until": hours.next_start(now), "by": "hours", "since": since}
    return {"paused": False, "why": "", "until": None, "by": "", "since": since}


def next_pause(q: Queue, now: float, hours: Hours | None) -> float | None:
    """When a queue that works at ``now`` rests the next time by itself."""
    ends = [q.pause_at] if q.pause_at and q.pause_at > now else []
    if hours is not None:
        ends.append(hours.next_end(now))
    return min(ends, default=None)


def opens(q: Queue, t: float, hours: Hours | None) -> float | None:
    """The first time from ``t`` on when the queue may start a run; None when only Resume lets it."""
    for _ in range(400):
        b = blocked(q, t, hours)
        if not b["paused"]:
            return t
        if b["until"] is None:
            return None
        t = b["until"]
    return None


def when_done(q: Queue, start: float, seconds: float, hours: Hours | None) -> float | None:
    """When ``seconds`` of work are done that begin at ``start``, with the rests between them; None when the queue rests until Resume."""
    t = start
    for _ in range(400):
        b = blocked(q, t, hours)
        if b["paused"]:
            if b["until"] is None:
                return None
            t = b["until"]
            continue
        end = next_pause(q, t, hours)
        if end is None or t + seconds <= end:
            return t + seconds
        seconds, t = seconds - (end - t), end
    return None


def _drop_past(q: Queue) -> None:
    now = time.time()
    q.pause_at = q.pause_at if q.pause_at and q.pause_at > now else None
    q.resume_at = q.resume_at if q.resume_at and q.resume_at > now else None


def plan(machine: str | None = None, *, pause_at: float | None | str = "", resume_at: float | None | str = "", hours: str | None = None,
         finish_first: bool | None = None) -> list[str]:
    """Set the times of the queue ("" for a time, None for ``hours`` and ``finish_first``: as it is; None takes a time away). Returns what it
    does now, in a line."""
    q = load(machine)
    b = blocked(q)
    q.set_at = b["since"]                                   # what a time that is over has done stays
    if q.resume_at and b["since"] == q.resume_at:
        q.resumes += 1                                      # it was a Resume: a hold from before it stays lifted
    if b["by"] == "time":
        q.paused, q.changed = True, b["why"]
    elif not b["paused"] or b["by"] == "hours":
        q.paused = False
    _drop_past(q)
    q.pause_at = q.pause_at if pause_at == "" else pause_at
    q.resume_at = q.resume_at if resume_at == "" else resume_at
    if q.pause_at and q.resume_at and q.resume_at <= q.pause_at and not q.paused:
        raise QueueError("the queue would go on before it pauses: the second time has to be later")
    if hours is not None:
        q.hours = check_hours(hours)
    if finish_first is not None:
        q.finish_first = bool(finish_first)
    save(q)
    return [plan_text(q)]


def plan_text(q: Queue, now: float | None = None, hours: Hours | None | str = "") -> str:
    """The queue's times in a sentence or two."""
    now = time.time() if now is None else now
    hours = hours_of(q) if hours == "" else hours
    if hours is not None:
        out = [f"It works from {hours.text.replace('-', ' to ', 1)}" + (" (this computer's time window)" if q.hours == HOURS_MACHINE else "")]
    else:
        out = ["It works at any hour"]
    if q.pause_at and q.pause_at > now:
        out.append(f"pauses at {clock_text(q.pause_at, now)}")
    if q.resume_at and q.resume_at > now:
        out.append(f"goes on at {clock_text(q.resume_at, now)}")
    text = ", ".join(out[:-1]) + (" and " if len(out) > 1 else "") + out[-1] + "."
    if hours is not None or q.pause_at and q.pause_at > now:
        text += " When it is time to pause, the current run " + ("finishes first." if q.finish_first else "stops with a checkpoint.")
    return text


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
    """Whether the queue runs it now: its record says so, and the queue's process lives, or the supervisor that it has started."""
    from . import supervisor as SV

    if entry_state(e, state)["state"] != "running":
        return False
    return worker_alive(machine, state) or SV.started_by(e.path) in ("queue", "?")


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
    now = time.time()
    hours = hours_of(q, state)
    rest, over = blocked(q, now, hours), computer_pause(q.machine)
    # when the queue's own times stop the run that goes on: they do under a pause of the computer too
    stops_at = None if rest["paused"] or over["paused"] and over["mode"] == "now" else next_pause(q, now, hours)
    rows, clock = [], now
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
        its = st.get("alive") and str((st.get("supervisor") or {}).get("by") or "?") in ("queue", "?")
        if row["state"] == "running" and not alive and not its:
            row["state"] = "waiting"                         # the queue's process and its run are gone: it is resumed later
        if row["state"] == "running":
            row["asked"] = bool(st.get("stop_requested"))    # to stop at its next checkpoint, by whomever
            row["where"] = str(prog.get("part") or s.get("doing") or "")
            row["ns_day"] = prog.get("ns_per_day")
            eta = prog.get("eta_s")
            known = eta is not None
            if known:
                clock = now + float(eta) if rest["paused"] or over["paused"] or q.finish_first else when_done(q, now, float(eta), hours)
                if over["paused"] and alive and (stops_with_checkpoint(over, rest, q.finish_first)
                                       or stops_at and not q.finish_first and clock > stops_at):
                    clock = None                             # it stops at a checkpoint, and nobody knows when it goes on
                row["end_at"], known = clock, clock is not None
        elif row["state"] in ("waiting", "paused"):
            if known and speed and not over["paused"]:
                with contextlib.suppress(Exception):
                    left, _total, _ns = _work(e.path)
                    begin, clock = opens(q, clock, hours), when_done(q, clock, 3600.0 * left / speed, hours)
                    row["start_at"], row["end_at"] = begin, clock
            known = known and row["end_at"] is not None
        rows.append(row)
    waiting = [r for r in rows if r["state"] in ("waiting", "paused")]
    running = next((r for r in rows if r["state"] == "running"), None)
    hold = _hold(q, state)
    if running:
        what = "pausing" if rest["paused"] or over["paused"] else "working"
    elif rest["paused"] and (waiting or rest["by"] != "hours") or ((hold or over["paused"]) and waiting):
        what = "paused"
    elif waiting:
        what = "waiting" if alive else "not started"
    else:
        what = "empty" if not rows else "finished"
    end = clock if known and speed and waiting and not hold and not over["paused"] and (alive or running) else (running or {}).get("end_at")
    return {"machine": q.machine, "here": q.machine == machine_name(), "folder": str(queue_dir(q.machine)), "what": what, "alive": alive,
            "paused": rest["paused"], "rest": rest, "computer": over, "hours": q.hours, "machine_hours": hours.text if hours and q.hours == HOURS_MACHINE else "", "pause_at": q.pause_at if (q.pause_at or 0) > now else None,
            "resume_at": q.resume_at if (q.resume_at or 0) > now else None, "finish_first": q.finish_first, "plan": plan_text(q, now, hours),
            "next_pause": stops_at if running or not over["paused"] else None, "hold": hold, "changed": q.changed, "on_failure": q.on_failure, "doing": state.get("doing") or "", "rows": rows,
            "counts": {s: sum(r["state"] == s for r in rows) for s in STATES}, "end_at": end if waiting or running else None,
            "conflicts": [p.name for p in conflicts(q.machine)]}


def stops_with_checkpoint(over: Mapping, rest: Mapping, finish_first: bool) -> bool:
    """Whether the run that goes on is asked to stop: the computer is paused "now", or the queue rests by the clock."""
    return bool(over.get("paused") and over.get("mode") == "now" or rest.get("paused") and rest.get("by") in ("time", "hours") and not finish_first)


def _hold(q: Queue, state: Mapping, now: float | None = None) -> str:
    """Why the queue's process waits for Resume, or "" (it was not asked to go on since, by hand or with a time that has come)."""
    h = state.get("hold") or {}
    if not h or int(h.get("resumes", -1)) != q.resumes:
        return ""
    if q.resume_at and max(float(h.get("at") or 0.0), q.set_at) < q.resume_at <= (time.time() if now is None else now):
        return ""
    return str(h.get("why") or "")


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
    c, what, over = ov["counts"], ov["what"], ov.get("computer") or {}
    left = c["waiting"] + c["paused"]
    run = next((r for r in ov["rows"] if r["state"] == "running"), None)
    waits = f"{left} run{'' if left == 1 else 's'} wait{'s' if left == 1 else ''}"
    if what in ("working", "pausing"):
        head = f"{run['name']} is running" + (f", {run['ns_done']:.3g} of {run['ns_total']:.3g} ns" if run.get("ns_total") else "")
        head += f"; {waits}" if left else "; it is the last one"
        if what == "pausing" and over.get("paused"):
            stops = stops_with_checkpoint(over, ov.get("rest") or {}, bool(ov.get("finish_first")))
            head += f". {over['why'][0].upper()}{over['why'][1:]}: " + (
                "the run goes on, because the queue is not at work and does not stop it" if stops and not ov["alive"] and not run.get("asked") else
                "the run stops at its next checkpoint" if stops else "no other run starts" if ov.get("next_pause") and not ov.get("end_at") else
                "the run finishes, and no other starts")
        elif what == "pausing":
            head += ". The queue is paused and stops after it"
    elif what == "paused" and over.get("paused"):
        head = f"{waits[0].upper()}{waits[1:]}: {over['why']}"
        if ov.get("paused") or ov["hold"]:
            head += ", and the queue is paused by itself as well"
        elif not ov["alive"]:
            head += ". The queue is not at work: Start lets it go on with the computer"
    elif what == "paused":
        rest = ov.get("rest") or {}
        head = f"Paused, {waits}" + (f": {ov['hold']}" if ov["hold"] else f": {rest['why']}" if rest.get("by") in ("time", "hours") else "")
        if rest.get("until"):
            head += f"; it goes on at {clock_text(rest['until'])}"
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
    if ov.get("next_pause") and (what == "working" or what == "pausing" and not ov.get("end_at")):
        head += f"; it pauses at {clock_text(ov['next_pause'])}"
    if ov.get("end_at"):
        its = run is not None and left and ov["end_at"] == run.get("end_at")            # when the others end is not known
        head += f"; {run['name'] + ' is' if its else 'all'} done about {clock_text(ov['end_at'])}"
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
                 sleep: Callable[[float], None] = time.sleep, echo: Callable[[str], None] | None = print, poll_s: float = POLL_S,
                 now: Callable[[], float] = time.time):
        from ..dist import campaign as C

        self.machine = machine_name()
        self.dir = queue_dir()
        self.stay, self.poll_s, self.echo = stay, float(poll_s), echo
        self.launch, self.busy, self.analysis = launch or self._launch, busy or C.gpu_busy, analysis
        self.clock, self.sleep, self.now = clock, sleep, now
        self.state = load_state()
        self.state.setdefault("runs", {})
        self._said, self._beat = "", 0.0
        self._others_run = ("", "")             # the entry whose run somebody else goes on with here, and who

    # ------------------------------------------------------------------ records
    def log(self, text: str) -> None:
        line = f"{sim.now_iso()}  {text}"
        with contextlib.suppress(OSError), open(self.dir / LOG_FILE, "a", encoding="utf-8") as fh:
            fh.write(line + "\n")
        if self.echo:
            self.echo(line)

    def write(self) -> None:
        self._beat = self.clock()
        self.state.update(schema=SCHEMA, machine=self.machine, beat=time.time(), updated=sim.now_iso(), utc_offset=utc_offset())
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
        from ..dist import pause as P

        if worker_alive():
            raise QueueError(f"the queue is at work already (pid {(self.state.get('worker') or {}).get('pid')})")
        self.state[P.SEEN] = P.seen(P.state(None, self.machine))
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
                self._settle(q)
                e = self._next(q)
                if e is None and not self.stay:
                    break
                rest, over = blocked(q, self.now()), self.computer()
                taken = self._taken(e, q, over)
                hold = _hold(q, self.state, self.now())
                if e is None:
                    self.doing("waiting for new runs")
                elif over["paused"]:
                    free = 0
                    self._ask_running(q, over)
                    self.doing(f"paused ({over['why']})")
                elif rest["paused"]:
                    self._ask_running(q, over)
                    why = f"paused ({rest['why']})" if rest["by"] == "user" and q.changed else rest["why"]
                    self.doing(why + (f"; goes on at {clock_text(rest['until'])}" if rest["until"] else ""))
                elif hold:
                    self.doing(f"holding: {hold}")
                elif self.busy():
                    free = 0
                    self.doing("waiting for another MD run on this computer to end")
                elif taken:                                    # starting it again would be refused, and count as failed
                    free = 0
                    self.doing(f"waiting: {e.name} is running already, and was not started by the queue")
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

    def computer(self) -> dict:
        """The pause of this computer or of every computer, as it is now; ``state.json`` says that the queue has seen it."""
        from ..dist import pause as P

        over = P.state(None, self.machine)
        if self.state.get(P.SEEN) != P.seen(over):
            self.state[P.SEEN] = P.seen(over)
            self.write()
        return over

    def _taken(self, e: Entry | None, q: Queue, over: Mapping) -> bool:
        """Whether the run whose turn it is goes on here already, started by somebody else: in a terminal, a window or a campaign. Once they have
        stopped it, the queue holds, as it does after a run of its own that somebody has paused. A window's run that has stopped for the pause of
        the computer is no such case."""
        from . import supervisor as SV

        by = SV.run_by(e.path) if e is not None else ""
        if by not in ("", "elsewhere"):
            self._others_run = (e.id, by)
            return True
        (was, who), self._others_run = self._others_run, ("", "")
        if e is not None and e.id == was and not by and (who == "hand" or who == "window" and not over["paused"]) \
                and SV.read_status(e.path).get("state") in ("paused", "stopped"):
            self.state["hold"] = {"why": f"{e.name} was paused by itself. Resume continues it", "resumes": q.resumes, "at": self.now()}
            self.write()
        return False

    def _ask_running(self, q: Queue, over: Mapping) -> None:
        """The same as ``do`` for a run that an earlier process of this queue has started, and that went on when that one ended. One that
        somebody else has taken up since, here or on another computer, is left alone."""
        from . import supervisor as SV

        for e in q.runs:
            rec = self.state["runs"].get(e.id) or {}
            if rec.get("state") == "running" and SV.run_by(e.path) in ("queue", "?") and self._time_is_up(e, over):
                self.note(e, starts=max(0, int(rec.get("starts") or 1) - 1))        # this start is not one that ended by itself

    def _settle(self, q: Queue) -> None:
        """Between two runs nothing of this queue runs, except one of an earlier process of it. Once that has ended, or somebody else has taken
        the run up, its record says so."""
        from . import supervisor as SV

        for e in q.runs:
            if (self.state["runs"].get(e.id) or {}).get("state") == "running" and SV.run_by(e.path) not in ("queue", "?"):
                self.note(e, state="paused" if SV.read_status(e.path).get("state") == "paused" else "stopped", doing="")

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
                                    stderr=subprocess.STDOUT, env={**_child_env(e), SV.DETACHED_ENV: "1", SV.STARTED_BY_ENV: "queue"},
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
        starts, quick, before = int(rec.get("starts") or 0), int(rec.get("quick") or 0), len(st.get("segments") or [])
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
        asked = False
        while proc.poll() is None:
            self.beat()
            over = self.computer()
            asked = asked or self._time_is_up(e, over)
            self.sleep(self.poll_s)
        took = self.clock() - t0
        st = SV.read_status(e.path)
        how = st.get("state")
        self.log(f"{e.name}: {how} after {took / 3600.0:.2f} h (exit {proc.poll()})")
        if how == "done":
            return self._finish(e, st, took=took, work=left)
        if proc.poll() not in (0, None) and len(st.get("segments") or []) <= before and not asked:       # it ended before it simulated anything
            return self._fail(e, q, self._why(e, {}), blew_up=False)
        if how == "paused":
            self.note(e, state="paused", starts=starts)          # a run that stops every morning is not one that keeps ending
            now = load()
            if not asked and not blocked(now, self.now())["paused"]:             # somebody paused this run, not the queue: ask before it goes on
                self.state["hold"] = {"why": f"{e.name} was paused by itself. Resume continues it", "resumes": now.resumes, "at": self.now()}
                self.write()
            return None
        if how == "failed" or proc.poll() not in (0, None) and not st.get("segments"):
            return self._fail(e, q, self._why(e, st), blew_up=bool(SV.blowup_error(st)))
        self.note(e, state="stopped", quick=quick + 1 if took < QUICK_S else quick)
        return None

    def _time_is_up(self, e: Entry, over: Mapping | None = None) -> bool:
        """Ask the current run to stop when the queue rests by the clock, or the computer is paused "now" (``over``). True once it has been
        asked; not when somebody has asked it before (``md pause``), whose pause outlasts this one."""
        from . import supervisor as SV

        over = self.computer() if over is None else over
        try:
            if SV.read_stop(e.path) is not None:
                return False
            if over["paused"] and over["mode"] == "now":
                rest = over
            else:
                q = load()
                rest = blocked(q, self.now())
                if not rest["paused"] or rest["by"] not in ("time", "hours") or q.finish_first:
                    return False
            SV.request_pause(e.path)
        except (QueueError, sim.RunError, OSError):
            return False                            # looked at again at the next poll
        self.log(f"{e.name}: asked to stop with a checkpoint: {rest['why']}")
        return True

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
            self.state["hold"] = {"why": f"{e.name} failed. Resume goes on with the next run", "resumes": now.resumes, "at": self.now()}
            self.write()


def worker_command(stay: bool = False) -> list[str]:
    from ..dist import campaign as C

    return [C.child_python(), "-m", "quantabench", "md", "queue", "work", *(["--stay"] if stay else [])]


def start(stay: bool = False) -> str:
    """Start this computer's queue in a process of its own, which goes on when the window or the terminal closes."""
    waits = computer_pause()
    waits = f" It waits: {waits['why']}." if waits["paused"] else ""
    if worker_alive():
        return "The queue is at work already." + waits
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
            return "The queue is at work." + waits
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
