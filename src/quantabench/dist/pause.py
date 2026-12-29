"""One pause for all of a computer's work, and one for every computer (PAUSE-1).

The worker, the MD run queue and a campaign's agent each have a pause of their own (``pause.json``, ``queue.json``, a ``STOP`` file).
This is a second layer above them: **the pause of a computer** holds all three at once, and **the pause of every computer** holds them
everywhere. Work starts only when none of the three says pause, so

* a pause of its own keeps its meaning, also for scripts, and is still there when the computer goes on;
* lifting the pause of every computer leaves a computer paused that was paused by itself, and the other way round.

It is kept as a state in two small files in the settings folder, which computers share through SyncThing (or a network drive), and not
sent as a message:

    <settings>/pause/every_computer.json            every computer
    <settings>/pause/computers/<computer>.json      one computer

So a computer that is switched off, asleep or offline when the pause is set reads it when it is back and the file has reached it. Until
then its work goes on or, when it was off, starts again for the moment it takes SyncThing to bring the file. ``overview`` says which
computers have not confirmed the pause yet.

**A job that runs already.** ``drain`` (the default): nothing new starts; the molecules in progress and the current MD run finish. ``now``:
the molecules in progress stop at their next checkpoint and start again from the beginning later; the current MD run stops at its next pause
point with a checkpoint and goes on from there when the pause is lifted.

A file is written by whoever presses the button, on whatever computer, so two may write it at once: each change has a time (``at``) later
than the one it replaces, and of the file and SyncThing's conflict copies of it the newest wins. Resume writes ``paused: false``; no file is
deleted.

What follows it: the worker, a grid's local share, the app's own batches and MD jobs, the run queue's process, a campaign's agent. A process
of an older QuantaBench (a campaign's frozen code) does not know these files: ``overview`` says so where it can tell. ``md run`` and
``build`` in a terminal are started by hand and not held.
"""

from __future__ import annotations

import contextlib
import json
import os
import re
import shlex
import sys
import time
from collections.abc import Iterable, Mapping
from datetime import UTC, datetime
from pathlib import Path

FOLDER, EVERY_FILE, COMPUTERS = "pause", "every_computer.json", "computers"
SCHEMA = 1
MODES = ("drain", "now")
MODE_TEXT = {"drain": "work in progress finishes", "now": "work in progress stops at its next checkpoint"}
#: what a process writes into its own status file, with the pause it has read: {file: time of the change}. Its presence also says that the
#: process knows this pause at all
SEEN = "computer_pause"
#: a computer that is at work and online has read the end of the pause of every computer after this time (SyncThing takes seconds)
LIFT_REACHES_S = 300.0
WSL = "-wsl"
NAME_RE = re.compile(r"[a-z0-9][a-z0-9._+-]{0,59}")
_last: dict[Path, dict] = {}            # what each file said when it could last be read
_bad: dict[Path, tuple] = {}            # the size and time of a file that could not be read: it is not tried again and again


class PauseError(ValueError):
    """What was asked cannot be done; the text says why."""


# ------------------------------------------------------------------------------------------------ the files
def root() -> Path:
    from .. import settings

    return settings.settings_dir() / FOLDER


def key(name: str | None = None) -> str:
    """A computer's name as the files have it; None, "" and "local" are this computer."""
    from .. import settings

    if name in (None, "", "local"):
        return settings.this_machine()
    k = settings.machine_key(str(name))
    if not NAME_RE.fullmatch(k):
        raise PauseError(f"{name!r} is no computer's name")
    return k


def path_of(name: str | None) -> Path:
    """The file of one computer; of every computer for None."""
    return root() / EVERY_FILE if name is None else root() / COMPUTERS / f"{name}.json"


def _load(path: Path, tries: int = 1) -> dict | None:
    """The file's content; None when there is none. Raises ``ValueError`` or ``OSError`` for one that stays unreadable."""
    for left in range(tries - 1, -1, -1):
        try:
            d = json.loads(path.read_text(encoding="utf-8"))
            if not isinstance(d, dict) or not isinstance(d.get("paused"), bool):
                raise ValueError("no pause file")
            at = d.get("at")
            return {"paused": d["paused"], "mode": d["mode"] if d.get("mode") in MODES else "drain",
                    "at": float(at) if isinstance(at, (int, float)) and not isinstance(at, bool) else 0.0,
                    "since": str(d.get("since") or "")[:60], "by": str(d.get("by") or "")[:120]}
        except (FileNotFoundError, NotADirectoryError):
            return None
        except (OSError, ValueError):               # being replaced, or half a file
            if not left:
                raise
            time.sleep(0.05)
    return None


def _stamp(path: Path) -> tuple | None:
    try:
        s = path.stat()
        return s.st_size, s.st_mtime_ns
    except OSError:
        return None


def _read(name: str | None) -> dict:
    """What the file of ``name`` says now. A file that cannot be read counts as it did before; in a process that has not read it yet it
    counts as a pause, because somebody has set one there before (``broken`` names it, and resuming writes it anew)."""
    path, broken = path_of(name), False
    try:
        best = _load(path, tries=1 if _bad.get(path) == _stamp(path) else 5)
        _bad.pop(path, None)
    except (OSError, ValueError):
        best, broken = _last.get(path), True
        _bad[path] = _stamp(path)
    copies: list[dict] = []
    with contextlib.suppress(OSError):
        for p in path.parent.glob(f"{path.stem}.sync-conflict-*{path.suffix}"):
            with contextlib.suppress(OSError, ValueError):
                copies += [d for d in [_load(p)] if d is not None]
    newest = max(copies, key=lambda d: d["at"], default=None)
    if broken and best is None and not (newest and newest["paused"]):       # it may be newer than a copy that says otherwise
        return {"paused": True, "mode": "drain", "at": newest["at"] if newest else 0.0, "since": "", "by": "", "broken": str(path)}
    if newest and (best is None or newest["at"] > best["at"]):
        best = newest
    if best is None:
        if path in _last and not root().parent.is_dir():       # the settings folder is away (a network drive): as before
            return _last[path]
        best = {"paused": False, "mode": "drain", "at": 0.0, "since": "", "by": ""}
    _last[path] = best
    return best


def _write(name: str | None, paused: bool, mode: str, by: str | None) -> dict:
    if mode not in MODES:
        raise PauseError(f"a pause is {' or '.join(MODES)}, not {mode!r}")
    old, path = _read(name), path_of(name)
    now = time.time()
    since = old["since"] if paused and old["paused"] and old["since"] else datetime.now(UTC).isoformat(timespec="seconds")
    d = {"schema": SCHEMA, "paused": bool(paused), "mode": mode, "since": since, "at": round(max(now, old["at"] + 0.001), 3),
         "by": key() if by is None else str(by)[:120]}
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f"{path.name}.{os.getpid()}.tmp")
    tmp.write_text(json.dumps(d, indent=1) + "\n", encoding="utf-8")
    for attempt in range(20):
        try:
            os.replace(tmp, path)
            break
        except PermissionError:                     # Windows: a reader has the file open for a moment
            if attempt == 19:
                with contextlib.suppress(OSError):
                    tmp.unlink()
                raise
            time.sleep(0.05)
    _last[path] = {k: d[k] for k in ("paused", "mode", "at", "since", "by")}
    return _last[path]


# ------------------------------------------------------------------------------------------------ set and read
def set_every(paused: bool, mode: str = "drain", by: str | None = None) -> dict:
    """Pause every computer, or let them go on (those that are paused by themselves stay paused)."""
    return _write(None, paused, mode, by)


def set_computer(name: str | None, paused: bool, mode: str = "drain", by: str | None = None) -> dict:
    """Pause one computer (None: this one), or let it go on. It stays paused while every computer is, and a WSL2 instance while its Windows computer is."""
    return _write(key(name), paused, mode, by)


def every_lifted_just_now(within: float = LIFT_REACHES_S) -> bool:
    """Whether every computer is paused, or was until a moment ago, so that a computer may not have read the end of it yet."""
    d = _read(None)
    return d["paused"] or abs(time.time() - d["at"]) < within          # it may have been lifted by a computer whose clock is ahead


def lift(machine: str | None, st: Mapping) -> str:
    """Lift the pause that ``st`` (``state``) shows for ``machine``, and say so."""
    if st.get("every"):
        set_every(False)
        rest = state(machine)
        return "Resumed every computer." + (f" {rest['name'] or key(machine)} stays paused by itself." if rest["paused"] else "")
    names = whose(machine, st)
    for name in names:
        set_computer(name, False)
    rest = state(machine)
    return f"Resumed {' and '.join(names)}, with the worker, the MD queue and the campaigns there." + (
        f" But {rest['why']}, which holds {key(machine)} as well." if rest["paused"] else "")


def whose(machine: str | None, st: Mapping) -> list[str]:
    """The computers whose pause a button for ``machine`` changes: its own, or, when it has none and is held (``st``), those that hold it, as
    a Windows computer does its WSL2 instance."""
    own, holding = key(machine), [key(n) for n in st.get("holding") or []]
    return [own] if own in holding or not holding else holding


def after_lift(machine: str | None, st: Mapping) -> str:
    """What a Resume of ``machine`` still waits for, for a tooltip: " once every computer may", " once bench-pc may as well", or ""."""
    if st["every"]:
        return " once every computer may"
    rest = sorted({key(n) for n in st["holding"]} - set(whose(machine, st)))
    return f" once {' and '.join(rest)} may as well" if rest else ""


def _names(machine: str | None, also: Iterable[str]) -> list[str]:
    """The files that hold a process: its computer's name, the name it was given (``worker --name``, ``campaign work --machine``), and
    for a WSL2 instance its Windows computer, whose processor and GPU it uses."""
    out: list[str] = []
    for n in [machine, *[a for a in also if a not in (None, "", "local")]]:
        with contextlib.suppress(PauseError):
            k = key(n)
            out += [k, k.removesuffix(WSL)]
    return list(dict.fromkeys(n for n in out if n))


def state(machine: str | None = None, *also: str) -> dict:
    """Whether a pause of this layer holds ``machine`` (None: this computer), with ``also`` as further names of the process that asks:

    ``paused``, ``mode`` ("now" when one of them says so), ``scope`` ("every", "computer" or ""), ``since`` and ``by`` of that
    pause, ``why`` in a few words, ``every`` and ``computer`` (each the pause that holds, or None), ``holding`` (the names whose files say
    so), ``name`` (the first of them when it is not ``machine`` itself, as for a WSL2 instance) and ``at`` ({file: time of its last change}:
    ``seen``). Never raises."""
    files: dict[str, dict] = {}
    for n in [None, *_names(machine, also)]:
        try:
            files[EVERY_FILE if n is None else n] = _read(n)
        except Exception:  # noqa: BLE001 - whoever asks must go on working; the file is looked at again in a moment
            continue
    every = files.get(EVERY_FILE)
    every = every if every and every["paused"] else None
    holding = [n for n, d in files.items() if n != EVERY_FILE and d["paused"]]
    own = files[holding[0]] if holding else None
    holds = every or own
    out = {"paused": holds is not None, "mode": "drain", "scope": "every" if every else "computer" if own else "", "since": "", "by": "",
           "why": "", "every": every, "computer": own, "holding": holding, "name": "", "at": {n: d["at"] for n, d in files.items() if d["at"]}}
    if holding:
        with contextlib.suppress(Exception):
            out["name"] = holding[0] if key(machine) not in holding else ""
    if holds is not None:
        now = any(d["paused"] and d["mode"] == "now" for d in files.values())
        out.update(mode="now" if now else "drain", since=holds["since"], by=holds["by"])
        out["why"] = why(out)
    return out


def why(st: Mapping) -> str:
    """"every computer is paused since 14:05, from bench-mac"."""
    d = st.get("every") or st.get("computer") or {}
    if not d:
        return ""
    if d.get("broken"):
        return f"{d['broken']} cannot be read, which counts as a pause (resuming writes it anew)"
    who = "every computer is paused" if st.get("every") else f"{st.get('name') or 'the computer'} is paused"
    when = _clock(d.get("since") or "")
    return who + (f" since {when}" if when else "") + (f", from {d['by']}" if d.get("by") else "")


def resume_command(st: Mapping, machine: str | None = None) -> str:
    """The command that lifts the pause ``st`` of ``machine``."""
    name = key(st.get("name") or machine)
    return "quantabench-cli machines resume" + (" --all" if st.get("every") else "" if name == key() else f" {name}")


def quoted(path: str | Path) -> str:
    """A path as it can be pasted into a command line of this computer."""
    text = str(path)
    if sys.platform == "win32":
        return f'"{text}"' if re.search(r"[\s&()^;,]", text) else text
    return shlex.quote(text)


def _clock(iso: str) -> str:
    from ..md.run_queue import clock_text

    try:
        return clock_text(datetime.fromisoformat(iso).timestamp())
    except ValueError:
        return ""


def seen(st: Mapping) -> dict:
    """What a process writes under ``SEEN`` into its status file once it acts on ``st``."""
    return {"paused": bool(st["paused"]), "at": dict(st["at"])}


def confirmed(record: Mapping | None, st: Mapping) -> bool | None:
    """Whether the process that wrote ``record`` has read the pause as it is in ``st``; None when it does not know this pause (an older
    QuantaBench) or there is no such record."""
    got = (record or {}).get(SEEN)
    if not isinstance(got, dict):
        return None
    at = got.get("at") if isinstance(got.get("at"), dict) else {}
    return all(float(at.get(n) or 0.0) >= t for n, t in st["at"].items())


# ------------------------------------------------------------------------------------------------ what each computer does
def aliases(statuses: Mapping | None = None) -> dict[str, str]:
    """{name of a worker: the computer it runs on}, for those with a name of their own (``worker --name``)."""
    from . import control

    out = {}
    with contextlib.suppress(Exception):
        for name, rec in (control.load_statuses() if statuses is None else statuses).items():
            on = rec.get("computer")
            if isinstance(on, str) and on and key(on) != key(name):
                out[key(name)] = key(on)
    return out


def computers(campaigns: Iterable[Path] | None = None) -> list[str]:
    """This computer, then every other one that the settings folder or a campaign knows of."""
    from .. import settings
    from ..md import run_queue
    from . import campaign as C
    from . import control, profile

    names: list[str] = []
    with contextlib.suppress(Exception):
        names += [p.name for p in profile.load_profiles()]
    with contextlib.suppress(Exception):
        names += list(settings.load().dist.workers)
    with contextlib.suppress(Exception):
        names += list(control.load_statuses())
    with contextlib.suppress(Exception):
        names += run_queue.machines()
    with contextlib.suppress(OSError):
        names += [p.stem for p in (root() / COMPUTERS).glob("*.json") if ".sync-conflict" not in p.name]
    for folder in campaign_folders() if campaigns is None else campaigns:
        with contextlib.suppress(Exception):
            names += [C.computer_of(C.agent_record(folder, m), m) for m in C.Spec.load(folder).machines]
    here, other = key(), aliases()
    keys = {settings.machine_key(n) for n in names if n}
    return [here, *sorted({other.get(k, k) for k in keys} - {here, "", "local"})]


def _own_pause_here() -> str:
    """The pause of this computer's worker (``pause.json``) in words, or "". It holds the window's molecule jobs too, also while no
    worker runs."""
    from . import control

    if not control.read_pause()["paused"]:
        return ""
    return "is paused by itself, which holds the molecule jobs of the window too (quantabench-cli worker resume)"


def _worker_part(machine: str, st: Mapping, record: Mapping | None, name: str = "") -> dict | None:
    """The worker from its status file (``machines/status``): what it last said, at ``said``. ``name``: a name of its own."""
    here = machine == key()
    part = "worker" + (f" {name}" if name else "")
    st = state(machine, name) if name else st
    if not record:
        text = _own_pause_here() if here else ""
        return {"part": part, "text": text, "confirmed": None, "running": 0, "own": True, "old": False} if text else None
    from .worker import lives_here

    ok, n = confirmed(record, st), len(record.get("running") or [])
    own = bool(record.get("own_paused") if ok is not None else record.get("paused"))
    said = f"last heard from {_clock(str(record.get('updated') or '')) or 'at an unknown time'}"
    old, who = ok is None and st["paused"] and not own, name or machine
    if record.get("event") == "stop" or here and lives_here(record) is False:
        text, ok, old, n = f"not running ({said})", None, False, 0
        mine = _own_pause_here() if here else ""
        own = bool(mine) if here else own
        text += f"; it {mine or 'is paused by itself'}" if own else ""
    elif old:
        text = f"{said}, from a QuantaBench that does not know this pause: quantabench-cli worker pause {who}"
    elif name and name in st["holding"] and not own:
        text, own = f"is paused under its own name ({resume_command({'name': name})})", True
    elif st["paused"] and ok:
        text = f"{n} job{'' if n == 1 else 's'} in progress" if n else "has stopped"
    elif st["paused"]:
        text = "is paused by itself" if ok is None else f"has not confirmed it ({said})"
    else:
        text = f"is paused by itself (quantabench-cli worker resume {who})" if own else said
    return {"part": part, "text": text, "confirmed": ok, "running": n, "own": own, "old": old}


def _queue_part(machine: str, st: Mapping) -> dict | None:
    """The MD run queue from its two files."""
    from ..md import run_queue as Q
    from ..md import supervisor as SV

    try:
        q = Q.load(machine)
    except Q.QueueError as exc:
        return {"part": "MD queue", "text": str(exc), "confirmed": None, "running": 0, "own": False, "old": False}
    record = Q.load_state(machine)
    if not q.runs:
        return None
    alive = Q.worker_alive(machine, record)
    cur = next((e for e in q.runs if Q.is_running(e, record, machine)), None)
    rest, hold = Q.blocked(q, None, Q.hours_of(q, record)), Q._hold(q, record)
    own = rest["paused"] or bool(hold)
    ok = confirmed(record, st) if alive else None
    old = alive and ok is None and st["paused"] and not rest["paused"]
    if not alive and cur is None:
        text = "not at work"
    elif not alive and SV.read_stop(cur.path) is not None:
        text = f"{cur.name} is running, and stops at its next checkpoint"
    elif not alive and st["paused"] and st["mode"] == "now":
        text = f"{cur.name} is running, and the queue is not at work, so it does not stop it: quantabench-cli md pause {quoted(cur.path)}"
    elif cur is not None:
        text = f"{cur.name} is running" + ("" if not st["paused"] else " until it is done" if st["mode"] != "now" else
                                           ", and stops at its next checkpoint" if ok else "")
    else:
        text = "waits" if st["paused"] or own else "at work"
    if own:
        lifts = "quantabench-cli md queue resume" + ("" if machine == key() else f" --machine {machine}")
        text += f" ({rest['why']})" if rest["by"] in ("time", "hours") else (
            f" (paused by itself{' too' if st['paused'] else ''}{'' if rest['paused'] else ', because ' + hold}: {lifts})")
    if old:
        text += f"; it was started before this pause was known and does not follow it: quantabench-cli md queue pause --machine {machine}"
    elif alive and st["paused"] and ok is False:
        text += "; has not confirmed it"
    return {"part": "MD queue", "text": text, "confirmed": ok, "running": int(cur is not None), "own": own, "old": old, "held": alive}


def _campaign_parts(machine: str, st: Mapping, campaigns: Iterable[Path]) -> list[dict]:
    """The agents of ``machine`` in these campaign folders, from their lock files and runs. ``held``: whether "now" stops what is under way."""
    from . import campaign as C

    out = []
    for folder in campaigns:
        with contextlib.suppress(Exception):
            spec = C.Spec.load(folder)
            runs = C.observe(folder)
            for m in spec.machines:
                rec = C.agent_record(folder, m)
                if C.computer_of(rec, m) != machine:
                    continue
                mine = [r for r in runs if r.machine == m and r.state in ("running", "pausing", "building")]
                going, hand = [r.name for r in mine], C.by_hand(mine)
                its = st if key(m) == machine else state(machine, m)
                name = f"campaign {spec.name}" + ("" if key(m) == machine else f", as {m}")
                stops = ", ".join(f"quantabench-cli md pause {quoted(r.folder)}" for r in hand)
                typed = f"; this pause does not hold a run that was started in a terminal: {stops}" if hand and its["paused"] else ""
                if not C.agent_works(folder, m, rec, bool(going)):
                    left = [r for r in mine if r.state != "building" and r.folder]
                    if left:                                                    # typed in a terminal, or left by an agent that has ended
                        text = f"{', '.join(r.name for r in left)} under way; its agent is not running" + (typed or (
                            " and does not stop it: " + ", ".join(f"quantabench-cli md pause {quoted(r.folder)}" for r in left) if its["paused"] else ""))
                        out.append({"part": name, "text": text, "confirmed": None, "running": len(left), "own": False, "old": False, "held": False})
                    elif its["paused"] and rec.get("pid") and rec["alive"] is None:           # another computer's, silent for a day
                        text = f"nothing under way; {C.agent_silent(folder, m, rec)}" + (
                            "" if SEEN in rec else ", and its code is from before this pause")
                        out.append({"part": name, "text": text, "confirmed": confirmed(rec, its), "running": 0, "own": False, "old": False})
                    continue
                ok, own = confirmed(rec, its), bool(C.stop_reason(folder, m))
                old = ok is None and its["paused"] and not own
                text = f"{', '.join(going)} under way" if going else "nothing under way"
                text += " (it has a stop file of its own)" if own else ""
                if old:
                    text += ("; its agent's code is from before this pause and does not follow it: "
                             f"quantabench-cli campaign pause {quoted(folder)} --machine {m}")
                elif its["paused"] and ok is False:
                    text += "; its agent has not confirmed it"
                elif its["paused"] and not st["paused"]:
                    text += f"; {its['why']}: {resume_command(its, machine)}"
                out.append({"part": name, "text": text + typed, "confirmed": ok, "running": len(going), "own": own, "old": old,
                            "held": len(hand) < len(going)})
    return out


def _md_parts(st: Mapping, campaigns: Iterable[Path]) -> list[dict]:
    """The MD runs of this computer that belong neither to the queue nor to a campaign: started in the window, which stops and resumes them
    while it is open, or typed in a terminal. ``held``: whether "now" stops it."""
    from .. import settings
    from ..md import run_queue as Q
    from ..md import simulate
    from ..md import supervisor as SV

    out: list[dict] = []
    with contextlib.suppress(Exception):
        theirs, mine = [], {f.resolve(): f for f in simulate.attachable(settings.load().output_path())}
        with contextlib.suppress(Exception):                  # a run of the queue can be anywhere, and somebody may have resumed it by hand
            record, queue = Q.load_state(), Q.load().runs
            theirs = [e.path.resolve() for e in queue if Q.is_running(e, record)]
            mine.update({e.path.resolve(): e.path for e in queue})
        inside = [Path(c).resolve() for c in campaigns]
        for path, folder in mine.items():
            by = SV.run_by(folder)
            if by in ("", "elsewhere", "queue", "campaign") or by == "?" and (path in theirs or any(path.is_relative_to(c) for c in inside)):
                continue
            stop, held = f"quantabench-cli md pause {quoted(folder)}", by == "window"
            if not st["paused"]:
                text = "is running"
            elif SV.read_stop(folder) is not None:
                text = "is running, and stops at its next checkpoint"
            elif by == "window":
                text = (f"is running until it is done (to stop it at its next checkpoint: {stop})" if st["mode"] != "now" else
                        f"is running; the window stops it if one is open here, else: {stop}")
            elif by == "?":
                text = f"is running; it was started before this pause was known and does not follow it: {stop}"
            else:
                text = f"is running; this pause does not hold a run that was started in a terminal: {stop}"
            out.append({"part": f"MD run {folder.name}", "text": text, "confirmed": None, "running": 1, "own": False, "old": False, "held": held})
    return out


def campaign_folders() -> list[Path]:
    """The campaigns in the output folder."""
    from .. import settings
    from . import campaign as C

    with contextlib.suppress(Exception):
        return C.find_campaigns(settings.load().output_path())
    return []


def overview(machines: Iterable[str] | None = None, campaigns: Iterable[Path] | None = None) -> dict:
    """What ``machines paused`` and the Machines dock show: ``every`` (the pause of every computer, or None) and, per computer, its ``state``
    and its ``parts`` (worker, MD queue, this computer's other MD runs, campaigns: what each does, whether it has confirmed the pause and
    whether it is too old to)."""
    from . import control

    statuses = control.load_statuses()
    folders = campaign_folders() if campaigns is None else list(campaigns)
    rows, other = [], aliases(statuses)
    for m in computers(folders) if machines is None else [key(x) for x in machines]:
        st = state(m)
        named = [_worker_part(m, st, statuses.get(n), n) for n, on in other.items() if on == m]
        first = _worker_part(m, st, None if m in other else statuses.get(m))
        parts = [first if first or not named else None, *named, _queue_part(m, st), *(_md_parts(st, folders) if m == key() else []),
                 *_campaign_parts(m, st, folders)]
        rows.append({"machine": m, "here": m == key(), "state": st, "parts": [p for p in parts if p]})
    every = _read(None)
    return {"every": every if every["paused"] else None, "folder": str(root()), "computers": rows}


def notes_of(ov: Mapping) -> list[str]:
    """What of ``overview`` somebody who has just pressed the button should know: what still runs, what has a pause of its own, and what
    does not follow this pause."""
    many = len(ov["computers"]) > 1
    return [(f"{r['machine']}, " if many else "") + f"{p['part']}: {p['text']}." for r in ov["computers"] for p in r["parts"]
            if p["running"] or p["own"] or p["old"]]


def lines_of(row: Mapping) -> list[str]:
    """One computer of ``overview`` as text."""
    st = row["state"]
    head = row["machine"] + (" (this computer)" if row["here"] else "") + ": "
    head += f"paused ({st['why']}; {MODE_TEXT[st['mode']]})" if st["paused"] else "not paused"
    if st["every"] and st["computer"]:
        head += ", and paused by itself as well"
    return [head, *[f"    {p['part']}: {p['text']}" for p in row["parts"]]]


# ------------------------------------------------------------------------------------------------ command line
def _cli_set(args, paused: bool) -> int:
    mode = "now" if getattr(args, "now", False) else "drain"
    if args.all and args.name:
        print("give a computer's name or --all, not both", file=sys.stderr)
        return 2
    try:
        name = None if args.all else key(args.name)
        known, other = computers(), aliases()
        if name in other and not path_of(name).exists():
            print(f"{name} is a worker on {other[name]}: `machines {'pause' if paused else 'resume'} {other[name]}` is for all the work there, "
                  f"`worker {'pause' if paused else 'resume'} {name}` for this worker alone", file=sys.stderr)
            return 2
        if name is not None and name not in known and name not in other:
            print(f"no computer {name!r} is known (known: {', '.join(known)})", file=sys.stderr)
            return 2
        (set_every(paused, mode) if args.all else set_computer(name, paused, mode))
    except (PauseError, OSError) as exc:
        print(exc, file=sys.stderr)
        return 2
    ov = overview(None if args.all else [other.get(name, name)])
    if args.all:
        print("Every computer is paused: " + MODE_TEXT[mode] + ", nothing new starts." if paused else
              "The pause of every computer is lifted.")
    elif paused:
        print(f"{name} is paused, with all its work (worker, MD queue, campaigns): {MODE_TEXT[mode]}, nothing new starts.")
    else:
        still = state(name)
        print(f"{name}: its pause is lifted" + (f", but {still['why']}: {resume_command(still, name)}" if still["paused"] else "."))
    for row in ov["computers"]:
        print("\n".join("  " + line for line in lines_of(row)))
    if paused:
        others = [r["machine"] for r in ov["computers"] if not r["here"]]
        if others:
            print("Other computers follow when the settings folder has synced; one that is off or offline, when it is back. "
                  "`quantabench-cli machines paused` shows who has confirmed it.")
        if mode == "drain" and any(p["running"] and p.get("held", True) and not p["old"] for r in ov["computers"] for p in r["parts"]):
            print("To stop what is running as well, at its next checkpoint: the same command with --now.")
    elif any(p["part"] == "MD queue" and p["text"].startswith("not at work") for r in ov["computers"] if r["here"] for p in r["parts"]):
        print("The MD queue of this computer is not at work: quantabench-cli md queue start")
    return 0


def _cli_show(args) -> int:
    ov = overview()
    if args.json:
        print(json.dumps(ov, indent=1, default=str))
        return 0
    if ov["every"]:
        text = why({"every": ov["every"]})
        print(f"{text[:1].upper()}{text[1:]}.")
    for row in ov["computers"]:
        print("\n".join(lines_of(row)))
    return 0


def add_cli(sub) -> None:
    """``quantabench-cli machines pause|resume [NAME | --all]`` and ``machines paused`` (``control.add_machines_set``)."""
    for verb, paused in (("pause", True), ("resume", False)):
        p = sub.add_parser(verb, help=("pause all the work of a computer, or of every computer (worker, MD queue, campaigns)" if paused else
                                       "let a paused computer, or every computer, go on"),
                           description="No NAME: this computer. A computer's pause holds its worker, its MD run queue and its campaigns "
                                       "together; --all holds every computer. The pauses of each (worker pause, md queue pause, campaign pause) "
                                       "are separate and stay as they are. It is kept in the settings folder, so it reaches the other "
                                       "computers when that has synced, one that is off when it is back, and lasts until resume.")
        p.add_argument("name", nargs="?", help="computer (default: this one)")
        p.add_argument("--all", action="store_true", help="every computer" + ("" if paused else " (one that is paused by itself stays paused)"))
        if paused:
            g = p.add_mutually_exclusive_group()
            g.add_argument("--drain", action="store_true", help="molecules in progress and the current MD run finish (the default)")
            g.add_argument("--now", action="store_true", help="they stop at their next checkpoint; after resume an MD run goes on from there, "
                                                              "and a molecule starts again from the beginning")
        p.set_defaults(func=lambda a, paused=paused: _cli_set(a, paused))
    p = sub.add_parser("paused", help="which computers are paused, what still runs there, and who has confirmed it")
    p.add_argument("--json", action="store_true")
    p.set_defaults(func=_cli_show)
