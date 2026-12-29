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
the molecules in progress stop at their next checkpoint, and the current MD run stops at its next pause point with a checkpoint. Both go on
from there when the pause is lifted.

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
WSL = "-wsl"
NAME_RE = re.compile(r"[a-z0-9][a-z0-9._+-]{0,59}")
_last: dict[Path, dict] = {}            # what each file said when it could last be read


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


def _read(name: str | None) -> dict:
    """What the file of ``name`` says now. A file that cannot be read counts as it did before; in a process that has not read it yet it
    counts as a pause, because somebody has set one there before (``broken`` names it, and resuming writes it anew)."""
    path = path_of(name)
    try:
        best = _load(path, tries=5)
    except (OSError, ValueError):
        return _last.get(path) or {"paused": True, "mode": "drain", "at": 0.0, "since": "", "by": "", "broken": str(path)}
    with contextlib.suppress(OSError):
        for p in path.parent.glob(f"{path.stem}.sync-conflict-*{path.suffix}"):
            with contextlib.suppress(OSError, ValueError):
                d = _load(p)
                if d is not None and (best is None or d["at"] > best["at"]):
                    best = d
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
    """Pause one computer (None: this one), or let it go on (it stays paused while every computer is). A WSL2 instance goes on with its
    Windows computer: the pause of either holds it, so both are lifted."""
    k = key(name)
    if not paused:
        for other in _names(k, ()):
            if other != k and _read(other)["paused"]:
                _write(other, False, mode, by)
    return _write(k, paused, mode, by)


def lift(machine: str | None, st: Mapping) -> str:
    """Lift the pause that ``st`` (``state``) shows for ``machine``, and say so."""
    if st.get("every"):
        set_every(False)
        rest = state(machine)
        return "Resumed every computer." + (f" {key(machine)} stays paused by itself." if rest["paused"] else "")
    for name in st.get("holding") or [machine]:
        set_computer(name, False)
    return f"Resumed {key(machine)}, with its worker, its MD queue and its campaigns."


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
    so) and ``at`` ({file: time of its last change}: ``seen``). Never raises."""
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
           "why": "", "every": every, "computer": own, "holding": holding, "at": {n: d["at"] for n, d in files.items() if d["at"]}}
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
    who = "every computer is paused" if st.get("every") else "the computer is paused"
    when = _clock(d.get("since") or "")
    return who + (f" since {when}" if when else "") + (f", from {d['by']}" if d.get("by") else "")


def resume_command(st: Mapping, machine: str | None = None) -> str:
    """The command that lifts the pause ``st`` of ``machine``."""
    name = "" if machine in (None, "", "local") or key(machine) == key() else f" {key(machine)}"
    return "quantabench-cli machines resume" + (" --all" if st.get("every") else name)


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
def computers() -> list[str]:
    """This computer, then every other one that the settings folder knows of."""
    from .. import settings
    from ..md import run_queue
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
    here = key()
    keys = {settings.machine_key(n) for n in names if n} - {here, "", "local"}
    return [here, *sorted(keys)]


def _worker_part(machine: str, st: Mapping, record: Mapping | None) -> dict | None:
    """The worker from its status file (``machines/status``): what it last said, at ``said``."""
    if not record:
        return None
    ok, n = confirmed(record, st), len(record.get("running") or [])
    own = bool(record.get("own_paused") if ok is not None else record.get("paused"))
    said = f"last heard from {_clock(str(record.get('updated') or '')) or 'at an unknown time'}"
    old = ok is None and st["paused"] and not own
    if record.get("event") == "stop":
        text, ok, old, n = f"not running ({said})", None, False, 0
    elif old:
        text = f"{said}, from a QuantaBench that does not know this pause: quantabench-cli worker pause {machine}"
    elif st["paused"] and ok:
        text = f"{n} job{'' if n == 1 else 's'} in progress" if n else "has stopped"
    elif st["paused"]:
        text = "is paused by itself" if ok is None else f"has not confirmed it ({said})"
    else:
        text = f"is paused by itself (quantabench-cli worker resume {machine})" if own else said
    return {"part": "worker", "text": text, "confirmed": ok, "running": n, "own": own, "old": old}


def _queue_part(machine: str, st: Mapping) -> dict | None:
    """The MD run queue from its two files."""
    from ..md import run_queue as Q

    try:
        q = Q.load(machine)
    except Q.QueueError as exc:
        return {"part": "MD queue", "text": str(exc), "confirmed": None, "running": 0, "own": False, "old": False}
    record = Q.load_state(machine)
    if not q.runs:
        return None
    alive = Q.worker_alive(machine, record)
    cur = next((e for e in q.runs if Q.is_running(e, record, machine)), None)
    own = Q.blocked(q)["paused"]
    ok = confirmed(record, st) if alive else None
    old = alive and ok is None and st["paused"] and not own
    if not alive and cur is None:
        text = "not at work"
    elif cur is not None:
        text = f"{cur.name} is running" + ("" if not st["paused"] else ", and stops at its next checkpoint" if st["mode"] == "now" and ok
                                           else " until it is done")
    else:
        text = "waits" if st["paused"] or own else "at work"
    if own:
        text += " (paused by itself too)" if st["paused"] else " (paused by itself)"
    if old:
        text += f"; it was started before this pause was known and does not follow it: quantabench-cli md queue pause --machine {machine}"
    elif alive and st["paused"] and ok is False:
        text += "; has not confirmed it"
    return {"part": "MD queue", "text": text, "confirmed": ok, "running": int(cur is not None), "own": own, "old": old}


def _campaign_parts(machine: str, st: Mapping, campaigns: Iterable[Path]) -> list[dict]:
    """The agents of ``machine`` in these campaign folders, from their lock files and runs."""
    from .. import settings
    from . import campaign as C

    out = []
    for folder in campaigns:
        with contextlib.suppress(Exception):
            spec = C.Spec.load(folder)
            m = next((n for n in spec.machines if settings.machine_key(n) == machine), None)
            rec = C.agent_record(folder, m) if m else {}
            if not rec.get("pid") or rec.get("alive") is False:
                continue
            ok, own = confirmed(rec, st), bool(C.stop_reason(folder, m))
            going = [r.name for r in C.observe(folder) if r.machine == m and r.state in ("running", "pausing", "building")]
            old = ok is None and st["paused"] and not own
            text = (f"{', '.join(going)} under way" if going else "nothing under way") + (" (it has a stop file of its own)" if own else "")
            if old:
                text += ("; its agent's code is from before this pause and does not follow it: "
                         f"quantabench-cli campaign pause {settings.portable(folder)} --machine {m}")
            elif st["paused"] and ok is False:
                text += "; its agent has not confirmed it"
            out.append({"part": f"campaign {spec.name}", "text": text, "confirmed": ok, "running": len(going), "own": own, "old": old})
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
    and its ``parts`` (worker, MD queue, campaigns: what each does, whether it has confirmed the pause and whether it is too old to)."""
    from . import control

    statuses = control.load_statuses()
    folders = campaign_folders() if campaigns is None else list(campaigns)
    rows = []
    for m in computers() if machines is None else [key(x) for x in machines]:
        st = state(m)
        parts = [_worker_part(m, st, statuses.get(m)), _queue_part(m, st), *_campaign_parts(m, st, folders)]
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
        known = computers()
        if name is not None and name not in known:
            print(f"no computer {name!r} is known (known: {', '.join(known)})", file=sys.stderr)
            return 2
        (set_every(paused, mode) if args.all else set_computer(name, paused, mode))
    except (PauseError, OSError) as exc:
        print(exc, file=sys.stderr)
        return 2
    ov = overview(None if args.all else [name])
    if args.all:
        print("Every computer is paused: " + MODE_TEXT[mode] + ", nothing new starts." if paused else
              "The pause of every computer is lifted.")
    elif paused:
        print(f"{name} is paused, with all its work (worker, MD queue, campaigns): {MODE_TEXT[mode]}, nothing new starts.")
    else:
        still = state(name)
        print(f"{name}: its pause is lifted" + (f", but {still['why']}: quantabench-cli machines resume --all" if still["every"] else "."))
    for row in ov["computers"]:
        print("\n".join("  " + line for line in lines_of(row)))
    if paused:
        others = [r["machine"] for r in ov["computers"] if not r["here"]]
        if others:
            print("Other computers follow when the settings folder has synced; one that is off or offline, when it is back. "
                  "`quantabench-cli machines paused` shows who has confirmed it.")
        if mode == "drain" and any(p["running"] for r in ov["computers"] for p in r["parts"]):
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
        print(f"Every computer is paused: {why({'every': ov['every']})}")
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
            g.add_argument("--now", action="store_true", help="they stop at their next checkpoint, and go on from there after resume")
        p.set_defaults(func=lambda a, paused=paused: _cli_set(a, paused))
    p = sub.add_parser("paused", help="which computers are paused, what still runs there, and who has confirmed it")
    p.add_argument("--json", action="store_true")
    p.set_defaults(func=_cli_show)
