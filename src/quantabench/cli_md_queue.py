"""``quantabench-cli md queue``: the run queue (RUN-QUEUE-1, ``md.run_queue``). The window's side is the Run queue dock."""

from __future__ import annotations

import sys

EPILOG = """examples:
  quantabench-cli md queue add runs/ether_r1 runs/ether_r2 --start
  quantabench-cli md queue                      what runs, what waits, when it is done
  quantabench-cli md queue pause --now          stop the current run at its next pause point
  quantabench-cli md queue resume
  quantabench-cli md queue pause --at 11:00     the computer is yours from 11:00: the run stops with a checkpoint
  quantabench-cli md queue resume --at 23:00    ... and the queue goes on tonight
  quantabench-cli md queue hours 22:00-07:00    work at night only
A run is named by its number in the list, its folder's name or its id."""


def register(msub) -> None:
    import argparse

    p = msub.add_parser("queue", help="run MD folders one after another on this computer, with the window closed",
                        description="The run queue: prepared run folders, worked through one at a time by a process of its own. After each "
                                    "run its analysis is made. Without a command it shows the queue.",
                        epilog=EPILOG, formatter_class=argparse.RawDescriptionHelpFormatter)
    machine = argparse.ArgumentParser(add_help=False)
    machine.add_argument("--machine", default="", metavar="NAME", help="another computer's queue, when the settings folder is shared "
                                                                       "(default: this computer)")
    p.set_defaults(func=run, queue_cmd="list", machine="", json=False, log=False)
    sub = p.add_subparsers(dest="queue_cmd", metavar="COMMAND")
    a = sub.add_parser("list", parents=[machine], help="show the queue (what md queue alone does)")
    a.add_argument("--json", action="store_true", help="print JSON instead of the table")
    a.add_argument("--log", action="store_true", help="also print the end of the queue's log")
    a = sub.add_parser("add", parents=[machine], help="put run folders at the end of the queue")
    a.add_argument("dirs", nargs="+", metavar="DIR", help="run folders (md setup, md liquid-slab and the others, or Simulate's Write)")
    a.add_argument("--first", action="store_true", help="before the runs that wait")
    a.add_argument("--variant", default="", metavar="NAME", help="the engine variant, as for md run (default: md run chooses)")
    a.add_argument("--priority", default="", metavar="LEVEL", help="the process priority, as for md run (default: the settings')")
    a.add_argument("--no-analysis", action="store_true", help="do not make the run's analysis when it is done")
    a.add_argument("--code", default=None, metavar="DIR", help="a folder with a frozen quantabench to run with; 'none' for the installed one "
                                                               "(default: a code folder beside the runs, when there is one)")
    a.add_argument("--start", action="store_true", help="also start the queue")
    a = sub.add_parser("remove", parents=[machine], help="take runs off the list (their folders stay)")
    a.add_argument("runs", nargs="+", metavar="RUN")
    a = sub.add_parser("move", parents=[machine], help="put a run at another place in the list")
    a.add_argument("run", metavar="RUN")
    a.add_argument("place", type=int, metavar="PLACE", help="1 is the top; a run cannot go above the one that runs now")
    a = sub.add_parser("retry", parents=[machine], help="let a failed run wait again")
    a.add_argument("run", metavar="RUN")
    sub.add_parser("clear", parents=[machine], help="take the finished and the failed runs off the list")
    a = sub.add_parser("on-failure", parents=[machine], help="what the queue does when a run fails")
    a.add_argument("what", choices=("continue", "stop"), help="continue: go on with the next run (the default); stop: wait for resume")
    a = sub.add_parser("start", help="start this computer's queue in a process of its own, which goes on when the terminal closes")
    a.add_argument("--stay", action="store_true", help="stay when nothing waits any more, for runs that are added later")
    a = sub.add_parser("work", help="work through the queue in this terminal (what start does in the background)")
    a.add_argument("--stay", action="store_true", help="stay when nothing waits any more, for runs that are added later")
    a = sub.add_parser("pause", parents=[machine], help="start no new run; the current one finishes")
    a.add_argument("--now", action="store_true", help="also stop the current run at its next pause point, with a checkpoint")
    a.add_argument("--at", default="", metavar="TIME", help="pause at this time instead (11:00, 2027-01-02 08:00, +3h): the current run then stops with a "
                                                            "checkpoint; 'never' takes the time away")
    a = sub.add_parser("resume", parents=[machine], help="go on, with a paused run first where it stands in the list")
    a.add_argument("--at", default="", metavar="TIME", help="go on at this time instead, by itself (23:00, +8h); 'never' takes the time away")
    a = sub.add_parser("hours", parents=[machine], help="the hours the queue may work",
                       description="The hours the queue may work. Outside them it rests: the current run stops with a checkpoint and goes on from there. "
                                   "Without anything it shows the queue's times.")
    a.add_argument("hours", nargs="?", default="", metavar="HOURS", help="HH:MM-HH:MM (22:00-07:00 goes over midnight), machine: the computer's Time window "
                                                                         "in Machines (the default), or any")
    g = a.add_mutually_exclusive_group()
    g.add_argument("--finish-first", action="store_true", default=None, help="when it is time to pause, let the current run finish")
    g.add_argument("--checkpoint", dest="finish_first", action="store_false", help="when it is time to pause, stop the current run with a checkpoint (the default)")


def table(ov: dict) -> str:
    from .md import run_queue as Q

    rows = [["#", "Run", "State", "ns", "Start", "End", "Result"]]
    for r in ov["rows"]:
        ns = "" if not r["ns_total"] else f"{r['ns_done'] or 0:.3g} / {r['ns_total']:.3g}"
        rows.append([str(r["n"]), r["name"], r["state"], ns, (r["started"] or "")[5:16].replace("T", " ") or about(Q, r["start_at"]),
                     (r["ended"] or "")[5:16].replace("T", " ") or about(Q, r["end_at"]), (r["error"] or r["result"] or r["analysis"])[:90]])
    wide = [max(len(r[i]) for r in rows) for i in range(len(rows[0]))]
    return "\n".join("  ".join(c.ljust(w) for c, w in zip(r, wide, strict=True)).rstrip() for r in rows)


def about(Q, t) -> str:
    return f"~{Q.clock_text(t)}" if t else ""


def at(Q, text: str) -> float | None:
    return None if text.strip().lower() == "never" else Q.parse_time(text)


def run(args) -> int:
    from .md import run_queue as Q

    cmd = args.queue_cmd or "list"
    machine = getattr(args, "machine", "") or None
    try:
        if cmd == "list":
            ov = Q.overview(machine)
            if args.json:
                print(Q.to_json(ov))
                return 0
            print(f"{ov['machine']}: {Q.headline(ov)}")
            if ov["rows"]:
                print(table(ov))
            if ov["next_pause"] or ov["resume_at"] or ov["rest"]["by"] in ("time", "hours"):
                print(ov["plan"])
            for name in ov["conflicts"]:
                print(f"warning: {name}: two computers changed the queue at the same time; the list above may lack one of the changes", file=sys.stderr)
            if args.log:
                print("\n".join(["", *Q.log_tail(machine, 40)]))
        elif cmd == "add":
            code = "" if (args.code or "").lower() == "none" else args.code
            new = Q.add(args.dirs, machine, first=args.first, variant=args.variant, priority=args.priority, analyze=not args.no_analysis, code=code)
            for e in new:
                print(f"added {e.name}" + (f" (runs with the QuantaBench in {e.code})" if e.code else ""))
            if args.start:
                print(Q.start() if machine in (None, Q.machine_name()) else "Start the queue on that computer: md queue start")
        elif cmd == "remove":
            print("removed " + ", ".join(e.name for e in Q.remove(args.runs, machine)))
        elif cmd == "move":
            print(f"now number {Q.move(args.run, args.place, machine)}")
        elif cmd == "retry":
            print(f"{Q.retry(args.run, machine).name} waits again")
        elif cmd == "clear":
            print(f"{Q.clear_finished(machine)} taken off the list")
        elif cmd == "on-failure":
            Q.set_on_failure(args.what, machine)
            print("the queue goes on after a failed run" if args.what == "continue" else "the queue holds after a failed run")
        elif cmd == "start":
            print(Q.start(stay=args.stay))
        elif cmd == "work":
            Q.Worker(stay=args.stay).work()
        elif cmd == "pause":
            print("\n".join(Q.plan(machine, pause_at=at(Q, args.at)) if args.at else Q.pause(machine, now=args.now)))
        elif cmd == "resume":
            print("\n".join(Q.plan(machine, resume_at=at(Q, args.at)) if args.at else Q.resume(machine)))
        elif cmd == "hours":
            print("\n".join(Q.plan(machine, hours=args.hours or None, finish_first=args.finish_first) if args.hours or args.finish_first is not None
                            else [Q.plan_text(Q.load(machine))]))
    except Q.QueueError as exc:
        print(f"md queue: {exc}", file=sys.stderr)
        return 2
    except KeyboardInterrupt:
        return 130
    return 0
