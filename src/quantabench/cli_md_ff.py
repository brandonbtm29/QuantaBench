"""``quantabench-cli md ff-gradients``, ``md ff-reweight`` and ``md ff-step``: what bulk-liquid runs with saved frames say
about their force field (``md.reweight``; FF-3)."""

from __future__ import annotations

import json
import os
import re
import sys
from pathlib import Path

NAMES = ("epsilon:TYPE, sigma:TYPE, charge:A/B (moved from every B to every A bonded to it), V1:LABEL to V4:LABEL; "
         "patterns with * and ? work: 'epsilon:*'")


def register(msub) -> None:
    from .md.reweight import PRIOR, TOLERANCE

    def common(p, several: bool) -> None:
        if several:
            p.add_argument("dirs", nargs="+", metavar="DIR", help="bulk-liquid folders with frames (--frames-ps)")
        else:
            p.add_argument("dir", metavar="DIR", help="a bulk-liquid folder with frames (--frames-ps)")
        p.add_argument("--jobs", type=int, help="processes for the frames' sums (default: the cores less two); they are "
                                                "kept in the folder, so this is needed once")
        p.add_argument("--stride", type=int, default=1, help="use every Nth frame (default 1)")
        p.add_argument("--force", action="store_true", help="go on when the frames' energies do not match the run's own")
        p.add_argument("--json", action="store_true")

    g = msub.add_parser("ff-gradients", help="how fast the density and the heat of vaporization change with each force field "
                                             "parameter, from one bulk-liquid run")
    common(g, True)
    g.add_argument("--params", nargs="+", metavar="NAME", help=f"only these (default: all). {NAMES}")
    g.add_argument("--best", type=int, metavar="N", help="list only the N strongest")
    g.set_defaults(func=_gradients)
    r = msub.add_parser("ff-reweight", help="what a bulk-liquid run would have given with other parameters")
    common(r, False)
    r.add_argument("--set", nargs="+", required=True, metavar="NAME=VALUE", dest="values",
                   help=f"new values; NAME=+2%% or NAME=-0.5%% for a relative change. {NAMES}")
    r.set_defaults(func=_reweight)
    s = msub.add_parser("ff-step", help="the next force field to try: a least-squares step of a few parameters, shared by "
                                        "several liquids, to their measured densities and heats of vaporization")
    common(s, True)
    s.add_argument("--params", nargs="+", required=True, metavar="NAME", help=f"the parameters to change. {NAMES}")
    s.add_argument("--prior", nargs="+", default=[], metavar="KIND=WIDTH",
                   help="how far a parameter may be expected to move: " + ", ".join(
                       f"{k}={v:g}" for k, v in PRIOR.items()) + " (fractions of epsilon and sigma, e, kcal/mol)")
    s.add_argument("--tolerance", nargs="+", default=[], metavar="KIND=VALUE",
                   help="how closely to match: " + ", ".join(f"{k}={v:g}" for k, v in TOLERANCE.items())
                        + " (a fraction of the density, kJ/mol)")
    s.add_argument("--max-move", type=float, default=1.0, help="at most this many prior widths per parameter (default 1)")
    s.add_argument("-o", "--out", metavar="FOLDER", help="write the report and one overrides file per run here, for "
                                                         "md bulk-liquid --overrides")
    s.set_defaults(func=_step)


def _load(dirs, args) -> list:
    from .md import reweight as R

    jobs = args.jobs or max(1, (os.cpu_count() or 2) - 2)
    out = []
    for d in dirs:
        folder = Path(d).expanduser()
        shown = [0]

        def progress(done: int, total: int, folder=folder, shown=shown) -> None:
            if 10 * done // total > shown[0]:
                shown[0] = 10 * done // total
                print(f"{folder.name}: {done} of {total} frames", file=sys.stderr, flush=True)

        out.append(R.load(folder, jobs=jobs, stride=max(1, args.stride), progress=progress, force=args.force))
    return out


def _guard(f):
    def run(args) -> int:
        from .md import sim

        try:
            return f(args)
        except (ValueError, sim.RunError, OSError, KeyError, StopIteration) as exc:
            print(f"Refused: {exc}", file=sys.stderr)
            return 2
    return run


@_guard
def _gradients(args) -> int:
    from .md import reweight as R

    out = []
    for run in _load(args.dirs, args):
        params = R.select(R.parameters(run.tm), args.params) if args.params else None
        grads = R.gradients(run, params)
        if args.json:
            out.append({"run": run.name, "molecule": run.tm.name, "values": run.values, "errors": run.errors,
                        "gradients": [{"parameter": g.parameter.name, "value": g.value, "unit": g.parameter.unit,
                                       "slope": g.slope, "error": g.error} for g in grads]})
        else:
            print(R.gradients_report(run, grads, args.best))
    if args.json:
        print(json.dumps(out, indent=1))
    return 0


def parse_changes(tm, texts) -> dict:
    """{Parameter: new value} of ``NAME=VALUE`` texts; ``+2%`` and ``-2%`` are relative to the run's value."""
    from .md import reweight as R

    params = R.parameters(tm)
    out = {}
    for t in texts:
        name, eq, value = t.rpartition("=")
        m = re.fullmatch(r"([+-]?[0-9.]+(?:[eE][+-]?[0-9]+)?)(%?)", value.strip())
        if not eq or not m:
            raise R.ReweightError(f"--set {t!r}: NAME=VALUE, or NAME=+2% for a relative change")
        for p in R.select(params, [name.strip()]):
            v = float(m[1])
            if m[2]:
                if p.kind == "charge":
                    raise R.ReweightError(f"--set {t!r}: a moved charge has no percentage; give it in e")
                v = p.value(tm) * (1.0 + v / 100.0)
            out[p] = v
    return out


@_guard
def _reweight(args) -> int:
    from .md import reweight as R

    run, = _load([args.dir], args)
    changes = parse_changes(run.tm, args.values)
    r = R.reweight(run, changes)
    if args.json:
        print(json.dumps({"run": run.name, "changes": {p.name: v for p, v in changes.items()}, **r}, indent=1))
    else:
        print(R.reweight_report(run, changes, r))
    return 0


def _pairs(texts, known, what: str) -> dict[str, float]:
    out = {}
    for t in texts:
        k, eq, v = t.partition("=")
        if not eq or k not in known:
            raise ValueError(f"{what} {t!r}: one of {', '.join(known)}, as {next(iter(known))}=0.1")
        out[k] = float(v)
    return out


@_guard
def _step(args) -> int:
    from .md import reweight as R

    priors = _pairs(args.prior, R.PRIOR, "--prior")
    tol = _pairs(args.tolerance, R.TOLERANCE, "--tolerance")
    runs = _load(args.dirs, args)
    every: list = []
    for run in runs:
        every += [p for p in R.parameters(run.tm) if p not in every]
    step = R.fit_step(runs, R.select(every, args.params), priors=priors, tolerance=tol, max_move=args.max_move)
    text = R.step_report(step, runs)
    print(R.step_json(step) if args.json else text)
    if args.out:
        out = Path(args.out).expanduser()
        out.mkdir(parents=True, exist_ok=True)
        (out / "ff_step.md").write_text(text, encoding="utf-8")
        (out / "ff_step.json").write_text(R.step_json(step) + "\n", encoding="utf-8")
        names = ["ff_step.md", "ff_step.json"]
        for run in runs:
            ch = R.step_changes(step, run)
            if ch:
                what = ", ".join(f"{p.name}={v:.5g}" for p, v in ch.items())
                name = f"{run.name}.overrides.json"
                o = R.next_overrides(run, ch, f"md ff-step from {len(runs)} run(s): {what}")
                (out / name).write_text(json.dumps(o, indent=1) + "\n", encoding="utf-8")
                names.append(name)
        print(f"Wrote {', '.join(names)} to {out}", file=sys.stderr)
    return 0
