"""``quantabench-cli md ff-gradients``, ``md ff-reweight``, ``md ff-step`` and ``md ff-surrogate``: what bulk-liquid runs say
about their force field (``md.reweight``, ``md.ff_surrogate``; FF-3)."""

from __future__ import annotations

import json
import os
import re
import sys
from pathlib import Path

NAMES = ("epsilon:TYPE, sigma:TYPE, charge:A/B (moved from every B to every A bonded to it), V1:LABEL to V4:LABEL; "
         "patterns with * and ? work: 'epsilon:*'")
RINGS = ("treat the atoms of a perfluorinated ring as types of their own (ring6_C and ring6_F for a ring of six), in runs made without them "
         "too; happens by itself when a parameter names one, and where runs are fitted together also when one of them has them")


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
        p.add_argument("--ring-types", action="store_true", help=RINGS)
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
    m = msub.add_parser("ff-surrogate", help="the force field that all the runs of a refit point to: learns how the density and the "
                                             "heat of vaporization depend on the parameters, checks itself, and names the runs to do next")
    m.add_argument("dirs", nargs="+", metavar="DIR", help="every bulk-liquid folder of the refit, whatever its overrides; folders with "
                                                          "frames (--frames-ps) count for more")
    m.add_argument("--params", nargs="+", default=[], metavar="NAME",
                   help=f"the parameters to learn (default: those in which the runs differ). {NAMES}")
    m.add_argument("--prior", nargs="+", default=[], metavar="KIND=WIDTH", help="as for ff-step")
    m.add_argument("--tolerance", nargs="+", default=[], metavar="KIND=VALUE", help="as for ff-step")
    m.add_argument("--max-move", type=float, help="search at most this many prior widths from the force field (default: 3, or as far as "
                                                   "a run has been)")
    m.add_argument("--next", type=int, default=1, metavar="N", help="name N sets to run next, the best one first (default 1)")
    m.add_argument("--at", nargs="+", default=[], metavar="NAME=VALUE", help="also say what to expect with these values (the other "
                                                                             "parameters as in the force field)")
    m.add_argument("--jobs", type=int, help="processes for the frames' sums (default: the cores less two)")
    m.add_argument("--stride", type=int, default=1, help="use every Nth frame (default 1)")
    m.add_argument("--ring-types", action="store_true", help=RINGS)
    m.add_argument("--force", action="store_true", help="go on when a run's frames do not match its own energies")
    m.add_argument("--json", action="store_true")
    m.add_argument("-o", "--out", metavar="FOLDER", help="write the report and an overrides file per set and liquid here, for "
                                                         "md bulk-liquid --overrides")
    m.set_defaults(func=_surrogate)


def _load(dirs, args, read=None, names=(), together=True) -> list:
    """The runs in ``dirs``; ``names``: the parameters that the command names, which may ask for the types of a ring. ``together``: the
    runs are fitted together, so that one with ring types means all of them."""
    from .md import basis_sums as B
    from .md import reweight as R
    from .md import ring_types as RT

    read = read or R.load
    jobs = args.jobs or max(1, (os.cpu_count() or 2) - 2)
    rings = args.ring_types or RT.asked(names) or (together and any(B.has_ring_types(Path(d).expanduser()) for d in dirs))
    out = []
    for d in dirs:
        folder = Path(d).expanduser()
        shown = [0]

        def progress(done: int, total: int, folder=folder, shown=shown) -> None:
            if 10 * done // total > shown[0]:
                shown[0] = 10 * done // total
                print(f"{folder.name}: {done} of {total} frames", file=sys.stderr, flush=True)

        out.append(read(folder, jobs=jobs, stride=max(1, args.stride), progress=progress, force=args.force,
                        ring_types=rings))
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
    for run in _load(args.dirs, args, names=args.params or (), together=False):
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

    run, = _load([args.dir], args, names=args.values)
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
    runs = _load(args.dirs, args, names=args.params)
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


@_guard
def _surrogate(args) -> int:
    from .md import ff_surrogate as S
    from .md import reweight as R

    if args.next < 1:
        raise ValueError("--next: 1 or more")
    runs = _load(args.dirs, args, S.read, names=[*args.params, *args.at])
    s = S.build(runs, args.params, priors=_pairs(args.prior, R.PRIOR, "--prior"),
                tolerance=_pairs(args.tolerance, R.TOLERANCE, "--tolerance"))
    rows = S.left_out(s)
    fit = any(k in q.processes for q in s.liquids for k in q.measured)
    best = S.best(s, args.max_move) if fit else None
    sets = S.proposals(s, best, args.next, args.max_move) if fit else []
    files: dict[str, dict] = {}
    for i, x in enumerate(sets, 1):
        what = ", ".join(f"{p.name}={v:.5g}" for p, v in s.space.values(x).items())
        for q in s.liquids:
            slug = re.sub(r"[^A-Za-z0-9._-]+", "-", q.name).strip("-")
            files[f"set{i}-{slug}.overrides.json"] = S.overrides(q, s, x, f"md ff-surrogate from {len(runs)} run(s), set {i}: {what}")
    text = S.report(s, rows, best, sets, list(files) if args.out else ())
    if args.at:
        changes = {}
        for q in s.liquids:
            changes.update(parse_changes(q.base, [t for t in args.at if R.select(s.space.parameters, [t.rpartition("=")[0].strip()])
                                                  and any(p in R.parameters(q.base) for p in R.select(s.space.parameters, [t.rpartition("=")[0].strip()]))]))
        x = s.space.x(changes)
        text += "\nAt " + ", ".join(f"`{p.name}` = {v:.5g}" for p, v in changes.items()) + ":\n\n"
        for q in s.liquids:
            text += f"- {q.name}: " + ", ".join(f"{'density' if k == 'density' else 'heat of vaporization'} {y:.{4 if k == 'density' else 2}f} ± "
                                                f"{e:.{4 if k == 'density' else 2}f} {R.UNITS[k]}" for k, (y, e) in q.at(x).items()) + "\n"
    print(S.to_json(s, rows, best, sets) if args.json else text)
    if args.out:
        out = Path(args.out).expanduser()
        out.mkdir(parents=True, exist_ok=True)
        (out / "ff_surrogate.md").write_text(text, encoding="utf-8")
        (out / "ff_surrogate.json").write_text(S.to_json(s, rows, best, sets) + "\n", encoding="utf-8")
        for name, o in files.items():
            (out / name).write_text(json.dumps(o, indent=1) + "\n", encoding="utf-8")
        print(f"Wrote {', '.join(['ff_surrogate.md', 'ff_surrogate.json', *files])} to {out}", file=sys.stderr)
    return 0
