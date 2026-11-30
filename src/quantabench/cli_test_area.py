"""``quantabench-cli md test-area`` (SIGMA-TA): σ by the test-area method on a liquid-slab run's saved frames.

    quantabench-cli md test-area DIR [--epsilon 2e-4 [E ...]] [--engine lammps|openmm] [--platform Reference|CPU]
        [--threads N] [--stride K] [--max-frames N] [--skip-ns X] [--block-ns 1] [--analyze-only] [--json]

Writes ``test_area_frames_<engine>.txt`` (the energies, resumable), ``test_area.json`` and ``test_area.md`` in DIR
(``md.test_area``). Several ``--epsilon`` values are the ε test: σ for each on the same frames; the first is the one
reported. Kept apart from ``md surface-tension`` for now; its report gets the line later.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path


def register(msub) -> None:
    from .md import test_area as TA

    ta = msub.add_parser("test-area", help="σ by the test-area method (Gloor et al. 2005) on the saved slab frames, "
                                           "in double precision (a third estimator beside the pressure tensor)")
    ta.add_argument("dir")
    ta.add_argument("--epsilon", type=float, nargs="+", metavar="E",
                    help=f"relative area change(s) of each interface, x and y by sqrt(1 +- E), z by 1/(1 +- E) "
                         f"(default {TA.EPSILON:g}, from the epsilon test; several: the epsilon test, the first is "
                         "reported)")
    ta.add_argument("--engine", choices=TA.ENGINES, default="lammps",
                    help="energies by a LAMMPS rerun (double precision, the default) or OpenMM (its environment)")
    ta.add_argument("--platform", choices=TA.OPENMM_PLATFORMS, default="Reference",
                    help="--engine openmm: Reference (double precision, slow) or CPU (single precision, double "
                         "accumulation)")
    ta.add_argument("--threads", type=int, help="threads of the energy engine (default 2)")
    ta.add_argument("--stride", type=int, default=1, help="every Nth production frame (default all)")
    ta.add_argument("--max-frames", type=int, help="at most this many production frames (a quick look)")
    ta.add_argument("--skip-ns", type=float, help="time skipped before averaging (default: the setup's settle time)")
    ta.add_argument("--block-ns", type=float, default=1.0, help="block length for the error bar (default 1 ns)")
    ta.add_argument("--lammps", help="the lmp executable (default: the one QuantaBench finds)")
    ta.add_argument("--analyze-only", action="store_true", help="only the report, from the energies already computed")
    ta.add_argument("--json", action="store_true", help="print the full JSON report")
    ta.set_defaults(func=_test_area)


def _test_area(args) -> int:
    from .md import test_area as TA

    folder = Path(args.dir).expanduser()
    if not (folder / "slab_box.txt").is_file():
        print(f"{folder}: no slab_box.txt (has the slab part run yet?)", file=sys.stderr)
        return 2
    eps = list(args.epsilon) if args.epsilon else [TA.EPSILON]
    if not args.analyze_only:
        try:
            res = TA.compute(folder, eps, engine=args.engine, platform=args.platform, threads=args.threads,
                             stride=args.stride, skip_ns=args.skip_ns, max_frames=args.max_frames, lammps=args.lammps,
                             echo=lambda m: print(m, file=sys.stderr))
        except (RuntimeError, OSError, ValueError) as exc:
            print(f"{folder}: the test-area energies failed: {exc}", file=sys.stderr)
            return 1
        if res["frames"]:
            print(f"  {res['frames']} frames by {res['engine']} in {res['seconds']:.0f} s -> {res['file']}",
                  file=sys.stderr)
    try:
        r = TA.analyze(folder, engine=args.engine, platform=args.platform, eps=eps[0], skip_ns=args.skip_ns,
                       block_ns=args.block_ns)
    except (ValueError, OSError) as exc:
        print(f"{folder}: {exc}", file=sys.stderr)
        return 1
    js, md = TA.write_report(folder, r)
    if args.json:
        print(json.dumps(r, indent=1, default=float))
    else:
        _print(TA.format_report(r))
        print(f"Wrote {js.name} and {md.name} to {folder}")
    return 0


def _print(text: str) -> None:
    """Print, replacing what the console's encoding cannot show (σ, ε in a cp1252 console or a redirected one)."""
    try:
        print(text)
    except UnicodeEncodeError:
        enc = sys.stdout.encoding or "ascii"
        print(text.encode(enc, "replace").decode(enc, "replace"))
