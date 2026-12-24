"""``quantabench-cli md structure``: how a liquid and its surface are built, from a slab run's saved frames (``md.liquid_structure``,
MD-STRUCT-1)."""

from __future__ import annotations

import json
import sys


def register(msub) -> None:
    from .md import liquid_structure as L

    p = msub.add_parser("structure", help="how a simulated liquid is built: neighbours (g(r)), the molecules' shape (gauche and trans), and which "
                                          "groups its surface shows the vapour; from a slab run's frames",
                        description="Reads the frames a liquid slab saved; no new MD. Writes liquid_structure.md, .json and the curves as CSV "
                                    "files into the folder. docs/ENGINES.md says how each number is defined.")
    p.add_argument("dirs", nargs="+", metavar="DIR", help="folders of md liquid-slab; several give a table of all")
    p.add_argument("--frames", type=int, default=L.MAX_FRAMES, help=f"at most this many frames, spread over the production (default {L.MAX_FRAMES})")
    p.add_argument("--r-max", type=float, default=L.R_MAX, metavar="A", help=f"how far g(r) goes, Å (default {L.R_MAX:g})")
    p.add_argument("--json", action="store_true", help="print JSON instead of the report")
    p.add_argument("-q", "--quiet", action="store_true", help="no progress on stderr")
    p.set_defaults(func=run)


def run(args) -> int:
    from .md import liquid_structure as L

    done, failed = [], 0
    for d in args.dirs:
        def tick(i: int, n: int, d=d) -> None:
            if not args.quiet:
                print(f"\r  {str(d)[-60:]}: frame {i} of {n}", end="" if i < n else "\n", file=sys.stderr, flush=True)

        try:
            r = L.analyze(d, max_frames=max(5, args.frames), r_max=min(30.0, max(5.0, args.r_max)), progress=tick)
            L.write_report(d, r)
        except (L.StructureError, OSError) as exc:
            print(f"md structure: {exc}", file=sys.stderr)
            failed += 1
            continue
        done.append(r)
    if args.json:
        print(json.dumps(done if len(args.dirs) > 1 else done[0] if done else None, indent=1))
    elif len(done) == 1:
        print(L.format_report(done[0]))
    elif done:
        print(L.format_table(done))
    return 1 if failed else 0
