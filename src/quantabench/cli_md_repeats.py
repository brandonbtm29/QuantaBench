"""``quantabench-cli md compare``: the runs of the same liquid side by side, and what differs between them (``md.repeats``,
MD-REPEATS-1)."""

from __future__ import annotations

import sys
from pathlib import Path


def register(msub) -> None:
    p = msub.add_parser("compare", help="do the repeats of a liquid agree? The runs of the same liquid side by side (σ, density, "
                                        "interface width, speed, seed), with a flag where two of them differ too much",
                        description="Groups liquid-slab folders by molecule, force field, temperature and box, and compares the runs "
                                    "of each group: density, surface tension, the isomer that was built, and the backbone torsions' "
                                    "states at the end. Settings that differ are listed. Reads only; the exit code is 0 with flags too.")
    p.add_argument("dirs", nargs="+", metavar="DIR", help="run folders, or folders that hold them (a campaign's runs)")
    p.add_argument("--json", action="store_true", help="print JSON instead of the table")
    p.add_argument("--markdown", action="store_true", help="print Markdown instead of the plain table")
    p.add_argument("-o", "--out", metavar="FILE", help="also write the comparison here (Markdown; JSON for a name ending in .json)")
    p.add_argument("--no-structure", action="store_true", help="do not read the start and end structures (no isomer and torsion "
                                                               "flags; quicker for many large runs)")
    p.add_argument("-q", "--quiet", action="store_true", help="no progress on stderr")
    p.set_defaults(func=run)


def run(args) -> int:
    from .md import repeats as R

    def tick(i: int, n: int) -> None:
        if not args.quiet and n > 3:
            print(f"\r  reading run {min(i + 1, n)} of {n}", end="" if i < n else "\n", file=sys.stderr, flush=True)

    c = R.compare(args.dirs, structure=not args.no_structure, progress=tick)
    for s in c["skipped"]:
        print(f"md compare: {s['why']}", file=sys.stderr)
    if not c["runs"]:
        print("md compare: no liquid-slab folder in " + ", ".join(str(d) for d in args.dirs), file=sys.stderr)
        return 2
    if args.out:
        out = Path(args.out).expanduser()
        out.write_text(R.to_json(c) + "\n" if out.suffix.lower() == ".json" else R.format_markdown(c), encoding="utf-8")
        print(f"Wrote {out}", file=sys.stderr)
    print(R.to_json(c) if args.json else R.format_markdown(c) if args.markdown else R.format_text(c), end="" if not args.json else "\n")
    return 0
