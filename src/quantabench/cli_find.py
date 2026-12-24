"""``quantabench-cli find``: which property QuantaBench gives, by which routes, and with which command (``finder``, FIND-1).

    quantabench-cli find                         # every property
    quantabench-cli find "heat of vaporization"
    quantabench-cli find log p --smiles CCCCCC   # the commands with your molecule in them
"""

from __future__ import annotations

import sys


def register(sub) -> None:
    p = sub.add_parser("find", help="find how to get a property: the routes, how good each is, and the command",
                       description="Looks a property up by any of its names and says how QuantaBench gets it: measured, estimated, "
                                   "from quantum chemistry or from molecular dynamics, how good each is, how long it takes and the "
                                   "command. Without words: the list of properties.")
    p.add_argument("words", nargs="*", help="the property, in your own words")
    p.add_argument("--smiles", default="", help="your molecule, to fill in the commands")
    p.set_defaults(func=run)


def run(args) -> int:
    from . import finder

    text = " ".join(args.words)
    found, missing = finder.search(text)
    if not text:
        w = max(len(p.name) for p in found)
        for p in found:
            routes = ", ".join(dict.fromkeys(finder.KINDS[r.kind].lower() for r in p.routes))
            print(f"  {p.name:<{w}}  {routes}")
        print("\nquantabench-cli find NAME says how. Not here: " + ", ".join(m.name for m in finder.MISSING) + ".")
        return 0
    for p in found[:3]:
        print(finder.text(p, args.smiles) + "\n")
    if len(found) > 3:
        print("Also: " + ", ".join(p.name for p in found[3:9]))
    for m in missing[:2]:
        print(f"{m.name}: not in QuantaBench. {m.why}")
    if not found and not missing:
        print(f"Nothing here is called {text!r}. quantabench-cli find lists the properties.", file=sys.stderr)
        return 1
    return 0
