"""``quantabench-cli guide [CHAPTER]``: the User guide (``quantabench.user_guide``) on the command line.

    quantabench-cli guide                       # the chapters, in order
    quantabench-cli guide 10                    # one chapter as text (its number, slug, key or title)
    quantabench-cli guide getting-started
    quantabench-cli guide --search "run folder" # the chapters and sections that mention every word

The same chapters as the GUI's Help > User guide... ``register`` adds the command to the parser of
``quantabench.cli``.
"""

from __future__ import annotations

import sys

DESCRIPTION = ("How to do things in QuantaBench: installing and starting it, the workspaces, running jobs, your "
               "computers, the settings, troubleshooting and the files it writes. The same chapters as the GUI's "
               "Help > User guide...; what the methods themselves are is `quantabench-cli methods`.")


def register(sub) -> None:
    p = sub.add_parser("guide", help="the User guide: how to do things in QuantaBench, chapter by chapter",
                       description=DESCRIPTION)
    p.add_argument("chapter", nargs="?", default="",
                   help="a chapter: its number (10), slug (getting-started), file name or title; none lists them")
    p.add_argument("--search", metavar="TEXT", help="list the chapters and sections whose text has every word of TEXT")
    p.set_defaults(func=_guide)


def _guide(args) -> int:
    from . import user_guide as ug

    chapters = ug.list_chapters()
    if args.search:
        hits = ug.search(args.search)
        if not hits:
            print(f"Nothing in the User guide mentions {args.search!r}.", file=sys.stderr)
            return 1
        for h in hits:
            where = f"{h.chapter.number or h.chapter.key}" + (f"#{h.anchor}" if h.anchor else "")
            print(f"  {where:<34}{h.title}")
            if h.snippet:
                print(f"  {'':<34}{h.snippet}")
        return 0
    name = (args.chapter or "").strip()
    if not name:
        for c in chapters:
            print(f"  {c.number or '':>2}  {c.title:<28}{', '.join(c.keywords[:6])}")
        print("\nquantabench-cli guide NUMBER prints a chapter; --search TEXT searches them.")
        return 0
    c = ug.get(name)
    if c is None:
        print(f"No chapter {name!r}. The chapters: " + ", ".join(f"{x.number} {x.slug}" for x in chapters),
              file=sys.stderr)
        return 1
    print(ug.text(c), end="")
    return 0
