"""``quantabench-cli md write-up``: the methods paragraph, references, results table and checklist of finished runs
(``md.write_up``; WRITE-UP-1)."""

from __future__ import annotations

import sys
from pathlib import Path


def register(msub) -> None:
    from .md.write_up import CITE_STYLES

    p = msub.add_parser("write-up", help="a methods paragraph with references, a results table and a checklist for "
                                         "publication, from finished liquid-slab, bulk-liquid, transport and water-slab folders")
    p.add_argument("dirs", nargs="+", metavar="DIR", help="run folders, or folders that hold them (a campaign's runs)")
    p.add_argument("--cite", choices=list(CITE_STYLES), default="number",
                   help="citations as [1, 2] (default), as [1, Tsige 2008; 2, ...] (author-year), or as \\cite{...} with "
                        "BibTeX (latex)")
    p.add_argument("-o", "--out", metavar="FILE", help="write the whole report here (Markdown) instead of printing it")
    p.add_argument("--csv", metavar="FILE", help="also write the results table as CSV")
    p.add_argument("--bib", metavar="FILE", help="also write the references as BibTeX")
    p.add_argument("--text", action="store_true", help="print only the paragraphs")
    p.add_argument("--finished", action="store_true", help="leave out runs that have not reached their last step")
    p.set_defaults(func=_write_up)


def _write_up(args) -> int:
    from .md import write_up as W

    folders: list[Path] = []
    for d in args.dirs:
        path = Path(d).expanduser()
        found = W.find_runs(path)
        if not found:
            print(f"{path}: no liquid-slab, bulk-liquid, transport or water-slab folder here", file=sys.stderr)
        folders += [f for f in found if f not in folders]
    if args.finished:
        folders = [f for f in folders if W.finished(f)]
    try:
        w = W.write_up(folders, cite=args.cite)
    except W.WriteUpError as exc:
        print(f"Nothing to write up: {exc}", file=sys.stderr)
        return 2
    for path, text in ((args.csv, W.table_csv(w.rows)), (args.bib, w.bibtex()), (args.out, w.markdown())):
        if path:
            Path(path).expanduser().write_text(text, encoding="utf-8")
            print(f"Wrote {path}", file=sys.stderr)
    if args.text:
        print(w.text(), end="")
    elif not args.out:
        print(w.markdown(), end="")
    todo = [i for i in w.items if i.status == "fix"]
    if args.out or args.text:
        print(f"{len(w.runs)} run(s); the checklist has {len(todo)} point(s) to fix" + (": " + ", ".join(
            dict.fromkeys(i.topic.lower() for i in todo)) if todo else ""), file=sys.stderr)
    return 0
