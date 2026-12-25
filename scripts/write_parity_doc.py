"""Write the tables of docs/dev/CLI_GUI_PARITY.md from docs/dev/cli_gui_parity.toml and the real command line.

    python scripts/write_parity_doc.py           # rewrite the tables (between the two markers; the text around them stays)
    python scripts/write_parity_doc.py --check   # exit 1 if the tables are out of date or the file has a problem
    python scripts/write_parity_doc.py --missing # print a line to paste for every command or option that has none

tests/test_cli_gui_parity.py fails when a command or an option of quantabench-cli has no line in the TOML file, so a new option
cannot be added without saying where it is in the window, or why it is not.
"""

from __future__ import annotations

import argparse
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "docs" / "dev" / "cli_gui_parity.toml"
DOC = ROOT / "docs" / "dev" / "CLI_GUI_PARITY.md"
BEGIN, END = "<!-- parity tables: begin (scripts/write_parity_doc.py) -->", "<!-- parity tables: end -->"
TOP = "quantabench-cli"                                   # the name of the command line itself in the file
STATES = {"gui": "in the window", "partial": "in the window, options missing", "none": "not in the window",
          "cli": "command line by choice"}
KINDS = {"control": "control", "fixed": "fixed in the window", "gap": "not reachable", "cli": "command line by choice"}


def cli_tree() -> dict[str, dict]:
    """{command: {"help": ..., "options": {name: help}}} of the real parser; "" is quantabench-cli itself. An option goes by its
    longest flag, a positional by its name."""
    sys.path.insert(0, str(ROOT / "src"))
    from quantabench import cli

    out: dict[str, dict] = {}

    def walk(parser, path, text):
        opts, subs = {}, None
        for a in parser._actions:
            if isinstance(a, argparse._HelpAction):
                continue
            if isinstance(a, argparse._SubParsersAction):
                subs = a
                continue
            name = max(a.option_strings, key=len) if a.option_strings else a.dest
            opts[name] = "" if a.help in (None, argparse.SUPPRESS) else " ".join(str(a.help).split())
        out[" ".join(path)] = {"help": " ".join((text or parser.description or "").split()), "options": opts}
        if subs is not None:
            helps = {c.dest: c.help for c in subs._choices_actions}
            seen = set()
            for key, sub in subs.choices.items():
                if id(sub) not in seen:                     # an alias is the same parser
                    seen.add(id(sub))
                    walk(sub, [*path, key], helps.get(key))

    walk(cli.build_parser(), [], "")
    return out


def load(path: Path = DATA) -> dict:
    return tomllib.loads(path.read_text(encoding="utf-8"))


def option_line(data: dict, command: str, option: str, _seen: tuple = ()) -> str | None:
    """The line of ``option`` for ``command``: its own, that of the command it is ``like``, or the shared one."""
    entry = data.get(command or TOP) or {}
    own = (entry.get("options") or {}).get(option)
    if own is not None:
        return own
    like = entry.get("like")
    if like and like not in _seen:
        got = option_line(data, like, option, (*_seen, command))
        if got is not None:
            return got
    return (data.get("shared") or {}).get(option)


def split(line: str) -> tuple[str, str]:
    kind, _, note = line.partition(":")
    return kind.strip(), note.strip()


def problems(data: dict, tree: dict) -> list[str]:
    """What is wrong with the file against the real command line: [] when every command and option has a valid line."""
    out = []
    for command, node in tree.items():
        key = command or TOP
        entry = data.get(key)
        if entry is None:
            out.append(f'[{key!r}] has no entry: add ["{key}"] with state = "gui", "partial", "none" or "cli"')
            continue
        state = entry.get("state")
        if state not in STATES:
            out.append(f"[{key}] state {state!r}: one of {', '.join(STATES)}")
            continue
        if state in ("cli", "none") and not entry.get("why"):
            out.append(f'[{key}] is "{state}" and needs why = "..."')
        if state in ("gui", "partial") and not entry.get("gui"):
            out.append(f'[{key}] is "{state}" and needs gui = "where in the window"')
        if entry.get("like") and (entry["like"] if entry["like"] != TOP else "") not in tree:
            out.append(f"[{key}] like = {entry['like']!r}: no such command")
        for name in (entry.get("options") or {}):
            if name not in node["options"]:
                out.append(f"[{key}] has a line for {name}, which the command does not take (any more)")
        if state in ("cli", "none"):
            continue
        kinds = set()
        for name in node["options"]:
            line = option_line(data, command, name)
            if line is None:
                out.append(f'[{key}] {name} has no line: add "{name}" = "control: ...", "fixed: ...", "gap: ..." or "cli: ..."')
                continue
            kind, note = split(line)
            kinds.add(kind)
            if kind not in KINDS or not note:
                out.append(f"[{key}] {name} = {line!r}: 'control: where', 'fixed: what', 'gap: what is missing' or 'cli: why'")
        if state == "gui" and "gap" in kinds:
            out.append(f'[{key}] is "gui" but has options that are gaps: state = "partial"')
        if state == "partial" and "gap" not in kinds:
            out.append(f'[{key}] is "partial" but no option is a gap: state = "gui"')
    for key in data:
        if key != "shared" and (key if key != TOP else "") not in tree:
            out.append(f"[{key}] is not a command of quantabench-cli (any more)")
    return out


def counts(data: dict, tree: dict) -> dict:
    """How many commands are in each state, and how many options of the commands in the window are of each kind."""
    states = dict.fromkeys(STATES, 0)
    kinds = dict.fromkeys(KINDS, 0)
    for command, node in tree.items():
        entry = data.get(command or TOP) or {}
        states[entry.get("state", "none")] += 1
        if entry.get("state") in ("gui", "partial"):
            for name in node["options"]:
                kinds[split(option_line(data, command, name) or "gap:")[0]] += 1
    return {"commands": len(tree), "states": states, "options": sum(len(n["options"]) for n in tree.values()), "kinds": kinds}


def _cell(text: str) -> str:
    return str(text).replace("|", "\\|").replace("\n", " ")


def tables(data: dict, tree: dict) -> str:
    """The generated part of the document."""
    n = counts(data, tree)
    s, k = n["states"], n["kinds"]
    out = [BEGIN, "",
           f"quantabench-cli has {n['commands']} commands and groups with {n['options']} options. {s['gui']} are in the window in full, "
           f"{s['partial']} in part, {s['none']} not at all, and {s['cli']} stay on the command line by choice. Of the {sum(k.values())} "
           f"options of the commands in the window, {k['control']} have a control, {k['fixed']} are fixed there, {k['gap']} cannot be "
           f"reached and {k['cli']} stay on the command line by choice.", "",
           "## Every command", "", "| Command | In the window | Where, or why not |", "|---|---|---|"]
    for command in tree:
        e = data[command or TOP]
        out.append(f"| `{command or TOP}` | {STATES[e['state']]} | {_cell(e.get('gui') or e.get('why', ''))}"
                   + (f". {_cell(e['why'])}" if e.get("gui") and e.get("why") else "") + " |")
    out += ["", "## The options that cannot be reached", "", "| Command | Option | What the window does instead |", "|---|---|---|"]
    for command, node in tree.items():
        e = data[command or TOP]
        if e["state"] != "partial":
            continue
        for name in node["options"]:
            kind, note = split(option_line(data, command, name))
            if kind == "gap":
                out.append(f"| `{command}` | `{name}` | {_cell(note)} |")
    out += ["", "## Option by option", ""]
    for command, node in tree.items():
        e = data[command or TOP]
        if e["state"] not in ("gui", "partial") or not node["options"]:
            continue
        out += [f"### `{command or TOP}`", "", f"{_cell(e['gui'])}." + (f" As `{e['like']}` where a line is not given." if e.get("like") else ""), "",
                "| Option | In the window | Where, or what instead |", "|---|---|---|"]
        for name in node["options"]:
            kind, note = split(option_line(data, command, name))
            out.append(f"| `{name}` | {KINDS[kind]} | {_cell(note)} |")
        out.append("")
    out.append(END)
    return "\n".join(out)


def document(current: str, generated: str) -> str:
    """``current`` with the part between the markers replaced."""
    if BEGIN not in current or END not in current:
        raise SystemExit(f"{DOC.relative_to(ROOT)} has no '{BEGIN}' ... '{END}' markers")
    head, rest = current.split(BEGIN, 1)
    return head + generated + rest.split(END, 1)[1]


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("--check", action="store_true", help="only check the file and that the tables are up to date")
    p.add_argument("--missing", action="store_true", help="print what the file lacks")
    args = p.parse_args(argv)
    data, tree = load(), cli_tree()
    wrong = problems(data, tree)
    if wrong:
        print("\n".join(wrong), file=sys.stderr)
        return 1
    if args.missing:
        return 0
    current = DOC.read_text(encoding="utf-8")
    text = document(current, tables(data, tree))
    if args.check:
        if text != current:
            print(f"{DOC.relative_to(ROOT)} is out of date: run python scripts/write_parity_doc.py", file=sys.stderr)
            return 1
        return 0
    DOC.write_text(text, encoding="utf-8")
    print(f"wrote {DOC.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
