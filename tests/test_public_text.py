"""No personal names in what the app shows (2026-11-30: the job dialog's priority read "Background (Brandon's runs:
half capacity)"). The repository is public: labels, tooltips, messages, CLI help and the User guide's chapters are
read by everyone. Docstrings and comments, which only developers read, are not checked; the GitHub owner's name in
the repository's own URLs and app ids is not a person's name in the text. Nor does the User guide show one
computer's paths (2026-11-30): it gives each OS's own locations (`%APPDATA%`, `~`)."""

import ast
import re
from pathlib import Path

import quantabench

PACKAGE = Path(quantabench.__file__).resolve().parent
NAMES = re.compile(r"\bBrandon\b|\bMcReynolds\b")
#: A home folder with a name in it, or a Tailscale address; `<NAME>` and `...` stand in for the name
HOME_PATHS = re.compile(r"[A-Za-z]:\\Users\\(?!<|\.\.\.)[^\\\s`]|/(?:Users|home)/(?!<|\.\.\.)[^/\s`]|\.ts\.net\b")


def _docstrings(tree: ast.AST) -> set[int]:
    return {id(n.value) for n in ast.walk(tree) if isinstance(n, ast.Expr) and isinstance(n.value, ast.Constant)}


def test_no_personal_names_in_the_apps_text():
    found = []
    for path in sorted(PACKAGE.rglob("*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        docs = _docstrings(tree)
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, str) and id(node) not in docs \
                    and NAMES.search(node.value):
                found.append(f"{path.relative_to(PACKAGE)}:{node.lineno}: {node.value[:80]!r}")
    for path in sorted(PACKAGE.rglob("*.md")):                 # the User guide's chapters
        for n, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
            if NAMES.search(line):
                found.append(f"{path.relative_to(PACKAGE)}:{n}: {line[:80]!r}")
    assert found == []


def test_no_home_folder_paths_in_the_user_guide():
    found = []
    for path in sorted(PACKAGE.rglob("*.md")):                 # the User guide's chapters
        for n, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
            if HOME_PATHS.search(line):
                found.append(f"{path.relative_to(PACKAGE)}:{n}: {line[:80]!r}")
    assert found == []
    for bad in (r"C:\Users\alex\Documents", "/Users/alex/Runs", "/home/alex/Runs", "ssh pc.tail1234.ts.net"):
        assert HOME_PATHS.search(bad), bad
    for fine in (r"%APPDATA%\QuantaBench", r"C:\Users\<you>\QuantaBench", "wsl:/home/...", "~/.config/QuantaBench"):
        assert not HOME_PATHS.search(fine), fine


def test_the_job_dialogs_priorities_say_what_priority_py_does():
    from quantabench import priority
    from quantabench.gui import job_dialog

    labels = dict(job_dialog.PRIORITIES)
    assert set(labels) == set(priority.PRIORITIES)
    assert "quarter of the threads" in labels["background"] and priority.BACKGROUND_FREE_FRACTION == 0.25
    tip = job_dialog._priority_tip("background")
    assert "25%" in tip and f"at least {priority.BACKGROUND_FREE_MIN}" in tip and tip.startswith("Idle CPU")
    assert job_dialog._priority_tip("low").startswith("Below-normal CPU")
