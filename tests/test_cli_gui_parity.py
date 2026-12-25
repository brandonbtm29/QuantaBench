"""PARITY-1: every command and option of quantabench-cli has a line in docs/dev/cli_gui_parity.toml that says where it is in the
window, or why it is not; and docs/dev/CLI_GUI_PARITY.md's tables are that file's. The check itself is tried on a made-up option."""

import copy
import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
_spec = importlib.util.spec_from_file_location("write_parity_doc", ROOT / "scripts" / "write_parity_doc.py")
W = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(W)


@pytest.fixture(scope="module")
def tree():
    return W.cli_tree()


@pytest.fixture(scope="module")
def data():
    return W.load()


def test_every_command_and_option_has_its_line(data, tree):
    wrong = W.problems(data, tree)
    assert not wrong, ("docs/dev/cli_gui_parity.toml does not match quantabench-cli. Say where each new command or option is in the "
                       "window (or why it is not), then run python scripts/write_parity_doc.py:\n  " + "\n  ".join(wrong))


def test_the_document_is_the_files(data, tree):
    current = W.DOC.read_text(encoding="utf-8")
    assert W.document(current, W.tables(data, tree)) == current, "docs/dev/CLI_GUI_PARITY.md is out of date: run python scripts/write_parity_doc.py"
    cp = subprocess.run([sys.executable, str(ROOT / "scripts" / "write_parity_doc.py"), "--check"], capture_output=True, text=True)
    assert cp.returncode == 0, cp.stderr


def test_the_walk_sees_the_whole_command_line(tree):
    assert {"", "build", "md", "md liquid-slab", "md ff-surrogate", "campaign work", "worker pause", "find"} <= set(tree)
    assert "--overrides" in tree["md bulk-liquid"]["options"] and "smiles" in tree["partition"]["options"]
    assert "--no-hydrogens" in tree["bond-strengths"]["options"]                  # an option goes by its long flag
    assert len(tree) >= 90 and sum(len(n["options"]) for n in tree.values()) >= 1000


def test_a_new_option_or_command_without_a_line_fails(data, tree):
    more = copy.deepcopy(tree)
    more["pka"]["options"]["--brand-new"] = "an option nobody placed"
    assert any("[pka] --brand-new has no line" in p for p in W.problems(data, more))
    more = copy.deepcopy(tree)
    more["md brand-new"] = {"help": "", "options": {}}
    assert any("'md brand-new'" in p and "no entry" in p for p in W.problems(data, more))
    less = copy.deepcopy(tree)
    del less["pka"]["options"]["--ph"]
    assert any("[pka] has a line for --ph" in p for p in W.problems(data, less))    # and a line for an option that is gone
    del less["pka"]
    assert any("[pka] is not a command" in p for p in W.problems(data, less))


def test_the_files_own_rules(data, tree):
    bad = copy.deepcopy(data)
    bad["pka"]["options"]["--ph"] = "somewhere"
    assert any("--ph = 'somewhere'" in p for p in W.problems(bad, tree))
    bad = copy.deepcopy(data)
    bad["mcp"].pop("why")
    assert any("[mcp]" in p and "needs why" in p for p in W.problems(bad, tree))
    bad = copy.deepcopy(data)
    bad["pka"]["options"]["--ph"] = "gap: no pH"
    assert any('[pka] is "gui" but has options that are gaps' in p for p in W.problems(bad, tree))
    assert W.option_line(data, "review", "--method") == W.option_line(data, "build", "--method")       # like = "build"
    assert W.option_line(data, "pka", "--json").startswith("cli:")                                     # [shared]
    n = W.counts(data, tree)
    assert sum(n["states"].values()) == n["commands"] == len(tree)


def test_what_this_change_closed_is_recorded_as_a_control(data):
    for command, option in (("md liquid-slab", "--overrides"), ("md bulk-liquid", "--overrides"), ("md transport", "--overrides"),
                            ("md solvation", "--overrides"), ("md water-slab", "--overrides"), ("md water-surface", "--overrides"),
                            ("bond-strengths", "--bond"), ("binding", "--refine"), ("pka", "--acids"), ("pka", "--bases"), ("sheet", "--at"),
                            ("isotherm", "--sigma0"), ("md structure", "--r-max")):
        assert W.option_line(data, command, option).startswith("control:"), (command, option)
