"""The User guide's settings reference, chapter 50 (USER-GUIDE-1): scripts/write_settings_doc.py writes it from the
Settings dialog and settings.py. It must be what the script writes now, and the script must know every field of the
dialog, every value of settings.py and only commands that exist. After changing the dialog or settings.py, run
``python scripts/write_settings_doc.py``."""

import importlib.util
import subprocess
import sys
from pathlib import Path

import pytest
from conftest import HAS_DISPLAY

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "write_settings_doc.py"
gui = pytest.mark.skipif(not HAS_DISPLAY, reason="needs a display (run under xvfb-run on Linux)")


def _script():
    if "write_settings_doc" in sys.modules:
        return sys.modules["write_settings_doc"]
    spec = importlib.util.spec_from_file_location("write_settings_doc", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod          # dataclasses look their module up there
    spec.loader.exec_module(mod)
    return mod


@gui
def test_chapter_50_is_what_the_script_writes():
    pytest.importorskip("PySide6")
    mod = _script()
    text, problems = mod.generate()
    assert problems == [], "\n".join(problems)
    assert mod.CHAPTER.read_text(encoding="utf-8") == text, \
        "chapter 50 is out of date: run python scripts/write_settings_doc.py"
    # every page of the dialog, the hand-written introduction kept, and nothing of this computer's
    for page in mod.PAGES:
        assert f"\n## {page}\n" in text, page
    assert text.startswith("---\ntitle: Settings reference\norder: 50\n") and f"\n{mod.MARKER}\n" in text
    assert "\n## Settings that are not on this dialog\n" in text


@gui
def test_a_field_or_a_value_nobody_described_is_reported(monkeypatch):
    pytest.importorskip("PySide6")
    from PySide6.QtWidgets import QCheckBox

    from quantabench.gui.settings_dialog import SettingsDialog

    mod = _script()
    jobs_tab = SettingsDialog._jobs_tab

    def with_a_new_box(self):
        page = jobs_tab(self)
        page.layout().addWidget(QCheckBox("A new option nobody described"))
        return page

    monkeypatch.setattr(SettingsDialog, "_jobs_tab", with_a_new_box)
    elsewhere = dict(mod.ELSEWHERE)
    elsewhere.pop("build.random_seed")
    elsewhere["build.no_such_value"] = ("Nowhere.", ())
    fields = (*mod.FIELDS, mod.Field("no_such_widget", "jobs.notify"), mod.Field("ph", "build.ph", cli=("build --nope",)))
    _text, problems = mod.generate(intro="intro", specs=fields, elsewhere=elsewhere)
    found = "\n".join(problems)
    for expected in ("what Jobs > A new option nobody described stores", "settings.py: build.random_seed",
                     "ELSEWHERE: settings.py has no build.no_such_value", "the Settings dialog has no no_such_widget",
                     "build has no --nope"):
        assert expected in found, expected


def test_the_commands_named_are_checked():
    mod = _script()
    for good in ("build --threads N", "settings --priority LEVEL", "machines set --lanes SPEC", "build --no-protonate",
                 "build --import-options id_field=NAME", "monitor --set KEY=VALUE", "grid build --away-after S"):
        assert mod.cli_problem(good) == "", good
    assert "has no --nope" in mod.cli_problem("build --nope")
    assert "no command 'nothing'" in mod.cli_problem("nothing --x")
    assert mod.cli_text(("settings --priority LEVEL", "build --priority LEVEL")) == \
        "`settings --priority LEVEL`; for one run: `build --priority LEVEL`"


def test_tooltips_become_markdown_and_lines_stay_whole():
    mod = _script()
    assert mod.md_text("Runs store it in kcal/mol (energy_window_kcal).\nOff = no limit") == \
        "Runs store it in kcal/mol (`energy_window_kcal`). Off = no limit"
    assert mod.md_text("<code>quantabench-cli build --file</code> uses <i>these</i> &gt; <b>x</b>") == \
        "`quantabench-cli build --file` uses *these* > **x**"
    assert mod.md_text("id <record>_<formula>, 6-31G* and --retry-failed") == \
        "id \\<record>_\\<formula>, 6-31G\\* and `--retry-failed`"
    long = "word " * 30 + "[a link that is long](30-running-jobs.md#starting-a-job) - and `some code here` - x"
    lines = mod.wrap(long, "- ", "  ").splitlines()
    assert all(len(line) <= mod.WIDTH or "](" in line or "`" in line for line in lines)
    assert sum("[a link that is long](30-running-jobs.md#starting-a-job)" in line for line in lines) == 1
    assert not any(line.lstrip().startswith("- ") for line in lines[1:])      # no line starts a new list item


@gui
def test_check_mode_on_the_command_line():
    pytest.importorskip("PySide6")
    cp = subprocess.run([sys.executable, str(SCRIPT), "--check"], capture_output=True, text=True, timeout=300)
    assert cp.returncode == 0, cp.stderr
    assert "is up to date" in cp.stdout
