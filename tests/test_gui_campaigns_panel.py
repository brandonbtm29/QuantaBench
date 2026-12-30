"""The Campaigns dock (CAMPAIGN-2): it finds the campaigns in the output folder, shows a campaign per machine, per
liquid and per run, and its buttons pause, stop and resume a machine (stop files and pause requests only). Fake run
folders stand in for real runs (``test_campaign.fake_inspect``)."""

import json
from pathlib import Path

import pytest
from conftest import HAS_DISPLAY

pytest.importorskip("PySide6")
pytestmark = pytest.mark.skipif(not HAS_DISPLAY, reason="needs a display (run under xvfb-run on Linux)")

from test_campaign import Fake, agent, fake_inspect, make_campaign  # noqa: E402

from quantabench.dist import campaign as C  # noqa: E402


def _app():
    from PySide6.QtWidgets import QApplication

    return QApplication.instance() or QApplication([])


class FakeSettings:
    def __init__(self, out: Path):
        self.out = out

    def output_path(self):
        return self.out


class FakeWin:
    def __init__(self, out: Path):
        self.s = FakeSettings(out)
        self.lines = []

    def log(self, text):
        self.lines.append(text)


def _panel(tmp_path, monkeypatch):
    from quantabench.gui import campaigns_panel as P
    from quantabench.md import supervisor as SV

    _app()
    monkeypatch.setattr(C, "inspect_folder", fake_inspect)
    monkeypatch.setattr(SV, "machine_name", lambda: "tower")
    root = tmp_path / "Runs"
    folder = make_campaign(root / "camp")
    agent(folder, "tower", Fake({}), once=True).work()          # one slot filled by tower
    rdir = folder / "runs" / "pfb_1x_r2__mac"                   # a run the Mac has going
    rdir.mkdir(parents=True)
    (rdir / "fake.json").write_text(json.dumps({"state": "running"}))
    (rdir / "progress.json").write_text(json.dumps({"ns_done": 5.0, "ns_total": 13.06, "eta_text": "3 h"}))
    win = FakeWin(root)
    panel = P.CampaignsPanel(win)
    panel.find(then_refresh=True, wait=True)
    return P, panel, win, folder


def _row(tree, text):
    for i in range(tree.topLevelItemCount()):
        it = tree.topLevelItem(i)
        if it.text(0).startswith(text):
            return it
    raise AssertionError(f"no row {text}")


def test_panel_finds_and_shows_a_campaign(tmp_path, monkeypatch):
    P, panel, _win, folder = _panel(tmp_path, monkeypatch)
    assert panel.box.count() == 1 and panel.current() == str(folder)
    assert "1 of 4 slots filled, 1 under way" in panel.summary.text()
    tower, mac = _row(panel.machines, "tower"), _row(panel.machines, "mac")
    assert "(this computer)" in tower.text(0) and tower.text(1) == "idle" and tower.text(3) == "1"
    assert mac.text(1) == "working" and "5.0 / 13.1 ns" in mac.text(2) and "ETA 3 h" in mac.text(2)
    assert panel.liquids.topLevelItemCount() == 2 and panel.runs.topLevelItemCount() == 2
    assert panel.liquids.headerItem().text(2) == "1x sigma (n)"
    assert [panel.liquids.topLevelItem(i).text(0) for i in range(2)] == ["A", "B"]    # the spec's order, unsorted
    panel.liquids.sortByColumn(0, P.Qt.SortOrder.DescendingOrder)                     # a header click ...
    panel.refresh(wait=True)
    assert [panel.liquids.topLevelItem(i).text(0) for i in range(2)] == ["B", "A"]    # ... outlives a refresh


def test_buttons_pause_stop_and_resume(tmp_path, monkeypatch):
    from quantabench.md import supervisor as SV

    P, panel, win, folder = _panel(tmp_path, monkeypatch)
    asked = []
    monkeypatch.setattr(SV, "request_pause", lambda f, now=False: asked.append(Path(f).name) or "Pausing")
    panel.machines.setCurrentItem(_row(panel.machines, "mac"))
    assert panel.pause_btn.isEnabled() and panel.stop_btn.isEnabled() and not panel.resume_btn.isEnabled()
    panel.act("pause", wait=True)
    assert (folder / "STOP_mac").is_file() and asked == ["pfb_1x_r2__mac"]
    assert "STOP_mac written" in win.lines[-1]
    mac = _row(panel.machines, "mac")
    assert mac.text(1) == "stopping" and mac.text(6) == "STOP_mac"   # the fake run still says running
    panel.machines.setCurrentItem(mac)
    assert panel.resume_btn.isEnabled() and not panel.stop_btn.isEnabled()
    panel.act("resume", wait=True)
    assert not (folder / "STOP_mac").exists() and "another computer" in panel.result.text()
    started = []
    monkeypatch.setattr(C, "start_agent", lambda f, m: started.append(m) or type("P", (), {"pid": 7})())
    panel.machines.setCurrentItem(_row(panel.machines, "tower"))
    assert panel.resume_btn.isEnabled()                          # this computer's agent is not running
    panel.act("stop", wait=True)
    assert (folder / "STOP_tower").is_file() and _row(panel.machines, "tower").text(1) == "stopped"
    panel.machines.setCurrentItem(_row(panel.machines, "tower"))
    panel.act("resume", wait=True)
    assert started == ["tower"] and not (folder / "STOP_tower").exists()


def test_open_folder_adds_a_campaign_from_elsewhere(tmp_path, monkeypatch):
    P, panel, _win, _folder = _panel(tmp_path, monkeypatch)
    other = make_campaign(tmp_path / "elsewhere")
    panel.open_folder(str(other), wait=True)
    assert panel.box.count() == 2 and panel.current() == str(other)
    assert "0 of 4 slots filled" in panel.summary.text()
    panel.open_folder(str(tmp_path))                            # no campaign.json: refused, nothing added
    assert panel.box.count() == 2 and "has no campaign.json" in panel.result.text()


def test_the_log_tab_shows_the_selected_machines_log(tmp_path, monkeypatch):
    P, panel, _win, folder = _panel(tmp_path, monkeypatch)
    panel.machines.setCurrentItem(_row(panel.machines, "tower"))
    assert "agent started" in panel.log.toPlainText()
    panel.machines.setCurrentItem(_row(panel.machines, "mac"))
    assert "No log/mac.log yet" in panel.log.toPlainText()


def test_the_dock_is_in_the_simulate_workspace():
    from quantabench.gui import workspaces

    assert "campaigns" in workspaces.BY_KEY["simulate"].bottom and workspaces.STATE_VERSION >= 5
