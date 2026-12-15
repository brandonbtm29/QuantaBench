"""Settings > Machines (SETTINGS-1; Spartan's Preferences > Available Servers and Embedded Server): the known computers
as stored (the machine registry, the workers' status files, the typed addresses), the worker addresses
(``dist.workers``), where a worker listens and on which port, the workers' shared token and the away times. All are
shared values of ``dist``: nothing per machine, nothing stamped, no science setting. The page never asks a worker and
never probes the hardware, so every probe here fails the test if it is called."""

import pytest
from conftest import HAS_DISPLAY

pytest.importorskip("PySide6")
pytestmark = pytest.mark.skipif(not HAS_DISPLAY,
                                reason="needs a display (run under xvfb-run on Linux)")


def _app():
    from PySide6.QtWidgets import QApplication

    return QApplication.instance() or QApplication([])


def _close(d, app):
    d.reject()
    d.deleteLater()
    app.processEvents()


@pytest.fixture
def bench_pc(monkeypatch):
    """This machine is "bench-pc" with 12 cores and 24 logical threads; any worker request, hardware detection or GPU
    probe fails the test."""
    from quantabench import gpu_use, resources
    from quantabench import settings as sm
    from quantabench.dist import client, profile
    from quantabench.md import openmm_engine

    def forbidden(*_a, **_k):
        raise AssertionError("Settings > Machines must not ask a worker or probe the hardware")

    monkeypatch.setattr(sm, "_this_machine", lambda: "bench-pc")
    monkeypatch.setattr(profile, "machine_name", lambda: "bench-pc")
    monkeypatch.setattr(resources, "logical_cores", lambda: 24)          # Compute's choices: not the CI runner's
    monkeypatch.setattr(resources, "physical_cores", lambda: 12)
    for mod, name in ((resources, "detect"), (openmm_engine, "probe_platforms"), (profile, "local_profile"),
                      (client, "discover"), (client, "WorkerClient")):
        monkeypatch.setattr(mod, name, forbidden)
    monkeypatch.setattr(gpu_use, "display_gpu", lambda *_a, **_k: "")      # the same label on every test machine
    monkeypatch.setattr(gpu_use, "torch_environments", lambda *_a, **_k: [])
    return "bench-pc"


@pytest.fixture
def registry(bench_pc):
    """Two profiles in the (temporary) settings folder's registry, a status file from the laptop's worker, and
    per-machine values for both."""
    from quantabench import settings as sm
    from quantabench.dist import control, profile

    profile.save_profile(profile.MachineProfile(
        name="bench-pc", os="Windows 11", cpu="AMD Ryzen 9 7900X", physical_cores=12, logical_cores=24, ram_gb=64.0,
        gpus=[{"index": 0, "name": "AMD Radeon RX 9060 XT", "memory_gb": 16.0, "backend": "rocm"}],
        address="http://100.64.0.10:8765", updated="2026-12-15T12:00:00+00:00"))
    profile.save_profile(profile.MachineProfile(
        name="bench-mac", os="macOS 15", cpu="Apple M3 Max", physical_cores=14, logical_cores=14, ram_gb=36.0,
        address="http://100.64.0.11:8765", updated="2026-12-14T12:00:00+00:00"))
    control.publish_status("bench-mac", {"paused": True, "mode": "drain", "reason": "battery"})
    sm.update_machine("bench-mac", lanes="4", priority="background", split="manual", weight=0.5)
    sm.update_machine("bench-pc", lanes="auto", priority="normal")
    return bench_pc


def test_known_computers_are_read_from_the_stored_records(registry):
    """This computer first and in bold, then the others by name; each row from its profile, its status file and its
    per-machine settings, a computer known only from a typed address included. Compute's unsaved lanes and priority
    show in this computer's row when the page is shown again."""
    from quantabench import settings as sm
    from quantabench.gui.settings_dialog import SettingsDialog

    app = _app()
    s = sm.load()
    s.dist.workers = {"lab-box": "100.64.0.12"}
    d = SettingsDialog(s, None)
    try:
        page = d.machines_page
        assert d.show_tab("Machines") and d.tabs.currentWidget() is page
        rows = page.computer_rows()
        assert [r["Computer"] for r in rows] == ["bench-pc  (this computer)", "bench-mac", "lab-box"]
        assert page.computers.item(0, 0).font().bold() and not page.computers.item(1, 0).font().bold()
        pc, mac, box = rows
        assert "Windows 11" in pc["System and devices"] and "12C/24T" in pc["System and devices"]
        assert (pc["Lanes"], pc["Run priority"], pc["Grid split"], pc["Paused"]) == ("auto", "normal",
                                                                                    "Auto (measured speed)", "no")
        assert pc["Worker address"] == "http://100.64.0.10:8765" and pc["Last seen"]
        assert "macOS 15" in mac["System and devices"] and "14C/14T" in mac["System and devices"]
        assert (mac["Lanes"], mac["Run priority"], mac["Grid split"]) == ("4", "background", "Manual weight 0.5")
        assert mac["Paused"] == "yes (last said)" and mac["Last seen"] == "just now"    # its status file, just written
        assert (box["System and devices"], box["Worker address"]) == ("no profile yet", "100.64.0.12 (typed below)")
        assert (box["Lanes"], box["Run priority"], box["Paused"]) == ("1", "low", "")      # the shared defaults

        d.lane_count.setCurrentIndex(d.lane_count.findData("6"))     # Compute, not saved yet
        d.priority.setCurrentIndex(d.priority.findData("background"))
        assert d.show_tab("Compute") and d.show_tab("Machines")
        assert page.computer_rows()[0]["Lanes"] == "6" and page.computer_rows()[0]["Run priority"] == "background"
        assert page.computers.editTriggers() == page.computers.EditTrigger.NoEditTriggers      # read only
    finally:
        _close(d, app)


def test_machines_tab_round_trip(registry):
    """What the page sets is saved as dist's shared values (no per-machine entry, no stamp) and comes back in a new
    dialog; a row that is not a name and an address is red and not saved."""
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QLineEdit

    from quantabench import settings as sm
    from quantabench.gui.settings_dialog import SettingsDialog

    app = _app()
    before = sm.load()
    tables = {(sec, name): getattr(getattr(before, sec), name) for sec, name in sm.PER_MACHINE_TABLES}
    d = SettingsDialog(sm.load(), None)
    try:
        page = d.machines_page
        assert page.bind.currentData() == "tailscale" and page.port.value() == 8765
        assert (page.away_after.value(), page.away_running.value(), page.rejoin_wait.value()) == (120, 600, 600)
        assert page.token.text() == "" and page.token.echoMode() == QLineEdit.EchoMode.Password
        for name, url in (("lab-box", "100.64.0.12"), ("bad name/", "100.64.0.13"),
                          ("LAB-BOX", "http://lab-box:9000"),          # the same computer as row 1
                          ("bench-old", "http://host/path")):
            r = page._append_address("", "")
            page.addresses.item(r, 0).setText(name)                  # as typed: itemChanged marks the rows
            page.addresses.item(r, 1).setText(url)
        red = Qt.GlobalColor.red
        assert page.addresses.item(0, 1).foreground().color() != red
        for r, why in ((1, "a computer name is"), (2, "the same computer as row 1"), (3, "worker URL must look like")):
            assert page.addresses.item(r, 1).foreground().color() == red
            assert why in page.addresses.item(r, 1).toolTip() and "not saved" in page.addresses.item(r, 1).toolTip()
        assert page.worker_addresses() == {"lab-box": "100.64.0.12"}
        page._add_address()                                     # Add: an empty row, being edited; not saved
        assert page.addresses.rowCount() == 5 and page.worker_addresses() == {"lab-box": "100.64.0.12"}
        page.bind.setCurrentIndex(page.bind.findData("localhost"))
        page.port.setValue(8800)
        page.away_after.setValue(300)
        assert page.away_running.minimum() == 300
        page.rejoin_wait.setValue(120)
        assert page.new_token(ask=False)
        token = page.token.text()
        assert len(token) >= 40 and page.token.echoMode() == QLineEdit.EchoMode.Password
        page.show_token.setChecked(True)
        assert page.token.echoMode() == QLineEdit.EchoMode.Normal
        out = d.result_settings()
    finally:
        _close(d, app)
    dist = out.dist
    assert dist.workers == {"lab-box": "100.64.0.12"}
    assert (dist.worker_bind, dist.worker_port, dist.worker_token) == ("localhost", 8800, token)
    assert (dist.away_after_s, dist.away_running_after_s, dist.rejoin_wait_s) == (300.0, 600.0, 120.0)
    assert {(sec, name): getattr(getattr(out, sec), name) for sec, name in sm.PER_MACHINE_TABLES} == tables
    sm.save(out)

    s = sm.load()
    assert (s.dist.workers, s.dist.worker_bind, s.dist.worker_port) == ({"lab-box": "100.64.0.12"}, "localhost", 8800)
    assert s.dist.worker_token == token and s.dist.away_after_s == 300.0
    d = SettingsDialog(s, None)
    try:
        page = d.machines_page
        assert page.worker_addresses() == {"lab-box": "100.64.0.12"}
        assert page.bind.currentData() == "localhost" and page.port.value() == 8800
        assert page.token.text() == token and page.token.echoMode() == QLineEdit.EchoMode.Password
        assert [r["Computer"] for r in page.computer_rows()][-1] == "lab-box"
    finally:
        _close(d, app)


def test_an_unchanged_page_writes_nothing_back(registry):
    """OK without touching the page keeps what another computer saved meanwhile (a new token, an address) and an
    address written in another form or not valid (settings.save merges key by key); a bind address typed into
    settings.json is offered and kept."""
    from quantabench import settings as sm
    from quantabench.gui.settings_dialog import SettingsDialog

    s = sm.load()
    s.dist.workers = {"bench-mac": "bench-mac:8765", "broken": "http://x/y"}
    s.dist.worker_bind = "100.64.0.10"
    s.dist.worker_token = "t" * 43
    sm.save(s)
    app = _app()
    d = SettingsDialog(sm.load(), None)
    try:
        page = d.machines_page
        assert page.bind.currentData() == "100.64.0.10" and "100.64.0.10" in page.bind.currentText()
        assert page.worker_addresses() == {"bench-mac": "bench-mac:8765"}      # the broken row is shown red
        other = sm.load()                       # meanwhile, on the other computer
        other.dist.worker_token = "u" * 43
        other.dist.workers = {**other.dist.workers, "lab-box": "100.64.0.12"}
        sm.save(other)
        out = d.result_settings()
    finally:
        _close(d, app)
    sm.save(out)
    s = sm.load()
    assert s.dist.worker_token == "u" * 43 and s.dist.worker_bind == "100.64.0.10"
    assert s.dist.workers == {"bench-mac": "bench-mac:8765", "broken": "http://x/y", "lab-box": "100.64.0.12"}


def test_the_token_stays_hidden_and_out_of_the_search_index(registry, monkeypatch):
    """The token is shown only after Show the token; Help > Search's index and the help texts never hold it; New
    token... asks first and Cancel keeps the old one."""
    from PySide6.QtWidgets import QMessageBox

    from quantabench import settings as sm
    from quantabench.gui import help_search as hs
    from quantabench.gui.settings_dialog import SettingsDialog

    s = sm.load()
    s.dist.worker_token = "secret-" + "x" * 40
    app = _app()
    d = SettingsDialog(s, None)
    try:
        page = d.machines_page
        idx = hs.settings_index(d)
        assert idx.unlabeled == []
        texts = " ".join(f"{it.title} {it.detail} {' '.join(it.keywords)}" for it in idx.items)
        assert "secret-" not in texts
        labels = {it.title for it in idx.items if it.path.startswith("Machines")}
        assert {"Known computers", "Worker addresses", "Listen on", "Port", "Shared token", "Show the token",
                "New token...", "Away after"} <= labels
        monkeypatch.setattr(QMessageBox, "question", lambda *_a, **_k: QMessageBox.StandardButton.No)
        assert not page.new_token() and page.token.text() == s.dist.worker_token
        monkeypatch.setattr(QMessageBox, "question", lambda *_a, **_k: QMessageBox.StandardButton.Yes)
        assert page.new_token() and page.token.text() != s.dist.worker_token
        d.reject()
        assert sm.load().dist.worker_token == ""          # Cancel: nothing saved
    finally:
        _close(d, app)
