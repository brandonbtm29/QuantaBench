"""The Campaigns dock (CAMPAIGN-2): the MD campaigns (CAMPAIGN-1, ``docs/CAMPAIGNS.md``) in the output folder, where
each stands per machine and per liquid, and Pause now / Stop after this run / Resume per machine.

    Campaign [set2a-2026-12-13 v]  Open folder...  Show in folder  Refresh
    30 of 53 slots filled, 3 under way, 20 open; MAE 2.02 raw, 1.85 box-corrected (23 liquids); ...

    Machine    State     Now                                                 Done  Failed  Last change
    bench-pc   working   pf-12dmch_1x_r2__bench-pc (running, 3.1 / 13.1 ns)  23    0       12-19 13:20
    bench-mac  paused    dfbenzene-14_1x_r3__... (paused, 10.7 / 13.1 ns)    7     0       12-19 10:59
    [Pause now] [Stop after this run] [Resume]          what the selected machine is doing, in words

    Liquids | Runs | Log

The campaigns are found under the output folder (two levels down, ``campaign.find_campaigns``); Open folder... adds
one from elsewhere. The dock reads the chosen campaign off the GUI thread (``campaign.overview``) when it is shown,
every 30 s while it is shown, and after each button, and writes nothing on its own.

The buttons act on the selected machine and write files only (``campaign.pause_machine``, ``stop_after_run``,
``resume_machine``): its ``STOP_<machine>`` in the campaign folder, and for Pause now a pause request in its running
run's folder (``md pause``: the run stops at its next pause point with a checkpoint). SyncThing carries both to the
machine that runs the campaign there, in seconds to a minute. Resume removes the stop file; on this computer it also
starts the machine's agent, which continues a paused run from its checkpoint first; for another computer it says the
command that starts the agent there. Pausing a single run from the Jobs dock or Simulate is not enough: the campaign's
agent takes a paused run up again (each start counts toward its limit of six), so pause the machine here.
"""

from __future__ import annotations

import time
from pathlib import Path

from PySide6.QtCore import Qt, QTimer, QUrl
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (
    QComboBox,
    QDockWidget,
    QFileDialog,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QPlainTextEdit,
    QPushButton,
    QTabWidget,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..dist import campaign as C
from . import workers
from .computer_pause import PauseNotice
from .fit import DOCK_LEAST, ShortScroll

REFRESH_MS = 30_000
MACHINE_COLUMNS = ("Machine", "State", "Now", "Done", "Failed", "Last change", "Stop file")
RUN_COLUMNS = ("Run", "Machine", "State", "Sigma", "Precision", "Density", "Changed", "Note")
STATE_COLOURS = {"working": "#1e8449", "stopping": "#d35400", "paused": "#b7950b", "stopped": "gray", "idle": ""}
MACHINE_ROLE = Qt.ItemDataRole.UserRole + 1


def _when(t: float) -> str:
    return time.strftime("%m-%d %H:%M", time.localtime(t)) if t else ""


def _f(x, nd: int = 2) -> str:
    return "" if x is None else f"{x:.{nd}f}"


def load(folder: str) -> dict:
    """What the dock shows for ``folder`` (off the GUI thread): ``campaign.overview`` and each machine's log tail."""
    ov = C.overview(folder)
    ov["logs"] = {m.machine: C.log_tail(folder, m.machine) for m in ov["machines"]}
    return ov


def summary_text(ov: dict) -> str:
    c, sm = ov["counts"], ov["summary"]
    bits = [f"{c['filled']} of {ov['slots']} slots filled, {c['active']} under way, {c['claimed']} claimed, "
            f"{c['open']} open, {c['exhausted']} given up"]
    raw, corr = sm.get("raw"), sm.get("corrected")
    if raw:
        bits.append(f"MAE {raw['mae']:.2f} mN/m raw" + (f", {corr['mae']:.2f} box-corrected" if corr else "")
                    + f" ({raw['n']} liquids)")
    k, n = sm.get("density_within_2pct") or (0, 0)
    if n:
        bits.append(f"density within 2 %: {k} of {n}")
    if ov.get("stops"):
        bits.append("stop files: " + ", ".join(ov["stops"]))
    return "; ".join(bits)


class CampaignsPanel(QWidget):
    """The dock's widget. ``win``: the main window (its settings' output folder, ``log``)."""

    def __init__(self, win, parent=None):
        super().__init__(parent)
        self.win = win
        self.ov: dict | None = None
        self.extra: list[str] = []               # campaigns opened by hand (Open folder...)
        self._loading = False
        self._again = False                      # the pause of a computer has changed while a look was under way
        self._finding = False
        self._acting = False
        self.loaded_at = 0.0
        lay = QVBoxLayout(self)
        top = QHBoxLayout()
        top.addWidget(QLabel("Campaign"))
        self.box = QComboBox()
        self.box.setObjectName("campaign_box")
        self.box.setMinimumContentsLength(24)
        self.box.setToolTip("The MD campaigns (a campaign.json) in the output folder, newest first")
        self.box.currentIndexChanged.connect(lambda _i: self.refresh())
        top.addWidget(self.box, 1)
        self.open_btn = QPushButton("Open folder...")
        self.open_btn.setToolTip("A campaign folder (with a campaign.json) from elsewhere")
        self.open_btn.clicked.connect(lambda _c=False: self.open_folder())
        self.show_btn = QPushButton("Show in folder")
        self.show_btn.setToolTip("Open the campaign folder (status.md, runs/, log/) in the file browser")
        self.show_btn.clicked.connect(lambda _c=False: self.show_folder())
        self.refresh_btn = QPushButton("Refresh")
        self.refresh_btn.setToolTip(f"Read the campaign again (it is read every {REFRESH_MS // 1000} s while shown)")
        self.refresh_btn.clicked.connect(lambda _c=False: self.find(then_refresh=True))
        for b in (self.open_btn, self.show_btn, self.refresh_btn):
            top.addWidget(b)
        lay.addLayout(top)
        self.summary = QLabel("No campaign found yet")
        self.summary.setObjectName("campaign_summary")
        self.summary.setWordWrap(True)
        self.summary.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        lay.addWidget(self.summary)
        self.notice = PauseNotice(self._lift)
        lay.addWidget(self.notice)
        self.machines = QTreeWidget()
        self.machines.setObjectName("campaign_machines")
        self.machines.setHeaderLabels(list(MACHINE_COLUMNS))
        self.machines.setRootIsDecorated(False)
        self.machines.header().setSectionResizeMode(2, QHeaderView.ResizeMode.Stretch)
        self.machines.setMaximumHeight(110)
        self.machines.setMinimumHeight(48)
        self.machines.currentItemChanged.connect(lambda *_a: self._selected())
        lay.addWidget(self.machines)
        row = QHBoxLayout()
        self.pause_btn = QPushButton("Pause now")
        self.pause_btn.setToolTip("Its stop file, and its running run paused at the next pause point (a checkpoint is "
                                  "written there); Resume continues it")
        self.pause_btn.clicked.connect(lambda _c=False: self.act("pause"))
        self.stop_btn = QPushButton("Stop after this run")
        self.stop_btn.setToolTip("Its stop file only: its current run finishes, then it starts no new one")
        self.stop_btn.clicked.connect(lambda _c=False: self.act("stop"))
        self.resume_btn = QPushButton("Resume")
        self.resume_btn.setToolTip("Remove its stop file; on this computer also start its agent, which continues a "
                                   "paused run first")
        self.resume_btn.clicked.connect(lambda _c=False: self.act("resume"))
        for b in (self.pause_btn, self.stop_btn, self.resume_btn):
            row.addWidget(b)
        self.detail = QLabel("")
        self.detail.setObjectName("campaign_detail")
        self.detail.setWordWrap(True)
        self.detail.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        row.addWidget(self.detail, 1)
        lay.addLayout(row)
        self.result = QLabel("")
        self.result.setObjectName("campaign_result")
        self.result.setWordWrap(True)
        self.result.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.result.setStyleSheet("color: gray;")
        lay.addWidget(self.result)
        self.tabs = QTabWidget()
        self.liquids = QTreeWidget()
        self.liquids.setObjectName("campaign_liquids")
        self.liquids.setRootIsDecorated(False)
        self.runs = QTreeWidget()
        self.runs.setObjectName("campaign_runs")
        self.runs.setHeaderLabels(list(RUN_COLUMNS))
        self.runs.setRootIsDecorated(False)
        self.log = QPlainTextEdit()
        self.log.setObjectName("campaign_log")
        self.log.setReadOnly(True)
        self.log.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        for w in (self.liquids, self.runs, self.log):      # a header and a row, where the dock is low
            w.setMinimumHeight(48)
        self.tabs.addTab(self.liquids, "Liquids")
        self.tabs.addTab(self.runs, "Runs")
        self.tabs.addTab(self.log, "Log")
        lay.addWidget(self.tabs, 1)
        self.timer = QTimer(self)
        self.timer.setInterval(REFRESH_MS)
        self.timer.timeout.connect(lambda: self.refresh())
        self._buttons()

    # ------------------------------------------------------------------ where the campaigns are
    def root(self) -> Path | None:
        s = getattr(self.win, "s", None)
        try:
            out = s.output_path() if s is not None else None
        except Exception:  # noqa: BLE001 - no output folder set
            out = None
        return Path(out) if out is not None else None

    def find(self, then_refresh: bool = False, wait: bool = False):
        """Look for campaigns under the output folder (off the GUI thread unless ``wait``)."""
        root = self.root()
        if self._finding:
            return None

        def done(found):
            self._finding = False
            self.set_campaigns([str(p) for p in found or []])
            if then_refresh:
                self.refresh(wait=wait)

        if root is None or not root.is_dir():
            done([])
            return None
        if wait:
            return done(C.find_campaigns(root))
        self._finding = True
        workers.start(workers.FunctionWorker(C.find_campaigns, root), self, done, lambda _m: done([]))
        return None

    def set_campaigns(self, folders: list[str]) -> None:
        cur = self.current()
        want = list(dict.fromkeys([*folders, *self.extra]))
        have = [self.box.itemData(i) for i in range(self.box.count())]
        if want == have:
            return
        self.box.blockSignals(True)
        self.box.clear()
        for f in want:
            self.box.addItem(Path(f).name, f)
            self.box.setItemData(self.box.count() - 1, f, Qt.ItemDataRole.ToolTipRole)
        i = want.index(cur) if cur in want else 0
        if want:
            self.box.setCurrentIndex(i)
        self.box.blockSignals(False)
        if not want:
            self.summary.setText("No campaign in the output folder: Open folder... picks one (a folder with a "
                                 "campaign.json; docs/CAMPAIGNS.md)")

    def current(self) -> str | None:
        return self.box.currentData()

    def open_folder(self, folder: str | None = None, wait: bool = False) -> None:
        if folder is None:
            start = str(self.root() or Path.home())
            folder = QFileDialog.getExistingDirectory(self, "A campaign folder", start)
            if not folder:
                return
        if not (Path(folder) / C.SPEC_FILE).is_file():
            self.result.setText(f"{folder} has no {C.SPEC_FILE}")
            return
        if folder not in self.extra:
            self.extra.append(folder)
        self.set_campaigns([self.box.itemData(i) for i in range(self.box.count())])
        self.box.blockSignals(True)                   # one read below, not a second one from the index change
        self.box.setCurrentIndex(self.box.findData(folder))
        self.box.blockSignals(False)
        self.refresh(wait=wait)

    def show_folder(self) -> None:
        f = self.current()
        if f:
            QDesktopServices.openUrl(QUrl.fromLocalFile(f))

    # ------------------------------------------------------------------ reading
    def look_again(self) -> None:
        """The pause of a computer has changed: show it, also when a look that began before the change is still under way."""
        if self._loading:
            self._again = True
        elif self.isVisible():
            self.refresh()

    def refresh(self, wait: bool = False):
        folder = self.current()
        if not folder or self._loading:
            return None
        self._again = False

        def done(ov):
            self._loading = False
            if ov is not None and ov.get("folder") == str(Path(folder)) and folder == self.current():
                self.show_overview(ov)
            if self._again:
                self.refresh()

        def failed(msg):
            self._loading = self._again = False
            self.summary.setText(f"Could not read {folder}: {msg}")

        if wait:
            try:
                return done(load(folder))
            except Exception as exc:  # noqa: BLE001 - shown in the dock
                return failed(f"{type(exc).__name__}: {exc}")
        self._loading = True
        workers.start(workers.FunctionWorker(load, folder), self, done, failed)
        return None

    def show_overview(self, ov: dict) -> None:
        self.ov = ov
        self.loaded_at = time.time()
        self.summary.setText(summary_text(ov) + f" (read {time.strftime('%H:%M:%S')})")
        sel = self.selected_machine()
        self.machines.clear()
        for v in ov["machines"]:
            it = QTreeWidgetItem([v.machine + ("  (this computer)" if v.this_computer else ""), v.state,
                                  v.now or "nothing", str(v.done), str(v.failed), _when(v.last_change), v.stop])
            it.setData(0, MACHINE_ROLE, v.machine)
            it.setToolTip(1, v.detail or v.state)
            it.setToolTip(2, v.now)
            colour = STATE_COLOURS.get(v.state, "")
            if colour:
                it.setForeground(1, _brush(colour))
            self.machines.addTopLevelItem(it)
            if v.machine == sel or (sel is None and self.machines.topLevelItemCount() == 1):
                self.machines.setCurrentItem(it)
        for i in range(len(MACHINE_COLUMNS)):
            if i != 2:
                self.machines.resizeColumnToContents(i)
        self._fill_liquids(ov)
        self._fill_runs(ov)
        self._selected()

    def _fill_liquids(self, ov: dict) -> None:
        spec, sm = ov["spec"], ov["summary"]
        heads = ["Liquid", "Ref"] + [f"{s} sigma (n)" for s in spec.sizes] + ["Box-corrected", "Diff raw",
                                                                             "Diff corr.", "Density rel.", "Slots"]
        keep = _sort_of(self.liquids)
        self.liquids.clear()
        self.liquids.setHeaderLabels(heads)
        for r in sm["liquids"]:
            cells = [r["name"], _f(r["sigma_ref"])]
            for s in spec.sizes:
                v = r["sizes"].get(s)
                cells.append(f"{v['mean']:.2f} ± {v['se']:.2f} ({v['n']})" if v else "")
            c = r.get("corrected")
            rel = (r.get("density") or {}).get("rel")
            slots = f"{r['filled']}/{r['slots']}" + (f", {r['active']} running" if r["active"] else "") + \
                    (f", {r['exhausted']} given up" if r["exhausted"] else "")
            cells += [f"{c['mean']:.2f} ± {c['se']:.2f}" if c else "", _f(r.get("diff_raw")),
                      _f(r.get("diff_corrected")), "" if rel is None else f"{100 * rel:+.1f} %", slots]
            it = QTreeWidgetItem(cells)
            it.setToolTip(0, f"{r['name']}: {r['key']} ({r['class']})")
            self.liquids.addTopLevelItem(it)
        _sort_again(self.liquids, keep)
        for i in range(len(heads)):
            self.liquids.resizeColumnToContents(i)
        self.liquids.setColumnWidth(0, min(self.liquids.columnWidth(0), 300))    # long names: the tooltip has them

    def _fill_runs(self, ov: dict) -> None:
        keep = _sort_of(self.runs)
        self.runs.clear()
        for r in sorted(ov["runs"], key=lambda r: -r.changed):
            sig = f"{r.sigma:.2f} ± {r.se:.2f}" if r.sigma is not None and r.se is not None else ""
            it = QTreeWidgetItem([r.name, r.machine, r.state, sig, r.precision, _f(r.density, 4), _when(r.changed),
                                  r.error[:120]])
            it.setToolTip(0, r.folder)
            it.setToolTip(7, r.error)
            self.runs.addTopLevelItem(it)
        _sort_again(self.runs, keep)
        for i in range(len(RUN_COLUMNS) - 1):
            self.runs.resizeColumnToContents(i)

    # ------------------------------------------------------------------ the selected machine
    def selected_machine(self) -> str | None:
        it = self.machines.currentItem()
        return it.data(0, MACHINE_ROLE) if it is not None else None

    def view(self, machine: str | None) -> C.MachineView | None:
        if not self.ov or not machine:
            return None
        return next((v for v in self.ov["machines"] if v.machine == machine), None)

    def _selected(self) -> None:
        v = self.view(self.selected_machine())
        self._buttons(v)
        if v is None:
            self.log.setPlainText("")
            self.notice.show_pause(None, None)
            return
        self.detail.setText(v.detail or v.state)
        self.notice.show_pause(v.machine, v.computer)
        if getattr(self.win, "computer_pause", None) is not None:
            self.win.computer_pause.check()          # the notice's link may just have lifted it
        lines = (self.ov or {}).get("logs", {}).get(v.machine) or []
        self.log.setPlainText("\n".join(lines) or f"No log/{v.machine}.log yet")
        self.log.verticalScrollBar().setValue(self.log.verticalScrollBar().maximum())

    def _buttons(self, v: C.MachineView | None = None) -> None:
        on = v is not None and not self._acting
        going = on and any(r.state in ("running", "pausing") for r in v.active)
        self.pause_btn.setEnabled(bool(going and not any(r.state == "pausing" for r in v.active)))
        self.stop_btn.setEnabled(bool(on and not v.stop))
        resumable = on and (bool(v.stop) or (v.agent.get("alive") is False))
        self.resume_btn.setEnabled(bool(resumable))
        if v is not None and v.agent.get("alive") is None:
            self.resume_btn.setToolTip("Remove its stop file; its agent runs on that computer (the reply says how to "
                                       "start it there if it is not running)")
        else:
            self.resume_btn.setToolTip("Remove its stop file and start its agent here, which continues a paused run "
                                       "first")

    # ------------------------------------------------------------------ the buttons
    def act(self, what: str, wait: bool = False):
        folder, machine = self.current(), self.selected_machine()
        if not folder or not machine or self._acting:
            return None
        fn = {"pause": lambda: C.pause_machine(folder, machine, "Campaigns panel"),
              "stop": lambda: C.stop_after_run(folder, machine, "Campaigns panel"),
              "resume": lambda: C.resume_machine(folder, machine)}[what]

        def done(out):
            self._acting = False
            lines = [out] if isinstance(out, str) else list(out or [])
            text = f"{machine}: " + "; ".join(lines)
            self.result.setText(text)
            if hasattr(self.win, "log"):
                self.win.log(f"Campaign {Path(folder).name}: {text}")
            self.refresh(wait=wait)

        def failed(msg):
            self._acting = False
            self.result.setText(f"{machine}: {msg}")
            self._buttons(self.view(machine))

        self._acting = True
        self._buttons(None)
        if wait:
            try:
                return done(fn())
            except Exception as exc:  # noqa: BLE001 - shown in the dock
                return failed(f"{type(exc).__name__}: {exc}")
        workers.start(workers.FunctionWorker(fn), self, done, failed)
        return None

    def _lift(self, fn) -> None:
        """The pause notice's link: lift the pause of the computer or of every computer, and read the campaign again."""
        def done(text) -> None:
            self.result.setText(str(text))
            self.refresh()

        workers.start(workers.FunctionWorker(fn), self, done, self.result.setText)

    # ------------------------------------------------------------------ shown or not
    def on_visibility(self, visible: bool) -> None:
        if visible:
            if not self.timer.isActive():
                self.timer.start()
            if time.time() - self.loaded_at > 5:
                self.find(then_refresh=True)
        else:
            self.timer.stop()


def _sort_of(tree: QTreeWidget) -> tuple:
    """The sort a header click chose ((-1, ...) before any), and sorting off while the rows are filled."""
    h = tree.header()
    keep = (h.sortIndicatorSection() if tree.isSortingEnabled() else -1, h.sortIndicatorOrder())
    tree.setSortingEnabled(False)
    return keep


def _sort_again(tree: QTreeWidget, keep: tuple) -> None:
    """Sorting on header clicks again; until the first click the rows stay in the order they were added."""
    tree.header().setSortIndicator(*keep)
    tree.setSortingEnabled(True)


def _brush(colour: str):
    from PySide6.QtGui import QBrush, QColor

    return QBrush(QColor(colour))


def install(win) -> None:
    panel = CampaignsPanel(win)
    dock = QDockWidget("Campaigns", win)
    dock.setObjectName("campaigns")
    dock.setWidget(ShortScroll(panel, least=DOCK_LEAST, grows=True))
    win.addDockWidget(Qt.DockWidgetArea.BottomDockWidgetArea, dock)
    dock.hide()                               # the workspaces show it (Simulate: next to Results and Jobs)
    toggle = dock.toggleViewAction()
    toggle.setText("Campaigns")
    toggle.setToolTip("MD campaigns over several machines: where each stands, and pause, stop or resume a machine")
    for action in win.menuBar().actions():
        if action.menu() is not None and action.text().replace("&", "") == "View":
            action.menu().addAction(toggle)
            break
    dock.visibilityChanged.connect(panel.on_visibility)
    if getattr(win, "computer_pause", None) is not None:
        win.computer_pause.changed.connect(lambda _st: panel.look_again())
    win.campaigns_dock = dock
    win.campaigns_panel = panel
