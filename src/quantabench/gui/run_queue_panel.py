"""The Run queue dock (RUN-QUEUE-1): MD run folders worked through one after another, also with this window closed (``md.run_queue``).

    Computer [workstation (this computer) v] ether_r2 is running, 5.2 of 13 ns; 3 runs wait; all done about Sat 03:10.
    [Add runs...] [Remove] [Up] [Down]   [Start] [Pause after this run] [Pause now] [Times...]   After a failed run [go on with the next v]
    Runs | Log
      #  Run        State    Progress       Start    End        Result
      1  ether_r1   done     13 / 13 ns     22:10    02:41      σ = 15.8 ± 0.9 mN/m
      2  ether_r2   running  5.2 / 13 ns    02:41    ~07:05

The queue is a list on disk and a process of its own; the dock reads both off the GUI thread when it is shown, every 10 s while it is
shown, and after each button. The buttons write the list (``run_queue.add``, ``move``, ``pause`` ...), and Start starts the process on
this computer. Another computer's queue is here too when the computers share the settings folder: everything but Start works on it.

The Jobs dock keeps its own list for this window's session: a job from there ends its waiting when the window closes. A run that the
queue works on shows up there under the runs started outside the window, like any other.
"""

from __future__ import annotations

import time
from collections.abc import Iterable
from pathlib import Path

from PySide6.QtCore import QDateTime, Qt, QTime, QTimer, QUrl
from PySide6.QtGui import QBrush, QColor, QDesktopServices
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QDateTimeEdit,
    QDialog,
    QDialogButtonBox,
    QDockWidget,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMenu,
    QPlainTextEdit,
    QPushButton,
    QTabWidget,
    QTimeEdit,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..md import run_queue as Q
from . import workers
from .collapsible import more_options
from .computer_pause import PauseNotice
from .fit import DOCK_LEAST, ShortScroll, WrapRow

REFRESH_MS = 10_000
COLUMNS = ("#", "Run", "State", "Progress", "Start", "End", "Result")
STATE_COLOURS = {"running": "#1e8449", "paused": "#b7950b", "failed": "#c0392b", "missing": "#c0392b", "done": "gray"}
ID = Qt.ItemDataRole.UserRole + 1
ON_FAILURE = (("continue", "go on with the next"), ("stop", "wait for Resume"))


def load(machine: str) -> dict:
    """What the dock shows of one queue (off the GUI thread)."""
    return {**Q.overview(machine), "log": Q.log_tail(machine), "machines": Q.machines()}


def when(iso: str | None, expected: float | None) -> str:
    """The time a run started or ended; "~" and the expected one before that."""
    if iso:
        try:
            return Q.clock_text(time.mktime(time.strptime(iso[:19], "%Y-%m-%dT%H:%M:%S")))
        except ValueError:
            return iso
    return f"~{Q.clock_text(expected)}" if expected else ""


def progress(r: dict) -> str:
    if not r.get("ns_total"):
        return ""
    text = f"{r['ns_done'] or 0:.3g} / {r['ns_total']:.3g} ns"
    return text + (f", {r['where']}" if r["state"] == "running" and r.get("where") else "")


# ------------------------------------------------------------------------------------------------ Add runs...
class AddRunsDialog(QDialog):
    """Tick the run folders to queue: the ones in the output folder that are not finished, newest first, and any other by Folder..."""

    def __init__(self, found: Iterable[dict], queued: Iterable[str] = (), parent=None, start: str = ""):
        super().__init__(parent)
        self.setWindowTitle("Add runs to the queue")
        self.setObjectName("queue_add_dialog")
        self.resize(560, 460)
        self.start = start
        self.queued = {str(Path(f)) for f in queued}
        lay = QVBoxLayout(self)
        intro = QLabel("Runs that are written and not finished. They run in the order of this list.")
        intro.setWordWrap(True)
        lay.addWidget(intro)
        self.list = QListWidget()
        self.list.setObjectName("queue_add_list")
        self.list.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.list.itemChanged.connect(lambda _i: self._buttons())
        lay.addWidget(self.list, 1)
        row = QHBoxLayout()
        self.folder_btn = QPushButton("Folder...")
        self.folder_btn.setToolTip("A run folder from elsewhere, or a folder that holds runs")
        self.folder_btn.clicked.connect(lambda _c=False: self.pick_folder())
        self.all_btn = QPushButton("Tick all")
        self.all_btn.clicked.connect(lambda _c=False: self.tick_all())
        row.addWidget(self.folder_btn)
        row.addWidget(self.all_btn)
        row.addStretch(1)
        lay.addLayout(row)
        self.first = QCheckBox("Before the runs that wait")
        self.first.setObjectName("queue_add_first")
        lay.addWidget(self.first)
        self.analysis = QCheckBox("Make each run's analysis when it is done")
        self.analysis.setObjectName("queue_add_analysis")
        self.analysis.setChecked(True)
        self.analysis.setToolTip("The surface tension of a slab, the density of a bulk liquid and so on: what the button in Simulate's Runs step makes")
        lay.addWidget(self.analysis)
        sec, form = more_options("queue_add", "engine variant, priority, a frozen version")
        self.variant = QLineEdit()
        self.variant.setObjectName("queue_add_variant")
        self.variant.setPlaceholderText("chosen by the run")
        self.variant.setToolTip("The engine variant for these runs, for example opencl-single or gpu-ewald (md run --variant)")
        form.addRow("Engine variant", self.variant)
        self.priority = QComboBox()
        self.priority.setObjectName("queue_add_priority")
        self.priority.addItem("As in the settings", "")
        from .. import priority as P

        for level in P.PRIORITIES:
            self.priority.addItem(level, level)
        self.priority.setToolTip("How much these runs give way to other programs on the computer (md run --priority)")
        form.addRow("Priority", self.priority)
        self.code = QComboBox()
        self.code.setObjectName("queue_add_code")
        self.code.addItem("A code folder beside the runs, when there is one", None)
        self.code.addItem("Always this QuantaBench", "")
        self.code.setToolTip("Runs that belong together can keep one version: a folder code/ beside them with a copy of the quantabench package")
        form.addRow("Runs with", self.code)
        lay.addWidget(sec)
        self.box = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        self.box.button(QDialogButtonBox.StandardButton.Ok).setText("Add to queue")
        self.box.accepted.connect(self.accept)
        self.box.rejected.connect(self.reject)
        lay.addWidget(self.box)
        for r in found:
            self.add(r["folder"], r)
        self._buttons()

    def add(self, folder: str, info: dict | None = None, ticked: bool = False) -> None:
        folder = str(Path(folder))
        if folder in self.queued or any(self.list.item(i).data(ID) == folder for i in range(self.list.count())):
            return
        info = info or {}
        if info.get("state") == "done" or info.get("alive"):
            return
        state = info.get("state", "")
        text = Path(folder).name + ("" if state in ("", "written") else f"  ({state})")
        it = QListWidgetItem(text)
        it.setData(ID, folder)
        it.setToolTip(folder)
        it.setFlags(it.flags() | Qt.ItemFlag.ItemIsUserCheckable)
        it.setCheckState(Qt.CheckState.Checked if ticked else Qt.CheckState.Unchecked)
        self.list.addItem(it)

    def pick_folder(self, folder: str | None = None) -> None:
        from ..md import sim
        from ..md import simulate as SIM

        if folder is None:
            folder = QFileDialog.getExistingDirectory(self, "A run folder, or a folder that holds runs", self.start)
            if not folder:
                return
        if sim.is_run_folder(folder):
            self.add(folder, ticked=True)
        else:
            for r in sorted(SIM.find_runs(folder), key=lambda r: r["folder"]):
                self.add(r["folder"], r, ticked=True)
        self._buttons()

    def tick_all(self) -> None:
        on = len(self.ticked()) < self.list.count()
        for i in range(self.list.count()):
            self.list.item(i).setCheckState(Qt.CheckState.Checked if on else Qt.CheckState.Unchecked)

    def ticked(self) -> list[str]:
        items = [self.list.item(i) for i in range(self.list.count())]
        return [it.data(ID) for it in items if it.checkState() == Qt.CheckState.Checked]

    def _buttons(self) -> None:
        n = len(self.ticked())
        self.box.button(QDialogButtonBox.StandardButton.Ok).setEnabled(n > 0)
        self.box.button(QDialogButtonBox.StandardButton.Ok).setText(f"Add {n} to queue" if n else "Add to queue")
        self.all_btn.setEnabled(self.list.count() > 0)

    def options(self) -> dict:
        return {"first": self.first.isChecked(), "analyze": self.analysis.isChecked(), "variant": self.variant.text().strip(),
                "priority": self.priority.currentData(), "code": self.code.currentData()}


# ------------------------------------------------------------------------------------------------ Times...
class TimesDialog(QDialog):
    """When the queue may work: its hours, and once a time to pause and a time to go on (``run_queue.plan``)."""

    HOURS = (("machine", "This computer's time window"), ("own", "Only these hours"), ("any", "Any hour"))

    def __init__(self, ov: dict, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Times of the run queue")
        self.setObjectName("queue_times_dialog")
        lay = QVBoxLayout(self)
        intro = QLabel("When it is time to pause, the current run stops with a checkpoint, and later it goes on from there.")
        intro.setWordWrap(True)
        lay.addWidget(intro)
        form = QFormLayout()
        form.setFieldGrowthPolicy(QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
        self.hours = QComboBox()
        self.hours.setObjectName("queue_hours")
        for key, text in self.HOURS:
            if key == "machine":
                text += f" ({ov['machine_hours']})" if ov.get("machine_hours") else " (Machines; none set)" if ov["hours"] == "machine" else " (Machines)"
            self.hours.addItem(text, key)
        self.hours.setToolTip("The hours the queue may work. A computer's time window is set in View > Machines, and its worker keeps to it too")
        form.addRow("Works", self.hours)
        row = QHBoxLayout()
        self.begin, self.end = QTimeEdit(), QTimeEdit()
        own = ov["hours"] if ov["hours"] not in ("machine", "any") else "22:00-07:00"
        for box, text, name, tip in ((self.begin, own[:5], "queue_hours_from", "From this time on, on the queue's own computer"),
                                     (self.end, own[6:], "queue_hours_to", "Until this time. An end before the start goes over midnight")):
            box.setObjectName(name)
            box.setDisplayFormat("HH:mm")
            box.setTime(QTime.fromString(text, "HH:mm"))
            box.setToolTip(tip)
        row.addWidget(self.begin)
        row.addWidget(QLabel("to"))
        row.addWidget(self.end)
        row.addStretch(1)
        self.own = QWidget()
        self.own.setLayout(row)
        row.setContentsMargins(0, 0, 0, 0)
        form.addRow("From", self.own)
        self.pause_on, self.pause_at = self._once(form, "Pause once at", "queue_pause_at", ov.get("pause_at"), 3,
                                                  "The queue pauses at this time and stays so until Resume, or until the time below")
        self.resume_on, self.resume_at = self._once(form, "Go on once at", "queue_resume_at", ov.get("resume_at"), 12,
                                                    "The queue goes on by itself at this time, with the run that was stopped")
        lay.addLayout(form)
        self.finish = QCheckBox("Let the current run finish first")
        self.finish.setObjectName("queue_finish_first")
        self.finish.setToolTip("Off: the run stops with a checkpoint when it is time. On: it goes on until it is done, and only then the queue pauses")
        self.finish.setChecked(bool(ov.get("finish_first")))
        lay.addWidget(self.finish)
        self.note = QLabel("")
        self.note.setObjectName("queue_times_note")
        self.note.setWordWrap(True)
        lay.addWidget(self.note)
        self.box = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        self.box.accepted.connect(self.accept)
        self.box.rejected.connect(self.reject)
        lay.addWidget(self.box)
        self.paused = bool(ov.get("paused")) and (ov.get("rest") or {}).get("by") != "hours"
        self.hours.setCurrentIndex(self.hours.findData(ov["hours"] if ov["hours"] in ("machine", "any") else "own"))
        self.hours.currentIndexChanged.connect(lambda _i: self._check())
        for w in (self.begin, self.end):
            w.timeChanged.connect(lambda _t: self._check())
        for w in (self.pause_at, self.resume_at):
            w.dateTimeChanged.connect(lambda _t: self._check())
        for w in (self.pause_on, self.resume_on):
            w.toggled.connect(lambda _c: self._check())
        self._check()

    def _once(self, form, text: str, name: str, t: float | None, later_h: int, tip: str):
        on, box = QCheckBox(text), QDateTimeEdit()
        on.setObjectName(f"{name}_on")
        on.setToolTip(tip)
        on.setChecked(bool(t))
        box.setObjectName(name)
        box.setDisplayFormat("ddd d MMM  HH:mm")
        box.setCalendarPopup(True)
        box.setToolTip(tip)
        t = t or (time.time() // 3600 + 1 + later_h) * 3600
        box.setDateTime(QDateTime.fromSecsSinceEpoch(int(t)))
        form.addRow(on, box)
        return on, box

    def _check(self) -> None:
        self.own.setEnabled(self.hours.currentData() == "own")
        self.pause_at.setEnabled(self.pause_on.isChecked())
        self.resume_at.setEnabled(self.resume_on.isChecked())
        v, wrong = self.values(), ""
        now = time.time()
        if self.hours.currentData() == "own" and self.begin.time() == self.end.time():
            wrong = "The hours begin and end at the same time."
        elif any(t is not None and t <= now for t in (v["pause_at"], v["resume_at"])):
            wrong = "A time here is over already."
        elif v["pause_at"] and v["resume_at"] and v["resume_at"] <= v["pause_at"] and not self.paused:
            wrong = "It would go on before it pauses."
        self.note.setText(wrong)
        self.note.setVisible(bool(wrong))
        self.box.button(QDialogButtonBox.StandardButton.Ok).setEnabled(not wrong)

    def values(self) -> dict:
        """``run_queue.plan``'s options."""
        def at(on, box):
            return float(box.dateTime().toSecsSinceEpoch()) if on.isChecked() else None

        key = self.hours.currentData()
        return {"hours": f"{self.begin.time().toString('HH:mm')}-{self.end.time().toString('HH:mm')}" if key == "own" else key,
                "pause_at": at(self.pause_on, self.pause_at), "resume_at": at(self.resume_on, self.resume_at), "finish_first": self.finish.isChecked()}


# ------------------------------------------------------------------------------------------------ the dock
class RunQueuePanel(QWidget):
    """The dock's widget. ``win``: the main window (its settings' output folder, ``log``)."""

    def __init__(self, win, parent=None):
        super().__init__(parent)
        self.win = win
        self.ov: dict | None = None
        self._loading = self._acting = False
        self._again = False                       # the pause of a computer has changed while a look was under way
        self.loaded_at = 0.0
        lay = QVBoxLayout(self)
        top = QHBoxLayout()
        top.addWidget(QLabel("Computer"))
        self.machine_box = QComboBox()
        self.machine_box.setObjectName("queue_machine")
        self.machine_box.setToolTip("Every computer has its own queue. Another one is listed when it shares this computer's settings folder")
        self.machine_box.addItem(f"{Q.machine_name()} (this computer)", Q.machine_name())
        self.machine_box.currentIndexChanged.connect(lambda _i: self.refresh())
        top.addWidget(self.machine_box)
        self.head = QLabel("")
        self.head.setObjectName("queue_headline")
        self.head.setWordWrap(True)
        self.head.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        top.addWidget(self.head, 1)
        lay.addLayout(top)
        self.notice = PauseNotice(lambda fn: self.act(lambda _m: fn()))
        lay.addWidget(self.notice)

        def button(text: str, name: str, tip: str, slot) -> QPushButton:
            b = QPushButton(text)
            b.setObjectName(name)
            b.setToolTip(tip)
            b.clicked.connect(lambda _c=False: slot())
            return b

        self.add_btn = button("Add runs...", "queue_add", "Put written run folders into the queue (quantabench-cli md queue add)", self.add_runs)
        self.remove_btn = button("Remove", "queue_remove", "Take the selected runs off the list; their folders stay as they are", self.remove)
        self.up_btn = button("Up", "queue_up", "Run the selected one earlier", lambda: self.move_selected(-1))
        self.down_btn = button("Down", "queue_down", "Run the selected one later", lambda: self.move_selected(1))
        self.start_btn = button("Start", "queue_start", "", self.start)
        self.pause_btn = button("Pause after this run", "queue_pause", "The current run finishes, and no other one starts until Resume",
                                lambda: self.pause(False))
        self.now_btn = button("Pause now", "queue_pause_now", "The current run stops at its next pause point with a checkpoint, and Resume continues it "
                                                              "from there", lambda: self.pause(True))
        self.times_btn = button("Times...", "queue_times", "The hours the queue may work, and once a time to pause and a time to go on "
                                                           "(quantabench-cli md queue hours, pause --at, resume --at)", self.times)
        self.failure = QComboBox()
        self.failure.setObjectName("queue_on_failure")
        for key, text in ON_FAILURE:
            self.failure.addItem(text, key)
        self.failure.setToolTip("What the queue does when a run fails or blows up. The failed run is never started again by itself")
        self.failure.activated.connect(lambda _i: self.on_failure(self.failure.currentData()))
        lay.addWidget(WrapRow([self.add_btn, self.remove_btn, self.up_btn, self.down_btn],
                              [self.start_btn, self.pause_btn, self.now_btn, self.times_btn],
                              [QLabel("After a failed run"), self.failure]))

        self.tabs = QTabWidget()
        self.table = QTreeWidget()
        self.table.setObjectName("queue_table")
        self.table.setHeaderLabels(list(COLUMNS))
        self.table.setRootIsDecorated(False)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.table.header().setSectionResizeMode(QHeaderView.ResizeMode.Interactive)
        self.table.header().setStretchLastSection(True)
        self.table.itemSelectionChanged.connect(self._buttons)
        self.table.itemDoubleClicked.connect(lambda it, _c: self.show_run(it.data(0, ID)))
        self.table.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.table.customContextMenuRequested.connect(self._menu)
        self.log = QPlainTextEdit()
        self.log.setObjectName("queue_log")
        self.log.setReadOnly(True)
        self.log.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        for w in (self.table, self.log):
            w.setMinimumHeight(48)
        self.tabs.addTab(self.table, "Runs")
        self.tabs.addTab(self.log, "Log")
        lay.addWidget(self.tabs, 1)
        self.said = QLabel("")
        self.said.setObjectName("queue_message")
        self.said.setWordWrap(True)
        self.said.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.said.hide()
        lay.addWidget(self.said)
        self.timer = QTimer(self)
        self.timer.setInterval(REFRESH_MS)
        self.timer.timeout.connect(lambda: self.refresh())
        self._buttons()

    # ------------------------------------------------------------------ reading
    def machine(self) -> str:
        return self.machine_box.currentData() or Q.machine_name()

    def look_again(self) -> None:
        """The pause of a computer has changed: show it, also when a look that began before the change is still under way."""
        if self._loading:
            self._again = True
        elif self.isVisible():
            self.refresh()

    def refresh(self, wait: bool = False) -> None:
        if self._loading:
            return
        self._again, machine = False, self.machine()

        def done(ov):
            self._loading = False
            if ov is not None and machine == self.machine():
                self.show_overview(ov)
            if self._again:
                self.refresh()

        def failed(msg):
            self._loading = self._again = False
            self.head.setText(f"The queue could not be read: {msg}")

        if wait:
            try:
                done(load(machine))
            except Exception as exc:  # noqa: BLE001 - shown in the dock
                failed(f"{type(exc).__name__}: {exc}")
            return
        self._loading = True
        workers.start(workers.FunctionWorker(load, machine), self, done, failed)

    def show_overview(self, ov: dict) -> None:
        self.ov = ov
        self.loaded_at = time.time()
        have = [self.machine_box.itemData(i) for i in range(self.machine_box.count())]
        for m in ov["machines"]:
            if m not in have:
                self.machine_box.addItem(m, m)
        warn = f" {', '.join(ov['conflicts'])}: two computers changed this queue at the same time, look whether a change is missing." if ov["conflicts"] else ""
        self.head.setText(Q.headline(ov) + warn)
        self.notice.show_pause(ov["machine"], ov["computer"])
        if getattr(self.win, "computer_pause", None) is not None:
            self.win.computer_pause.check()          # the notice's link may just have lifted it
        self.head.setToolTip(ov["plan"])
        chosen = set(self.selected())
        self.table.blockSignals(True)
        self.table.clear()
        for r in ov["rows"]:
            state = r["state"] if r["state"] != "missing" else "folder missing"
            it = QTreeWidgetItem([str(r["n"]), r["name"], state, progress(r), when(r["started"], r["start_at"]), when(r["ended"], r["end_at"]),
                                  r["error"] or r["result"] or r["analysis"]])
            it.setData(0, ID, r["id"])
            it.setToolTip(1, r["folder"])
            it.setToolTip(6, it.text(6))
            colour = STATE_COLOURS.get(r["state"])
            if colour:
                it.setForeground(2, QBrush(QColor(colour)))
            self.table.addTopLevelItem(it)
            if r["id"] in chosen:
                it.setSelected(True)
        self.table.blockSignals(False)
        for i in range(len(COLUMNS) - 1):
            self.table.resizeColumnToContents(i)
        self.table.setColumnWidth(1, min(self.table.columnWidth(1), 260))
        i = self.failure.findData(ov["on_failure"])
        if i >= 0 and not self.failure.view().isVisible():
            self.failure.setCurrentIndex(i)
        text = "\n".join(ov.get("log") or []) or "Nothing has run yet"
        if text != self.log.toPlainText():
            self.log.setPlainText(text)
            self.log.verticalScrollBar().setValue(self.log.verticalScrollBar().maximum())
        self._buttons()

    # ------------------------------------------------------------------ the selection
    def selected(self) -> list[str]:
        return [it.data(0, ID) for it in self.table.selectedItems()]

    def row(self, key: str) -> dict | None:
        return next((r for r in (self.ov or {}).get("rows", []) if r["id"] == key), None)

    def _buttons(self) -> None:
        ov, free = self.ov, not self._acting
        rows = [r for r in map(self.row, self.selected()) if r]
        idle = [r for r in rows if r["state"] not in ("running",)]
        self.add_btn.setEnabled(free)
        self.times_btn.setEnabled(bool(free and ov))
        self.remove_btn.setEnabled(free and bool(rows) and len(idle) == len(rows))
        one = rows[0] if len(rows) == 1 and rows[0]["state"] in ("waiting", "paused", "missing") else None
        above = (ov or {}).get("rows", [])[one["n"] - 2] if one and one["n"] > 1 else None
        self.up_btn.setEnabled(bool(free and above and above["state"] in ("waiting", "paused", "missing")))
        self.down_btn.setEnabled(bool(free and one and one["n"] < len(ov["rows"])))
        c = ov["counts"] if ov else dict.fromkeys(Q.STATES, 0)
        left, running = c["waiting"] + c["paused"], c["running"] > 0
        held = bool(ov and (ov["paused"] or ov["hold"]))       # by itself; the computer's pause has its own line and link (PAUSE-1)
        here = bool(ov and ov["here"])
        self.start_btn.setText("Resume" if held else "Start")
        self.start_btn.setEnabled(bool(free and ov and (held or here and left and not ov["alive"])))
        self.start_btn.setToolTip("Go on with the queue; a paused run continues from its checkpoint" if held else
                                  "Run the queue on this computer, one run after another. It goes on when this window is closed" if here else
                                  "A queue is started on its own computer")
        self.pause_btn.setEnabled(bool(free and ov and not ov["paused"] and (running or left and ov["alive"])))
        self.now_btn.setEnabled(bool(free and ov and running))

    # ------------------------------------------------------------------ the buttons
    def act(self, fn, wait: bool = False) -> None:
        """Run ``fn(machine)`` off the GUI thread, show what it says, and read the queue again."""
        if self._acting:
            return
        machine = self.machine()

        def done(out):
            self._acting = False
            text = out if isinstance(out, str) else " ".join(out) if isinstance(out, list) and all(isinstance(x, str) for x in out) else ""
            self.say(text)
            self.refresh(wait=wait)

        def failed(msg):
            self._acting = False
            self.say(msg.split("QueueError: ")[-1])
            self.refresh(wait=wait)

        self._acting = True
        self._buttons()
        if wait:
            try:
                out = fn(machine)
            except Exception as exc:  # noqa: BLE001 - shown in the dock
                failed(str(exc))
            else:
                done(out)
            return
        workers.start(workers.FunctionWorker(fn, machine), self, done, failed)

    def say(self, text: str) -> None:
        self.said.setText(text)
        self.said.setVisible(bool(text))
        if text and hasattr(self.win, "log"):
            self.win.log(f"Run queue: {text}")

    def root(self) -> Path | None:
        s = getattr(self.win, "s", None)
        try:
            return Path(s.output_path()) if s is not None else None
        except Exception:  # noqa: BLE001 - no output folder set
            return None

    def add_runs(self) -> None:
        """The Add runs window, with the runs of the output folder (looked for off the GUI thread)."""
        from ..md import simulate as SIM

        root = self.root()
        if root is None or not root.is_dir():
            self._ask([])
            return
        self.add_btn.setEnabled(False)
        workers.start(workers.FunctionWorker(SIM.find_runs, root), self, self._ask, lambda _m: self._ask([]))

    def _ask(self, found: list[dict]) -> None:
        self._buttons()
        dlg = AddRunsDialog(found or [], [r["folder"] for r in (self.ov or {}).get("rows", []) if r["state"] not in Q.FINISHED], self,
                            start=str(self.root() or Path.home()))
        if dlg.exec() == QDialog.DialogCode.Accepted and dlg.ticked():
            self.add(dlg.ticked(), **dlg.options())

    def add(self, folders: list[str], wait: bool = False, **options) -> None:
        def go(machine):
            new = Q.add(folders, machine, **options)
            return f"{len(new)} run{'' if len(new) == 1 else 's'} added: {', '.join(e.name for e in new[:4])}{' ...' if len(new) > 4 else ''}."

        self.act(go, wait=wait)

    def remove(self, wait: bool = False) -> None:
        keys = self.selected()
        if keys:
            self.act(lambda m: f"{len(Q.remove(keys, m))} taken off the list.", wait=wait)

    def move_selected(self, by: int, wait: bool = False) -> None:
        r = self.row(self.selected()[0]) if len(self.selected()) == 1 else None
        if r is not None:
            self.act(lambda m: str(Q.move(r["id"], r["n"] + by, m)) and "", wait=wait)

    def start(self, wait: bool = False) -> None:
        held = bool(self.ov and (self.ov["paused"] or self.ov["hold"]))
        self.act((lambda m: Q.resume(m)) if held else (lambda _m: Q.start()), wait=wait)

    def pause(self, now: bool, wait: bool = False) -> None:
        self.act(lambda m: Q.pause(m, now=now), wait=wait)

    def times(self) -> None:
        if self.ov is not None:
            dlg = TimesDialog(self.ov, self)
            if dlg.exec() == QDialog.DialogCode.Accepted:
                self.set_times(**dlg.values())

    def set_times(self, wait: bool = False, **values) -> None:
        self.act(lambda m: Q.plan(m, **values), wait=wait)

    def on_failure(self, what: str, wait: bool = False) -> None:
        self.act(lambda m: Q.set_on_failure(what, m), wait=wait)

    def retry(self, key: str, wait: bool = False) -> None:
        self.act(lambda m: f"{Q.retry(key, m).name} waits again.", wait=wait)

    def clear_finished(self, wait: bool = False) -> None:
        self.act(lambda m: f"{Q.clear_finished(m)} taken off the list.", wait=wait)

    # ------------------------------------------------------------------ one run
    def show_run(self, key: str) -> None:
        """Select the run in Simulate's Runs step (its plot, its analysis)."""
        r = self.row(key)
        sim_panel = getattr(self.win, "simulate_panel", None)
        if r is None or sim_panel is None or not hasattr(sim_panel, "show_run"):
            return
        sim_panel.show_run(r["folder"])

    def menu_for(self, key: str) -> QMenu:
        r = self.row(key) or {}
        menu = QMenu(self)
        menu.addAction("Show in Simulate", lambda: self.show_run(key)).setEnabled(r.get("state") != "missing")
        menu.addAction("Open folder", lambda: QDesktopServices.openUrl(QUrl.fromLocalFile(r.get("folder", ""))))
        menu.addSeparator()
        menu.addAction("Try again", lambda: self.retry(key)).setEnabled(r.get("state") == "failed")
        menu.addAction("Take the finished runs off the list", lambda: self.clear_finished())
        return menu

    def _menu(self, pos) -> None:
        it = self.table.itemAt(pos)
        if it is not None:
            self.menu_for(it.data(0, ID)).exec(self.table.viewport().mapToGlobal(pos))

    # ------------------------------------------------------------------ shown or not
    def on_visibility(self, visible: bool) -> None:
        if visible:
            if not self.timer.isActive():
                self.timer.start()
            if time.time() - self.loaded_at > 2:
                self.refresh()
        else:
            self.timer.stop()


def install(win) -> None:
    panel = RunQueuePanel(win)
    dock = QDockWidget("Run queue", win)
    dock.setObjectName("run_queue")
    dock.setWidget(ShortScroll(panel, least=DOCK_LEAST, grows=True))
    win.addDockWidget(Qt.DockWidgetArea.BottomDockWidgetArea, dock)
    dock.hide()                               # the Simulate workspace shows it, a tab beside Jobs
    toggle = dock.toggleViewAction()
    toggle.setText("Run queue")
    toggle.setToolTip("MD runs worked through one after another, also with this window closed")
    for action in win.menuBar().actions():
        if action.menu() is not None and action.text().replace("&", "") == "View":
            action.menu().addAction(toggle)
            break
    dock.visibilityChanged.connect(panel.on_visibility)
    if getattr(win, "computer_pause", None) is not None:
        win.computer_pause.changed.connect(lambda _st: panel.look_again())
    win.run_queue_dock = dock
    win.run_queue_panel = panel
