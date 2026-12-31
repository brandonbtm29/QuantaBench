"""The Jobs dock (UI-5): the job queue, each job's progress and log, and what the running job uses.

    #  Job                               Machine         Status      Progress        Time
    1  Screen: conformer distribution..  this computer   done        12 / 12         4 min
    2  Careful: frequencies, 3 mol...    this computer   running     1 / 3 (aspirin: refine)
    3  Standard: 40 molecules            macbook-pro     running     12 / 40 (PFOS: refine)
    4  Run all: 40 molecules             this computer   queued      40 molecules

Below the list: Cancel (a queued job never starts; the running job stops after its current step, as the Cancel
button does), Up / Down (queued jobs), Open output folder, Clear finished; the selected job's settings, run folder and
log; and a line of what the running job uses: its threads, GPU and memory settings, and this computer's live load,
temperatures and memory, mirrored from the machine monitor strip (MON-1) in the Pipeline dock.

A job on a worker (the job dialog's Run on, DIST-3) is listed with its machine; Cancel sends the cancel there, and
when it ends its molecules' rows in the Molecules list take the results (``apply_remote_rows``).

An MD job (SIM-1: a run folder run by its own supervisor process) shows its progress in ns with ns/day and the ETA;
Cancel pauses it at its next pause point (a checkpoint is written), and Resume queues the folder again to continue.
Simulate > Run MD folder... (``run_md_folder``) submits one, or follows a run that is already going. Before it submits a
run that has not started, it runs the folder's pre-flight checks (SIM-3, ``md.preflight``): an error stops it (the
dialog lists the errors and their fixes), a warning asks first (Run anyway / Cancel).

**Progress (JOBS-PROGRESS-1).** The Progress column draws a bar for every job whose fraction is known, with the
rate and an ETA that says "estimating..." until there is enough data (``job_progress``: an MD run's ns/day, a build's
molecules weighted by the CREST cost model, a worker job's molecules over the last minutes). An MD job lists its
stages under it (bulk, the slab's settle time and production), a build the molecules running now with their stage
(a CREST search with the time the cost model expects, where this computer has a fitted one). A compact bar in the
status bar sums up the running jobs; clicking it shows this dock.

**Runs started outside this window** (read-only): every few seconds a background scan of the output folder (and this
computer's benchmark records) finds the progress records (``progress.json``, ``progress.<kind>.json``) of MD runs,
batches, frame reruns, test-area runs and benchmarks, a command chain's ``run_status.txt``, and, while the dock is
shown, the jobs of every reachable worker (``GET /v1/jobs``). They are listed under the queue with their machine,
state (running; stalled: no update for a while; stopped: its process is gone; done; failed with the reason), progress
and ETA, and Open folder; nothing here pauses, cancels or resumes them.

The **Options** menu (``Settings.jobs``; also Tools > Settings > Jobs, JOBS-PROGRESS-2): a desktop notification when a
job ends or fails, or a run started outside turns stalled (on by default, where the system has a tray), the runs
started outside and how long an ended one stays listed, and a progress bar per machine in the Machines dock (off by
default). ``apply_settings`` shows a change the Settings dialog made.

``install(win)`` makes the queue (``win.job_queue``, with ``make_follower`` for jobs on workers), the dock (object
name "jobs", in the Calculate workspace next to Results; every job added to the queue brings it into view, in any
workspace: ``JobMonitor.show_dock``), Build > New job... (Ctrl+J), a New job... button next to
the Pipeline dock's Run buttons and the status bar's jobs bar.
"""

from __future__ import annotations

import html
import os
import time
from pathlib import Path

from PySide6.QtCore import QEvent, Qt, QTimer, QUrl
from PySide6.QtGui import QAction, QDesktopServices
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QDockWidget,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QMenu,
    QPlainTextEdit,
    QProgressBar,
    QPushButton,
    QSplitter,
    QStyle,
    QStyledItemDelegate,
    QStyleOptionProgressBar,
    QToolButton,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .. import job_progress as JP
from . import keymap
from .elided_label import ElidedLabel
from .fit import ShortScroll, WrapRow, narrow
from .job_queue import FINISHED, JobQueue

COLUMNS = ("#", "Job", "Machine", "Status", "Progress", "Time")
C_NAME, C_MACHINE, C_STATUS, C_PROGRESS, C_TIME = 1, 2, 3, 4, 5
OUTSIDE_COLUMNS = ("Run", "Machine", "Kind", "State", "Progress", "Updated")
O_NAME, O_MACHINE, O_KIND, O_STATE, O_PROGRESS, O_UPDATED = range(6)
HERE = "this computer"
NUMBER_ROLE = Qt.ItemDataRole.UserRole
FRACTION_ROLE = Qt.ItemDataRole.UserRole + 1      # 0-1: the Progress cell draws a bar; None: text only
KEY_ROLE = Qt.ItemDataRole.UserRole + 2           # an outside run's key (job_progress.Found.key)
STATUS_COLORS = {"running": "#2471a3", "cancelling": "#d35400", "done": "#1e8449", "failed": "#c0392b",
                 "cancelled": "gray", "queued": "", "paused": "#b7950b", "pausing": "#d35400",
                 "stalled": "#d35400", "stopped": "#c0392b", "interrupted": "#c0392b", "ended": "gray",
                 "unknown": "gray"}
SCAN_MS = 15000             # outside runs: a folder scan this often while the dock is shown (every 4th when hidden)
WORKERS_EVERY = 2           # ... and the workers' job lists every 2nd scan, only while the dock is shown
#: the Options menu's items, worded the same on Tools > Settings > Jobs (JOBS-PROGRESS-2)
NOTIFY_LABEL = "Notify me when a job ends or fails, or a run stalls"
OUTSIDE_LABEL = "Show runs started outside this window"
MACHINE_BARS_LABEL = "Progress bar per machine in the Machines dock"
#: outside states that end a run (a notification when a run that was running or stalled reaches one)
ENDED_STATES = ("done", "failed", "stopped", "ended", "cancelled", "interrupted")


def _duration(s: float) -> str:
    if s <= 0:
        return ""
    if s < 1:
        return "< 1 s"
    if s < 90:
        return f"{s:.0f} s"
    if s < 5400:
        return f"{s / 60:.0f} min"
    return f"{s / 3600:.1f} h"


def _least_list(tree: QTreeWidget, rows: int = 1) -> int:
    """The height of a list with its header and one row (``rows`` 0: the header alone), and with its scroll bar where its columns are wider
    than it is: that would cover the row."""
    row = tree.visualItemRect(tree.topLevelItem(0)).height() if tree.topLevelItemCount() else 0
    bar = tree.horizontalScrollBar()
    covered = rows and bar.maximum() > 0 and not bar.style().styleHint(QStyle.StyleHint.SH_ScrollBar_Transient, None, bar)
    return (tree.header().sizeHint().height() + rows * max(row, tree.fontMetrics().height() + 6) + 2 * tree.frameWidth()
            + (bar.sizeHint().height() if covered else 0))


def _rows_shown(tree: QTreeWidget) -> int:
    """How many rows ``tree`` has open."""
    n, it = 0, tree.topLevelItem(0)
    while it is not None:
        n, it = n + 1, tree.itemBelow(it)
    return n


class RunList(QTreeWidget):
    """A list with a Progress column (``progress``): 360 points wide for the bars and their text, two fifths of the list where that is
    less, or what the user drags it to. The whole text is in the tooltip."""

    def __init__(self, progress: int):
        super().__init__()
        self.progress = progress
        self._given = 0                 # the width it got here; another one is the user's
        self.header().setStretchLastSection(False)      # it keeps the last column at 100 points or more, which can cost the row a scroll bar

    def resizeEvent(self, event) -> None:  # noqa: N802 - Qt's name
        super().resizeEvent(event)
        head = self.header()
        if self.columnCount() > self.progress and self._given in (0, head.sectionSize(self.progress)):
            head.setSectionResizeMode(self.progress, QHeaderView.ResizeMode.Interactive)
            head.resizeSection(self.progress, max(160, min(360, int(0.4 * self.viewport().width()))))
            self._given = head.sectionSize(self.progress)


class Lists(QSplitter):
    """The jobs above the runs started outside this window. The lower box gets what its rows need, at most 45 % of the height, or more where
    that is less than its first row; the jobs have the rest, until the user drags the line between the two. Where that first row has no room,
    an empty list of jobs (``none``) gives up its column names, and then its line ``empty`` too."""

    def __init__(self, jobs: QWidget, outside: ShortScroll, tree: QTreeWidget, empty: QLabel):
        super().__init__(Qt.Orientation.Vertical)
        self.outside, self.tree, self.empty = outside, tree, empty
        self.dragged = False
        self.wanted = (0, 0)                # the lower box's height to its first row, and with all its rows
        self.none = True                    # no jobs
        self.rows = False                   # there are runs outside
        self.addWidget(jobs)
        self.addWidget(outside)
        self.splitterMoved.connect(self._drag)

    def _drag(self, *_args) -> None:
        self.dragged = True
        self.share()                        # all of the empty list is there again

    def want(self, first: int, full: int, rows: bool) -> None:
        self.wanted, self.rows = (first, max(first, full)), rows
        self.share()

    def share(self) -> None:
        total = sum(self.sizes())
        first, full = self.wanted
        names = line = True
        if self.none and self.rows and not self.dragged and not self.outside.isHidden():
            if not total:
                return
            text = self.empty.heightForWidth(max(200, self.width()))
            line = text + first <= total
            names = self.tree.minimumHeight() + self.widget(0).layout().spacing() + text + first <= total
        self.tree.setVisible(names)
        self.empty.setVisible(self.none and line)
        if self.dragged or self.outside.isHidden() or not total:
            return
        below = min(full, max(first, int(0.45 * total)))
        above = max(total - below, self.widget(0).minimumSizeHint().height())      # less than that would fold the jobs away
        self.setSizes([above, max(0, total - above)])

    def resizeEvent(self, event) -> None:  # noqa: N802 - Qt's name
        super().resizeEvent(event)
        self.share()


class JobMonitor(QWidget):
    """The dock's widget. ``win``: the main window (its ``job_queue``, ``cancel_build`` and machine monitor)."""

    def __init__(self, win, queue: JobQueue, parent=None):
        super().__init__(parent)
        self.win = win
        self.queue = queue
        self.items: dict[int, QTreeWidgetItem] = {}
        self.tree = RunList(C_PROGRESS)
        self.tree.setObjectName("jobs_tree")
        self.tree.setHeaderLabels(list(COLUMNS))
        self.tree.setRootIsDecorated(True)          # an MD job's stages, a build's running molecules under it
        self.tree.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.tree.setItemDelegateForColumn(C_PROGRESS, ProgressDelegate(self.tree))
        hdr = self.tree.header()
        hdr.setSectionResizeMode(C_NAME, QHeaderView.ResizeMode.Stretch)
        for c in (0, C_MACHINE, C_STATUS, C_TIME):
            hdr.setSectionResizeMode(c, QHeaderView.ResizeMode.ResizeToContents)
        self.tree.currentItemChanged.connect(lambda *_a: self._show_selected())
        self.empty = QLabel("No jobs yet. Run all, Run selected or Build > New job... (Ctrl+J) put one here.")
        self.empty.setStyleSheet("color: gray;")
        self.empty.setWordWrap(True)

        self.new_btn = QPushButton("New job...")
        self.new_btn.setToolTip("Submit molecules with a level of theory, a task and resources (Ctrl+J)")
        self.new_btn.clicked.connect(lambda _c=False: open_job_dialog(self.win))
        self.cancel_btn = QPushButton("Cancel")
        self.cancel_btn.setToolTip("A queued job: it never starts. The running job: stop it after the current step")
        self.cancel_btn.clicked.connect(lambda _c=False: self.cancel_selected())
        self.up_btn = QPushButton("Up")
        self.up_btn.clicked.connect(lambda _c=False: self.move_selected(-1))
        self.down_btn = QPushButton("Down")
        self.down_btn.clicked.connect(lambda _c=False: self.move_selected(1))
        self.resume_btn = QPushButton("Resume")
        self.resume_btn.setObjectName("md_resume_btn")
        self.resume_btn.setToolTip("An MD run that paused, stopped or failed: continue it from its newest checkpoint")
        self.resume_btn.clicked.connect(lambda _c=False: self.resume_selected())
        self.open_btn = QPushButton("Open output folder")
        self.open_btn.clicked.connect(lambda _c=False: self.open_selected())
        self.clear_btn = QPushButton("Clear finished")
        self.clear_btn.clicked.connect(lambda _c=False: self.queue.clear_finished())
        self.options_btn = self._options_button()
        buttons = WrapRow([self.new_btn, self.cancel_btn, self.resume_btn, self.up_btn, self.down_btn, self.open_btn],
                          [self.options_btn, self.clear_btn])

        self.detail = QLabel()
        self.detail.setWordWrap(True)
        self.detail.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.log = QPlainTextEdit()
        self.log.setObjectName("job_log")
        self.log.setReadOnly(True)
        self.log.setMaximumBlockCount(2000)
        self.log.setPlaceholderText("The selected job's log")
        right = QWidget()
        rl = QVBoxLayout(right)
        rl.setContentsMargins(0, 0, 0, 0)
        rl.addWidget(ShortScroll(narrow(self.detail), least=24))
        rl.addWidget(self.log, 1)
        jobs = QWidget()
        ll = QVBoxLayout(jobs)
        ll.setContentsMargins(0, 0, 0, 0)
        ll.setSpacing(4)                       # Lists counts it: macOS has no number of its own for it (spacing() is -1 there)
        ll.addWidget(self.tree, 1)
        ll.addWidget(self.empty)
        self.found: list = []                  # job_progress.Found of the last scan (workers' jobs merged in)
        self.lists = left = Lists(jobs, ShortScroll(self._outside_box(), least=24, grows=True), self.tree, self.empty)
        self.outside_tree.setMinimumHeight(_least_list(self.outside_tree))
        self.log.setMinimumHeight(48)              # less than Qt's own least
        self._jobs_room()
        self._outside_room()
        self.room_timer = QTimer(self)             # a list's scroll bar came or went: its row needs another height
        self.room_timer.setSingleShot(True)
        self.room_timer.setInterval(0)
        self.room_timer.timeout.connect(self._jobs_room)
        self.room_timer.timeout.connect(self._outside_room)
        for tree in (self.tree, self.outside_tree):
            tree.horizontalScrollBar().rangeChanged.connect(lambda *_a: self.room_timer.start())
        split = QSplitter(Qt.Orientation.Horizontal)
        split.addWidget(left)
        split.addWidget(right)
        split.setSizes([560, 440])

        self.usage = QLabel()
        self.usage.setObjectName("job_usage")
        self.usage.setWordWrap(True)
        self.usage.setTextFormat(Qt.TextFormat.RichText)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(4, 2, 4, 2)
        lay.addWidget(split, 1)
        lay.addWidget(buttons)
        lay.addWidget(ShortScroll(self.usage, least=16))

        queue.added.connect(self._on_added)
        queue.changed.connect(self._on_changed)
        queue.removed.connect(self._on_removed)
        self._shown_log = (0, 0)               # (job number, lines shown)
        self.timer = QTimer(self)               # elapsed times and the machine line, while visible
        self.timer.setInterval(2000)
        self.timer.timeout.connect(self.tick)
        # JOBS-PROGRESS-1: job states seen (a notification when one ends), the runs found outside, the status bar
        self._states: dict[int, str] = {}
        self._worker_found: list = []          # the workers' jobs of the last poll (kept between polls)
        self._worker_errors: dict[str, str] = {}
        self._outside_states: dict[str, str] = {}
        self._scanning = False
        self._scans = 0
        self._scanned_at = 0.0
        self.notifier = Notifier(win)
        self.notify_fn = self.notifier.notify  # (title, text, failed) -> bool; replaceable in tests
        self.status_bar: JobsStatus | None = None
        self.scan_timer = QTimer(self)
        self.scan_timer.setInterval(SCAN_MS)
        self.scan_timer.timeout.connect(self._scan_due)
        self._update_buttons()
        self._update_usage()
        self._apply_options()

    # ------------------------------------------------------------------ the list
    def _on_added(self, number: int) -> None:
        job = self.queue.job(number)
        if job is None:
            return
        it = QTreeWidgetItem([str(job.number), job.name, "", "", "", ""])
        it.setData(0, NUMBER_ROLE, job.number)
        self.items[number] = it
        self._states[number] = job.status
        self.tree.addTopLevelItem(it)
        self._fill(it, job)
        self._reorder()
        if self.tree.currentItem() is None or job.status == "running":
            self.tree.setCurrentItem(it)
        self._jobs_room()
        self.show_dock()

    def _jobs_room(self) -> None:
        """The jobs' list with room for one of them, or its header and the line that says there are none."""
        self.lists.none = not self.items
        self.tree.setMinimumHeight(_least_list(self.tree, 1 if self.items else 0))
        self.lists.share()

    def show_dock(self) -> None:
        """Bring the Jobs dock into view, in front of the docks that share its area, in any workspace: every job added
        to the queue calls it (Run, Run selected, Resume run folder, the job dialog, Run MD folder...). Brandon,
        2026-11-30: "if someone submits a job, have the jobs page stay open". It stays open after the job ends; only
        the user (or a workspace without it) closes it."""
        dock = getattr(self.win, "jobs_dock", None)
        if dock is None or getattr(self.win, "_closing", False):
            return
        dock.show()
        dock.raise_()

    def _on_changed(self, number: int) -> None:
        job = self.queue.job(number)
        it = self.items.get(number)
        if job is None or it is None:
            return
        before = self._states.get(number)
        self._states[number] = job.status
        if before in ("running", "cancelling") and job.status in FINISHED:
            self._job_ended(job)
        self._fill(it, job)
        self._reorder()
        if self.selected() is job:
            self._show_selected()
        self._update_buttons()
        self._update_usage()
        self.update_overall()

    def _on_removed(self, number: int) -> None:
        self._states.pop(number, None)
        it = self.items.pop(number, None)
        if it is not None:
            self.tree.takeTopLevelItem(self.tree.indexOfTopLevelItem(it))
        self._jobs_room()
        self._show_selected()
        self._update_buttons()

    def _reorder(self) -> None:
        """The tree in the queue's order (Up / Down reorder queued jobs)."""
        order = [j.number for j in self.queue.jobs]
        now = [self.tree.topLevelItem(i).data(0, NUMBER_ROLE) for i in range(self.tree.topLevelItemCount())]
        if now == order:
            return
        cur = self.selected()
        self.tree.blockSignals(True)
        for n in order:
            it = self.items.get(n)
            if it is not None:
                self.tree.takeTopLevelItem(self.tree.indexOfTopLevelItem(it))
                self.tree.addTopLevelItem(it)
        self.tree.blockSignals(False)
        if cur is not None and cur.number in self.items:
            self.tree.setCurrentItem(self.items[cur.number])

    def _fill(self, it: QTreeWidgetItem, job) -> None:
        it.setText(C_NAME, job.name)
        it.setToolTip(C_NAME, job.summary or job.name)
        machine = job.machine or HERE if job.is_remote else HERE
        it.setText(C_MACHINE, machine + (" (unreachable)" if job.unreachable else ""))
        it.setToolTip(C_MACHINE, f"{machine}: worker job {job.remote_id}" if job.remote_id else machine)
        live = job.active or (job.is_remote and job.status == "queued")
        shown = "pausing" if job.is_md and job.status == "cancelling" else job.status
        status = shown + (f": {job.current}" if live and job.current else "")
        it.setText(C_STATUS, shown)
        it.setToolTip(C_STATUS, status + (f"\n{job.error}" if job.error else ""))
        color = STATUS_COLORS.get(shown, "")
        it.setForeground(C_STATUS, self.palette().text() if not color else _brush(color))
        it.setText(C_PROGRESS, job_progress_text(job) + (f"  ({job.current})" if live and job.current else ""))
        it.setToolTip(C_PROGRESS, it.text(C_PROGRESS) + (f"\nETA: {job.eta()[1]}" if job.active and job.eta()[1]
                                                          else ""))
        it.setData(C_PROGRESS, FRACTION_ROLE, job.fraction() if job.status != "queued" else None)
        it.setText(C_TIME, _duration(job.elapsed()))
        _fill_stages(it, job_stages(job), C_NAME, C_STATUS, C_PROGRESS)
        if job.active and it.childCount() and not it.data(0, Qt.ItemDataRole.UserRole + 3):
            it.setData(0, Qt.ItemDataRole.UserRole + 3, True)       # expanded once; the user's choice after that
            it.setExpanded(True)

    def selected(self):
        it = self.tree.currentItem()
        while it is not None and it.parent() is not None:          # a stage row: its job
            it = it.parent()
        return self.queue.job(it.data(0, NUMBER_ROLE)) if it is not None else None

    def select(self, number: int) -> None:
        it = self.items.get(number)
        if it is not None:
            self.tree.setCurrentItem(it)

    def _show_selected(self) -> None:
        job = self.selected()
        if job is None:
            self.detail.setText("")
            self.log.clear()
            self._shown_log = (0, 0)
            self._update_buttons()
            return
        shown = "pausing" if job.is_md and job.status == "cancelling" else job.status
        lines = [f"<b>{html.escape(job.name)}</b> ({shown})"]
        if job.summary:
            lines.append(html.escape(job.summary))
        cfg = job.cfg
        if job.is_md:
            lines += md_detail_lines(job)
        elif job.is_remote:
            where = job.machine or job.run_on
            lines.append(html.escape(f"on {where}" + (f", worker job {job.remote_id}" if job.remote_id else "")
                                     + ": that machine's threads, GPU and priority"
                                     + (f"; {job.current}" if job.current else "")))
        elif cfg is not None:
            lines.append(html.escape(f"threads {cfg.threads or 'auto'}, priority {cfg.priority}, GPU {cfg.gpu}"
                                     + (f", {cfg.qm_memory_gb:g} GB per DFT job" if cfg.qm_memory_gb else "")
                                     + (f", time limit {cfg.molecule_timeout_s:g} s" if cfg.molecule_timeout_s
                                        else "")))
        if job.output_dir is not None:
            lines.append(f"Run folder: {html.escape(str(job.output_dir))}")
        if job.error:
            lines.append(f"<span style='color:#c0392b'>{html.escape(job.error)}</span>")
        self.detail.setText("<br>".join(lines))
        # the log: append what is new for the same job, else refill
        shown_job, shown = self._shown_log
        log = list(job.log)
        if shown_job != job.number or shown > len(log):
            self.log.setPlainText("\n".join(log))
        elif len(log) > shown:
            self.log.appendPlainText("\n".join(log[shown:]))
        self._shown_log = (job.number, len(log))
        self._update_buttons()

    def _update_buttons(self) -> None:
        job = self.selected()
        self.cancel_btn.setEnabled(job is not None and job.status in ("queued", "running")
                                   and (not job.is_remote or job.follower is not None))
        md_running = job is not None and job.is_md and job.status == "running"
        self.cancel_btn.setText("Pause" if md_running else "Cancel")
        self.cancel_btn.setToolTip("Pause the MD run at its next pause point (a checkpoint is written there)"
                                   if md_running else
                                   "A queued job: it never starts. The running job: stop it after the current step")
        self.resume_btn.setVisible(any(j.is_md for j in self.queue.jobs))
        self.resume_btn.setEnabled(job is not None and job.is_md and job.status in ("paused", "failed", "cancelled")
                                   and job.output_dir is not None)
        queued = self.queue.queued()
        self.up_btn.setEnabled(job is not None and job.status == "queued" and bool(queued) and queued[0] is not job)
        self.down_btn.setEnabled(job is not None and job.status == "queued" and bool(queued) and queued[-1] is not job)
        self.open_btn.setEnabled(job is not None and job.output_dir is not None)
        self.clear_btn.setEnabled(any(j.status in FINISHED for j in self.queue.jobs))

    # ------------------------------------------------------------------ actions
    def cancel_selected(self) -> bool:
        job = self.selected()
        if job is None:
            return False
        if job.status == "queued" or job.is_remote or job.is_md:
            return self.queue.cancel(job.number)
        if job.status == "running" and job is self.queue.running:
            self.win.cancel_build()
            return job.status == "cancelling"
        return False

    def resume_selected(self):
        job = self.selected()
        if job is None:
            return None
        after = False
        err = blowup_error(job.output_dir) if job.is_md else ""
        if err:                                  # a run that blew up: start it over; resuming needs a yes
            if not confirm_resume_after_blowup(self, err):
                return None
            after = True
        new = self.queue.resume_md(job.number, after_blowup=after)
        if new is not None:
            self.select(new.number)
        return new

    def move_selected(self, by: int) -> bool:
        job = self.selected()
        return job is not None and self.queue.move(job.number, by)

    def open_selected(self) -> bool:
        job = self.selected()
        if job is None or job.output_dir is None:
            return False
        return QDesktopServices.openUrl(QUrl.fromLocalFile(str(job.output_dir)))

    # ------------------------------------------------------------------ live
    def tick(self) -> None:
        now = time.time()
        for n, it in self.items.items():
            job = self.queue.job(n)
            if job is not None and job.active:
                if not job.is_md and not job.is_remote and job.output_dir is not None:
                    rec = JP.read(JP.path_for(job.output_dir, "batch"))
                    if rec is not None and rec.get("pid") == os.getpid():
                        job.record = rec            # this window's own build (an older record is not)
                self._fill(it, job)
                it.setText(C_TIME, _duration(job.elapsed(now)))
        self._update_usage()
        self.update_overall()

    def _update_usage(self) -> None:
        remote = [j.machine for j in self.queue.jobs if j.is_remote and j.status not in FINISHED]
        self.usage.setText(usage_html(self.win, self.queue.running, remote))

    def showEvent(self, event) -> None:
        super().showEvent(event)
        self.timer.start()
        self.tick()
        if self._outside_on() and time.time() - self._scanned_at > SCAN_MS / 1000.0:
            self.scan_outside(workers=True)

    def hideEvent(self, event) -> None:
        super().hideEvent(event)
        self.timer.stop()

    # ------------------------------------------------------------------ options (Settings.jobs)
    def _jobs_settings(self):
        s = getattr(self.win, "s", None)
        jobs = getattr(s, "jobs", None)
        if jobs is None:
            from ..settings import JobsSettings

            jobs = JobsSettings()
        return jobs

    def _options_button(self) -> QToolButton:
        btn = QToolButton()
        btn.setObjectName("jobs_options_btn")
        btn.setText("Options")
        btn.setToolTip("Notifications, runs started outside this window, a progress bar per machine (also in Tools > "
                       "Settings > Jobs)")
        btn.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        menu = QMenu(btn)
        self.a_notify = QAction(NOTIFY_LABEL, menu, checkable=True)
        self.a_outside = QAction(OUTSIDE_LABEL, menu, checkable=True)
        self.a_machine_bars = QAction(MACHINE_BARS_LABEL, menu, checkable=True)
        self.a_notify.toggled.connect(lambda on: self.set_option("notify", on))
        self.a_outside.toggled.connect(lambda on: self.set_option("outside_runs", on))
        self.a_machine_bars.toggled.connect(lambda on: self.set_option("machine_bars", on))
        for a in (self.a_notify, self.a_outside, self.a_machine_bars):
            menu.addAction(a)
        btn.setMenu(menu)
        return btn

    def _apply_options(self) -> None:
        """The Options menu and the views from ``Settings.jobs`` (without saving)."""
        js = self._jobs_settings()
        supported = self.notifier.supported()
        for a, on in ((self.a_notify, js.notify and supported), (self.a_outside, js.outside_runs),
                      (self.a_machine_bars, js.machine_bars)):
            a.blockSignals(True)
            a.setChecked(bool(on))
            a.blockSignals(False)
        self.a_notify.setEnabled(supported)
        self.a_notify.setToolTip("" if supported else "This system shows no notifications from the app (no system "
                                 "tray); the setting is kept for when it does")
        self.outside_box.setVisible(bool(js.outside_runs))
        self.update_machine_bars()

    def set_option(self, name: str, on: bool) -> None:
        """Set one ``Settings.jobs`` option (the Options menu) and save the settings."""
        s = getattr(self.win, "s", None)
        if s is not None:
            setattr(s.jobs, name, bool(on))
            try:
                from .. import settings as settings_mod

                settings_mod.save(s)
            except OSError:
                pass
        self.apply_settings(rescan=name == "outside_runs")

    def apply_settings(self, rescan: bool = True) -> None:
        """Show ``Settings.jobs`` as it is now (the Options menu's ticks, the runs started outside, the Machines dock's
        bars), without saving. ``rescan``: scan the runs started outside again when they are on (so a new listing time
        shows at once), clear them when they are off. Tools > Settings > Jobs calls it after OK."""
        self._apply_options()
        if not rescan:
            return
        if self._outside_on():
            self.scan_outside(workers=self.isVisible())
        else:
            self.found = []
            self._fill_outside()
            self.update_overall()

    def _outside_on(self) -> bool:
        return bool(self._jobs_settings().outside_runs)

    # ------------------------------------------------------------------ notifications
    def _job_ended(self, job) -> None:
        if job.status == "cancelled" and not job.started:
            return
        failed = job.status == "failed"
        text = f"{job.name}: {job.status}" + (f" ({job.error})" if job.error else "")
        if not job.is_md:
            text += f", {job.progress_text()}"
        self._notify(f"QuantaBench: job {job.number} {'failed' if failed else job.status}", text, failed)

    def _notify(self, title: str, text: str, failed: bool = False) -> bool:
        if not self._jobs_settings().notify:
            return False
        try:
            return bool(self.notify_fn(title, text, failed))
        except Exception:  # noqa: BLE001 - a notification is never worth an error
            return False

    def _notify_change(self, f, before: str | None) -> bool:
        """A notification for a run started outside whose state changed since the last scan (``before``): it turned
        stalled while running (JOBS-PROGRESS-2), or it ended (done, failed, stopped, ...) while running or stalled. A
        run first seen in some state (``before`` None: at the app's start) gives none. Returns whether one was shown."""
        if before is None or before == f.state:
            return False
        where = f" on {f.machine}" if f.machine else ""
        label = f"{JP.KIND_LABELS.get(f.kind, f.kind)}{where}"
        if f.state == "stalled" and before in JP.RUNNING:
            return self._notify(f"QuantaBench: {f.name} stalled",
                                f"{label}: {f.reason or 'no update for a while'}. It may still be running (a computer "
                                "asleep or offline, a busy disk) or it may have hung; nothing was stopped.")
        if f.state in ENDED_STATES and (before in JP.RUNNING or before == "stalled"):
            return self._notify(f"QuantaBench: {f.name} {f.state}",
                                f"{label}: {f.text}" + (f" ({f.reason})" if f.reason else ""),
                                f.state in ("failed", "stopped"))
        return False

    # ------------------------------------------------------------------ runs started outside this window
    def _outside_box(self) -> QWidget:
        box = QWidget()
        box.setObjectName("outside_runs")
        lay = QVBoxLayout(box)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(2)
        head = QHBoxLayout()
        self.outside_title = title = ElidedLabel()  # it says how many are running, also where the list has no room (_outside_room)
        title.setStyleSheet("font-weight: bold;")
        title.setToolTip("Command chains, MD runs, reruns, test-area runs and benchmarks started from a terminal or "
                         "a script, and the jobs of the other machines' workers: found in the output folder and "
                         "through the workers. Shown, never paused or cancelled from here.")
        head.addWidget(title, 1)
        self.outside_open_btn = QPushButton("Open folder")
        self.outside_open_btn.setObjectName("outside_open_btn")
        self.outside_open_btn.clicked.connect(lambda _c=False: self.open_outside())
        self.outside_refresh_btn = QPushButton("Refresh")
        self.outside_refresh_btn.setObjectName("outside_refresh_btn")
        self.outside_refresh_btn.setToolTip("Scan the output folder and ask the workers now")
        self.outside_refresh_btn.clicked.connect(lambda _c=False: self.scan_outside(workers=True))
        head.addWidget(self.outside_open_btn)
        head.addWidget(self.outside_refresh_btn)
        lay.addLayout(head)
        self.outside_tree = RunList(O_PROGRESS)
        self.outside_tree.setObjectName("outside_tree")
        self.outside_tree.setHeaderLabels(list(OUTSIDE_COLUMNS))
        self.outside_tree.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.outside_tree.setItemDelegateForColumn(O_PROGRESS, ProgressDelegate(self.outside_tree))
        hdr = self.outside_tree.header()
        hdr.setSectionResizeMode(O_NAME, QHeaderView.ResizeMode.Stretch)
        for c in (O_MACHINE, O_KIND, O_STATE, O_UPDATED):
            hdr.setSectionResizeMode(c, QHeaderView.ResizeMode.ResizeToContents)
        self.outside_tree.currentItemChanged.connect(lambda *_a: self._outside_selected())
        lay.addWidget(self.outside_tree, 1)
        self.outside_note = QLabel("Not scanned yet")
        self.outside_note.setObjectName("outside_note")
        self.outside_note.setWordWrap(True)
        self.outside_note.setStyleSheet("color: gray;")
        self.outside_note.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        lay.addWidget(self.outside_note)
        lay.addStretch(0)                          # below the note while the list is hidden (_outside_room)
        self.outside_box = box
        return box

    def _outside_room(self) -> None:
        """No runs outside: only the line that says so, and the jobs get the room. Else the list, its first row before the rest."""
        tree, lay = self.outside_tree, self.outside_box.layout()
        live = sum(1 for f in self.found if f.live)
        now = f"{live} running" if live else "nothing running"
        self.outside_title.set_text(f"Runs started outside this window (read-only): {now}", f"Runs started outside: {now}", f"Outside: {now}")
        n = _rows_shown(tree)
        tree.setVisible(n > 0)
        lay.setStretch(lay.count() - 1, 0 if n else 1)
        top = lay.itemAt(0).sizeHint().height() + lay.spacing()
        note = self.outside_note.heightForWidth(max(300, self.outside_box.width()))
        if n:
            tree.setMinimumHeight(_least_list(tree))
            first = top + _least_list(tree)
            self.lists.want(first, first + (n - 1) * tree.visualItemRect(tree.topLevelItem(0)).height() + lay.spacing() + note, True)
        else:
            self.lists.want(top + note, top + note, False)

    def _roots(self) -> list[Path]:
        s = getattr(self.win, "s", None)
        try:
            out = s.output_path() if s is not None else None
        except Exception:  # noqa: BLE001
            out = None
        return [out] if out is not None else []

    def _own_folders(self) -> list[str]:
        return [str(j.output_dir) for j in self.queue.jobs if j.output_dir is not None]

    def _scan_due(self) -> None:
        """The scan timer: folders every tick while the dock is shown (every 4th while hidden), the workers every
        ``WORKERS_EVERY``th tick while it is shown."""
        if not self._outside_on() or getattr(self.win, "_closing", False):
            return
        self._scans += 1
        visible = self.isVisible()
        if visible or self._scans % 4 == 0:
            self.scan_outside(workers=visible and self._scans % WORKERS_EVERY == 0)

    def scan_outside(self, workers: bool = False, wait: bool = False):
        """Scan for runs started outside this window, off the GUI thread (``job_progress.scan``; with ``workers``,
        also the workers' jobs: network). ``wait``: run here instead (tests). Returns the thread, or None."""
        if self._scanning or not self._outside_on() or getattr(self.win, "_closing", False):
            return None
        roots = self._roots()
        skip = self._own_folders()
        recent = max(0.0, float(self._jobs_settings().outside_hours or 0.0)) * 3600.0
        token = getattr(getattr(getattr(self.win, "s", None), "dist", None), "worker_token", None)
        own_remote = {j.remote_id for j in self.queue.jobs if j.remote_id}

        def run():
            found = JP.scan(roots, skip=skip, recent_s=recent)
            polled, errors = None, {}
            if workers:
                try:
                    polled, errors = JP.poll_workers(token=token, recent_s=recent)
                    polled = [w for w in polled if w.remote_id not in own_remote]
                except Exception as exc:  # noqa: BLE001 - shown in the note
                    errors = {"workers": str(exc).splitlines()[0] if str(exc) else type(exc).__name__}
            return found, polled, errors

        if wait:
            self._on_scanned(run())
            return None
        from . import workers as workers_mod

        self._scanning = True
        if self.outside_refresh_btn.hasFocus():     # else the next field gets it, and the box scrolls to that one
            self.outside_note.setFocus()
        self.outside_refresh_btn.setEnabled(False)

        def failed(msg: str) -> None:
            self._scanning = False
            self.outside_refresh_btn.setEnabled(True)
            self.outside_note.setText(f"Scan failed: {msg.splitlines()[0] if msg else '?'}")

        return workers_mod.start(workers_mod.FunctionWorker(run), self.win, self._on_scanned, failed)

    def _on_scanned(self, result) -> None:
        self._scanning = False
        self.outside_refresh_btn.setEnabled(True)
        if not self._outside_on():
            return
        found, polled, errors = result
        if polled is not None:
            self._worker_found, self._worker_errors = list(polled), dict(errors)
        self._scanned_at = time.time()
        skip = {os.path.normcase(os.path.abspath(p)) for p in self._own_folders()}
        merged = JP.merge_found(found, self._worker_found)
        self.found = [f for f in merged
                      if not (f.folder and os.path.normcase(os.path.abspath(f.folder)) in skip)]
        for f in self.found:
            self._notify_change(f, self._outside_states.get(f.key))
            self._outside_states[f.key] = f.state
        self._fill_outside()
        self.update_overall()
        self.update_machine_bars()

    def _fill_outside(self) -> None:
        tree = self.outside_tree
        current = tree.currentItem()
        cur_key = current.data(0, KEY_ROLE) if current is not None else None
        tree.blockSignals(True)
        tree.clear()
        now = time.time()
        here = _here_name()
        select = None
        for f in self.found:
            machine = f.machine or ""
            if machine and machine == here:
                machine = HERE
            it = QTreeWidgetItem(["", "", "", "", "", ""])
            name = f.name or Path(f.folder).name or f.key
            if f.pid == os.getpid() and f.machine == here:
                name += " (in this window)"
            it.setText(O_NAME, name)
            it.setText(O_MACHINE, machine)
            it.setText(O_KIND, JP.KIND_LABELS.get(f.kind, f.kind))
            it.setText(O_STATE, f.state)
            color = STATUS_COLORS.get(f.state, "")
            if color:
                it.setForeground(O_STATE, _brush(color))
            text = f.text + (f"  ({f.stage})" if f.stage and f.live else "")
            it.setText(O_PROGRESS, text)
            it.setData(O_PROGRESS, FRACTION_ROLE, f.fraction if f.state != "queued" else None)
            it.setText(O_UPDATED, _ago(now - f.updated) if f.updated else "")
            it.setData(0, KEY_ROLE, f.key)
            tips = [f"{name} ({JP.KIND_LABELS.get(f.kind, f.kind)})", f"state: {f.state}"
                    + (f": {f.reason}" if f.reason else "")]
            if f.folder:
                tips.append(f"folder: {f.folder}")
            if f.stage:
                tips.append(f"now: {f.stage}")
            note = (f.record or {}).get("eta_note")
            if f.eta_text or note:
                tips.append(f"ETA: {f.eta_text or ''}" + (f" ({note})" if note else ""))
            if f.source == "worker":
                tips.append(f"worker job {f.remote_id} (GET /v1/jobs)")
            tip = "\n".join(tips)
            for c in range(len(OUTSIDE_COLUMNS)):
                it.setToolTip(c, tip)
            _fill_stages(it, _found_stages(f), O_NAME, O_STATE, O_PROGRESS)
            tree.addTopLevelItem(it)
            if f.live and it.childCount():
                it.setExpanded(True)
            if f.key == cur_key:
                select = it
        tree.blockSignals(False)
        if select is not None:
            tree.setCurrentItem(select)
        live = sum(1 for f in self.found if f.live)
        bits = [f"Scanned {time.strftime('%H:%M:%S', time.localtime(self._scanned_at))}" if self._scanned_at
                else "Not scanned yet",
                f"{live} running" if live else "nothing running",
                f"{len(self.found) - live} ended recently" if len(self.found) > live else ""]
        if self._worker_errors:
            bits.append("no answer from " + ", ".join(sorted(self._worker_errors)))
        self.outside_note.setText(" · ".join(b for b in bits if b))
        self._outside_selected()
        self._outside_room()

    def selected_outside(self):
        it = self.outside_tree.currentItem()
        while it is not None and it.parent() is not None:
            it = it.parent()
        key = it.data(0, KEY_ROLE) if it is not None else None
        return next((f for f in self.found if f.key == key), None)

    def _outside_folder(self, f) -> Path | None:
        if f is None or not f.folder:
            return None
        p = Path(f.folder)
        if not p.is_absolute():                 # a worker's run folder, by name: synced into the output folder?
            for root in self._roots():
                if (root / p).is_dir():
                    return root / p
            return None
        return p if p.is_dir() else None

    def _outside_selected(self) -> None:
        self.outside_open_btn.setEnabled(self._outside_folder(self.selected_outside()) is not None)

    def open_outside(self) -> bool:
        folder = self._outside_folder(self.selected_outside())
        if folder is None:
            return False
        return QDesktopServices.openUrl(QUrl.fromLocalFile(str(folder)))

    # ------------------------------------------------------------------ the status bar and the Machines dock
    def overall(self) -> list[tuple[str, float | None, str]]:
        """(name, fraction, text) of every running job: this window's, and the runs found outside."""
        out = []
        for j in self.queue.jobs:
            if j.active:
                out.append((f"{j.number} {j.name}", j.fraction(), job_progress_text(j)))
        if self._outside_on():
            for f in self.found:
                if f.state in JP.RUNNING:
                    where = f" on {f.machine}" if f.machine and f.machine != _here_name() else ""
                    out.append((f"{f.name}{where}", f.fraction, f.text))
        return out

    def update_overall(self) -> None:
        if self.status_bar is not None:
            self.status_bar.show_jobs(self.overall())

    def machine_progress(self) -> dict[str, tuple[float | None, str]]:
        """Machine key (``dist.plan.norm_name``) -> (mean fraction of its running jobs, text)."""
        from ..dist import plan

        here = plan.norm_name(_here_name())
        per: dict[str, list[tuple[float | None, str]]] = {}
        for j in self.queue.jobs:
            if j.active:
                key = plan.norm_name(j.machine) if j.is_remote and j.machine not in ("", "auto") else here
                per.setdefault(key, []).append((j.fraction(), j.name))
        for f in self.found:
            if f.state in JP.RUNNING and f.machine:
                per.setdefault(plan.norm_name(f.machine), []).append((f.fraction, f.name))
        out = {}
        for key, rows in per.items():
            known = [x for x, _ in rows if x is not None]
            frac = sum(known) / len(known) if known else None
            text = (f"{len(rows)} jobs" if len(rows) > 1 else rows[0][1]) + (f": {100 * frac:.0f} %"
                                                                               if frac is not None else ": running")
            out[key] = (frac, text)
        return out

    def update_machine_bars(self) -> None:
        panel = getattr(self.win, "machines_panel", None)
        if panel is None or not hasattr(panel, "set_progress"):
            return
        on = bool(self._jobs_settings().machine_bars)
        panel.set_progress(self.machine_progress() if on else {}, on)


def md_detail_lines(job) -> list[str]:
    """The selected MD job's details (HTML lines): its folder's state, where it is, speed, ETA, alerts, segments."""
    st = job.md or {}
    prog = st.get("progress") or {}
    out = []
    state = st.get("state")
    if state:
        out.append(html.escape(f"run: {state}" + (" (no supervisor: Resume continues it)" if st.get("stale") else "")))
    if prog.get("step") is not None:
        out.append(html.escape(f"part {prog.get('part')} ({prog.get('stage')}), step {prog['step']:,} of "
                               f"{prog.get('part_end') or 0:,}; {prog.get('variant')} x {prog.get('threads')} threads "
                               f"on {prog.get('machine')}"))
    if prog.get("ns_per_day") or prog.get("eta_text"):
        out.append(html.escape(f"{(prog.get('ns_per_day') or 0):.3g} ns/day over the last minutes"
                               + (f", ETA {prog['eta_text']}" if prog.get("eta_text") else "")))
    for a in prog.get("alerts") or []:
        out.append(f"<span style='color:#d35400'>{html.escape(a)}</span>")
    pf = st.get("preflight") or {}
    if pf.get("summary"):                      # SIM-3: the folder's stored pre-flight findings
        out.append(html.escape(f"pre-flight checks: {pf['summary']}"))
    segs = st.get("segments") or []
    if segs:
        out.append(html.escape("segments: " + "; ".join(
            f"{s.get('n')} {s.get('part')} {s.get('status')}"
            + (f" {s.get('ns_per_day'):.3g} ns/day" if s.get("ns_per_day") else "") for s in segs[-4:])))
    return out


def run_md_folder(win, folder=None):
    """Simulate > Run MD folder...: run (or resume, or follow) a folder written by md liquid-slab, md smd or the
    Surface builder as an MD job. Returns the job, or None."""
    from PySide6.QtWidgets import QFileDialog, QMessageBox

    from ..md import sim
    from .job_queue import md_job

    if folder is None:
        start = str(getattr(getattr(win, "s", None), "output_dir", "") or "")
        folder = QFileDialog.getExistingDirectory(win, "Run an MD folder", start)
        if not folder:
            return None
    if not sim.is_run_folder(folder):
        QMessageBox.information(win, "Run an MD folder", f"{folder} is not an MD run folder: md liquid-slab, md smd "
                                "or the Surface builder writes one (run.json, or a liquid_setup.json or smd_setup.json "
                                "with its inputs).")
        return None
    queue = win.job_queue
    if any(j.is_md and j.output_dir is not None and str(j.output_dir) == str(folder) and j.status not in FINISHED
           for j in queue.jobs):
        return None
    if choose_md_engine(win, folder) is None:
        return None
    findings = preflight_findings(folder)
    if findings and not confirm_preflight(win, folder, findings):
        return None
    job = queue.submit(md_job(folder))
    dock = getattr(win, "jobs_dock", None)
    if dock is not None:
        dock.show()
        dock.raise_()
    if getattr(win, "job_monitor", None) is not None:
        win.job_monitor.select(job.number)
    return job


def blowup_error(folder) -> str:
    """The error of the MD run in ``folder`` when its last failed segment blew up (``md.supervisor.blowup_error``),
    else ""."""
    if folder is None:
        return ""
    from ..md import supervisor as SV

    try:
        return SV.blowup_error(SV.read_status(folder))
    except Exception:  # noqa: BLE001 - an unreadable folder: Resume behaves as before
        return ""


def confirm_resume_after_blowup(parent, error: str) -> bool:
    """Resume on a run that blew up (Brandon, 2026-12-02): say to start it over, with Cancel the default and
    Resume anyway (``md resume --after-blowup``) the override. True: resume anyway."""
    from PySide6.QtWidgets import QMessageBox

    from ..md import guard as G

    box = QMessageBox(parent)
    box.setObjectName("blowup_box")
    box.setIcon(QMessageBox.Icon.Warning)
    box.setWindowTitle("Resume a run that blew up?")
    box.setText(G.START_OVER[0].upper() + G.START_OVER[1:] + ".")
    box.setInformativeText(html.escape(error))
    anyway = box.addButton("Resume anyway", QMessageBox.ButtonRole.AcceptRole)
    anyway.setObjectName("blowup_resume_anyway")
    cancel = box.addButton(QMessageBox.StandardButton.Cancel)
    box.setDefaultButton(cancel)
    box.exec()
    return box.clickedButton() is anyway


def preflight_findings(folder) -> list | None:
    """The pre-flight findings (SIM-3, ``md.preflight.check_folder``) of a run folder whose run has not started; None
    for a run that has segments (it is resumed or followed) or when the checks could not run (the supervisor runs them
    again before its first segment)."""
    from ..md import preflight as PF
    from ..md import supervisor as SV

    try:
        run = SV.load_run(folder, save=False)
        if run.segments:
            return None
        return PF.check_folder(folder, run=run, after=False)
    except Exception:  # noqa: BLE001 - the supervisor checks again; never stop the dialog on a failed check
        return None


def preflight_box(parent, folder, findings):
    """The dialog of a folder's pre-flight findings (not shown: ``confirm_preflight`` runs it). With an error it has
    only Close (the run cannot start here; ``md run --ignore-preflight`` can); with warnings, Run anyway and Cancel
    (the default). Every check, passed or not, is under Show Details."""
    from PySide6.QtWidgets import QMessageBox

    from ..md import preflight as PF

    folder = Path(folder)
    errs, warns = PF.errors(findings), PF.warnings(findings)
    box = QMessageBox(parent)
    box.setObjectName("preflight_box")
    box.setWindowTitle("Pre-flight checks")
    box.setIcon(QMessageBox.Icon.Critical if errs else QMessageBox.Icon.Warning)
    box.setTextFormat(Qt.TextFormat.RichText)
    head = (f"<b>{html.escape(folder.name)}</b> cannot run: {len(errs)} pre-flight error"
            f"{'' if len(errs) == 1 else 's'}" if errs else
            f"<b>{html.escape(folder.name)}</b>: {len(warns)} pre-flight warning{'' if len(warns) == 1 else 's'}")
    items = []
    for f in [*errs, *warns]:
        tag = "Error" if f.severity == "error" else "Warning"
        fix = f"<br><i>Fix:</i> {html.escape(f.fix)}" if f.fix else ""
        items.append(f"<li><b>{tag}, {html.escape(f.title)}:</b> {html.escape(f.message)}{fix}</li>")
    tail = ("Fix the setup and write the folder again (<code>quantabench-cli md check</code> lists every check; "
            "<code>md run --ignore-preflight</code> runs it anyway from a terminal)." if errs else
            "The run can go ahead; these are worth a look first.")
    box.setText(f"{head}<ul>{''.join(items)}</ul>{tail}")
    box.setDetailedText("\n".join(PF.format_findings(findings, passed=True)))
    if errs:
        box.setStandardButtons(QMessageBox.StandardButton.Close)
        box.setDefaultButton(QMessageBox.StandardButton.Close)
    else:
        run = box.addButton("Run anyway", QMessageBox.ButtonRole.AcceptRole)
        run.setObjectName("preflight_run_anyway")
        cancel = box.addButton(QMessageBox.StandardButton.Cancel)
        box.setDefaultButton(cancel)
    return box


def confirm_preflight(win, folder, findings) -> bool:
    """Whether a run with these pre-flight findings goes ahead: yes without errors or warnings; no with an error;
    with warnings, as the user answers ``preflight_box``."""
    from ..md import preflight as PF

    if not PF.errors(findings) and not PF.warnings(findings):
        return True
    box = preflight_box(win, folder, findings)
    box.exec()
    if PF.errors(findings):
        return False
    clicked = box.clickedButton()
    return clicked is not None and clicked.objectName() == "preflight_run_anyway"


def choose_md_engine(win, folder) -> str | None:
    """The MD engine of a liquid-slab folder that has not started (OPENMM-1): asked with the note on what each
    engine gives, the folder's own engine first; the folder is switched if another is chosen. Other folders (a run
    that has started, a steered pull) keep theirs. None: cancelled."""
    from PySide6.QtWidgets import QInputDialog, QMessageBox

    from ..md import liquid as L
    from ..md import sim

    folder = Path(folder)
    if not (folder / "liquid_setup.json").is_file():
        return "lammps"
    try:
        run = sim.Run.load(folder)
    except sim.RunError:
        return "lammps"
    if run.segments:
        return run.engine
    labels = {"lammps": "LAMMPS (the reference engine)",
              "openmm": "OpenMM (much faster on GPUs, reduced arithmetic precision)"}
    order = [run.engine, *(e for e in L.ENGINES if e != run.engine)]
    import textwrap

    item, ok = QInputDialog.getItem(win, "MD engine", f"Run {folder.name} with:\n\n" + textwrap.fill(L.ENGINE_NOTE, 80),
                                    [labels[e] for e in order], 0, False)
    if not ok:
        return None
    engine = next(e for e, text in labels.items() if text == item)
    if engine != run.engine:
        try:
            L.set_engine(folder, engine)
        except (sim.RunError, ValueError) as exc:
            QMessageBox.warning(win, "MD engine", str(exc))
            return None
    return engine


def _brush(color: str):
    from PySide6.QtGui import QBrush, QColor

    return QBrush(QColor(color))


def usage_html(win, job, remote: list[str] | None = None) -> str:
    """What the running job uses (its resource settings) and this computer's live load (the machine monitor's
    latest sample, never a new reading: nothing here blocks). ``remote``: the machines of jobs on workers."""
    from .. import priority

    parts = []
    if job is not None and job.cfg is not None:
        cfg = job.cfg
        try:
            threads = priority.budget_of(cfg)
        except Exception:  # noqa: BLE001
            threads = cfg.threads
        parts.append(f"<b>Job {job.number}</b>: {threads} thread{'s' if threads != 1 else ''}"
                     f"{' (auto)' if not cfg.threads else ''}, GPU {html.escape(cfg.gpu)}, priority "
                     f"{html.escape(cfg.priority)}")
    md = getattr(getattr(win, "job_queue", None), "md_running", None)
    if md is not None:
        prog = (md.md or {}).get("progress") or {}
        what = (f"{html.escape(str(prog.get('variant') or 'LAMMPS'))} x {prog.get('threads')} threads"
                if prog.get("threads") else "LAMMPS in its own process")
        parts.append(f"<b>MD job {md.number}</b>: {what}, beside the builds")
    elif job is None or job.cfg is None:
        parts.append("<b>No job running here</b>" if remote else "<b>No job running</b>")
    if remote:
        counts: dict[str, int] = {}
        for m in remote:
            counts[m] = counts.get(m, 0) + 1
        parts.append(", ".join(f"{n} on {html.escape(m)}" for m, n in counts.items()))
    strip = getattr(win, "machine_monitor", None)
    sample = None
    if strip is not None:
        try:
            sample = strip.monitor.latest(wake=False)
        except Exception:  # noqa: BLE001 - a mirror, never worth an error
            sample = None
    if sample is not None:
        from .machine_monitor import cpu_html, gpu_html, ram_html

        parts += [cpu_html(sample), gpu_html(sample), ram_html(sample)]
    elif strip is not None:
        parts.append("<span style='color:gray'>machine metrics: the machine monitor in the Pipeline dock samples "
                     "them while it is shown</span>")
    return "&nbsp;&nbsp;·&nbsp;&nbsp;".join(parts)


# ============================================================================================ installing
def open_job_dialog(win, ids: list[str] | None = None, show: bool = True):
    from PySide6.QtWidgets import QMessageBox

    from .job_dialog import JobDialog

    if not win.model.ids():
        QMessageBox.information(win, "New job", "Add a molecule first (SMILES, name, or a file).")
        return None
    dlg = JobDialog(win, ids=ids)
    dlg.submitted.connect(lambda job, w=win: _on_submitted(w, job))
    win.job_dialog = dlg
    if show:
        dlg.open()
    return dlg


def _on_submitted(win, job) -> None:
    dock = getattr(win, "jobs_dock", None)
    if dock is not None and job is not None:
        dock.show()
        dock.raise_()
        win.job_monitor.select(job.number)


def make_follower(win, job, on_update, on_local, local_busy):
    """A started ``dist.remote_job.RemoteJob`` for a job on a worker (``JobQueue.make_follower``): the worker token
    from the settings, this computer's output folder (where a worker's synced run folder arrives), the job's own
    folder (a project's) for a downloaded archive."""
    from .. import settings as settings_mod
    from ..dist import profile, remote_job

    s = settings_mod.load()
    out = s.output_path()
    return remote_job.RemoteJob(
        job.run_on, job.todo, job.cfg, remote_job.label_for(job.name, job.number),
        token=s.dist.worker_token, out_dir=out,
        download_dir=getattr(job.cfg, "output_dir", "") or out, on_update=on_update, on_local=on_local,
        local_busy=local_busy, client_name=profile.machine_name()).start()


def apply_remote_rows(win, number: int, rows) -> int:
    """A worker job's results in the Molecules list: each of its molecules' rows takes the status, method,
    conformers, energy, folder and run folder of the run folder that came back (``JobQueue.remote_rows``)."""
    job = win.job_queue.job(number)
    ids = set(job.ids) if job is not None else set()
    n = 0
    for r in rows:
        if r.id not in ids or win.model.row(r.id) is None:
            continue
        fields = dict(status=r.status, stage="", method=r.method, n_conformers=r.n_conformers,
                      energy_ev=r.energy_ev, error=r.error, folder=r.folder, run_dir=r.run_dir)
        if r.formula:
            fields["formula"] = r.formula
        win.model.update(r.id, **fields)
        win.results.discard(r.id)            # an older result of it must not come back from the cache
        n += 1
    if win.mol_list.current_id() in ids:
        win._on_molecule_selected()
    counts = getattr(win, "_update_counts", None)
    if callable(counts):
        counts()
    return n


def _mark_remote(win, number: int, text: str) -> None:
    job = win.job_queue.job(number)
    if job is None:
        return
    ids = [i for i in job.ids if win.model.row(i) is not None]
    if ids:
        win.model.update_many(ids, stage=text)


def install(win) -> None:
    queue = JobQueue(win._start_job, win._can_start_job, win,
                     make_follower=lambda job, on_update, on_local, busy: make_follower(win, job, on_update,
                                                                                         on_local, busy))
    queue.remote_rows.connect(lambda n, rows: apply_remote_rows(win, n, rows))
    queue.remote_marked.connect(lambda n, text: _mark_remote(win, n, text))
    win.job_queue = queue
    monitor = JobMonitor(win, queue)
    win.job_monitor = monitor
    dock = QDockWidget("Jobs", win)
    dock.setObjectName("jobs")
    dock.setWidget(monitor)
    win.addDockWidget(Qt.DockWidgetArea.BottomDockWidgetArea, dock)
    dock.hide()                               # the workspaces show it (Calculate: next to Results)
    win.jobs_dock = dock
    # JOBS-PROGRESS-1: the status bar's jobs bar, and the scans for runs started outside this window
    status = JobsStatus(win)
    win.statusBar().addPermanentWidget(status)
    win.jobs_status = status
    monitor.status_bar = status
    monitor.scan_timer.start()
    QTimer.singleShot(5000, monitor, lambda: monitor.scan_outside(workers=False))   # a first look after the start
    a = QAction("New job...", win)
    job_tip = "Submit molecules as a job: a level of theory, a task and resources"
    keymap.bind(win, a, "build.new_job", job_tip)
    a.triggered.connect(lambda _c=False: open_job_dialog(win))
    win.a_new_job = a
    build = None
    for act in win.menuBar().actions():
        if act.text().replace("&", "") == "Build" and act.menu() is not None:
            build = act.menu()
            break
    if build is not None:
        first = build.actions()[0] if build.actions() else None
        build.insertAction(first, a)
    view = next((act.menu() for act in win.menuBar().actions() if act.text().replace("&", "") == "View"
                 and act.menu() is not None), None)
    if view is not None:
        view.addAction(dock.toggleViewAction())
    row = getattr(win, "run_row", None)      # the Pipeline dock's Run buttons (a fit.WrapRow)
    if row is not None:
        btn = QPushButton("New job...")
        btn.setObjectName("new_job_btn")
        if isinstance(getattr(win, "keymap", None), keymap.Keymap):
            win.keymap.follow_tooltip(btn, "build.new_job", job_tip)
        else:
            btn.setToolTip(a.toolTip())
        btn.clicked.connect(lambda _c=False: open_job_dialog(win))
        row.insert(btn)
        win.new_job_btn = btn


# ============================================================================================ progress drawing
class ProgressDelegate(QStyledItemDelegate):
    """Draws a progress bar with the cell's text in a cell whose ``FRACTION_ROLE`` is a number (0-1); other cells
    as usual (a queued job, a job whose total is not known)."""

    def paint(self, painter, option, index) -> None:
        frac = index.data(FRACTION_ROLE)
        if frac is None:
            super().paint(painter, option, index)
            return
        widget = option.widget
        style = widget.style() if widget is not None else QApplication.style()
        if option.state & QStyle.StateFlag.State_Selected:
            painter.fillRect(option.rect, option.palette.highlight())
        bar = QStyleOptionProgressBar()
        bar.rect = option.rect.adjusted(2, 2, -2, -2)
        bar.minimum, bar.maximum = 0, 1000
        bar.progress = int(round(max(0.0, min(1.0, float(frac))) * 1000))
        text = str(index.data(Qt.ItemDataRole.DisplayRole) or "")      # one line, elided: the tooltip has it all
        bar.text = option.fontMetrics.elidedText(text, Qt.TextElideMode.ElideRight, max(10, bar.rect.width() - 10))
        bar.textVisible = True
        bar.textAlignment = Qt.AlignmentFlag.AlignCenter
        bar.state = QStyle.StateFlag.State_Enabled | QStyle.StateFlag.State_Horizontal
        bar.palette = option.palette
        bar.fontMetrics = option.fontMetrics
        style.drawControl(QStyle.ControlElement.CE_ProgressBar, bar, painter, widget)

    def sizeHint(self, option, index):
        size = super().sizeHint(option, index)
        if index.data(FRACTION_ROLE) is not None:
            size.setWidth(size.width() + 24)
            size.setHeight(max(size.height(), option.fontMetrics.height() + 8))
        return size


def job_progress_text(job) -> str:
    """The Progress cell of a job: its progress and, while it runs, the ETA or "estimating..."."""
    text = job.progress_text()
    if not job.active:
        return text
    eta, note = job.eta()
    if job.is_md:
        return text if eta or not (job.md or {}).get("ns_total") else text + f" · {note or JP.ESTIMATING}"
    rate = ""
    if not job.is_md and job.record.get("state") in JP.RUNNING:
        rate = JP.format_rate(job.record.get("rate"), job.record.get("rate_unit") or "")
    return text + (f" · {rate}" if rate else "") + (f" · ETA {eta}" if eta else (f" · {note}" if note else ""))


def _item_rows(items: dict, now: float) -> list[dict]:
    """A batch's running molecules (``items``: {id: {"stage", "since", "expected_s"?}}) as stage rows."""
    out = []
    for mol, item in list((items or {}).items())[:16]:
        if not isinstance(item, dict):
            continue
        since = item.get("since")
        text = f"{item.get('stage')}" + (f" for {_duration(now - float(since)) or '< 1 s'}" if since else "")
        exp = item.get("expected_s")
        if exp:
            text += f" (CREST {JP.format_eta(float(exp), True)} expected by the cost model)"
        out.append({"name": str(mol), "state": str(item.get("stage") or ""), "text": text, "fraction": None})
    return out


def _md_part_rows(st: dict) -> list[dict]:
    """An MD run's parts from ``md.supervisor.read_status`` when its progress record has no stages (older)."""
    parts = st.get("parts") or []
    left = float(st.get("ns_done") or 0.0) - sum(float(p.get("ns") or 0.0) for p in parts if p.get("done"))
    out = []
    for p in parts:
        ns = float(p.get("ns") or 0.0)
        if p.get("done"):
            out.append({"name": p.get("name"), "done": ns, "total": ns, "unit": "ns", "state": "done"})
        else:
            here = max(0.0, min(ns, left))
            left -= here
            out.append({"name": p.get("name"), "done": here, "total": ns, "unit": "ns",
                        "state": "running" if 0 < here < ns else ("to do" if here == 0 else "done")})
    return out


def job_stages(job) -> list[dict]:
    """The rows under a job: an MD run's stages, a running build's molecules with their stage."""
    if job.is_md:
        st = job.md or {}
        stages = (st.get("progress") or {}).get("stages")
        return [dict(x) for x in stages] if stages else _md_part_rows(st)
    if job.is_remote or not job.active:
        return []
    items = job.record.get("items") if job.record.get("state") in JP.RUNNING else None
    return _item_rows(items if items is not None else job.items, time.time())


def _found_stages(f) -> list[dict]:
    if f.stages:
        return [dict(x) for x in f.stages]
    items = (f.record or {}).get("items")
    return _item_rows(items, time.time()) if items and f.state in JP.RUNNING else []


def _stage_text(st: dict) -> str:
    total = st.get("total")
    if not total:
        return str(st.get("state") or "")
    return f"{JP.format_amount(st.get('done') or 0)} / {JP.format_amount(total)} {st.get('unit') or ''}".strip()


def _fill_stages(it: QTreeWidgetItem, stages: list[dict], c_name: int, c_state: int, c_progress: int) -> None:
    """Child rows of ``it`` for ``stages`` (reused, so an expanded job stays expanded)."""
    while it.childCount() > len(stages):
        it.removeChild(it.child(it.childCount() - 1))
    for k, st in enumerate(stages):
        ch = it.child(k) if k < it.childCount() else None
        if ch is None:
            ch = QTreeWidgetItem()
            it.addChild(ch)
        ch.setText(c_name, str(st.get("name") or ""))
        state = str(st.get("state") or "")
        ch.setText(c_state, state)
        color = STATUS_COLORS.get(state, "")
        ch.setForeground(c_state, _brush(color) if color else ch.foreground(c_name))
        ch.setText(c_progress, str(st.get("text") or _stage_text(st)))
        ch.setToolTip(c_progress, ch.text(c_progress))
        ch.setToolTip(c_name, ch.text(c_name))
        frac = st["fraction"] if "fraction" in st else JP.fraction(st)
        ch.setData(c_progress, FRACTION_ROLE, frac)


_HERE: list[str] = []


def _here_name() -> str:
    if not _HERE:
        _HERE.append(JP.machine_name())
    return _HERE[0]


def _ago(seconds: float) -> str:
    if seconds < 60:
        return "just now"
    if seconds < 3600:
        return f"{seconds / 60:.0f} min ago"
    if seconds < 2 * 86400:
        return f"{seconds / 3600:.0f} h ago"
    return f"{seconds / 86400:.0f} days ago"


# ============================================================================================ notifications
class Notifier:
    """Desktop notifications (JOBS-PROGRESS-1) through a system tray icon that is shown only for the message:
    Windows' notification centre, macOS' Notification Centre, a Linux desktop's tray. ``supported()`` is False where
    the system has no tray (or Qt cannot show messages there); then nothing is shown."""

    SHOW_MS = 10000
    HIDE_MS = 15000

    def __init__(self, win):
        self.win = win
        self.tray = None
        self._pending = 0
        self.sent: list[tuple[str, str]] = []

    @staticmethod
    def supported() -> bool:
        try:
            from PySide6.QtWidgets import QSystemTrayIcon

            return bool(QSystemTrayIcon.isSystemTrayAvailable() and QSystemTrayIcon.supportsMessages())
        except Exception:  # noqa: BLE001
            return False

    def notify(self, title: str, text: str, failed: bool = False) -> bool:
        if not self.supported():
            return False
        from PySide6.QtWidgets import QSystemTrayIcon

        if self.tray is None:
            icon = self.win.windowIcon() if hasattr(self.win, "windowIcon") else None
            if icon is None or icon.isNull():
                icon = QApplication.windowIcon()
            if icon.isNull():
                icon = QApplication.style().standardIcon(QStyle.StandardPixmap.SP_ComputerIcon)
            self.tray = QSystemTrayIcon(icon, self.win)
            self.tray.setToolTip("QuantaBench")
            self.tray.messageClicked.connect(self._show_jobs)
        self.tray.show()
        kind = QSystemTrayIcon.MessageIcon.Critical if failed else QSystemTrayIcon.MessageIcon.Information
        self.tray.showMessage(title, text, kind, self.SHOW_MS)
        self.sent.append((title, text))
        self._pending += 1
        QTimer.singleShot(self.HIDE_MS, self._done)
        return True

    def _done(self) -> None:
        self._pending = max(0, self._pending - 1)
        if self._pending == 0 and self.tray is not None:
            self.tray.hide()

    def _show_jobs(self) -> None:
        dock = getattr(self.win, "jobs_dock", None)
        if dock is not None:
            dock.show()
            dock.raise_()
        if hasattr(self.win, "raise_"):
            self.win.raise_()
            self.win.activateWindow()


# ============================================================================================ the status bar
class JobsStatus(QWidget):
    """The status bar's compact bar of the running jobs (this window's and the runs found outside): their mean
    progress, the ETA when one job runs, the list in the tooltip. Hidden while nothing runs; a click shows the Jobs
    dock."""

    def __init__(self, win):
        super().__init__(win)
        self.win = win
        self.setObjectName("jobs_status")
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        self.bar = QProgressBar()
        self.bar.setObjectName("jobs_overall")
        self.bar.setMaximumWidth(200)
        self.bar.setMinimumWidth(150)
        self.bar.setMaximumHeight(18)
        self.bar.setTextVisible(True)
        lay.addWidget(self.bar)
        self.bar.installEventFilter(self)
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        self.rows: list = []
        self.setVisible(False)

    def show_jobs(self, rows: list[tuple[str, float | None, str]]) -> None:
        self.rows = list(rows)
        if not rows:
            self.setVisible(False)
            return
        known = [f for _, f, _ in rows if f is not None]
        n = len(rows)
        head = f"{n} job{'s' if n != 1 else ''}"
        if known:
            mean = sum(known) / len(known)
            self.bar.setRange(0, 1000)
            self.bar.setValue(int(round(mean * 1000)))
            fmt = f"{head} · {100 * mean:.0f} %"
            if n == 1 and " · ETA " in rows[0][2]:
                fmt += " · ETA " + rows[0][2].split(" · ETA ", 1)[1].split(" · ")[0]
        else:
            self.bar.setRange(0, 0)                # busy: no fraction known yet
            fmt = f"{head} running"
        self.bar.setFormat(fmt)                 # "%p", "%v", "%m" are its only placeholders
        self.bar.setToolTip("Running jobs (click: the Jobs dock):\n" + "\n".join(
            f"{name}: {text}" for name, _f, text in rows[:12]) + (f"\n... and {n - 12} more" if n > 12 else ""))
        self.setVisible(True)

    def eventFilter(self, obj, event) -> bool:
        if event.type() == QEvent.Type.MouseButtonRelease:
            dock = getattr(self.win, "jobs_dock", None)
            if dock is not None:
                dock.show()
                dock.raise_()
            return True
        return False
