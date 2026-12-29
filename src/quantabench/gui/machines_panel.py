"""Machines dock: this computer's lanes and the machines in the registry (workers) - DIST-3, and machine control
(DIST-7).

Shows the machine registry (``dist.profile``: one JSON per machine in the synced settings folder), each worker's
live status from ``dist.client.discover`` (fetched off the GUI thread on "Check workers"), and what the "Parallel
lanes" setting means on this computer for the current pipeline settings (``dist.lanes.plan_text``).

Per machine (DIST-7, docs/WORKERS.md "Pausing a machine, a closing laptop"):

- **Split**: Auto (measured speed), Manual weight or Off: its part of ``grid build --weights auto``
  (``Settings.machine_control_for``), and the **Share** of the current molecule list it would get.
- **Pause / Resume**: this computer writes its pause file (its worker, a grid build's local share and this window's
  own batch follow it); another machine is paused through its worker (``POST /v1/pause``). "Pause now" also stops
  the molecules in progress at their next checkpoint. A grid that follows a paused machine moves its unstarted
  molecules to the others.
- **Processing budget** of the selected machine: run priority, free threads (or a max CPU %), lanes, pause on
  battery and its time window (the hours it may work; its worker pauses outside them), saved for that machine only (``settings.update_machine``: a fresh read and write). Its worker reads them
  within about 15 s once the settings have synced (the priority is applied to running lanes at once).

**A changed MD benchmark** (MD-BENCH-3): when this QuantaBench's MD benchmark is newer than the one this computer's
numbers come from (``md.bench.outdated``), a notice at the top asks whether to run it again, with **Run MD benchmark**
(``machines --bench md``'s default box, off the GUI thread) and **Not now**. Another machine whose worker reports an
older MD benchmark (``GET /v1/info``'s "md_bench", after Check workers) gets a notice of its own, whose **Run on
<machine>** asks that worker to run it (``POST /v1/bench``; refused while it runs a job or is paused). Not now is
remembered per machine for that benchmark version (``md_bench_not_now`` in the settings; ``md.bench.notice_due``), so
the notice comes back only when a later release changes the benchmark again. The **Run MD benchmark** button under the
table runs it any time, on the selected machine. Other machines' MD numbers are marked "older benchmark", with the
command in the tooltip. Nothing re-runs it on its own.

Splitting a batch across machines is ``quantabench-cli grid build``; a "Run on" choice for the Run buttons is the next
step (backlog DIST-3).
"""

from __future__ import annotations

import contextlib
import threading
import time
from datetime import datetime

from PySide6.QtCore import QEvent, QObject, Qt, QTimer, QUrl
from PySide6.QtGui import QAction, QDesktopServices
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDockWidget,
    QDoubleSpinBox,
    QFormLayout,
    QFrame,
    QGridLayout,
    QGroupBox,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QMenu,
    QProgressBar,
    QPushButton,
    QScrollArea,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from .forms import grow

COLUMNS = ("Machine", "Status", "Split", "Share", "Run", "Hardware", "Throughput (molecules/h)", "MD (ns/day)",
           "Updated", "Progress")
COL = {name: k for k, name in enumerate(COLUMNS)}
SPLIT_LABELS = {"auto": "Auto (measured speed)", "manual": "Manual weight", "off": "Off"}
LOOK_AGAIN, LOOK_AGAIN_MS = 12, 5000      # how often and when rows that are "not confirmed" are read again after a change
PRIORITY_CHOICES = ("default", "normal", "low", "background")


def _gpu_uses(p, here: bool = False) -> list:
    """What GPU each engine can use on machine ``p`` (GPU-LABEL-1), from its profile; this computer's environments and
    GPU name are read here (its profile may predate them)."""
    from .. import gpu_use

    if here:
        return gpu_use.profile_uses(p, envs=gpu_use.torch_environments(), adapter=gpu_use.display_gpu())
    return gpu_use.profile_uses(p)


def _hardware(p, here: bool = False) -> tuple[str, str]:
    """(cell, tooltip) of the Hardware column: the OS, CPU and RAM, and what GPU each engine can use there."""
    from .. import gpu_use

    cores = f"{p.physical_cores}C/{p.logical_cores}T" if p.physical_cores else ""
    ram = f"{p.ram_gb:.0f} GB" if p.ram_gb else ""
    try:
        uses = _gpu_uses(p, here)
        adapter = gpu_use.display_gpu() if here else (getattr(p, "gpu_adapter", "") or "")
        gpu, tip = f"GPU: {gpu_use.status_text(uses, adapter)}", gpu_use.tooltip(uses)
    except Exception as exc:  # noqa: BLE001 - one bad profile never empties the table
        gpu, tip = "", f"GPU use unknown: {exc}"
    return "; ".join(x for x in (p.os, " ".join(y for y in (p.cpu, cores) if y), ram, gpu) if x), tip


def _throughput(p) -> str:
    items = sorted((p.throughput or {}).items(), key=lambda kv: -float(kv[1]))
    if not items:
        return "not measured"
    return ", ".join(f"{k} {float(v):,.0f}" for k, v in items[:4]) + (" ..." if len(items) > 4 else "")


def _md_text(p, here: bool = False) -> tuple[str, str]:
    """(cell, tooltip) of the MD column (MD-BENCH-1): 'cpu-ewald 6.5, gpu-cutoff16 10.6 (unverified)', with
    '; older benchmark' when a newer QuantaBench changed the benchmark (MD-BENCH-3; the tooltip says how to re-run)."""
    md = getattr(p, "md_throughput", None) or {}
    if not md:
        return "", "Not measured: quantabench-cli machines --bench md (LAMMPS ns/day, a few minutes)"
    from ..md import bench

    lines = [x.strip() for x in bench.describe_lines(md)]
    text = bench.short_text(md) or ("not measured" if md.get("skipped") else "")
    note = bench.rerun_note(md, getattr(p, "name", ""), here=here)
    if note:
        text += f"; older benchmark (version {bench.outdated(md)})"
        lines.append(note)
    return text, "\n".join(lines)


def _sensor_text(raw) -> str:
    """"; CPU 37 % 4.62 GHz 61 °C" from a worker's /v1/info "sensors" (MON-1 workers; older ones have none)."""
    if not isinstance(raw, dict):
        return ""
    from .. import sensors

    s = sensors.Sample.from_dict(raw)
    parts = [f"CPU {s.cpu_percent:.0f} %"] if s.cpu_percent is not None else []
    if s.cpu_clock_mhz is not None:
        parts.append(sensors.fmt_clock(s.cpu_clock_mhz))
    if s.cpu_temp_c is not None:
        parts.append(f"{s.cpu_temp_c:.0f} °C")
    if s.gpu_percent is not None:
        parts.append(f"GPU {s.gpu_percent:.0f} %")
    return "; " + " ".join(parts) if parts else ""


def _age(p) -> str:
    from ..dist import profile

    try:
        return profile.format_age(profile.profile_age_s(p))
    except Exception:
        return p.updated or ""


class MachinesPanel(QWidget):
    def __init__(self, win):
        super().__init__(win)
        self.win = win
        self._refs: dict = {}
        self._statuses: dict = {}
        self._on: dict = {}                      # {a worker with a name of its own: the computer it runs on}
        self._looks = 0                          # how often ``_look_again`` still looks
        self._look_timer = QTimer(self)
        self._look_timer.setSingleShot(True)
        self._look_timer.setInterval(LOOK_AGAIN_MS)
        self._look_timer.timeout.connect(self._look_again)
        self._profiles: dict = {}
        self._checked_at = 0.0
        self._busy = False
        self._benching = False
        self._bench_stop = threading.Event()
        self._names: list[str] = []          # machine keys of the table's rows, in order
        self._filling = False
        self._md_later = False               # "Not now" here that could not be saved (hidden until the next start)
        self._md_remote_later: dict[str, int] = {}   # the same for other machines: key -> version
        self.md_remote: dict[str, QFrame] = {}  # machine key -> its re-run notice (a worker with an older benchmark)
        self.shares: dict[str, int] = {}     # machine key -> molecules of the current list in a grid split
        # JOBS-PROGRESS-1: machine key -> (mean fraction of its running jobs, text), from the Jobs dock
        # (``JobMonitor.update_machine_bars``); the Progress column is shown when Settings.jobs.machine_bars is on
        self.progress: dict[str, tuple[float | None, str]] = {}
        self.progress_on = False
        # the panel scrolls when its dock is small, so it never sets the smallest size of the window (it used to make the
        # Calculate workspace wider than a 16-inch MacBook's screen)
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        inner = QWidget()
        scroll = QScrollArea()
        scroll.setObjectName("machines_scroll")
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.Shape.NoFrame)
        scroll.setWidget(inner)
        outer.addWidget(scroll)
        lay = QVBoxLayout(inner)
        lay.addWidget(self._md_notice_box())
        self.here = QLabel()
        self.here.setWordWrap(True)
        self.here.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        lay.addWidget(self.here)
        lay.addLayout(self._every_row())
        self.table = QTableWidget(0, len(COLUMNS))
        self.table.setHorizontalHeaderLabels(COLUMNS)
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QTableWidget.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QTableWidget.SelectionMode.SingleSelection)
        head = self.table.horizontalHeader()
        head.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        head.setSectionResizeMode(COL["Hardware"], QHeaderView.ResizeMode.Stretch)
        head.setSectionResizeMode(COL["Progress"], QHeaderView.ResizeMode.Interactive)
        self.table.setColumnWidth(COL["Progress"], 220)
        self.table.setColumnHidden(COL["Progress"], True)
        self.table.itemSelectionChanged.connect(self._selection_changed)
        self.table.setMinimumHeight(90)
        lay.addWidget(self.table, 1)
        lay.addWidget(self._budget_box())
        self.note = QLabel()
        self.note.setWordWrap(True)
        lay.addWidget(self.note)
        row = QHBoxLayout()
        self.refresh_btn = QPushButton("Check workers")
        self.refresh_btn.setToolTip("Ask every known worker for its status (over Tailscale; a few seconds)")
        self.refresh_btn.clicked.connect(self.check_workers)
        self.bench_btn = QPushButton("Benchmark this computer")
        self.bench_btn.setToolTip("Measure molecules/hour for each installed engine on this computer's CPU and GPU "
                                  "(a few minutes, all cores), so a split gives it the right share")
        self.bench_btn.clicked.connect(self.benchmark_here)
        self.md_bench_btn = QPushButton("Run MD benchmark")
        self.md_bench_btn.setToolTip("Run the MD benchmark (LAMMPS ns/day, a few minutes) on the selected machine: "
                                     "this computer here, another machine through its worker (idle, not paused, a "
                                     "QuantaBench with MD-BENCH-3). Any time, also after Not now.")
        self.md_bench_btn.clicked.connect(self.run_md_benchmark_selected)
        folder = QPushButton("Open registry folder")
        folder.setToolTip("The folder with one file per machine: what each computer has and how fast it measured")
        folder.clicked.connect(self._open_registry)
        grid = QGridLayout()                 # two rows: four buttons side by side were wider than the dock
        for i, b in enumerate((self.refresh_btn, self.bench_btn, self.md_bench_btn, folder)):
            grid.addWidget(b, i // 2, i % 2)
        row.addLayout(grid)
        row.addStretch(1)
        lay.addLayout(row)
        self.refresh()

    # ------------------------------------------------------------------ every computer (PAUSE-1)
    def _every_row(self) -> QHBoxLayout:
        """What holds everywhere, and the button that pauses every computer or lets them go on."""
        row = QHBoxLayout()
        self.every_text = QLabel()
        self.every_text.setObjectName("every_computer")
        self.every_text.setWordWrap(True)
        self.every_btn = QToolButton()
        self.every_btn.setObjectName("pause_every_computer")
        menu = QMenu(self.every_btn)
        self.every_now = QAction("Pause every computer now (what runs stops at its next checkpoint)", menu)
        self.every_now.triggered.connect(lambda _c=False: self.pause_every(True, "now"))
        menu.addAction(self.every_now)
        self.every_btn.setMenu(menu)
        self.every_btn.setPopupMode(QToolButton.ToolButtonPopupMode.MenuButtonPopup)
        self.every_btn.clicked.connect(lambda _c=False: self.pause_every(not self._every))
        row.addWidget(self.every_text, 1)
        row.addWidget(self.every_btn)
        self._every: dict | None = None
        return row

    def _show_every(self) -> None:
        from ..dist import pause as P

        st = P.state()
        self._every = st["every"]
        self.every_btn.setText("Resume every computer" if self._every else "Pause every computer")
        self.every_now.setVisible(not (self._every and self._every["mode"] == "now"))
        self.every_btn.setToolTip("Every computer goes on; one that is paused by itself stays paused" if self._every else
                                  "All the work on every computer that shares this settings folder: molecule jobs, MD run queues and "
                                  "campaigns. What runs finishes, and nothing new starts. A computer that is off or offline follows when "
                                  "it is back. The arrow: what runs stops at its next checkpoint.")
        self.every_text.setText(f"<b>{P.why({'every': self._every})[:1].upper()}{P.why({'every': self._every})[1:]}</b>: "
                                f"{P.MODE_TEXT[self._every['mode']]}, and nothing new starts." if self._every else "")

    def pause_every(self, paused: bool, mode: str = "drain") -> None:
        self.win.computer_pause.set(paused, every=True, mode=mode)

    def pause_computer(self, key: str, paused: bool, mode: str = "drain") -> None:
        """Pause all the work of one computer, or let it go on (``dist.pause``): through the settings folder, so also one that does not answer."""
        also = self._over(key)["holding"]
        self.win.computer_pause.set(paused, machine=key if key in also else self._on.get(key, key), mode=mode)

    # ------------------------------------------------------------------ a changed MD benchmark (MD-BENCH-3)
    def _md_notice_row(self, run_text: str, run_tip: str) -> tuple[QFrame, QLabel, QPushButton, QPushButton]:
        box = QFrame()
        box.setObjectName("md_rerun_notice")
        box.setFrameShape(QFrame.Shape.StyledPanel)
        lay = QHBoxLayout(box)
        text = QLabel()
        text.setWordWrap(True)
        text.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        lay.addWidget(text, 1)
        run = QPushButton(run_text)
        run.setToolTip(run_tip)
        later = QPushButton("Not now")
        later.setToolTip("Hide this until a later QuantaBench changes the MD benchmark again (remembered for this "
                         "machine in the settings). 'Run MD benchmark' under the table runs it any time; "
                         "quantabench-cli machines still notes it.")
        lay.addWidget(run)
        lay.addWidget(later)
        return box, text, run, later

    def _md_notice_box(self) -> QWidget:
        """This computer's re-run notice (``md_notice``) and, below it, one per other machine whose worker reports an
        older MD benchmark (``md_remote``)."""
        outer = QWidget()
        lay = QVBoxLayout(outer)
        lay.setContentsMargins(0, 0, 0, 0)
        box, self.md_notice_text, self.md_run_btn, self.md_later_btn = self._md_notice_row(
            "Run MD benchmark", "Run this computer's MD benchmark again (LAMMPS; the default slab box, a few minutes "
                                "plus a one-time box set-up, on the thread budget). Other work here slows it down; the "
                                "app stays usable.")
        self.md_run_btn.clicked.connect(self.benchmark_md_here)
        self.md_later_btn.clicked.connect(self.md_not_now)
        box.setVisible(False)
        self.md_notice = box
        lay.addWidget(box)
        self.md_remote_box = QWidget()
        self.md_remote_lay = QVBoxLayout(self.md_remote_box)
        self.md_remote_lay.setContentsMargins(0, 0, 0, 0)
        self.md_remote_box.setVisible(False)
        lay.addWidget(self.md_remote_box)
        return outer

    def _here_md(self, profiles=None):
        """(this computer's machine key, its MD record or None)."""
        from ..dist import plan, profile

        me = plan.norm_name(profile.machine_name())
        try:
            profiles = profile.load_profiles() if profiles is None else profiles
        except Exception:
            return me, None
        p = next((x for x in profiles if plan.norm_name(x.name) == me), None)
        return me, getattr(p, "md_throughput", None) if p is not None else None

    @staticmethod
    def _not_now(s, key: str) -> int:
        try:
            return int(s.machine_control_for(key)["md_bench_not_now"])
        except Exception:
            return 0

    def md_rerun_note(self, profiles=None) -> str:
        """This computer's re-run note ('' when its MD benchmark is current or not measured; ``bench.rerun_note``)."""
        from ..md import bench

        return bench.rerun_note(self._here_md(profiles)[1])

    def md_notice_due(self, profiles=None, s=None) -> bool:
        """Whether this computer's notice shows: an older MD benchmark, and no Not now for this benchmark version
        (``md.bench.notice_due``; saved per machine as ``md_bench_not_now``)."""
        from .. import settings as settings_mod
        from ..md import bench

        if self._md_later:
            return False
        me, md = self._here_md(profiles)
        if s is None:
            try:
                s = settings_mod.load()
            except Exception:
                s = None
        return bench.notice_due(md, self._not_now(s, me) if s is not None else 0)

    def _update_md_notice(self, profiles, s=None) -> None:
        note = self.md_rerun_note(profiles) if self.md_notice_due(profiles, s) else ""
        if not (self._benching and not self.md_notice.isHidden()):     # "running..." stays until it ends
            self.md_notice_text.setText(note)
            self.md_run_btn.setEnabled(not self._benching)
            self.md_notice.setVisible(bool(note))
        self._update_remote_notices(s)

    def _ref(self, key: str):
        from ..dist import plan

        return self._refs.get(key) or next((v for k, v in self._refs.items() if plan.norm_name(k) == key), None)

    def remote_md_states(self) -> dict[str, tuple[str, dict]]:
        """{machine key: (its name, the "md_bench" its worker reported)} of the workers that answered the last Check
        workers (MD-BENCH-3; older workers report none)."""
        from ..dist import plan, profile

        me = plan.norm_name(profile.machine_name())
        out = {}
        for name, ref in self._refs.items():
            key = plan.norm_name(name)
            mb = (getattr(ref, "info", None) or {}).get("md_bench") if ref is not None and not ref.error else None
            if key != me and isinstance(mb, dict):
                out[key] = (name, mb)
        return out

    def _update_remote_notices(self, s=None) -> None:
        """One notice per other machine whose worker reports an older MD benchmark that it is not running now, unless
        Not now was clicked for that machine and the worker's benchmark version."""
        from .. import settings as settings_mod

        if s is None:
            try:
                s = settings_mod.load()
            except Exception:
                s = None
        due: dict[str, tuple[str, dict]] = {}
        for key, (name, mb) in self.remote_md_states().items():
            version, old = mb.get("version"), mb.get("outdated")
            if not (isinstance(version, int) and isinstance(old, int) and old < version) or mb.get("running"):
                continue
            hidden = max(self._md_remote_later.get(key, 0), self._not_now(s, key) if s is not None else 0)
            if hidden < version:
                due[key] = (name, mb)
        for key in [k for k in self.md_remote if k not in due]:
            row = self.md_remote.pop(key)
            self.md_remote_lay.removeWidget(row)
            row.deleteLater()
        for key, (name, mb) in due.items():
            row = self.md_remote.get(key)
            if row is None:
                row, text, run, later = self._md_notice_row(
                    f"Run on {name}", f"Ask {name}'s worker to run its MD benchmark now (a few minutes plus a one-time "
                                      "box set-up; its new jobs wait meanwhile). It refuses while it runs a job or is "
                                      "paused.")
                run.clicked.connect(lambda _c=False, k=key: self.benchmark_md_on(k))
                later.clicked.connect(lambda _c=False, k=key: self.md_not_now_on(k))
                row.text, row.run, row.later = text, run, later
                self.md_remote[key] = row
                self.md_remote_lay.addWidget(row)
            row.version = int(mb["version"])
            row.text.setText(f"{name}'s MD benchmark is from benchmark version {mb['outdated']}. Its QuantaBench's is "
                             f"version {mb['version']}, so new numbers differ from the stored ones. Run it there now? "
                             "Its worker runs it when idle and not paused; new jobs wait meanwhile.")
            row.run.setEnabled(True)
            row.later.setEnabled(True)
        self.md_remote_box.setVisible(bool(self.md_remote))

    def md_not_now(self) -> None:
        """Hide this computer's notice until a later release changes the MD benchmark again: saved for this machine
        (``md_bench_not_now`` = this ``MD_BENCH_VERSION``). If it cannot be saved, hidden until the next start."""
        from ..dist import plan, profile
        from ..md import bench

        self.md_notice.setVisible(False)
        self._save_not_now(plan.norm_name(profile.machine_name()), bench.MD_BENCH_VERSION, here=True)

    def md_not_now_on(self, key: str) -> None:
        """Not now for another machine's notice: remembered for that machine and its worker's benchmark version."""
        row = self.md_remote.get(key)
        version = int(getattr(row, "version", 0) or 0)
        if row is not None:
            row.setVisible(False)
        if version:
            self._save_not_now(key, version, here=False)
        self._update_remote_notices()

    def _save_not_now(self, key: str, version: int, here: bool) -> None:
        from .. import settings as settings_mod

        whose = "this computer" if here else key
        try:
            settings_mod.update_machine(key, md_bench_not_now=int(version))
        except (OSError, ValueError) as exc:
            if here:
                self._md_later = True
            else:
                self._md_remote_later[key] = int(version)
            self.note.setText(f"MD benchmark: could not save Not now for {whose} ({exc}); hidden until QuantaBench "
                              "starts again")
            return
        self._sync_window_settings()
        self.note.setText(f"MD benchmark: not now for {whose}, until a later QuantaBench changes the benchmark again. "
                          "'Run MD benchmark' under the table runs it any time.")

    def run_md_benchmark_selected(self) -> None:
        """The Run MD benchmark button under the table: the selected machine's MD benchmark (this computer when none
        is selected), any time, Not now or not."""
        from ..dist import plan, profile

        me = plan.norm_name(profile.machine_name())
        key = self.selected() or me
        if key == me:
            self.benchmark_md_here()
        else:
            self.benchmark_md_on(key)

    def benchmark_md_on(self, key: str) -> None:
        """Ask ``key``'s worker to run its MD benchmark now (``POST /v1/bench``, off the GUI thread). It saves the
        numbers to the registry itself; Check workers shows when it is done."""
        from .. import settings as settings_mod
        from ..dist import client, plan, profile
        from . import workers

        ref = self._ref(key)
        command = f"run `quantabench-cli machines --bench md` on {key}"
        if ref is None or ref.error:
            state = "not checked" if ref is None else "unreachable"
            self.note.setText(f"MD benchmark on {key}: its worker is not reachable from here ({state}); Check workers, "
                              f"or {command}")
            return
        if "md_bench" not in (ref.info or {}):
            self.note.setText(f"MD benchmark on {key}: its worker's QuantaBench cannot run it from here (older than "
                              f"MD-BENCH-3: update it), so {command}")
            return
        me = plan.norm_name(profile.machine_name())
        token = settings_mod.load().dist.worker_token
        row = self.md_remote.get(key)
        if row is not None:
            row.run.setEnabled(False)
            row.later.setEnabled(False)
        self.note.setText(f"MD benchmark on {key}: asking its worker...")

        def call():
            return client.WorkerClient(ref.url, token, timeout=15.0).bench(["md"], by=f"{me} (Machines dock)")

        def done(_state):
            self.check_workers(f"MD benchmark on {key}: running there now. Its worker holds new jobs until it ends (a "
                               "few minutes) and saves the numbers to the registry; Check workers shows when it is "
                               "done.")

        def failed(msg):
            why = msg.splitlines()[0] if msg else "no answer"
            if "HTTP 404" in why:
                why = f"its worker's QuantaBench is older than MD-BENCH-3; update it, or {command}"
            self.note.setText(f"MD benchmark on {key}: not started ({why})")
            if key in self.md_remote:
                self.md_remote[key].run.setEnabled(True)
                self.md_remote[key].later.setEnabled(True)

        workers.start(workers.FunctionWorker(call), self.win, done, failed)

    def benchmark_md_here(self) -> None:
        """Run this computer's MD benchmark again (``profile.local_profile(methods=["md"])``: the engines' numbers
        stay) and save it to the registry, off the GUI thread; closing the window stops it, saving nothing."""
        if self._benching:
            return
        from ..dist import profile
        from . import workers

        self._benching = True
        self._bench_stop.clear()
        self.bench_btn.setEnabled(False)
        self.md_bench_btn.setEnabled(False)
        self.md_run_btn.setEnabled(False)
        self.md_later_btn.setEnabled(False)
        running = ("Running this computer's MD benchmark (LAMMPS: a few minutes, plus a one-time box set-up). The app "
                   "stays usable; other work here slows it down...")
        self.md_notice_text.setText(running)
        if self.md_notice.isHidden():
            self.note.setText("MD benchmark: r" + running[1:])
        stop = self._bench_stop

        def run():
            prof = profile.local_profile(bench=True, methods=[profile.MD_METHOD], should_stop=stop.is_set)
            if stop.is_set():
                return None
            profile.save_profile(prof)
            return prof

        def finish(text: str) -> None:
            self._benching = False
            self.bench_btn.setEnabled(True)
            self.md_bench_btn.setEnabled(True)
            self.md_later_btn.setEnabled(True)
            self.md_run_btn.setEnabled(True)
            self.refresh()
            self.note.setText(text)

        def done(prof):
            if self._bench_stop.is_set():
                self._benching = False
                return                    # the window is closing
            from ..md import bench

            md = getattr(prof, "md_throughput", None) if prof is not None else None
            if prof is None:
                finish("MD benchmark stopped")
            elif bench.outdated(md) is not None:
                why = (md or {}).get("last_attempt", {}).get("skipped") or "nothing was measured"
                finish(f"MD benchmark: {why}; the older numbers stay")
            else:
                finish("MD benchmark saved: " + (bench.short_text(md) or "nothing measured"))

        def failed(msg):
            if self._bench_stop.is_set():
                self._benching = False
                return
            finish(f"MD benchmark failed: {msg.splitlines()[0]}")

        workers.start(workers.FunctionWorker(run), self.win, done, failed)

    # ------------------------------------------------------------------ the budget box (selected machine)
    def _budget_box(self) -> QGroupBox:
        box = QGroupBox("Processing budget")
        self.budget_box = box
        form = grow(QFormLayout(box))
        self.budget_machine = QLabel("Select a machine")
        form.addRow("Machine", self.budget_machine)
        self.priority = QComboBox()
        self.priority.addItems(PRIORITY_CHOICES)
        self.priority.setToolTip("CPU and I/O priority of its runs (docs/ENGINES.md, Run priority and free threads); "
                                 "'default' = the shared default. A running worker lowers its lanes at once.")
        form.addRow("Run priority", self.priority)
        self.free_threads = QSpinBox()
        self.free_threads.setRange(-1, 512)
        self.free_threads.setSpecialValueText("default")
        self.free_threads.setToolTip("Logical threads its automatic budgets leave free (the lanes of its next job)")
        form.addRow("Free threads", self.free_threads)
        self.max_cpu = QSpinBox()
        self.max_cpu.setRange(0, 100)
        self.max_cpu.setSuffix(" %")
        self.max_cpu.setSpecialValueText("not set")
        self.max_cpu.setToolTip("About this share of its threads: sets the free threads from its thread count")
        self.max_cpu.valueChanged.connect(self._max_cpu_changed)
        form.addRow("Max CPU", self.max_cpu)
        self.lanes = QLineEdit()
        self.lanes.setPlaceholderText("default (the shared lane spec)")
        self.lanes.setToolTip("Its lane spec: 1, auto, N or gpu:1x4,cpu:5x2 (its next job)")
        form.addRow("Lanes", self.lanes)
        self.pause_on_battery = QCheckBox("Pause its worker while it runs on battery")
        form.addRow("", self.pause_on_battery)
        self.window_edit = QLineEdit()
        self.window_edit.setPlaceholderText("any hour")
        self.window_edit.setToolTip("The hours it may work, in its own local time: HH:MM-HH:MM (02:00-08:00; "
                                    "22:00-06:00 wraps midnight). Its run queue rests outside them, with a checkpoint. Its worker pauses with drain when the window "
                                    "closes and resumes when it opens. Empty = any hour.")
        form.addRow("Time window", self.window_edit)
        buttons = QHBoxLayout()
        self.apply_btn = QPushButton("Save for this machine")
        self.apply_btn.clicked.connect(self.apply_budget)
        buttons.addWidget(self.apply_btn)
        buttons.addStretch(1)
        form.addRow(buttons)
        box.setEnabled(False)
        return box

    def _logical(self, key: str) -> int | None:
        from ..dist import plan, profile

        try:
            p = next((x for x in profile.load_profiles() if plan.norm_name(x.name) == key), None)
        except Exception:
            p = None
        if p is not None and p.logical_cores:
            return int(p.logical_cores)
        if key == plan.norm_name(profile.machine_name()):
            from .. import resources

            return int(resources.logical_cores())
        return None

    def _max_cpu_changed(self, value: int) -> None:
        if self._filling or not value:
            return
        from ..dist import control

        logical = self._logical(self.selected() or "")
        if logical:
            self.free_threads.setValue(control.free_threads_for_max_cpu(value, logical))

    def selected(self) -> str | None:
        rows = {i.row() for i in self.table.selectedIndexes()}
        if not rows:
            return None
        r = min(rows)
        return self._names[r] if 0 <= r < len(self._names) else None

    def select(self, key: str) -> None:
        if key in self._names:
            self.table.selectRow(self._names.index(key))

    def _selection_changed(self) -> None:
        from .. import settings as settings_mod

        key = self.selected()
        self.budget_box.setEnabled(key is not None)
        if key is None:
            self.budget_machine.setText("Select a machine")
            return
        s = settings_mod.load()
        before, self._filling = self._filling, True
        try:
            self.budget_machine.setText(key)
            level, scope = s.priority_for(key, scope=True)
            self.priority.setCurrentText(level if scope == "this machine" else "default")
            free, fscope = s.free_threads_for(key, scope=True)
            self.free_threads.setValue(free if fscope == "this machine" else -1)
            c = s.machine_control_for(key)
            self.max_cpu.setValue(int(c["max_cpu"]))
            own = next((v for k, v in s.dist.machine_lanes.items() if settings_mod.machine_key(k) == key), "")
            self.lanes.setText(str(own or ""))
            self.pause_on_battery.setChecked(bool(c["pause_on_battery"]))
            self.window_edit.setText(c["window"])
        finally:
            self._filling = before

    def apply_budget(self) -> None:
        """Save the budget box for the selected machine only (``settings.update_machine``)."""
        from .. import settings as settings_mod
        from ..dist import lanes as lanes_mod

        key = self.selected()
        if key is None:
            return
        spec = self.lanes.text().strip()
        err = lanes_mod.spec_error(spec) if spec else ""
        if err:
            self.note.setText(f"Lanes {spec!r}: {err}")
            return
        from ..dist import control

        try:
            window = control.window_text(control.parse_window(self.window_edit.text()))
        except ValueError as exc:
            self.note.setText(str(exc))
            return
        level = self.priority.currentText()
        values = {"priority": None if level == "default" else level,
                  "free_threads": None if self.free_threads.value() < 0 else self.free_threads.value(),
                  "lanes": spec, "pause_on_battery": self.pause_on_battery.isChecked(),
                  "max_cpu": float(self.max_cpu.value()) or None, "window": window or None}
        try:
            settings_mod.update_machine(key, **values)
        except (OSError, ValueError) as exc:
            self.note.setText(f"Could not save {key}'s budget: {exc}")
            return
        self._sync_window_settings()
        self.note.setText(f"Saved for {key}: priority {level}, free threads "
                          f"{'default' if values['free_threads'] is None else values['free_threads']}, lanes "
                          f"{spec or 'default'}" + (f", time window {window}" if window else "")
                          + ". Its worker reads them within about 15 s once the settings have "
                          "synced (the priority at once, lanes and free threads with its next job).")
        self.refresh()

    def _sync_window_settings(self) -> None:
        """The main window keeps its own Settings; take the per-machine tables just written into it."""
        from .. import settings as settings_mod

        s = getattr(self.win, "s", None)
        if s is None:
            return
        fresh = settings_mod.load()
        for sec, name in settings_mod.PER_MACHINE_TABLES:
            setattr(getattr(s, sec), name, getattr(getattr(fresh, sec), name))
        loaded = getattr(fresh, settings_mod._AS_LOADED, None)
        if loaded is not None:
            setattr(s, settings_mod._AS_LOADED, loaded)
            base = getattr(s, settings_mod._ALL_AS_LOADED, None)
            if isinstance(base, dict):
                for sec, name in settings_mod.PER_MACHINE_TABLES:
                    base.setdefault(sec, {})[name] = getattr(getattr(fresh, sec), name)

    # ------------------------------------------------------------------ content
    def _lane_text(self) -> str:
        from ..dist import lanes as lanes_mod
        from ..dist import profile

        s = self.win.s
        try:
            cfg = self.win.current_config()
        except Exception:
            cfg = None
        spec = s.lanes_for()
        plan = lanes_mod.plan_text(spec, cfg, getattr(self.win, "report", None), s.resources.parallel_molecules)
        return (f"<b>{profile.machine_name()}</b> (this computer). Parallel lanes <code>{spec}</code>: {plan}<br>"
                "Change it in Settings &gt; Compute or below; split a list across machines with "
                "<code>quantabench-cli grid build</code> (docs/WORKERS.md).")

    def _current_ids(self) -> list[str]:
        model = getattr(self.win, "model", None)
        try:
            return list(model.ids()) if model is not None else []
        except Exception:
            return []

    def _compute_shares(self, names: list[str], here: str) -> str:
        """Molecules of the current list each machine would get from ``grid build --weights auto`` (the split
        settings; machines with a worker address and this computer). Returns a note ('' when all is well)."""
        from .. import settings as settings_mod
        from ..dist import client, plan, profile

        self.shares = {}
        ids = self._current_ids()
        if not ids:
            return ""
        s = settings_mod.load()
        try:
            by_name = {plan.norm_name(p.name): p for p in profile.load_profiles()}
        except Exception:
            by_name = {}
        targets = [n for n in names if n == here or (by_name.get(n) is not None and by_name[n].address)
                   or n in self._refs]
        targets = [n for n in targets if s.machine_control_for(n)["split"] != "off"]
        if not targets:
            return "Every machine's split is off."
        try:
            cfg = self.win.current_config()
            method = cfg.method
        except Exception:
            cfg, method = None, ""
        if not method or method == "auto":
            return "Choose a refinement method (not auto) to see each machine's share of the list."
        grid_names = [client.LOCAL if n == here else n for n in targets]
        try:
            w = client.resolve_weights("auto", grid_names, profile.bench_method(method, getattr(cfg, "solvent", "")),
                                       self._refs, config=client.config_for_workers(cfg) if cfg else None,
                                       output_dir=s.output_path())
        except Exception as exc:  # a machine without a profile, or no positive weight
            return f"Share not available ({exc})"
        split = plan.split(ids, w)
        for n, g in zip(targets, grid_names, strict=True):
            self.shares[n] = len(split.get(g, []))
        return ""

    def refresh(self) -> None:
        """Re-read the registry (cheap: a few small JSON files), the split settings and the lane plan."""
        from .. import settings as settings_mod
        from ..dist import control, pause, plan, profile

        try:
            self.here.setText(self._lane_text())
        except Exception as exc:
            self.here.setText(f"Lane plan unavailable ({type(exc).__name__}: {exc})")
        try:
            profiles = profile.load_profiles()
        except Exception as exc:
            profiles = []
            self.note.setText(f"Could not read the machine registry ({exc})")
        try:
            self._statuses = control.load_statuses()
        except Exception:
            self._statuses = {}
        self._on = pause.aliases(self._statuses)
        me = plan.norm_name(profile.machine_name())
        self._show_every()
        self._profiles = by_name = {plan.norm_name(p.name): p for p in profiles}
        names = sorted(set(by_name) | {me}, key=lambda n: (n != me, n))     # this computer always has a row
        for n in self._refs:                     # workers known only from settings or --worker
            if plan.norm_name(n) not in by_name and plan.norm_name(n) not in names:
                names.append(plan.norm_name(n))
        selected = self.selected()
        share_note = self._compute_shares(names, me)
        s = settings_mod.load()
        total = len(self._current_ids())
        self._filling = True
        try:
            self._names = names
            self.table.setRowCount(len(names))
            for r, n in enumerate(names):
                p = by_name.get(n)
                ref = self._refs.get(n) or next((v for k, v in self._refs.items() if plan.norm_name(k) == n), None)
                over = self._over(n)
                status = self._status(ref, p, n == me, n, over)
                share = self.shares.get(n)
                hw = _hardware(p, n == me) if p else ("", "")
                cells = {
                    "Machine": (p.name if p else n) + ("  (this computer)" if n == me else ""),
                    "Status": status,
                    "Split": SPLIT_LABELS[s.machine_control_for(n)["split"]],
                    "Share": "" if share is None else (f"{share} of {total} ({100 * share / total:.0f} %)"
                                                       if total else "0"),
                    "Run": "",
                    "Hardware": hw[0],
                    "Throughput (molecules/h)": _throughput(p) if p else ("not measured" if n == me else ""),
                    "MD (ns/day)": _md_text(p, n == me)[0] if p else "",
                    "Updated": _age(p) if p else "",
                    "Progress": "",
                }
                for c, name in enumerate(COLUMNS):
                    item = QTableWidgetItem(cells[name])
                    if name == "Status":
                        item.setToolTip(self._status_tip(status, over, ref))
                    if name == "MD (ns/day)" and p is not None:
                        item.setToolTip(_md_text(p, n == me)[1])
                    if name == "Hardware" and hw[1]:
                        item.setToolTip(hw[1])
                    self.table.setItem(r, c, item)
                self.table.setCellWidget(r, COL["Split"], self._split_widget(n, s))
                self.table.setCellWidget(r, COL["Run"], self._pause_widget(n, n == me, ref, status, over))
        finally:
            self._filling = False
        self._show_progress()
        self._fit_table()
        self._looks = LOOK_AGAIN
        self._look_later()
        self._update_md_notice(profiles, s)
        if selected in names:
            self.select(selected)
        if share_note:
            self.note.setText(share_note)
        elif not profiles and not self._refs:
            self.note.setText("No machines in the registry yet. Click 'Benchmark this computer' here on each "
                              "computer, or start `quantabench-cli worker` (it measures a new machine once), with "
                              "the settings folder synced between them.")
        elif not self.note.text().startswith(("Could not", "Saved", "Paused", "Resumed", "Lanes", "MD benchmark")):
            when = time.strftime("%H:%M", time.localtime(self._checked_at)) if self._checked_at else ""
            self.note.setText(f"Workers last checked at {when}." if when else
                              "Status shows the registry only; 'Check workers' asks each worker.")

    def _over(self, key: str) -> dict:
        """The pause that holds the computer of this row; for a worker with a name of its own, the computer it runs on."""
        from ..dist import pause

        on = self._on.get(key, key)
        return pause.state(None if on == pause.key() else on, key)

    def _status_tip(self, status: str, over: dict, ref) -> str:
        late = ("Not confirmed: its worker or its MD queue is at work and has not said yet that it has read the "
                f"{'end of the ' if not over['paused'] else ''}pause") if "not confirmed" in status else ""
        return "\n".join(x for x in (over["why"], late, ref.error if ref is not None else "") if x)

    def _look_later(self) -> None:
        late = [r for r in range(self.table.rowCount()) if "not confirmed" in (self.table.item(r, COL["Status"]) or QTableWidgetItem()).text()]
        if late and self._looks > 0:
            self._look_timer.start()

    def _look_again(self) -> None:
        """The rows that say "not confirmed" again, for a minute after the last change: a worker and an MD queue at work answer in seconds."""
        from ..dist import control, plan, profile

        self._looks -= 1
        with contextlib.suppress(Exception):
            self._statuses = control.load_statuses()
        for r, key in enumerate(self._names):
            item = self.table.item(r, COL["Status"])
            if item is None or "not confirmed" not in item.text():
                continue
            ref = self._refs.get(key) or next((v for k, v in self._refs.items() if plan.norm_name(k) == key), None)
            here, over = key == plan.norm_name(profile.machine_name()), self._over(key)
            status = self._status(ref, self._profiles.get(key), here, key, over)
            item.setText(status)
            item.setToolTip(self._status_tip(status, over, ref))
        self._look_later()

    # ------------------------------------------------------------------ progress per machine (JOBS-PROGRESS-1)
    def set_progress(self, by_machine: dict[str, tuple[float | None, str]], on: bool) -> None:
        """Each machine's running jobs as a bar in the Progress column (shown when ``on``: the Jobs dock's option
        "Progress bar per machine"). ``by_machine``: machine key -> (mean fraction or None, text)."""
        self.progress = dict(by_machine)
        self.progress_on = bool(on)
        self._show_progress()

    def _fit_table(self) -> None:
        """Room for the header and up to four machines: in a low dock the budget form below used to leave one row."""
        t = self.table
        rows = sum(t.rowHeight(r) for r in range(min(4, t.rowCount())))
        t.setMinimumHeight(t.horizontalHeader().sizeHint().height() + rows + t.horizontalScrollBar().sizeHint().height()
                           + 2 * t.frameWidth())

    def _show_progress(self) -> None:
        from ..dist import plan

        col = COL["Progress"]
        self.table.setColumnHidden(col, not self.progress_on)
        if not self.progress_on:
            return
        for r, n in enumerate(self._names):
            frac, text = self.progress.get(plan.norm_name(n), (None, ""))
            item = self.table.item(r, col)
            if item is None:
                item = QTableWidgetItem("")
                self.table.setItem(r, col, item)
            item.setToolTip(text)                 # the bar shows it; the cell's own text stays empty under it
            if not text:
                self.table.setCellWidget(r, col, None)
                continue
            bar = QProgressBar()
            bar.setMaximumHeight(18)
            bar.setTextVisible(True)
            if frac is None:
                bar.setRange(0, 0)
            else:
                bar.setRange(0, 1000)
                bar.setValue(int(round(frac * 1000)))
            bar.setFormat(text)
            bar.setToolTip(text)
            self.table.setCellWidget(r, col, bar)

    def _split_widget(self, key: str, s) -> QWidget:
        box = QWidget()
        box.setAutoFillBackground(True)      # covers the cell's own text, which showed through the list on macOS
        lay = QHBoxLayout(box)
        lay.setContentsMargins(0, 0, 0, 0)
        c = s.machine_control_for(key)
        combo = QComboBox()
        for mode, label in SPLIT_LABELS.items():
            combo.addItem(label, mode)
        combo.setCurrentIndex(list(SPLIT_LABELS).index(c["split"]))
        combo.setToolTip("Its part of a grid split (grid build --weights auto): Auto = its measured speed (the last grid "
                         "of this protocol, else its benchmark), Manual = the weight beside it (1 = an average Auto "
                         "machine), Off = left out")
        weight = QDoubleSpinBox()
        weight.setRange(0.05, 1000.0)
        weight.setDecimals(2)
        weight.setSingleStep(0.25)
        weight.setValue(float(c["weight"]))
        weight.setEnabled(c["split"] == "manual")
        weight.setToolTip("Manual weight (1 = an average Auto machine)")
        combo.currentIndexChanged.connect(lambda _i, k=key, cb=combo, w=weight: self.set_split(k, cb.currentData(),
                                                                                                 w.value()))
        weight.editingFinished.connect(lambda k=key, cb=combo, w=weight: self.set_split(k, cb.currentData(),
                                                                                         w.value()))
        lay.addWidget(combo)
        lay.addWidget(weight)
        box.combo, box.weight = combo, weight
        return box

    def set_split(self, key: str, mode: str, weight: float | None = None) -> None:
        """Save ``key``'s split choice (and manual weight) and show the new shares."""
        from .. import settings as settings_mod

        if self._filling:
            return
        values = {"split": mode}
        if mode == "manual" and weight:
            values["weight"] = float(weight)
        try:
            settings_mod.update_machine(key, **values)
        except (OSError, ValueError) as exc:
            self.note.setText(f"Could not save {key}'s split: {exc}")
            return
        self._sync_window_settings()
        self.refresh()

    def _pause_widget(self, key: str, here: bool, ref, status: str, over: dict) -> QWidget:
        """The Run column: Pause holds all the work of the computer (its worker, its MD queue, its campaigns), Resume lifts what the
        status shows. The arrow has "now" and the worker's own pause, for its molecule jobs alone."""
        whole = bool(over["computer"])
        reachable = here or (ref is not None and not ref.error)
        alone = not over["paused"] and status.startswith("paused")            # the worker's own pause, which it lifts itself when asked
        whose = over["name"] or self._on.get(key, "")                          # a WSL2 instance, or a worker with a name of its own
        from ..dist import pause as P

        after = P.after_lift(key, over)
        btn = QToolButton()
        btn.setText("Resume" if whole or alone and reachable else "Pause")
        btn.setToolTip(f"Resume{' ' + whose if whose else ''}: all its work goes on{after}" if whole else
                       "Resume: its worker takes molecule jobs again" if alone and reachable else
                       f"Pause all the work of {whose or 'this computer'}: molecule jobs, its MD run queue and its campaigns. What runs finishes, and "
                       "nothing new starts; a grid gives its unstarted molecules to the other computers. One that does not answer follows "
                       "when it is back. The arrow: stop what runs at its next checkpoint, or pause its molecule jobs alone.")
        menu = QMenu(btn)
        menu.setToolTipsVisible(True)
        if alone and reachable:                                                # the rest of its work goes on: it can be paused as well
            for text, mode in (("Pause all its work", "drain"), ("Pause all its work now (what runs stops at its next checkpoint)", "now")):
                act = QAction(text, menu)
                act.triggered.connect(lambda _c=False, k=key, m=mode: self.pause_computer(k, True, m))
                menu.addAction(act)
        elif over["mode"] != "now":
            now = QAction("Stop what runs, too" + (f", also on {over['name']}" if over["name"] else "") if whole else "Pause now (what runs stops at its next checkpoint)", menu)
            now.triggered.connect(lambda _c=False, k=key: self.pause_computer(k, True, "now"))
            menu.addAction(now)
        if not over["paused"] and not alone:
            menu.addSeparator()
            for text, mode in (("Pause its molecule jobs only", "drain"), ("Pause its molecule jobs only, now", "now")):
                act = QAction(text, menu)
                act.setEnabled(reachable)
                act.triggered.connect(lambda _c=False, k=key, m=mode: self.pause(k, True, m))
                menu.addAction(act)
        elif alone and not reachable:
            menu.addSeparator()
            act = QAction("Resume its molecule jobs", menu)
            act.setEnabled(False)
            act.setToolTip("Its worker has to answer for this: Check workers")
            menu.addAction(act)
        if menu.actions():
            btn.setMenu(menu)
            btn.setPopupMode(QToolButton.ToolButtonPopupMode.MenuButtonPopup)
        if alone and reachable:
            btn.clicked.connect(lambda _c=False, k=key: self.pause(k, False))
        else:
            btn.clicked.connect(lambda _c=False, k=key, p=whole: self.pause_computer(k, not p))
        return btn

    def _status(self, ref, p, here: bool, key: str = "", over: dict | None = None) -> str:
        from ..dist import control

        if over and over["paused"]:
            return (f"paused ({over['mode']}), {'every computer' if over['every'] else 'all its work'}"
                    + (", not confirmed" if self._unconfirmed(ref, key, over) else "")
                    + (", unreachable" if ref is not None and ref.error and not here else ""))
        if here:
            st = control.read_pause()
            if st["paused"]:
                return f"paused ({st['mode']})" + (", on battery" if st["reason"] == "battery" else "")
        last, gone = self._statuses.get(key) or {}, self._worker_gone(key)
        own_last = not here and last.get("own_paused", last.get("paused"))       # this computer's own pause was read above
        if ref is None or not ref.error and gone and (last.get("event") != "stop" or here or self._since_check(last)):     # no answer, or it has ended since
            if own_last:
                return "paused (last said)"
            if last.get("paused") and not gone:
                return "resumed, not confirmed"
            if p is not None and p.address:
                return "worker (not checked)"
            return "this computer" if here else "no worker"
        if ref.error:
            return "unreachable" + (", paused (last said)" if own_last else
                                    (f", last said {last.get('updated', '')[:16]}" if last.get("updated") else ""))
        q = self._newest(ref, key)
        running, queued = len(q.get("running", [])), len(q.get("queued", []))
        pause = q.get("pause") or {}
        own = q.get("own_paused", q.get("paused"))
        state = (f"paused ({pause.get('mode', 'drain')})" if own else "resumed, not confirmed" if q.get("paused") else
                 "benchmarking" if q.get("hold") else
                 "busy" if running else "idle")
        extra = f", {queued} queued" if queued else ""
        if q.get("rejoin"):
            extra += ", waiting for its grid client after a wake"
        from .. import __version__

        version = (ref.info or {}).get("quantabench_version", "")
        mismatch = f", version {version} (here {__version__})" if version and version != __version__ else ""
        return f"{state}{extra}{mismatch}{_sensor_text((ref.info or {}).get('sensors'))}"

    def _newest(self, ref, key: str) -> dict:
        """What the worker said last about its queue: its answer to the last Check workers, with the pause from its status file when that
        one is newer (it writes the file at every change of a pause)."""
        from ..dist import pause as P

        q = dict((ref.info or {}).get("queue") or {}) if ref is not None and not ref.error else {}
        last = self._statuses.get(key) or {}
        if q and self._since_check(last):
            q.update({k: last[k] for k in ("paused", "own_paused", "pause", P.SEEN) if k in last})
        return q

    def _since_check(self, last: dict) -> bool:
        """Whether a worker has written this status file since the last Check workers began (the file tells whole seconds)."""
        with contextlib.suppress(ValueError):
            return datetime.fromisoformat(str(last.get("updated") or "")).timestamp() >= self._checked_at
        return False

    def _worker_gone(self, key: str) -> bool:
        """Whether the worker of this row is known to have ended: it has said so, or, on this computer, its process is no more."""
        from ..dist import pause as P
        from ..dist.worker import lives_here

        last = self._statuses.get(key) or {}
        return last.get("event") == "stop" or bool(last) and self._on.get(key, key) == P.key() and lives_here(last) is False

    def _unconfirmed(self, ref, key: str, over: dict) -> bool:
        """Whether something works on that computer that has not read the pause ``over`` yet: its worker, or its MD queue. What is not at
        work says nothing, and has nothing to confirm."""
        from ..dist import pause as P
        from ..md import run_queue as Q

        last, gone, on = self._statuses.get(key) or {}, self._worker_gone(key), self._on.get(key, key)
        answer = {} if on == P.key() or gone and self._since_check(last) else self._newest(ref, key)
        worker = [r for r in (answer, {} if gone else last) if r]                # what it answered, and its file
        if worker and not any(P.confirmed(r, over) for r in worker):
            return True
        queue = Q.load_state(on)
        return Q.worker_alive(on, queue) and not P.confirmed(queue, over)

    # ------------------------------------------------------------------ actions
    def pause(self, key: str, paused: bool, mode: str = "drain") -> None:
        """Pause or resume ``key``: this computer through its pause file (and its worker if one runs), another
        machine through its worker (off the GUI thread)."""
        from .. import settings as settings_mod
        from ..dist import client, control, plan, profile
        from . import workers

        me = plan.norm_name(profile.machine_name())
        if key == me:
            try:
                control.write_pause(None, paused, mode, by=f"{me} (Machines dock)")
            except OSError as exc:
                self.note.setText(f"Could not save the pause state ({exc})")
                return
            self.note.setText(("Paused this computer" + (" now: the molecules in progress stop at their next "
                                                         "checkpoint" if mode == "now" else
                                                         ": the molecules in progress finish")
                               if paused else "Resumed this computer")
                              + ". Its worker, a grid build's local share and this window's batch follow it.")
        ref = self._refs.get(key) or next((v for k, v in self._refs.items() if plan.norm_name(k) == key), None)
        if ref is None:
            try:
                ref = next((r for n, r in client.known_workers().items() if plan.norm_name(n) == key), None)
            except Exception:
                ref = None
        if ref is None:
            self.refresh()
            return
        token = settings_mod.load().dist.worker_token

        def call():
            return client.WorkerClient(ref.url, token, timeout=10.0).pause(paused, mode, by=f"{me} (Machines dock)")

        def done(q):
            if key != me:
                self.note.setText(f"{'Paused' if q.get('paused') else 'Resumed'} {key}"
                                  + (f" ({mode})" if q.get("paused") else "")
                                  + ". A grid that follows it moves its unstarted molecules to the other machines.")
            self.check_workers()

        def failed(msg):
            if key != me:
                self.note.setText(f"Could not reach {key}: {msg.splitlines()[0]} (a grid that follows it treats it as "
                                  "away after a while)")
            self.refresh()

        workers.start(workers.FunctionWorker(call), self.win, done, failed)

    def check_workers(self, note_after: str = "") -> None:
        """Ask every known worker for its status (``client.discover``, off the GUI thread); ``note_after``: the note
        to show when the answers are in."""
        if self._busy:
            return
        from ..dist import client
        from . import workers

        self._busy = True
        self.refresh_btn.setEnabled(False)
        self.note.setText("Checking workers...")
        began = float(int(time.time()))         # one that is off keeps the others' answers waiting: a pause can change meanwhile

        def done(refs):
            self._busy = False
            self.refresh_btn.setEnabled(True)
            self._refs = dict(refs or {})
            self._checked_at = began
            self.note.setText(note_after)
            self.refresh()

        def failed(msg):
            self._busy = False
            self.refresh_btn.setEnabled(True)
            self.note.setText(f"Could not check the workers: {msg.splitlines()[0]}")

        workers.start(workers.FunctionWorker(client.discover, timeout=3.0), self.win, done, failed)

    def benchmark_here(self) -> None:
        """This computer's profile with fresh throughput numbers, saved to the registry (off the GUI thread;
        closing the window stops it after the current molecule, saving nothing)."""
        if self._benching:
            return
        from ..dist import profile
        from . import workers

        self._benching = True
        self._bench_stop.clear()
        self.bench_btn.setEnabled(False)
        self.md_bench_btn.setEnabled(False)
        self.note.setText("Benchmarking this computer (a few minutes; the app stays usable, but other work "
                          "here slows the measurement down)...")

        stop = self._bench_stop           # the thread holds the event, not the panel

        def run():
            prof = profile.local_profile(bench=True, should_stop=stop.is_set)
            if stop.is_set():
                return None
            profile.save_profile(prof)
            return prof

        def done(prof):
            self._benching = False
            if self._bench_stop.is_set():
                return                    # the window is closing
            self.bench_btn.setEnabled(True)
            self.md_bench_btn.setEnabled(True)
            self.refresh()
            self.note.setText("Benchmark saved: " + _throughput(prof) if prof is not None else "Benchmark stopped")

        def failed(msg):
            self._benching = False
            if not self._bench_stop.is_set():
                self.bench_btn.setEnabled(True)
                self.md_bench_btn.setEnabled(True)
                self.note.setText(f"Benchmark failed: {msg.splitlines()[0]}")

        workers.start(workers.FunctionWorker(run), self.win, done, failed)

    def stop_benchmark(self) -> None:
        self._bench_stop.set()

    def _open_registry(self) -> None:
        from ..dist import profile

        path = profile.registry_dir()
        path.mkdir(parents=True, exist_ok=True)
        QDesktopServices.openUrl(QUrl.fromLocalFile(str(path)))

    def on_visibility(self, visible: bool) -> None:
        if visible:
            self.refresh()


class _CloseWatcher(QObject):
    """Stops a running benchmark when the main window starts closing (it waits for its threads)."""

    def __init__(self, panel: MachinesPanel, win):
        super().__init__(panel)
        self.panel = panel
        win.installEventFilter(self)

    def eventFilter(self, obj, event) -> bool:
        if event.type() == QEvent.Type.Close:
            self.panel.stop_benchmark()
        return False


def install(win) -> None:
    panel = MachinesPanel(win)
    panel._close_watcher = _CloseWatcher(panel, win)
    dock = QDockWidget("Machines", win)
    dock.setObjectName("machines")
    dock.setWidget(panel)
    win.addDockWidget(Qt.DockWidgetArea.RightDockWidgetArea, dock)
    pipeline = getattr(win, "pipeline_dock", None)
    if pipeline is not None:
        win.tabifyDockWidget(pipeline, dock)
        pipeline.raise_()
    toggle = dock.toggleViewAction()
    toggle.setText("Machines")
    toggle.setToolTip("This computer's parallel lanes, the other machines (workers), their split, budget and pause")
    for action in win.menuBar().actions():
        if action.menu() is not None and action.text().replace("&", "") == "View":
            action.menu().addAction(toggle)
            break
    dock.visibilityChanged.connect(panel.on_visibility)
    win.machines_dock = dock
    win.machines_panel = panel
    ctl = getattr(win, "computer_pause", None)
    if ctl is not None:
        ctl.changed.connect(lambda _st: panel.refresh())
        ctl.said.connect(panel.note.setText)
    if panel.md_notice_due():        # a release changed the MD benchmark: say so once, without a dialog (MD-BENCH-3)
        win.statusBar().showMessage("This computer's MD benchmark is from an older benchmark version: View > "
                                    "Machines asks whether to run it again", 20000)
