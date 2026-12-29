"""Settings dialog: compute resources, jobs (the Jobs dock's progress view), build defaults, import options, surfaces
and radii, display (energy units), controls (the keymap, ``gui.controls_page``), lookups (web lookup templates,
PubChem's cache), engines, machines (the known computers and the workers' shared settings, ``gui.settings_machines``),
folders."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QEvent, QObject, QSize, Qt, QUrl
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (
    QAbstractSpinBox,
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QFrame,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListView,
    QListWidget,
    QListWidgetItem,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QScrollArea,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from .. import resources, units
from .. import settings as settings_mod
from ..chem import engines
from .energy_widgets import EnergySpinBox


def method_keys() -> list[str]:
    """'auto' and every registered engine (plugins included), grouped by family."""
    return engines.method_keys()


def cores_line(report: resources.HardwareReport | None = None) -> str:
    """'12 cores, 24 logical' (Spartan's Jobs tab: "12 cores detected (24 logical)"), from the detection report when
    there is one ('14 cores (10 performance), 14 logical' on Apple Silicon), else from psutil."""
    if report is not None and report.physical_cores and report.logical_cores:
        return f"{report.cores_text()}, {report.logical_cores} logical"
    return f"{resources.physical_cores()} cores, {resources.logical_cores()} logical"


def method_label(key: str) -> str:
    if key == "auto":
        return "Auto (best available)"
    info = engines.all_engines()[key]
    ok, _why = engines.available(key, quick=True)     # no torch import for a menu label
    return info.label + ("" if ok else "  (not installed)")


class _WheelScrolls(QObject):
    def eventFilter(self, obj, event) -> bool:  # noqa: N802 - Qt's name
        if event.type() == QEvent.Type.Wheel and not obj.hasFocus():
            event.ignore()                  # goes on to the page
            return True
        return super().eventFilter(obj, event)


def _wheel_scrolls(page: QWidget) -> None:
    """On a page that scrolls, the mouse wheel changes a number or a choice only after a click into it. Otherwise it scrolls the
    page: a value that slipped under the pointer would be changed without anyone noticing."""
    guard = _WheelScrolls(page)
    for box in (*page.findChildren(QAbstractSpinBox), *page.findChildren(QComboBox)):
        box.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        box.installEventFilter(guard)


class SettingsDialog(QDialog):
    def __init__(self, s: settings_mod.Settings, report: resources.HardwareReport | None, parent=None):
        super().__init__(parent)
        self.setWindowTitle("QuantaBench Settings")
        self.setMinimumWidth(560)
        self.setMinimumHeight(640)   # the Engines tab: four paths, the detection report and run options
        self._closed = False
        self.s = s
        self.sections = {}                  # key -> collapsible.Section (UI-8b)
        tabs = QTabWidget()
        tabs.addTab(self._resources_tab(report), "Compute")
        tabs.addTab(self._jobs_tab(), "Jobs")
        tabs.addTab(self._build_tab(), "Build defaults")
        tabs.addTab(self._import_tab(), "Import")
        tabs.addTab(self._surfaces_tab(), "Surfaces && radii")    # "&&": a literal & (not a shortcut)
        tabs.addTab(self._display_tab(), "Display")
        tabs.addTab(self._controls_tab(parent), "Controls")
        tabs.addTab(self._lookups_tab(), "Lookups")
        tabs.addTab(self._engines_tab(), "Engines")
        tabs.addTab(self._machines_tab(), "Machines")
        tabs.addTab(self._folders_tab(), "Folders")
        self.tabs = tabs
        tabs.currentChanged.connect(self._tab_shown)
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        lay = QVBoxLayout(self)
        lay.addWidget(tabs)
        lay.addWidget(buttons)
        # the lane plan depends on the threads, the GPU and the method (Build defaults tab)
        self.lanes.currentTextChanged.connect(self._update_lane_plan)
        self.threads.valueChanged.connect(self._update_lane_plan)
        self.priority.currentIndexChanged.connect(self._update_priority)
        self.free_threads.valueChanged.connect(self._update_priority)
        self.gpu.currentIndexChanged.connect(self._update_lane_plan)
        self.gpu_index.currentIndexChanged.connect(self._update_lane_plan)
        self.method.currentIndexChanged.connect(self._update_lane_plan)
        self._update_priority()

    #: suggestions in the editable "Lane spec" box (Compute > Expert)
    LANE_PRESETS = ("1", "auto", "2", "4", "6", "gpu:1x4,cpu:5x2")
    #: the "Molecules at once" choice of a lane spec that only the Expert box shows (GPU lanes, threads per lane)
    CUSTOM_LANES = "custom"
    #: the Expert box's settings that are not this machine's lane spec, and their defaults (``ResourceSettings``)
    EXPERT_DEFAULTS = {"linalg": "auto", "dxtb_gpu": "auto"}

    def _lane_config(self):
        from ..chem.pipeline import BuildConfig

        b = self.s.build
        return BuildConfig(method=self.method.currentData() or b.refine_method, threads=self.threads.value(),
                           gpu=self.gpu.currentText(), gpu_index=int(self.gpu_index.currentData() or 0),
                           conformer_search=b.conformer_search, qm_method=b.qm_method, solvent=b.solvent,
                           priority=self.priority.currentData() or "low", free_threads=self.free_threads.value())

    def _update_priority(self, *_args) -> None:
        """The one-line explanation of the run priority, the threads' "Auto" text and the lane plan."""
        from .. import priority

        level = self.priority.currentData() or "low"
        free = self.free_threads.value()
        logical = resources.logical_cores()
        left = priority.effective_free_threads(free, level, logical)
        note = (f" At this priority {left} threads stay free." if left > free else "")
        self.priority_info.setText(priority.DESCRIPTIONS[level][0].upper() + priority.DESCRIPTIONS[level][1:] + "."
                                   + note)
        self.threads.setSpecialValueText(f"Auto ({priority.auto_thread_cap(free, level, logical)} of {logical})")
        self._update_lane_plan()

    def _update_lane_plan(self, *_args) -> None:
        """Show what the lane spec means on this machine (no torch import: uses the detection report if any)."""
        from ..dist import lanes as lanes_mod

        text = self.lanes.currentText().strip() or "1"
        self.lane_plan.setText(lanes_mod.plan_text(text, self._lane_config(), self._report,
                                                   self.s.resources.parallel_molecules))

    # ------------------------------------------------------------------ tabs
    def _section_form(self, title: str, key: str, open_: bool, info: str = "") -> tuple:
        """A folding section of a tab (UI-8b) with a form inside; its open state is remembered per machine."""
        from .collapsible import Section

        body = QWidget()
        form = QFormLayout(body)
        form.setContentsMargins(18, 2, 4, 6)
        sec = Section(title, body, key=key, info=info, open_=open_, settings_key=f"settings_dialog/{key}_open")
        self.sections[key] = sec
        return sec, form

    def _resources_tab(self, report) -> QWidget:
        """Compute (Spartan's Preferences > Jobs): this computer's cores, then threads and priority, GPU, parallel
        lanes, limits, an Expert box (the lane spec in full, GPU linear algebra, dxtb on the GPU) and this computer's
        report, each a folding section (UI-8b) with a one-line summary; the priority's explanation is behind an ⓘ.
        The lanes, the priority and the free threads are this machine's own (``Settings.lanes_for``, ``priority_for``,
        ``free_threads_for``): the same values the Machines dock edits and the job dialog starts from."""
        from .collapsible import InfoLabel, with_info

        w = QWidget()
        outer = QVBoxLayout(w)
        outer.setContentsMargins(0, 0, 0, 0)
        inner = QWidget()
        col = QVBoxLayout(inner)
        col.setSpacing(0)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.Shape.NoFrame)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        scroll.setWidget(inner)
        outer.addWidget(scroll)
        self.cores_label = QLabel(f"This computer: {cores_line(report)}")
        self.cores_label.setObjectName("compute_cores")
        self.cores_label.setContentsMargins(6, 4, 4, 6)
        self.cores_label.setToolTip("Physical cores and logical threads (two per core with SMT). CPU threads and Leave "
                                    "free count logical threads;\nthe 'auto' lane plan gives each lane a physical core, "
                                    "the fastest layout measured for batches.")
        col.addWidget(self.cores_label)
        threads_sec, form = self._section_form("Threads and priority", "compute_threads", True)
        gpu_sec, gpu_form = self._section_form("GPU", "compute_gpu", False)
        lanes_sec, lanes_form = self._section_form("Parallel lanes", "compute_lanes", True)
        limits_sec, limits_form = self._section_form("Limits", "compute_limits", False)
        expert_sec, expert_form = self._section_form(
            "Expert", "compute_expert", False,
            info="Settings most runs leave alone: this machine's lane spec in full (GPU lanes, threads per lane), "
                 "where dxtb's dense linear algebra runs on a GPU, and whether dxtb uses the GPU at all. The header "
                 "counts those that differ from the defaults.")
        r = self.s.resources
        logical = resources.logical_cores()
        self.threads = QSpinBox()
        self.threads.setRange(0, logical)
        self.threads.setSpecialValueText(f"Auto ({resources.resolve_threads(0)} of {logical})")
        self.threads.setValue(r.threads)
        self.threads.setToolTip("Threads of a run in one process. Auto: every logical thread but the ones left free")
        form.addRow("CPU threads", self.threads)
        # run priority and free threads (quantabench.priority): this machine only, the settings file is shared
        self.priority = QComboBox()
        for key, label in (("normal", "Normal"), ("low", "Low (default)"), ("background", "Background")):
            self.priority.addItem(label, key)
        self.priority.setCurrentIndex(max(0, self.priority.findData(self.s.priority_for())))
        self.priority.setToolTip("CPU and I/O priority of runs on this machine: the lanes, the programs they start\n"
                                 "(xtb, CREST, MOPAC, Psi4, also through WSL) and in-process work, never the window.\n"
                                 "Normal: as fast as possible. Low: below-normal CPU and low I/O priority, so the\n"
                                 "run gives way to what you do. Background: idle CPU and very low I/O priority, and\n"
                                 "at least a quarter of the threads (at least 2) stay free.")
        self.priority_info = InfoLabel()           # what the level does, behind the ⓘ next to it
        form.addRow("Run priority", with_info(self.priority, self.priority_info))
        self.free_threads = QSpinBox()
        self.free_threads.setRange(0, max(0, logical - 1))
        self.free_threads.setSuffix(" threads")
        self.free_threads.setValue(min(self.s.free_threads_for(), max(0, logical - 1)))
        self.free_threads.setToolTip("Logical threads left free for you, on this machine: CPU threads = Auto, the\n"
                                     "'auto' lane plan and the threads dynamic CREST threads borrow never use them.\n"
                                     "1 = all threads but one (as before). An explicit lane spec is used as given.")
        form.addRow("Leave free", self.free_threads)
        # GPU-LABEL-1: what GPU each engine can use here (the PyTorch engines through this environment's build, MD
        # through OpenMM's and LAMMPS's own processes), from the report and this machine's profile: no GPU probe
        from .. import gpu_use

        self._gpu_adapter = gpu_use.display_gpu()
        self.gpu_uses = gpu_use.local_uses(report, adapter=self._gpu_adapter, gpu_setting=r.gpu,
                                           gpu_env=getattr(r, "gpu_env", "auto"))
        self.gpu_use_labels = {}
        for use in self.gpu_uses:
            label = QLabel(use.text)
            label.setObjectName(f"gpu_use_{use.key}")
            label.setWordWrap(True)
            label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
            label.setToolTip(use.tip)
            self.gpu_use_labels[use.key] = label
            gpu_form.addRow(use.title, label)
        self.gpu = QComboBox()
        self.gpu.addItems(["auto", "on", "off"])
        self.gpu.setCurrentText(r.gpu)
        self.gpu.setToolTip("For the engines that run on PyTorch in this environment (ML potentials, dxtb):\n"
                            "auto: use the GPU when PyTorch sees one; on: require it; off: CPU only.\n"
                            "OpenMM and LAMMPS find the GPU on their own (Engines > Molecular dynamics).")
        gpu_form.addRow("PyTorch GPU", self.gpu)
        self.gpu_index = QComboBox()
        gpus = report.gpus if report else []
        for g in gpus:
            self.gpu_index.addItem(f"{g.index}: {g.name} ({g.total_memory_gb:.0f} GB, {g.backend.upper()})", g.index)
        if not gpus:                                            # why there is none (the probe may still be running)
            self.gpu_index.addItem(gpu_use.placeholder(report), 0)
        self.gpu_index.setCurrentIndex(max(0, min(r.gpu_index, self.gpu_index.count() - 1)))
        self.gpu_index.setToolTip(self.gpu_uses[0].tip)
        gpu_form.addRow("PyTorch device", self.gpu_index)
        # ENV-1: the checkout's GPU environment for ML refinements when this environment's PyTorch has no GPU
        from .. import gpu_env

        self.gpu_env = QComboBox()
        self.gpu_env.addItem("Auto (when this environment has no GPU PyTorch)", "auto")
        self.gpu_env.addItem("Off (this environment's PyTorch only)", "off")
        self.gpu_env.setCurrentIndex(max(0, self.gpu_env.findData(gpu_env.mode(r))))
        found = gpu_env.find()
        self.gpu_env.setToolTip("ML refinements (AIMNet2; dxtb only with dxtb on the GPU = on) in a helper\n"
                                "process started with the GPU environment's Python, when this environment's PyTorch\n"
                                "has no GPU; the other steps stay here. "
                                + (f"Found: {found.text()}." if found else "None found in this checkout.")
                                + "\nNot used while an MD run is on this computer's GPU.")
        gpu_form.addRow("GPU environment", self.gpu_env)
        self.mem = QDoubleSpinBox()
        self.mem.setRange(0.1, 1.0)
        self.mem.setSingleStep(0.05)
        self.mem.setValue(r.gpu_memory_fraction)
        self.mem.setToolTip("Upper limit on the share of GPU memory PyTorch may allocate")
        gpu_form.addRow("GPU memory cap", self.mem)
        self.dxtb_gpu = QComboBox()
        self.dxtb_gpu.addItems(["auto", "on", "off"])
        self.dxtb_gpu.setCurrentText(getattr(r, "dxtb_gpu", "auto") or "auto")
        self.dxtb_gpu.setToolTip("auto: dxtb (GFN1/GFN2-xTB) uses the GPU only where it has the linear algebra dxtb\n"
                                 "needs (CUDA); on AMD's Windows ROCm build and Apple GPUs it measured 5-8x slower\n"
                                 "than the CPU, so it stays on the CPU. on: use the GPU anyway; off: always the CPU.")
        self.linalg = QComboBox()
        self.linalg.addItems(["auto", "cpu", "device"])
        self.linalg.setCurrentText(getattr(r, "linalg", "auto") or "auto")
        self.linalg.setToolTip("Dense linear algebra a GPU build lacks (Cholesky on Windows ROCm, most of it on MPS):\n"
                               "auto: run just those operations on the CPU; cpu: all of them on the CPU;\n"
                               "device: never route (errors where the GPU lacks them).")
        self._report = report
        # Molecules at once: the lane specs "auto", "1" and "N" as a list; any other spec (GPU lanes, threads per lane)
        # is "Custom" and typed in the Expert box. Both edit this machine's one spec (Settings.lanes_for).
        self._syncing_lanes = False
        self.lane_count = QComboBox()
        self.lane_count.setObjectName("compute_lane_count")
        self.lane_count.addItem("Automatic (from the hardware and the method)", "auto")
        self.lane_count.addItem("One at a time (one process, all threads)", "1")
        for n in range(2, max(2, resources.physical_cores()) + 1):
            self.lane_count.addItem(f"{n} at once ({n} CPU lanes)", str(n))
        self.lane_count.addItem("Custom lane spec (Expert)", self.CUSTOM_LANES)
        self.lane_count.setToolTip("How many molecules of a batch run at once, each in its own worker process (lane).\n"
                                   "Automatic: from the cores, the GPU and the method, never more lanes than physical\n"
                                   "cores. One at a time: one process with all the threads. Custom: a lane spec typed\n"
                                   "under Expert (GPU lanes, threads per lane), up to the logical threads; hyperthreads\n"
                                   "add little for these engines. Saved for this machine only, like the Machines dock's.")
        lanes_form.addRow("Molecules at once", self.lane_count)
        self.lanes = QComboBox()
        self.lanes.setObjectName("compute_lane_spec")
        self.lanes.setEditable(True)
        self.lanes.addItems(self.LANE_PRESETS)
        self.lanes.setCurrentText(self.s.lanes_for())         # this machine's spec (the file is shared)
        self.lanes.setToolTip("Batches run in this many worker processes, each on its own molecule:\n"
                              "1 = one process with all threads; auto = from the hardware and the method;\n"
                              "N = N CPU lanes sharing the threads; or a list such as gpu:1x4,cpu:5x2\n"
                              "(1 GPU lane with 4 threads + 5 CPU lanes with 2 threads)")
        expert_form.addRow("Lane spec", self.lanes)
        expert_form.addRow("GPU linear algebra", self.linalg)
        expert_form.addRow("dxtb on the GPU", self.dxtb_gpu)
        self.lanes.currentTextChanged.connect(self._lane_spec_typed)
        self.lane_count.currentIndexChanged.connect(self._lane_count_chosen)
        self._lane_spec_typed(self.lanes.currentText())
        self.lane_plan = QLabel()
        self.lane_plan.setWordWrap(True)
        self.lane_plan.setStyleSheet("color: gray;")
        lanes_form.addRow("", self.lane_plan)
        self.speed_aware = QCheckBox("Speed-aware lanes: leave the last molecules to faster lanes")
        self.speed_aware.setChecked(bool(getattr(r, "speed_aware_lanes", True)))
        self.speed_aware.setToolTip("With lanes of different speed (a GPU lane next to CPU lanes), a slower lane does\n"
                                    "not start one of the last molecules when the faster lanes would finish all of\n"
                                    "them sooner. Off: every free lane takes the next molecule.")
        lanes_form.addRow("", self.speed_aware)
        self.dynamic_threads = QCheckBox("Dynamic CREST threads: a CREST search may use idle lanes' threads")
        self.dynamic_threads.setChecked(bool(getattr(r, "dynamic_threads", True)))
        self.dynamic_threads.setToolTip("With CREST conformers and several lanes, a CREST search started while other\n"
                                        "lanes are idle may use their threads too (in whole lanes, when that is\n"
                                        "predicted to end the batch sooner). The threads go back when the search\n"
                                        "ends; the refinement after it runs on the lane's own threads.")
        lanes_form.addRow("", self.dynamic_threads)
        self.memory_budget = QDoubleSpinBox()
        self.memory_budget.setRange(-1.0, 1024.0)
        self.memory_budget.setSingleStep(0.5)
        self.memory_budget.setDecimals(1)
        self.memory_budget.setSuffix(" GB")
        self.memory_budget.setSpecialValueText("Off (no memory guard)")
        self.memory_budget.setValue(max(-1.0, float(getattr(r, "memory_budget_gb", 0.0) or 0.0)))
        self.memory_budget.setToolTip("Memory each process (lane) may use for the dxtb steps (GFN1/GFN2-xTB refinement,\n"
                                      "xTB properties, frequencies). A step estimated to go over it takes a path with\n"
                                      "less memory (tblite polarizability, finite-difference Hessian) or is skipped with\n"
                                      "a note, instead of the process being killed for running out of memory.\n"
                                      "0 = auto (the available memory divided by the lanes, at least 1.5 GB); Off = no guard.")
        limits_form.addRow("Memory per lane", self.memory_budget)
        self.molecule_timeout = QSpinBox()
        self.molecule_timeout.setRange(0, 7 * 86400)
        self.molecule_timeout.setSingleStep(300)
        self.molecule_timeout.setSuffix(" s")
        self.molecule_timeout.setSpecialValueText("Off (no time limit)")
        self.molecule_timeout.setValue(int(round(float(getattr(r, "molecule_timeout_s", 1800.0) or 0.0))))
        self.molecule_timeout.setToolTip("Wall-clock limit per molecule in a batch. A lane still on a molecule past it is\n"
                                         "restarted; one process stops the molecule at its next checkpoint. The molecule\n"
                                         "is marked failed 'time limit (N s)' and --retry-failed redoes it. The conformer\n"
                                         "embedding gets a quarter of it and keeps the conformers it has by then.\n"
                                         "Off = no limit.")
        limits_form.addRow("Time limit per molecule", self.molecule_timeout)
        for sec in (threads_sec, gpu_sec, lanes_sec, limits_sec, expert_sec):
            col.addWidget(sec)
        if report:
            this_sec, this_form = self._section_form("This computer", "compute_hardware", False)
            info = QLabel(report.summary() + ("\n" + "\n".join(report.notes) if report.notes else ""))
            info.setWordWrap(True)
            info.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
            this_form.addRow(info)
            this_sec.set_summary(report.summary().splitlines()[0] if report.summary() else "")
            col.addWidget(this_sec)
        col.addStretch(1)
        for spin in (self.threads, self.free_threads, self.mem, self.memory_budget, self.molecule_timeout):
            spin.valueChanged.connect(self._update_compute_summaries)
        for combo in (self.priority, self.gpu, self.gpu_index, self.dxtb_gpu, self.linalg, self.gpu_env):
            combo.currentIndexChanged.connect(self._update_compute_summaries)
        self.lanes.currentTextChanged.connect(self._update_compute_summaries)
        self.speed_aware.toggled.connect(self._update_compute_summaries)
        self.dynamic_threads.toggled.connect(self._update_compute_summaries)
        self._update_compute_summaries()
        return w

    def _update_compute_summaries(self, *_args) -> None:
        """The Compute sections' one-line summaries, shown while a section is folded."""
        sec = self.sections
        threads = self.threads.specialValueText() if self.threads.value() == 0 else f"{self.threads.value()} threads"
        sec["compute_threads"].set_summary(f"{threads} · priority {self.priority.currentData()} · "
                                           f"{self.free_threads.value()} free")
        from .. import gpu_use

        sec["compute_gpu"].set_summary(f"{gpu_use.status_text(self._gpu_summary_uses(), self._gpu_adapter)} · "
                                       f"PyTorch GPU {self.gpu.currentText()}, cap {self.mem.value():.2f}")
        uses = self._gpu_summary_uses()
        sec["compute_gpu"].summary.setToolTip(gpu_use.tooltip(uses))
        self.gpu_use_labels["ml"].setText(uses[0].text)          # the GPU environment choice changes the ML line
        extras = [n for n, b in (("speed-aware", self.speed_aware), ("dynamic CREST threads", self.dynamic_threads))
                  if b.isChecked()]
        spec = self.lanes.currentText().strip() or "1"
        sec["compute_lanes"].set_summary(" · ".join([spec, *extras]))
        sec["compute_expert"].set_summary(f"lane spec {spec} · GPU linear algebra {self.linalg.currentText()} · "
                                          f"dxtb on the GPU {self.dxtb_gpu.currentText()}")
        changed = self.expert_changes()
        sec["compute_expert"].set_status(f"{len(changed)} changed" if changed else "")
        sec["compute_expert"].status.setToolTip(", ".join(changed))
        mem = self.memory_budget.specialValueText() if self.memory_budget.value() == self.memory_budget.minimum() \
            else ("auto memory" if self.memory_budget.value() == 0 else f"{self.memory_budget.value():g} GB per lane")
        limit = self.molecule_timeout.specialValueText() if self.molecule_timeout.value() == 0 \
            else f"{self.molecule_timeout.value()} s per molecule"
        sec["compute_limits"].set_summary(f"{mem} · {limit}")

    def _gpu_summary_uses(self) -> list:
        """The GPU section's lines, with the ML line as the PyTorch GPU and GPU environment choices would make it
        ("off": the CPU)."""
        from dataclasses import replace

        from .. import gpu_use

        uses = list(self.gpu_uses)
        try:
            uses[0] = gpu_use.ml_use_report(self._report, gpu_use.torch_environments(), adapter=self._gpu_adapter,
                                            gpu_setting=self.gpu.currentText(),
                                            gpu_env=self.gpu_env.currentData() or "auto")
        except Exception:  # noqa: BLE001 - only a label: keep the line the dialog opened with
            ml = uses[0]
            if self.gpu.currentText() == "off" and ml.state == "gpu":
                uses[0] = replace(ml, state="off")
            elif self.gpu.currentText() != "off" and ml.state == "off":
                uses[0] = replace(ml, state="gpu")
        return uses

    def _simple_lanes(self, spec: str) -> bool:
        """``spec`` is one of the "Molecules at once" choices ("auto", "1", "2", ...), not a custom lane spec."""
        key = spec.strip().lower() or "1"
        return key != self.CUSTOM_LANES and self.lane_count.findData(key) >= 0

    def _lane_spec_typed(self, text: str) -> None:
        """The Expert box's lane spec changed: "Molecules at once" shows the same spec, or Custom."""
        if self._syncing_lanes:
            return
        self._syncing_lanes = True
        try:
            key = text.strip().lower() or "1"
            idx = self.lane_count.findData(key if self._simple_lanes(key) else self.CUSTOM_LANES)
            self.lane_count.setCurrentIndex(idx)
        finally:
            self._syncing_lanes = False

    def _lane_count_chosen(self, *_args) -> None:
        """A "Molecules at once" choice: its spec goes into the lane spec; Custom opens the Expert box to type one."""
        if self._syncing_lanes:
            return
        key = self.lane_count.currentData()
        if key == self.CUSTOM_LANES:
            self.sections["compute_expert"].set_open(True)
            self.lanes.setFocus()
            return
        self._syncing_lanes = True
        try:
            self.lanes.setCurrentText(key)
        finally:
            self._syncing_lanes = False

    def expert_changes(self) -> list[str]:
        """The Expert box's settings that are not at their defaults, as the header counts them."""
        out = []
        spec = self.lanes.currentText().strip() or "1"
        if not self._simple_lanes(spec):
            out.append(f"lane spec {spec}")
        for name, combo, label in (("linalg", self.linalg, "GPU linear algebra"),
                                   ("dxtb_gpu", self.dxtb_gpu, "dxtb on the GPU")):
            if combo.currentText() != self.EXPERT_DEFAULTS[name]:
                out.append(f"{label} {combo.currentText()}")
        return out

    #: (value, label) of Build defaults > Ring conformers (``conformers.RING_CONFORMERS``)
    RING_CHOICES = (("normal", "Normal (the rings ETKDG and the force field give)"),
                    ("thorough", "Thorough (also twist-boats of six-membered rings)"))

    def _build_tab(self) -> QWidget:
        """Build defaults: the method, protonation and conformer settings, Spartan's Conformer Rules (ring conformers)
        and its Import Filters as build filters (water, acids, named counter-ions stripped before the largest-fragment
        rule). Every value here is a science setting (``jobs.SCIENCE_FIELDS``) except the method's label."""
        from ..chem import standardize
        from .collapsible import InfoLabel, with_info

        w = QWidget()
        outer = QVBoxLayout(w)
        form = QFormLayout()
        outer.addLayout(form)
        b = self.s.build
        self.method = QComboBox()
        methods = method_keys()
        for m in methods:
            self.method.addItem(method_label(m), m)
        self.method.setCurrentIndex(max(0, methods.index(b.refine_method) if b.refine_method in methods else 0))
        form.addRow("Refinement method", self.method)
        self.ph = QDoubleSpinBox()
        self.ph.setRange(0, 14)
        self.ph.setSingleStep(0.5)
        self.ph.setValue(b.ph)
        form.addRow("pH", self.ph)
        self.protonate = QCheckBox("Assign protonation state at this pH")
        self.protonate.setChecked(b.protonate)
        form.addRow(self.protonate)
        self.max_confs = QSpinBox()
        self.max_confs.setRange(1, 1000)
        self.max_confs.setValue(b.max_conformers)
        form.addRow("Max conformers", self.max_confs)
        self.ring_conformers = QComboBox()
        self.ring_conformers.setObjectName("build_ring_conformers")
        for key, label in self.RING_CHOICES:
            self.ring_conformers.addItem(label, key)
        self.ring_conformers.setCurrentIndex(max(0, self.ring_conformers.findData(b.ring_conformers)))
        self.ring_conformers.setToolTip(
            "Spartan's Conformer Rules for the RDKit search. Normal: the ring shapes ETKDG embeds and MMFF94s keeps\n"
            "(chairs; a twist-boat only where the embedding happens to make one). Thorough: for every saturated\n"
            "six-membered ring, the lowest conformers (Twist-boat seeds) are also held at each twist-boat and\n"
            "optimized, so twist-boat conformers of the same stereoisomer within the window join the pool (Max\n"
            "conformers still caps it). CREST makes its own.")
        form.addRow("Ring conformers", self.ring_conformers)
        self.twist_boat_seeds = QSpinBox()            # advanced: only with Thorough
        self.twist_boat_seeds.setObjectName("build_twist_boat_seeds")
        self.twist_boat_seeds.setRange(1, 1000)
        self.twist_boat_seeds.setValue(max(1, int(b.twist_boat_seeds)))
        self.twist_boat_seeds.setSuffix(" lowest conformers")
        self.twist_boat_seeds.setToolTip(
            "Thorough ring conformers: twist-boats are made from this many of the lowest force-field conformers.\n"
            "20 by default. More seeds give a larger pool and take longer: on 6 fused polycyclics (steroids, cinchona\n"
            "alkaloids) the force-field step took 2 to 3.3x as long with 20 as with 5, and the best conformer after\n"
            "the refinement was the same. Each seed costs 6 starts per ring. A science setting.")
        form.addRow("Twist-boat seeds", self.twist_boat_seeds)
        self.ring_conformers.currentIndexChanged.connect(
            lambda *_a: self.twist_boat_seeds.setEnabled(self.ring_conformers.currentData() == "thorough"))
        self.twist_boat_seeds.setEnabled(self.ring_conformers.currentData() == "thorough")
        # stored in kcal/mol (a science setting), shown in the relative-energy unit of the Display tab
        self.window = EnergySpinBox(0.5, 50, units.KCAL, units.EnergyDisplay.of(self.s).relative)
        self.window.set_stored(b.energy_window_kcal)
        self.window.setToolTip("Conformers more than this above the lowest one are dropped. Shown in the relative-energy\n"
                               "unit (Settings > Display); runs store it in kcal/mol (energy_window_kcal).")
        form.addRow("Energy window", self.window)
        self.rmsd = QDoubleSpinBox()
        self.rmsd.setRange(0.05, 3.0)
        self.rmsd.setSingleStep(0.05)
        self.rmsd.setSuffix(" Å")
        self.rmsd.setValue(b.rmsd_threshold)
        form.addRow("Duplicate RMSD", self.rmsd)
        self.fmax = QDoubleSpinBox()
        self.fmax.setDecimals(3)
        self.fmax.setRange(0.001, 0.5)
        self.fmax.setSingleStep(0.005)
        self.fmax.setSuffix(" eV/Å")
        self.fmax.setValue(b.fmax)
        form.addRow("Force convergence", self.fmax)

        # Spartan's Import Filters (water, HCl) as build filters, with named counter-ions; then the largest fragment
        box = QGroupBox("Fragments")
        box.setObjectName("build_fragments")
        fl = QVBoxLayout(box)
        self.strip_note = InfoLabel(
            "Applied to every molecule a build computes (SMILES, names, PubChem, files), before the largest-fragment "
            "rule, in this order: the fragments ticked here are removed, then <i>Keep the largest fragment</i> "
            "keeps one of the rest. Without it the rest is computed together (a hydrate's ion pair without its "
            "water). A named counter-ion is removed even where it is the larger ion (tetrabutylammonium "
            "trifluoroacetate). Science settings: stored with each run, sent to grid workers, and a run resumes only "
            "with the same ones. File &gt; Open's own filters (Settings &gt; Import) act on files first.")
        self.strip_water = QCheckBox("Strip water (hydrates)")
        self.strip_water.setChecked(b.strip_water)
        fl.addWidget(with_info(self.strip_water, self.strip_note))
        self.strip_acids = QCheckBox("Strip acids: HCl, HBr, HI, HF and other small neutral inorganic fragments")
        self.strip_acids.setChecked(b.strip_acids)
        fl.addWidget(self.strip_acids)
        fl.addWidget(QLabel("Strip these counter-ions:"))
        self.strip_list = QListWidget()
        self.strip_list.setObjectName("build_strip_counterions")
        self.strip_list.setFlow(QListView.Flow.LeftToRight)
        self.strip_list.setWrapping(True)
        self.strip_list.setResizeMode(QListView.ResizeMode.Adjust)
        fm = self.fontMetrics()
        longest = max(fm.horizontalAdvance(name) for name in standardize.NAMED_COUNTERIONS)
        self.strip_list.setGridSize(QSize(longest + 34, fm.lineSpacing() + 6))   # whole names, in columns
        self.strip_list.setFixedHeight((fm.lineSpacing() + 6) * 7 + 2 * self.strip_list.frameWidth())
        chosen = set(standardize.counterion_names(b.strip_counterions, strict=False))
        for name, smiles in standardize.NAMED_COUNTERIONS.items():
            item = QListWidgetItem(name)
            item.setData(Qt.ItemDataRole.UserRole, name)
            item.setFlags(item.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            item.setCheckState(Qt.CheckState.Checked if name in chosen else Qt.CheckState.Unchecked)
            item.setToolTip(f"{smiles} (also its neutral form)")
            self.strip_list.addItem(item)
        fl.addWidget(self.strip_list)
        self.desalt = QCheckBox("Then keep the largest fragment (removes the remaining counter-ions)")
        self.desalt.setChecked(b.keep_largest_fragment)
        fl.addWidget(self.desalt)
        self.counterion_entries = QCheckBox("Keep the counter-ions as separate entries (K-PFOS: PFOS⁻ and K⁺)")
        self.counterion_entries.setObjectName("build_counterion_entries")
        self.counterion_entries.setChecked(b.counterion_entries)
        self.counterion_entries.setToolTip(
            "Each counter-ion the build removes (an ion, or a named counter-ion; never water) becomes a molecule of\n"
            "its own in the same run: id <record>_<formula> (kpfos_K+), the record's posted fields, and\n"
            "summary.csv's counterion_of naming the records it came from. One entry per distinct ion (InChIKey).\n"
            "A science setting: stored with each run.")
        fl.addWidget(self.counterion_entries)
        self.strip_summary = QLabel()
        self.strip_summary.setWordWrap(True)
        self.strip_summary.setStyleSheet("color: gray;")
        fl.addWidget(self.strip_summary)
        outer.addWidget(box)
        outer.addStretch(1)
        for check in (self.strip_water, self.strip_acids, self.desalt, self.counterion_entries):
            check.toggled.connect(self._update_strip_summary)
        self.strip_list.itemChanged.connect(self._update_strip_summary)
        self._update_strip_summary()
        return w

    def strip_counterions(self) -> str:
        """The ticked counter-ions, as ``BuildDefaults.strip_counterions`` stores them ("potassium,sodium")."""
        from ..chem import standardize

        names = [self.strip_list.item(i).data(Qt.ItemDataRole.UserRole) for i in range(self.strip_list.count())
                 if self.strip_list.item(i).checkState() == Qt.CheckState.Checked]
        return standardize.canonical_counterions(names)

    def _update_strip_summary(self, *_args) -> None:
        from ..chem import standardize

        strip = standardize.FragmentStrip(water=self.strip_water.isChecked(), acids=self.strip_acids.isChecked(),
                                          counterions=standardize.counterion_names(self.strip_counterions()))
        then = ("then the largest fragment is kept" if self.desalt.isChecked()
                else "then the remaining fragments are computed together")
        entries = " The counter-ions removed become entries of their own." if self.counterion_entries.isChecked() else ""
        self.strip_summary.setText((f"Stripped first: {strip.label()}; {then}." if strip
                                    else f"Nothing stripped first; {then}.") + entries)

    def _import_tab(self) -> QWidget:
        """The stored choices of File > Open's Import Options dialog (``Settings.import_``), also the defaults of
        the command line's --file inputs."""
        from ..chem.import_options import ImportOptions
        from .import_options import ImportOptionsWidget

        w = QWidget()
        lay = QVBoxLayout(w)
        im = self.s.import_
        self.import_ask = QCheckBox("Show the Import Options dialog when a file has choices")
        self.import_ask.setToolTip("2D structures, data fields, several fragments or several structures of one\n"
                                   "constitution. Off: these choices are used without asking.")
        self.import_ask.setChecked(im.ask)
        self.import_form = ImportOptionsWidget(ImportOptions.from_settings(im),
                                               [f for f in (im.id_field, im.name_field) if f])
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(self.import_form)
        lay.addWidget(scroll, 1)
        from .collapsible import InfoLabel, with_info

        note = InfoLabel("<code>quantabench-cli build --file</code> uses these too; its import flags "
                         "(<code>--keep-coords</code>, <code>--filter</code>, ...) override them.")
        lay.insertWidget(0, with_info(self.import_ask, note))
        return w

    #: columns of the radii table
    RADII_COLUMNS = ("Element", "Z", "Bondi (Å)", "Spartan (Å)", "Your value (Å)")
    _OVERRIDE_COL = 4

    def _surfaces_tab(self) -> QWidget:
        """Radii set and per-element radii (Spartan's Preferences > VDW Radii), and the SASA probe radius."""
        from ase.data import chemical_symbols

        from ..chem import radii as radii_mod

        w = QWidget()
        lay = QVBoxLayout(w)
        sf = self.s.surfaces
        box = QGroupBox("Areas and volumes")
        form = QFormLayout(box)
        self.radii_set = QComboBox()
        for key in radii_mod.SETS:
            self.radii_set.addItem(radii_mod.LABELS[key], key)
        self.radii_set.setCurrentIndex(max(0, self.radii_set.findData((sf.radii_set or "bondi").lower())))
        self.radii_set.setToolTip("Radii of the atom spheres for sasa_A2, vdw_area_A2 and vdw_volume_A3.\n"
                                  "cpk_area_A2 and cpk_volume_A3 always use Spartan's default radii, so they\n"
                                  "compare with Spartan's CPK area and volume whatever is chosen here.")
        from .collapsible import InfoLabel, with_info

        self.surfaces_note = InfoLabel("Changes apply to molecules built from now on; finished runs keep their "
                                       "values. The ESP polar areas use Spartan's fixed thresholds, |V| > 75, 100 and "
                                       "125 kJ/mol.")
        form.addRow("Radii set", with_info(self.radii_set, self.surfaces_note))
        self.sasa_probe = QDoubleSpinBox()
        self.sasa_probe.setRange(0.0, 3.0)
        self.sasa_probe.setDecimals(2)
        self.sasa_probe.setSingleStep(0.1)
        self.sasa_probe.setSuffix(" Å")
        self.sasa_probe.setValue(float(sf.sasa_probe_A))
        self.sasa_probe.setToolTip("Solvent probe radius rolled over the atom spheres for sasa_A2: 1.4 Å for water.\n"
                                   "Spartan's accessible area uses 1.0 Å on its density surface, not on spheres.")
        form.addRow("SASA probe radius", self.sasa_probe)
        lay.addWidget(box)

        rbox = QGroupBox("Van der Waals radii")
        rl = QVBoxLayout(rbox)
        hint = InfoLabel("Type a radius in <i>Your value</i> to replace the set's radius for that element; "
                         "leave it blank to use the set's.")
        self.radii_filter = QLineEdit()
        self.radii_filter.setPlaceholderText("Find an element (symbol or Z)")
        self.radii_filter.textChanged.connect(self._filter_radii)
        rl.addWidget(with_info(self.radii_filter, hint))
        bondi, spartan = radii_mod.table("bondi"), radii_mod.table("spartan")
        over = radii_mod.normalize_overrides(sf.radii_overrides)
        self.radii_table = QTableWidget(len(bondi), len(self.RADII_COLUMNS))
        self.radii_table.setHorizontalHeaderLabels(list(self.RADII_COLUMNS))
        self.radii_table.verticalHeader().setVisible(False)
        self.radii_table.verticalHeader().setDefaultSectionSize(self.fontMetrics().lineSpacing() + 8)
        self._radii_loading = True
        for row, z in enumerate(sorted(bondi)):
            cells = (chemical_symbols[z], str(z), f"{bondi[z]:.4f}", f"{spartan[z]:.4f}",
                     f"{over[z]:g}" if z in over else "")
            for col, text in enumerate(cells):
                item = QTableWidgetItem(text)
                if col != self._OVERRIDE_COL:
                    item.setFlags(item.flags() & ~Qt.ItemFlag.ItemIsEditable)
                self.radii_table.setItem(row, col, item)
        self._radii_loading = False
        self.radii_table.itemChanged.connect(self._radius_edited)
        self.radii_table.resizeColumnsToContents()
        self.radii_table.horizontalHeader().setStretchLastSection(True)
        rl.addWidget(self.radii_table, 1)
        row = QHBoxLayout()
        self.radii_status = QLabel()
        row.addWidget(self.radii_status, 1)
        for text, fn in (("Reset selected", self._reset_selected_radii), ("Reset all", self._reset_all_radii)):
            btn = QPushButton(text)
            btn.clicked.connect(fn)
            row.addWidget(btn)
        rl.addLayout(row)
        lay.addWidget(rbox, 1)
        self.radii_set.currentIndexChanged.connect(self._mark_radii_set)
        self._mark_radii_set()
        return w

    @staticmethod
    def _parse_radius(text: str) -> float | None:
        try:
            r = float(text.strip().replace(",", "."))
        except ValueError:
            return None
        return r if 0 < r <= 10 else None

    def _radius_edited(self, item) -> None:
        if self._radii_loading or item.column() != self._OVERRIDE_COL:
            return
        text = item.text().strip()
        bad = bool(text) and self._parse_radius(text) is None
        item.setForeground(Qt.GlobalColor.red if bad else self.radii_table.palette().text().color())
        item.setToolTip("Not a radius in Å (0-10): ignored" if bad else "")
        self._update_radii_status()

    def _mark_radii_set(self, *_args) -> None:
        """Bold the column of the set in use."""
        active = 2 if self.radii_set.currentData() == "bondi" else 3
        for col in (2, 3):
            head = self.radii_table.horizontalHeaderItem(col)
            font = head.font()
            font.setBold(col == active)
            head.setFont(font)
        self._update_radii_status()

    def _update_radii_status(self) -> None:
        n = len(self.radii_overrides())
        name = self.radii_set.currentText()
        self.radii_status.setText(f"{name}" + (f", {n} element{'s' if n != 1 else ''} changed" if n else ""))

    def _filter_radii(self, text: str) -> None:
        t = text.strip().lower()
        for row in range(self.radii_table.rowCount()):
            sym, z = self.radii_table.item(row, 0).text().lower(), self.radii_table.item(row, 1).text()
            self.radii_table.setRowHidden(row, bool(t) and not (sym.startswith(t) or z == t))

    def _reset_selected_radii(self) -> None:
        for row in sorted({i.row() for i in self.radii_table.selectedIndexes()}):
            self.radii_table.item(row, self._OVERRIDE_COL).setText("")

    def _reset_all_radii(self) -> None:
        for row in range(self.radii_table.rowCount()):
            self.radii_table.item(row, self._OVERRIDE_COL).setText("")

    def radii_overrides(self) -> dict[str, float]:
        """``{element symbol: Å}`` of the rows with a valid value typed in *Your value*."""
        out: dict[str, float] = {}
        for row in range(self.radii_table.rowCount()):
            r = self._parse_radius(self.radii_table.item(row, self._OVERRIDE_COL).text())
            if r is not None:
                out[self.radii_table.item(row, 0).text()] = r
        return out

    def _controls_tab(self, parent) -> QWidget:
        """Settings > Controls (UI-9): the keymap's preset and the user's keys. A display setting kept on this
        computer (the window's keymap, not settings.json); MainWindow.open_settings applies it on OK."""
        from .controls_page import ControlsPage

        self.controls = ControlsPage(getattr(parent, "keymap", None), self)
        return self.controls

    def _machines_tab(self) -> QWidget:
        """Settings > Machines (SETTINGS-1; Spartan's Available Servers and Embedded Server): the known computers as
        stored, the worker addresses, how a worker listens, the shared token and the away times (``dist``; shared by
        every computer, none a science setting). This computer's row follows Compute's lanes and run priority."""
        from .settings_machines import MachinesPage

        def live() -> tuple[str, str]:
            return self.lanes.currentText().strip() or "1", self.priority.currentData() or "low"

        self.machines_page = MachinesPage(self.s, live, self)
        return self.machines_page

    def _tab_shown(self, index: int) -> None:
        if self.tabs.widget(index) is getattr(self, "machines_page", None):
            self.machines_page.refresh()          # the registry may have changed, and Compute's lanes and priority

    def show_tab(self, title: str) -> bool:
        """Bring the tab titled ``title`` ("Controls", "Display", ...) to the front; False when there is none."""
        for i in range(self.tabs.count()):
            if self.tabs.tabText(i).replace("&&", "&") == title:
                self.tabs.setCurrentIndex(i)
                return True
        return False

    def _display_tab(self) -> QWidget:
        """Energy units and number format for the GUI's tables and panels (Spartan's Preferences > Document)."""
        w = QWidget()
        lay = QVBoxLayout(w)
        shown = units.EnergyDisplay.of(self.s)
        box = QGroupBox("Energy units")
        form = QFormLayout(box)
        self.energy_unit, self.relative_unit = QComboBox(), QComboBox()
        for combo, current in ((self.energy_unit, shown.absolute), (self.relative_unit, shown.relative)):
            for key in units.UNITS:
                combo.addItem(units.LABELS[key], key)
            combo.setCurrentIndex(max(0, combo.findData(current)))
        self.energy_unit.setToolTip("Total energies: the conformer table's E, the best energy in the molecule list,\n"
                                    "the QM energy, and H and G of the thermochemistry.")
        self.relative_unit.setToolTip("Energy differences: the conformers' ΔE and the energy window, ZPE, H − E and\n"
                                      "G − E (entropy follows: J/(mol·K) with kJ/mol), and the electrostatic potential\n"
                                      "on the Surfaces panel (its colour range, legend and descriptors).")
        form.addRow("Energies", self.energy_unit)
        form.addRow("Relative energies", self.relative_unit)
        lay.addWidget(box)

        nbox = QGroupBox("Numbers")
        nform = QFormLayout(nbox)
        self.sig_digits = QSpinBox()
        self.sig_digits.setRange(0, units.MAX_DIGITS)
        self.sig_digits.setSpecialValueText("Automatic")
        self.sig_digits.setValue(shown.digits)
        self.sig_digits.setToolTip("Automatic: each energy with QuantaBench's usual precision, converted to the unit\n"
                                   "(0.01 kcal/mol is 0.01 kJ/mol, 0.0001 eV). A number: that many significant digits.")
        nform.addRow("Significant digits", self.sig_digits)
        self.number_style = QComboBox()
        for key in units.STYLES:
            self.number_style.addItem(units.STYLE_LABELS[key], key)
        self.number_style.setCurrentIndex(max(0, self.number_style.findData(shown.style)))
        self.number_style.setToolTip("Decimal: never an exponent. Scientific: always (-2.62550e+06).\n"
                                     "Automatic: decimal, with an exponent only where the decimal form would hide\n"
                                     "the value (or, with significant digits, as a spreadsheet's General format).")
        nform.addRow("Number style", self.number_style)
        self.display_preview = QLabel()
        self.display_preview.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        from .collapsible import InfoLabel, with_info

        note = InfoLabel("Display only: runs and exported files (CSV, JSON, SDF) keep their columns and units, such as "
                         "<code>rel_kcal</code> and <code>best_energy_eV</code>.")
        nform.addRow("Example", with_info(self.display_preview, note))
        lay.addWidget(nbox)
        lay.addStretch(1)
        for combo in (self.energy_unit, self.relative_unit, self.number_style):
            combo.currentIndexChanged.connect(self._update_display_preview)
        self.sig_digits.valueChanged.connect(self._update_display_preview)
        self._update_display_preview()
        return w

    def _jobs_tab(self) -> QWidget:
        """The Jobs dock's progress view (``Settings.jobs``, JOBS-PROGRESS-2): the dock's Options menu, and how long a
        run started outside this window stays listed after it ends (only here). Display only: no job changes."""
        from .. import job_progress as JP
        from .collapsible import InfoLabel, with_info
        from .job_monitor import MACHINE_BARS_LABEL, NOTIFY_LABEL, OUTSIDE_LABEL, Notifier

        js = self.s.jobs
        stale_min = JP.STALE_MIN_S / 60.0
        w = QWidget()
        lay = QVBoxLayout(w)
        box = QGroupBox("The Jobs dock")
        form = QFormLayout(box)
        self.jobs_notify = QCheckBox(NOTIFY_LABEL)
        self.jobs_notify.setChecked(bool(js.notify))
        tip = ("A desktop notification when a job in the queue ends or fails, and when a run started outside this window "
               f"ends or stalls (no update for {stale_min:.0f} minutes or more). Clicking it shows the Jobs dock.")
        if not Notifier.supported():
            tip += ("\nThis system shows no notifications from the app (no system tray); the setting is kept for when "
                    "it does.")
        self.jobs_notify.setToolTip(tip)
        form.addRow(with_info(self.jobs_notify, InfoLabel(
            "Windows' notification centre, macOS' Notification Centre or a Linux desktop's tray. A stalled run is not "
            "stopped: it may still be running on a computer that is asleep or offline, or it may have hung.")))
        self.jobs_outside = QCheckBox(OUTSIDE_LABEL)
        self.jobs_outside.setChecked(bool(js.outside_runs))
        self.jobs_outside.setToolTip("MD runs, batches, frame reruns, test-area runs and benchmarks started from a "
                                     "terminal or a script,\nand the jobs of the other computers' workers, from the "
                                     "output folder's progress records (read-only).")
        form.addRow(self.jobs_outside)
        self.jobs_outside_hours = QDoubleSpinBox()
        self.jobs_outside_hours.setRange(1.0, 24.0 * 14)
        self.jobs_outside_hours.setDecimals(0)
        self.jobs_outside_hours.setSingleStep(12.0)
        self.jobs_outside_hours.setSuffix(" h")
        self.jobs_outside_hours.setValue(float(js.outside_hours or 24.0))
        self.jobs_outside_hours.setToolTip("A run started outside that has ended or stalled stays listed this long "
                                           "after its last update; a running one always is.")
        form.addRow("Keep ended runs listed for", self.jobs_outside_hours)
        self.jobs_outside.toggled.connect(self.jobs_outside_hours.setEnabled)
        self.jobs_outside_hours.setEnabled(self.jobs_outside.isChecked())
        self.jobs_machine_bars = QCheckBox(MACHINE_BARS_LABEL)
        self.jobs_machine_bars.setChecked(bool(js.machine_bars))
        self.jobs_machine_bars.setToolTip("A Progress column in the Machines dock: one bar per computer, the mean "
                                          "progress of the jobs running there\n(the job's name when it runs one).")
        form.addRow(self.jobs_machine_bars)
        lay.addWidget(box)
        note = QLabel(f"A run counts as <b>stalled</b> when its progress record has had no update for {stale_min:.0f} "
                      "minutes (or five of its writer's update intervals, if longer), and as <b>stopped</b> when it "
                      "ran on this computer and its process is gone. Help > User guide..., chapter "
                      "<i>Running jobs</i>, explains the bars, the ETAs and the states.")
        note.setWordWrap(True)
        lay.addWidget(note)
        lay.addStretch(1)
        return w

    #: (absolute E in eV, ΔE in kcal/mol) of the Display tab's example: a PFAS-sized total energy
    PREVIEW_VALUES = (-48276.81234, 1.2345)

    def display_settings(self) -> units.EnergyDisplay:
        """What the Display tab shows now (not saved yet)."""
        return units.EnergyDisplay(settings_mod.DisplaySettings(
            energy_unit=self.energy_unit.currentData(), relative_energy_unit=self.relative_unit.currentData(),
            significant_digits=self.sig_digits.value(), number_style=self.number_style.currentData()))

    def _update_display_preview(self, *_args) -> None:
        d = self.display_settings()
        e_ev, de_kcal = self.PREVIEW_VALUES
        self.display_preview.setText(f"E = {d.with_unit(e_ev, units.EV, 'absolute', 5)}, "
                                     f"ΔE = {d.with_unit(de_kcal, units.KCAL, 'relative', 2)}")
        self.window.set_unit(d.relative)          # Build defaults' energy window follows the relative unit

    #: the molecule the Lookups tab's preview expands a template for: PFOA (its record, CAS RN and InChI)
    LOOKUP_EXAMPLE = {"name": "PFOA", "smiles": "OC(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F",
                      "ident": "335-67-1"}

    def _lookups_tab(self) -> QWidget:
        """Spartan's Preferences > URLs and Databases: the molecule list's Look up templates, PubChem's cache."""
        from .. import lookups
        from .collapsible import InfoLabel, with_info

        w = QWidget()
        lay = QVBoxLayout(w)
        lk = self.s.lookups
        box = QGroupBox("Look up in a web database (the molecule list's right-click menu)")
        bl = QVBoxLayout(box)
        tokens = ", ".join(f"<code>{p}</code> ({what})" for p, what in lookups.PLACEHOLDER_HELP.items())
        self.lookup_note = InfoLabel(
            f"Each URL may use {tokens}. The structure keys are of the record as drawn (a salt's own InChIKey); the "
            "CAS RN comes from a posted CAS field, the id or the name. A template whose value a molecule lacks is "
            "greyed out for it. Not science settings: no computed value depends on them.")
        hint = QLabel("Placeholders: " + " ".join(lookups.PLACEHOLDER_HELP))
        hint.setStyleSheet("color: gray;")
        bl.addWidget(with_info(hint, self.lookup_note))
        self.lookup_table = QTableWidget(0, 2)
        self.lookup_table.setObjectName("lookup_table")
        self.lookup_table.setHorizontalHeaderLabels(["Name", "URL template"])
        self.lookup_table.verticalHeader().setVisible(False)
        self.lookup_table.horizontalHeader().setStretchLastSection(True)
        self.lookup_table.setColumnWidth(0, 170)
        self._fill_lookups(lk.urls)
        self.lookup_table.itemChanged.connect(self._lookup_edited)
        self.lookup_table.currentCellChanged.connect(self._update_lookup_preview)
        bl.addWidget(self.lookup_table, 1)
        row = QHBoxLayout()
        self.lookup_preview = QLabel()
        self.lookup_preview.setWordWrap(True)
        self.lookup_preview.setStyleSheet("color: gray;")
        self.lookup_preview.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        row.addWidget(self.lookup_preview, 1)
        for text, fn in (("Add", self._add_lookup), ("Remove", self._remove_lookup),
                         ("Reset to defaults", self._reset_lookups)):
            btn = QPushButton(text)
            btn.clicked.connect(fn)
            row.addWidget(btn)
        bl.addLayout(row)
        lay.addWidget(box, 1)

        cbox = QGroupBox("PubChem cache")
        cf = QFormLayout(cbox)
        from ..chem import pubchem

        self.pubchem_cache = QLineEdit(lk.pubchem_cache_dir)
        self.pubchem_cache.setPlaceholderText("this computer's cache folder")
        self.pubchem_cache.setToolTip("Where PubChem's answers are kept (name lookups, quantabench-cli pubchem), so a "
                                      "rerun asks PubChem nothing twice.\nBlank: this computer's cache folder. A path "
                                      "under ~ works on every machine; keep it out of a synced folder (SQLite).")
        browse = QPushButton("...")
        browse.setFixedWidth(32)
        browse.clicked.connect(self._browse_pubchem_cache)
        crow = QHBoxLayout()
        crow.addWidget(self.pubchem_cache, 1)
        crow.addWidget(browse)
        cf.addRow("Folder", crow)
        self.pubchem_age = QDoubleSpinBox()
        self.pubchem_age.setObjectName("pubchem_max_age")
        self.pubchem_age.setRange(0, 3650)
        self.pubchem_age.setDecimals(0)
        self.pubchem_age.setSuffix(" days")
        self.pubchem_age.setSpecialValueText("No limit")
        self.pubchem_age.setValue(float(lk.pubchem_max_age_days or 0.0))
        self.pubchem_age.setToolTip("A cached answer older than this is asked again (and replaced). Offline runs "
                                    "(--offline) still use old answers. No limit: kept until deleted.")
        cf.addRow("Maximum age", self.pubchem_age)
        try:
            where = str(pubchem.default_cache_path())
        except Exception:  # noqa: BLE001 - only a label
            where = ""
        self.pubchem_where = QLabel(f"In use now: {where}" if where else "")
        self.pubchem_where.setStyleSheet("color: gray;")
        self.pubchem_where.setWordWrap(True)
        self.pubchem_where.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        cf.addRow("", self.pubchem_where)
        lay.addWidget(cbox)
        if self.lookup_table.rowCount():
            self.lookup_table.setCurrentCell(0, 1)
        self._update_lookup_preview()
        return w

    def _fill_lookups(self, entries) -> None:
        self.lookup_table.blockSignals(True)
        try:
            self.lookup_table.setRowCount(0)
            for e in entries or ():
                if isinstance(e, dict):
                    self._append_lookup(str(e.get("name") or ""), str(e.get("url") or ""))
        finally:
            self.lookup_table.blockSignals(False)
        for r in range(self.lookup_table.rowCount()):
            self._mark_lookup(r)

    def _append_lookup(self, name: str, url: str) -> int:
        r = self.lookup_table.rowCount()
        self.lookup_table.insertRow(r)
        self.lookup_table.setItem(r, 0, QTableWidgetItem(name))
        self.lookup_table.setItem(r, 1, QTableWidgetItem(url))
        return r

    def _mark_lookup(self, r: int) -> None:
        """A row whose URL is not an http(s) address is red, with the reason: it is not saved."""
        from .. import lookups

        item = self.lookup_table.item(r, 1)
        if item is None:
            return
        why = lookups.check(item.text()) if item.text().strip() else ""
        item.setForeground(Qt.GlobalColor.red if why else self.lookup_table.palette().text().color())
        item.setToolTip(f"{why}: not saved" if why else item.text())

    def _lookup_edited(self, item) -> None:
        if item.column() == 1:
            self._mark_lookup(item.row())
        self._update_lookup_preview()

    def _add_lookup(self) -> None:
        r = self._append_lookup("", "https://")
        self.lookup_table.setCurrentCell(r, 0)
        self.lookup_table.editItem(self.lookup_table.item(r, 0))

    def _remove_lookup(self) -> None:
        for r in sorted({i.row() for i in self.lookup_table.selectedIndexes()}, reverse=True):
            self.lookup_table.removeRow(r)
        self._update_lookup_preview()

    def _reset_lookups(self) -> None:
        self._fill_lookups([dict(u) for u in settings_mod.DEFAULT_LOOKUP_URLS])
        self._update_lookup_preview()

    def lookup_entries(self) -> list[dict]:
        """The table's templates as ``settings.lookups.urls`` keeps them: rows with a name and a valid URL."""
        from .. import lookups

        out = []
        for r in range(self.lookup_table.rowCount()):
            name, url = (self.lookup_table.item(r, c).text().strip() if self.lookup_table.item(r, c) else ""
                         for c in (0, 1))
            if name and not lookups.check(url):
                out.append({"name": name, "url": url})
        return out

    def _update_lookup_preview(self, *_args) -> None:
        """The selected template expanded for PFOA."""
        from .. import lookups

        r = self.lookup_table.currentRow()
        item = self.lookup_table.item(r, 1) if r >= 0 else None
        if item is None or not item.text().strip():
            self.lookup_preview.setText("")
            return
        why = lookups.check(item.text())
        if why:
            self.lookup_preview.setText(f"Not usable: {why}.")
            return
        ex = self.LOOKUP_EXAMPLE
        url, missing = lookups.expand(item.text().strip(), lookups.values_for(**ex))
        self.lookup_preview.setText(f"{ex['name']}: {url}" + (f" (no {', '.join(missing)})" if missing else ""))

    def _browse_pubchem_cache(self) -> None:
        start = self.pubchem_cache.text() or str(Path.home())
        path = QFileDialog.getExistingDirectory(self, "PubChem cache folder", str(Path(start).expanduser()))
        if path:
            self.pubchem_cache.setText(settings_mod.portable(path))

    #: (settings key, label, file-dialog title) of the external programs QuantaBench can run
    PROGRAM_FIELDS = (("xtb", "xtb", "xtb executable"), ("crest", "CREST", "crest executable"),
                      ("mopac", "MOPAC", "MOPAC executable"), ("psi4_python", "Psi4 Python", "Python with psi4"),
                      ("obabel", "Open Babel", "obabel executable (file formats QuantaBench does not read)"),
                      ("lammps", "LAMMPS", "lmp executable (MD; the Windows installer's lmp.exe has the GPU package)"),
                      ("ligpargen", "LigParGen", "ligpargen command (MD: LigParGen's force field, for comparison)"),
                      ("openmm_python", "OpenMM Python", "Python with openmm (the qb-openmm environment of "
                                                         "envs/openmm.yml: QuantaBench's second MD engine)"))
    #: (label, engines.md_engine) of Engines > Molecular dynamics > MD engine (OPENMM-1)
    MD_ENGINES = (("Automatic: OpenMM where this computer has a usable GPU, else LAMMPS", "auto"),
                  ("LAMMPS (the reference engine)", "lammps"), ("OpenMM (fast on GPUs, reduced precision)", "openmm"))
    #: (label, engines.crest_wsl_scratch) of Engines > Runs > CREST scratch through WSL (chem.wsl_scratch.MODES)
    CREST_WSL_SCRATCH = (("Automatic: /dev/shm if it has room, else WSL's disk", "auto"),
                         ("WSL's memory (/dev/shm)", "shm"), ("WSL's own disk", "disk"),
                         ("Off: the scratch folder through /mnt/c (slow)", "off"))

    def _engines_tab(self) -> QWidget:
        """Paths of external programs (blank = find automatically), scratch folder, OpenMP stack, QM memory. It scrolls: taller than
        the dialog opens, it squeezed the path fields to nothing."""
        w = QWidget()
        outside = QVBoxLayout(w)
        outside.setContentsMargins(0, 0, 0, 0)
        inner = QWidget()
        lay = QVBoxLayout(inner)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.Shape.NoFrame)
        scroll.setWidget(inner)
        outside.addWidget(scroll)
        e = self.s.engines
        box = QGroupBox("External programs")
        outer = QVBoxLayout(box)
        machine = settings_mod.this_machine()
        from .collapsible import InfoButton

        hint_text = ("Leave blank to search PATH and the usual conda/mamba environments.<br>"
                     "On Windows, <code>wsl:/full/path/to/crest</code> runs a Linux build inside WSL.<br>"
                     f"Paths are saved for this machine (<code>{machine}</code>) only: the settings file is shared "
                     "by every machine.")
        hint_row = QHBoxLayout()
        short = QLabel(f"Blank = found automatically. Saved for <code>{machine}</code> only.")
        short.setStyleSheet("color: gray;")
        hint_row.addWidget(short, 1)
        self.engines_info = InfoButton(text=hint_text)
        hint_row.addWidget(self.engines_info)
        outer.addLayout(hint_row)
        form = QFormLayout()
        outer.addLayout(form)
        self.program_paths: dict[str, QLineEdit] = {}
        current = self.s.engine_paths_for()            # this machine's paths, else the shared defaults
        for key, label, title in self.PROGRAM_FIELDS:
            path, scope = current.get(key, ("", ""))
            edit = QLineEdit(path)
            edit.setPlaceholderText("automatic")
            if scope == "all machines":
                edit.setToolTip("From the default of every machine (engines.paths); a change is saved for this "
                                "machine only")
            browse = QPushButton("...")
            browse.setFixedWidth(32)
            browse.clicked.connect(lambda _c=False, ed=edit, t=title: self._browse_program(ed, t))
            row = QHBoxLayout()
            row.addWidget(edit, 1)
            row.addWidget(browse)
            form.addRow(label, row)
            self.program_paths[key] = edit
        self.program_report = QPlainTextEdit()      # a fixed-height box: long paths scroll instead of resizing
        self.program_report.setReadOnly(True)
        self.program_report.setFixedHeight(self.fontMetrics().lineSpacing() * 5 + 12)
        self.program_report.setPlaceholderText("Press Detect now to see which programs QuantaBench finds.")
        detect = QPushButton("Detect now")
        detect.clicked.connect(self._detect_programs)
        outer.addWidget(detect)
        outer.addWidget(self.program_report)
        lay.addWidget(box)

        run = QGroupBox("Runs")
        rf = QFormLayout(run)
        self.scratch = QLineEdit(e.scratch_dir)
        self.scratch.setPlaceholderText("system temp folder / QuantaBench")
        rf.addRow("Scratch folder", self.scratch)
        self.keep_scratch = QCheckBox("Keep job folders (for debugging: also turns the scratch clean-up off)")
        self.keep_scratch.setToolTip("Normally a job's folder is deleted when it succeeds, a failed job keeps only its "
                                     "inputs and logs, and every run cleans what killed or crashed runs left "
                                     "(quantabench-cli scratch)")
        self.keep_scratch.setChecked(e.keep_scratch)
        rf.addRow(self.keep_scratch)
        self.stacksize = QLineEdit(e.omp_stacksize)
        self.stacksize.setToolTip("OMP_STACKSIZE for xtb, CREST, MOPAC and Psi4 (reserves address space per thread)")
        rf.addRow("OpenMP stack size", self.stacksize)
        self.qm_memory = QDoubleSpinBox()
        self.qm_memory.setRange(0.5, 512)
        self.qm_memory.setSuffix(" GB")
        self.qm_memory.setValue(e.qm_memory_gb)
        rf.addRow("Psi4 memory per job", self.qm_memory)
        self.ext_timeout = QDoubleSpinBox()
        self.ext_timeout.setRange(0, 7 * 24 * 3600)
        self.ext_timeout.setDecimals(0)
        self.ext_timeout.setSuffix(" s")
        self.ext_timeout.setSpecialValueText("No limit")
        self.ext_timeout.setValue(e.timeout_s)
        rf.addRow("Time limit per run", self.ext_timeout)
        self.crest_wsl_scratch = QComboBox()       # chem.wsl_scratch (CREST-SCRATCH-1)
        for label, key in self.CREST_WSL_SCRATCH:
            self.crest_wsl_scratch.addItem(label, key)
        self.crest_wsl_scratch.setCurrentIndex(
            max(0, self.crest_wsl_scratch.findData(str(e.crest_wsl_scratch or "auto").strip().lower())))
        self.crest_wsl_scratch.setToolTip(
            "Windows, CREST as a wsl: path: the folder CREST runs in. Inside WSL, its many files never cross to the "
            "Windows disk; only the conformers and summaries come back, and the folder is removed afterwards. "
            "Automatic takes /dev/shm (WSL's memory) when it has engines.crest_wsl_shm_min_gb (default 2 GB) free "
            "plus twice the job's expected size, else WSL's own disk. Off runs it in the scratch folder above "
            "through /mnt/c, as before (slow, heavy disk writes). Native CREST (Linux, macOS) is not affected.")
        rf.addRow("CREST scratch through WSL", self.crest_wsl_scratch)
        lay.addWidget(run)

        md = QGroupBox("Molecular dynamics")
        mf = QFormLayout(md)
        self.md_engine = QComboBox()
        self.md_engine.setObjectName("md_engine")
        for label, key in self.MD_ENGINES:
            self.md_engine.addItem(label, key)
        self._md_engine_was = self.s.md_engine_for()
        self.md_engine.setCurrentIndex(max(0, self.md_engine.findData(self._md_engine_was)))
        from ..md.liquid import ENGINE_NOTE

        self.md_engine.setToolTip("The engine new liquid-slab folders are written for on this computer (quantabench-cli "
                                  "md liquid-slab; md run --engine switches a folder that has not started). Saved for "
                                  f"{machine} only. " + ENGINE_NOTE)
        mf.addRow("MD engine", self.md_engine)
        where = QLabel(f"Saved for <code>{machine}</code> only.")
        where.setStyleSheet("color: gray;")
        mf.addRow(where)
        note = QLabel(ENGINE_NOTE)
        note.setObjectName("md_engine_note")
        note.setWordWrap(True)
        note.setStyleSheet("color: gray;")
        mf.addRow(note)
        lay.addWidget(md)
        lay.addStretch(1)
        _wheel_scrolls(inner)
        return w

    def _browse_program(self, edit: QLineEdit, title: str) -> None:
        start = edit.text() if edit.text() and not edit.text().startswith("wsl:") else str(Path.home())
        path, _ = QFileDialog.getOpenFileName(self, title, str(Path(start).expanduser()))
        if path:
            edit.setText(settings_mod.portable(path))

    def _detect_programs(self) -> None:
        """Check the paths typed here (not saved yet), or search automatically for blank ones; off the GUI thread."""
        from ..chem import external

        typed = {k: ed.text().strip() for k, ed in self.program_paths.items()}

        def detect():
            rows = []
            for name in ("xtb", "crest", "mopac", "obabel", "lammps", "ligpargen"):
                if typed.get(name):
                    info = external.inspect_path(name, typed[name])
                    rows.append((name, info, "typed path does not exist" if info is None else ""))
                else:
                    rows.append((name, external.find_program(name, refresh=True), ""))
            py = typed.get("psi4_python") or external.find_python_with("psi4", "psi4_python") or ""
            version = external.python_module_version(py, "psi4") if py else None
            from ..md import openmm_engine as OE

            omm = OE.probe_platforms(typed.get("openmm_python") or None)
            return rows, py, version, omm

        def done(result):
            if self._closed:
                return                    # the dialog was closed while detection ran: drop the result
            rows, py, version, omm = result
            lines = [f"{n}: " + (f"{i.version or 'version ?'} at {i.path} ({i.source})" if i
                                 else (why or "not found")) for n, i, why in rows]
            lines.append("Psi4: " + (f"{version} via {py}" if version else
                                     (f"{py} cannot import psi4" if py else "not found")))
            if omm.get("error"):
                lines.append(f"OpenMM: {omm['error']}")
            else:
                plats = ", ".join(f"{p['name']} ({'/'.join(p['precisions'])})" for p in omm.get("platforms", [])
                                  if p.get("precisions") and p["name"] != "Reference")
                lines.append(f"OpenMM: {omm.get('version')} via {omm.get('python')}: {plats}")
            self.program_report.setPlainText("\n".join(lines))

        def failed(msg):
            if not self._closed:
                self.program_report.setPlainText(msg.splitlines()[0])

        self.program_report.setPlainText("Searching...")
        from . import workers

        # The main window owns the thread (it waits for its workers before closing), so closing this dialog
        # never blocks on a slow probe (a WSL start) and no QThread is destroyed while running.
        owner = self.parent() if self.parent() is not None else self
        workers.start(workers.FunctionWorker(detect), owner, done, failed)

    def done(self, result: int) -> None:
        self._closed = True
        super().done(result)

    def _folders_tab(self) -> QWidget:
        w = QWidget()
        lay = QVBoxLayout(w)
        out_box = QGroupBox("Output folder")
        ol = QHBoxLayout(out_box)
        self.output = QLineEdit(self.s.output_dir)
        self.output.setPlaceholderText(str(settings_mod.Settings().output_path()))
        browse = QPushButton("Browse...")
        browse.clicked.connect(self._browse_output)
        ol.addWidget(self.output)
        ol.addWidget(browse)
        lay.addWidget(out_box)

        set_box = QGroupBox("Settings folder")
        sl = QVBoxLayout(set_box)
        from .collapsible import InfoLabel, with_info

        info = InfoLabel("Where settings.json lives. Pick a folder inside SyncThing (for example "
                         "~/SyncThing/QuantaBench/Settings) to share settings between computers.")
        self.settings_label = QLabel()
        self.settings_label.setWordWrap(True)
        sl.addWidget(with_info(self.settings_label, info))
        row = QHBoxLayout()
        for text, fn in (("Change...", self._change_settings_dir), ("Use default", self._default_settings_dir),
                         ("Open folder", lambda: QDesktopServices.openUrl(
                             QUrl.fromLocalFile(str(settings_mod.settings_dir()))))):
            btn = QPushButton(text)
            btn.clicked.connect(fn)
            row.addWidget(btn)
        sl.addLayout(row)
        lay.addWidget(set_box)
        lay.addStretch(1)
        self._refresh_settings_label()
        return w

    # ------------------------------------------------------------------ actions
    def _browse_output(self) -> None:
        start = self.output.text() or str(settings_mod.Settings().output_path())
        path = QFileDialog.getExistingDirectory(self, "Output folder", str(Path(start).expanduser()))
        if path:
            self.output.setText(settings_mod.portable(path))

    def _refresh_settings_label(self) -> None:
        cur = settings_mod.settings_dir()
        tag = "  (default)" if cur == settings_mod.default_settings_dir() else ""
        self.settings_label.setText(f"<b>Current:</b> {cur}{tag}")

    def _change_settings_dir(self) -> None:
        path = QFileDialog.getExistingDirectory(self, "Settings folder", str(settings_mod.settings_dir()))
        if path:
            self._apply_settings_dir(path)

    def _default_settings_dir(self) -> None:
        self._apply_settings_dir(None)

    def _apply_settings_dir(self, path) -> None:
        try:
            new = settings_mod.set_settings_dir(path)
        except OSError as exc:
            QMessageBox.warning(self, "Settings folder", f"Could not change the settings folder:\n{exc}")
            return
        self._refresh_settings_label()
        QMessageBox.information(self, "Settings folder", f"Settings now live in:\n{new}\n\n"
                                "Settings already in that folder are used from now on.")

    #: the per-machine values the Compute tab sets (``settings.MACHINE_VALUE_FIELDS``)
    MACHINE_FIELDS = tuple(settings_mod.MACHINE_VALUE_FIELDS[k] for k in ("priority", "free_threads", "lanes"))

    @classmethod
    def _machine_values(cls, s: settings_mod.Settings) -> dict[str, list]:
        """This machine's entries of the per-machine tables the Compute tab sets ("section.field" -> entries)."""
        key = settings_mod.this_machine()
        out = {}
        for name in cls.MACHINE_FIELDS:
            sec, _, attr = name.partition(".")
            table = getattr(getattr(s, sec), attr)
            out[name] = [v for k, v in table.items() if settings_mod.machine_key(k) == key]
        return out

    def result_settings(self) -> settings_mod.Settings:
        s = self.s
        s.resources.threads = self.threads.value()
        s.resources.gpu = self.gpu.currentText()
        s.resources.gpu_index = int(self.gpu_index.currentData() or 0)
        s.resources.gpu_memory_fraction = self.mem.value()
        s.resources.dxtb_gpu = self.dxtb_gpu.currentText()
        s.resources.gpu_env = self.gpu_env.currentData() or "auto"
        s.resources.linalg = self.linalg.currentText()
        s.resources.speed_aware_lanes = self.speed_aware.isChecked()
        s.resources.dynamic_threads = self.dynamic_threads.isChecked()
        budget = float(self.memory_budget.value())
        s.resources.memory_budget_gb = -1.0 if budget < 0 else budget       # below 0 is off
        s.resources.molecule_timeout_s = float(self.molecule_timeout.value())
        before = self._machine_values(s)
        s.set_priority_for(self.priority.currentData() or "low")   # this machine only, as the lanes below
        s.set_free_threads_for(self.free_threads.value())
        from ..dist import lanes as lanes_mod

        lanes = self.lanes.currentText().strip().lower() or "1"
        # a malformed spec keeps the previous one (the plan line says why); an unchanged one is not written, so a
        # change the Machines dock saved while this dialog was open stands (settings.save merges entry by entry)
        if not lanes_mod.spec_error(lanes) and lanes != s.lanes_for():
            s.set_lanes_for(lanes)                # this machine only: other machines keep their own spec
        # stamped like the Machines dock's changes (settings.update_machine), so a SyncThing conflict copy holding an
        # older value for this machine does not win over this change when the settings are next loaded
        changed = [f for f, v in self._machine_values(s).items() if before[f] != v]
        if changed:
            s.stamp_machine(None, changed)
        js = s.jobs
        js.notify = self.jobs_notify.isChecked()
        js.outside_runs = self.jobs_outside.isChecked()
        js.outside_hours = float(self.jobs_outside_hours.value())
        js.machine_bars = self.jobs_machine_bars.isChecked()
        b = s.build
        b.refine_method = self.method.currentData()
        b.ph = self.ph.value()
        b.protonate = self.protonate.isChecked()
        b.keep_largest_fragment = self.desalt.isChecked()
        b.strip_water = self.strip_water.isChecked()
        b.strip_acids = self.strip_acids.isChecked()
        b.strip_counterions = self.strip_counterions()
        b.counterion_entries = self.counterion_entries.isChecked()
        b.max_conformers = self.max_confs.value()
        b.ring_conformers = self.ring_conformers.currentData() or "normal"
        b.twist_boat_seeds = self.twist_boat_seeds.value()
        b.energy_window_kcal = self.window.stored()
        b.rmsd_threshold = self.rmsd.value()
        b.fmax = self.fmax.value()
        self.import_form.options().to_settings(s)
        s.import_.ask = self.import_ask.isChecked()
        sf = s.surfaces
        sf.radii_set = self.radii_set.currentData() or "bondi"
        sf.radii_overrides = self.radii_overrides()
        sf.sasa_probe_A = self.sasa_probe.value()
        d = s.display
        d.energy_unit = self.energy_unit.currentData()
        d.relative_energy_unit = self.relative_unit.currentData()
        d.significant_digits = self.sig_digits.value()
        d.number_style = self.number_style.currentData()
        lk = s.lookups
        lk.urls = self.lookup_entries()
        lk.pubchem_cache_dir = self.pubchem_cache.text().strip()
        lk.pubchem_max_age_days = float(self.pubchem_age.value())
        s.output_dir = self.output.text().strip()
        self.machines_page.apply_to(s)            # dist's shared values: nothing per machine, nothing stamped
        e = s.engines
        for key, ed in self.program_paths.items():   # this machine only: other machines keep their own paths
            s.set_engine_path_for(key, ed.text().strip())
        e.scratch_dir = self.scratch.text().strip()
        e.keep_scratch = self.keep_scratch.isChecked()
        e.omp_stacksize = self.stacksize.text().strip() or "4G"
        e.qm_memory_gb = self.qm_memory.value()
        e.timeout_s = self.ext_timeout.value()
        e.crest_wsl_scratch = self.crest_wsl_scratch.currentData() or "auto"
        chosen = self.md_engine.currentData() or "auto"
        if chosen != self._md_engine_was:                  # this computer only (Brandon, 2026-11-24)
            s.set_md_engine_for(chosen)
            s.stamp_machine(None, ["engines.machine_md_engine"])
        return s
