"""Main window.

The structure views are the center of attention: a splitter with a 2D depiction (RDKit, left, narrower) and the 3D
viewer (PyVista), and under them the playback bar that steps through the selected molecule's conformers
(``gui.playback``). Both views hold the same :class:`~quantabench.gui.selection.SelectionModel`, so an atom picked in
either one is highlighted in both, and the measurement for the last 2-4 picked atoms is shown in the status bar.

Around the views, the activity bar on the left switches between task workspaces (``gui.workspaces``, UI-1): Build
(molecule list, the Model Kit, Appearance, the 2D sketcher), Calculate (the pipeline: select a stage to edit its parameters and see
its status for the selected molecule; the Machines dock), Simulate (the MD stepper, ``gui.simulate_panel``), Analyze (the molecules x properties table and its
plot, conformers, spectra, surfaces) and Library (run folders). A workspace only arranges the docks; every dock
exists once and keeps its state, and each workspace remembers how the user arranged it. The status bar shows the
molecule count, the shown molecule and conformer, the CPU threads and the GPU (with the memory in use while a GPU
engine runs).
"""

from __future__ import annotations

import html
import os
import sys
import threading
from pathlib import Path

from PySide6.QtCore import QSettings, Qt, QTimer, QUrl, Signal
from PySide6.QtGui import QActionGroup, QDesktopServices
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QDockWidget,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QMainWindow,
    QMessageBox,
    QPlainTextEdit,
    QProgressBar,
    QPushButton,
    QSpinBox,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QToolBar,
    QVBoxLayout,
    QWidget,
)

from .. import __version__, resources, units
from .. import settings as settings_mod
from ..chem import engines, export, jobs, solvents
from ..chem import inputs as inputs_mod
from ..chem import method_guide as guide
from ..chem.pipeline import (
    SOLVATION_CHOICES,
    SOLVATION_HELP,
    SOLVATION_LABELS,
    BuildConfig,
    MoleculeResult,
    fallback_count,
)
from . import fit, molecule_list, workers
from . import keymap as keymap_mod
from . import workspaces as workspaces_mod
from .energy_widgets import EnergySpinBox
from .molecule_list import (
    STATUS_FILTERS,
    STATUS_ICON,
    MoleculeListView,
    MoleculeRow,
    MoleculeTableModel,
    ResultStore,
)
from .playback import PlaybackBar
from .selection import SelectionModel
from .settings_dialog import SettingsDialog, method_keys, method_label
from .viewer2d import MoleculeViewer2D
from .viewer3d import COLOR_MODES, LABEL_MODES, STYLES, MoleculeViewer3D

#: The 3D view's mouse modes: (mode, text, tip). Their actions are named ``view.mode_<mode>``; their keys are in
#: ``gui.keymap`` (Settings > Controls).
MODE_ACTIONS = (("rotate", "Rotate", "Drag rotates the view (click selects, Ctrl+click adds)"),
                ("select", "Select", "Drag draws a selection box"),
                ("move", "Move", "Drag on a molecule rotates it rigidly, Shift+drag slides it "
                                 "(press on a selected atom to move only the selection)"),
                ("build", "Build", "Model Kit: click a free valence (stub) to attach the chosen atom or fragment, "
                                   "an atom to replace it; drag rotates, Ctrl+click selects"))
BATCHED_CHOICES = (("auto", "Auto (batched on a GPU)"), ("on", "Always batched"), ("off", "One at a time (ASE)"))

STAGES = [
    ("input", "Input", "Structure source"),
    ("prepare", "Standardize && protonate", "Largest fragment, neutral parent, charge state at pH"),
    ("conformers", "Conformer search", "ETKDGv3 embedding + MMFF94s, or CREST metadynamics (xtb); pruning"),
    ("refine", "Refinement", "Re-optimize the lowest conformers with an ML potential, xTB, tblite or MOPAC, "
                             "optionally in an implicit solvent"),
    ("rank", "Conformer ranking", "Which level orders the refined conformers: the lowest, the window and the "
                                  "Boltzmann weights every descriptor follows (single points at the refined "
                                  "geometries)"),
    ("properties", "Properties", "Boltzmann weights, descriptors, the engine's charges/dipole/polarizability, "
                                 "frequencies"),
    ("qm", "QM (DFT)", "Psi4 single points or optimizations of the lowest conformers: properties, polarizability, "
                       "density/ESP cubes, frequencies"),
    ("export", "Export", "Files written for every molecule"),
]
QM_FUNCTIONALS = ("wb97x-d", "b3lyp-d3bj", "pbe0-d3bj", "r2scan", "m06-2x", "hf")
QM_BASES = ("def2-svp", "def2-svpd", "def2-tzvp", "6-31g*", "6-31+g*", "6-311+g**", "aug-cc-pvdz")
MEASURE_TIP = "Click 2 atoms for a distance, 3 for an angle, 4 for a dihedral (Ctrl+click adds atoms)"
VIEW_WIDTH = 520          # points the 2D/3D view gets first (default_dock_sizes); the docks' own least width goes before it
LOG_LINES = 5000          # Log view's line cap (see _build_bottom_dock)
CREST_METHODS = (("gfn2", "GFN2-xTB"), ("gfnff", "GFN-FF (fast, large molecules)"),
                 ("gfn2//gfnff", "GFN2-xTB // GFN-FF (needs xtb)"), ("gfn1", "GFN1-xTB"))
OPTIMIZERS = (("lbfgs", "L-BFGS (ASE)"), ("fire", "FIRE (ASE)"),
              ("native", "Engine's own optimizer (xtb, MOPAC; else L-BFGS)"))
CONFORMER_SEARCHES = (("rdkit", "RDKit ETKDGv3 + MMFF94s"), ("crest", "CREST iMTD-GC"),
                      ("auto", "Auto: CREST for flexible neutral molecules"))


def _window_settings() -> QSettings:
    """Window geometry and dock layout (the registry on Windows). ``QUANTABENCH_WINDOW_STATE`` points it at
    an INI file instead, so the tests never overwrite the user's own layout."""
    ini = os.environ.get("QUANTABENCH_WINDOW_STATE")
    if ini:
        return QSettings(ini, QSettings.Format.IniFormat)
    return QSettings("QuantaBench", "QuantaBench")


def _solvent_tooltip(sv: solvents.Solvent) -> str:
    """What each engine family uses for this solvent (the Solvent box's item tooltip)."""
    parts = [f"ALPB/GBSA (xtb, tblite, CREST): {sv.alpb}" if sv.alpb else "ALPB/GBSA: no parameters (gas phase)",
             f"COSMO (MOPAC) and CPCM (tblite): ε = {sv.epsilon:g}",
             f"PCM (Psi4): {sv.pcm}" if sv.pcm else "PCM (Psi4): not in PCMSolver, the QM stage runs in the gas phase"]
    return f"{sv.label}: " + "; ".join(parts) + ". dxtb, AIMNet2 and MMFF94s run in the gas phase."


#: the playback bar's Molecules mode: a row that is not built says why
_STATUS_WORD = {"pending": "not built", "failed": "failed", "cancelled": "cancelled"}


def _built(res) -> bool:
    """A result the views can show: built, with its molecule and at least one conformer."""
    return res is not None and res.status == "ok" and res.mol is not None and bool(res.conformers)


def _then(first, then):
    """``then(first())``: inputs read on the worker thread, then changed (``MainWindow.prepare_run``'s transform)."""
    return then(first())


def _probe_program_versions(names) -> list[str]:
    """Worker side of ``MainWindow._probe_programs``: probe and cache the versions, and g-xTB's start check."""
    from ..chem import eng_gxtb, external

    probed = external.probe_versions(names)
    if "gxtb" in probed:
        eng_gxtb.available()
    return probed


class MainWindow(QMainWindow):
    #: The selected molecule changed, or its results did (MoleculeResult, or None when not built).
    #: Panels (spectra, surfaces) listen to this instead of reaching into the molecule list.
    resultChanged = Signal(object)
    #: Settings > Display changed (a ``units.EnergyDisplay``): panels showing energies redraw them.
    displayChanged = Signal(object)
    #: A molecule's result arrived (MoleculeResult): a batch finished it, it was imported, or it was read from its
    #: folder. The Table dock keeps its summary and descriptor values (``gui.table_panel``).
    moleculeResult = Signal(object)
    #: File > Open run folder listed a run folder (its Path): the Table dock reads its summary and descriptor tables.
    runFolderOpened = Signal(object)
    #: The 3D view's mouse mode changed ("rotate", "select", "move", "build"); the Model Kit opens an edit on "build".
    viewModeChanged = Signal(str)

    def __init__(self, s: settings_mod.Settings):
        # No program version probe on the GUI thread while the window is built (ENG-3): a program whose version is not
        # in the cache on disk yet (the first start, a new or updated program) is probed in a worker, and the engine
        # lists are relabelled then (_probe_programs).
        from ..chem import external

        with external.deferred_probes():
            self._init_window(s)
        QTimer.singleShot(60, self._probe_programs)

    def _init_window(self, s: settings_mod.Settings) -> None:
        super().__init__()
        self.s = s
        self.report: resources.HardwareReport | None = None
        # The list holds light rows (molecule_list.MoleculeRow); full results are read from their folders on
        # selection and only the last few stay in memory (ResultStore), so 14,000 molecules fit (SCALE-1).
        self.model = MoleculeTableModel(self, display=s)
        self.results = ResultStore(self.model)
        self.running: dict[str, str] = {}
        self.worker = None
        self.last_run_dir: Path | None = None
        self.run_folder: Path | None = None    # the run folder the list was opened from (File > Open run folder)
        self._batch_dir: Path | None = None    # run folder of the batch now running (job table), if any
        self._batch_ids: list[str] = []
        self._loading: str | None = None       # molecule whose result is being read (one read at a time)
        self._wanted: str | None = None        # molecule to read next
        self._shown_res: MoleculeResult | None = None   # built result in the views
        self._closing = False
        self._probe_cancel = threading.Event()   # stops the hardware probe's child process (closeEvent)
        self._quit_pending = False         # close() asked while workers run: closes when they finish
        self.closed = False
        self.setWindowTitle(f"QuantaBench {__version__}")
        screen = self.screen()
        self.resize(fit.first_size(screen.availableGeometry() if screen is not None else None))

        self.surface_dialog = None
        self._shown_key = None            # (molecule id, built result or None) in the views; see _views_key
        self._surface_preview = False     # the 3D view shows the Surface Builder's system, not the molecule
        self.shown_mol = None             # the RDKit molecule in the views, whose atom numbers the selection holds
        self._structure: tuple = ("", None)     # (name, charges) of a molecule ``show_structure`` brought into the views
        self.selection = SelectionModel(self)
        # Every action's keys (UI-9): the keymap kept per computer in the window settings (Settings > Controls)
        self.keymap = keymap_mod.Keymap(self, _window_settings())
        self.viewer = MoleculeViewer3D(self, selection=self.selection)
        self.viewer2d = MoleculeViewer2D(self, selection=self.selection)
        self.splitter = QSplitter(Qt.Orientation.Horizontal)
        self.splitter.setObjectName("views")
        self.splitter.addWidget(self.viewer2d)
        self.splitter.addWidget(self.viewer)
        self.splitter.setStretchFactor(0, 1)
        self.splitter.setStretchFactor(1, 2)
        self.splitter.setSizes([380, 620])
        self.splitter.setCollapsible(1, False)
        self.playback = PlaybackBar(self, kind="Conformer")
        self.playback.indexChanged.connect(self._on_playback_index)
        self.playback.modeChanged.connect(self._on_playback_mode)
        center = QWidget()
        center.setObjectName("center")
        center.setMinimumWidth(320)            # where the window gets narrow, the docks give way before the view is a strip
        center_lay = QVBoxLayout(center)
        center_lay.setContentsMargins(0, 0, 0, 0)
        center_lay.setSpacing(0)
        center_lay.addWidget(self.splitter, 1)
        center_lay.addWidget(self.playback)
        self.setCentralWidget(center)
        # The Pipeline widgets hold settings only once _load_stage_values has filled them: until then, storing
        # them (current_config, e.g. from a panel built during start-up) would write their minimums into the
        # settings, and closing the window would save those (pH 0, 1 conformer, 1 K).
        self._stage_loaded = False
        self._build_molecule_dock()
        self._build_pipeline_dock()
        self._build_bottom_dock()
        self._build_toolbar_and_menus()
        self._build_appearance_dock()
        self._build_workspace_docks()
        self._build_statusbar()
        self._load_stage_values()
        self._install_panels()
        self.workspaces = workspaces_mod.WorkspaceManager(self)
        self._build_workspace_menu()
        from . import menu_order

        menu_order.arrange(self)                   # after everything that adds an entry (UI-11)
        self._restore_window()
        QTimer.singleShot(50, self._detect_hardware)

    # ================================================================== UI construction
    def _install_panels(self) -> None:
        """Optional analysis panels; one that fails to load is logged and skipped."""
        from . import (
            campaigns_panel,
            clean_up,
            clipboard,
            computer_pause,
            finder_dialog,
            forcefield_panel,
            help_search,
            import_action,
            job_monitor,
            machine_monitor,
            machines_panel,
            model_kit,
            plot_panel,
            popout,
            project_actions,
            results_fold,
            review_panel,
            run_queue_panel,
            simulate_panel,
            sketcher_dock,
            spectra_panel,
            surface_panel,
            table_panel,
            update_action,
            user_guide_window,
        )

        for panel in (spectra_panel, surface_panel, table_panel, plot_panel, project_actions, import_action,
                      computer_pause, machines_panel, machine_monitor, job_monitor, simulate_panel, run_queue_panel, campaigns_panel, forcefield_panel,
                      update_action,
                      help_search, finder_dialog, user_guide_window, clipboard, sketcher_dock, model_kit, clean_up, review_panel,
                      results_fold, popout):
            try:
                panel.install(self)
            except Exception as exc:  # a broken panel must not stop the app from starting
                self.log(f"{panel.__name__.rsplit('.', 1)[-1]} unavailable: {type(exc).__name__}: {exc}")
        edit = next((a.menu() for a in self.menuBar().actions()
                     if a.menu() is not None and a.text().replace("&", "") == "Edit"), None)
        self.a_find = self.keymap.action("edit.find_molecule", "Find a molecule", self.find_molecule,
                                         "Jump to the Molecules list's search box")
        if edit is not None:
            if edit.actions():
                edit.addSeparator()
            edit.addAction(self.a_find)

    def find_molecule(self) -> None:
        """Edit > Find a molecule: show the Molecules dock and put the cursor in its search box."""
        if self.mol_dock.isHidden():
            self.mol_dock.show()
        self.mol_dock.raise_()
        self.search.setFocus(Qt.FocusReason.ShortcutFocusReason)
        self.search.selectAll()

    def current_result(self) -> MoleculeResult | None:
        """Result of the selected molecule (None if nothing is selected, it is not built, or it is still being
        read from its folder: ``resultChanged`` follows when it is)."""
        row = self._current_row()
        res = self.results.cached(row.id) if row is not None else None
        return res if _built(res) else None

    def _full_current(self) -> MoleculeResult | None:
        """The selected molecule's built result, read from its folder now if it is not loaded yet."""
        row = self._current_row()
        res = self.results.get(row.id) if row is not None else None
        return res if _built(res) else None

    def _build_molecule_dock(self) -> None:
        w = fit.Body()
        w.setMinimumWidth(200)                 # an ID and its status still show
        lay = QVBoxLayout(w)
        row = QHBoxLayout()
        self.entry = QLineEdit()
        self.entry.setPlaceholderText("SMILES, name, or CAS (Enter to add)")
        self.entry.returnPressed.connect(self.add_from_entry)
        add = QPushButton("Add")
        add.clicked.connect(self.add_from_entry)
        row.addWidget(self.entry)
        row.addWidget(add)
        lay.addLayout(row)
        find = QHBoxLayout()
        self.search = QLineEdit()
        self.search.setPlaceholderText("Search ID, name, SMILES, formula")
        self.search.setClearButtonEnabled(True)
        self.status_filter = QComboBox()
        for key, label in STATUS_FILTERS:
            self.status_filter.addItem(label, key)
        find.addWidget(self.search, 1)
        find.addWidget(self.status_filter)
        lay.addLayout(find)
        self.mol_list = MoleculeListView(self.model)
        from . import lookup_menu

        lookup_menu.install(self)                  # right-click: Look up in PubChem, NIST, ... (Settings > Lookups)
        self.mol_list.currentIdChanged.connect(self._on_molecule_selected)
        self.mol_list.currentIdChanged.connect(self._sync_molecule_playback)
        shown = self.mol_list.model()                # the filtered, sorted rows: what the Molecules mode steps
        for sig in (shown.rowsInserted, shown.rowsRemoved, shown.modelReset, shown.layoutChanged):
            sig.connect(self._sync_molecule_playback)
        lay.addWidget(self.mol_list)
        self._search_timer = QTimer(self)          # filter once typing pauses, not per keystroke
        self._search_timer.setSingleShot(True)
        self._search_timer.setInterval(150)
        self._search_timer.timeout.connect(self._apply_search)
        self.search.textChanged.connect(self._search_timer.start)
        self.search.returnPressed.connect(self._apply_search)
        self.status_filter.currentIndexChanged.connect(self._apply_search)
        self.count_label = QLabel()
        self.count_label.setStyleSheet("color: gray;")
        self.count_label.setWordWrap(True)        # "No molecules. Add SMILES ..." must not set the dock's width
        lay.addWidget(self.count_label)
        self._count_timer = QTimer(self)           # at most a few count updates a second during a batch
        self._count_timer.setSingleShot(True)
        self._count_timer.setInterval(300)
        self._count_timer.timeout.connect(self._update_counts)
        for sig in (self.model.rowsInserted, self.model.rowsRemoved, self.model.modelReset, self.model.dataChanged,
                    self.mol_list.proxy.layoutChanged):
            sig.connect(self._counts_later)
        btns = []
        for text, fn in (("Open file...", self.open_files), ("Remove", self.remove_selected), ("Clear", self.clear_all)):
            b = QPushButton(text)
            b.clicked.connect(fn)
            btns.append(b)
        lay.addWidget(fit.WrapRow(btns, fill=True))
        from .collapsible import Notes, Section

        details = QWidget()
        dl = QVBoxLayout(details)
        dl.setContentsMargins(4, 0, 0, 0)
        dl.setSpacing(2)
        self.mol_info = fit.narrow(QLabel())
        self.mol_info.setWordWrap(True)
        self.mol_info.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.mol_notes = Notes()               # engine and fallback notes, folded to one line (UI-8)
        dl.addWidget(self.mol_info)
        dl.addWidget(self.mol_notes)
        self.mol_details = Section("Details", details, key="details", open_=True, settings_key="molecules/details")
        lay.addWidget(fit.ShortScroll(self.mol_details, least=72))     # the list keeps its height; long details scroll
        dock = QDockWidget("Molecules", self)
        dock.setObjectName("molecules")
        dock.setWidget(w)
        self.addDockWidget(Qt.DockWidgetArea.LeftDockWidgetArea, dock)
        self.mol_dock = dock
        self._update_counts()

    def _apply_search(self, *_args) -> None:
        self._search_timer.stop()
        self.mol_list.proxy.set_text(self.search.text())
        self.mol_list.proxy.set_status(self.status_filter.currentData() or "")
        self._update_counts()

    def _counts_later(self, *_args) -> None:
        if not self._count_timer.isActive():
            self._count_timer.start()

    def _update_counts(self) -> None:
        n = self.model.rowCount()
        if hasattr(self, "stage_items"):
            self._update_stage_summary("input")
        if hasattr(self, "mol_status"):
            self._update_molecule_status()
        if not n:
            self.count_label.setText("No molecules. Add SMILES or names, open a file or a run folder.")
            return
        c = self.model.counts()
        todo = c["pending"] + c["cancelled"] + c["running"]
        text = f"{n:,} molecule{'s' if n != 1 else ''}: {c['ok']:,} built, {c['failed']:,} failed, {todo:,} not built"
        shown = self.mol_list.count()
        if shown != n:
            text += f" ({shown:,} shown)"
        self.count_label.setText(text)

    def _build_pipeline_dock(self) -> None:
        """The Pipeline dock (UI-8): one collapsible section per stage (an accordion: opening one closes the others),
        each header with the stage's one-line summary of its settings and its status for the current molecule; the
        stage's description and the method guide's notes are behind ⓘ pop-outs."""
        from .collapsible import Accordion, Section

        w = QWidget()
        lay = QVBoxLayout(w)
        self.stage_accordion = Accordion(exclusive=True, settings_key="pipeline/open_stage")
        self.stage_accordion.setObjectName("pipeline_stages")
        self.stage_items = {}                  # key -> Section (its status shows the stage's time for a molecule)
        for key, label, tip in STAGES:
            page = self._stage_page(key, tip)
            for combo in page.findChildren(QComboBox):   # long item texts must not widen the dock
                combo.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
                combo.setMinimumContentsLength(14)
            sec = Section(label.replace("&&", "&"), page, key=key, info=self._stage_info(key, tip))
            self.stage_accordion.add(sec)
            self.stage_items[key] = sec
            for sig in self._change_signals(page):
                sig.connect(lambda *_a, k=key: self._update_stage_summary(k))
        # the Properties page can list dozens of descriptors
        scroll = fit.Column(self.stage_accordion, lambda: [sec.body for sec in self.stage_items.values()])
        lay.addWidget(scroll)              # no stretch: where it is tight, the stages and the machine monitor both give way
        self.stage_accordion.restore("refine")
        for key in self.stage_items:
            self._update_stage_summary(key)
        self.run_btn = QPushButton("Run all")
        self.run_btn.clicked.connect(lambda: self.request_run(selected_only=False))
        self.run_sel_btn = QPushButton("Run selected")
        self.run_sel_btn.clicked.connect(lambda: self.request_run(selected_only=True))
        self.cancel_btn = QPushButton("Cancel")
        self.cancel_btn.setEnabled(False)
        self.cancel_btn.clicked.connect(self.cancel_build)
        # New job... and Review... come first (job_monitor, review_panel): a row of their own where the dock is narrow
        self.run_row = fit.WrapRow([], [self.run_btn, self.run_sel_btn, self.cancel_btn], fill=True)
        lay.addWidget(self.run_row)
        dock = QDockWidget("Pipeline", self)
        dock.setObjectName("pipeline")
        self.pipeline_dock = dock
        dock.setWidget(w)
        self.addDockWidget(Qt.DockWidgetArea.RightDockWidgetArea, dock)

    def _stage_page(self, key: str, tip: str) -> QWidget:
        from .collapsible import with_info

        page = QWidget()
        form = QFormLayout(page)
        form.setContentsMargins(18, 2, 4, 6)
        form.setRowWrapPolicy(QFormLayout.RowWrapPolicy.WrapLongRows)   # a narrow dock: a field goes under its label
        if key == "input":
            self.input_detail = fit.narrow(QLabel("Select a molecule."))
            self.input_detail.setWordWrap(True)
            self.input_detail.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
            form.addRow(self.input_detail)
            self.csv_smiles_col = QLineEdit()
            self.csv_smiles_col.setPlaceholderText("auto (SMILES, QSAR_READY_SMILES, ...)")
            self.csv_id_col = QLineEdit()
            self.csv_id_col.setPlaceholderText("auto (DTXSID, ID, Name, ...)")
            self.csv_sheet = QLineEdit()
            self.csv_sheet.setPlaceholderText("first sheet (name or 0-based index)")
            self.smiles_pref = QComboBox()
            for key, label in (("smiles", "SMILES, then QSAR-ready, then MS-ready"), ("qsar", "QSAR-ready first"),
                               ("ms", "MS-ready first")):
                self.smiles_pref.addItem(label, key)
            form.addRow("Table SMILES column", self.csv_smiles_col)
            form.addRow("Table ID column", self.csv_id_col)
            form.addRow("Excel sheet", self.csv_sheet)
            form.addRow("SMILES preference", self.smiles_pref)
        elif key == "prepare":
            self.w_desalt = QCheckBox("Keep largest fragment (strip counter-ions)")
            self.w_protonate = QCheckBox("Assign protonation state")
            self.w_ph = QDoubleSpinBox()
            self.w_ph.setRange(0, 14)
            self.w_ph.setSingleStep(0.5)
            self.w_prot_method = QComboBox()
            self.w_prot_method.addItem("Built-in rules (PFAS-aware)", "rules")
            self.w_prot_method.addItem("Dimorphite-DL" + ("" if resources.has_package("dimorphite_dl")
                                                          else " (not installed)"), "dimorphite")
            form.addRow(self.w_desalt)
            form.addRow(self.w_protonate)
            form.addRow("pH", self.w_ph)
            form.addRow("Method", self.w_prot_method)
        elif key == "conformers":
            from ..chem import crest

            self.w_confsearch = QComboBox()
            ok, why = crest.available()
            for k, label in CONFORMER_SEARCHES:
                self.w_confsearch.addItem(label + ("" if ok or k == "rdkit" else " (not installed)"), k)
            self._guide_tooltips(self.w_confsearch, guide.CONFORMER_SEARCH_ENTRIES)
            i = self.w_confsearch.findData("crest")
            self.w_confsearch.setItemData(i, self.w_confsearch.itemData(i, Qt.ItemDataRole.ToolTipRole)
                                          + "\nLinux/WSL/macOS" + ("" if ok else f". {why}"), Qt.ItemDataRole.ToolTipRole)
            self.w_crest_method = QComboBox()
            for k, label in CREST_METHODS:
                self.w_crest_method.addItem(label, k)
            self._guide_tooltips(self.w_crest_method, guide.CREST_LEVEL_ENTRIES)
            self.w_crest_quick = QCheckBox("Quick mode (--quick)")
            self.w_crest_quick.setChecked(True)
            self.w_crest_quick.setToolTip("CREST's iMTD-GC search with reduced settings, for a cruder ensemble. "
                                          "Unchecked: CREST's full settings (slower).")
            self.w_crest_fallback = QCheckBox("If CREST fails, use RDKit's conformers")
            self.w_crest_fallback.setChecked(True)
            self.w_crest_fallback.setToolTip(
                "Checked: a molecule CREST fails on is built with RDKit ETKDGv3 + MMFF94s and flagged (a note, "
                "summary.csv conformer_fallback, a count at the end of the batch). Unchecked: the molecule fails.")
            self.w_crest_min_rotors = QSpinBox()
            self.w_crest_min_rotors.setRange(0, 100)
            self.w_crest_min_rotors.setValue(9)
            self.w_crest_min_rotors.setSuffix(" rotatable bonds")
            self.w_crest_min_rotors.setToolTip(
                "Auto: a neutral molecule with at least this many rotatable bonds (RDKit's strict count) gets CREST; "
                "ions, zwitterions and smaller molecules get RDKit. 9: where RDKit's search stopped converging in the "
                "conformer checks of Nov 13-15 (--crest-min-rotors)")
            self.w_crest_with_rdkit = QCheckBox("Add RDKit's conformers to CREST's pool")
            self.w_crest_with_rdkit.setToolTip(
                "Where CREST runs, the RDKit search runs too, and the lowest of each pool (Refine lowest, each) are "
                "refined: the refinement keeps the lower of both. In ALPB water RDKit still held a conformer more than "
                "5 kJ/mol lower for 5 of 21 flexible neutral molecules (--crest-with-rdkit)")
            self.search_info = self._guide_label()
            self.crest_info = self._guide_label()
            self.w_confsearch.currentIndexChanged.connect(self._update_crest_widgets)
            self.w_crest_method.currentIndexChanged.connect(self._update_conformer_info)
            form.addRow("Search", with_info(self.w_confsearch, self.search_info))
            form.addRow("CREST level", with_info(self.w_crest_method, self.crest_info))
            form.addRow(self.w_crest_quick)
            form.addRow(self.w_crest_fallback)
            form.addRow("CREST from", self.w_crest_min_rotors)
            form.addRow(self.w_crest_with_rdkit)
            self.w_maxconf = QSpinBox()
            self.w_maxconf.setRange(1, 1000)
            # stored in kcal/mol (BuildDefaults.energy_window_kcal, a science setting), shown in the display unit
            self.w_window = EnergySpinBox(0.5, 50, units.KCAL, self.energy_display().relative)
            self.w_rmsd = QDoubleSpinBox()
            self.w_rmsd.setRange(0.05, 3)
            self.w_rmsd.setSingleStep(0.05)
            self.w_rmsd.setSuffix(" Å")
            self.w_seed = QSpinBox()
            self.w_seed.setRange(0, 2**31 - 1)
            form.addRow("Max conformers", self.w_maxconf)
            form.addRow("Energy window", self.w_window)
            form.addRow("Duplicate RMSD", self.w_rmsd)
            form.addRow("Random seed", self.w_seed)
        elif key == "refine":
            self.w_method = QComboBox()
            for m in method_keys():
                self.w_method.addItem(method_label(m), m)
            self.w_refine_top = QSpinBox()
            self.w_refine_top.setRange(1, 1000)
            self.w_refine_top.setValue(20)
            self.w_fmax = QDoubleSpinBox()
            self.w_fmax.setDecimals(3)
            self.w_fmax.setRange(0.001, 0.5)
            self.w_fmax.setSingleStep(0.005)
            self.w_fmax.setSuffix(" eV/Å")
            self.w_steps = QSpinBox()
            self.w_steps.setRange(10, 10000)
            self._method_tooltips()
            self.w_optimizer = QComboBox()
            for k, label in OPTIMIZERS:
                self.w_optimizer.addItem(label, k)
            self._guide_tooltips(self.w_optimizer, guide.OPTIMIZER_ENTRIES)
            self.w_solvent = QComboBox()
            self.w_solvent.addItem("Gas phase", "")
            self.w_solvent.setItemData(0, guide.plain(guide.get("gas-phase").summary), Qt.ItemDataRole.ToolTipRole)
            for name, sv in solvents.SOLVENTS.items():
                self.w_solvent.addItem(f"{sv.label} (ε = {sv.epsilon:g})", name)
                self.w_solvent.setItemData(self.w_solvent.count() - 1, _solvent_tooltip(sv),
                                           Qt.ItemDataRole.ToolTipRole)
            self.w_solvent.setToolTip("Implicit solvent for engines that have one: ALPB (xtb, tblite), COSMO (MOPAC), "
                                      "PCM (Psi4). Engines without one run in the gas phase (noted per molecule).")
            self.w_solvation = QComboBox()
            for key, label in SOLVATION_LABELS:
                self.w_solvation.addItem(label, key)
            self.w_solvation.setToolTip(SOLVATION_HELP)
            self.w_batched = QComboBox()
            for key, label in BATCHED_CHOICES:
                self.w_batched.addItem(label, key)
            self.w_batched.setToolTip("Refine all conformers of a molecule in one torch batch (xTB, AIMNet2). "
                                      "Same results as one at a time; much faster on a GPU.")
            self.engine_info = self._guide_label()
            self.solvent_info = self._guide_label()
            self.optimizer_info = self._guide_label()
            self.w_method.currentIndexChanged.connect(self._update_engine_info)
            self.w_solvent.currentIndexChanged.connect(self._update_engine_info)
            self.w_optimizer.currentIndexChanged.connect(self._update_engine_info)
            form.addRow("Method", with_info(self.w_method, self.engine_info))
            form.addRow("Solvent", with_info(self.w_solvent, self.solvent_info))
            form.addRow("Solvation model", self.w_solvation)
            form.addRow("Refine lowest", self.w_refine_top)
            form.addRow("Force convergence", self.w_fmax)
            form.addRow("Max steps", self.w_steps)
            form.addRow("Optimizer", with_info(self.w_optimizer, self.optimizer_info))
            form.addRow("Conformer batching", self.w_batched)
        elif key == "rank":
            from ..chem import rank

            self.w_rank_method = QComboBox()
            for k, label in rank.CHOICES:
                self.w_rank_method.addItem(label, k)
            self.w_rank_method.setToolTip("The level whose energies order the refined conformers. The lowest "
                                          "conformer, the window and the Boltzmann weights follow it, and so does "
                                          "every descriptor taken from them (dipole, xTB properties, frequencies, "
                                          "the QM stage's conformers)")
            # stored in kJ/mol (BuildDefaults.rank_window_kj, a science setting), shown in the display unit
            self.w_rank_window = EnergySpinBox(1.0, 500.0, units.KJ, self.energy_display().relative)
            self.w_rank_window.setToolTip("Keep the conformers within this of the rank level's lowest (RANK-1: "
                                          "20-30 kJ/mol kept DFT's lowest in 16-17 of 17 PFAS ions)")
            self.rank_info = self._guide_label()
            self.w_rank_method.currentIndexChanged.connect(self._update_rank_info)
            if hasattr(self, "w_solvent"):          # 'auto' picks by phase
                self.w_solvent.currentIndexChanged.connect(self._update_rank_info)
            form.addRow("Rank level", with_info(self.w_rank_method, self.rank_info))
            form.addRow("Rank window", self.w_rank_window)
        elif key == "properties":
            self.w_xtbprops = QCheckBox("GFN1-xTB charges, dipole, polarizability")
            self.w_xtbprops.setToolTip("Of the best conformer")
            self.w_xtbprops.setEnabled(resources.has_package("dxtb"))
            self.w_freq = QCheckBox("Frequencies + thermochemistry")
            self.w_freq.setToolTip("Best conformer: Hessian, normal modes, IR intensities, ZPE/H/S/G (ideal gas, qRRHO). "
                                   "Adds the IR spectrum to the exported files. Minutes per molecule on a CPU.")
            self.w_symmetry = QSpinBox()
            self.w_symmetry.setRange(0, 24)
            self.w_symmetry.setSpecialValueText("Auto (per molecule)")
            self.w_symmetry.setValue(0)
            self.w_symmetry.setToolTip("Rotational symmetry number σ. Auto detects it from each molecule's point group "
                                       "(1 for most PFAS, 2 for water, 12 for methane); a fixed value applies to "
                                       "every molecule in the run")
            self.w_temp = QDoubleSpinBox()
            self.w_temp.setRange(1, 2000)
            self.w_temp.setSuffix(" K")
            form.addRow(self.w_xtbprops)
            form.addRow(self.w_freq)
            form.addRow("Symmetry number", self.w_symmetry)
            form.addRow("Temperature", self.w_temp)
            self.props_view = fit.narrow(QLabel())
            self.props_view.setWordWrap(True)
            self.props_view.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
            form.addRow(self.props_view)
        elif key == "qm":
            from ..chem import qm

            ok, why = qm.available()
            self.w_qm_on = QCheckBox("Run a QM stage" + ("" if ok else " (Psi4 not found)"))
            self.w_qm_on.setToolTip("Psi4 runs as a separate program (its own conda environment). " +
                                    ("" if ok else why + ". Set its Python in Settings > Engines."))
            self.w_qm_func = QComboBox()
            self.w_qm_func.setEditable(True)
            self.w_qm_func.addItems(QM_FUNCTIONALS)
            self._guide_tooltips(self.w_qm_func)
            self.w_qm_basis = QComboBox()
            self.w_qm_basis.setEditable(True)
            self.w_qm_basis.addItems(QM_BASES)
            self._guide_tooltips(self.w_qm_basis)
            self.qm_func_info = self._guide_label()
            self.qm_basis_info = self._guide_label()
            self.w_qm_func.currentTextChanged.connect(self._update_qm_info)
            self.w_qm_basis.currentTextChanged.connect(self._update_qm_info)
            self.w_qm_task = QComboBox()
            self.w_qm_task.addItem("Single point", "energy")
            self.w_qm_task.addItem("Optimize", "optimize")
            self.w_qm_top = QSpinBox()
            self.w_qm_top.setRange(1, 100)
            self.w_qm_top.setToolTip("How many of the lowest refined conformers get the QM stage")
            self.w_qm_task.setToolTip("Single point at the refined geometry, or a QM optimization (optking)")
            self.w_qm_props = QCheckBox("Properties")
            self.w_qm_props.setToolTip("Best conformer: dipole, quadrupole, Mulliken/Löwdin/MBIS charges, HOMO/LUMO")
            self.w_qm_props.setChecked(True)
            self.w_qm_pol = QCheckBox("Polarizability")
            self.w_qm_pol.setToolTip("Best conformer: static polarizability (analytic CPSCF or finite field). The "
                                     "slowest part of the properties with DFT; an ESP study does not need it "
                                     "(--no-qm-polarizability)")
            self.w_qm_pol.setChecked(True)
            self.w_qm_props.toggled.connect(lambda on: self.w_qm_pol.setEnabled(on and self.w_qm_on.isChecked()))
            self.w_qm_freq = QCheckBox("Frequencies + thermochemistry")
            self.w_qm_freq.setToolTip("Best conformer: QM Hessian, IR intensities, ZPE/H/S/G. Slow for DFT "
                                      "(finite differences: about 6N gradients)")
            self.w_qm_cubes = QCheckBox("Density/ESP cubes + surfaces")
            self.w_qm_cubes.setToolTip("0.002 au density surface: area, enclosed volume, ESP extrema and "
                                       "Murray-Politzer statistics. Shown in the Surfaces panel.")
            self.w_qm_keep_cubes = QCheckBox("Keep the cube files")
            self.w_qm_keep_cubes.setToolTip("Keep the density and ESP cubes (~16 MB per molecule) after the surface "
                                            "descriptors and the ESP profile are saved; the Surfaces panel draws "
                                            "the QM surface from them (--no-keep-cubes deletes them)")
            self.w_qm_keep_cubes.setChecked(True)
            self.w_qm_cubes.toggled.connect(
                lambda on: self.w_qm_keep_cubes.setEnabled(on and self.w_qm_on.isChecked()))
            self.w_qm_on.toggled.connect(self._update_qm_widgets)
            if hasattr(self, "w_rank_method"):      # rank level 'qm' needs the QM stage
                self.w_qm_on.toggled.connect(self._update_rank_info)
            form.addRow(self.w_qm_on)
            form.addRow("Functional", with_info(self.w_qm_func, self.qm_func_info))
            form.addRow("Basis set", with_info(self.w_qm_basis, self.qm_basis_info))
            form.addRow("Task", self.w_qm_task)
            form.addRow("Conformers", self.w_qm_top)
            form.addRow(self.w_qm_props)
            form.addRow(self.w_qm_pol)
            form.addRow(self.w_qm_freq)
            form.addRow(self.w_qm_cubes)
            form.addRow(self.w_qm_keep_cubes)
        elif key == "export":
            self.w_formats = {}
            for fmt, desc in export.FORMATS.items():
                cb = QCheckBox(f"{fmt}  ({desc})" if len(desc) <= 38 else fmt)
                cb.setToolTip(desc)
                self.w_formats[fmt] = cb
                form.addRow(cb)
            self.out_label = fit.narrow(QLabel())
            self.out_label.setWordWrap(True)
            form.addRow(self.out_label)
            open_btn = QPushButton("Open output folder")
            open_btn.clicked.connect(self.open_output_folder)
            form.addRow(open_btn)
        return page

    def _build_bottom_dock(self) -> None:
        tabs = QTabWidget()
        self.conf_table = QTableWidget(0, 9)
        self.conf_table.setHorizontalHeaderLabels(self._conformer_headers(self.energy_display()))
        self.conf_table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.conf_table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.conf_table.verticalHeader().setVisible(False)
        self.conf_table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        self.conf_table.currentCellChanged.connect(self._on_conformer_selected)
        tabs.addTab(self.conf_table, "Conformers")
        self.log_view = QPlainTextEdit()
        self.log_view.setReadOnly(True)
        # Each line costs ~7 KB of RSS (its laid-out text block); a batch logs ~3 lines per molecule, so this cap,
        # not the molecule count, bounds the log: ~35 MB at 5,000 lines (20,000 lines were ~140 MB, SCALE-1).
        self.log_view.setMaximumBlockCount(LOG_LINES)
        tabs.addTab(self.log_view, "Log")
        self.bottom_tabs = tabs
        dock = QDockWidget("Results", self)
        dock.setObjectName("results")
        self.results_dock = dock
        dock.setWidget(tabs)
        self.addDockWidget(Qt.DockWidgetArea.BottomDockWidgetArea, dock)
        self.bottom_dock = dock

    @staticmethod
    def _conformer_headers(d: units.EnergyDisplay) -> list[str]:
        # ΔE and the weight follow the rank level; E is the refinement's energy; the last two: the rank step's
        return ["#", d.header("ΔE", "relative"), "Weight (%)", d.header("E", "absolute"), "Converged", "Steps",
                "Dipole (D)", d.header("E rank", "absolute"), d.header("ΔE refine", "relative")]

    def energy_display(self) -> units.EnergyDisplay:
        """Units and number format of Settings > Display, for everything in the window that shows an energy."""
        return units.EnergyDisplay.of(self.s)

    def apply_display(self) -> None:
        """Redraw energies in the units of Settings > Display: conformer table, molecule list, the molecule's info
        and properties, the energy window (its stored kcal/mol value is kept), and the panels (``displayChanged``)."""
        d = self.energy_display()
        self.conf_table.setHorizontalHeaderLabels(self._conformer_headers(d))
        self.model.set_display(d)
        self.w_window.set_unit(d.relative)
        self.w_rank_window.set_unit(d.relative)
        res = self._shown_res
        if res is not None:
            row = self.conf_table.currentRow()
            self._fill_conformers(res)
            if 0 <= row < self.conf_table.rowCount():
                self.conf_table.blockSignals(True)          # same conformer: the views stay as they are
                self.conf_table.setCurrentCell(row, 0)
                self.conf_table.blockSignals(False)
            self._show_info(res)
        self.playback.refresh_label()
        self.displayChanged.emit(d)

    def _build_toolbar_and_menus(self) -> None:
        """Toolbars and menus. Every action is named and gets its keys from the keymap (``gui.keymap``, UI-9): no
        key is written here."""
        tb = QToolBar("Main")
        tb.setObjectName("main_toolbar")
        self.addToolBar(tb)
        km = self.keymap

        def act(name, text, slot, tip=None, widget=None):
            return km.action(name, text, slot, tip, widget)

        self.a_open = act("file.open", "Open...", self.open_files,
                          "Open structure files (SDF, MOL2, PDB, XYZ, ChemDraw, Marvin, CML, CIF, Gaussian/ORCA "
                          "inputs, ...), SMILES or InChI lists, tables, or calculation outputs")
        self.a_open_run = act("file.open_run_folder", "Open run folder...", self.open_run_folder,
                              "List the molecules of a run folder (finished or partial); results load when selected")
        self.a_resume = act("build.resume", "Resume run folder", self.resume_run,
                            "Continue the unfinished molecules of the opened (or last) run folder with its stored "
                            "settings")
        self.a_run = act("build.run", "Run", lambda: self.request_run(False), "Build every molecule in the list")
        # Not Esc: the views use Esc to clear the selection, and a window-wide Esc would cancel the batch
        self.a_cancel = act("build.cancel", "Cancel", self.cancel_build, "Stop the build after the current step")
        self.a_cancel.setEnabled(False)
        self.a_export = act("file.export", "Export...", self.export_selected, "Save the selected molecule")
        self.a_surface = act("build.surface_builder", "Surface builder...", self.open_surface_builder,
                             "Graphite slab with the selected molecule on top")
        self.a_settings = act("tools.settings", "Settings...", lambda _checked=False: self.open_settings())
        for a in (self.a_open, self.a_run, self.a_cancel, self.a_export, self.a_surface, self.a_settings):
            tb.addAction(a)
        vt = QToolBar("View")
        vt.setObjectName("view_toolbar")
        self.addToolBar(vt)
        self.view_toolbar = vt
        self.mode_group = QActionGroup(self)
        self.mode_group.setExclusive(True)
        self.mode_actions = {}
        for key, text, tip in MODE_ACTIONS:
            a = act(f"view.mode_{key}", text, lambda _checked=False, k=key: self.set_view_mode(k), tip)
            a.setCheckable(True)
            self.mode_group.addAction(a)
            self.mode_actions[key] = a
            vt.addAction(a)
        self.mode_actions["rotate"].setChecked(True)
        vt.addSeparator()
        # Style, labels, colours and hydrogens are in the Appearance dock (_build_appearance_dock); these two stay
        # actions so their shortcuts and View menu entries work in every workspace
        self.a_show2d = act("view.show_2d", "Show 2D", self._set_2d_visible,
                            "Show the 2D structure next to the 3D view")
        self.a_show2d.setCheckable(True)
        self.a_show2d.setChecked(True)
        # a plain key: it works in the structure views (the "views" scope), so the lists keep their type-ahead
        self.a_reset_view = act("view.reset", "Reset view", self.reset_views, "Default orientation, fit both views",
                                widget=self.splitter)
        vt.addAction(self.a_reset_view)
        self.a_screenshot = act("view.screenshot", "Screenshot...", self.save_screenshot)
        vt.addAction(self.a_screenshot)

        m = self.menuBar()
        f = m.addMenu("&File")
        for a in (self.a_open, self.a_open_run, self.a_export):
            f.addAction(a)
        f.addAction(act("file.open_output_folder", "Open output folder", self.open_output_folder))
        f.addSeparator()
        self.a_quit = act("file.quit", "Quit", self.close)
        f.addAction(self.a_quit)
        m.addMenu("&Edit")           # filled by the clipboard and the Model Kit (_install_panels), then Find
        b = m.addMenu("&Build")
        for a in (self.a_run, self.a_cancel, self.a_resume):
            b.addAction(a)
        b.addAction(self.a_surface)
        v = m.addMenu("&View")
        v.addAction(self.a_show2d)
        self.a_h2d = act("view.hydrogens_2d", "Hydrogens in 2D", lambda _on: None)   # toggled -> the 2D view
        self.a_h2d.setCheckable(True)
        v.addAction(self.a_h2d)
        mm = v.addMenu("Mouse mode")
        for a in self.mode_actions.values():
            mm.addAction(a)
        v.addSeparator()
        for d in (self.mol_dock, self.pipeline_dock, self.bottom_dock):
            v.addAction(d.toggleViewAction())
        self.a_ovito = act("view.open_ovito", "Open in OVITO viewport", self.open_in_ovito)
        self.a_ovito.setEnabled(resources.has_package("ovito"))
        if not resources.has_package("ovito"):
            self.a_ovito.setText("Open in OVITO viewport (pip install ovito)")
        v.addAction(self.a_ovito)
        t = m.addMenu("&Tools")
        t.addAction(self.a_settings)
        self.a_controls = act("tools.controls", "Keyboard controls...",
                              lambda _checked=False: self.open_settings(tab="Controls"),
                              "Settings > Controls: the keymap (QuantaBench's, Avogadro's, VMD's or Spartan's keys) "
                              "and your own key bindings")
        t.addAction(self.a_controls)
        t.addAction(act("tools.hardware_report", "Hardware report", self.show_hardware_report))
        t.addAction(act("tools.find_property", "Find a property...", self.show_property_finder,
                        "What do you want to know about a molecule? The ways to get it, how good each is, how long it takes, "
                        "and a button that opens the right place"))
        t.addAction(act("tools.sheet", "Molecule sheet...", self.show_sheet,
                        "Everything about the selected molecule on one page: pKa, partition coefficients, bond strengths and "
                        "liquid properties, computed and measured, to save as a web page or a PDF"))
        t.addAction(act("tools.monolayer", "Monolayer calculator...", self.show_monolayer_calculator,
                        "Area per molecule and maximum surface excess (Γmax) of a close-packed monolayer, from the "
                        "selected molecule's projected areas, a SMILES or a typed area"))
        t.addAction(act("tools.measured", "Measured properties...", self.show_measured_properties,
                        "Measured density, surface tension, heat of vaporization, vapour pressure, viscosity and more "
                        "of the selected molecule, or of a name or CAS RN, from NIST's ThermoML Archive"))
        t.addAction(act("tools.partition", "Partition coefficients...", self.show_partition_coefficients,
                        "Air/water (Henry's law constant), octanol/water and octanol/air partition coefficients of the "
                        "selected molecule, computed with GFN2-xTB and the CPCM-X solvation model"))
        t.addAction(act("tools.bond_strengths", "Bond strengths...", self.show_bond_strengths,
                        "Bond dissociation enthalpies: how strong each bond of the selected molecule is and which one "
                        "breaks first, from a density functional or g-xTB"))
        t.addAction(act("tools.pka", "pKa...", self.show_pka,
                        "The pKa of the selected molecule's acids and bases, and how much of each is charged at a pH"))
        t.addAction(act("tools.binding", "Binding energy...", self.show_binding_energy,
                        "How strongly the selected molecule holds on to a sorbent's functional groups, or to another "
                        "molecule, in water or another solvent"))
        t.addAction(act("tools.isotherm", "Surface tension isotherm...", self.show_isotherm,
                        "From surface tensions measured at several concentrations: how much of a surfactant is at the surface, "
                        "the area per molecule and the critical micelle concentration"))
        h = m.addMenu("&Help")
        self.a_user_guide = act("help.user_guide", "User guide...", lambda _checked=False: self.show_user_guide(),
                                "How to do things in QuantaBench: getting started, the workspaces, running jobs, your "
                                "computers, settings, troubleshooting, files")
        h.addAction(self.a_user_guide)
        self.a_methods_guide = act("help.methods_guide", "Methods guide...",
                                   lambda _checked=False: self.show_methods_guide(),
                                   "What each method, basis set, solvent model and conformer search is, what it is "
                                   "good and bad at, and what it costs; and how surface tension from MD works")
        h.addAction(self.a_methods_guide)
        h.addSeparator()
        h.addAction(act("help.about", "About QuantaBench", self.about))
        self._build_view_keys()

    def _build_view_keys(self) -> None:
        """Keys of the structure views (UI-9): the selection, the playback bar and the molecule list, in the
        "views" scope (the 2D/3D splitter), and the 3D and 2D views' own actions adopted by the keymap."""
        km, views = self.keymap, self.splitter
        self.a_select_all = km.action("selection.select_all", "Select all atoms", self.select_all_atoms,
                                      widget=views)
        self.a_clear_selection = km.action("selection.clear", "Clear the selection", self.selection.clear,
                                           widget=views)
        pb = self.playback
        self.playback_actions = {
            "previous": km.action("playback.previous", "Previous", lambda _c=False: pb.step(-1), widget=views),
            "next": km.action("playback.next", "Next", lambda _c=False: pb.step(1), widget=views),
            "first": km.action("playback.first", "First", lambda _c=False: pb.first(), widget=views),
            "last": km.action("playback.last", "Last", lambda _c=False: pb.last(), widget=views),
            "play": km.action("playback.play", "Play / pause", lambda _c=False: pb.toggle_play(), widget=views),
        }
        self.molecule_step_actions = {
            "previous": km.action("molecules.previous", "Previous molecule",
                                  lambda _c=False: self.step_molecule(-1), widget=views),
            "next": km.action("molecules.next", "Next molecule", lambda _c=False: self.step_molecule(1),
                              widget=views),
            "first": km.action("molecules.first", "First molecule", lambda _c=False: self.step_molecule(-10 ** 9),
                               widget=views),
            "last": km.action("molecules.last", "Last molecule", lambda _c=False: self.step_molecule(10 ** 9),
                              widget=views),
        }
        for a in [*self.viewer.key_actions.values(), *self.viewer2d.key_actions.values()]:
            km.bind(a, a.objectName())
        for btn, name, tip in ((pb.first_btn, "playback.first", "First"), (pb.prev_btn, "playback.previous", "Previous"),
                               (pb.play_btn, "playback.play", "Play / pause"), (pb.next_btn, "playback.next", "Next"),
                               (pb.last_btn, "playback.last", "Last")):
            km.follow_tooltip(btn, name, tip)      # the bar's buttons show their keys (in the structure views)

    def select_all_atoms(self) -> None:
        """Selection > Select all atoms: every atom of the structure in the views."""
        n = self.viewer.atom_count()
        if n:
            self.selection.select(range(n))

    def step_molecule(self, d: int) -> None:
        """Select the molecule ``d`` rows down the list as shown (clamped: a huge ``d`` goes to the last)."""
        n = self.mol_list.count()
        if not n:
            return
        row = self.mol_list.currentRow()
        new = max(0, min(n - 1, (row if row >= 0 else -1 if d > 0 else n) + d))
        if new != row:
            self.mol_list.setCurrentRow(new)

    def _build_appearance_dock(self) -> None:
        """One place for how the molecule looks (UI-1): style, labels, colours, hydrogens and the 2D view. The
        widgets keep their names (``style_box``, ``label_box``, ``color_box``, ``h_box``) for the panels and tests;
        Show 2D (Ctrl+D) and Hydrogens in 2D stay actions, mirrored here by check boxes."""
        w = QWidget()
        form = QFormLayout(w)
        self.style_box = QComboBox()
        self.style_box.addItems(STYLES)
        self.style_box.setToolTip("How atoms and bonds are drawn in the 3D view")
        self.style_box.currentTextChanged.connect(self.viewer.set_style)
        form.addRow("Style", self.style_box)
        self.label_box = QComboBox()
        for m in LABEL_MODES:
            self.label_box.addItem(m.replace("+", " + ").capitalize(), m)
        self.label_box.setToolTip("Atom labels in both views (indices are 0-based, like ASE and RDKit)")
        self.label_box.currentIndexChanged.connect(self._on_label_mode)
        form.addRow("Labels", self.label_box)
        self.color_box = QComboBox()
        for m in COLOR_MODES:
            self.color_box.addItem(m.capitalize(), m)
        self.color_box.setToolTip("Element (Jmol), Charge (red = negative, blue = positive), "
                                  "Tag (surface gray, adsorbate orange)")
        self.color_box.currentIndexChanged.connect(lambda _i: self.viewer.set_color_mode(self.color_box.currentData()))
        form.addRow("Color", self.color_box)
        self.h_box = QCheckBox("Hydrogens in 3D")
        self.h_box.setChecked(True)
        self.h_box.setToolTip("Hydrogens in the 3D view")
        self.h_box.toggled.connect(self.viewer.set_show_hydrogens)
        form.addRow(self.h_box)
        self.h2d_box = QCheckBox("Hydrogens in 2D")
        self.h2d_box.setToolTip("Explicit hydrogens in the 2D depiction (View > Hydrogens in 2D)")
        self.h2d_box.setChecked(self.a_h2d.isChecked())
        self.h2d_box.toggled.connect(self.a_h2d.setChecked)
        self.a_h2d.toggled.connect(self.h2d_box.setChecked)
        self.a_h2d.toggled.connect(lambda on: self.viewer2d.set_show_hydrogens(on))
        form.addRow(self.h2d_box)
        self.show2d_box = QCheckBox("Show the 2D structure")
        self.show2d_box.setToolTip("The 2D depiction next to the 3D view (Ctrl+D)")
        self.show2d_box.setChecked(self.a_show2d.isChecked())
        self.show2d_box.toggled.connect(self._set_2d_visible)
        self.a_show2d.toggled.connect(self.show2d_box.setChecked)
        form.addRow(self.show2d_box)
        hint = QLabel("Mouse modes, Reset view and Screenshot are on the View toolbar; the surface and spectra "
                      "panels have their own colours.")
        hint.setWordWrap(True)
        hint.setStyleSheet("color: gray;")
        form.addRow(hint)
        dock = QDockWidget("Appearance", self)
        dock.setObjectName("appearance")
        dock.setWidget(w)
        self.addDockWidget(Qt.DockWidgetArea.RightDockWidgetArea, dock)
        self.appearance_dock = dock

    def _build_workspace_docks(self) -> None:
        """The Simulate and Library docks (``gui.simulate_panel``, ``gui.library_panel``)."""
        from .library_panel import LibraryPanel
        from .simulate_panel import SimulatePanel

        sim = SimulatePanel(self)            # SIM-1 PR 2: the stepper (system, force field, protocol, engine, ...)
        self.simulate_panel = sim
        self.simulate_info = sim.intro       # its text links the Methods guide's MD chapters
        self.run_md_btn = sim.run_md_btn
        dock = QDockWidget("Simulate", self)
        dock.setObjectName("simulate")
        dock.setWidget(sim)
        self.addDockWidget(Qt.DockWidgetArea.RightDockWidgetArea, dock)
        dock.hide()
        self.simulate_dock = dock
        self.library_panel = LibraryPanel(self)
        dock = QDockWidget("Library", self)
        dock.setObjectName("library")
        dock.setWidget(self.library_panel)
        self.addDockWidget(Qt.DockWidgetArea.RightDockWidgetArea, dock)
        dock.hide()
        dock.visibilityChanged.connect(lambda on: on and self.library_panel.ensure_scanned())
        self.library_dock = dock

    def _build_workspace_menu(self) -> None:
        """View > Workspace (Alt+1 ... Alt+6), Reset layout, and toggles for the docks UI-1 added."""
        view = next((a.menu() for a in self.menuBar().actions()
                     if a.menu() is not None and a.text().replace("&", "") == "View"), None)
        if view is None:
            return
        first = view.actions()[0] if view.actions() else None
        sub = view.addMenu("Workspace")
        for ws in workspaces_mod.WORKSPACES:
            sub.addAction(self.workspaces.actions[ws.key])
        reset = self.keymap.action("view.reset_layout", "Reset layout", lambda _checked=False: self.workspaces.reset(),
                                   "This workspace's default arrangement of the docks")
        view.addAction(reset)
        reset_all = self.keymap.action("view.reset_all_layouts", "Reset all workspace layouts",
                                       lambda _checked=False: self.workspaces.reset_all())
        view.addAction(reset_all)
        view.addAction(self.workspaces.names_action)
        if first is not None:
            view.insertMenu(first, sub)
            view.insertSeparator(first)
        view.addSeparator()
        for d in (self.appearance_dock, self.simulate_dock, self.library_dock):
            view.addAction(d.toggleViewAction())

    def set_workspace(self, key: str) -> None:
        """Switch to workspace ``key`` ("build", "calculate", "simulate", "forcefields", "analyze", "library")."""
        self.workspaces.switch(key)

    def default_dock_sizes(self, key: str) -> None:
        """Dock sizes of a workspace's default arrangement (``WorkspaceManager.apply_default`` calls this). On a small screen the docks
        beside the view give way first: it keeps ``VIEW_WIDTH`` points, down to what the docks need at least."""
        wide, high = self.width(), self.height()
        left = [d for d in (self.mol_dock,) if not d.isHidden()]
        right = [d for d in self.findChildren(QDockWidget) if d.parent() is self and not d.isHidden()
                 and self.dockWidgetArea(d) == Qt.DockWidgetArea.RightDockWidgetArea]
        beside = 270 if wide >= 1200 else 230
        if left:
            self.resizeDocks(left, [beside], Qt.Orientation.Horizontal)
        if right:      # the Library's table wants room; the pipeline's forms and Analyze's plot a little more
            width = {"calculate": 440, "library": 640, "analyze": 420, "simulate": 460}.get(key, 380)
            free = wide - self.workspaces.bar.sizeHint().width() - (beside if left else 0) - VIEW_WIDTH
            self.resizeDocks(right[:1], [max(300, min(width, free))], Qt.Orientation.Horizontal)
        if not self.bottom_dock.isHidden():    # Analyze's table: room for a dozen rows; elsewhere the conformers
            self.resizeDocks([self.bottom_dock], [min(300, int(0.38 * high)) if key == "analyze" else min(300, max(190, int(0.27 * high)))], Qt.Orientation.Vertical)
        params = getattr(self, "parameters_dock", None)
        if params is not None and not params.isHidden():       # Force fields: its tables and plots are what the page is for
            self.resizeDocks([params], [min(max(310, int(0.36 * high)), int(0.45 * high))], Qt.Orientation.Vertical)

    # ------------------------------------------------------------------ playback bar and status bar
    def _on_playback_index(self, i: int) -> None:
        """The playback bar moved: select that conformer (the table's selection shows it in both views), or, in its
        Molecules mode, that row of the list."""
        if self.playback.kind == "Molecule":
            if 0 <= i < self.mol_list.count() and self.mol_list.currentRow() != i:
                self.mol_list.setCurrentRow(i)
            return
        if 0 <= i < self.conf_table.rowCount() and self.conf_table.currentRow() != i:
            self.conf_table.setCurrentCell(i, 0)

    def _on_playback_mode(self, kind: str) -> None:
        if kind == "Molecule":
            self._sync_molecule_playback()
        else:
            res = self._shown_res
            n = len(res.conformers) if res is not None and res.status == "ok" else 0
            self.playback.set_count(n, self._conformer_detail)
            if 0 <= self.conf_table.currentRow() < n:
                self.playback.set_index(self.conf_table.currentRow())

    def _sync_molecule_playback(self, *_args) -> None:
        """The Molecules mode: the list's length (as filtered) and the selected row."""
        if self.playback.kind != "Molecule":
            return
        n = self.mol_list.count()
        if n != self.playback.count():
            playing = self.playback.is_playing()
            self.playback.set_count(n, self._molecule_detail)
            if playing and n > 1:
                self.playback.toggle_play()
        row = self.mol_list.currentRow()
        if 0 <= row < n:
            self.playback.set_index(row)
        else:
            self.playback.refresh_label()

    def _molecule_detail(self, i: int) -> str:
        row = self.mol_list.row_at(i)
        if row is None:
            return ""
        return row.id + ("" if row.status == "ok" else f" ({_STATUS_WORD.get(row.status, row.status)})")

    def _conformer_detail(self, i: int) -> str:
        res = self._shown_res
        if res is None or not 0 <= i < len(res.conformers):
            return ""
        c = res.conformers[i]
        u = self.energy_display()
        text = f"ΔE {u.text(c.rel_kcal, units.KCAL, 'relative', 2)} {u.label('relative')}"
        if c.weight is not None:
            text += f", weight {100 * c.weight:.1f} %"
        return text

    def _update_molecule_status(self) -> None:
        """Status bar: molecules in the list, the shown molecule and its conformer."""
        n = self.model.rowCount()
        parts = [f"{n:,} molecule{'s' if n != 1 else ''}"]
        row = self._current_row()
        if self.structure_shown():                 # not the list's molecule
            parts.append(self._structure[0] or "another molecule")
        elif row is not None:
            parts.append(row.id)
            res = self._shown_res
            if res is not None and res.conformers:
                k = max(0, self.conf_table.currentRow())
                parts.append(f"conformer {k + 1} of {len(res.conformers)}")
        self.mol_status.setText("  ·  ".join(parts))

    def _gpu_memory_text(self) -> str:
        """GPU memory in use by this process while a GPU engine has loaded torch, else "" (never imports torch)."""
        torch = sys.modules.get("torch")
        if torch is None:
            return ""
        try:
            if torch.cuda.is_available() and torch.cuda.is_initialized():
                used = torch.cuda.memory_allocated() / 1e9
                total = torch.cuda.get_device_properties(0).total_memory / 1e9
                return f" | VRAM {used:.1f} / {total:.0f} GB"
            mps = getattr(torch, "mps", None)
            if mps is not None and torch.backends.mps.is_available():
                used = mps.current_allocated_memory() / 1e9
                return f" | GPU memory {used:.1f} GB" if used > 0 else ""
        except Exception:  # noqa: BLE001 - a backend without these calls: no figure
            return ""
        return ""

    def _refresh_hw_label(self) -> None:
        base = getattr(self, "_hw_text", "")
        if not base:
            return
        cpu, _, gpu = base.partition(" | ")
        name, on_gpu, _ = gpu.partition(" for ")          # "GPU: AMD Radeon RX 9060 XT for ML potentials and MD"
        used = self._gpu_memory_text()
        shortest = used.removeprefix(" | ") or (name if on_gpu else cpu)     # the figure that changes is the last to go
        self.hw_label.set_text(base + used, gpu + used, name + used, shortest)
        tip = "\n\n".join(t for t in (base + used, getattr(self, "_hw_tip", "")) if t)
        if tip != self.hw_label.toolTip():
            self.hw_label.setToolTip(tip)

    def _build_statusbar(self) -> None:
        self.mol_status = fit.StatusText(self.statusBar())
        self.mol_status.setObjectName("mol_status")
        self.statusBar().addPermanentWidget(self.mol_status)
        self.progress = QProgressBar()
        self.progress.setMaximumWidth(150)
        self.progress.setVisible(False)
        self.measure_label = fit.StatusText(self.statusBar())
        self.measure_label.setToolTip(MEASURE_TIP)
        self.measure_label.setStyleSheet("font-weight: bold;")
        self.statusBar().addPermanentWidget(self.measure_label)
        self.viewer.measurementChanged.connect(self._on_measurement)
        self.hw_label = fit.StatusText(self.statusBar(), "Detecting hardware...")
        self.statusBar().addPermanentWidget(self.hw_label)
        self.statusBar().addPermanentWidget(self.progress)
        fit.StatusTexts(self.statusBar(), self.hw_label, self.mol_status, self.measure_label)      # the hardware gives way first
        self._hw_timer = QTimer(self)              # GPU memory in use, at most once a second, only once torch is in
        self._hw_timer.setInterval(1000)
        self._hw_timer.timeout.connect(self._refresh_hw_label)
        self._hw_timer.start()

    # ================================================================== settings <-> widgets
    def _load_stage_values(self) -> None:
        b = self.s.build
        self.w_desalt.setChecked(b.keep_largest_fragment)
        self.w_protonate.setChecked(b.protonate)
        self.w_ph.setValue(b.ph)
        self.w_maxconf.setValue(b.max_conformers)
        self.w_window.set_stored(b.energy_window_kcal)
        self._set_combo(self.w_rank_method, b.rank_method)
        self.w_rank_window.set_stored(b.rank_window_kj)
        self.w_rmsd.setValue(b.rmsd_threshold)
        self.w_seed.setValue(b.random_seed)
        methods = method_keys()
        self.w_method.setCurrentIndex(methods.index(b.refine_method) if b.refine_method in methods else 0)
        self._set_combo(self.w_confsearch, b.conformer_search)
        self.w_crest_min_rotors.setValue(b.crest_min_rotors)
        self.w_crest_with_rdkit.setChecked(b.crest_with_rdkit)
        self._set_combo(self.w_solvent, solvents.canonical(b.solvent) if b.solvent in solvents.SOLVENTS
                        or not b.solvent else "")
        self._set_combo(self.w_solvation, b.solvation_model if b.solvation_model in SOLVATION_CHOICES else "alpb")
        level = (b.qm_method or "").split("/", 1)
        self.w_qm_on.setChecked(bool(b.qm_method))
        if b.qm_method:
            self.w_qm_func.setCurrentText(level[0])
            self.w_qm_basis.setCurrentText(level[1] if len(level) > 1 else "def2-svp")
        self._update_crest_widgets()
        self._update_qm_widgets()
        self._update_qm_info()
        self.w_fmax.setValue(b.fmax)
        self.w_steps.setValue(b.max_steps)
        self.w_temp.setValue(b.temperature_k)
        self.w_xtbprops.setChecked(resources.has_package("dxtb"))
        self.w_freq.setChecked(b.frequencies)
        keys = [k for k, _ in BATCHED_CHOICES]
        self.w_batched.setCurrentIndex(keys.index(b.batched) if b.batched in keys else 0)
        for fmt, cb in self.w_formats.items():
            cb.setChecked(fmt in export.DEFAULT_FORMATS)
        self.out_label.setText(f"Output folder: {self.s.output_path()}")
        self._update_engine_info()
        self._update_rank_info()
        self._stage_loaded = True

    def _store_stage_values(self) -> None:
        if not getattr(self, "_stage_loaded", False):
            return                                   # widgets not filled from the settings yet
        b = self.s.build
        b.keep_largest_fragment = self.w_desalt.isChecked()
        b.protonate = self.w_protonate.isChecked()
        b.ph = self.w_ph.value()
        b.max_conformers = self.w_maxconf.value()
        b.energy_window_kcal = self.w_window.stored()
        b.rank_method = self.w_rank_method.currentData()
        b.rank_window_kj = self.w_rank_window.stored()
        b.rmsd_threshold = self.w_rmsd.value()
        b.random_seed = self.w_seed.value()
        b.refine_method = self.w_method.currentData()
        b.fmax = self.w_fmax.value()
        b.max_steps = self.w_steps.value()
        b.temperature_k = self.w_temp.value()
        b.frequencies = self.w_freq.isChecked()
        b.batched = self.w_batched.currentData()
        b.conformer_search = self.w_confsearch.currentData()
        b.crest_min_rotors = self.w_crest_min_rotors.value()
        b.crest_with_rdkit = self.w_crest_with_rdkit.isChecked()
        b.solvent = self.w_solvent.currentData()
        b.solvation_model = self.w_solvation.currentData() or "alpb"
        b.qm_method = self.qm_level() if self.w_qm_on.isChecked() else ""

    def qm_level(self) -> str:
        """'functional/basis' from the QM page."""
        func = self.w_qm_func.currentText().strip().lower() or "wb97x-d"
        basis = self.w_qm_basis.currentText().strip().lower() or "def2-svp"
        return f"{func}/{basis}"

    @staticmethod
    def _set_combo(combo: QComboBox, data) -> None:
        i = combo.findData(data)
        combo.setCurrentIndex(i if i >= 0 else 0)

    def _update_crest_widgets(self, _index=0) -> None:
        search = self.w_confsearch.currentData()
        on = search in ("crest", "auto")
        self.w_crest_method.setEnabled(on)
        self.w_crest_quick.setEnabled(on)
        self.w_crest_fallback.setEnabled(on)
        self.w_crest_with_rdkit.setEnabled(on)
        self.w_crest_min_rotors.setEnabled(search == "auto")
        self._update_conformer_info()          # crest_info stays enabled: its "More…" link works before CREST is on

    # ------------------------------------------------------------------ methods guide (chem.method_guide)
    def _guide_label(self) -> QLabel:
        """An info label for a pipeline choice: the guide's one-line summary and a "More…" link to the entry."""
        from .collapsible import InfoLabel

        label = InfoLabel()
        label.setWordWrap(True)
        label.setTextFormat(Qt.TextFormat.RichText)
        label.setOpenExternalLinks(False)
        label.setTextInteractionFlags(Qt.TextInteractionFlag.LinksAccessibleByMouse)
        label.linkActivated.connect(self._on_guide_link)
        return label

    def _on_guide_link(self, href: str) -> None:
        if href.startswith("guide:"):
            self.show_methods_guide(href.split(":", 1)[1])

    def show_methods_guide(self, key: str = ""):
        """Help > Methods guide... at entry ``key`` (a guide key, alias or anchor; "" = the index)."""
        from . import method_guide_window

        return method_guide_window.show(self, key)

    def show_user_guide(self, chapter: str = "", anchor: str = ""):
        """Help > User guide... at ``chapter`` (a key, slug, number or title: ``user_guide.get``; "" = the one shown,
        else the first) and its section ``anchor``."""
        from . import user_guide_window

        return user_guide_window.show(self, chapter, anchor)

    @staticmethod
    def _guide_tooltips(combo: QComboBox, table: dict[str, str] | None = None) -> None:
        """Each item's tooltip: its guide entry's one-line summary (``table`` maps item data to entry keys;
        without it the item text is looked up)."""
        for i in range(combo.count()):
            key = table.get(combo.itemData(i), "") if table is not None else ""
            e = guide.ENTRIES.get(key) if key else guide.lookup(combo.itemText(i))
            if e is not None:
                combo.setItemData(i, f"{e.name}: {guide.plain(e.summary)}", Qt.ItemDataRole.ToolTipRole)

    def _method_tooltips(self) -> None:
        for i in range(self.w_method.count()):
            key = self.w_method.itemData(i)
            e = guide.for_engine(key)
            if e is not None:
                note = guide.engine_note(key)
                tip = f"{e.name}: {guide.plain(e.summary)}" + (f"\nThis engine: {guide.plain(note)}" if note else "")
                self.w_method.setItemData(i, tip, Qt.ItemDataRole.ToolTipRole)

    def _update_conformer_info(self, _index=0) -> None:
        for label, table, data in ((self.search_info, guide.CONFORMER_SEARCH_ENTRIES, self.w_confsearch.currentData()),
                                   (self.crest_info, guide.CREST_LEVEL_ENTRIES, self.w_crest_method.currentData())):
            e = guide.ENTRIES.get(table.get(data, ""))
            label.setText(guide.summary_html(e) if e is not None else "")

    def _update_qm_info(self, _text="") -> None:
        for label, combo, what in ((self.qm_func_info, self.w_qm_func, "functional"),
                                   (self.qm_basis_info, self.w_qm_basis, "basis set")):
            text = combo.currentText().strip()
            e = guide.lookup(text) if text else None
            if e is not None:
                label.setText(guide.summary_html(e))
            elif text:
                label.setText(f"No guide entry for {html.escape(text)}: Psi4 takes any {what} it knows. "
                              '<a href="guide:dft">Functionals</a>, <a href="guide:basis-sets">basis sets</a>.')
            else:
                label.setText("")

    def _update_rank_info(self, _index=0) -> None:
        """The Conformer ranking page's info: the guide's summary, what each level needs and whether it is installed
        here (quick checks: no torch import), and what 'auto' picks in the chosen phase."""
        from ..chem import eng_gxtb, eng_tblite

        key = self.w_rank_method.currentData()
        solvent = self.w_solvent.currentData() if hasattr(self, "w_solvent") else ""
        have = {"g-xTB": eng_gxtb.available()[0], "tblite": eng_tblite.available()[0],
                "AIMNet2": engines.available("aimnet2", quick=True)[0]}
        lines = [guide.summary_html(guide.get("conformer-ranking"))]
        if key == "auto":
            pick = ("g-xTB + GFN1-xTB CPCM" if have["g-xTB"] and have["tblite"] else
                    "AIMNet2 + GFN1-xTB CPCM" if have["AIMNet2"] and have["tblite"] else "the refinement") \
                if solvent else ("AIMNet2" if have["AIMNet2"] else "g-xTB" if have["g-xTB"] else "the refinement")
            lines.append(html.escape(f"Here, {'in ' + solvent if solvent else 'in the gas phase'}: {pick} (for "
                                     "molecules its elements, charge and spin allow; the others fall back, noted).",
                                     quote=False))
        needs = {"gxtb+cpcm": ("g-xTB", "tblite"), "gxtb": ("g-xTB",), "aimnet2": ("AIMNet2",),
                 "aimnet2+cpcm": ("AIMNet2", "tblite"), "auto": ()}.get(key, ())
        missing = [n for n in needs if not have[n]]
        if missing:
            lines.append(html.escape("Not installed here: " + ", ".join(missing) + " (molecules fall back to the "
                                     "refinement's ranking, noted).", quote=False))
        if key == "qm" and not (self.w_qm_on.isChecked() if hasattr(self, "w_qm_on") else False):
            lines.append(html.escape("Needs a QM stage (the QM (DFT) page).", quote=False))
        self.rank_info.setText("<br>".join(lines))

    def _update_qm_widgets(self, _checked=False) -> None:
        on = self.w_qm_on.isChecked()
        for w in (self.w_qm_func, self.w_qm_basis, self.w_qm_task, self.w_qm_top, self.w_qm_props, self.w_qm_freq,
                  self.w_qm_cubes):
            w.setEnabled(on)
        self.w_qm_pol.setEnabled(on and self.w_qm_props.isChecked())
        self.w_qm_keep_cubes.setEnabled(on and self.w_qm_cubes.isChecked())

    def current_config(self) -> BuildConfig:
        self._store_stage_values()
        formats = tuple(f for f, cb in self.w_formats.items() if cb.isChecked()) or export.DEFAULT_FORMATS
        if (self.w_freq.isChecked() or (self.w_qm_on.isChecked() and self.w_qm_freq.isChecked())) \
                and "spectrum" not in formats:
            formats = (*formats, "spectrum")
        return BuildConfig.from_settings(
            self.s, refine_top=self.w_refine_top.value(), optimizer=self.w_optimizer.currentData(),
            protonation_method=self.w_prot_method.currentData(), xtb_properties=self.w_xtbprops.isChecked(),
            symmetry_number=self.w_symmetry.value(), formats=formats,
            crest_method=self.w_crest_method.currentData(), crest_quick=self.w_crest_quick.isChecked(),
            crest_fallback="rdkit" if self.w_crest_fallback.isChecked() else "fail",
            qm_task=self.w_qm_task.currentData(), qm_top=self.w_qm_top.value(),
            qm_properties=self.w_qm_props.isChecked(), qm_polarizability=self.w_qm_pol.isChecked(),
            qm_frequencies=self.w_qm_freq.isChecked(), qm_cubes=self.w_qm_cubes.isChecked(),
            qm_keep_cubes=self.w_qm_keep_cubes.isChecked())

    def _refresh_engine_lists(self) -> None:
        """Re-label methods/CREST/QM after the user changed program paths (availability may differ)."""
        from ..chem import crest, qm

        current = self.w_method.currentData()
        self.w_method.blockSignals(True)
        self.w_method.clear()
        for m in method_keys():
            self.w_method.addItem(method_label(m), m)
        self._set_combo(self.w_method, current)
        self.w_method.blockSignals(False)
        self._method_tooltips()
        ok, _why = crest.available()
        for i, (k, label) in enumerate(CONFORMER_SEARCHES):
            if k != "rdkit":
                self.w_confsearch.setItemText(i, label + ("" if ok else " (not installed)"))
        ok, _why = qm.available()
        self.w_qm_on.setText("Run a QM stage" + ("" if ok else " (Psi4 not found)"))
        self._update_engine_info()

    def _update_engine_info(self, _index=0) -> None:
        """The info under Method (the guide's summary, how this engine runs it, availability and solvent warnings),
        under Solvent (the model this engine uses for it) and under Optimizer."""
        key = self.w_method.currentData()
        solvent = self.w_solvent.currentData() if hasattr(self, "w_solvent") else ""
        entry = guide.for_engine(key)
        lines = [guide.summary_html(entry)] if entry is not None else []
        info = engines.all_engines().get(key) if key != "auto" else None
        if key == "auto":
            order = [k for k in engines.AUTO_ORDER if k in engines.all_engines() and engines.available(k, quick=True)[0]]
            lines.append(html.escape("Uses the best installed engine the molecule's elements allow: "
                                     + (" > ".join(engines.ENGINES[k].label for k in order) or "none") + " > MMFF94s.",
                                     quote=False))
        elif info is not None:
            note = guide.engine_note(key)
            lines.append(f"This engine: {html.escape(guide.plain(note), quote=False)}" if note
                         else html.escape(info.description, quote=False))
            ok, why = engines.available(key, quick=True)
            if not ok:
                lines.append(html.escape(f"Not available: {why}", quote=False))
            if solvent and not engines.supports_solvent(key, solvent):
                lines.append(html.escape(f"No implicit solvent model for {solvent}: this engine runs in the gas phase.",
                                         quote=False))
        self.engine_info.setText("<br>".join(lines))
        if hasattr(self, "solvent_info"):
            models = info.solvation if info is not None and engines.supports_solvent(key, solvent) else ()
            self.solvent_info.setText(guide.summary_html(guide.solvation_entry(key, solvent, models)))
        if hasattr(self, "optimizer_info"):
            opt = self.w_optimizer.currentData()
            e = guide.ENTRIES.get(guide.OPTIMIZER_ENTRIES.get(opt, ""))
            text = guide.summary_html(e) if e is not None else ""
            if opt == "native" and key not in ("auto", "mmff") and engines.native_optimizer(key) is None:
                text += "<br>This engine has none: L-BFGS."
            self.optimizer_info.setText(text)

    # ================================================================== hardware
    #: programs whose version the engine lists' labels need (xtb's minimum, MOPAC 22+, g-xTB's start check)
    PROBED_PROGRAMS = ("xtb", "crest", "gxtb", "mopac")

    def _probe_programs(self) -> None:
        """The versions the window was built without (``external.deferred_probes``), in a worker; then the engine
        lists are relabelled. Nothing runs when every version is cached on disk (every start after the first)."""
        from ..chem import external

        if self._closing or not external.uncached_versions(self.PROBED_PROGRAMS):
            return
        w = workers.FunctionWorker(_probe_program_versions, self.PROBED_PROGRAMS)
        workers.start(w, self, on_done=self._on_programs_probed,
                      on_failed=lambda msg: self.log(f"Program version check failed: {msg}"))

    def _on_programs_probed(self, probed) -> None:
        if probed and not self._closing:
            self._refresh_engine_lists()
            if hasattr(self, "rank_info"):
                self._update_rank_info()

    def _detect_hardware(self) -> None:
        """GPU list and the checks that need torch (GFN2's libcint backend), in a child process: the window never
        imports torch just to label them (~500 MB). Engines import it when a run uses them."""
        if self._closing:
            return
        w = workers.FunctionWorker(resources.detect_isolated, cancel=self._probe_cancel)
        w.done.connect(self._on_probe)
        workers.start(w, self, on_failed=lambda msg: self.hw_label.set_text(f"Hardware detection failed: {msg}"))

    def _on_probe(self, result) -> None:
        if result is None or self._closing:
            return                        # cancelled (the window is closing)
        rep, checks = result
        if "libcint" in checks:
            before = engines.libcint_status(check_import=False)
            engines.set_probed_libcint_status(checks["libcint"])
            if engines.libcint_status(check_import=False) != before:
                for i in range(self.w_method.count()):    # the version-based guess was wrong: relabel GFN2
                    self.w_method.setItemText(i, method_label(self.w_method.itemData(i)))
                self._update_engine_info()
        self._on_hardware(rep)

    def gpu_uses(self, rep=None) -> list:
        """What GPU each engine can use here (GPU-LABEL-1): PyTorch from ``rep`` (default: the window's report), the
        MD engines from this machine's profile, read again each time (``machines --refresh`` may have rewritten it)."""
        from .. import gpu_use

        return gpu_use.local_uses(rep if rep is not None else self.report, gpu_setting=self.s.resources.gpu,
                                  gpu_env=getattr(self.s.resources, "gpu_env", "auto"))

    def _on_hardware(self, rep) -> None:
        from .. import gpu_use

        self.report = rep
        threads = self.s.thread_budget_for()
        uses = self.gpu_uses(rep)
        gpu_text = gpu_use.status_text(uses, gpu_use.display_gpu())
        self._hw_text = f"CPU {threads}/{rep.logical_cores} threads | GPU: {gpu_text}"
        self._hw_tip = gpu_use.tooltip(uses) + "\n\n" + rep.summary() + ("\n" + "\n".join(rep.notes) if rep.notes else "")
        self._refresh_hw_label()
        self.log(f"Hardware: {rep.summary()}")
        for n in rep.notes:
            self.log(f"note: {n}")

    def show_hardware_report(self) -> None:
        rep = self.report or resources.detect_light("GPU detection is still running.")
        lines = [rep.summary(), f"OS: {rep.os}{' (WSL2)' if rep.wsl else ''}, Python {rep.python}",
                 f"PyTorch: {rep.torch_version or 'not installed'} ({rep.torch_backend})", "", "GPU use:"]
        lines += [f"  {u.line()}" for u in self.gpu_uses(rep)] + ["", "Engines:"]
        for key, info in engines.ENGINES.items():
            ok, why = engines.available(key, quick=True)
            lines.append(f"  {'✔' if ok else '✖'} {info.label} {why}")
        lines += ["", "Settings: " + str(settings_mod.settings_dir() / settings_mod.SETTINGS_FILE)] + rep.notes
        QMessageBox.information(self, "Hardware report", "\n".join(lines))

    def show_property_finder(self, _checked=False, text: str | None = None) -> None:
        """Tools > Find a property... (``gui.finder_dialog``, FIND-1), its commands for the selected molecule."""
        from . import finder_dialog, lookup_menu

        ident = self.mol_list.current_id() if hasattr(self.mol_list, "current_id") else ""
        finder_dialog.show_for(self, str(lookup_menu.molecule_values(self, ident).get("smiles") or "") if ident else "", text)

    def show_monolayer_calculator(self, _checked=False) -> None:
        """Tools > Monolayer calculator... (``gui.monolayer_dialog``): one modeless dialog that follows the
        selected molecule."""
        from .monolayer_dialog import MonolayerDialog

        dlg = getattr(self, "_monolayer_dialog", None)
        if dlg is None:
            dlg = self._monolayer_dialog = MonolayerDialog(self)
            self.resultChanged.connect(dlg.use_result)
        dlg.use_result(self.current_result())
        dlg.show()
        dlg.raise_()
        dlg.activateWindow()

    def show_measured_properties(self, _checked=False) -> None:
        """Tools > Measured properties... (``gui.measured_dialog``, DATA-1): asked about the selected molecule."""
        from . import lookup_menu, measured_dialog

        ident = self.mol_list.current_id() if hasattr(self.mol_list, "current_id") else ""
        smiles = str(lookup_menu.molecule_values(self, ident).get("smiles") or "") if ident else ""
        measured_dialog.show_for(self, smiles)

    def show_partition_coefficients(self, _checked=False) -> None:
        """Tools > Partition coefficients... (``gui.partition_dialog``, PART-1), with the selected molecule's SMILES."""
        from . import lookup_menu, partition_dialog

        ident = self.mol_list.current_id() if hasattr(self.mol_list, "current_id") else ""
        partition_dialog.show_for(self, str(lookup_menu.molecule_values(self, ident).get("smiles") or "") if ident else "")

    def show_bond_strengths(self, _checked=False) -> None:
        """Tools > Bond strengths... (``gui.bond_dialog``, BDE-1), with the selected molecule's SMILES."""
        from . import bond_dialog, lookup_menu

        ident = self.mol_list.current_id() if hasattr(self.mol_list, "current_id") else ""
        bond_dialog.show_for(self, str(lookup_menu.molecule_values(self, ident).get("smiles") or "") if ident else "")

    def show_pka(self, _checked=False) -> None:
        """Tools > pKa... (``gui.pka_dialog``, PKA-1), with the selected molecule's SMILES."""
        from . import lookup_menu, pka_dialog

        ident = self.mol_list.current_id() if hasattr(self.mol_list, "current_id") else ""
        pka_dialog.show_for(self, str(lookup_menu.molecule_values(self, ident).get("smiles") or "") if ident else "")

    def show_sheet(self, _checked=False) -> None:
        """Tools > Molecule sheet... (``gui.sheet_dialog``, SHEET-1), with the selected molecule."""
        from . import lookup_menu, sheet_dialog

        ident = self.mol_list.current_id() if hasattr(self.mol_list, "current_id") else ""
        v = lookup_menu.molecule_values(self, ident) if ident else {}
        sheet_dialog.show_for(self, str(v.get("smiles") or ""), str(v.get("name") or ident or ""))

    def show_binding_energy(self, _checked=False) -> None:
        """Tools > Binding energy... (``gui.binding_dialog``, BIND-1), with the selected molecule's SMILES."""
        from . import binding_dialog, lookup_menu

        ident = self.mol_list.current_id() if hasattr(self.mol_list, "current_id") else ""
        binding_dialog.show_for(self, str(lookup_menu.molecule_values(self, ident).get("smiles") or "") if ident else "")

    def show_isotherm(self, _checked=False) -> None:
        """Tools > Surface tension isotherm... (``gui.isotherm_dialog``, ISO-1)."""
        from . import isotherm_dialog

        isotherm_dialog.show_for(self)

    # ================================================================== molecules
    def log(self, msg: str) -> None:
        self.log_view.appendPlainText(msg)

    def add_inputs(self, items: list[inputs_mod.MoleculeInput], built: list[MoleculeResult] = ()) -> None:
        """Append molecules (one batched insert, however many) and select the last. Ids are made unique.
        ``built``: results of some of ``items`` (imports), kept in memory since they exist nowhere else."""
        existing = set(self.model.ids())
        rows = []
        for it in items:
            base, n = it.id, 2
            while it.id in existing:
                it.id = f"{base}_{n}"
                n += 1
            existing.add(it.id)
            rows.append(MoleculeRow(id=it.id, name=it.name or "", smiles=it.smiles or "", source=it.source or "",
                                    input=it, fields=molecule_list.posted_fields(it)))
        by_id = {r.id: r for r in rows}
        for res in built:                     # res.input is one of items: already renamed
            self.results.pin(res)
            for k, v in molecule_list.row_updates(res).items():
                setattr(by_id[res.input.id], k, v)
            self.moleculeResult.emit(res)
        self.model.add_rows(rows)
        if rows:
            self.mol_list.select_id(rows[-1].id)
            self.log(f"Added {len(rows)} molecule(s).")

    def add_result(self, res: MoleculeResult) -> None:
        """Add an already-built molecule (e.g. imported from another program's output) and select it."""
        self.add_inputs([res.input], built=[res])   # may rename the id to keep ids unique

    def _current_row(self) -> MoleculeRow | None:
        ident = self.mol_list.current_id()
        return self.model.row(ident) if ident else None

    def _input_of(self, row: MoleculeRow) -> inputs_mod.MoleculeInput:
        """The row's input: in memory, else from its run folder's job table (rows of an opened folder)."""
        if row.input is not None:
            return row.input
        if row.run_dir:
            try:
                found = jobs.load_inputs(row.run_dir, [row.id])
                if found:
                    return found[0]
            except Exception as exc:  # noqa: BLE001 - a moved or locked folder: fall back to the SMILES
                self.log(f"{row.id}: could not read its input from {row.run_dir} ({exc})")
        return inputs_mod.MoleculeInput(id=row.id, smiles=row.smiles, name=row.name, source=row.source)

    def add_from_entry(self) -> None:
        text = self.entry.text().strip()
        if not text:
            return
        self.entry.setEnabled(False)
        self.statusBar().showMessage(f"Looking up {text}...")
        w = workers.FunctionWorker(inputs_mod.parse_text, text)  # names go to PubChem: keep the UI responsive

        def done(items):
            self.entry.setEnabled(True)
            self.entry.clear()
            self.statusBar().clearMessage()
            self.add_inputs(items)

        def failed(msg):
            self.entry.setEnabled(True)
            self.statusBar().clearMessage()
            QMessageBox.warning(self, "Add molecule", msg)

        workers.start(w, self, on_done=done, on_failed=failed)   # relayed: the callbacks touch widgets

    def open_files(self, paths: list[str] | None = None) -> None:
        """Read structure files, lists and tables (``inputs.read_raw``), ask for the import options when a file has
        choices (``gui.import_options``), then apply them off the GUI thread. Calculation outputs and Spartan
        documents go to File > Import calculation output."""
        from . import import_action
        from . import import_options as import_gui

        if not paths:
            patterns = " ".join(f"*{ext}" for ext in sorted(inputs_mod.FILE_TYPES))
            outputs = " ".join(f"*{ext}" for ext in import_gui.CALCULATION_OUTPUTS)
            paths, _ = QFileDialog.getOpenFileNames(
                self, "Open structures", "", f"Structures, lists and tables ({patterns});;Calculation outputs "
                f"({outputs});;All files: other formats through Open Babel, when installed (*)")
        if not paths:
            return
        outputs = [p for p in paths if import_gui.is_calculation_output(p)]
        if outputs:
            import_action.import_files(self, outputs)
            paths = [p for p in paths if p not in outputs]
            if not paths:
                return
        sheet = self.csv_sheet.text().strip() or None
        if sheet is not None and sheet.isdigit():
            sheet = int(sheet)
        opts = dict(smiles_col=self.csv_smiles_col.text().strip() or None, id_col=self.csv_id_col.text().strip() or None,
                    sheet=sheet, smiles_preference=self.smiles_pref.currentData())

        def read_all():  # off the GUI thread: a CompTox table can have thousands of rows to parse
            out, messages, errors = [], [], []
            for p in paths:
                try:
                    out += inputs_mod.read_raw(p, log=messages.append, **opts)
                except Exception as exc:
                    errors.append(f"{Path(p).name}: {exc}")
            return out, messages, errors

        def done(result):
            items, messages, errors = result
            self.statusBar().clearMessage()
            for m in messages:
                self.log(m)
            if errors:
                QMessageBox.warning(self, "Open", "\n".join(errors))
            if items:
                options = import_gui.choose(self, self.s, items, [Path(p).name for p in paths])
                if options is not None:
                    self._import_inputs(items, options)

        self.statusBar().showMessage(f"Reading {len(paths)} file(s)...")
        w = workers.FunctionWorker(read_all)
        workers.start(w, self, on_done=done, on_failed=lambda msg: QMessageBox.warning(self, "Open", msg))

    def _import_inputs(self, items: list, options) -> None:
        """Apply import options (2D -> 3D embeds each structure: a worker thread) and add the molecules."""
        from ..chem import import_options

        messages: list[str] = []
        self.statusBar().showMessage(f"Importing {len(items)} structure(s)...")

        def done(out):
            self.statusBar().clearMessage()
            for m in messages:
                self.log(m)
            self.add_inputs(out)

        def failed(msg):
            self.statusBar().clearMessage()
            QMessageBox.warning(self, "Open", msg)

        w = workers.FunctionWorker(import_options.apply, items, options, messages.append)
        workers.start(w, self, on_done=done, on_failed=failed)

    def remove_selected(self) -> None:
        ids = [i for i in self.mol_list.selected_ids() if i not in self.running]
        self.model.remove_ids(ids)
        for ident in ids:
            self.results.discard(ident)

    def clear_all(self) -> None:
        if self.worker is not None:
            return
        self.model.clear()
        self.results.clear()
        self.run_folder = None
        self.conf_table.setRowCount(0)
        if not self.kit_owns_view():          # an open Model Kit edit keeps its model in the views
            self.viewer.clear()
            self.viewer2d.clear()
        self._shown_key = None
        self._shown_res = self.shown_mol = None
        self.mol_info.setText("")
        self._clear_notes()
        self.props_view.setText("")
        self._update_molecule_status()
        self.setWindowTitle(f"QuantaBench {__version__}")

    def selected_input(self) -> inputs_mod.MoleculeInput | None:
        row = self._current_row()
        return self._input_of(row) if row is not None else None

    # -- results are read from their folders on selection, one at a time, off the GUI thread
    def _request_load(self, ident: str) -> None:
        self._wanted = ident
        if self._loading is None:
            self._start_load(ident)

    def _start_load(self, ident: str) -> None:
        row = self.model.row(ident)
        if row is None or self._closing:
            self._wanted = None
            return
        self._loading = ident
        w = workers.FunctionWorker(molecule_list.load_result, row.id, row.folder, row.run_dir, row.input)
        workers.start(w, self, on_done=self._on_loaded, on_failed=self._on_load_failed)

    def _on_loaded(self, res: MoleculeResult) -> None:
        ident, self._loading = self._loading, None
        if self.model.row(ident) is not None and res is not None:
            self.results.put(res)
            self.moleculeResult.emit(res)
        self._after_load(ident)

    def _on_load_failed(self, msg: str) -> None:
        ident, self._loading = self._loading, None
        row = self.model.row(ident)
        if row is not None:
            self.log(f"{ident}: could not read its result from {row.folder or row.run_dir}: {msg}")
            stand_in = self.results.stand_in(row)
            stand_in.status, stand_in.error = "ok", f"Built, but its files could not be read: {msg}"
            self.results.put(stand_in)       # not retried on every selection; reopening the folder does
        self._after_load(ident)

    def _after_load(self, ident: str) -> None:
        wanted, self._wanted = self._wanted, None
        if self._closing:
            return
        if self.mol_list.current_id() == ident:
            self._on_molecule_selected()
        if wanted and wanted != ident and self.results.cached(wanted) is None and self.results.loadable(wanted):
            self._request_load(wanted)

    def _on_molecule_selected(self, *_args) -> None:
        row = self._current_row()
        if row is None:
            return
        res = self.results.cached(row.id)
        if res is None and row.status == "ok" and not row.stage and self.results.loadable(row.id):
            self._request_load(row.id)       # shown when read (a few ms); the views keep the last one meanwhile
            self.input_detail.setText(f"<b>{row.id}</b> {row.name}<br>SMILES: {row.smiles}")
            self.mol_info.setText(f"<b>{row.id}</b>: reading the results...")
            self._clear_notes()
            self._fill_conformers(None)
            self._shown_res = None
            return
        if res is None and row.status in ("failed", "cancelled"):
            res = self.results.stand_in(row)
        inp = res.input if res is not None else self._input_of(row)
        self.input_detail.setText(f"<b>{inp.id}</b> {inp.name}<br>SMILES: {inp.smiles}<br>Source: {inp.source}")
        self._update_stage_status(res)
        self._fill_conformers(res)
        built = _built(res)
        self._shown_res = res if built else None
        if built:
            self._show_info(res)
        else:
            self.mol_info.setText(res.error if res and res.error else "Not built yet. Press Run.")
            self._clear_notes()
            self.props_view.setText("")
        if self._surface_preview or self.kit_owns_view():
            self.resultChanged.emit(res if built else None)
            return                       # the open Surface Builder or Model Kit edit owns the 3D view until it ends
        key = (inp.id, res if built else None)
        if self._shown_key is None or self._shown_key[0] != key[0] or self._shown_key[1] is not key[1]:
            # Indices belong to the previous structure. The input preview (AddHs of the raw input) and the
            # built molecule (standardized, protonated) number their atoms differently, so a swap from
            # preview to built, or to a rebuilt result, clears the selection too.
            self.selection.clear()
            self._shown_key = key
        if built:
            self._show_conformer(res, 0, reset_camera=True)
        else:
            self._preview_input(inp)
        self.playback.refresh_label()              # _shown_res is set now: the ΔE of conformer 1
        self._update_molecule_status()
        self.resultChanged.emit(res if built else None)   # after the views: panels add to the 3D scene

    def kit_owns_view(self) -> bool:
        """A Model Kit edit is open (``gui.model_kit``): the views show its model, not the selected molecule."""
        kit = getattr(self, "model_kit", None)
        return kit is not None and kit.active

    def _show_conformer(self, res: MoleculeResult, row: int, reset_camera: bool) -> None:
        """Show conformer ``row`` of a built molecule in both views, with its charges when it has them."""
        if self.kit_owns_view():
            return
        c = res.conformers[row]
        self.viewer.show_rdkit(res.mol, c.conf_id, reset_camera=reset_camera, charges=c.charges)
        self.viewer2d.show_rdkit(res.mol, c.conf_id, reset_camera=reset_camera)
        self.shown_mol = res.mol
        self._apply_2d_options(c.charges)

    def _preview_input(self, inp) -> None:
        """Quick single-conformer preview so the user sees something right away."""
        if self.kit_owns_view():
            return
        try:
            from rdkit import Chem
            from rdkit.Chem import AllChem

            mol = inp.to_mol()
            if mol.GetNumConformers() == 0 or not mol.GetConformer().Is3D():
                mol = Chem.AddHs(mol)
                if AllChem.EmbedMolecule(mol, randomSeed=1) != 0:
                    return
                AllChem.MMFFOptimizeMolecule(mol)
            self.viewer.show_rdkit(mol, -1)
            self.viewer2d.show_rdkit(mol, -1)
            self.shown_mol = mol
            self._apply_2d_options(None)
        except Exception as exc:
            self.log(f"preview failed for {inp.id}: {exc}")

    def show_structure(self, mol, charges=None, name: str = "") -> bool:
        """Show ``mol`` (explicit hydrogens, one conformer) in both views in place of the selected molecule: a molecule of an MD
        run folder, or the form a force field typed when it is not the one in the list (``gui.forcefield_panel``). The status bar
        gives its ``name``, and the conformer table and the playback bar are empty meanwhile: they are the list's molecule's. False
        while the Surface Builder or a Model Kit edit owns the view. ``show_selected`` goes back."""
        if self._surface_preview or self.kit_owns_view():
            return False
        self.selection.clear()                     # the numbers of another structure
        self._shown_key = self._shown_res = None
        self._fill_conformers(None)
        self._structure = (name, charges)
        self.viewer.show_rdkit(mol, -1, charges=charges)
        self.viewer2d.show_rdkit(mol, -1)
        self.shown_mol = mol
        self._apply_2d_options(charges)
        self._update_molecule_status()
        return True

    def structure_shown(self) -> bool:
        """The views show a molecule of ``show_structure``, not the list's."""
        return self._shown_key is None and self.shown_mol is not None and not self._surface_preview and not self.kit_owns_view()

    def show_selected(self) -> None:
        """The molecule selected in the list back in the views, after ``show_structure``; empty views when none is selected."""
        if self._shown_key is not None or self._surface_preview:
            return
        if self._current_row() is not None:
            self._on_molecule_selected()
        elif self.structure_shown():
            self.selection.clear()
            self.viewer.clear()
            self.viewer2d.clear()
            self.shown_mol = None
            self._update_molecule_status()

    def _show_info(self, res: MoleculeResult) -> None:
        d = res.descriptors
        u = self.energy_display()
        info = engines.all_engines().get(res.method)
        bits = [f"<b>{res.input.id}</b> {d.get('formula', '')}, charge {res.charge:+d}",
                f"{info.label} on {res.device}" if info is not None else res.method,
                f"{res.n_embedded} embedded → {len(res.conformers)} conformers"
                if res.conformer_search != "imported" else res.input.source]
        if res.solvent:
            bits[1] += f", {res.solvent} (implicit)"
        for key, label, unit in (("volume_A3_boltz", "Volume", "Å³"), ("sasa_A2_boltz", "SASA", "Å²"),
                                 ("dipole_debye_boltz", "Dipole", "D"), ("xtb_dipole_debye", "Dipole (xTB)", "D"),
                                 ("xtb_polarizability_iso_A3", "Polarizability (xTB)", "Å³"),
                                 ("qm_dipole_debye", "Dipole (QM)", "D"),
                                 ("qm_polarizability_iso_A3", "Polarizability (QM)", "Å³"),
                                 ("qm_surf_volume_A3", "Volume, 0.002 au (QM)", "Å³"),
                                 ("qm_gap_ev", "HOMO-LUMO gap (QM)", "eV")):     # an orbital energy: stays in eV
            if isinstance(d.get(key), (int, float)):
                bits.append(f"{label}: {d[key]:.2f} {unit}")
        if res.qm:
            e = res.qm.get("energy_ev")
            bits.append(f"QM: {res.qm.get('level', '')} ({res.qm.get('program', '')})"
                        + (f", E = {u.with_unit(e, units.EV, 'absolute', 5)}" if isinstance(e, (int, float))
                           else ""))
        vib = res.vibrations
        thermo = (vib or {}).get("thermo")
        if thermo:
            bits.append(f"ZPE {u.with_unit(thermo['zpe_kcal'], units.KCAL, 'relative', 2)}, "
                        f"S {u.entropy_text(thermo['entropy_cal_molK'], 1)}, "
                        f"G − E {u.with_unit(thermo['g_corr_kcal'], units.KCAL, 'relative', 2)} "
                        f"at {thermo['temperature_k']:.0f} K"
                        + (f"; <b>{vib['n_imaginary']} imaginary</b>" if vib["n_imaginary"] else ""))
        self.mol_info.setText("<br>".join(bits))
        self.mol_notes.set_notes(res.notes)
        self.mol_details.set_summary(f"{res.input.id} · {d.get('formula', '')}"
                                     + (f" · {len(res.conformers)} conformer(s)" if res.conformers else ""))
        lines = []
        if thermo:
            def corr(key):            # H − E, G − E: a relative energy, with its unit when it differs from H's
                text = u.text(thermo[key], units.KCAL, "relative", 3)
                return text if u.relative == u.absolute else f"{text} {u.label('relative')}"

            lines += [f"<b>Thermochemistry</b> ({vib['method']}, {vib['hessian_method']} Hessian, "
                      f"{thermo['temperature_k']:.2f} K, {'qRRHO' if thermo['qrrho'] else 'RRHO'})",
                      f"ZPE: {u.with_unit(thermo['zpe_kcal'], units.KCAL, 'relative', 3)}",
                      f"H: {u.with_unit(thermo['enthalpy_kcal'], units.KCAL, 'absolute', 3)} "
                      f"(H − E {corr('h_corr_kcal')})",
                      f"S: {u.entropy_text(thermo['entropy_cal_molK'], 3)}",
                      f"G: {u.with_unit(thermo['gibbs_kcal'], units.KCAL, 'absolute', 3)} "
                      f"(G − E {corr('g_corr_kcal')})",
                      f"{vib['n_modes']} modes, {vib['n_imaginary']} imaginary, lowest "
                      f"{vib['lowest_freq_cm1']:.1f} cm⁻¹", ""]
        lines += [f"{k}: {v:.4g}" if isinstance(v, float) else f"{k}: {v}" for k, v in d.items()
                  if not k.startswith("vib_")]
        self.props_view.setText("<br>".join(lines))

    def _update_stage_status(self, res: MoleculeResult | None) -> None:
        for key, it in self.stage_items.items():
            text = ""
            if res is not None:
                t = res.timings.get(key if key != "properties" else "descriptors")
                if t is not None:
                    text = f"{STATUS_ICON['ok']} {t:.1f} s"
                elif key == "input":
                    text = STATUS_ICON["ok"]
                elif key == "export" and res.files:
                    text = f"{STATUS_ICON['ok']} {len(res.files)} files"
                elif res.status == "failed":
                    text = STATUS_ICON["failed"]
            it.set_status(text)

    def _fill_conformers(self, res: MoleculeResult | None) -> None:
        self.conf_table.blockSignals(True)
        self.conf_table.setRowCount(0)
        if res and res.status == "ok":
            self.conf_table.setRowCount(len(res.conformers))
            u = self.energy_display()
            for r, c in enumerate(res.conformers):
                vals = [str(c.rank + 1), u.text(c.rel_kcal, units.KCAL, "relative", 2), f"{100 * c.weight:.1f}",
                        u.text(c.energy_ev, units.EV, "absolute", 5),
                        "yes" if c.converged else "no", str(c.steps),
                        f"{c.dipole_debye:.2f}" if c.dipole_debye is not None else "",
                        u.text(c.rank_energy_ev, units.EV, "absolute", 5) if c.rank_energy_ev is not None else "",
                        u.text(c.refine_rel_kcal, units.KCAL, "relative", 2) if c.refine_rel_kcal is not None
                        else ""]
                for col, v in enumerate(vals):
                    item = QTableWidgetItem(v)
                    item.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                    self.conf_table.setItem(r, col, item)
        self.conf_table.blockSignals(False)
        n = len(res.conformers) if res and res.status == "ok" else 0
        if self.playback.kind == "Conformer":
            self.playback.set_count(n, self._conformer_detail)

    def _on_conformer_selected(self, row, _col, _prow, _pcol) -> None:
        res = self._shown_res
        if res and 0 <= row < len(res.conformers) and not self._surface_preview:
            self._show_conformer(res, row, reset_camera=False)
        if self.playback.kind == "Conformer" and 0 <= row < self.playback.count():
            self.playback.set_index(row)
        self._update_molecule_status()

    def _clear_notes(self) -> None:
        if hasattr(self, "mol_notes"):
            self.mol_notes.set_notes([])
            self.mol_details.set_summary("")

    # ------------------------------------------------------------------ stage sections (UI-8)
    @staticmethod
    def _change_signals(page: QWidget) -> list:
        """The signals of a stage page's fields that change its summary."""
        out = []
        for wdg in page.findChildren(QWidget):
            for name in ("currentIndexChanged", "valueChanged", "toggled", "textChanged"):
                if isinstance(wdg, (QComboBox, QSpinBox, QDoubleSpinBox, QCheckBox, QLineEdit)) and hasattr(wdg, name):
                    out.append(getattr(wdg, name))
                    break
        return out

    def _stage_info(self, key: str, tip: str) -> str:
        if key == "export":
            return tip + ":<br>" + "<br>".join(f"<b>{fmt}</b>: {desc}" for fmt, desc in export.FORMATS.items())
        return tip

    def stage_summary(self, key: str) -> str:
        """The one line a stage's header shows: the settings that matter most."""
        def combo(name):
            wdg = getattr(self, name, None)
            return wdg.currentText() if isinstance(wdg, QComboBox) else ""

        def on(name):
            wdg = getattr(self, name, None)
            return bool(wdg is not None and wdg.isChecked())

        def val(name, fmt="{:g}"):
            wdg = getattr(self, name, None)
            return fmt.format(wdg.value()) if wdg is not None else ""

        if key == "input":
            n = self.model.rowCount() if hasattr(self, "model") else 0
            return f"{n:,} molecule(s)"
        if key == "prepare":
            parts = [f"pH {val('w_ph')}, {combo('w_prot_method')}" if on("w_protonate") else "as drawn"]
            if on("w_desalt"):
                parts.append("largest fragment")
            return " · ".join(parts)
        if key == "conformers":
            data = self.w_confsearch.currentData() if hasattr(self, "w_confsearch") else "rdkit"
            crest = "CREST " + combo("w_crest_method").split(" (")[0] + (" + RDKit" if on("w_crest_with_rdkit") else "")
            if data == "crest":
                return f"{crest} · up to {val('w_maxconf')}"
            if data == "auto":
                return f"Auto: {crest} from {val('w_crest_min_rotors')} rotors · RDKit up to {val('w_maxconf')}"
            return f"RDKit ETKDG · up to {val('w_maxconf')}"
        if key == "refine":
            return f"{combo('w_method').split(' (')[0]} · {combo('w_solvent')} · lowest {val('w_refine_top')}"
        if key == "rank":
            return combo("w_rank_method").split(" (")[0]
        if key == "properties":
            parts = [x for x, ok in (("xTB properties", on("w_xtbprops")), ("frequencies", on("w_freq"))) if ok]
            return " · ".join(parts) or "descriptors"
        if key == "qm":
            if not on("w_qm_on"):
                return "off"
            return f"{combo('w_qm_func')}/{combo('w_qm_basis')} · {combo('w_qm_task')}"
        if key == "export":
            fmts = [f for f, cb in getattr(self, "w_formats", {}).items() if cb.isChecked()]
            return ", ".join(fmts) if fmts else "no files"
        return ""

    def _update_stage_summary(self, key: str) -> None:
        sec = self.stage_items.get(key) if hasattr(self, "stage_items") else None
        if sec is not None:
            sec.set_summary(self.stage_summary(key))

    # ================================================================== running
    def request_run(self, selected_only: bool = False) -> None:
        """Run all / Run selected / F5: the review of the molecules first (``gui.review_panel``, which starts
        ``run_build`` from its window), else ``run_build`` at once. ``run_build`` itself never asks."""
        review = getattr(self, "review_before_run", None)
        ids = self.mol_list.selected_ids() if selected_only else self.model.ids()
        if ids and self.worker is None and review is not None and review(selected_only):
            return
        self.run_build(selected_only)

    def run_build(self, selected_only: bool = False) -> None:
        if self.worker is not None:
            return
        ids = self.mol_list.selected_ids() if selected_only else self.model.ids()
        if not ids:
            QMessageBox.information(self, "Run", "Add a molecule first (SMILES, name, or a file).")
            return
        cfg = self.current_config()
        settings_mod.save(self.s)
        todo, cfg, run_dir = self.prepare_run(ids, cfg)
        self.submit_job(todo, cfg, run_dir, ids, name=f"{'Run selected' if selected_only else 'Run all'}: "
                        f"{len(ids):,} molecule{'s' if len(ids) != 1 else ''}")

    def prepare_run(self, ids: list[str], cfg: BuildConfig, transform=None) -> tuple:
        """(molecules, configuration, run folder) for a build of ``ids``: the inputs (or, for rows of an opened run
        folder, a callable that reads them on the worker thread), ``cfg`` with a project's runs folder, and a callable
        that makes the run folder when the build starts (a batch, or any build in a project) or None. ``transform``:
        applied to the inputs (the job dialog's charge, multiplicity and starting coordinates)."""
        from functools import partial

        rows = [self.model.row(i) for i in ids]
        project_runs = self.project.runs_dir() if getattr(self, "project", None) is not None else None
        if project_runs is not None:           # a project's builds write into it (UI-2), each through a run folder
            from dataclasses import replace as _replace

            cfg = _replace(cfg, output_dir=str(project_runs))
        if all(r.input is not None for r in rows):
            todo = [r.input for r in rows]
            if transform is not None:
                todo = transform(todo)
        else:       # rows of an opened run folder: their inputs are read from its job table on the worker thread
            todo = partial(molecule_list.gather_inputs,
                           [(r.id, r.run_dir, r.input, r.smiles, r.name, r.source) for r in rows])
            if transform is not None:
                todo = partial(_then, todo, transform)
        run_dir = None
        if (len(rows) > 1 or project_runs is not None) and cfg.write_files:
            # a batch goes through a job table: resumable, results stay on disk (in a project: every build)
            from ..chem.pipeline import new_run_dir

            run_dir = partial(new_run_dir, cfg.output_dir or self.s.output_path(),
                              f"batch_{len(rows)}" if len(rows) > 1 else f"build_{rows[0].id}")
        return todo, cfg, run_dir

    def submit_job(self, todo, cfg: BuildConfig, run_dir, ids: list[str], *, name: str, total: int = 0,
                   done: int = 0, **meta):
        """Hand a build to the job queue (``gui.job_queue``; it starts at once when nothing runs). Without the queue
        (the job monitor failed to install) the build starts directly, as before UI-5."""
        queue = getattr(self, "job_queue", None)
        if queue is None:
            if self.worker is not None:
                return None
            self._start_worker(todo, cfg, run_dir() if callable(run_dir) else run_dir, ids,
                               total=total or len(ids), done=done)
            return None
        from .job_queue import Job

        return queue.submit(Job(name=name, ids=list(ids), cfg=cfg, todo=todo, run_dir=run_dir,
                                total=total or len(ids), done_before=done, **meta))

    def run_md_folder(self, folder=None):
        """Simulate > Run MD folder... (SIM-1): an MD run folder as a job (``gui.job_monitor.run_md_folder``)."""
        from .job_monitor import run_md_folder

        return run_md_folder(self, folder)

    def _start_job(self, job) -> None:
        """The job queue's way to run a job: one build, as Run all always started it."""
        self._start_worker(job.todo, job.cfg, job.output_dir, job.ids, total=job.total, done=job.done_before)

    def _can_start_job(self) -> bool:
        return self.worker is None and not self._closing and not self._quit_pending

    def _start_worker(self, todo, cfg: BuildConfig, run_dir: Path | None, ids: list[str], total: int,
                      done: int) -> None:
        self.worker = workers.BuildWorker(todo, cfg, run_dir=run_dir)
        self.worker.progress.connect(self._on_progress)
        self.worker.log.connect(self.log)
        self.worker.molecule_done.connect(self._on_molecule_done)
        self.worker.finished.connect(self._on_finished)
        self.worker.failed.connect(self._on_failed)
        queue = getattr(self, "job_queue", None)
        if queue is not None and queue.running is not None:
            queue.attach(self.worker)            # before the thread starts: no signal is missed
        self._batch_dir = Path(run_dir) if run_dir is not None else None
        self._batch_ids = list(ids)
        self.running = dict.fromkeys(ids, "queued")
        self.model.update_many(ids, stage="queued")
        self._set_running(True)
        self.progress.setRange(0, max(1, total))
        self.progress.setValue(done)
        self.bottom_tabs.setCurrentWidget(self.log_view)
        workers.start(self.worker, self)

    def cancel_build(self, _checked=False, confirm: bool = True) -> None:
        if self.worker is None:
            return
        remaining = len(self.running)
        if confirm and remaining > 1 and QMessageBox.question(
                self, "Cancel build", f"Stop the build? {remaining} molecule(s) have not finished.\n"
                "Finished molecules are kept; Build > Resume run folder (or quantabench-cli build --resume) "
                "continues the batch.") != QMessageBox.StandardButton.Yes:
            return
        self.worker.cancel()
        self.log("Cancelling after the current step...")
        queue = getattr(self, "job_queue", None)
        if queue is not None:
            queue.cancel_requested()

    # ================================================================== run folders
    def open_run_folder(self, _checked=False, folder: str | Path | None = None) -> None:
        """List the molecules of a run folder (finished or partial) from its job table, or the summary.csv of a
        non-resumable batch. Only light rows are read (a 14,000-molecule folder in well under a second); each
        molecule's full result is read from its folder when it is selected."""
        if self.worker is not None:
            QMessageBox.information(self, "Open run folder", "Wait for the build to finish (or cancel it) first.")
            return
        if not folder:
            folder = QFileDialog.getExistingDirectory(self, "Open run folder", str(self.s.output_path()))
        if not folder:
            return
        folder = Path(folder)
        if not (folder / jobs.DB_NAME).is_file() and not (folder / "summary.csv").is_file():
            QMessageBox.warning(self, "Open run folder", f"{folder} is not a QuantaBench run folder "
                                f"(no {jobs.DB_NAME} or summary.csv).")
            return
        n = self.model.rowCount()
        if n and QMessageBox.question(self, "Open run folder", f"Replace the {n:,} molecule(s) in the list with "
                                      f"those of {folder.name}?") != QMessageBox.StandardButton.Yes:
            return
        self.statusBar().showMessage(f"Reading {folder}...")

        def failed(msg):
            self.statusBar().clearMessage()
            QMessageBox.warning(self, "Open run folder", msg)

        workers.start(workers.FunctionWorker(molecule_list.read_run_folder, folder), self,
                      on_done=lambda value: self._on_run_folder_read(folder, value), on_failed=failed)

    def _on_run_folder_read(self, folder: Path, value) -> None:
        rows, status = value
        self.statusBar().clearMessage()
        if self.worker is not None or self._closing:
            return
        self.clear_all()
        self.model.set_rows(rows)
        self.run_folder = self.last_run_dir = folder
        self.out_label.setText(f"Run folder: {folder}")
        self.setWindowTitle(f"QuantaBench {__version__} - {folder.name}")
        self.log(f"Opened {folder}: " + (status.summary() if status is not None else
                                          f"{len(rows)} molecule(s) from summary.csv (no job table: not resumable)"))
        if status is not None and status.remaining and not status.active:
            self.log("  Build > Resume run folder continues the unfinished ones with the folder's settings.")
        if rows:
            self.mol_list.setCurrentRow(0)
        self._update_counts()
        self.runFolderOpened.emit(folder)

    def resume_run(self, _checked=False, folder: str | Path | None = None) -> None:
        """Continue the unfinished molecules of the opened run folder (or of the last batch) with the science
        settings stored in it (method, conformers, solvent, ...); threads, GPU and lanes are this machine's."""
        if self.worker is not None:
            return
        folder = Path(folder) if folder else (self.run_folder or self.last_run_dir)
        if folder is None or not (folder / jobs.DB_NAME).is_file():
            QMessageBox.information(self, "Resume run folder", "Open a run folder first (File > Open run folder...): "
                                    "the folder of a batch, with its jobs.sqlite.")
            return
        try:
            st = jobs.open_run(folder)
        except (OSError, ValueError) as exc:
            QMessageBox.warning(self, "Resume run folder", str(exc))
            return
        if st.active:
            QMessageBox.warning(self, "Resume run folder", f"{folder} is being run by another process right now.")
            return
        if not st.remaining:
            QMessageBox.information(self, "Resume run folder", f"Every molecule of {folder.name} is finished "
                                    f"({st.summary()}).")
            return
        cfg = jobs.stored_config(st.config, BuildConfig.from_settings(self.s))
        ids = [r.id for r in self.model.rows()
               if r.status not in ("ok", "failed") and Path(r.run_dir or "") == folder]
        self.log(f"Resuming {folder}: {st.remaining} molecule(s) to do, method {cfg.method}")
        self.submit_job(None, cfg, folder, ids, name=f"Resume {folder.name}: {st.remaining:,} to do",
                        total=st.total, done=st.finished)

    def _set_running(self, on: bool) -> None:
        self.progress.setVisible(on)
        for w in (self.run_btn, self.run_sel_btn, self.a_run):
            w.setEnabled(not on)
        self.cancel_btn.setEnabled(on)
        self.a_cancel.setEnabled(on)

    def _on_progress(self, i, n, stage, ident) -> None:
        if self.progress.maximum() != n:
            self.progress.setMaximum(max(1, n))
        if stage in ("ok", "failed", "cancelled"):
            self.progress.setValue(i)
            return
        self.running[ident] = stage
        self.model.update(ident, stage=stage)
        self.statusBar().showMessage(f"[{i + 1}/{n}] {ident}: {stage}")

    def _on_molecule_done(self, res: MoleculeResult) -> None:
        """A finished molecule becomes a summary row; its full result is kept only if it is selected (or exists
        nowhere else), so a batch of any size runs with flat memory."""
        ident = res.input.id
        self.running.pop(ident, None)
        if self.model.row(ident) is None and (res.input.meta or {}).get("qb_counterion_of"):
            # a counter-ion entry the run added (Settings > Build defaults, chem.salts): a row of its own
            inp = res.input
            self.model.add_rows([MoleculeRow(id=ident, name=inp.name or "", smiles=inp.smiles or "",
                                             source=inp.source or "", input=inp,
                                             fields=molecule_list.posted_fields(inp))])
            self._batch_ids.append(ident)
        fields = molecule_list.row_updates(res)
        if self._batch_dir is not None:
            fields["run_dir"] = str(self._batch_dir)
        self.model.update(ident, **fields)
        self.moleculeResult.emit(res)                # the table keeps its values (numbers, not the result)
        selected = self.mol_list.current_id() == ident
        self.results.discard(ident)                  # an older result of it must not come back from the cache
        if res.status == "ok" and not fields["folder"]:
            self.results.pin(res)                    # nothing on disk (file writing off): memory is all there is
        elif selected:
            self.results.put(res)
        if selected:
            self._on_molecule_selected()

    def _end_batch(self) -> None:
        ids = list(self.running)
        self.running.clear()
        self.model.update_many(ids, stage="")        # queued but not started (cancel, failure)
        if self._batch_dir is not None and (self._batch_dir / jobs.DB_NAME).is_file():
            self.model.update_many(self._batch_ids, run_dir=str(self._batch_dir))   # Resume finds them
        self._batch_dir, self._batch_ids = None, []
        self._count_timer.stop()
        self._update_counts()                        # the final counts now, not after the debounce
        self.worker = None

    def _on_finished(self, results, run_dir) -> None:
        self._end_batch()
        self._set_running(False)
        queue = getattr(self, "job_queue", None)
        if queue is not None:
            queue.ended(True, run_dir=run_dir)      # the next queued job starts after this event
        self.last_run_dir = run_dir or self.last_run_dir
        ok = sum(r.status == "ok" for r in results)
        fell_back = fallback_count(results)
        if fell_back:
            self.log(f"WARNING: {fell_back} of {len(results)} molecule(s) got RDKit conformers because CREST failed "
                     "(their notes, summary.csv conformer_fallback)")
        if self._quit_pending:
            return                       # closing: keep "Closing after the current step..." on screen
        self.statusBar().showMessage(f"Done: {ok}/{len(results)} built"
                                     + (f", {fell_back} with RDKit conformers (CREST failed)" if fell_back else "")
                                     + (f", saved to {run_dir}" if run_dir else ""), 15000)
        if run_dir:
            self.out_label.setText(f"Last run: {run_dir}")
        self.bottom_tabs.setCurrentWidget(self.conf_table)

    def _on_failed(self, msg) -> None:
        self._end_batch()
        self._set_running(False)
        queue = getattr(self, "job_queue", None)
        if queue is not None:
            queue.ended(False, error=msg)
        self.log(msg)
        if not self._quit_pending:
            QMessageBox.critical(self, "Build failed", msg.splitlines()[0])

    # ================================================================== export & tools
    def export_selected(self) -> None:
        res = self._full_current()
        if res is None:
            QMessageBox.information(self, "Export", "Select a molecule that has been built.")
            return
        folder = QFileDialog.getExistingDirectory(self, "Export to folder", str(self.s.output_path()))
        if not folder:
            return
        formats = tuple(f for f, cb in self.w_formats.items() if cb.isChecked()) or export.DEFAULT_FORMATS
        files = export.write_molecule(res, Path(folder), formats)
        self.log(f"Exported {len(files)} files to {folder}")

    def open_output_folder(self) -> None:
        folder = self.last_run_dir or self.s.output_path()
        Path(folder).mkdir(parents=True, exist_ok=True)
        QDesktopServices.openUrl(QUrl.fromLocalFile(str(folder)))

    def save_screenshot(self) -> None:
        path, _ = QFileDialog.getSaveFileName(self, "Save screenshot", "quantabench.png",
                                              "3D view, PNG (*.png);;2D structure, SVG (*.svg);;2D structure, PNG (*.2d.png)")
        if not path:
            return
        if path.endswith(".svg") or path.endswith(".2d.png"):
            self.viewer2d.export(path, background="white" if path.endswith(".png") else None)
        else:
            self.viewer.screenshot(path)

    def _selected_atoms(self):
        res = self._full_current()
        if res is None:
            return None, "", None
        best = res.conformers[0]
        atoms = export.mol_to_atoms(res.mol, best.conf_id)
        if best.charges is not None:
            atoms.set_initial_charges(best.charges)
        return atoms, res.input.id, res

    def open_surface_builder(self) -> None:
        """Modeless, so the 3D view stays usable: Move mode grabs the adsorbate, and every finished drag
        updates the dialog's system (Save and the LAMMPS export write the moved coordinates)."""
        from .surface_dialog import SurfaceDialog

        if self.surface_dialog is not None:
            self.surface_dialog.raise_()
            self.surface_dialog.activateWindow()
            return
        if self.kit_owns_view():
            QMessageBox.information(self, "Surface builder", "A Model Kit edit is open: add it to the list or close "
                                    "it first (Model Kit dock).")
            return
        atoms, name, _ = self._selected_atoms()
        dlg = SurfaceDialog(atoms, name, preview_cb=self._preview_surface, parent=self,
                            gpu=self.s.resources.gpu != "off")
        dlg.setModal(False)
        dlg.moveModeRequested.connect(lambda on: self.set_view_mode("move" if on else "rotate"))
        self.viewer.coordinatesChanged.connect(dlg.set_positions)
        dlg.finished.connect(self._surface_dialog_closed)
        self.surface_dialog = dlg
        dlg.show()

    def _preview_surface(self, system, reset_camera: bool = True) -> None:
        self.selection.clear()           # molecule indices mean other atoms in the slab system
        self._shown_key = self.shown_mol = None
        self._surface_preview = True
        self.viewer2d.clear()            # the 2D depiction is for molecules, not slabs: hide it meanwhile
        self.viewer2d.setVisible(False)
        self.viewer.show_atoms(system, reset_camera=reset_camera)
        if self.color_box.currentData() == "element" and reset_camera:
            self.color_box.setCurrentIndex(COLOR_MODES.index("tag"))

    def _surface_dialog_closed(self, _result=0) -> None:
        dlg, self.surface_dialog = self.surface_dialog, None
        if dlg is not None:
            try:
                self.viewer.coordinatesChanged.disconnect(dlg.set_positions)
            except (RuntimeError, TypeError):
                pass
            dlg.deleteLater()
        self._surface_preview = False
        self.set_view_mode("rotate")
        self.viewer2d.setVisible(self.a_show2d.isChecked())
        if self.color_box.currentData() == "tag":
            self.color_box.setCurrentIndex(COLOR_MODES.index("element"))
        if self._current_row() is not None:
            self._shown_key = None
            self._on_molecule_selected()

    # ================================================================== views
    def set_view_mode(self, mode: str) -> None:
        """'rotate' | 'select' | 'move' | 'build' for the 3D view (the toolbar group and the surface dialog follow;
        'build' opens a Model Kit edit, ``viewModeChanged``)."""
        if mode == "build" and self._surface_preview:
            self.mode_actions[self.viewer.mode].setChecked(True)
            self.statusBar().showMessage("Close the Surface Builder before building with the Model Kit", 8000)
            return
        self.viewer.set_mode(mode)
        self.mode_actions[mode].setChecked(True)
        if self.surface_dialog is not None:
            self.surface_dialog.set_move_checked(mode == "move")
        hint = {"rotate": "", "select": "Select mode: drag a box to select atoms",
                "move": "Move mode: drag on a molecule rotates it, Shift+drag slides it",
                "build": "Build mode: click a free valence to attach the Model Kit's choice, an atom to replace it; "
                         "Ctrl+click selects"}[mode]
        if hint:
            self.statusBar().showMessage(hint, 8000)
        self.viewModeChanged.emit(mode)

    def _on_label_mode(self, _index=0) -> None:
        self.viewer.set_label_mode(self.label_box.currentData())
        res = self._shown_res
        row = max(0, self.conf_table.currentRow())
        charges = res.conformers[row].charges if res is not None and row < len(res.conformers) else None
        self._apply_2d_options(self._structure[1] if self.structure_shown() else charges)

    def _apply_2d_options(self, charges) -> None:
        mode = self.label_box.currentData()
        try:
            self.viewer2d.set_options(atom_indices=mode in ("index", "element+index"),
                                      charges=charges if mode == "charge" else None)
        except ValueError as exc:   # charges for another atom count
            self.log(f"2D labels: {exc}")

    def _on_measurement(self, text: str) -> None:
        self.measure_label.setText(text)
        self.measure_label.setToolTip(f"{text}\n\n{MEASURE_TIP}" if text else MEASURE_TIP)

    def _set_2d_visible(self, on: bool) -> None:
        self.viewer2d.setVisible(bool(on))
        if self.a_show2d.isChecked() != bool(on):
            self.a_show2d.setChecked(bool(on))

    def reset_views(self) -> None:
        self.viewer.reset_camera()
        self.viewer2d.fit()

    def open_in_ovito(self) -> None:
        atoms, name, _ = self._selected_atoms()
        if atoms is None:
            QMessageBox.information(self, "OVITO", "Select a molecule that has been built.")
            return
        try:
            from .ovito_view import ovito_dock

            dock = ovito_dock(atoms, f"OVITO: {name}", self)
            self.addDockWidget(Qt.DockWidgetArea.RightDockWidgetArea, dock)
        except Exception as exc:
            QMessageBox.warning(self, "OVITO", f"Could not open the OVITO viewport:\n{exc}")

    def open_settings(self, tab: str = "", field: str = "", key: str = "") -> None:
        """Tools > Settings... (``tab``: the page to show first, e.g. "Controls"). From Help > Search (UI-10):
        ``field``, a field, section or page of its Settings index, shown focused and highlighted; ``key``, an action
        selected on the Controls page."""
        before = settings_mod.settings_dir()
        self._store_stage_values()
        dlg = SettingsDialog(self.s, self.report, self)
        if tab:
            dlg.show_tab(tab)
        if field or key:
            from . import help_search

            help_search.reveal(dlg, field=field, key=key)
        accepted = dlg.exec()
        dlg.deleteLater()
        if not accepted:
            return
        if dlg.controls is not None:          # Settings > Controls: a display setting, kept on this computer
            self.keymap.set_state(dlg.controls.result_state())
        s = dlg.result_settings()
        if settings_mod.settings_dir() != before:
            loaded = settings_mod.load()
            if (settings_mod.settings_dir() / settings_mod.SETTINGS_FILE).exists():
                s = loaded
        self.s = s
        settings_mod.save(self.s)
        resources.apply_thread_limits(self.s.thread_budget_for())
        from ..chem import external, torch_compat

        torch_compat.apply_settings(self.s, strict=False)   # dxtb linear algebra / GPU modes (Settings > Compute)
        external.clear_cache()            # program paths may have changed
        self._refresh_engine_lists()
        self._load_stage_values()
        self.apply_display()              # energy units (Settings > Display)
        monitor = getattr(self, "job_monitor", None)
        if monitor is not None:           # the Jobs dock's options (Settings > Jobs)
            monitor.apply_settings()
        if self.report:
            self._on_hardware(self.report)

    def about(self) -> None:
        QMessageBox.about(self, "About QuantaBench",
                          f"<b>QuantaBench {__version__}</b><br>Open, GPU-aware molecular modeling workbench.<br>"
                          "RDKit · ASE · PyTorch · dxtb · AIMNet2 · PySide6 · PyVista<br>MIT License<br>"
                          "<a href='https://github.com/brandonbtm29/QuantaBench'>github.com/brandonbtm29/QuantaBench</a>")

    # ================================================================== window state
    def showEvent(self, event) -> None:
        super().showEvent(event)
        if not getattr(self, "_shown_once", False):
            self._shown_once = True
            if self.workspaces.showing_default:
                # a default arrangement made before the window had its size: its dock widths again, now that it has
                key = self.workspaces.current
                QTimer.singleShot(0, lambda: self.workspaces.current == key and self.workspaces.showing_default
                                  and self.default_dock_sizes(key))

    def _restore_window(self) -> None:
        """Window geometry, the workspace and its dock arrangement (``gui.workspaces``), the view splitter."""
        qs = _window_settings()
        geo = qs.value("geometry")
        if geo is not None:
            self.restoreGeometry(geo)
        self.workspaces.load(qs)
        split = qs.value("splitter")
        if split is not None:
            self.splitter.restoreState(split)
        show2d = qs.value("show2d")
        if show2d is not None:
            self._set_2d_visible(str(show2d).lower() in ("true", "1"))

    def _busy_threads(self) -> list:
        """Worker threads that are still running (build, PubChem lookups, file reads, LAMMPS export)."""
        out = []
        for worker in list(self.__dict__.get("_live_workers", ())):
            thread = getattr(worker, "_thread", None)
            try:
                if thread is not None and thread.isRunning():
                    out.append(thread)
            except RuntimeError:          # already deleted by deleteLater
                pass
        return out

    def _close_when_idle(self) -> None:
        if self.worker is None and not self._busy_threads():
            self._quit_timer.stop()
            self.close()

    def closeEvent(self, event) -> None:
        """Never blocks: with work still running, cancel it, say so, and close again once every worker thread
        has stopped. (Waiting here froze the UI, and a QThread destroyed while running aborts the process,
        which could leave jobs.sqlite mid-write.) Cancellation takes effect at the pipeline's next checkpoint."""
        project = getattr(self, "project", None)
        if project is not None and self.worker is None and not self._quit_pending and \
                not project.maybe_save("quit", ask_untitled=False):
            event.ignore()                  # Cancel in the unsaved-changes question (an open project only, UI-2)
            return
        self._probe_cancel.set()
        queue = getattr(self, "job_queue", None)
        if self.worker is not None and not self._quit_pending:
            n_queued = len(queue.queued()) if queue is not None else 0
            more = f" {n_queued} more job{'s are' if n_queued != 1 else ' is'} queued." if n_queued else ""
            if QMessageBox.question(self, "Quit", f"A build is running.{more} Cancel and quit?") != \
                    QMessageBox.StandardButton.Yes:
                event.ignore()
                return
            self.worker.cancel()
        if queue is not None:
            queue.cancel_queued()               # nothing new starts while the window closes
            queue.stop_remote()                 # jobs on workers go on there; this window stops following them
        if self.worker is not None or self._busy_threads():
            self._quit_pending = True
            self._closing = True
            self.statusBar().showMessage("Closing after the current step...")
            self.centralWidget().setEnabled(False)
            for d in (self.mol_dock, self.pipeline_dock):
                d.setEnabled(False)
            if not hasattr(self, "_quit_timer"):
                self._quit_timer = QTimer(self)
                self._quit_timer.setInterval(200)
                self._quit_timer.timeout.connect(self._close_when_idle)
            self._quit_timer.start()
            event.ignore()
            return
        self._closing = True
        self.playback.stop()
        self._hw_timer.stop()
        qs = _window_settings()
        qs.setValue("geometry", self.saveGeometry())
        self.workspaces.save(qs)
        qs.remove("state")                  # the dock layout of the window before workspaces (UI-1)
        qs.setValue("splitter", self.splitter.saveState())
        qs.setValue("show2d", self.a_show2d.isChecked())
        try:
            self._store_stage_values()
            settings_mod.save(self.s)
        except OSError:
            pass
        if self.surface_dialog is not None:
            self.surface_dialog.close()
        self.viewer.close_viewer()
        self.viewer2d.close_viewer()
        self.closed = True
        super().closeEvent(event)
