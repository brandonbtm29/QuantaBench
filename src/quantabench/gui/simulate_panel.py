"""The Simulate panel (SIM-1 PR 2; design: docs/SIMULATE_DESIGN.md §4 and §12): the Simulate dock's stepper.

What to set up (a liquid slab, a bulk liquid with its gas phase (``md.bulk``), or a molecule on a surface through the
Surface builder), then six steps, each a
collapsible section with a one-line summary (``gui.collapsible``), one open at a time:

1. **System**: the molecule (the Molecules dock's selection), the box (40 or 50 Å lateral, or a custom edge), the
   slab's thickness or its number of molecules, the vacuum, the temperature, the packing density and the start;
2. **Force field**: the parameterization builder's v1 (design §9.1): one component node (the force field, its
   availability, the F-C-C-F torsion option, Check typing) and the physics nodes (the long-range treatment, the LJ
   cutoff or "screening length", the purpose, the Coulomb accuracy) with the recommendation for this setup
   (``md.long_range``), how the choice differs from it, and the combining rule and 1-4 scaling read-only;
3. **Protocol**: the template and its stages as the writer will write them (``md.liquid.protocol_for``), the stage
   lengths and the seed;
4. **Engine**: LAMMPS or OpenMM (with the note on what each gives), the accelerator, threads, Run on (this computer
   only in v1) and the LAMMPS variants this computer's build can run (``md.bench.can_run``);
5. **Review**: the folder, Check (the pre-flight checks of SIM-3, ADV-1 style: errors block, warnings and notes
   explain, Apply makes the change a finding's fix names), the run time from each machine's MD benchmark, and Write
   folder / Write and run (a kind-"md" job: ``gui.job_queue``);
6. **Runs**: the MD run folders under the output folder, the selected run's state, ns, ns/day and ETA, a plot of its
   temperature, energy, density or pressure from the engine's logs, Run / Resume, Pause, Stop now, Open folder, and
   Surface tension (``md surface-tension``'s σ and report) or, for a bulk liquid, Bulk properties (``md
   bulk-properties``: density, ΔHvap and more).

The slow steps (typing, the review, writing, the LAMMPS probe, the run scan, σ) run on worker threads
(``gui.workers``); the model is ``md.simulate`` (no Qt). ``install`` follows the MD runs a supervisor on this
computer runs when the window starts (design §5: re-attach).
"""

from __future__ import annotations

import html
from dataclasses import replace
from pathlib import Path

from PySide6.QtCore import Qt, QTimer, QUrl
from PySide6.QtGui import QBrush, QColor, QDesktopServices
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLayout,
    QLineEdit,
    QMessageBox,
    QPushButton,
    QScrollArea,
    QSpinBox,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..md import liquid_structure as LS
from ..md import live as LIVE
from ..md import simulate as SIM
from ..md import templates as TPL
from ..md import water as W
from . import workers
from .collapsible import Accordion, InfoButton, InfoLabel, Section, more_options, tab_chain, with_info
from .elided_label import ElidedLabel
from .forms import grow

SEVERITY_COLORS = {"error": "#c0392b", "warning": "#d35400", "note": "#2471a3", "ok": "#1e8449"}
SEVERITY_MARKS = {"error": "✗", "warning": "⚠", "note": "ⓘ", "ok": "✓"}
SIZES = (("pilot", "40 x 40 Å (pilot)"), ("full", "50 x 50 Å (full)"), ("custom", "Custom lateral edge"))
COULOMB = ((None, "Default (1e-6)"), (1e-5, "1e-5"), (1e-6, "1e-6"), (1e-7, "1e-7"))
ACCELERATORS = (("auto", "Automatic: the GPU where the setup has GPU styles"), ("gpu", "GPU"), ("cpu", "CPU only"))
REFRESH_MS = 5000
#: the setup kinds with the template each one starts from
KIND_TEMPLATES = {"liquid-slab": TPL.DEFAULT, "bulk-liquid": "bulk-liquid", "liquid-transport": "liquid-transport",
                  "water-slab": "water-slab", "water-liquid": "water-liquid", "solvation": "solvation",
                  "water-surface": "water-surface"}
WATER_LAYERS = ("water-slab", "water-liquid", "water-surface")          # the thickness is the water's
INTRO = ("<b>Molecular dynamics.</b> Set up a liquid slab for its surface tension, or a bulk liquid for its density "
         "and heat of vaporization or for its viscosity, a film of a PFAS on water for the surface pressure, water next to another liquid for the interfacial tension, "
         "or one molecule through the surface of water for its adsorption, step by step "
         "below, or a molecule on a surface with the Surface builder. Every setup is a folder that runs on its own "
         "(<code>quantabench-cli md run</code>); runs go to the Jobs dock, with pause and resume.<br>"
         "Methods guide: <a href=\"guide:st-overview\">surface tension from MD</a> · "
         "<a href=\"guide:mdff-overview\">MD force fields and basics</a>.")
BOX_INFO = ("<b>The box.</b> The lateral edge sets the interface's area. The validated runs used 40 x 40 Å (pilot); "
            "the pre-flight checks warn below 40 Å, and the edge must be over 2 x the LJ cutoff + 1 Å. The slab is "
            "100 Å of liquid at the packing density (or a number of molecules), with 50 Å of vacuum on each side "
            "(at least 3 x the cutoff). The packing starts at QuantaBench's density estimate unless a measured "
            "density is given; the bulk NPT stage then finds the force field's own density.<br><br>"
            + html.escape(TPL.BOX_SIZE_HELP))
FF_INFO = ("<b>Force field.</b> One component: the molecule, typed by the force field chosen here (Check typing tries "
           "it now; it runs again when the folder is written). OPLS-AA/PF is the validated route for perfluoroalkanes "
           "and the fluorinated groups it covers; OpenFF and GAFF2 need their conda environment, and GAFF2 is not for "
           "fluorocarbon liquids (its density came out 10 % high for C6F14).<br><b>Physics.</b> The long-range "
           "treatment and the LJ cutoff (the screening length) decide σ: 'Recommended' takes the setup-based "
           "recommendation, which is shown with how your choice differs from it.")
OVERRIDES_TIP = ("A JSON file of parameters to replace for this run, with their source: Lennard-Jones and charges by atom type, torsions by "
                 "label. The same file as --overrides on the command line; md ff-step and md ff-surrogate write such files. The folder "
                 "records every replaced parameter")
ENGINE_INFO = ("<b>Engine.</b> LAMMPS is the reference engine. OpenMM runs much faster on GPUs at reduced arithmetic "
               "precision. Workers and Auto (another computer) come in a later version: v1 runs on this computer.")


def _spin(lo: float, hi: float, value: float, step: float = 1.0, decimals: int = 1, suffix: str = "",
          name: str = "") -> QDoubleSpinBox:
    s = QDoubleSpinBox()
    s.setRange(lo, hi)
    s.setDecimals(decimals)
    s.setSingleStep(step)
    s.setValue(value)
    if suffix:
        s.setSuffix(suffix)
    if name:
        s.setObjectName(name)
    s.setKeyboardTracking(False)
    return s


def _combo(items, name: str = "") -> QComboBox:
    box = QComboBox()
    for data, text in items:
        box.addItem(text, data)
    if name:
        box.setObjectName(name)
    box.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
    box.setMinimumContentsLength(14)
    return box


def _select(box: QComboBox, data) -> None:
    i = box.findData(data)
    if i >= 0:
        box.setCurrentIndex(i)


def _label(text: str = "", name: str = "", gray: bool = False) -> QLabel:
    lab = QLabel(text)
    lab.setWordWrap(True)
    lab.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
    if name:
        lab.setObjectName(name)
    if gray:
        lab.setStyleSheet("color: gray;")
    return lab


class SimulatePanel(QWidget):
    """The Simulate dock's content (module docstring)."""

    def __init__(self, win, parent=None):
        super().__init__(parent)
        self.win = win
        self.choices = SIM.SlabChoices()
        self.typed: SIM.Typed | None = None
        self._typed_key: tuple | None = None
        self.review: SIM.Review | None = None
        self.busy = ""                       # what a worker is doing now ("" = idle)
        self.runs: list[dict] = []
        self.sigma: dict | None = None
        self._filling = False
        self._follow_selection = True
        self._overrides_seen: tuple | None = None       # (path, modified) of the overrides file last checked
        self._overrides_ok = True

        outer = QVBoxLayout(self)
        outer.setContentsMargins(4, 4, 4, 4)
        self.intro = QLabel(INTRO)
        self.intro.setObjectName("simulate_info")
        self.intro.setWordWrap(True)
        self.intro.setTextFormat(Qt.TextFormat.RichText)
        self.intro.setOpenExternalLinks(False)
        self.intro.setTextInteractionFlags(Qt.TextInteractionFlag.LinksAccessibleByMouse)
        if hasattr(win, "_on_guide_link"):
            self.intro.linkActivated.connect(win._on_guide_link)
        outer.addWidget(self.intro)
        row = QHBoxLayout()
        row.addWidget(QLabel("Set up"))
        self.kind = _combo(SIM.KINDS.items(), "simulate_kind")
        self.kind.currentIndexChanged.connect(self._on_kind)
        row.addWidget(self.kind, 1)
        outer.addLayout(row)

        self.steps = Accordion(exclusive=True, settings_key="simulate/open_step")
        self.steps.setObjectName("simulate_steps")
        self.surface_box = self._build_surface_box()
        self.sec_system = self.steps.add(Section("1 System", self._build_system(), key="system", info=BOX_INFO))
        self.sec_ff = self.steps.add(Section("2 Force field", self._build_forcefield(), key="forcefield",
                                             info=FF_INFO))
        self.sec_protocol = self.steps.add(Section("3 Protocol", self._build_protocol(), key="protocol"))
        self.sec_engine = self.steps.add(Section("4 Engine", self._build_engine(), key="engine", info=ENGINE_INFO))
        self.sec_review = self.steps.add(Section("5 Review and write", self._build_review(), key="review"))
        self.sec_runs = self.steps.add(Section("6 Runs", self._build_runs(), key="runs"))
        self.steps.opened.connect(self._on_step_opened)
        inner = QWidget()
        il = QVBoxLayout(inner)
        il.setContentsMargins(0, 0, 0, 0)
        il.setSizeConstraint(QLayout.SizeConstraint.SetMinimumSize)   # scroll rather than squeeze the steps' rows
        il.addWidget(self.surface_box)
        il.addWidget(self.steps)
        il.addStretch(1)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QScrollArea.Shape.NoFrame)
        scroll.setWidget(inner)
        outer.addWidget(scroll, 1)

        tools = QHBoxLayout()
        self.surface_btn = QPushButton("Surface builder...")
        self.surface_btn.setObjectName("surface_builder_btn")
        self.surface_btn.clicked.connect(lambda _c=False: self.win.open_surface_builder())
        self.run_md_btn = QPushButton("Run MD folder...")
        self.run_md_btn.setObjectName("run_md_folder_btn")
        self.run_md_btn.setToolTip("Run, resume or follow an MD run folder as a job (pause and resume, live ns/day "
                                   "and ETA)")
        self.run_md_btn.clicked.connect(lambda _c=False: self.win.run_md_folder())
        tools.addWidget(self.surface_btn)
        tools.addWidget(self.run_md_btn)
        a_ovito = getattr(win, "a_ovito", None)
        if a_ovito is not None:
            self.ovito_btn = QPushButton("OVITO viewport")     # the menu's long text made the dock 480 points wide at least
            self.ovito_btn.setToolTip(a_ovito.text() + ": the selected structure or run in OVITO's own view")
            self.ovito_btn.setEnabled(a_ovito.isEnabled())
            self.ovito_btn.clicked.connect(lambda _c=False: self.win.open_in_ovito())
            tools.addWidget(self.ovito_btn)
        tools.addStretch(1)
        outer.addLayout(tools)

        self.timer = QTimer(self)
        self.timer.setInterval(REFRESH_MS)
        self.timer.timeout.connect(self.refresh_run)
        self.steps.restore("system")
        self._on_kind()
        self._sync_protocol()
        mol_list = getattr(win, "mol_list", None)
        if mol_list is not None and hasattr(mol_list, "currentIdChanged"):
            mol_list.currentIdChanged.connect(lambda _id: self.use_selected(quiet=True))

    # ------------------------------------------------------------------ building the sections
    def _build_surface_box(self) -> QWidget:
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(_label("The Surface builder puts the selected molecule on a graphite slab, lets you move it in "
                             "the 3D view, and writes a LAMMPS set-up of a rigid pull off the surface (steered MD; "
                             "the same folder as <code>quantabench-cli md smd</code>). Run it with Run MD folder... or "
                             "from the Runs step below."))
        btn = QPushButton("Open the Surface builder...")
        btn.setObjectName("simulate_surface_open")
        btn.clicked.connect(lambda _c=False: self.win.open_surface_builder())
        lay.addWidget(btn)
        return w

    def _build_system(self) -> QWidget:
        w = QWidget()
        form = self.system_form = grow(QFormLayout(w))
        form.setContentsMargins(4, 2, 4, 4)
        mol = QHBoxLayout()
        self.mol_label = ElidedLabel("No molecule: select one in the Molecules dock")
        self.mol_label.setObjectName("simulate_molecule")
        self.use_btn = QPushButton("Use selected")
        self.use_btn.setObjectName("simulate_use_selected")
        self.use_btn.setToolTip("The molecule selected in the Molecules dock")
        self.use_btn.clicked.connect(lambda _c=False: self.use_selected(quiet=False, force=True))
        mol.addWidget(self.mol_label, 1)
        mol.addWidget(self.use_btn)
        form.addRow("Molecule", mol)
        self.size_box = _combo(SIZES, "simulate_size")
        self.lateral = _spin(10.0, 300.0, 40.0, 1.0, 1, " Å", "simulate_lateral")
        size_row = QHBoxLayout()
        size_row.addWidget(self.size_box, 1)
        size_row.addWidget(self.lateral)
        self.size_row = size_row
        form.addRow("Box (lateral)", size_row)
        self.thick_mode = _combo((("thickness", "Slab thickness"), ("molecules", "Number of molecules")),
                                 "simulate_thick_mode")
        self.thickness = _spin(10.0, 1000.0, 100.0, 5.0, 1, " Å", "simulate_thickness")
        self.n_molecules = QSpinBox()
        self.n_molecules.setObjectName("simulate_molecules")
        self.n_molecules.setRange(10, 100000)
        self.n_molecules.setValue(500)
        self.thick_row = QHBoxLayout()
        self.thick_row.addWidget(self.thick_mode, 1)
        self.thick_row.addWidget(self.thickness)
        self.thick_row.addWidget(self.n_molecules)
        form.addRow("Liquid", self.thick_row)
        self.vacuum = _spin(0.0, 500.0, 50.0, 5.0, 1, " Å per side", "simulate_vacuum")
        form.addRow("Vacuum", self.vacuum)
        self.film_on = QCheckBox("On both surfaces,")
        self.film_on.setObjectName("simulate_film_on")
        self.film_on.setChecked(True)
        self.film_on.setToolTip("Off: clean water. One clean slab gives the surface pressure of every film on the same water")
        self.film_area = _spin(15.0, 2000.0, 60.0, 5.0, 1, " Å² per molecule", "simulate_film_area")
        self.film_area.setToolTip("How much surface each molecule has. A fluorocarbon chain standing upright covers about 28 Å²")
        self.film_row = QHBoxLayout()
        self.film_row.addWidget(self.film_on)
        self.film_row.addWidget(self.film_area, 1)
        form.addRow("Film", self.film_row)
        self.water_box = _combo([(k, f"{m.label} (its surface tension: {m.surface})") for k, m in W.MODELS.items()], "simulate_water")
        form.addRow("Water model", self.water_box)
        self.solvent = QLineEdit()
        self.solvent.setObjectName("simulate_solvent")
        self.solvent.setPlaceholderText("empty: water; or a SMILES, such as CCCCCCCCO")
        self.solvent.setToolTip("The liquid around the molecule. With the molecule's own SMILES the result is its vapour pressure; a run in "
                                "water and one in octanol give log Kow")
        form.addRow("In", self.solvent)
        self.cation_box = _combo([(k, f"{k}⁺") for k in W.CATIONS], "simulate_cation")
        _select(self.cation_box, "Na")
        self.cation_box.setToolTip("The counter-ion of an anion, such as a perfluoroalkanesulfonate. A neutral molecule gets none")
        form.addRow("Counter-ion", self.cation_box)
        self.copies_box = _combo(((1, "1 at each surface"), (2, "2 at each surface"), (4, "4 at each surface")), "simulate_copies")
        self.copies_box.setToolTip("Copies of the molecule, far enough apart not to meet, that share the depths among them. The run gets that many times "
                                   "shorter and the box larger, which suits a GPU. The most are for short molecules")
        form.addRow("Molecules", self.copies_box)
        self.temperature = _spin(1.0, 2000.0, 298.15, 1.0, 2, " K", "simulate_temperature")
        form.addRow("Temperature", self.temperature)
        self.density_on = QCheckBox("Pack at")
        self.density_on.setObjectName("simulate_density_on")
        self.density_on.setToolTip("Off: QuantaBench's density estimate. On: a measured density")
        self.density = _spin(0.1, 5.0, 1.0, 0.01, 3, " g/cm³", "simulate_density")
        drow = self.density_row = QHBoxLayout()
        drow.addWidget(self.density_on)
        drow.addWidget(self.density, 1)
        form.addRow("Density", drow)
        self.packing = _combo((("auto", "Automatic (Packmol if found, else a lattice)"), ("lattice", "Lattice"),
                               ("packmol", "Packmol")), "simulate_packing")
        form.addRow("Packing", self.packing)
        self.orientation = _combo((("random", "Random orientations"), ("aligned", "Aligned (the old lattice start)")),
                                  "simulate_orientation")
        form.addRow("Start", self.orientation)
        self.conformers_box = _combo((("auto", "Automatic (up to 8 when the chain can turn)"), (1, "One, the same in every molecule"),
                                      (4, "Up to 4"), (8, "Up to 8"), (16, "Up to 16")), "simulate_conformers")
        self.conformers_box.setToolTip("The shapes the molecules start in. A torsion that does not turn over during the run keeps its first "
                                       "state, so a start from one shape can be a different liquid from the next run's. The same as "
                                       "--conformers on the command line")
        form.addRow("Starting shapes", self.conformers_box)
        self.stereo_box = _combo((("warn", "Build one isomer and say which"), ("error", "Stop")), "simulate_stereo")
        self.stereo_box.setToolTip("When the SMILES leaves a stereocentre or a ring's cis/trans open. The isomer is the same for every seed. "
                                   "The same as --stereo on the command line")
        form.addRow("Open stereo", self.stereo_box)
        for wdg in (self.size_box, self.thick_mode, self.packing, self.orientation, self.conformers_box, self.stereo_box):
            wdg.currentIndexChanged.connect(self._changed)
        for wdg in (self.water_box, self.cation_box, self.copies_box):
            wdg.currentIndexChanged.connect(self._changed)
        self.film_on.toggled.connect(self._changed)
        self.solvent.editingFinished.connect(self._changed)
        for wdg in (self.lateral, self.thickness, self.vacuum, self.temperature, self.density, self.film_area):
            wdg.valueChanged.connect(self._changed)
        self.n_molecules.valueChanged.connect(self._changed)
        self.density_on.toggled.connect(self._changed)
        return w

    def _build_forcefield(self) -> QWidget:
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(4, 2, 4, 4)
        lay.addWidget(QLabel("<b>Component</b>"))
        form = grow(QFormLayout())
        self.component = _label("the liquid's molecule", "simulate_component")
        form.addRow("Molecule", self.component)
        self.ff_box = _combo(SIM.FF_LABELS.items(), "simulate_ff")
        form.addRow("Force field", self.ff_box)
        self.fccf_box = _combo((("gromacs", "GROMACS' 1,2-difluoride term (V3 = 0; the validated runs)"),
                                ("wj2001", "Watkins & Jorgensen 2001 (V3 = 0.25 kcal/mol)")), "simulate_fccf")
        form.addRow("F-C-C-F torsion", self.fccf_box)
        self.ether_box = _combo((("", "Default (the refit for perfluoroethers, published for the rest)"),
                                 ("black2017", "Black et al. 2017, as published (stiff: conformers stay as built)"),
                                 ("refit2026", "refitted to quantum chemistry (FF-1g)")), "simulate_ether_torsions")
        self.ether_box.setToolTip("Torsions beside the O of a perfluoroether or hydrofluoroether (OPLS-AA/PF). "
                                  "As published, these bonds do not turn at room temperature. A molecule with any C-H bond is not a "
                                  "perfluoroether and keeps the published set unless you choose the other. See docs/FORCEFIELDS.md.")
        form.addRow("Perfluoroether torsions", self.ether_box)
        check = QHBoxLayout()
        self.type_btn = QPushButton("Check typing")
        self.type_btn.setObjectName("simulate_type_btn")
        self.type_btn.clicked.connect(lambda _c=False: self.check_typing())
        self.type_status = _label("", "simulate_type_status")
        check.addWidget(self.type_btn)
        check.addWidget(self.type_status, 1)
        form.addRow("", check)
        lay.addLayout(form)
        lay.addWidget(self._build_ff_more())
        lay.addWidget(QLabel("<b>Physics</b>"))
        pf = self.physics_form = grow(QFormLayout())
        self.lr_box = _combo(SIM.LONG_RANGE_LABELS.items(), "simulate_long_range")
        pf.addRow("Van der Waals", self.lr_box)
        self.cutoff_on = QCheckBox("Set")
        self.cutoff_on.setObjectName("simulate_cutoff_on")
        self.cutoff_on.setToolTip("Off: the recommendation's cutoff (or the method's default)")
        self.cutoff = _spin(8.0, 30.0, 12.0, 1.0, 1, " Å", "simulate_cutoff")
        crow = QHBoxLayout()
        crow.addWidget(self.cutoff_on)
        crow.addWidget(self.cutoff, 1)
        pf.addRow("LJ cutoff (screening length)", crow)
        self.purpose = _combo((("screen", "Quick screen (σ to a few %, fastest here)"),
                               ("reference", "Reference value (converged, no tail approximation)")),
                              "simulate_purpose")
        pf.addRow("Purpose", self.purpose)
        self.coulomb = _combo(COULOMB, "simulate_coulomb")
        pf.addRow("Electrostatics (PPPM accuracy)", self.coulomb)
        self.mixing = _label("from the force field (shown after Check typing)", "simulate_mixing", gray=True)
        pf.addRow("Combining rule, 1-4", self.mixing)
        lay.addLayout(pf)
        self.lr_text = _label("The recommendation for this setup is shown after Check (Review step).",
                              "simulate_lr_text", gray=True)
        lay.addWidget(self.lr_text)
        for box in (self.ff_box, self.fccf_box, self.ether_box, self.charges_box, self.lr_box, self.purpose, self.coulomb):
            box.currentIndexChanged.connect(self._changed)
        self.ff_box.currentIndexChanged.connect(lambda _i: self.charges_box.setEnabled(self.ff_box.currentData() == "oplsaa-any"))
        self.charges_box.setEnabled(False)
        self.cutoff_on.toggled.connect(self._changed)
        self.cutoff.valueChanged.connect(self._changed)
        tab_chain(self.fccf_box, self.type_btn, self.sec_ff_more.toggle, self.overrides_edit, self.overrides_browse, self.charges_box, self.lr_box)
        return w

    def _build_ff_more(self) -> QWidget:
        """More options of the force field, closed until asked for: the overrides file (``--overrides``)."""
        self.sec_ff_more, form = more_options("simulate_ff_more", "parameter overrides")
        self.overrides_edit = QLineEdit()
        self.overrides_edit.setObjectName("simulate_overrides")
        self.overrides_edit.setPlaceholderText("none: the force field as it is")
        self.overrides_edit.setClearButtonEnabled(True)
        self.overrides_edit.setToolTip(OVERRIDES_TIP)
        self.overrides_browse = QPushButton("Browse...")
        self.overrides_browse.setObjectName("simulate_overrides_browse")
        self.overrides_browse.clicked.connect(lambda _c=False: self._browse_overrides())
        row = QHBoxLayout()
        row.addWidget(self.overrides_edit, 1)
        row.addWidget(self.overrides_browse)
        form.addRow("Parameter overrides", row)
        self.overrides_status = _label("", "simulate_overrides_status", gray=True)
        form.addRow("", self.overrides_status)
        self.overrides_edit.editingFinished.connect(self._on_overrides)
        self.charges_box = _combo(SIM.CHARGE_LABELS.items(), "simulate_ff_charges")
        self.charges_box.setToolTip("Where the charges come from, for the force field for any molecule only: the others have their own. A pure "
                                    "liquid's slab, bulk or viscosity set-up (quantabench-cli md liquid-slab --ff-charges)")
        form.addRow("Charges", self.charges_box)
        return self.sec_ff_more

    def _browse_overrides(self) -> None:
        start = self.overrides_edit.text().strip() or str(self._root() or "")
        path, _f = QFileDialog.getOpenFileName(self, "Parameter overrides", start, "Overrides (*.json);;All files (*)")
        if path:
            self.set_overrides(path)

    def set_overrides(self, path: str) -> bool:
        """Put an overrides file into the form and check it. Returns whether the file reads as one."""
        self.overrides_edit.setText(str(path))
        return self._on_overrides()

    @staticmethod
    def _overrides_stamp(path: str) -> tuple:
        """(path, when it was last changed): an edited file is read again."""
        try:
            return (path, Path(path).expanduser().stat().st_mtime_ns) if path else ("", 0)
        except OSError:
            return (path, -1)

    def _show_overrides(self) -> bool:
        """Read the file as the command line reads it and show its sections under the field, or what is wrong with it."""
        path = self.overrides_edit.text().strip()
        self._overrides_seen = self._overrides_stamp(path)
        ok = True
        try:
            text = SIM.overrides_summary(path)
        except Exception as exc:  # noqa: BLE001 - ForceFieldError: shown under the field
            ok = False
            self.overrides_status.setText(f"<span style='color:{SEVERITY_COLORS['error']}'>✗ {html.escape(str(exc))}</span>")
        else:
            self.overrides_status.setText(f"<span style='color:{SEVERITY_COLORS['ok']}'>✓</span> " + html.escape(text) if text else "")
        self._overrides_ok = ok
        self.sec_ff_more.set_summary(f"overrides: {Path(path).name}" if path else "parameter overrides")
        self.sec_ff_more.set_status("" if not path else "✓" if ok else "✗")
        if path and not self.sec_ff_more.is_open():
            self.sec_ff_more.set_open(True)
        return ok

    def _on_overrides(self) -> bool:
        """The field changed: check the file, and with a molecule type it with the file, which checks every type and label
        against the molecule (``TypedMolecule.apply_overrides``)."""
        path = self.overrides_edit.text().strip()
        if self._overrides_stamp(path) == self._overrides_seen and path == self.choices.overrides_file:
            return self._overrides_ok
        ok = self._show_overrides()
        self._changed()
        if ok and path and self.choices.smiles and not self.busy:
            self.check_typing()
        return ok

    def _build_protocol(self) -> QWidget:
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(4, 2, 4, 4)
        form = self.protocol_form = grow(QFormLayout())
        self.template_box = _combo((), "simulate_template")
        model = self.template_box.model()
        for t in TPL.TEMPLATES:              # SIM-2: the setup templates; planned ones listed, not selectable
            self.template_box.addItem(t.title, t.key)
            if not t.ready:
                model.item(self.template_box.count() - 1).setEnabled(False)
        self.template_box.setMinimumContentsLength(24)
        self.template_info = InfoLabel()
        self.template_info.setObjectName("simulate_template_info")
        form.addRow("Template", with_info(self.template_box, self.template_info))
        self.template_help = _label("", "simulate_template_help", gray=True)
        form.addRow("", self.template_help)
        self._template_key = TPL.DEFAULT
        self.bulk_ns = _spin(0.01, 100.0, 1.0, 0.5, 2, " ns", "simulate_bulk_ns")
        self.settle_ns = _spin(0.0, 100.0, 2.0, 0.5, 2, " ns", "simulate_settle_ns")
        self.production_ns = _spin(0.01, 1000.0, 10.0, 1.0, 2, " ns", "simulate_production_ns")
        form.addRow("Bulk NPT", self.bulk_ns)
        form.addRow("Slab: settle", self.settle_ns)
        form.addRow("Slab: production", self.production_ns)
        self.gas_on = QCheckBox("Run")
        self.gas_on.setObjectName("simulate_gas_on")
        self.gas_on.setChecked(True)
        self.gas_on.setToolTip("The molecule alone, 64 copies that do not see each other: needed for the heat of "
                               "vaporization")
        self.gas_ns = _spin(0.05, 100.0, 1.0, 0.5, 2, " ns per copy", "simulate_gas_ns")
        self.gas_row = QHBoxLayout()
        self.gas_row.addWidget(self.gas_on)
        self.gas_row.addWidget(self.gas_ns, 1)
        form.addRow("Gas phase", self.gas_row)
        self.accelerations = QLineEdit()
        self.accelerations.setObjectName("simulate_accelerations")
        self.accelerations.setText(self.choices.accelerations)
        self.accelerations.setToolTip("The strengths of the wave-shaped force that keeps the liquid flowing, one after the "
                                      "other. Several show whether the flow is weak enough: the viscosity then does not "
                                      "depend on them")
        form.addRow("Accelerations (nm/ps²)", self.accelerations)
        self.timestep_box = _combo(((1.0, "1 fs"), (2.0, "2 fs (molecules without hydrogen)")), "simulate_timestep")
        self.timestep_box.setToolTip(TPL.TIMESTEP_HELP)
        form.addRow("Time step", self.timestep_box)
        # MTS-2: the slab's multiple time stepping, the writer's default or off (the Review says which, and why)
        self.mts_box = _combo((("", "Default (4/2 fs without hydrogen at 2 fs, OpenMM)"), ("off", "Off")), "simulate_mts")
        self.mts_box.setToolTip("Multiple time stepping in the slab on OpenMM: the nonbonded forces every 4 fs, the bonded "
                                "ones and the thermostat every 2 fs. The default uses it for a molecule without hydrogen at "
                                "the 2 fs time step and nowhere else. On four perfluorinated liquids it gave the same "
                                "surface tension and density as plain 2 fs within the errors, about 1.1 times faster on a "
                                "GPU that takes its surface-tension samples in double precision and 1.3 times on an Apple "
                                "GPU. Off: every force every step. The Review step says what a folder will use, and why.")
        form.addRow("Multiple time stepping", self.mts_box)
        self.seed = QSpinBox()
        self.seed.setObjectName("simulate_seed")
        self.seed.setRange(1, 2_000_000_000)
        self.seed.setValue(20261120)
        form.addRow("Seed", self.seed)
        self.refs_on = QCheckBox("Look up measured values to compare with")
        self.refs_on.setObjectName("simulate_refs_on")
        self.refs_on.setToolTip("When the folder is written: the measured density, surface tension, heat of vaporization or viscosity, "
                                "from journal articles (NIST's ThermoML Archive), else from handbooks. The report and the plot of the "
                                "run then show them. The articles need the internet")
        form.addRow("Report", self.refs_on)
        lay.addLayout(form)
        self.stage_tree = QTreeWidget()
        self.stage_tree.setObjectName("simulate_stages")
        self.stage_tree.setHeaderLabels(["Part", "Stage", "What", "ns"])
        self.stage_tree.setRootIsDecorated(False)
        self.stage_tree.setMinimumHeight(130)
        lay.addWidget(self.stage_tree)
        for wdg in (self.bulk_ns, self.settle_ns, self.production_ns, self.gas_ns):
            wdg.valueChanged.connect(self._changed)
        self.gas_on.toggled.connect(self._changed)
        self.accelerations.editingFinished.connect(self._changed)
        self.seed.valueChanged.connect(self._changed)
        self.refs_on.toggled.connect(self._changed)
        self.template_box.currentIndexChanged.connect(lambda _i: self.choose_template(self.template_box.currentData()))
        self.timestep_box.currentIndexChanged.connect(self._changed)
        self.mts_box.currentIndexChanged.connect(self._changed)
        self._show_template(TPL.get(TPL.DEFAULT))
        return w

    def _build_engine(self) -> QWidget:
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(4, 2, 4, 4)
        form = grow(QFormLayout())
        self.engine_box = _combo(SIM.ENGINE_LABELS.items(), "simulate_engine")
        ebox = QHBoxLayout()
        ebox.addWidget(self.engine_box, 1)
        from ..md import liquid as L

        self.engine_info = InfoButton(text=L.ENGINE_NOTE)
        ebox.addWidget(self.engine_info)
        form.addRow("MD engine", ebox)
        self.accel_box = _combo(ACCELERATORS, "simulate_accelerator")
        form.addRow("Accelerator", self.accel_box)
        self.threads = QSpinBox()
        self.threads.setObjectName("simulate_threads")
        self.threads.setRange(0, 512)
        self.threads.setSpecialValueText("this computer's budget")
        form.addRow("CPU threads", self.threads)
        self.run_on = _combo((("here", "This computer"),), "simulate_run_on")
        self.run_on.setToolTip("Workers and Auto (another computer, by ETA) come in v2 (design §12)")
        form.addRow("Run on", self.run_on)
        lay.addLayout(form)
        probe = QHBoxLayout()
        self.probe_btn = QPushButton("Find LAMMPS")
        self.probe_btn.setObjectName("simulate_probe_btn")
        self.probe_btn.setToolTip("Which LAMMPS this computer runs and which accelerators and dispersion variants "
                                  "its build can run (md.bench.can_run)")
        self.probe_btn.clicked.connect(lambda _c=False: self.probe_lammps())
        probe.addWidget(self.probe_btn)
        probe.addStretch(1)
        lay.addLayout(probe)
        self.engine_text = _label("", "simulate_engine_text", gray=True)
        lay.addWidget(self.engine_text)
        self.engine_box.currentIndexChanged.connect(self._changed)
        return w

    def _build_review(self) -> QWidget:
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(4, 2, 4, 4)
        frow = QHBoxLayout()
        frow.addWidget(QLabel("Folder"))
        self.folder_edit = QLineEdit()
        self.folder_edit.setObjectName("simulate_folder")
        self.folder_edit.setPlaceholderText("a new folder in the output folder (md-<name>-<date>)")
        browse = QPushButton("Browse...")
        browse.clicked.connect(lambda _c=False: self._browse_folder())
        frow.addWidget(self.folder_edit, 1)
        frow.addWidget(browse)
        lay.addLayout(frow)
        brow = QHBoxLayout()
        self.check_btn = QPushButton("Check")
        self.check_btn.setObjectName("simulate_check_btn")
        self.check_btn.setToolTip("Type the molecule, choose the long-range settings and run the pre-flight checks, "
                                  "without writing anything")
        self.check_btn.clicked.connect(lambda _c=False: self.run_review())
        self.write_btn = QPushButton("Write folder")
        self.write_btn.setObjectName("simulate_write_btn")
        self.write_btn.clicked.connect(lambda _c=False: self.write_folder(run=False))
        self.write_run_btn = QPushButton("Write and run")
        self.write_run_btn.setObjectName("simulate_write_run_btn")
        self.write_run_btn.setToolTip("Write the folder, then run it as a job on this computer (Jobs dock)")
        self.write_run_btn.clicked.connect(lambda _c=False: self.write_folder(run=True))
        for b in (self.check_btn, self.write_btn, self.write_run_btn):
            brow.addWidget(b)
        brow.addStretch(1)
        lay.addLayout(brow)
        self.review_status = _label("Not checked yet.", "simulate_review_status")
        lay.addWidget(self.review_status)
        self.findings = QTreeWidget()
        self.findings.setObjectName("simulate_findings")
        self.findings.setHeaderLabels(["Check", "Finding"])
        self.findings.setRootIsDecorated(False)
        self.findings.setWordWrap(True)
        self.findings.setMinimumHeight(140)
        self.findings.currentItemChanged.connect(lambda *_a: self._on_finding())
        lay.addWidget(self.findings)
        arow = QHBoxLayout()
        self.all_checks = QCheckBox("Show the checks that passed")
        self.all_checks.setObjectName("simulate_all_checks")
        self.all_checks.toggled.connect(lambda _on: self._fill_findings())
        self.apply_btn = QPushButton("Apply fix")
        self.apply_btn.setObjectName("simulate_apply_btn")
        self.apply_btn.setEnabled(False)
        self.apply_btn.clicked.connect(lambda _c=False: self.apply_fix())
        arow.addWidget(self.all_checks)
        arow.addStretch(1)
        arow.addWidget(self.apply_btn)
        lay.addLayout(arow)
        self.review_text = _label("", "simulate_review_text")
        lay.addWidget(self.review_text)
        return w

    def _build_runs(self) -> QWidget:
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(4, 2, 4, 4)
        top = QHBoxLayout()
        self.run_box = QComboBox()
        self.run_box.setObjectName("simulate_runs")
        self.run_box.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.run_box.setMinimumContentsLength(16)
        self.run_box.currentIndexChanged.connect(lambda _i: self._on_run_selected())
        refresh = QPushButton("Refresh")
        refresh.setObjectName("simulate_runs_refresh")
        refresh.clicked.connect(lambda _c=False: self.scan_runs())
        self.open_btn = QPushButton("Open folder")
        self.open_btn.setObjectName("simulate_open_btn")
        self.open_btn.clicked.connect(lambda _c=False: self.open_selected())
        top.addWidget(self.run_box, 1)
        top.addWidget(self.open_btn)
        top.addWidget(refresh)
        lay.addLayout(top)
        self.run_status = _label("No run selected.", "simulate_run_status")
        lay.addWidget(self.run_status)
        prow = QHBoxLayout()
        prow.addWidget(QLabel("Plot"))
        self.plot_box = _combo([*LIVE.LABELS.items(), *SIM.PLOT_COLUMNS.items()], "simulate_plot_column")
        self.plot_box.setToolTip("What the run has measured so far (blocks, the running mean with its standard error, and the "
                                 "measured value when the folder has one), or a column of the engine's log")
        self.plot_box.insertSeparator(len(LIVE.LABELS))
        self.plot_box.setCurrentIndex(self.plot_box.findData("Temp"))
        self.plot_box.currentIndexChanged.connect(lambda _i: self._choose_plot())
        self._plot_chosen = False                        # until then a run shows what it is for
        self._live: LIVE.Reader | None = None
        prow.addWidget(self.plot_box, 1)
        lay.addLayout(prow)
        self.plot = None
        try:
            import pyqtgraph as pg

            self.plot = pg.PlotWidget()
            self.plot.setObjectName("simulate_plot")
            self.plot.setMinimumHeight(160)
            pi = self.plot.getPlotItem()
            pi.showGrid(x=True, y=True, alpha=0.15)
            pi.setMenuEnabled(False)
            pi.setLabel("bottom", "simulated time (ns)")
            # a live quantity: its blocks, the band of the running mean's error, the mean, the settling time's end and
            # the measured value; a log column: the curve alone
            self.blocks = pg.ScatterPlotItem(size=5, pen=None, brush=pg.mkBrush(110, 125, 140, 130))
            edge = pg.mkPen(None)
            self.band = (pg.PlotCurveItem(pen=edge), pg.PlotCurveItem(pen=edge))
            fill = pg.FillBetweenItem(*self.band, brush=pg.mkBrush(36, 113, 163, 60))
            for item in (self.blocks, *self.band, fill):
                pi.addItem(item)
            self.curve = pi.plot([], [], pen=pg.mkPen("#2471a3", width=1.6), connect="finite")
            self.start_line = pg.InfiniteLine(angle=90, pen=pg.mkPen(130, 130, 130, width=1, style=Qt.PenStyle.DotLine))
            self.ref_line = pg.InfiniteLine(angle=0, pen=pg.mkPen("#c0392b", width=1.2, style=Qt.PenStyle.DashLine))
            for line in (self.start_line, self.ref_line):
                line.hide()
                pi.addItem(line, ignoreBounds=line is self.start_line)
            lay.addWidget(self.plot)
        except Exception as exc:  # noqa: BLE001 - no plots, the rest works
            lay.addWidget(_label(f"No plots here ({type(exc).__name__}: {exc})", gray=True))
        self.live_label = _label("", "simulate_live", gray=True)
        lay.addWidget(self.live_label)
        buttons = QHBoxLayout()
        self.run_btn = QPushButton("Run")
        self.run_btn.setObjectName("simulate_run_btn")
        self.run_btn.setToolTip("Run the folder as a job on this computer, or resume it from its newest checkpoint")
        self.run_btn.clicked.connect(lambda _c=False: self.run_selected())
        self.pause_btn = QPushButton("Pause")
        self.pause_btn.setObjectName("simulate_pause_btn")
        self.pause_btn.setToolTip("Pause at the next pause point: a checkpoint is written there and Resume continues "
                                  "from it")
        self.pause_btn.clicked.connect(lambda _c=False: self.pause_selected(now=False))
        self.stop_btn = QPushButton("Stop now")
        self.stop_btn.setObjectName("simulate_stop_btn")
        self.stop_btn.setToolTip("Stop the engine now; Resume continues from the last restart file")
        self.stop_btn.clicked.connect(lambda _c=False: self.pause_selected(now=True))
        self.queue_btn = QPushButton("Add to queue")
        self.queue_btn.setObjectName("simulate_queue_btn")
        self.queue_btn.setToolTip("Put the run into the run queue: it runs after the ones before it, also with this window closed "
                                  "(View > Run queue; quantabench-cli md queue add)")
        self.queue_btn.clicked.connect(lambda _c=False: self.queue_selected())
        for b in (self.run_btn, self.queue_btn, self.pause_btn, self.stop_btn):
            buttons.addWidget(b)
        buttons.addStretch(1)
        lay.addLayout(buttons)
        srow = QHBoxLayout()
        self.sigma_btn = QPushButton("Surface tension")
        self.sigma_btn.setObjectName("simulate_sigma_btn")
        self.sigma_btn.setToolTip(SIM.ANALYSES["liquid-slab"].tip)
        self.sigma_btn.clicked.connect(lambda _c=False: self.compute_sigma())
        self.sigma_label = _label("", "simulate_sigma")
        self.write_up_btn = QPushButton("Write up...")
        self.write_up_btn.setObjectName("simulate_write_up_btn")
        self.write_up_btn.setToolTip("A methods paragraph with its references, a results table and a checklist for "
                                     "publication, from this run and its replicas or any others "
                                     "(quantabench-cli md write-up)")
        self.write_up_btn.clicked.connect(lambda _c=False: self.write_up())
        srow.addWidget(self.sigma_btn)
        self.structure_btn = QPushButton("Structure...")
        self.structure_btn.setObjectName("simulate_structure_btn")
        self.structure_btn.setToolTip("How this liquid and its surface are built: neighbours, bent and straight chains, and "
                                      "the groups its surface shows, from the frames the run saved "
                                      "(quantabench-cli md structure)")
        self.structure_btn.clicked.connect(lambda _c=False: self.structure())
        srow.addWidget(self.structure_btn)
        self.repeats_btn = QPushButton("Compare repeats...")
        self.repeats_btn.setObjectName("simulate_repeats_btn")
        self.repeats_btn.setToolTip("Do the repeats of this liquid agree? This run beside the other runs of the same liquid: "
                                    "σ, density, the isomer that was built and where the chains ended up, with a flag where two "
                                    "runs differ too much (quantabench-cli md compare)")
        self.repeats_btn.clicked.connect(lambda _c=False: self.compare_repeats())
        srow.addWidget(self.repeats_btn)
        srow.addWidget(self.write_up_btn)
        srow.addStretch(1)
        lay.addLayout(srow)
        lay.addWidget(self.sigma_label)              # a line of its own: four buttons leave it no room beside them
        return w

    # ------------------------------------------------------------------ the choices
    def _on_kind(self) -> None:
        kind = self.kind.currentData()
        surface = kind == "surface"
        self.surface_box.setVisible(surface)
        for sec in (self.sec_system, self.sec_ff, self.sec_protocol, self.sec_engine, self.sec_review):
            sec.setVisible(not surface)
        if surface:
            self.steps.open("runs")
            return
        self._show_kind(kind)
        if not self._filling and self.choices.kind != kind:
            self.choose_template(KIND_TEMPLATES[kind])

    def _show_kind(self, kind: str) -> None:
        """The rows a liquid without a surface has no use for are hidden, and the stage lengths named for what they are."""
        slab, bulk, flow = kind == "liquid-slab", kind == "bulk-liquid", kind == "liquid-transport"
        water, pair = kind in ("water-slab", "water-liquid"), kind == "water-liquid"
        cross = kind == "water-surface"
        one = kind == "solvation" or cross
        for row in (self.size_row, self.vacuum):
            self.system_form.setRowVisible(row, slab or water)
        self.system_form.setRowVisible(self.orientation, slab)
        self.system_form.setRowVisible(self.packing, not water and not one)
        for row in (self.conformers_box, self.stereo_box):
            self.system_form.setRowVisible(row, slab or bulk or flow)
        self.system_form.setRowVisible(self.density_row, (not water or pair) and not cross)
        for row, shown in ((self.film_row, water and not pair), (self.water_box, water or one),
                           (self.solvent, one and not cross), (self.cation_box, water and not pair or cross), (self.copies_box, cross)):
            self.system_form.setRowVisible(row, shown)
        self.system_form.labelForField(self.vacuum).setText("The liquid" if pair else "Vacuum")
        self.vacuum.setSuffix(" Å" if pair else " Å per side")
        self.system_form.labelForField(self.thick_row).setText("Water" if water or cross else "Liquid")
        self.physics_form.setRowVisible(self.lr_box, not water and not one)
        self.engine_box.setEnabled(not water and not one)          # rigid water, the test area, a molecule switched off: OpenMM
        self.protocol_form.setRowVisible(self.bulk_ns, not water)
        self.system_form.setRowVisible(self.thick_row, not flow and (cross or not one))
        self.thick_mode.setVisible(not flow and not water and not cross)
        for row in (self.purpose, self.coulomb):
            self.physics_form.setRowVisible(row, slab)
        self.protocol_form.setRowVisible(self.settle_ns, not bulk and not one)
        self.protocol_form.setRowVisible(self.mts_box, slab)
        self.protocol_form.setRowVisible(self.gas_row, bulk)
        self.protocol_form.setRowVisible(self.accelerations, flow)
        self.protocol_form.setRowVisible(self.refs_on, not water or pair)
        for field, names in ((self.bulk_ns, ("Bulk NPT", "Equilibration", "Equilibration")),
                             (self.settle_ns, ("Slab: settle", "", "Mean volume")),
                             (self.production_ns, ("Slab: production", "Production", "Flow, each force"))):
            self.protocol_form.labelForField(field).setText({"settle_ns": "Settle", "production_ns": "Production"}.get(
                field.objectName().removeprefix("simulate_"), "") if water else
                "Each window" if one and field is self.production_ns else names[0 if slab else 1 if bulk else 2])
        self.thick_mode.setItemText(self.thick_mode.findData("thickness"), "Automatic (at least 300 molecules)" if bulk
                                    else "Slab thickness")

    def use_selected(self, quiet: bool = True, force: bool = False) -> bool:
        """Take the molecule selected in the Molecules dock (on a selection change only while the panel's molecule
        has not been set by hand: ``force`` sets it and keeps following)."""
        if not (self._follow_selection or force):
            return False
        row = self.win._current_row() if hasattr(self.win, "_current_row") else None
        smiles = getattr(row, "smiles", "") if row is not None else ""
        if not smiles:
            if not quiet:
                QMessageBox.information(self, "Simulate", "Select a molecule in the Molecules dock first (one with a "
                                        "SMILES).")
            return False
        name = (getattr(row, "name", "") or getattr(row, "id", "") or "").strip()
        self.set_molecule(smiles, name)
        self._follow_selection = True
        return True

    def set_molecule(self, smiles: str, name: str = "") -> None:
        self.choices = replace(self.choices, smiles=smiles, name=name)
        self.mol_label.setText(f"{name} · {smiles}" if name else smiles)
        self.mol_label.setToolTip(smiles)
        self.component.setText(html.escape(name or smiles))
        self._changed()

    def read_form(self) -> SIM.SlabChoices:
        """The choices as the form has them."""
        size = self.size_box.currentData()
        by_molecules = self.thick_mode.currentData() == "molecules"
        cutoff = float(self.cutoff.value()) if self.cutoff_on.isChecked() else None
        kind = self.kind.currentData()
        return replace(
            self.choices,
            kind=self.choices.kind if kind == "surface" else kind,
            gas=self.gas_on.isChecked(), gas_ns=float(self.gas_ns.value()), accelerations=self.accelerations.text().strip(),
            film=self.film_on.isChecked(), film_area=float(self.film_area.value()), water=self.water_box.currentData(),
            cation=self.cation_box.currentData(), copies=self.copies_box.currentData(), solvent=self.solvent.text().strip(),
            size="pilot" if size == "custom" else size,
            lateral=float(self.lateral.value()) if size == "custom" else None,
            thickness=float(self.thickness.value()) if kind in WATER_LAYERS else
            None if by_molecules or abs(self.thickness.value() - 100.0) < 1e-9 else float(self.thickness.value()),
            molecules=int(self.n_molecules.value()) if by_molecules and kind not in WATER_LAYERS else None,
            vacuum=float(self.vacuum.value()), temperature=float(self.temperature.value()),
            density=float(self.density.value()) if self.density_on.isChecked() else None,
            packing=self.packing.currentData(), orientation=self.orientation.currentData(),
            conformers=self.conformers_box.currentData(), stereo=self.stereo_box.currentData(),
            ff=self.ff_box.currentData(), fccf_torsion=self.fccf_box.currentData(), ether_torsions=self.ether_box.currentData(),
            overrides_file=self.overrides_edit.text().strip(), ff_charges=self.charges_box.currentData(),
            long_range=self.lr_box.currentData(), cutoff=cutoff, purpose=self.purpose.currentData(),
            coulomb_accuracy=self.coulomb.currentData(), engine=self.engine_box.currentData(),
            bulk_ns=float(self.bulk_ns.value()), settle_ns=float(self.settle_ns.value()),
            production_ns=float(self.production_ns.value()), timestep=float(self.timestep_box.currentData()),
            **self._mts_choice(kind),
            seed=int(self.seed.value()), refs="measured" if self.refs_on.isChecked() else "")

    def _mts_choice(self, kind: str) -> dict:
        """The slab's multiple time stepping as the form has it (MTS-2): off, or what the choices hold (the writer's
        default unless ``md setup --mts`` set one)."""
        if kind == "liquid-slab" and self.mts_box.currentData() == "off":
            return {"mts_every": 1, "mts_source": "set", "mts_why": "turned off in Simulate"}
        if self.choices.mts_source == "set" and int(self.choices.mts_every or 1) == 1:
            return {"mts_every": 1, "mts_source": "", "mts_why": ""}
        return {}

    def set_form(self, ch: SIM.SlabChoices) -> None:
        """Put ``ch`` into the form (Apply fix, a template)."""
        self._filling = True
        try:
            if self.kind.currentData() != "surface":
                _select(self.kind, ch.kind)
            self.gas_on.setChecked(bool(ch.gas))
            self.gas_ns.setValue(float(ch.gas_ns))
            self.accelerations.setText(ch.accelerations)
            self.film_on.setChecked(bool(ch.film))
            self.film_area.setValue(float(ch.film_area))
            _select(self.water_box, ch.water)
            self.solvent.setText(ch.solvent)
            _select(self.cation_box, ch.cation)
            _select(self.copies_box, ch.copies)
            if ch.lateral:
                _select(self.size_box, "custom")
                self.lateral.setValue(float(ch.lateral))
            else:
                _select(self.size_box, ch.size)
            if ch.molecules:
                _select(self.thick_mode, "molecules")
                self.n_molecules.setValue(int(ch.molecules))
            else:
                _select(self.thick_mode, "thickness")
                self.thickness.setValue(float(ch.thickness or 100.0))
            self.vacuum.setValue(float(ch.vacuum))
            self.temperature.setValue(float(ch.temperature))
            self.density_on.setChecked(ch.density is not None)
            if ch.density is not None:
                self.density.setValue(float(ch.density))
            _select(self.packing, ch.packing)
            _select(self.orientation, ch.orientation)
            if self.conformers_box.findData(ch.conformers) < 0:             # another N, from a template or a folder
                self.conformers_box.addItem(f"Up to {ch.conformers}", ch.conformers)
            _select(self.conformers_box, ch.conformers)
            _select(self.stereo_box, ch.stereo or "warn")
            _select(self.ff_box, ch.ff)
            _select(self.fccf_box, ch.fccf_torsion)
            _select(self.ether_box, ch.ether_torsions)
            self.overrides_edit.setText(ch.overrides_file)
            _select(self.charges_box, ch.ff_charges)
            _select(self.lr_box, ch.long_range)
            self.cutoff_on.setChecked(ch.cutoff is not None)
            if ch.cutoff is not None:
                self.cutoff.setValue(float(ch.cutoff))
            _select(self.purpose, ch.purpose)
            _select(self.coulomb, ch.coulomb_accuracy)
            _select(self.engine_box, ch.engine)
            self.bulk_ns.setValue(float(ch.bulk_ns))
            self.settle_ns.setValue(float(ch.settle_ns))
            self.production_ns.setValue(float(ch.production_ns))
            _select(self.timestep_box, float(ch.timestep))
            _select(self.mts_box, "off" if ch.mts_source == "set" and int(ch.mts_every or 1) == 1 else "")
            self.seed.setValue(int(ch.seed))
            self.refs_on.setChecked(ch.refs == "measured")
        finally:
            self._filling = False
        self.choices = ch
        self._show_overrides()
        self._changed()

    def choose_template(self, key: str) -> bool:
        """Put a setup template's values into the form (SIM-2, ``md.templates``). A template that does not suit the
        molecule (2 fs with hydrogen) is refused with the reason under the list; the rigid pull opens the surface
        kind. Returns whether the template was applied."""
        if self._filling or not key:
            return False
        t = TPL.get(key)
        ok, why = TPL.applies(t, self.choices.smiles)
        if not ok:
            self._filling = True
            _select(self.template_box, self._template_key)
            self._filling = False
            self.template_help.setText(f"<span style='color:{SEVERITY_COLORS['warning']}'>⚠ "
                                       f"{html.escape(why)}</span>")
            return False
        if t.kind == "surface":
            self._filling = True
            _select(self.template_box, self._template_key)
            self._filling = False
            _select(self.kind, "surface")
            return True
        self._template_key = t.key
        ch = TPL.apply(t, self.choices if self.kind.currentData() != self.choices.kind else self.read_form())
        if self.kind.currentData() != ch.kind:
            self._filling = True
            _select(self.kind, ch.kind)
            self._filling = False
        self.set_form(ch)
        if self.template_box.currentData() != t.key:          # chosen through Set up, not the list
            self._filling = True
            _select(self.template_box, t.key)
            self._filling = False
        self._show_template(t)
        if hasattr(self.win, "log"):
            self.win.log(f"Simulate: template {t.title}")
        return True

    def _show_template(self, t) -> None:
        self.template_help.setText(html.escape(f"{t.summary}. Measures: {t.measures}."))
        self.template_info.setText(f"<b>{html.escape(t.title)}</b><br>{html.escape(t.help)}")

    def _changed(self, *_args) -> None:
        if self._filling:
            return
        self.choices = self.read_form()
        ch = self.choices
        custom = self.size_box.currentData() == "custom"
        self.lateral.setEnabled(custom)
        by_mol = self.thick_mode.currentData() == "molecules"
        self.thickness.setVisible(ch.on_water or (not by_mol and not ch.uniform))
        self.water_box.setEnabled(not ch.solvated or not ch.solvent)
        self.film_area.setEnabled(ch.film)
        self.cation_box.setEnabled(ch.film or ch.crossing)
        self.gas_ns.setEnabled(self.gas_on.isChecked())
        self.n_molecules.setVisible(by_mol and not ch.on_water)
        self.density.setEnabled(self.density_on.isChecked())
        self.cutoff.setEnabled(self.cutoff_on.isChecked())
        self.fccf_box.setEnabled(ch.ff in ("", "oplsaa", "oplsaa-pf"))
        self.ether_box.setEnabled(ch.ff in ("", "oplsaa-pf", "oplsaa-any"))
        key = self._key(ch)
        if key != self._typed_key:
            self.typed, self._typed_key = None, None
            self.type_status.setText("")
            self.mixing.setText("from the force field (shown after Check typing)")
        self.review = None
        self.review_status.setText("Changed since the last check." if self.findings.topLevelItemCount() else
                                   "Not checked yet.")
        if float(ch.timestep) > 1.0 and not ch.openmm_only and ch.smiles and TPL.has_hydrogen(ch.smiles):
            self.template_help.setText(f"<span style='color:{SEVERITY_COLORS['warning']}'>⚠ "
                                       + html.escape(f"{ch.timestep:g} fs with hydrogen in the molecule: the "
                                                     "pre-flight check refuses it (1 fs, or a molecule without "
                                                     "hydrogen)") + "</span>")
        self._update_summaries()
        self._sync_protocol()
        self._update_buttons()

    def _update_summaries(self) -> None:
        ch = self.choices
        lat = f"{ch.lateral:g} Å" if ch.lateral else ("40 Å" if ch.size == "pilot" else "50 Å")
        liquid = f"{ch.molecules} molecules" if ch.molecules else ("box size automatic" if ch.uniform else
                                                                   f"{ch.thickness or 100:g} Å slab")
        if ch.on_water:
            liquid = f"{ch.thickness or 50:g} Å of water"
        who = (ch.name or ch.smiles or "no molecule") + (f", {ch.film_area:g} Å² each" if ch.kind == "water-slab" else "") if \
            ch.needs_molecule else "clean water"
        if ch.crossing:
            self.sec_system.set_summary(f"{who} · through the surface of {ch.thickness or 40:g} Å of {W.model(ch.water).label} water · {ch.temperature:g} K")
        elif ch.solvated:
            self.sec_system.set_summary(f"{who} · in {ch.solvent or W.model(ch.water).label + ' water'} · {ch.temperature:g} K")
        else:
            self.sec_system.set_summary(f"{who} · "
                                        + ("bulk · " if ch.uniform else f"{lat} lateral · ") + liquid
                                        + ("" if ch.uniform else f" · {ch.vacuum:g} Å {'beside it' if ch.beside_water else 'vacuum'}") + f" · {ch.temperature:g} K")
        self.sec_system.set_status("✓" if ch.smiles or not ch.needs_molecule else "⚠")
        ff = ch.ff or ("OPLS-AA/PF" if ch.openmm_only else "default (OPLS-AA)")
        lr = {"auto": "recommended long range", "ewald": "full long-range dispersion",
              "cutoff": "LJ cutoff + tail"}["ewald" if ch.on_water or ch.crossing else "cutoff" if ch.solvated else ch.long_range]
        self.sec_ff.set_summary(f"{ff} · {lr}" + (f" · {ch.cutoff:g} Å" if ch.cutoff else "") + (" · with overrides" if ch.overrides_file else ""))
        self.sec_ff.set_status("✓" if self.typed is not None else "")
        times = (f"{ch.bulk_ns:g} + {ch.production_ns:g} ns" + (f" + gas {ch.gas_ns:g} ns" if ch.gas else ", no gas")
                 if ch.bulk else f"bulk {ch.bulk_ns:g} + {ch.settle_ns:g} + {ch.production_ns:g} ns")
        if ch.transport:
            times = f"{ch.bulk_ns:g} + {ch.settle_ns:g} ns + {ch.production_ns:g} ns at {ch.accelerations} nm/ps²"
        if ch.on_water:
            times = f"{ch.settle_ns:g} + {ch.production_ns:g} ns"
        if ch.solvated or ch.crossing:
            times = f"{ch.production_ns:g} ns a window, {ch.total_ns:.3g} ns in all"
        title = {"water-slab": "Film on water", "water-liquid": "Water and another liquid", "bulk-liquid": "Bulk liquid",
                 "liquid-transport": "Viscosity", "solvation": "Solvation energy", "water-surface": "Surface energy"}.get(ch.kind) or TPL.get(self._template_key).title.split(" (")[0]
        self.sec_protocol.set_summary(f"{title} · {times} · {ch.timestep:g} fs")
        eng = "OpenMM" if ch.openmm_only else SIM.ENGINE_LABELS.get(ch.engine, ch.engine).split(" (")[0]
        self.sec_engine.set_summary(f"{eng} · {self.accel_box.currentText().split(':')[0]} · this computer")
        if self.review is None:
            self.sec_review.set_summary("not checked")
            self.sec_review.set_status("")

    def _sync_protocol(self) -> None:
        """The stage list as the writer will write it (no typing needed: the stages depend on the config only)."""
        self.stage_tree.clear()
        try:
            from ..md import liquid as L

            packing = "lattice" if self.choices.packing == "lattice" or not L.find_packmol() else "packmol"
            if self.choices.uniform or self.choices.openmm_only:
                rows = SIM.bulk_stage_rows(self.choices, packing=packing)
            else:
                rows = SIM.stage_rows(SIM.base_config(self.choices, "lammps"), packing)
        except (ValueError, RuntimeError) as exc:
            QTreeWidgetItem(self.stage_tree, ["", "", f"cannot set up: {exc}", ""])
            return
        for r in rows:
            QTreeWidgetItem(self.stage_tree, [r["part"], r["stage"], r["what"], f"{r['ns']:g}"])
        for i in range(4):
            self.stage_tree.resizeColumnToContents(i)

    def _update_buttons(self) -> None:
        idle = not self.busy
        has_mol = bool(self.choices.smiles) or not self.choices.needs_molecule
        for b in (self.check_btn, self.type_btn):
            b.setEnabled(idle and has_mol)
        blocked = self.review is not None and bool(self.review.errors)
        for b in (self.write_btn, self.write_run_btn):
            b.setEnabled(idle and has_mol and not blocked)
            b.setToolTip("A pre-flight error blocks the folder: fix it (Apply fix) and check again" if blocked else
                         ("Write the folder, then run it as a job on this computer (Jobs dock)"
                          if b is self.write_run_btn else "Write the folder (it runs later with Run)"))
        self.probe_btn.setEnabled(idle)
        self._update_run_buttons()

    def _on_step_opened(self, key: str) -> None:
        if key == "runs":
            self.scan_runs()
        if key in ("system",) and not self.choices.smiles:
            self.use_selected(quiet=True)

    def showEvent(self, event) -> None:  # noqa: N802 - Qt's name
        super().showEvent(event)
        if not self.choices.smiles:
            self.use_selected(quiet=True)
        if self.sec_runs.is_open():
            self.timer.start()

    def hideEvent(self, event) -> None:  # noqa: N802 - Qt's name
        super().hideEvent(event)
        self.timer.stop()

    # ------------------------------------------------------------------ workers
    def _start(self, what: str, fn, done, *args, **kwargs) -> None:
        self.busy = what
        self._update_buttons()

        def ok(value) -> None:
            self.busy = ""
            try:
                done(value)
            finally:
                self._update_buttons()

        def failed(msg: str) -> None:
            self.busy = ""
            self._failed(what, msg)
            self._update_buttons()

        # owned by the window, which closes only once its worker threads have stopped (MainWindow.closeEvent)
        workers.start(workers.FunctionWorker(fn, *args, **kwargs), self.win, ok, failed)

    def _failed(self, what: str, msg: str) -> None:
        if what == "typing":
            self.type_status.setText(f"<span style='color:{SEVERITY_COLORS['error']}'>✗ {html.escape(msg)}</span>")
            self.sec_ff.set_status("✗")
        elif what in ("review", "write"):
            self.review_status.setText(f"<span style='color:{SEVERITY_COLORS['error']}'>✗ "
                                       f"{html.escape(msg)}</span>")
            self.sec_review.set_status("✗")
        elif what == "sigma":
            self.sigma_label.setText(f"<span style='color:{SEVERITY_COLORS['error']}'>✗ {html.escape(msg)}</span>")
        else:
            self.engine_text.setText(html.escape(f"{what} failed: {msg}"))
        if hasattr(self.win, "log"):
            self.win.log(f"Simulate: {what} failed: {msg}")

    def _key(self, ch: SIM.SlabChoices) -> tuple:
        return (ch.smiles, ch.ff, ch.fccf_torsion, ch.ether_torsions, self._overrides_stamp(ch.overrides_file), ch.ff_charges, ch.seed, (ch.kind, ch.film, ch.water) if ch.on_water else ())

    def check_typing(self) -> None:
        """Type the molecule with the chosen force field on a worker thread (Force field step)."""
        ch = self.read_form()
        if ch.needs_molecule and not ch.smiles:
            return
        self.type_status.setText("Typing...")

        def done(typed) -> None:
            self._set_typed(ch, typed)

        self._start("typing", SIM.type_choices, done, ch)

    def _set_typed(self, ch: SIM.SlabChoices, typed: SIM.Typed) -> None:
        if self._key(ch) != self._key(self.read_form()):
            return                                  # the form changed meanwhile
        self.typed, self._typed_key = typed, self._key(ch)
        tm = typed.tm
        choice = tm.ff_choice or {}
        auto = " (chosen automatically: the default refused it)" if choice.get("automatic") else ""
        self.type_status.setText(f"<span style='color:{SEVERITY_COLORS['ok']}'>✓</span> "
                                 + html.escape(f"{tm.label}{auto}; {tm.n_atoms} atoms per molecule"))
        self.type_status.setToolTip("\n".join(tm.notes))
        self.mixing.setText(html.escape(f"{tm.mixing} mixing; 1-4 scaling LJ {tm.special_lj[2]:g}, Coulomb "
                                        f"{tm.special_coul[2]:g} (from {tm.forcefield})"))
        self.sec_ff.set_status("✓")

    def run_review(self, then=None) -> None:
        """Check: type (if needed), configure and run the pre-flight checks on a worker thread."""
        ch = self.read_form()
        if ch.needs_molecule and not ch.smiles:
            QMessageBox.information(self, "Simulate", "Select a molecule in the Molecules dock first.")
            return
        typed = self.typed if self._typed_key == self._key(ch) else None
        folder = self._folder(ch, create=False)
        self.review_status.setText("Checking..." + ("" if typed else " (typing the molecule first)"))

        def done(rv: SIM.Review) -> None:
            self._set_typed(ch, rv.typed)
            if self._key(ch) == self._key(self.read_form()):
                self.review = rv
                self._show_review(rv)
            if then is not None:
                then(rv)

        self._start("review", SIM.review, done, ch, typed, folder=folder.parent if folder else None)

    def _show_review(self, rv: SIM.Review) -> None:
        errs, warns = rv.errors, rv.warnings
        color = SEVERITY_COLORS["error" if errs else "warning" if warns else "ok"]
        head = ("cannot be written: fix the errors" if errs else "can be written" +
                (": the warnings are worth a look" if warns else ""))
        self.review_status.setText(f"<span style='color:{color}'><b>Pre-flight checks: {html.escape(rv.summary)}"
                                   f"</b></span> — {html.escape(head)}")
        self.sec_review.set_summary(rv.summary)
        self.sec_review.set_status("✗" if errs else "⚠" if warns else "✓")
        self._fill_findings()
        lines = [html.escape(x) for x in rv.lines()]
        lines.append("<b>Run time</b> (each machine's MD benchmark): " + "; ".join(html.escape(x)
                                                                                   for x in rv.estimate))
        self.review_text.setText("<br>".join(lines))
        lr = rv.long_range
        lr_lines = [lr["recommendation"]["summary"]]
        if lr["chosen_by"] == "user" and lr.get("differences"):
            lr_lines.append("Your choice differs in: " + "; ".join(lr["differences"]))
        lr_lines += [f"⚠ {w}" for w in lr.get("warnings") or []]
        self.lr_text.setText("<br>".join(html.escape(x) for x in lr_lines))
        self.lr_text.setStyleSheet("")
        self._update_summaries()
        self.sec_review.set_summary(rv.summary)
        self.sec_review.set_status("✗" if errs else "⚠" if warns else "✓")
        self._update_buttons()

    def _fill_findings(self) -> None:
        self.findings.clear()
        rv = self.review
        if rv is None:
            return
        order = {"error": 0, "warning": 1, "note": 2, "ok": 3}
        show_ok = self.all_checks.isChecked()
        for f in sorted(rv.findings, key=lambda f: order.get(f.severity, 9)):
            if f.severity == "ok" and not show_ok:
                continue
            it = QTreeWidgetItem(self.findings, [f"{SEVERITY_MARKS.get(f.severity, '')} {f.title}", f.message])
            brush = QBrush(QColor(SEVERITY_COLORS.get(f.severity, "#555")))
            it.setForeground(0, brush)
            tip = f.message + (f"\nFix: {f.fix}" if f.fix else "")
            it.setToolTip(0, tip)
            it.setToolTip(1, tip)
            it.setData(0, Qt.ItemDataRole.UserRole, f)
        self.findings.resizeColumnToContents(0)

    def _on_finding(self) -> None:
        it = self.findings.currentItem()
        f = it.data(0, Qt.ItemDataRole.UserRole) if it is not None else None
        fix = SIM.fix_for(f, self.choices) if f is not None else None
        self.apply_btn.setEnabled(fix is not None and not self.busy)
        self.apply_btn.setText(f"Apply: {fix[0]}" if fix else "Apply fix")
        self.apply_btn.setToolTip(f.fix if f is not None and f.fix else "")

    def apply_fix(self) -> bool:
        """Apply the selected finding's fix to the form (``md.simulate.fix_for``), then check again."""
        it = self.findings.currentItem()
        f = it.data(0, Qt.ItemDataRole.UserRole) if it is not None else None
        fix = SIM.fix_for(f, self.choices) if f is not None else None
        if fix is None:
            return False
        self.set_form(fix[1])
        if hasattr(self.win, "log"):
            self.win.log(f"Simulate: applied {fix[0]} ({f.title})")
        self.run_review()
        return True

    def _folder(self, ch: SIM.SlabChoices, create: bool = True) -> Path | None:
        text = self.folder_edit.text().strip()
        if text:
            return Path(text).expanduser()
        root = getattr(getattr(self.win, "s", None), "output_dir", "") or ""
        if not root:
            return None
        return SIM.default_folder(root, ch) if create else Path(root).expanduser() / SIM.folder_name(ch)

    def _browse_folder(self) -> None:
        start = self.folder_edit.text() or str(getattr(getattr(self.win, "s", None), "output_dir", "") or "")
        folder = QFileDialog.getExistingDirectory(self, "Folder for the MD run (an empty or new folder)", start)
        if folder:
            self.folder_edit.setText(folder)

    def write_folder(self, run: bool = False) -> None:
        """Write the folder on a worker thread (the pre-flight checks run again; an error refuses it), then add it
        to the Runs list and, with ``run``, submit it as an MD job."""
        ch = self.read_form()
        if ch.needs_molecule and not ch.smiles:
            QMessageBox.information(self, "Simulate", "Select a molecule in the Molecules dock first.")
            return
        folder = self._folder(ch)
        if folder is None:
            QMessageBox.information(self, "Simulate", "Choose a folder for the run (no output folder is set).")
            return
        if folder.exists() and any(folder.iterdir()):
            QMessageBox.information(self, "Simulate", f"{folder} is not empty: choose a new folder.")
            return
        typed = self.typed if self._typed_key == self._key(ch) else None
        self.review_status.setText(f"Writing {folder}...")

        def done(setup) -> None:
            self.written(setup, run)

        def job():
            return SIM.write(ch, folder, typed)

        self._start("write", job, done)

    def written(self, setup, run: bool) -> None:
        folder = Path(setup.out_dir)
        from ..md import preflight as PF

        self.review_status.setText(html.escape(f"Wrote {folder} ({setup.n_molecules} molecules, {setup.n_atoms:,} "
                                               f"atoms; pre-flight: {PF.summary(setup.findings)})"))
        self.folder_edit.clear()
        if hasattr(self.win, "log"):
            self.win.log(f"Simulate: wrote {folder}")
        self.runs = [r for r in self.runs if r["folder"] != str(folder)]
        self.runs.insert(0, {"folder": str(folder), "name": folder.name, "template": self.choices.kind,
                             "state": "written", "engine": setup.config.engine, "alive": False})
        self._fill_runs(select=str(folder))
        if run:
            self.submit(folder)
        self.steps.open("runs")

    # ------------------------------------------------------------------ the engine
    def probe_lammps(self) -> None:
        """Which LAMMPS this computer runs and the variants its build can run (a worker thread)."""
        def probe() -> list[str]:
            from ..md import bench

            info, why = bench.find_lammps()
            if info is None:
                return [f"LAMMPS: {why}"]
            out = [f"LAMMPS {info.version or ''} at {info.path}"]
            for name in bench.DEFAULT_VARIANTS:
                ok, reason = bench.can_run(info, bench.parse_variant(name))
                out.append(f"{'✓' if ok else '✗'} {name}" + ("" if ok else f": {reason}"))
            return out

        self.engine_text.setText("Looking for LAMMPS...")
        self._start("probe", probe, lambda lines: self.engine_text.setText("<br>".join(html.escape(x)
                                                                                          for x in lines)))

    # ------------------------------------------------------------------ runs
    def _root(self) -> Path | None:
        root = getattr(getattr(self.win, "s", None), "output_dir", "") or ""
        return Path(root).expanduser() if root else None

    def scan_runs(self) -> None:
        root = self._root()
        if root is None or not root.is_dir() or self.busy == "scan":
            self._fill_runs()
            return
        keep = self.selected_run()

        def done(found: list[dict]) -> None:
            known = {r["folder"] for r in found}
            extra = [r for r in self.runs if r["folder"] not in known and Path(r["folder"]).is_dir()]
            self.runs = extra + found
            self._fill_runs(select=keep)

        workers.start(workers.FunctionWorker(SIM.find_runs, root), self.win, done,
                      lambda msg: self._failed("the run scan", msg))

    def _fill_runs(self, select: str | None = None) -> None:
        self.run_box.blockSignals(True)
        self.run_box.clear()
        for r in self.runs:
            state = r.get("state", "")
            self.run_box.addItem(f"{Path(r['folder']).name} · {state}", r["folder"])
            self.run_box.setItemData(self.run_box.count() - 1, r["folder"], Qt.ItemDataRole.ToolTipRole)
        self.run_box.blockSignals(False)
        if select:
            _select(self.run_box, select)
        self._on_run_selected()

    def selected_run(self) -> str | None:
        return self.run_box.currentData() if self.run_box.count() else None

    def _on_run_selected(self) -> None:
        self.sigma, self._plot_cache = None, None
        self.sigma_label.setText("")
        self.refresh_run()
        folder = self.selected_run()
        if folder:
            how = SIM.ANALYSES.get(SIM.folder_kind(folder))
            js = Path(folder) / f"{how.file}.json" if how else None
            if js is not None and js.is_file():
                try:
                    import json

                    self.sigma = json.loads(js.read_text(encoding="utf-8"))
                    self.sigma_label.setText(html.escape(how.line(self.sigma)) + f" (from {js.name})")
                except (OSError, ValueError, KeyError, TypeError):
                    pass
        if self.sec_runs.is_open() and self.isVisible():
            self.timer.start()

    def _job_for(self, folder: str | None):
        queue = getattr(self.win, "job_queue", None)
        if queue is None or not folder:
            return None
        from .job_queue import FINISHED

        return next((j for j in queue.jobs if j.is_md and j.output_dir is not None
                     and str(j.output_dir) == str(folder) and j.status not in FINISHED), None)

    def refresh_run(self) -> None:
        """The selected run's state line and plot (the timer calls this while the Runs step is open)."""
        folder = self.selected_run()
        if not folder:
            self.run_status.setText("No run selected: write one above, or Refresh to list the output folder's runs.")
            self._update_run_buttons()
            self._update_plot()
            return
        from ..md import supervisor as SV

        try:
            st = SV.read_status(folder)
        except Exception as exc:  # noqa: BLE001 - a folder that cannot be read now
            st = {"state": "unknown", "error": f"{type(exc).__name__}: {exc}"}
        self._status = st
        line = SIM.status_line(st)
        job = self._job_for(folder)
        if job is not None:
            line += f" · job {job.number} ({job.status})"
        alerts = (st.get("progress") or {}).get("alerts") or []
        text = html.escape(line)
        if alerts:
            text += "<br>" + "<br>".join(f"<span style='color:{SEVERITY_COLORS['warning']}'>⚠ {html.escape(a)}</span>"
                                         for a in alerts[-3:])
        pf = st.get("preflight") or {}
        if pf.get("summary"):                   # SIM-3: what the pre-flight checks found, as run.json keeps it
            text += "<br>" + html.escape(f"Pre-flight checks: {pf['summary']}")
        self.run_status.setText(text)
        for r in self.runs:
            if r["folder"] == str(folder) and st.get("state") and r.get("state") != st["state"]:
                r["state"] = st["state"]
                i = self.run_box.currentIndex()
                self.run_box.setItemText(i, f"{Path(folder).name} · {st['state']}")
        self._update_plot()
        self._update_run_buttons()

    def _plot_colors(self) -> None:
        """The plot in the window's light or dark colours."""
        from .plot_panel import _DARK, _LIGHT

        dark = self.palette().color(self.backgroundRole()).lightness() < 128
        if getattr(self, "_plot_dark", None) == dark:
            return
        import pyqtgraph as pg

        self._plot_dark = dark
        col = _DARK if dark else _LIGHT
        self._muted = col["muted"]
        self.plot.setBackground(col["bg"])
        self.curve.setPen(pg.mkPen("#5aa9e6" if dark else "#2471a3", width=1.8))
        for side in ("left", "bottom"):
            ax = self.plot.getPlotItem().getAxis(side)
            ax.setPen(col["muted"])
            ax.setTextPen(col["muted"])

    def _choose_plot(self) -> None:
        self._plot_chosen = True
        self._update_plot()

    def _update_plot(self) -> None:
        folder = self.selected_run()
        live = {}
        if folder:
            if self._live is None or str(self._live.folder) != str(folder):
                self._live = LIVE.Reader(folder)
            live = self._live.read()
            first = next(iter(live), "Temp")             # what the run is for, until the user picks something
            if not self._plot_chosen and self.plot_box.currentData() != first:
                self.plot_box.blockSignals(True)
                self.plot_box.setCurrentIndex(self.plot_box.findData(first))
                self.plot_box.blockSignals(False)
        col = self.plot_box.currentData()
        self.live_text = "; ".join(r.text + (f" ({r.reference_word} {r.reference:.{LIVE.DIGITS[r.key]}f})" if r.reference else "")
                                   for r in live.values() if r.text)
        self.live_label.setText(html.escape(self.live_text))
        self.live_label.setVisible(bool(self.live_text))
        if self.plot is None:
            return
        shown = live.get(col)
        if shown is None and col in LIVE.LABELS:
            self._draw([], [], x_label=LIVE.X_LABELS[col], label=LIVE.LABELS[col])
        elif shown is not None:
            self._draw(shown.mean_x, shown.mean, shown, shown.x_label, shown.label)
        else:
            series = {}
            if folder:
                try:
                    series = SIM.thermo_series(folder)
                except Exception:  # noqa: BLE001 - a log being written: the next refresh reads it
                    series = {}
            self._draw(*series.get(col, ([], [])), label=SIM.PLOT_COLUMNS.get(col, col))

    def _draw(self, xs, ys, live: LIVE.Live | None = None, x_label: str = "simulated time (ns)", label: str = "") -> None:
        """A curve, and for a live quantity its blocks, error band, start and measured value."""
        import numpy as np

        self.curve.setData(np.asarray(xs, float), np.asarray(ys, float))
        self.blocks.setData(*((live.x, live.y) if live is not None else ([], [])))
        ok = np.isfinite(live.error) if live is not None else np.zeros(0, bool)
        for sign, edge in zip((-1, 1), self.band):
            edge.setData(live.mean_x[ok], live.mean[ok] + sign * live.error[ok]) if ok.any() else edge.setData([], [])
        for line, value in ((self.start_line, live.start if live else None), (self.ref_line, live.reference if live else None)):
            line.setVisible(value is not None)
            if value is not None:
                line.setValue(value)
        self._plot_colors()
        pi = self.plot.getPlotItem()
        pi.setLabel("left", label, color=self._muted)
        pi.setLabel("bottom", x_label, color=self._muted)
        pi.enableAutoRange()
        if live is not None and live.start is not None and len(live.mean):
            ys = [*live.y[live.x > live.start], *([live.reference] if live.reference is not None else [])]
            pi.setYRange(min(ys), max(ys), padding=0.12)         # the settling time may start far away: not the scale's
        self.plot_points = len(live.x) if live is not None else len(xs)

    def _update_run_buttons(self) -> None:
        folder = self.selected_run()
        st = getattr(self, "_status", {}) if folder else {}
        state = st.get("state")
        job = self._job_for(folder)
        alive = bool(st.get("alive"))
        self.run_btn.setText("Resume" if (st.get("segments") or st.get("unrecorded")) and state != "done" else "Run")
        self.run_btn.setEnabled(bool(folder) and job is None and not alive and state not in ("done", "unknown", None))
        self.queue_btn.setEnabled(self.run_btn.isEnabled() and getattr(self.win, "run_queue_panel", None) is not None)
        self.pause_btn.setEnabled(bool(folder) and (alive or job is not None) and state in ("running",))
        self.stop_btn.setEnabled(bool(folder) and (alive or job is not None))
        self.open_btn.setEnabled(bool(folder))
        how = SIM.ANALYSES.get(SIM.folder_kind(folder)) if folder else None
        self.write_up_btn.setEnabled(bool(folder) and SIM.is_liquid_folder(folder))
        self.structure_btn.setEnabled(LS.has_frames(folder))
        shown = how or SIM.ANALYSES["liquid-slab"]
        self.sigma_btn.setText(shown.button)
        self.sigma_btn.setToolTip(shown.tip)
        self.sigma_btn.setEnabled(bool(how) and not self.busy and how.has_outputs(folder))

    def submit(self, folder) -> object | None:
        """Run (or resume) ``folder`` as an MD job on this computer: the same path as Run MD folder... (the engine
        is the folder's, chosen when it was written; the pre-flight dialog asks first about warnings)."""
        from .job_monitor import confirm_preflight, preflight_findings
        from .job_queue import md_job

        queue = getattr(self.win, "job_queue", None)
        if queue is None:
            return None
        if self._job_for(folder) is not None:
            return None
        findings = preflight_findings(folder)
        if findings and not confirm_preflight(self.win, folder, findings):
            return None
        variant = self.accel_box.currentData() if self.accel_box.currentData() != "auto" else None
        threads = int(self.threads.value()) or None
        job = queue.submit(md_job(folder, variant=variant, threads=threads))
        dock = getattr(self.win, "jobs_dock", None)
        if dock is not None:
            dock.show()
            dock.raise_()
        mon = getattr(self.win, "job_monitor", None)
        if mon is not None:
            mon.select(job.number)
        self.refresh_run()
        return job

    def run_selected(self):
        folder = self.selected_run()
        return self.submit(folder) if folder else None

    def queue_selected(self) -> bool:
        """The selected run at the end of the run queue (``gui.run_queue_panel``), and the queue in front."""
        folder, panel = self.selected_run(), getattr(self.win, "run_queue_panel", None)
        if not folder or panel is None:
            return False
        panel.add([folder])
        dock = getattr(self.win, "run_queue_dock", None)
        if dock is not None:
            dock.show()
            dock.raise_()
        return True

    def show_run(self, folder: str) -> None:
        """The run in the Runs step, whether the last scan found it or not."""
        folder = str(folder)
        if all(r["folder"] != folder for r in self.runs):
            self.runs.insert(0, {"folder": folder, "state": ""})
        self._fill_runs(select=folder)
        self.steps.open("runs")
        dock = getattr(self.win, "simulate_dock", None)
        if dock is not None:
            dock.show()
            dock.raise_()

    def pause_selected(self, now: bool = False) -> bool:
        folder = self.selected_run()
        if not folder:
            return False
        job = self._job_for(folder)
        queue = getattr(self.win, "job_queue", None)
        if job is not None and queue is not None:
            ok = queue.pause_md(job.number, now=now)
        else:
            from ..md import supervisor as SV

            try:
                msg = SV.request_pause(folder, now=now)
                ok = True
                if hasattr(self.win, "log"):
                    self.win.log(f"Simulate: {msg}")
            except Exception as exc:  # noqa: BLE001 - shown
                QMessageBox.warning(self, "Simulate", f"Could not pause {folder}:\n{exc}")
                ok = False
        self.refresh_run()
        return ok

    def open_selected(self) -> bool:
        folder = self.selected_run()
        return bool(folder) and QDesktopServices.openUrl(QUrl.fromLocalFile(str(folder)))

    def compute_sigma(self) -> None:
        """The selected run's analysis (``SIM.ANALYSES``: md surface-tension for a slab) on a worker thread: the result
        in the panel, the report in the folder."""
        folder = self.selected_run()
        if not folder:
            return
        how = SIM.ANALYSES.get(SIM.folder_kind(folder))
        if how is None:
            return
        self.sigma_label.setText("Computing σ..." if how.file == "surface_tension" else
                                 f"Computing the {how.button.lower()}...")

        def done(result: dict) -> None:
            self.sigma = result
            self.sigma_label.setText(html.escape(how.line(result)) + f" (report: {how.file}.md)")

        self._start("sigma", how.analyze, done, folder)

    def structure(self):
        """The structure window on the selected run (``md.liquid_structure``)."""
        from .liquid_structure_dialog import LiquidStructureDialog

        folder = self.selected_run()
        if not LS.has_frames(folder):
            return None
        dlg = getattr(self, "_structure", None)
        if dlg is None:
            dlg = self._structure = LiquidStructureDialog(self.win)
        dlg.show()
        dlg.raise_()
        dlg.open_folder(folder)
        return dlg

    def compare_repeats(self):
        """The repeats window on the listed runs, the selected one and its repeats ticked (``md.repeats``)."""
        from . import repeats_dialog

        return repeats_dialog.show_for(self.win, [r["folder"] for r in self.runs], self.selected_run())

    def write_up(self):
        """The write-up window on the listed runs, the selected one and its replicas ticked."""
        from .write_up_dialog import WriteUpDialog

        dlg = getattr(self, "_write_up", None)
        if dlg is None:
            dlg = self._write_up = WriteUpDialog(self.win)
        dlg.set_runs([r["folder"] for r in self.runs], self.selected_run())
        dlg.show()
        dlg.raise_()
        return dlg


# ---------------------------------------------------------------------------------------------- install
def install(win) -> None:
    """Follow the MD runs that a supervisor on this computer runs now (design §5: closing the window leaves a run
    going; the next window re-attaches to it through its folder). A first look shortly after the start."""
    QTimer.singleShot(3000, win, lambda: reattach(win))
    from . import repeats_dialog

    repeats_dialog.install(win)              # Tools > Compare MD repeats... (MD-REPEATS-1)


def reattach(win, wait: bool = False):
    """Scan the output folder for runs a supervisor here runs and follow each one the queue does not have yet
    (``JobQueue.attach_md``). ``wait``: scan on this thread (tests). Returns the folders attached (``wait``)."""
    queue, s = getattr(win, "job_queue", None), getattr(win, "s", None)
    root = s.output_path() if s is not None else None        # also the default folder, for which ``output_dir`` is empty
    if getattr(win, "closed", False) or getattr(win, "_closing", False):
        return []                           # a window that closes starts no new work
    if queue is None or root is None or not root.is_dir():
        return []

    def attach(folders) -> list:
        from .job_queue import FINISHED

        done = []
        have = {str(j.output_dir) for j in queue.jobs if j.is_md and j.output_dir is not None
                and j.status not in FINISHED}
        for f in folders or []:
            if str(f) not in have:
                queue.attach_md(f)
                done.append(f)
                if hasattr(win, "log"):
                    win.log(f"Following the MD run in {f} (its supervisor runs on this computer)")
        return done

    def found(folder) -> list:
        from ..md import supervisor as SV

        return sorted(SIM.attachable(folder), key=lambda f: SV.run_by(f) != "window")       # one is followed at a time: a window's own runs first

    if wait:
        return attach(found(root))
    workers.start(workers.FunctionWorker(found, root), win, attach, lambda _msg: None)
    return []
