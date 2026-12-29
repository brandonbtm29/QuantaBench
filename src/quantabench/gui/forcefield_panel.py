"""The Force fields workspace (FF-PIPE): which parameters molecules get, where the numbers come from, and how fits did.

Two docks, arranged as OVITO arranges its pipeline and its data inspector:

    Force field (right)     the force field and its options (``md.ff_compare.Choice``, everything ``ff build`` and ``ff compare``
                            take), the buttons that give molecules their parameters, and what the current molecule got: its grade
                            and why, the counts, the torsions to fit first, what the force field noted. Save writes the report
                            files, and Use in Simulate puts molecule and force field into the Simulate dock.
    Parameters (bottom)     the data as tables (``gui.forcefield_tables``) and the fits (``gui.forcefield_fits``)

- **Selecting a molecule** in the Molecules list while a dock of this page is in view gives it its parameters at once, on a worker
  thread, when the force field needs no other program. The row it adds is a look: choosing another force field changes it.
  Selected molecules and All molecules keep a row for each molecule and force field, so two choices can be compared.
- **Folders** of ``ff build`` and of MD runs are read with the parameters they were written with (Add folder).
- **Marking atoms:** a line of a table selects its atoms in the shared selection of the 2D and 3D views. The force field types
  the molecule from its SMILES, as an MD set-up does, while the views may show a built conformer with another numbering; the two are
  matched by their bonds (``graph_map``), and the tables show the view's numbers. A molecule that is not the one in view, such as
  one read from a run folder, is shown in its own geometry (``MainWindow.show_structure``) until another one is selected.
"""

from __future__ import annotations

import html
import threading
from dataclasses import dataclass, replace
from pathlib import Path
from types import SimpleNamespace

from PySide6.QtCore import QObject, Qt, QTimer, Signal
from PySide6.QtWidgets import (
    QDockWidget,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMenu,
    QMessageBox,
    QProgressBar,
    QPushButton,
    QScrollArea,
    QSpinBox,
    QTabWidget,
    QToolButton,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..md import ff_any as A
from ..md import ff_compare as FC
from ..md import forcefield as F
from ..md import simulate as SIM
from . import workers
from .collapsible import InfoLabel, Notes, Section, more_options, with_info
from .forcefield_tables import (
    GRADE_COLORS,
    REFUSED_COLOR,
    CompareTab,
    MoleculesTab,
    ParametersTab,
    PublishedTab,
    atom_names,
    pick,
)
from .forms import grow
from .simulate_panel import _combo, _label, _select

FCCF_LABELS = (("gromacs", "GROMACS' 1,2-difluoride term (V3 = 0; the validated runs)"),
               ("wj2001", "Watkins & Jorgensen 2001 (V3 = 0.25 kcal/mol)"))
ETHER_LABELS = (("", "Default (the refit for perfluoroethers, published for the rest)"),
                ("black2017", "Black et al. 2017, as published"), ("refit2026", "Refitted to quantum chemistry"))
LPG_CHARGE_LABELS = (("raw", "As LigParGen gives them"), ("symmetric", "Averaged over equivalent atoms"))
KIND_WORDS = {"lj": "Lennard-Jones types", "charge": "Charges", "bond": "Bonds", "angle": "Angles", "dihedral": "Torsions", "improper": "Impropers"}


# --------------------------------------------------------------------------------------- the molecule in the view
def graph_map(tm, mol) -> list[int] | None:
    """For each atom of the typed molecule ``tm`` its number in the RDKit molecule ``mol``; None when they are not the same molecule."""
    n = mol.GetNumAtoms()
    theirs = SimpleNamespace(n_atoms=n, elements=[a.GetSymbol() if a.GetAtomicNum() else "M" for a in mol.GetAtoms()], atom_types=[""] * n, charges=[0.0] * n,
                             bonds=[(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()])
    return FC.match_atoms(theirs, tm)


def overrides_stamp(path: str) -> int:
    """When the overrides file ``path`` was last written: one that was edited gives other parameters under the same name."""
    try:
        return Path(path).expanduser().stat().st_mtime_ns if path else 0
    except OSError:
        return -1


def entry_mol(tm):
    """``tm`` as an RDKit molecule in its own geometry and numbering, with the bond orders of its SMILES where they fit."""
    from rdkit import Chem
    from rdkit.Geometry import Point3D

    mol = None
    try:
        mol = Chem.AddHs(Chem.MolFromSmiles(tm.smiles))
        if graph_map(tm, mol) != list(range(tm.n_atoms)):
            mol = None
    except Exception:  # noqa: BLE001 - a SMILES RDKit cannot read: single bonds then
        mol = None
    mol = Chem.Mol(mol) if mol is not None else FC.bond_graph(tm)
    mol.RemoveAllConformers()
    conf = Chem.Conformer(tm.n_atoms)
    for i, p in enumerate(tm.positions):
        conf.SetAtomPosition(i, Point3D(*(float(x) for x in p)))
    mol.AddConformer(conf, assignId=True)
    return mol


@dataclass(frozen=True)
class Look:
    """What the tables say about an entry, worked out once."""

    forcefield: str
    grade: str
    why: str
    not_published: int
    scored: int
    charges: str
    fits: int
    origin: str
    counts: dict                    # kind -> {status: how many atoms or terms}


class TypeWorker(QObject):
    """Types molecules one after another in a worker thread; each comes back as soon as it is done."""

    entry = Signal(object)
    progress = Signal(int, int)
    done = Signal(object)
    failed = Signal(str)

    def __init__(self, items, choice, closing=lambda: False):
        super().__init__()
        self.items, self.choice, self.closing = list(items), choice, closing
        self.stamp = overrides_stamp(choice.overrides_file)
        self._stop = threading.Event()

    def stop(self) -> None:
        self._stop.set()

    def stopped(self) -> bool:
        return self._stop.is_set() or self.closing()

    def run(self) -> None:
        try:
            self.done.emit(FC.type_many(self.items, self.choice, progress=self.progress.emit, stop=self.stopped, on_entry=self.entry.emit))
        except Exception as exc:  # noqa: BLE001 - shown in the panel
            self.failed.emit(f"{type(exc).__name__}: {exc}")


class ForceFieldPanel(QWidget):
    """The Force field dock, and the entries every table of the page shows."""

    entriesChanged = Signal()
    currentChanged = Signal()
    choiceChanged = Signal()

    def __init__(self, win, parent=None):
        super().__init__(parent)
        self.win = win
        self.entries: list = []
        self.current = None
        self.worker: TypeWorker | None = None
        self.tables: ParametersPanel | None = None       # the Parameters dock's widget (``install``)
        self._looks: dict[int, tuple] = {}
        self._stamps: dict[int, int] = {}                # id(entry) -> ``overrides_stamp`` of the file it was typed with
        self._glances: dict[str, object] = {}            # list id -> the row that only a look at the molecule made
        self._glance: TypeWorker | None = None
        self._pending = False
        self._picking = False
        self._map: tuple | None = None                   # (typed molecule, molecule in the view, mapping)
        self._wait: tuple | None = None                  # (entry, atoms) to mark once the list's molecule is read
        # which molecule the page is about, see ``set_current`` and ``_settle``
        self._own: tuple | None = None                   # (entry, molecule in the view): the last entry shown with its own geometry
        self.replaced: dict[int, tuple] = {}             # id of an entry -> (it, the one in its place) until the Molecules table is filled
        self._keep = None                                # the entry picked last, until the list or the form asks for another one
        self._at: str | None = None                      # the list's molecule when the current one was set; None: a click released it
        self._moving = False                             # ``bring_into_view`` is at work
        self._filling = False

        lay = QVBoxLayout(self)
        lay.setContentsMargins(4, 4, 4, 4)
        form = grow(QFormLayout())
        self.ff_box = _combo(SIM.FF_LABELS.items(), "ff_choice")
        self.ff_info = InfoLabel()
        form.addRow("Force field", with_info(self.ff_box, self.ff_info))
        lay.addLayout(form)
        lay.addWidget(self._build_buttons())
        inner = QWidget()
        il = QVBoxLayout(inner)
        il.setContentsMargins(0, 0, 0, 0)
        il.setSpacing(4)
        il.addWidget(self._build_more())
        self._build_summary(il)
        il.addStretch(1)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QScrollArea.Shape.NoFrame)
        scroll.setWidget(inner)
        lay.addWidget(scroll, 1)
        lay.addLayout(self._build_ways_on())             # below the scroll area: in sight on a small screen too

        self.ff_box.currentIndexChanged.connect(self._on_choice)
        for box in (self.charges_box, self.lpg_box, self.fccf_box, self.ether_box):
            box.currentIndexChanged.connect(self._on_choice)
        self.seed.valueChanged.connect(self._on_choice)
        self.overrides_edit.editingFinished.connect(self._on_overrides)
        win.mol_list.currentIdChanged.connect(self._on_molecule)
        win.mol_list.clicked.connect(lambda _i: self._on_clicked())
        for emptied in (win.mol_list.proxy.modelReset, win.mol_list.proxy.rowsRemoved):
            emptied.connect(lambda *_a: QTimer.singleShot(0, self, self._on_empty_list))          # once the views were emptied too
        win.viewModeChanged.connect(lambda _m: QTimer.singleShot(0, self, self._settle))          # the Surface Builder was closed
        win.resultChanged.connect(lambda _res: self._on_view())
        win.displayChanged.connect(lambda _d: self._show_summary())
        self._on_choice()
        self._show_summary()

    # ------------------------------------------------------------------ building
    def _build_more(self) -> QWidget:
        self.sec_more, form = more_options("ff_more", "charges, torsion sets, overrides")
        grow(form)
        self.charges_box = _combo(SIM.CHARGE_LABELS.items(), "ff_charges")
        self.charges_box.setToolTip("Where the charges come from. Only the force field for any molecule has this choice; the others have their own.")
        self.charges_label = QLabel("Charges")
        form.addRow(self.charges_label, self.charges_box)
        self.lpg_box = _combo(LPG_CHARGE_LABELS, "ff_ligpargen_charges")
        self.lpg_label = QLabel("LigParGen charges")
        form.addRow(self.lpg_label, self.lpg_box)
        self.fccf_box = _combo(FCCF_LABELS, "ff_fccf")
        form.addRow("F-C-C-F torsion", self.fccf_box)
        self.ether_box = _combo(ETHER_LABELS, "ff_ether_torsions")
        self.ether_box.setToolTip("The torsions beside the O of a perfluoroether or hydrofluoroether (OPLS-AA/PF)")
        form.addRow("Perfluoroether torsions", self.ether_box)
        self.overrides_edit = QLineEdit()
        self.overrides_edit.setObjectName("ff_overrides")
        self.overrides_edit.setPlaceholderText("none: the force field as it is")
        self.overrides_edit.setClearButtonEnabled(True)
        self.overrides_edit.setToolTip("A JSON file of parameters to replace, as Simulate and the --overrides option take it: a fitted torsion "
                                       "for example. Save > Overrides template writes one to start from.")
        browse = QPushButton("Browse...")
        browse.setObjectName("ff_overrides_browse")
        browse.clicked.connect(lambda _c=False: self._browse_overrides())
        row = QHBoxLayout()
        row.addWidget(self.overrides_edit, 1)
        row.addWidget(browse)
        form.addRow("Parameter overrides", row)
        self.overrides_status = _label("", "ff_overrides_status", gray=True)
        self.overrides_status.hide()
        form.addRow("", self.overrides_status)
        self.seed = QSpinBox()
        self.seed.setObjectName("ff_seed")
        self.seed.setRange(0, 2_000_000_000)
        self.seed.setValue(FC.Choice().seed)
        self.seed.setToolTip("Of the 3D geometry the molecule is typed in. It matters only where a stand-in takes its length or angle from "
                             "the geometry, or where charges are computed.")
        form.addRow("Geometry seed", self.seed)
        return self.sec_more

    def _build_buttons(self) -> QWidget:
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(0, 2, 0, 2)
        lay.setSpacing(4)
        lay.addWidget(QLabel("<b>Get parameters for</b>"))
        row = QHBoxLayout()
        self.selected_btn = QPushButton("Selected molecules")
        self.selected_btn.setObjectName("ff_type_selected")
        self.selected_btn.setToolTip("A row in the Molecules table for each molecule selected in the Molecules list, with the force field "
                                     "above. Do it again with another force field to compare them.")
        self.selected_btn.clicked.connect(lambda _c=False: self.type_selected())
        self.all_btn = QPushButton("All molecules")
        self.all_btn.setObjectName("ff_type_all")
        self.all_btn.setToolTip("Every molecule of the Molecules list: which ones the force field covers, and what is missing for the rest")
        self.all_btn.clicked.connect(lambda _c=False: self.type_all())
        row.addWidget(self.selected_btn)
        row.addWidget(self.all_btn)
        lay.addLayout(row)
        row = QHBoxLayout()
        self.add_btn = QPushButton("Add folder...")
        self.add_btn.setObjectName("ff_add_folder")
        self.add_btn.setToolTip("A folder of an MD run or of ff build: its molecules with the parameters the run was written with")
        self.add_btn.clicked.connect(lambda _c=False: self.add_folder_dialog())
        self.clear_btn = QPushButton("Clear")
        self.clear_btn.setObjectName("ff_clear")
        self.clear_btn.setToolTip("Empty the tables. The Molecules list stays as it is.")
        self.clear_btn.clicked.connect(lambda _c=False: self.clear())
        row.addWidget(self.add_btn)
        row.addWidget(self.clear_btn)
        lay.addLayout(row)
        row = QHBoxLayout()
        self.bar = QProgressBar()
        self.bar.setObjectName("ff_progress")
        self.stop_btn = QPushButton("Stop")
        self.stop_btn.setObjectName("ff_stop")
        self.stop_btn.clicked.connect(lambda _c=False: self.stop())
        row.addWidget(self.bar, 1)
        row.addWidget(self.stop_btn)
        lay.addLayout(row)
        self.bar.hide()
        self.stop_btn.hide()
        self.message = _label("", "ff_message", gray=True)
        self.message.hide()
        lay.addWidget(self.message)
        return w

    def _build_summary(self, lay) -> None:
        self.title = _label("", "ff_molecule")
        self.title.setTextFormat(Qt.TextFormat.RichText)
        lay.addWidget(self.title)
        self.grade = _label("", "ff_grade")
        self.grade.setTextFormat(Qt.TextFormat.RichText)
        self.grade.setTextInteractionFlags(Qt.TextInteractionFlag.TextBrowserInteraction)
        self.grade.linkActivated.connect(self._on_link)
        lay.addWidget(self.grade)
        self.counts = _label("", "ff_counts")
        self.counts.setTextFormat(Qt.TextFormat.RichText)
        lay.addWidget(self.counts)
        self.fits = QTreeWidget()
        self.fits.setObjectName("ff_torsions_to_fit")
        self.fits.setHeaderLabels(["Bond", "Types", "Moves", "Status"])
        self.fits.setRootIsDecorated(False)
        self.fits.setUniformRowHeights(True)
        self.fits.setColumnWidth(0, 80)
        self.fits.setColumnWidth(1, 120)
        self.fits.setColumnWidth(2, 60)
        self.fits.setMinimumHeight(90)
        self.fits.setMaximumHeight(170)
        self.fits.currentItemChanged.connect(self._on_fit)
        self.fits.itemClicked.connect(lambda it, _c: self._on_fit(it))
        self.sec_fits = Section("Torsions to fit", self.fits, key="ff_fits", open_=True, settings_key="forcefield/fits_open",
                                info="Bonds that turn on a stand-in torsion, the ones that matter most first: a guess before an analogy, and "
                                     "the bond that moves more of the molecule first. Fit each to a relaxed scan from quantum chemistry and "
                                     "put the result into an overrides file. The Fits tab shows such scans.")
        lay.addWidget(self.sec_fits)
        self.notes = Notes()
        self.notes.setObjectName("ff_notes")
        lay.addWidget(self.notes)

    def _build_ways_on(self) -> QHBoxLayout:
        row = QHBoxLayout()
        self.save_btn = QToolButton()
        self.save_btn.setObjectName("ff_save")
        self.save_btn.setText("Save")
        self.save_btn.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextOnly)
        self.save_btn.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        menu = QMenu(self.save_btn)
        self.a_report = menu.addAction("Report folder...", lambda: self.save_report())
        self.a_report.setToolTip("The report as Markdown, every value with its source, the typed molecule, the torsions to fit and an overrides template")
        self.a_template = menu.addAction("Overrides template...", lambda: self.save_template())
        self.a_template.setToolTip("The stand-in torsions at their present values, to be replaced by fitted ones")
        menu.setToolTipsVisible(True)
        self.save_btn.setMenu(menu)
        self.simulate_btn = QPushButton("Use in Simulate")
        self.simulate_btn.setObjectName("ff_use_in_simulate")
        self.simulate_btn.clicked.connect(lambda _c=False: self.use_in_simulate())
        row.addWidget(self.save_btn)
        row.addWidget(self.simulate_btn)
        row.addStretch(1)
        return row

    # ------------------------------------------------------------------ the choice
    def choice(self) -> FC.Choice:
        """The force field and its options as the form has them; an option the force field does not have stays at its default."""
        ff = self.ff_box.currentData()
        opls = not ff or ff in F.OPLS_BACKENDS
        return FC.Choice(ff=ff, charges=self.charges_box.currentData() if ff == A.KEY else "auto",
                         fccf_torsion=self.fccf_box.currentData() if opls else "gromacs",
                         ether_torsions=self.ether_box.currentData() if not ff or ff in F.ETHER_BACKENDS else "",
                         ligpargen_charges=self.lpg_box.currentData() if ff in F.LIGPARGEN_FFS else "raw",
                         overrides_file=self.overrides_edit.text().strip(), seed=int(self.seed.value()))

    def set_choice(self, c: FC.Choice) -> None:
        self._filling = True
        try:
            for box, value in ((self.ff_box, c.ff), (self.charges_box, c.charges), (self.fccf_box, c.fccf_torsion),
                               (self.ether_box, c.ether_torsions), (self.lpg_box, c.ligpargen_charges)):
                _select(box, value)
            self.overrides_edit.setText(c.overrides_file)
            self.seed.setValue(c.seed)
        finally:
            self._filling = False
        self._check_overrides()
        self._on_choice()

    def _on_choice(self, *_a) -> None:
        if self._filling:
            return
        ff = self.ff_box.currentData()
        self.charges_box.setEnabled(ff == A.KEY)
        self.fccf_box.setEnabled(not ff or ff in F.OPLS_BACKENDS)
        self.ether_box.setEnabled(not ff or ff in F.ETHER_BACKENDS)
        for w in (self.lpg_label, self.lpg_box):
            w.setVisible(ff in F.LIGPARGEN_FFS)
        self.ff_info.setText(self.describe(ff))
        c, d = self.choice(), FC.Choice()
        changed = [w for w, a, b in (("charges", c.charges, d.charges), ("LigParGen charges", c.ligpargen_charges, d.ligpargen_charges),
                                     ("F-C-C-F torsion", c.fccf_torsion, d.fccf_torsion), ("ether torsions", c.ether_torsions, d.ether_torsions),
                                     (f"overrides {Path(c.overrides_file).name}", c.overrides_file, ""), (f"seed {c.seed}", c.seed, d.seed))
                   if a != b]
        self.sec_more.set_summary("changed: " + ", ".join(changed) if changed else "charges, torsion sets, overrides")
        self.choiceChanged.emit()
        self._look_at_selected()

    def describe(self, key: str) -> str:
        """What the ⓘ beside the force field says."""
        from ..md import ff_catalog as CAT

        ffs = {f.key: f for f in CAT.force_fields()}
        if not key:
            a, b = ffs[F.DEFAULT_FF], ffs[F.FALLBACK_FF]
            return (f"<b>The default.</b> {html.escape(a.label)} where it covers the molecule, and {html.escape(b.label)} where only that "
                    f"does. {html.escape(a.covers)} {html.escape(b.covers)}<br><br>{html.escape(b.checked)}")
        f = ffs[key]
        ok, why = CAT.available(key)
        out = [f"<b>{html.escape(f.label)}</b>"] + [html.escape(x) for x in (f.covers, f.charges, f.checked) if x]
        if f.needs:
            out.append(html.escape(f.needs))
        if not ok:
            out.append(f"<b>Not available here:</b> {html.escape(why)}")
        if f.references:
            out.append("<small>" + "<br>".join(html.escape(r) for r in f.references) + "</small>")
        return "<br><br>".join(out)

    def _browse_overrides(self) -> None:
        start = self.overrides_edit.text().strip() or self._start_dir()
        path, _f = QFileDialog.getOpenFileName(self, "Parameter overrides", start, "Overrides (*.json);;All files (*)")
        if path:
            self.overrides_edit.setText(path)
            self._on_overrides()

    def _check_overrides(self) -> bool:
        path, ok = self.overrides_edit.text().strip(), True
        try:
            text = html.escape(SIM.overrides_summary(path))
        except Exception as exc:  # noqa: BLE001 - shown under the field
            ok, text = False, f"<span style='color:{pick(REFUSED_COLOR, self).name()}'>{html.escape(str(exc))}</span>"
        self.overrides_status.setText(text)
        self.overrides_status.setVisible(bool(path))
        return ok

    def _on_overrides(self) -> None:
        if self._check_overrides():
            self._on_choice()

    # ------------------------------------------------------------------ giving molecules their parameters
    def _in_view(self) -> bool:
        return self.isVisible() or (self.tables is not None and self.tables.isVisible())

    def _item(self, row) -> tuple[str, str, str] | None:
        """(id, name, SMILES) of a row of the Molecules list."""
        smiles = row.smiles
        if not smiles:
            from rdkit import Chem

            try:
                smiles = Chem.MolToSmiles(Chem.RemoveHs(self.win._input_of(row).to_mol()))
            except Exception:  # noqa: BLE001 - a molecule without bonds to read
                return None
        return row.id, (row.name or row.id).strip(), smiles

    def _items(self, ids) -> list[tuple[str, str, str]]:
        rows = [r for i in ids if (r := self.win.model.row(i)) is not None]
        items = [self._item(r) for r in rows]
        if lost := sum(x is None for x in items):
            self._say(f"{lost} molecule{'s have' if lost != 1 else ' has'} no structure to read and {'are' if lost != 1 else 'is'} left out.")
        return [x for x in items if x is not None]

    def type_selected(self) -> bool:
        return self.type_ids(self.win.mol_list.selected_ids(), "Select a molecule in the Molecules list first.")

    def type_all(self) -> bool:
        return self.type_ids(self.win.model.ids(), "The Molecules list is empty.")

    def type_ids(self, ids, empty: str = "") -> bool:
        """Give the molecules ``ids`` their parameters with the present choice, a row each. False when nothing started."""
        if self.worker is not None:
            return False
        self._say("")
        items = self._items(ids)
        if not items:
            if empty and not ids:
                self._say(empty)
            return False
        if not self._check_overrides():
            self._say("The overrides file cannot be read. Its field under More options says why.")
            self.sec_more.set_open(True)
            return False
        choice = self.choice()
        if (why := self.missing_program(choice.ff)) and choice.ff not in F.LIGPARGEN_FFS:        # LigParGen's cache needs no program
            self._say(f"Not available on this computer: {why}")
            return False
        self._keep = None                                # the list's molecule is shown when they are done
        self.worker = TypeWorker(items, choice, lambda: bool(getattr(self.win, "_closing", False)))
        self.worker.entry.connect(self._on_entry)
        self.worker.progress.connect(self._on_progress)
        self._busy(len(items))
        workers.start(self.worker, self.win, self._on_done, self._on_failed)
        return True

    @staticmethod
    def missing_program(ff: str) -> str:
        """Why this computer cannot run the program behind ``ff``; empty when it can, or when the force field needs none."""
        if not ff or not F.BACKENDS[ff].external:
            return ""
        ok, why = F.backend_available(ff)
        return "" if ok else why

    def not_available(self, e) -> bool:
        """``e`` has no parameters because a program is missing here, which says nothing about the molecule."""
        return e.tm is None and not e.origin and bool(self.missing_program(e.choice.ff))

    def stop(self) -> None:
        if self.worker is not None:
            self.worker.stop()
            self._say("Stopping after this molecule...")

    def _busy(self, n: int) -> None:
        on = n > 0
        self.bar.setRange(0, n)
        self.bar.setValue(0)
        self.bar.setVisible(on)
        self.stop_btn.setVisible(on)
        for b in (self.selected_btn, self.all_btn, self.add_btn, self.clear_btn):
            b.setEnabled(not on)

    def _on_progress(self, i: int, n: int) -> None:
        self.bar.setMaximum(n)
        self.bar.setValue(i)

    def _on_entry(self, entry) -> None:
        row = self.win.model.row(entry.ident)
        if row is not None and self._same_structure(entry, row):    # else the list or that molecule changed meanwhile
            self.add([entry], quiet=True, stamp=self.worker.stamp if self.worker is not None else 0)

    def _on_done(self, entries) -> None:
        worker, self.worker = self.worker, None
        self._busy(0)
        here = {id(e) for e in self.entries}
        entries = [e for e in entries if id(e) in here]
        n_off = sum(self.not_available(e) for e in entries)
        n_ref = sum(e.tm is None for e in entries) - n_off
        if worker is not None and worker.stopped():
            self._say(f"Stopped after {len(entries)} of {len(worker.items)} molecules.")
        elif n_ref or n_off:
            bits = ([f"{n_ref} of {len(entries)} refused"] if n_ref else []) + ([f"{n_off} of {len(entries)} not available on this computer"] if n_off else [])
            self._say(f"{', '.join(bits)}. The Molecules table says why{', and what is missing' if n_ref else ''}.")
        place = {ident: i for i, ident in enumerate(self.win.model.ids())}
        self.entries.sort(key=lambda e: place.get(e.ident, len(place)) if not e.origin else len(place))       # the list's order, then the rest
        self.entriesChanged.emit()
        if self._kept():
            return
        ident = self.win.mol_list.current_id()
        now = next((e for e in entries if e.ident == ident), None)
        if now is not None:
            self.set_current(now)
            if worker is not None and worker.choice != self.choice():      # the form was changed while it ran
                self._look_at_selected()
        elif self.current is None and ident:
            self._look_at_selected()
        elif self.current is None and entries:
            self.set_current(entries[0], show=True)

    def _on_failed(self, msg: str) -> None:
        self.worker = None
        self._busy(0)
        self._say(msg)
        self.entriesChanged.emit()

    def _say(self, text: str) -> None:
        self.message.setText(text)
        self.message.setVisible(bool(text))

    def add(self, entries, quiet: bool = False, glance: bool = False, stamp: int = 0) -> None:
        """Take ``entries`` into the tables. One of a molecule of the list replaces that molecule's row with the same choice, its look
        (``glance``: this one is a look itself) and every row from before the structure was changed. ``stamp``: ``overrides_stamp`` of
        the file they were typed with."""
        for e in entries:
            old = [x for x in self.entries if e.ident and x.ident == e.ident and not x.origin and not e.origin
                   and (x.choice == e.choice or x.smiles != e.smiles or x is self._glances.get(e.ident))]
            kept = any(x.choice == e.choice and x is not self._glances.get(e.ident) for x in old)      # made with a button: it stays one
            at = self.entries.index(old[0]) if old else len(self.entries)
            for x in old:
                self._forget(x)
                if x is not e:
                    self.replaced[id(x)] = (x, e)
            self.entries.insert(at, e)
            self._stamps[id(e)] = stamp
            if glance and not kept:
                self._glances[e.ident] = e
            if (was := next((x for x in old if x is self.current), None)) is not None:
                self._replace_current(was, e)
        if not quiet or len(self.entries) <= 50:         # a long list is redrawn when it is done
            self.entriesChanged.emit()

    def _drop_replaced(self) -> None:
        """Rows of a molecule that has another structure in the list now (Replace in the Model Kit or the Sketch dock) go."""
        old = [e for e in self.entries if not e.origin and (row := self.win.model.row(e.ident)) is not None and not self._same_structure(e, row)]
        if old:
            self.remove(old)

    def _forget(self, entry) -> None:
        self.entries = [x for x in self.entries if x is not entry]
        self._looks.pop(id(entry), None)
        self._stamps.pop(id(entry), None)
        if self._glances.get(entry.ident) is entry:
            del self._glances[entry.ident]

    def remove(self, entries) -> None:
        for e in list(entries):
            self._forget(e)
        if self.current is not None and not any(x is self.current for x in self.entries):
            self.set_current(None)
        self.entriesChanged.emit()

    def clear(self) -> None:
        self._say("")
        self.remove(self.entries)

    def add_folder_dialog(self) -> None:
        folder = QFileDialog.getExistingDirectory(self, "A folder of an MD run or of ff build", self._start_dir())
        if folder:
            self.add_folders([folder])

    def add_folders(self, paths) -> int:
        """Read the molecules of run and build folders with the parameters they hold; returns how many."""
        got, wrong = [], []
        for p in paths:
            try:
                got += FC.read_entries(p)
            except (OSError, ValueError, KeyError, TypeError) as exc:
                wrong.append(str(exc))
        wrong += [e.error for e in got if e.tm is None]                  # a run beside good ones that cannot be read
        self._say("\n".join(wrong))
        got = [e for e in got if e.tm is not None and not any(x.origin == e.origin and x.name == e.name and x.smiles == e.smiles for x in self.entries)]
        if got:
            self.add(got)
            self.set_current(got[0], show=True)
        return len(got)

    # -- a look at the molecule selected in the list
    def _look_at_selected(self) -> None:
        """Parameters for the molecule selected in the Molecules list, when they come at once and the page is in view."""
        if self._picking or not self._in_view():
            return
        self._keep = None
        self._drop_replaced()
        if self.win.kit_owns_view():
            self._pending = True                         # ``_on_view`` comes back to it when the edit ends
            return
        row = self.win._current_row()
        if row is None:
            self._on_empty_list()
            return
        choice = self.choice()
        have = next((e for e in self.entries if e.ident == row.id and not e.origin and e.choice == choice and self._up_to_date(e, row)), None)
        if have is not None:
            self.set_current(have)
            return
        if choice.ff and F.BACKENDS[choice.ff].external:
            self.set_current(None)
            return
        item = self._item(row)
        if item is None:
            self.set_current(None)
            return
        if self._glance is not None:                     # one at a time; the latest selection is looked at next
            g = self._glance
            self._pending = g.items != [item] or g.choice != choice or g.stamp != overrides_stamp(choice.overrides_file)
            return
        self._pending = False
        self._glance = TypeWorker([item], choice, lambda: bool(getattr(self.win, "_closing", False)))
        workers.start(self._glance, self.win, self._on_glance, self._on_glance_failed)

    def _on_empty_list(self) -> None:
        """The Molecules list has no molecule to show any more: the page's own stays in the views."""
        if self.current is not None and self._in_view() and self.win._current_row() is None:
            self.set_current(self.current, show=True)

    @staticmethod
    def _same_structure(e, row) -> bool:
        smiles = (row.smiles or "").strip()
        return not smiles or e.smiles == smiles

    def _up_to_date(self, e, row) -> bool:
        """The row ``e`` still says what the list's molecule ``row`` gets: neither the structure nor the overrides file changed since."""
        return self._same_structure(e, row) and self._stamps.get(id(e), 0) == overrides_stamp(e.choice.overrides_file)

    def _on_glance(self, entries) -> None:
        look, self._glance = self._glance, None
        row = self.win._current_row()
        if entries and row is not None and entries[0].ident == row.id and entries[0].choice == self.choice() and self._same_structure(entries[0], row):
            self.add(entries, glance=True, stamp=look.stamp if look is not None else 0)
            if not self._kept():
                self.set_current(entries[0])
        if self._pending:
            self._pending = False
            self._look_at_selected()

    def _on_glance_failed(self, msg: str) -> None:
        self._glance = None
        self._pending = False
        self._say(msg)

    def _on_molecule(self, _ident: str = "") -> None:
        self._look_at_selected()

    def _on_clicked(self) -> None:
        """A click on the molecule that is selected already: back to it from a folder's molecule, a scan's geometry, the form a force field
        typed or an empty dock."""
        e, row = self.current, self.win._current_row()
        if self._in_view() and row is not None and (e is None or e.origin or e.ident != row.id or self.win.structure_shown()):
            self._keep = self._at = None
            self.win.show_selected()
            self._look_at_selected()

    def on_shown(self) -> None:
        """A dock of the page came into view. What was picked stays, unless the list or the overrides file moved on meanwhile."""
        self._drop_replaced()
        e, row = self.current, self.win._current_row()
        if e is None or self._at != self.win.mol_list.current_id() or (
                not e.origin and row is not None and e.ident == row.id and not self._up_to_date(e, row)):
            self._look_at_selected()
        else:
            self._settle()

    def showEvent(self, event) -> None:  # noqa: N802 - Qt's name
        super().showEvent(event)
        self.on_shown()

    def left(self) -> None:
        """The page went out of view: the list's molecule back in the views."""
        if not self._in_view() and not getattr(self.win, "_closing", False):
            self.win.show_selected()

    # ------------------------------------------------------------------ the current molecule
    # The dock and the tables are about one entry, ``current``. It comes from the Molecules list, which it then follows (the selected
    # molecule with the form's force field), or it was picked: a row of a table, a folder. A picked one stays until the list or the form
    # is used again, whatever else happens meanwhile: molecules that get their parameters, results that are read, an edit that ends.
    # The views follow ``current``, and all that changes them or it ends in ``_settle``.
    def set_current(self, entry, show: bool = False) -> None:
        """Make ``entry`` the molecule that One molecule and this dock show. ``show``: it was picked, so it goes into the 2D and 3D views and
        is selected in the list, when that has it."""
        changed, self.current = entry is not self.current, entry
        if changed:
            self._show_summary()
            self.currentChanged.emit()
        if show and entry is not None:
            self._pending = False                         # a look at the list's molecule that is still to come
            self.bring_into_view()
            self._keep = entry
        self._at = self.win.mol_list.current_id()
        self._settle()

    def _replace_current(self, old, new) -> None:
        """``new`` is the molecule of ``old`` with the parameters it has now."""
        if self._keep is old:
            self._keep = new
        if self._own is not None and self._own[0] is old and new.tm is not None and new.smiles == old.smiles:
            self._own = (new, self._own[1])
        self.current = new
        self._show_summary()
        self.currentChanged.emit()
        self._settle()

    def _kept(self) -> bool:
        """The current molecule was picked, and the list has not moved on since."""
        return self._keep is not None and self._keep is self.current and self._at == self.win.mol_list.current_id()

    def _settle(self) -> None:
        """Make the views agree with the current molecule, after either of them changed. A scan's geometry stays until its tab is left."""
        e, win = self.current, self.win
        if self._moving or not self._in_view() or win.kit_owns_view() or win._surface_preview:
            return
        own = self._own is not None and self._own[1] is win.shown_mol
        if (own and self._own[0] is e) or (win.structure_shown() and not own):
            return
        own_only = e is not None and (e.origin or win.model.row(e.ident) is None)         # the list does not have it
        if e is not None and self._at == win.mol_list.current_id() and (own_only or self._kept()):
            if own_only or self.mapping() is None:
                self.bring_into_view()
        elif own:
            win.show_selected()

    def look(self, e) -> Look:
        known = self._looks.get(id(e))
        if known is not None and known[0] is e:
            return known[1]
        if e.tm is None:
            out = Look(e.choice.label(), "", e.error, 0, 0, "", 0, Path(e.origin).name, {})
        else:
            used, chosen = e.forcefield, e.choice.label()
            words = used if e.origin or chosen == "default" else chosen if chosen.startswith(used) else f"{used} ({chosen})"
            counts: dict[str, dict[str, int]] = {}
            for r in FC.parameters(e):
                of = counts.setdefault(r.kind, {})
                of[r.cells[0].status] = of.get(r.cells[0].status, 0) + r.cells[0].count
            out = Look(words, e.grade, e.grade_why, e.not_published, e.scored, e.charges, len(A.torsions_to_fit(e.tm)), Path(e.origin).name, counts)
        self._looks[id(e)] = (e, out)
        return out

    def unit(self) -> str:
        return self.win.energy_display().unit()

    def _show_summary(self) -> None:
        e = self.current
        typed = e is not None and e.tm is not None
        for w in (self.counts, self.sec_fits, self.notes):
            w.setVisible(typed)
        self.save_btn.setEnabled(typed)
        why_not = self._not_for_simulate(e)
        self.simulate_btn.setEnabled(e is not None and not why_not)
        self.simulate_btn.setToolTip(why_not or "Set up MD with this molecule and this force field")
        if e is None:
            self.title.setText("")
            ff = self.choice().ff
            if ff and F.BACKENDS[ff].external and self.win._current_row() is not None:
                why = self.missing_program(ff)
                self.grade.setText(f"<b>Not available on this computer:</b> {html.escape(why)}" if why else
                                   "This force field runs another program, so it waits for a button above.")
            else:
                self.grade.setText("Select a molecule in the Molecules list to see its parameters.")
            return
        where = f"<br><span style='color:gray'>from {html.escape(Path(e.origin).name)}</span>" if e.origin else ""
        self.title.setToolTip(e.origin)                              # a path has no place to break a line
        self.title.setText(f"<b>{html.escape(e.name)}</b><br><span style='color:gray'>{html.escape(e.smiles)}</span>{where}")
        if not typed:
            self.grade.setToolTip("")
            if self.not_available(e):
                self.grade.setText(f"<b>Not available on this computer.</b> {html.escape(e.error)}")
                return
            tables = e.choice.ff in ("", F.DEFAULT_FF, F.FALLBACK_FF)       # the groups are what OPLS-AA/PF lacks, no reason of another one
            missing = f"<br>Missing in the published tables: {html.escape(', '.join(e.groups))}." if e.groups and tables else ""
            other = ("" if e.choice.ff == A.KEY or e.choice.overrides_file or e.origin else
                     "<br><a href='any'>Use OPLS-AA for any molecule</a>, which fills the gaps with marked stand-ins.")
            self.grade.setText(f"<b style='color:{pick(REFUSED_COLOR, self).name()}'>Refused.</b> {html.escape(e.error)}{missing}{other}")
            return
        look = self.look(e)
        color = pick(GRADE_COLORS.get(look.grade), self)
        why = look.why[:1].upper() + look.why[1:]
        self.grade.setText(f"<b style='color:{color.name() if color else 'palette(text)'}'>{html.escape(look.grade.capitalize())}.</b> "
                           f"{html.escape(why)}.<br><span style='color:gray'>{html.escape(look.forcefield)}</span>")
        self.grade.setToolTip(e.tm.label)
        rows = "".join(f"<tr><td style='padding-right:12px'>{KIND_WORDS[k]}</td><td>{', '.join(f'{n} {st}' for st, n in look.counts[k].items())}</td></tr>"
                       for k in KIND_WORDS if k in look.counts)
        self.counts.setText(f"<table cellspacing='0' cellpadding='1'>{rows}</table>")
        self._fill_fits(e)
        self.notes.set_notes([html.escape(n) for n in e.tm.notes])

    @staticmethod
    def _not_for_simulate(e) -> str:
        """Why Simulate cannot take ``e``; empty when it can (or when there is nothing to take)."""
        if e is None:
            return ""
        if e.tm is None:
            return "No parameters, so nothing to simulate with"
        if e.tm.forcefield not in F.BACKENDS:
            return "This one comes from its own model, as water does. Simulate chooses the water by itself."
        if e.tm.formal_charge:
            return "This is an ion. Set it up in Simulate as a film on water, with its counter-ion."
        return ""

    def _fill_fits(self, e) -> None:
        fits = A.torsions_to_fit(e.tm)
        self.sec_fits.setVisible(bool(fits))
        self.fits.blockSignals(True)
        self.fits.clear()
        m = self.mapping()
        for r in fits:
            it = QTreeWidgetItem([atom_names(e.tm.elements, r["bond"], m), " / ".join(r["bond_types"]),
                                  "ring" if r["in_ring"] else str(r["heavy_atoms_moved"]), r["status"]])
            it.setData(0, Qt.ItemDataRole.UserRole, list(r["bond"]))
            it.setToolTip(0, "; ".join(r["labels"]))
            it.setToolTip(2, "A ring bond" if r["in_ring"] else f"Turning it moves {r['heavy_atoms_moved']} heavy atoms")
            self.fits.addTopLevelItem(it)
        self.fits.blockSignals(False)
        self.sec_fits.set_summary(f"{len(fits)} bond{'s' if len(fits) != 1 else ''}")
        self.sec_fits.set_status(str(len(fits)))

    def _on_fit(self, item, _old=None) -> None:
        if item is not None:
            self.mark(item.data(0, Qt.ItemDataRole.UserRole))

    def _on_link(self, href: str) -> None:
        if href == "any":
            _select(self.ff_box, A.KEY)

    # ------------------------------------------------------------------ the views
    def mapping(self) -> list[int] | None:
        """For each atom of the current molecule its number in the views; None while the views show another molecule."""
        tm = self.current.tm if self.current is not None else None
        mol = self.win.shown_mol
        if tm is None or mol is None or self.win.kit_owns_view() or self.win._surface_preview:
            return None
        if self._map is None or self._map[0] is not tm or self._map[1] is not mol:
            self._map = (tm, mol, graph_map(tm, mol))
        return self._map[2]

    def view_to_entry(self) -> dict[int, int]:
        return {v: i for i, v in enumerate(self.mapping() or ())}

    def bring_into_view(self) -> bool:
        """The current molecule in the 2D and 3D views: the list's molecule when it is one of them, else its own geometry (a folder's
        molecule, or one the list has in another form, such as an acid that was built as its anion). False when that has to wait."""
        e, win = self.current, self.win
        if e is None or self._moving:
            return False
        self._moving = True
        try:
            row = win.model.row(e.ident) if e.ident and not e.origin else None
            if row is not None and win.mol_list.current_id() != e.ident:
                self._picking = True                      # the row picked here stays, whatever the form's force field is
                try:
                    win.mol_list.select_id(e.ident)
                finally:
                    self._picking = False
            if win.kit_owns_view() or win._surface_preview:
                return False                              # ``_on_view`` follows when they give the views back
            if self._own is not None and self._own[0] is e and self._own[1] is win.shown_mol:
                return True
            if row is not None or e.tm is None:
                win.show_selected()                       # the built molecule, where a folder's or a scan's was shown
            if e.tm is None:
                return False                              # refused: there is nothing to mark
            if row is not None and getattr(win, "_loading", None) == e.ident:
                return False                              # its result is being read: ``_on_view`` follows
            before = self.mapping()
            if row is not None and before is not None:
                return True
            name = f"{e.name} from {Path(e.origin).name}" if e.origin else e.name
            if not win.show_structure(entry_mol(e.tm), e.tm.charges, name):
                return False
            self._own = (e, win.shown_mol)
            if before is not None and before != self.mapping():      # the tables had the numbers of the molecule shown before
                self.currentChanged.emit()
                self._fill_fits(e)
            return self.mapping() is not None
        finally:
            self._moving = False

    def end_scan(self) -> None:
        """The geometry of a scan leaves the views."""
        if self.win.structure_shown() and not (self._own is not None and self._own[1] is self.win.shown_mol):
            self.win.show_selected()
            self._settle()

    def mark(self, atoms) -> bool:
        """Select ``atoms`` (the current molecule's own numbers) in the 2D and 3D views."""
        if not self.bring_into_view():
            if self.current is not None and self.win.kit_owns_view():
                self.win.statusBar().showMessage("Close the Model Kit edit to mark atoms in the view", 6000)
            self._wait = (self.current, list(atoms))
            return False
        self._wait = None
        m = self.mapping()
        self.win.selection.select([m[i] for i in atoms])
        return True

    def _on_view(self) -> None:
        """The list's molecule was shown (again): the numbers in the tables are the view's."""
        if self._pending and self._glance is None and not self.win.kit_owns_view():
            self._pending = False
            self._look_at_selected()
        if self.current is None or not self._in_view():
            return
        self.currentChanged.emit()
        if self.current.tm is not None:
            self._fill_fits(self.current)
        self._settle()
        if self._wait is not None and not self._moving and not self.win.kit_owns_view():
            (e, atoms), self._wait = self._wait, None
            if e is self.current:
                self.mark(atoms)

    # ------------------------------------------------------------------ what the tables ask for
    def to_compare(self) -> tuple[list, str]:
        """(entries, words for them): the rows selected in the Molecules table when there are two or more, else every row."""
        picked = self.tables.molecules.selected() if self.tables is not None else []
        if len(picked) > 1:
            return picked, f"The {len(picked)} selected rows"
        n = len(self.entries)
        return list(self.entries), f"All {n} rows" if n != 1 else "One row"

    def missing_groups(self) -> tuple[list, str]:
        """(``md.ff_census.Group`` rows, a sentence on where to start) for the molecules here that lack published groups."""
        from ..md import ff_census as CENSUS

        seen: dict[str, list[str]] = {}
        for e in self.entries:
            groups = [g for g in e.missing if g not in CENSUS.NOT_GROUPS]            # a salt or an unreadable SMILES lacks no group
            if groups and not e.origin:
                seen.setdefault(e.smiles, groups)
        if not seen:
            return [], ""
        groups = CENSUS.groups_table([(i, g, "") for i, g in enumerate(seen.values())])
        best = max(groups, key=lambda g: g.alone)
        if len(seen) == 1:
            note = (f"Parameters for {best.name} would let OPLS-AA/PF type the one molecule with a gap." if best.alone else
                    "The one molecule with a gap lacks more than one group.")
        elif best.alone:
            note = f"Parameters for {best.name} alone would let OPLS-AA/PF type {best.alone} more of the {len(seen)} molecules with a gap."
        else:
            note = f"Each of the {len(seen)} molecules with a gap lacks more than one group."
        return groups, note

    # ------------------------------------------------------------------ saving
    def _start_dir(self) -> str:
        root = str(getattr(getattr(self.win, "s", None), "output_dir", "") or "")
        return root if root and Path(root).expanduser().is_dir() else ""

    def _write(self, path: str, text: str) -> bool:
        try:
            table = Path(path).suffix.lower() == ".csv"                  # spreadsheets read σ and Å with the mark, and csv ends its own lines
            Path(path).write_text(text, encoding="utf-8-sig" if table else "utf-8", newline="" if table else None)
        except OSError as exc:
            QMessageBox.warning(self, "Force fields", str(exc))
            return False
        self.win.log(f"Force fields: wrote {path}")
        return True

    def save_report(self, folder: str = "") -> list[Path]:
        """The files of ``ff build -o`` for the current molecule."""
        e = self.current
        if e is None or e.tm is None:
            return []
        if not folder:
            folder = QFileDialog.getExistingDirectory(self, "Folder for the report (its files are named ff_report.md, molecule.json, ...)",
                                                      self._start_dir())
        if not folder:
            return []
        there = Path(folder) / "molecule.json"
        if there.exists() and QMessageBox.question(self, "Force fields", f"{folder} holds a molecule already. Replace its files?") != \
                QMessageBox.StandardButton.Yes:
            return []
        try:
            files = A.write_folder(e.tm, Path(folder))
        except OSError as exc:
            QMessageBox.warning(self, "Force fields", str(exc))
            return []
        self._say(f"Wrote {', '.join(f.name for f in files)} to {folder}")
        self.win.log(f"Force fields: wrote the report of {e.name} to {folder}")
        return files

    def save_template(self, path: str = "") -> bool:
        import json

        e = self.current
        if e is None or e.tm is None:
            return False
        if not path:
            path, _f = QFileDialog.getSaveFileName(self, "Overrides template", str(Path(self._start_dir()) / "overrides_template.json"),
                                                   "Overrides (*.json)")
        if not path or not self._write(path, json.dumps(A.overrides_template(e.tm), indent=1, ensure_ascii=False) + "\n"):
            return False
        self._say(f"Wrote {Path(path).name}. Put the fitted values into it, then choose it under More options > Parameter overrides.")
        return True

    def save_coverage(self, path: str = "") -> bool:
        """The Molecules table as CSV, the table ``ff coverage -o`` writes."""
        if not path:
            path, _f = QFileDialog.getSaveFileName(self, "Save table", str(Path(self._start_dir()) / "force_field_coverage.csv"), "CSV (*.csv)")
        return bool(path) and self._write(path, FC.coverage_csv(self.entries))

    def save_comparison(self, tab, path: str = "") -> bool:
        if tab.comparison is None:
            return False
        if not path:
            path, _f = QFileDialog.getSaveFileName(self, "Save table", str(Path(self._start_dir()) / "force_field_comparison.csv"),
                                                   "CSV (*.csv);;Markdown (*.md)")
        if not path:
            return False
        make = FC.rows_to_markdown if Path(path).suffix.lower() == ".md" else FC.rows_to_csv
        return self._write(path, make(tab.comparison, tab.rows, self.unit()))

    def use_in_simulate(self) -> bool:
        """The current molecule and its force field in the Simulate dock, which comes forward."""
        e, panel = self.current, getattr(self.win, "simulate_panel", None)
        if e is None or panel is None or self._not_for_simulate(e):
            return False
        c = e.choice
        if c.ligpargen_charges != "raw":
            self._say("Simulate has no averaged LigParGen charges. Choose \"As LigParGen gives them\", or write the run with "
                      "quantabench-cli md bulk-liquid --ligpargen-charges symmetric.")
            return False
        if c.charges not in SIM.CHARGE_LABELS:           # a folder made with a scale of its own, such as cm5x1.2
            self._say(f"Simulate has no choice for the charges {c.charges} of this folder. Write the run with "
                      f"quantabench-cli md bulk-liquid --ff-charges {c.charges}.")
            return False
        panel.set_molecule(e.smiles, e.name)
        panel.set_form(replace(panel.read_form(), smiles=e.smiles, name=e.name, ff=c.ff, fccf_torsion=c.fccf_torsion,
                               ether_torsions=c.ether_torsions, overrides_file=c.overrides_file, ff_charges=c.charges))
        self.win.set_workspace("simulate")
        panel.steps.open("forcefield")
        if e.origin and e.tm.overrides:                  # the folder holds the values, not the file they came from
            text = f"{Path(e.origin).name} was made with parameter overrides. Choose that file again under Parameter overrides."
            self.win.statusBar().showMessage(text, 20000)
            self.win.log(f"Force fields: {text}")
        return True


class ParametersPanel(QTabWidget):
    """The Parameters dock: the tables and the fits."""

    def __init__(self, win, panel: ForceFieldPanel, parent=None):
        super().__init__(parent)
        from .forcefield_fits import FitsTab

        self.setObjectName("ff_tabs")
        self.setDocumentMode(True)
        self.win, self.panel = win, panel
        self.molecules = MoleculesTab(panel)
        self.parameters = ParametersTab(panel)
        self.compare = CompareTab(panel)
        self.fits = FitsTab(panel)
        self.published = PublishedTab(panel)
        for w, title, tip in ((self.molecules, "Molecules", "What each molecule got, and what the published tables lack"),
                              (self.parameters, "One molecule", "Every parameter of the current molecule, linked to the 2D and 3D views"),
                              (self.compare, "Compare", "The parameters of several molecules or force fields side by side"),
                              (self.fits, "Fits", "Torsions against quantum chemistry scans, and fits to measured densities and heats of vaporization"),
                              (self.published, "Published values", "The tables the force fields are made of, with their sources")):
            self.setTabToolTip(self.addTab(w, title), tip)
        panel.entriesChanged.connect(self.molecules.fill)
        panel.currentChanged.connect(self.parameters.show_entry)
        self.molecules.selectionChanged.connect(self.compare.touch)
        self.molecules.entryPicked.connect(lambda e: panel.set_current(e, show=True))
        self.molecules.opened.connect(self._open)
        panel.currentChanged.connect(self.molecules.show_current)
        self.currentChanged.connect(self._on_tab)
        win.displayChanged.connect(lambda _d: self.refresh_units())

    def _open(self, entry) -> None:
        self.panel.set_current(entry, show=True)
        self.setCurrentWidget(self.parameters)

    def _on_tab(self, _i: int) -> None:
        """The Fits tab puts a scan's geometry into the views; the other tables are about the current molecule."""
        if self.currentWidget() is not self.fits and self.isVisible():
            self.panel.end_scan()

    def refresh_units(self) -> None:
        self.parameters.fill()
        self.compare.fill()
        self.published.fill()
        self.fits.refresh_units()

    def showEvent(self, event) -> None:  # noqa: N802 - Qt's name
        super().showEvent(event)
        self.panel.on_shown()


# ---------------------------------------------------------------------------------------------------- install
def install(win) -> None:
    from .table_panel import add_view_toggle

    panel = ForceFieldPanel(win)
    dock = QDockWidget("Force field", win)
    dock.setObjectName("forcefield")
    dock.setWidget(panel)
    win.addDockWidget(Qt.DockWidgetArea.RightDockWidgetArea, dock)
    dock.hide()                                   # the Force fields workspace shows both
    tables = ParametersPanel(win, panel)
    panel.tables = tables
    pdock = QDockWidget("Parameters", win)
    pdock.setObjectName("parameters")
    pdock.setWidget(tables)
    win.addDockWidget(Qt.DockWidgetArea.BottomDockWidgetArea, pdock)
    pdock.hide()
    add_view_toggle(win, dock, "Force field", "The force field to use, and what the current molecule got from it")
    add_view_toggle(win, pdock, "Parameters", "Force field parameters as tables: per molecule, compared, fits, published values")
    for d in (dock, pdock):
        d.visibilityChanged.connect(lambda on: None if on else QTimer.singleShot(0, panel, panel.left))    # once its contents are hidden too
    win.forcefield_dock, win.forcefield_panel = dock, panel
    win.parameters_dock, win.parameters_panel = pdock, tables
