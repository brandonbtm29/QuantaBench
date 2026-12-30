"""The Fits tab of the Parameters dock (FF-PIPE): a force field's torsions against quantum chemistry, and fits to liquids.

- **Torsion scans.** The list on the left holds the perfluoroether scans that come with QuantaBench and scan files opened here
  (``md.torsion_profile.read_scans``). The plot shows the scan's points and, for each parameter set, the relaxed energy of the same
  molecule alone in vacuum when its torsion turns. The table beside it says how far each set is off and lists the torsion values.
  **Add chosen force field** adds a curve for the force field and options of the Force field dock, an overrides file with
  fitted torsions included. Clicking a point shows that geometry in the 3D view.
- **Fits to liquids.** Folders of ``md ff-step`` and ``md ff-surrogate`` (``md.ff_fits``): what was fitted, from what value to what
  value with what uncertainty, and the measured densities and heats of vaporization before and after. Several fits selected
  together stand side by side.

The curves are computed on a worker thread and kept until the window closes.
"""

from __future__ import annotations

import html
import threading
from dataclasses import replace
from pathlib import Path

import numpy as np
from PySide6.QtCore import QEvent, Qt
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (
    QAbstractItemView,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QMenu,
    QSplitter,
    QStackedWidget,
    QToolButton,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..md import ff_fits as FIT
from ..md import torsion_profile as TP
from ..units import KCAL, KJ, factor
from . import workers
from .collapsible import InfoLabel, with_info
from .forcefield_tables import Col, Grid, Line, _bar, _button, _gray, is_dark

#: curve colours in order, for a light and a dark background; the scan's own points take the text's colour
CURVES = (("#2a78d6", "#3987e5"), ("#eb6834", "#d95926"), ("#1baf7a", "#199e70"), ("#b36bd4", "#b679d8"), ("#c99a00", "#c98500"), ("#e87ba4", "#d55181"))
_LIGHT = {"bg": "#fcfcfb", "fg": "#0b0b0b", "muted": "#52514e"}
_DARK = {"bg": "#1a1a19", "fg": "#f0efec", "muted": "#c3c2b7"}
DATA = Qt.ItemDataRole.UserRole
STEP = 10.0                                      # degrees between the points of a curve
PLOT_INFO = ("<b>Points:</b> the relaxed scan from quantum chemistry. Click one to see its geometry.<br><br><b>Lines:</b> the molecule alone in "
             "vacuum with the force field, everything but the torsion relaxed. Each starts at its own lowest energy.")


def _pm(value, error, unit: str) -> str:
    return FIT.number_text(value, unit) + (f" ± {FIT.error_text(error, unit)}" if value is not None and error is not None else "")


class FitsTab(QWidget):
    def __init__(self, panel, parent=None):
        super().__init__(parent)
        import pyqtgraph as pg

        self._pg = pg
        self.panel, self.win = panel, panel.win
        self.files: list = []                                # ScanFile
        self.liquid_fits: list = []                          # Fit
        self.scan = None
        self.extra: list = []                                # parameter sets added here, for every scan
        self.profiles: dict[tuple, object] = {}              # ``_key``: (file, scan name, set) -> Profile, or the text of an error
        self._opened: dict[str, int] = {}                    # file -> how often it was read: it may have been edited in between
        self._running: tuple | None = None
        self._stop = threading.Event()

        self.list = QTreeWidget()
        self.list.setObjectName("ff_fit_list")
        self.list.setHeaderHidden(True)
        self.list.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.list.itemSelectionChanged.connect(self._on_list)
        self.open_btn = QToolButton()
        self.open_btn.setObjectName("ff_fit_open")
        self.open_btn.setText("Open")
        self.open_btn.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
        menu = QMenu(self.open_btn)
        menu.setToolTipsVisible(True)
        a = menu.addAction("Torsion scan...", lambda: self.open_scan())
        a.setToolTip("A JSON file of relaxed scans, laid out like the one that comes with QuantaBench")
        a = menu.addAction("Fit to liquids...", lambda: self.open_fit())
        a.setToolTip("A folder written by md ff-step or md ff-surrogate")
        self.open_btn.setMenu(menu)
        self.drop_btn = _button("Remove", "ff_fit_remove", "Take the selected files out of this list", self.drop)
        left = QWidget()
        ll = QVBoxLayout(left)
        ll.setContentsMargins(0, 0, 0, 0)
        ll.setSpacing(2)
        ll.addLayout(_bar(self.open_btn, self.drop_btn, "", stretch=2))
        ll.addWidget(self.list, 1)

        self.pages = QStackedWidget()
        self.pages.addWidget(self._build_scan_page())
        self.pages.addWidget(self._build_fit_page())
        split = QSplitter(Qt.Orientation.Horizontal)
        split.addWidget(left)
        split.addWidget(self.pages)
        split.setStretchFactor(0, 0)
        split.setStretchFactor(1, 1)
        split.setSizes([230, 900])
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(split, 1)
        self._apply_theme()
        self._loaded = False
        panel.choiceChanged.connect(self._sync_add)
        self._sync_add()

    # ------------------------------------------------------------------ building
    def _build_scan_page(self) -> QWidget:
        pg = self._pg
        page = QWidget()
        self.head = _gray("ff_scan_title")
        head = with_info(self.head, InfoLabel(PLOT_INFO))
        self.add_btn = _button("Add chosen force field", "ff_scan_add", "", self.add_chosen)
        self.reset_btn = _button("Reset curves", "ff_scan_reset", "Back to the curves a scan starts with", self.reset_curves)
        self.image_btn = _button("Save figure...", "ff_scan_figure", "The plot as a picture for a report (needs matplotlib)", self.save_figure)
        self.plot = pg.PlotWidget()
        self.plot.setObjectName("ff_scan_plot")
        self.plot.setMinimumSize(220, 120)
        pi = self.plot.getPlotItem()
        pi.showGrid(x=True, y=True, alpha=0.15)
        pi.setMenuEnabled(False)
        pi.setXRange(-180, 180, padding=0.02)
        pi.getAxis("bottom").setTicks([[(x, str(x)) for x in range(-180, 181, 60)]])
        self.points = pg.ScatterPlotItem(size=9, pxMode=True, hoverable=True, tip=self._tip, hoverSize=12)
        self.points.setZValue(10)
        self.points.sigClicked.connect(self._on_point)
        pi.addItem(self.points)
        self.curves: list = []
        self.sets = Grid([Col("Curve", 200), Col("RMS", 60, "Root mean square difference from the scan at its angles, after the curve is shifted up or "
                                                      "down to fit the points best. Low energies count most in the shift "
                                                      "(weight exp(-E/3), E in kcal/mol).", True),
                          Col("Largest", 62, "The largest difference at an angle of the scan, after the same shift", True),
                          Col("Highest", 62, "The highest energy at the scan's angles", True)], "ff_scan_sets")
        self.terms = Grid([Col("Torsion about this bond", 150), Col("Value", 230), Col("Curve", 130), Col("Source", 300)], "ff_scan_terms")
        side = QSplitter(Qt.Orientation.Vertical)
        side.addWidget(self.sets)
        side.addWidget(self.terms)
        self.status = QLabel()
        self.status.setObjectName("ff_scan_status")
        self.status.setWordWrap(True)
        self.status.setStyleSheet("color: gray;")
        split = QSplitter(Qt.Orientation.Horizontal)
        split.addWidget(self.plot)
        split.addWidget(side)
        split.setStretchFactor(0, 3)
        split.setStretchFactor(1, 2)
        split.setSizes([560, 420])
        lay = QVBoxLayout(page)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(2)
        lay.addLayout(_bar(head, self.add_btn, self.reset_btn, self.image_btn, stretch=0))
        lay.addWidget(split, 1)
        lay.addWidget(self.status)
        return page

    def _build_fit_page(self) -> QWidget:
        page = QWidget()
        self.fit_head = QLabel()
        self.fit_head.setObjectName("ff_fit_title")
        self.fit_head.setWordWrap(True)
        self.fit_head.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.use_btn = _button("Use its overrides", "ff_fit_use", "Put the fit's overrides file into the Force field dock", self.use_overrides)
        self.fit_table_btn = _button("Save table...", "ff_fit_save", "The fitted values as a CSV file, one column per fit", self.save_fit_table)
        self.params = Grid([Col("Parameter", 200)], "ff_fit_parameters")
        self.results = Grid([Col("Liquid", 170)], "ff_fit_results")
        split = QSplitter(Qt.Orientation.Horizontal)
        split.addWidget(self.params)
        split.addWidget(self.results)
        row = QHBoxLayout()
        row.setContentsMargins(4, 2, 4, 0)
        row.addWidget(self.fit_head, 1)
        row.addWidget(self.use_btn)
        row.addWidget(self.fit_table_btn)
        lay = QVBoxLayout(page)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(2)
        lay.addLayout(row)
        lay.addWidget(split, 1)
        return page

    # ------------------------------------------------------------------ the list
    def showEvent(self, event) -> None:  # noqa: N802 - Qt's name
        super().showEvent(event)
        self.load()
        if self.scan is not None:
            self.compute()                                   # an overrides file may have been edited meanwhile

    def load(self) -> None:
        """The scans that come with QuantaBench, the first time the tab is looked at."""
        if self._loaded:
            return
        self._loaded = True
        try:
            self.files.append(TP.shipped())
        except (OSError, ValueError) as exc:
            self._status(str(exc))
        self._fill_list()
        if self.files and not self.list.selectedItems():
            self.list.topLevelItem(0).child(0).setSelected(True)

    def _fill_list(self, select=None) -> None:
        self.list.blockSignals(True)
        self.list.clear()
        for f in self.files:
            top = QTreeWidgetItem([f.title])
            top.setToolTip(0, "\n".join(x for x in (f.level, f.note, f.path) if x))
            top.setData(0, DATA, ("file", f, None))
            top.setFlags(top.flags() & ~Qt.ItemFlag.ItemIsSelectable if not f.path else top.flags())
            self.list.addTopLevelItem(top)
            for name, s in f.scans.items():
                it = QTreeWidgetItem([f"{name}: {' in '.join(x for x in (s.what, s.formula) if x) or s.smiles}"])
                it.setToolTip(0, "\n".join(x for x in (s.smiles, s.formula, s.use) if x))
                it.setData(0, DATA, ("scan", f, s))
                top.addChild(it)
                it.setSelected(s is select)
            top.setExpanded(True)
        if self.liquid_fits:
            top = QTreeWidgetItem(["Fits to liquids"])
            top.setFlags(top.flags() & ~Qt.ItemFlag.ItemIsSelectable)
            self.list.addTopLevelItem(top)
            for f in self.liquid_fits:
                it = QTreeWidgetItem([f.title])
                it.setToolTip(0, f.path)
                it.setData(0, DATA, ("fit", f, None))
                top.addChild(it)
                it.setSelected(f is select)
            top.setExpanded(True)
        self.list.blockSignals(False)
        self._on_list()

    def _on_list(self) -> None:
        picked = [it.data(0, DATA) for it in self.list.selectedItems()]
        picked = [p for p in picked if p]
        self.drop_btn.setEnabled(any(p[0] == "fit" or p[1].path for p in picked))
        fits = [p[1] for p in picked if p[0] == "fit"]
        scans = [p for p in picked if p[0] == "scan"]
        if fits:
            self.pages.setCurrentIndex(1)
            self._show_fits(fits)
        elif scans:
            self.pages.setCurrentIndex(0)
            self.show_scan(scans[-1][1], scans[-1][2])

    def open_scan(self, path: str = "") -> bool:
        if not path:
            path, _f = QFileDialog.getOpenFileName(self, "Torsion scan", self.panel._start_dir(), "Scans (*.json);;All files (*)")
        if not path:
            return False
        try:
            got = TP.read_scans(path)
        except (OSError, ValueError) as exc:
            return self._not_read(exc)
        if not self._loaded:
            self.load()                                      # the scans that come with QuantaBench stay first
        self.files = [f for f in self.files if f.path != got.path] + [got]
        self._opened[got.path] = self._opened.get(got.path, 0) + 1
        self._fill_list(next(iter(got.scans.values()), None))
        return True

    def open_fit(self, path: str = "") -> bool:
        if not path:
            path = QFileDialog.getExistingDirectory(self, "Folder of md ff-step or md ff-surrogate", self.panel._start_dir())
        if not path:
            return False
        try:
            got = FIT.read_fit(path)
        except (OSError, ValueError) as exc:
            return self._not_read(exc)
        self.liquid_fits = [f for f in self.liquid_fits if f.path != got.path] + [got]
        self._fill_list(got)
        return True

    def _not_read(self, exc) -> bool:
        """Say why a file was not read, on the page that is there: what it shows is still what the list has selected."""
        if self.pages.currentIndex():
            self._show_fits(self._fits)
            self.fit_head.setText(f"{self.fit_head.text()}<br>{html.escape(str(exc))}")
        else:
            self._status(str(exc))
        return False

    def drop(self) -> None:
        gone = [p[1] for it in self.list.selectedItems() if (p := it.data(0, DATA)) and (p[0] == "fit" or p[1].path)]
        self.files = [f for f in self.files if not any(f is g for g in gone)]
        self.liquid_fits = [f for f in self.liquid_fits if not any(f is g for g in gone)]
        self._fill_list(next(iter(self.files[0].scans.values()), None) if self.files else None)

    # ------------------------------------------------------------------ torsion scans
    def _sync_add(self) -> None:
        label = self.panel.choice().label()
        self.add_btn.setToolTip(f"A curve for the force field and options of the Force field dock, now: {label}")

    def parameter_sets(self) -> list:
        return ([] if self.scan is None else list(TP.default_sets(self.scan))) + self.extra

    def add_chosen(self) -> bool:
        """A curve for the Force field dock's choice, on this scan and the others."""
        c = self.panel.choice()
        if not self.panel._check_overrides():
            self._status("The overrides file cannot be read. Its field in the Force field dock says why.")
            return False
        new = TP.ParameterSet(label=c.label(), ff=c.ff, ether_torsions=c.ether_torsions, overrides_file=c.overrides_file, charges=c.charges,
                              fccf_torsion=c.fccf_torsion, ligpargen_charges=c.ligpargen_charges)
        stamp = self._stamp(new)
        if same := next((s for s in self.parameter_sets() if self._stamp(s) == stamp), None):
            if self._key(same) not in self.profiles and self._key(same) != self._running:
                self.compute()                               # its overrides file was edited since: the curve of the file as it is now
                return True
            self._status(f"That curve is here already: {same.label}. Choose something else in the Force field dock first.")
            return False
        if any(s.label == new.label for s in self.parameter_sets()):            # another overrides file of the same name
            new = replace(new, label=f"{new.label} ({Path(new.overrides_file).parent.name})")
            name, k = new.label, 2
            while any(s.label == new.label for s in self.parameter_sets()):
                new, k = replace(new, label=f"{name} {k}"), k + 1
        self.extra.append(new)
        self.compute()
        return True

    def reset_curves(self) -> None:
        self.extra = []
        self.compute()

    @staticmethod
    def _stamp(s) -> tuple:
        """What makes two parameter sets the same: an overrides file that was edited is another one."""
        from .forcefield_panel import overrides_stamp

        return s.ff, s.ether_torsions, s.charges, s.fccf_torsion, s.ligpargen_charges, s.overrides_file, overrides_stamp(s.overrides_file)

    def _key(self, s) -> tuple:
        return self._file.path, self._opened.get(self._file.path, 0), self.scan.name, *self._stamp(s)

    def show_scan(self, file, scan) -> None:
        if scan is self.scan:
            return
        self._file, self.scan = file, scan
        self.head.setText(f"{scan.name}: {scan.smiles}  ({file.level})" if file.level else f"{scan.name}: {scan.smiles}")
        self.head.setToolTip("\n".join(x for x in (scan.what, scan.use, file.note) if x))
        self.compute()

    def compute(self) -> None:
        """Compute the curves this scan still lacks, one after another."""
        self.redraw()
        if self._running is not None or self.scan is None:
            return
        todo = next((s for s in self.parameter_sets() if self._key(s) not in self.profiles), None)
        if todo is None:
            self._status(self._summary())
            return
        self._running = self._key(todo)
        self._status(f"Computing the energy with {todo.label}...")
        w = workers.FunctionWorker(TP.profile, self.scan, todo, step=STEP, stop=lambda: self._stop.is_set() or bool(getattr(self.win, "_closing", False)))
        workers.start(w, self.win, self._on_profile, self._on_failed)

    def _on_profile(self, profile) -> None:
        self.profiles[self._running] = profile
        self._running = None
        self.compute()

    def _on_failed(self, msg: str) -> None:
        self.profiles[self._running] = msg.split(": ", 1)[-1]
        self._running = None
        if not getattr(self.win, "_closing", False):
            self.compute()

    def _status(self, text: str) -> None:
        self.status.setText(text)
        self.status.setVisible(bool(text))

    def unit(self) -> str:
        """The energy unit of the settings where it is kJ/mol or kcal/mol: the differences of a torsion vanish in eV and hartree."""
        u = self.panel.unit()
        return u if u in (KJ, KCAL) else KJ

    def _summary(self) -> str:
        """What there is to say about the curves: the ones that failed, the ones that lie on another, and ``TP.remarks``."""
        wrong = [f"{s.label}: {p}" for s in self.parameter_sets() if isinstance(p := self.profiles.get(self._key(s)), str)]
        notes = [f"{s.label}: {' '.join(said)}" for s, p in self.shown() if (said := TP.remarks(self.scan, p, self.unit()))]
        shown = self.shown()
        same = [f"{s.label} gives the same curve as {shown[k][0].label}." for i, (s, p) in enumerate(shown) if (k := self._same_as(shown, i)) is not None]
        return "\n".join([*wrong, *same, *notes])

    @staticmethod
    def _same_as(shown, i: int) -> int | None:
        """The first curve before curve ``i`` that it lies on."""
        e = np.array(shown[i][1].energy, dtype=float)
        return next((k for k in range(i) if len(shown[k][1].energy) == len(e) and np.allclose(np.array(shown[k][1].energy, dtype=float), e, atol=0.01)), None)

    def shown(self) -> list:
        """(parameter set, its Profile) of the curves drawn."""
        return [(s, p) for s in self.parameter_sets() if (p := self.profiles.get(self._key(s))) is not None and not isinstance(p, str)]

    def redraw(self) -> None:
        pi = self.plot.getPlotItem()
        for c in self.curves:
            pi.removeItem(c)
        self.curves = []
        if self.scan is None:
            return
        pg, unit = self._pg, self.unit()
        f = factor(KCAL, unit)
        look = _DARK if is_dark(self) else _LIGHT
        self.points.setData(x=np.array(self.scan.phi, dtype=float), y=f * np.array(self.scan.energy, dtype=float), data=np.arange(len(self.scan.phi)),
                            brush=pg.mkBrush(look["fg"]), pen=pg.mkPen(look["bg"], width=1))
        pi.setLabel("bottom", "Torsion (°)")
        pi.setLabel("left", f"Energy ({unit})")
        sets, terms = [], []
        shown = self.shown()
        under = {k for i in range(len(shown)) if (k := self._same_as(shown, i)) is not None}
        for i, (s, p) in enumerate(shown):
            color = QColor(CURVES[i % len(CURVES)][is_dark(self)])
            if p.phi:
                line = pg.PlotDataItem(np.array(p.phi, dtype=float), f * np.array(p.energy, dtype=float), 
                                       pen=pg.mkPen(color, width=6 if i in under else 2))       # wide enough to show below the same curve
                pi.addItem(line)
                self.curves.append(line)
            marks = pg.ScatterPlotItem(x=np.array(self.scan.phi, dtype=float), y=f * np.array(p.at_reference, dtype=float), size=6, pxMode=True,
                                       brush=pg.mkBrush(color), pen=None)
            pi.addItem(marks)
            self.curves.append(marks)
            sets.append(Line([f"■ {s.label}", f"{f * p.rms:.2f}", f"{f * p.worst:.2f}", f"{f * p.highest:.1f}"],
                             {0: i, 1: p.rms, 2: p.worst, 3: p.highest}, {0: p.label}, {0: color}, data=p))
            for label, coeffs, source in p.terms:
                terms.append(Line([label, torsion_text(coeffs, p.tm, label, unit), s.label, source], colors={0: color, 2: color}))
        sets.append(Line(["● Quantum chemistry", "", "", f"{f * max(self.scan.energy):.1f}"], {0: 99, 1: 1e9, 2: 1e9, 3: max(self.scan.energy)},
                         {0: self._file.level}))
        self.sets.set_lines(sets, [Col(f"Curve, in {unit}", 200), *self.sets.grid.columns[1:]])
        self.terms.set_lines(terms)
        self.reset_btn.setEnabled(bool(self.extra))
        self.image_btn.setEnabled(bool(self.shown()))

    def _tip(self, x, y, data) -> str:
        return f"{x:.0f}°: {y:.2f} {self.unit()}"

    def _on_point(self, _item, points, _ev=None) -> None:
        if points is not None and len(points):
            self.show_geometry(int(points[0].data()))

    def show_geometry(self, i: int) -> bool:
        """The scan's geometry ``i`` in the 2D and 3D views, its torsion marked."""
        from rdkit import Chem
        from rdkit.Geometry import Point3D

        s = self.scan
        mol = Chem.AddHs(Chem.MolFromSmiles(s.smiles))
        mol.RemoveAllConformers()
        conf = Chem.Conformer(mol.GetNumAtoms())
        for k, p in enumerate(np.asarray(s.xyz[i], dtype=float)):
            conf.SetAtomPosition(k, Point3D(*p.tolist()))
        mol.AddConformer(conf, assignId=True)
        if not self.win.show_structure(mol, name=f"scan {s.name} at {s.phi[i]:.0f}°"):
            return False
        self.win.selection.select(s.torsion)
        return True

    def save_figure(self, path: str = "") -> bool:
        if any(self._key(s) not in self.profiles for s in self.parameter_sets()):
            self.compute()
            self._status("A curve is still being computed. Save the figure when it is there.")
            return False
        if not path:
            path, _f = QFileDialog.getSaveFileName(self, "Save figure", str(Path(self.panel._start_dir()) / f"torsion_{self.scan.name}.png"),
                                                   "Pictures (*.png *.svg *.pdf)")
        if not path:
            return False
        try:
            TP.figure(self.scan, [p for _s, p in self.shown()], path, self.unit())
        except (OSError, RuntimeError, ValueError) as exc:
            self._status(str(exc))
            return False
        self._status(f"Wrote {path}")
        return True

    # ------------------------------------------------------------------ fits to liquids
    def _show_fits(self, fits) -> None:
        self._fits = fits
        self.use_btn.setVisible(len(fits) == 1 and bool(fits[0].overrides))
        if len(fits) > 1:
            self.fit_head.setText(f"<b>{len(fits)} fits side by side</b><br>What each one found, and what it expects of the liquids.")
            self._fill_side_by_side(self.params, FIT.side_by_side(fits), 170)
            self._fill_side_by_side(self.results, FIT.results_side_by_side(fits), 220)
            return
        f = fits[0]
        self.fit_head.setText(f"<b>{html.escape(f.title)}</b><br>{html.escape(f.verdict)}")
        self.params.set_lines([Line([p.name, p.unit, FIT.number_text(p.start, p.unit), _pm(p.value, p.error, p.unit), FIT.error_text(p.prior, p.unit),
                                     "" if p.by_data is None else f"{100 * p.by_data:.0f} %", p.note], tips={0: p.note} if p.note else {})
                               for p in f.parameters],
                              [Col("Parameter", 170), Col("Unit", 62), Col("Before", 74, "", True), Col("Fitted", 116, "With its uncertainty, where the fit gives one", True),
                               Col("Allowed", 64, "The spread the fit was given for the parameter", True),
                               Col("From the data", 86, "How much of the value the measurements decided; the rest is the starting value", True),
                               Col("Note", 200)])
        step = f.kind == "step"                                       # whose uncertainty it is: the run's own, or the expectation's
        self.results.set_lines([Line([r.liquid, r.quantity, r.unit, FIT.number_text(r.measured, r.unit), _pm(r.before, r.error if step else None, r.unit),
                                      _pm(r.after, None if step else r.error, r.unit), r.note]) for r in f.results],
                               [Col("Run" if step else "Liquid", 130), Col("Quantity", 130), Col("Unit", 56), Col("Measured", 70, "", True),
                                Col("Before", 100, "", True), Col("Expected after", 110, "A new run with these values has the last word", True), Col("Note", 200)])

    @staticmethod
    def _fill_side_by_side(grid, t, width: int) -> None:
        lines = []
        for (name, unit, start, values), starts, errors in zip(t.rows, t.starts, t.errors):
            uneven = start is None and any(v is not None for v in starts)
            lines.append(Line([name, unit, "differs" if uneven else FIT.number_text(start, unit), *(_pm(v, e, unit) for v, e in zip(values, errors))],
                              tips={2: ", ".join(f"{FIT.number_text(v, unit)} in {h}" for v, h in zip(starts, t.headings) if v is not None)} if uneven else {}))
        grid.set_lines(lines, [Col(t.names[0], width), Col("Unit", 62), Col(t.names[1], 74, "", True)] + [Col(h, 130, "", True) for h in t.headings])

    def use_overrides(self, path: str = "") -> None:
        """One of the fit's overrides files into the Force field dock. A fit of several liquids writes one for each: a menu asks which."""
        files = self._fits[0].overrides
        if not path and len(files) > 1:
            menu = QMenu(self)
            for f in files:
                menu.addAction(Path(f).name, lambda f=f: self.use_overrides(f))
            menu.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
            menu.popup(self.use_btn.mapToGlobal(self.use_btn.rect().bottomLeft()))
            return
        self.panel.set_choice(replace(self.panel.choice(), overrides_file=path or files[0]))
        self.panel.sec_more.set_open(True)

    def save_fit_table(self, path: str = "") -> bool:
        if not path:
            path, _f = QFileDialog.getSaveFileName(self, "Save table", str(Path(self.panel._start_dir()) / "force_field_fits.csv"), "CSV (*.csv)")
        return bool(path) and self.panel._write(path, FIT.table_csv(FIT.side_by_side(self._fits)))

    # ------------------------------------------------------------------ units and theme
    def refresh_units(self) -> None:
        if self.scan is not None:
            self.compute()

    def _apply_theme(self) -> None:
        pg = self._pg
        c = _DARK if is_dark(self) else _LIGHT
        self.plot.setBackground(c["bg"])
        for name in ("bottom", "left"):
            ax = self.plot.getPlotItem().getAxis(name)
            ax.setPen(pg.mkPen(c["muted"]))
            ax.setTextPen(pg.mkPen(c["fg"]))

    def changeEvent(self, event) -> None:  # noqa: N802 - Qt's name
        if event.type() in (QEvent.Type.PaletteChange, QEvent.Type.ApplicationPaletteChange) and hasattr(self, "plot"):
            self._apply_theme()
            self.compute()                                   # a curve whose overrides file was edited comes back
        super().changeEvent(event)


def torsion_text(coeffs, tm, label: str, unit: str) -> str:
    """The values of a torsion as the other tables write them."""
    from ..md import ff_compare as FC

    style = tm.dihedral_types[label].style if label in tm.dihedral_types else "opls"
    return FC.value_text(FC.Cell(values=tuple(coeffs), text_kind=style, status="", source="", count=1, label=label, atoms=()), unit)
