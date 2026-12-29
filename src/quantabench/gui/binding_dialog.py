"""Tools > Binding energy... (``chem.binding``, BIND-1): how strongly the selected molecule holds on to a sorbent's functional group, or to
another molecule, in water or another solvent. Each pair is a row; the row's best pose is drawn beside its numbers. The
calculations are on a worker thread."""

from __future__ import annotations

import threading

from PySide6.QtCore import QObject, Qt, QTimer, Signal
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QCheckBox,
    QComboBox,
    QDialog,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QProgressBar,
    QPushButton,
    QSpinBox,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..chem import binding as X
from ..chem import partition as P
from .collapsible import more_options, tab_chain
from .forms import grow
from .pose_view import PoseView

WHAT = ("The free energy of holding the molecule against each group as a 1:1 pair, at 25 °C and 1 mol/L; below 0 it binds. Compare the rows "
        "with each other and take their order as a first guess: a difference below 2 kcal/mol is none, and the absolute numbers are several "
        "kcal/mol uncertain. Draw the molecule as it is at the pH, PFOA as its anion.")
HOST_NOTE = ("Cyclodextrins are not validated: five PFAS came out in the wrong order. The fault is repaired, but the full test has not been run "
             "again. Take the numbers as a trial. See docs/BINDING.md.")
LEVELS = (("g-xTB", "gxtb"), ("GFN2-xTB (rough)", "gfn2"), ("wB97M-V/def2-TZVPPD (Psi4)", "wb97m-v/def2-tzvppd"),
          ("M06-2X/def2-TZVP (Psi4)", "m06-2x/def2-tzvp"))
HEADERS = ("With", "ΔG", "log K", "ΔE", "Thermal", "Solvation", "Closest contacts")
CHECKED = ("quaternary-ammonium", "primary-ammonium", "tertiary-amine", "amide", "hydroxyl", "alkyl", "fluoroalkyl")


class _Relay(QObject):
    """Results on their way from the worker thread."""

    pair = Signal(object)
    revised = Signal(object)
    failed = Signal(str)


class BindingDialog(QDialog):
    """Modeless. ``compute()`` runs the ticked groups; ``add_result(binding)`` shows a pair."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("bindingDialog")
        self.setWindowTitle("Binding energy")
        self.resize(1040, 680)
        self.results: list[X.Binding] = []
        self._stop: threading.Event | None = None
        self._ticks = (0, 1, "")
        self._relay = _Relay(self)
        self._relay.pair.connect(self.add_result)
        self._relay.revised.connect(self.update_result)
        self._relay.failed.connect(self._pair_failed)
        self._lost: list[str] = []
        self._before: list[X.Binding] = []                                    # earlier runs of this window: related molecules for the check at the end

        self.smiles = QLineEdit()
        self.smiles.setObjectName("binding_smiles")
        self.smiles.setPlaceholderText("SMILES of the molecule in the form it has at the pH")
        self.groups = QListWidget()
        self.groups.setObjectName("binding_groups")
        self.groups.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        for g in (*X.GROUPS.values(), *X.HOSTS.values()):
            item = QListWidgetItem(g.label)
            item.setData(Qt.ItemDataRole.UserRole, g.key)
            item.setToolTip(g.smiles or "The guest is threaded through its hollow in half of the start poses. 126 to 168 atoms: about an hour a pair")
            item.setFlags(item.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            item.setCheckState(Qt.CheckState.Checked if g.key in CHECKED else Qt.CheckState.Unchecked)
            self.groups.addItem(item)
        self.host_note = QLabel(HOST_NOTE)
        self.host_note.setObjectName("binding_host_note")
        self.host_note.setWordWrap(True)
        self.host_note.hide()
        self.groups.itemChanged.connect(self._check_hosts)
        self.own = QLineEdit()
        self.own.setObjectName("binding_own")
        self.own.setPlaceholderText("or your own: SMILES, or NAME=SMILES; several with ;")
        self.solvent = QComboBox()
        self.solvent.setObjectName("binding_solvent")
        self.solvent.setToolTip("The liquid around the pair, as a continuum. Gas phase: the bare pair")
        for key in X.solvent_names():
            self.solvent.addItem(P.SOLVENTS[key][0], key)
        self.solvent.addItem("gas phase", "gas")
        self.level = QComboBox()
        self.level.setObjectName("binding_level")
        self.level.setToolTip("The method for the energies. The line under the table says what it is good for")
        for label, key in LEVELS:
            self.level.addItem(label, key)
        self.level.setCurrentIndex(max(0, self.level.findData(X.choose_level(""))))
        self.level.currentIndexChanged.connect(self._check)
        self.counterpoise = QCheckBox("Counterpoise correction")
        self.counterpoise.setToolTip("For a density functional: takes out what each molecule gains from the other's basis functions "
                                     "(four more calculations per pose)")
        self.poses = QSpinBox()
        self.poses.setRange(4, 1000)
        self.poses.setValue(X.POSES)
        self.poses.setToolTip("How many ways the two are brought together at the start. More for large or flexible molecules")
        form = grow(QFormLayout())
        form.addRow("Molecule", self.smiles)
        form.addRow("Binds to", self.groups)
        form.addRow("", self.host_note)
        form.addRow("", self.own)
        form.addRow("In", self.solvent)
        form.addRow("Energies from", self.level)
        form.addRow("", self.counterpoise)
        form.addRow("Start poses", self.poses)
        self.more, more = more_options("binding_more", "poses refined")
        self.refine = QSpinBox()
        self.refine.setObjectName("binding_refine")
        self.refine.setRange(1, 50)
        self.refine.setValue(X.REFINE)
        self.refine.setToolTip("How many of the best start poses get frequencies and the energies of the chosen level. More costs that many "
                               "times longer and finds a better pose now and then. The same as --refine on the command line")
        more.addRow("Poses refined", self.refine)
        self.pose_check = QCheckBox("Check the search with related molecules")
        self.pose_check.setObjectName("binding_pose_check")
        self.pose_check.setChecked(True)
        self.pose_check.setToolTip("At the end each pair is tried in the best poses of a related molecule with the same partner, from this run or from an "
                                   "earlier one in this window. A better pose found there means that the pair's own search failed: the row gets a "
                                   "⚠, and its numbers stay. The same as leaving out --no-pose-check on the command line")
        more.addRow("", self.pose_check)
        self.go = QPushButton("Compute")
        self.go.setObjectName("binding_go")
        self.go.setDefault(True)
        self.go.clicked.connect(self._go)
        self.bar = QProgressBar()
        self.bar.setTextVisible(False)
        self.bar.hide()
        left = QWidget()
        side = QVBoxLayout(left)
        side.setContentsMargins(0, 0, 0, 0)
        side.addLayout(form, 1)
        side.addWidget(self.more)
        side.addWidget(self.bar)
        side.addWidget(self.go)
        tab_chain(self.poses, self.more.toggle, self.refine, self.pose_check, self.go)

        self.table = QTableWidget(0, len(HEADERS))
        self.table.setObjectName("binding_table")
        self.table.setHorizontalHeaderLabels(list(HEADERS))
        self.table.verticalHeader().hide()
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setStretchLastSection(True)
        for c, tip in ((1, "Free energy of binding, kcal/mol for 1 mol/L"), (2, "log10 of the association constant, L/mol"),
                       (3, "Electronic energy of binding in the gas phase, kcal/mol"),
                       (4, "What the pair loses in motion: translation, rotation, vibrations, kcal/mol"),
                       (5, "What the solvent takes back when the two come together, kcal/mol")):
            self.table.horizontalHeaderItem(c).setToolTip(tip)
        self.table.itemSelectionChanged.connect(self._show_row)
        self.view = PoseView()
        self.view.setObjectName("binding_view")
        right = QSplitter(Qt.Orientation.Vertical)
        right.addWidget(self.table)
        right.addWidget(self.view)
        right.setSizes([280, 320])
        both = QSplitter(Qt.Orientation.Horizontal)
        both.addWidget(left)
        both.addWidget(right)
        both.setSizes([390, 640])
        self.status = QLabel(WHAT)
        self.status.setObjectName("binding_status")
        self.status.setWordWrap(True)
        self.copy_btn = QPushButton("Copy table")
        self.copy_btn.clicked.connect(lambda: QApplication.clipboard().setText(self.table_text()))
        self.csv_btn = QPushButton("Save table...")
        self.csv_btn.clicked.connect(self._save_table)
        self.xyz_btn = QPushButton("Save pose...")
        self.xyz_btn.setToolTip("The drawn pose as an XYZ file")
        self.xyz_btn.clicked.connect(self._save_pose)
        close = QPushButton("Close")
        close.clicked.connect(self.close)
        bottom = QHBoxLayout()
        for b in (self.copy_btn, self.csv_btn, self.xyz_btn):
            b.setEnabled(False)
            bottom.addWidget(b)
        bottom.addStretch(1)
        bottom.addWidget(close)
        for b in (self.copy_btn, self.csv_btn, self.xyz_btn, close):
            b.setAutoDefault(False)
        lay = QVBoxLayout(self)
        lay.addWidget(both, 1)
        lay.addWidget(self.status)
        lay.addLayout(bottom)

        self._timer = QTimer(self)
        self._timer.setInterval(300)
        self._timer.timeout.connect(self._tick)
        self._check()

    def _check(self, *_args) -> None:
        """Whether the chosen level can run here."""
        key = self.level.currentData()
        self.counterpoise.setEnabled("/" in key)
        ok, why = X.available(key)
        self.go.setEnabled(ok or self._stop is not None)
        if not ok:
            self.status.setText(f"Not available on this computer: {why}")
        elif not self.results:
            self.status.setText(WHAT)

    def _check_hosts(self, *_args) -> None:
        """The note about cyclodextrins shows while one of them is ticked."""
        ticked = {self.groups.item(i).data(Qt.ItemDataRole.UserRole) for i in range(self.groups.count())
                  if self.groups.item(i).checkState() == Qt.CheckState.Checked}
        self.host_note.setVisible(bool(ticked & set(X.HOSTS)))

    def hosts(self) -> list[str]:
        ticked = [self.groups.item(i) for i in range(self.groups.count())]
        out = [i.data(Qt.ItemDataRole.UserRole) for i in ticked if i.checkState() == Qt.CheckState.Checked]
        return out + [x.strip() for x in self.own.text().split(";") if x.strip()]

    # ------------------------------------------------------------------ running
    def _go(self) -> None:
        if self._stop is not None:
            self._stop.set()
            return
        self.compute()

    def compute(self) -> None:
        smiles, hosts = self.smiles.text().strip(), self.hosts()
        if self._stop is not None:
            return
        if not smiles or not hosts:
            self.status.setText("Give a molecule and tick what it binds to.")
            return
        import os

        from . import workers

        stop = self._stop = threading.Event()
        self._before += self.results
        self.clear()
        setup = X.Setup(level=self.level.currentData(), solvent=self.solvent.currentData(), poses=self.poses.value(), refine=self.refine.value(),
                        counterpoise=self.counterpoise.isChecked(), threads=max(1, (os.cpu_count() or 2) // 2),
                        pose_check=self.pose_check.isChecked(), known=tuple(self._before))
        relay = self._relay

        def tick(i, n, what):
            self._ticks = (i, n, what)

        def work():
            for b in X.screen(hosts, [smiles], setup, progress=tick, should_stop=stop.is_set, on_revised=relay.revised.emit,
                              on_error=lambda h, g, e: relay.failed.emit(f"{h}: {(str(e) or type(e).__name__).splitlines()[0]}")):
                relay.pair.emit(b)
                if stop.is_set():
                    break

        def ended():
            self._stop = None
            self._timer.stop()
            self.bar.hide()
            self.go.setText("Compute")
            self._check()

        def done(_none):
            ended()
            self._say("Stopped." if stop.is_set() else "")

        def failed(msg):
            ended()
            self._say("Stopped." if stop.is_set() else msg.split(": ", 1)[-1].splitlines()[0])

        self._ticks = (0, 1, "")
        self.go.setText("Stop")
        self.bar.show()
        self._timer.start()
        workers.start(workers.FunctionWorker(work), self.parent() or self, on_done=done, on_failed=failed)
        self._tick()

    def _tick(self) -> None:
        i, n, what = self._ticks
        self.bar.setRange(0, n if i else 0)
        self.bar.setValue(i)
        self.status.setText(f"Step {i} of {n}" + (f": {what}" if what else "") + " ...")

    def _pair_failed(self, text: str) -> None:
        self._lost.append(text)

    # ------------------------------------------------------------------ showing
    def clear(self) -> None:
        self.results, self._lost = [], []
        self.table.setRowCount(0)
        self.view.clear()
        for b in (self.copy_btn, self.csv_btn, self.xyz_btn):
            b.setEnabled(False)

    def add_result(self, b: X.Binding) -> None:
        """A pair, in its place by strength."""
        self.results.append(b)
        self.results.sort(key=lambda x: x.free_kcal)
        r = self.results.index(b)
        self.table.blockSignals(True)                                         # a row that comes in above the chosen one does not change the choice,
        self.table.insertRow(r)                                               # but the table says so half-way, and the wrong pose would be drawn
        self.table.blockSignals(False)
        p = b.best
        cells = (f"⚠ {b.host}" if b.warning else b.host, f"{b.free_kcal:.1f}", f"{b.log_k:.1f}", f"{p.energy_kcal:.1f}", f"{p.thermal_kcal:.1f}", f"{p.solvation_kcal:.1f}",
                 ", ".join(p.contacts))
        for c, text in enumerate(cells):
            item = QTableWidgetItem(text)
            if 1 <= c <= 5:
                item.setTextAlignment(int(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter))
            if b.warning or b.notes:
                item.setToolTip("\n".join([*([f"Warning: {b.warning}"] if b.warning else []), *b.notes]))
            self.table.setItem(r, c, item)
        for w in (self.copy_btn, self.csv_btn, self.xyz_btn):
            w.setEnabled(True)
        if len(self.results) == 1 or not self.table.selectedItems():
            self.table.selectRow(r)
        if self._stop is None:
            self._say("")

    def update_result(self, b: X.Binding) -> None:
        """A pair that changed after it was shown (``chem.binding.screen``): a later pair found a lower shape of the molecule or of the group alone,
        or the check at the end warns of its pose search. Its row is written again, in its new place."""
        if not any(x is b for x in self.results):
            return
        chosen = self.current() is b
        r = next(i for i, x in enumerate(self.results) if x is b)
        self.table.blockSignals(True)
        self.table.removeRow(r)
        del self.results[r]
        self.table.blockSignals(False)
        self.add_result(b)
        if chosen:
            self.table.selectRow(next(i for i, x in enumerate(self.results) if x is b))
            self._show_row()

    def _say(self, first: str) -> None:
        r = self.results[0] if self.results else None
        text = [first] if first else []
        if r:
            text.append(f"{X.level_text(r.level)} energies, GFN2-xTB geometries and frequencies"
                        + (f", {r.solvation_model.upper()} solvation in {P.SOLVENTS[r.solvent][0]}." if r.solvent else ", gas phase."))
        if missed := [b.host for b in self.results if b.missed]:
            text.append(f"⚠ The pose search missed a better pose for {', '.join(missed)}, so do not rely on ΔG there yet. Compute again with more "
                        "start poses and more poses refined. Point at the row for the details.")
        text += [f"Failed: {x}." for x in self._lost]
        self.status.setText(" ".join([*text, *([WHAT] if r or not text else [])]))

    def current(self) -> X.Binding | None:
        rows = {i.row() for i in self.table.selectedItems()}
        return self.results[min(rows)] if rows else None

    def _show_row(self) -> None:
        b = self.current()
        if b is not None:
            self.view.show_pose(b.numbers, b.best.positions, b.bonds, b.n_host, b.best.pairs)

    # ------------------------------------------------------------------ output
    def table_text(self) -> str:
        t = self.table
        return "\n".join("\t".join(x) for x in [HEADERS, *([t.item(r, c).text() for c in range(t.columnCount())]
                                                          for r in range(t.rowCount()))])

    def _save_table(self) -> None:
        path, _f = QFileDialog.getSaveFileName(self, "Save table", "binding.csv", "CSV (*.csv)")
        if path:
            X.write_csv(path, self.results)

    def _save_pose(self) -> None:
        b = self.current()
        if b is None:
            return
        path, _f = QFileDialog.getSaveFileName(self, "Save pose", "pose.xyz", "XYZ (*.xyz)")
        if path:
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(b.xyz())

    def closeEvent(self, event) -> None:
        if self._stop is not None:
            self._stop.set()
        super().closeEvent(event)


def show_for(win, smiles: str = "") -> QWidget:
    """The window's one dialog, with ``smiles`` in its field when it is not running."""
    dlg = getattr(win, "_binding_dialog", None)
    if dlg is None:
        dlg = win._binding_dialog = BindingDialog(win)
    if smiles and dlg._stop is None:
        dlg.smiles.setText(smiles)
    dlg.show()
    dlg.raise_()
    dlg.activateWindow()
    return dlg
