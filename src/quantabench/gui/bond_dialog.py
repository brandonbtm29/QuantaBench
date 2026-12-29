"""Tools > Bond strengths... (``chem.bond_strength``, BDE-1): how strong each bond of the selected molecule, or of a typed
SMILES, is, as a table and on a drawing of the structure. The calculations are on a worker thread."""

from __future__ import annotations

import threading

from PySide6.QtCore import QByteArray, Qt, QTimer
from PySide6.QtSvgWidgets import QSvgWidget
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
    QProgressBar,
    QPushButton,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..chem import bond_strength as B
from .collapsible import more_options, tab_chain
from .forms import grow

WHAT = ("The enthalpy at 25 °C of pulling each single bond outside a ring apart into two fragments, in the gas phase. "
        "On the drawing the strengths are in kcal/mol, H is the weakest bond to hydrogen of that atom, and the weakest bond of all "
        "is marked.")
LEVELS = (("wB97M-V/def2-TZVPPD (Psi4)", "wb97m-v/def2-tzvppd"), ("M06-2X/def2-TZVP (Psi4)", "m06-2x/def2-tzvp"),
          ("g-xTB (seconds, less accurate)", B.GXTB))
HEADERS = ("Bond", "Alike", "kcal/mol", "kJ/mol", "Breaks into")


class BondDialog(QDialog):
    """Modeless. ``compute()`` runs; ``use_result(result)`` shows."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("bondDialog")
        self.setWindowTitle("Bond strengths")
        self.resize(760, 640)
        self.result_: B.Result | None = None
        self._stop: threading.Event | None = None
        self._ticks = (0, 1, "")

        self.smiles = QLineEdit()
        self.smiles.setObjectName("bond_smiles")
        self.smiles.setPlaceholderText("SMILES of a neutral molecule or a singly charged anion")
        self.level = QComboBox()
        self.level.setObjectName("bond_level")
        self.level.setToolTip("The method for the energies: the density functionals are the accurate ones and need Psi4, g-xTB is fast and rougher")
        for label, key in LEVELS:
            self.level.addItem(label, key)
        self.hydrogens = QCheckBox("Bonds to hydrogen too")
        self.hydrogens.setChecked(True)
        self.hydrogens.setToolTip("Off: only the bonds between heavy atoms, which is faster")
        self.go = QPushButton("Compute")
        self.go.setObjectName("bond_go")
        self.go.setDefault(True)
        row = QHBoxLayout()
        row.addWidget(self.level, 1)
        row.addWidget(self.hydrogens)
        form = grow(QFormLayout())
        form.addRow("Molecule", self.smiles)
        form.addRow("Energies from", row)
        self.more, more = more_options("bond_more", "only some bonds")
        self.only = QLineEdit()
        self.only.setObjectName("bond_only")
        self.only.setPlaceholderText("all; or kinds and bonds, such as C-F, C2-C3")
        self.only.setToolTip("Break only these: a kind of bond (C-F) or one bond by its atoms, numbered as in the SMILES (C2-C3). "
                             "Several with commas. The same as --bond on the command line")
        more.addRow("Only these bonds", self.only)
        self.bar = QProgressBar()
        self.bar.setTextVisible(False)
        self.bar.hide()
        run = QHBoxLayout()
        run.addWidget(self.bar, 1)
        run.addStretch(1)
        run.addWidget(self.go)

        self.drawing = QSvgWidget()
        self.drawing.setObjectName("bond_drawing")
        self.drawing.setMinimumHeight(200)
        self.drawing.renderer().setAspectRatioMode(Qt.AspectRatioMode.KeepAspectRatio)
        self.table = QTableWidget(0, len(HEADERS))
        self.table.setObjectName("bond_table")
        self.table.setHorizontalHeaderLabels(list(HEADERS))
        self.table.verticalHeader().hide()
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(4, QHeaderView.ResizeMode.Stretch)
        self.table.horizontalHeaderItem(0).setToolTip("Atoms numbered as in the SMILES")
        self.table.horizontalHeaderItem(1).setToolTip("How many bonds of the molecule are the same by symmetry")
        split = QSplitter(Qt.Orientation.Vertical)
        split.addWidget(self.drawing)
        split.addWidget(self.table)
        split.setSizes([280, 220])

        self.status = QLabel(WHAT)
        self.status.setObjectName("bond_status")
        self.status.setWordWrap(True)
        self.copy_btn = QPushButton("Copy table")
        self.save_btn = QPushButton("Save drawing...")
        self.copy_btn.clicked.connect(lambda: QApplication.clipboard().setText(self.table_text()))
        self.save_btn.clicked.connect(self._save)
        for b in (self.copy_btn, self.save_btn):
            b.setEnabled(False)
        close = QPushButton("Close")
        close.clicked.connect(self.close)
        bottom = QHBoxLayout()
        bottom.addWidget(self.copy_btn)
        bottom.addWidget(self.save_btn)
        bottom.addStretch(1)
        bottom.addWidget(close)
        lay = QVBoxLayout(self)
        lay.addLayout(form)
        lay.addWidget(self.more)
        lay.addLayout(run)
        lay.addWidget(split, 1)
        lay.addWidget(self.status)
        lay.addLayout(bottom)

        tab_chain(self.smiles, self.level, self.hydrogens, self.more.toggle, self.only, self.go)
        self._timer = QTimer(self)
        self._timer.setInterval(200)
        self._timer.timeout.connect(self._tick)
        self.go.clicked.connect(self._go)
        self.level.currentIndexChanged.connect(self._check)
        self.level.setCurrentIndex(max(0, self.level.findData(B.choose_level(""))))
        self._check()

    def _check(self, *_args) -> None:
        """Whether the chosen level can run here."""
        ok, why = B.available(self.level.currentData())
        self.go.setEnabled(ok or self._stop is not None)
        if not ok:
            self.status.setText(f"Not available on this computer: {why}")
        elif self.result_ is None:
            self.status.setText(WHAT)

    def only_bonds(self) -> list[str]:
        """The bonds or kinds typed under More options ([] = all), as ``--bond`` gives them."""
        return [w for w in self.only.text().replace(";", ",").replace(" ", ",").split(",") if w]

    # ------------------------------------------------------------------ running
    def _go(self) -> None:
        if self._stop is not None:
            self._stop.set()
            return
        self.compute()

    def compute(self) -> None:
        smiles = self.smiles.text().strip()
        if not smiles or self._stop is not None:
            return
        import os

        from . import workers

        stop = self._stop = threading.Event()
        self.clear()
        self._ticks = (0, 1, "the molecule")
        self.go.setText("Stop")
        self.bar.setRange(0, 0)
        self.bar.show()
        self._timer.start()

        def tick(i, n, what):
            self._ticks = (i, n, what)

        def ended():
            self._stop = None
            self._timer.stop()
            self.bar.hide()
            self.go.setText("Compute")

        def done(result):
            ended()
            self.use_result(result)

        def failed(msg):
            ended()
            self.status.setText("Stopped." if stop.is_set() else msg.split(": ", 1)[-1].splitlines()[0])

        workers.start(workers.FunctionWorker(B.compute, smiles, self.level.currentData(), hydrogens=self.hydrogens.isChecked(), only=self.only_bonds(),
                                             threads=max(1, (os.cpu_count() or 2) // 2), should_stop=stop.is_set, progress=tick),
                      self.parent() or self, on_done=done, on_failed=failed)
        self._tick()

    def _tick(self) -> None:
        i, n, what = self._ticks
        self.bar.setRange(0, n if i else 0)
        self.bar.setValue(i)
        self.status.setText(f"{i} of {n} pieces done" + (f", last {what}" if i else "") + ". The molecule and every fragment are "
                            "optimized and get their frequencies and an energy ...")

    # ------------------------------------------------------------------ showing
    def clear(self) -> None:
        """No result: another molecule's must not stand beside this one's SMILES."""
        self.result_ = None
        self.table.setRowCount(0)
        self.drawing.load(QByteArray())
        for b in (self.copy_btn, self.save_btn):
            b.setEnabled(False)
        self._check()

    def use_result(self, r: B.Result) -> None:
        self.result_ = r
        from .viewer2d import _clean_svg, _svg_bytes

        dark = self.palette().window().color().lightness() < 128
        self.drawing.load(QByteArray(_svg_bytes(_clean_svg(B.picture(r, dark)))))
        self.drawing.renderer().setAspectRatioMode(Qt.AspectRatioMode.KeepAspectRatio)
        self.table.setRowCount(0)
        for s in r.strengths:
            pieces = " + ".join(p + (" (−)" if q < 0 else "") for p, q in zip(s.products, s.charges, strict=True))
            cells = [s.bond.label, str(s.bond.count), f"{s.bde_kcal:.1f}", f"{s.bde_kj:.0f}",
                     pieces + (f"   [{'; '.join(s.notes)}]" if s.notes else "")]
            row = self.table.rowCount()
            self.table.insertRow(row)
            for c, text in enumerate(cells):
                item = QTableWidgetItem(text)
                if c in (1, 2, 3):
                    item.setTextAlignment(int(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter))
                self.table.setItem(row, c, item)
        self.status.setText(f"{r.formula}, {B.level_text(r.level)}. {WHAT}" + "".join(f" Note: {n}." for n in r.notes))
        for b in (self.copy_btn, self.save_btn):
            b.setEnabled(True)

    def table_text(self) -> str:
        t = self.table
        return "\n".join("\t".join(x) for x in [HEADERS, *([t.item(r, c).text() for c in range(t.columnCount())]
                                                          for r in range(t.rowCount()))])

    def _save(self) -> None:
        path, _f = QFileDialog.getSaveFileName(self, "Save drawing", "bond strengths.svg", "SVG (*.svg)")
        if path and self.result_ is not None:
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(B.picture(self.result_))

    def closeEvent(self, event) -> None:
        if self._stop is not None:
            self._stop.set()
        super().closeEvent(event)


def show_for(win, smiles: str = "") -> QWidget:
    """The window's one dialog, with ``smiles`` in its field when it is not running."""
    dlg = getattr(win, "_bond_dialog", None)
    if dlg is None:
        dlg = win._bond_dialog = BondDialog(win)
    if smiles and dlg._stop is None:
        if smiles != dlg.smiles.text().strip():
            dlg.clear()
        dlg.smiles.setText(smiles)
    dlg.show()
    dlg.raise_()
    dlg.activateWindow()
    return dlg
