"""Tools > pKa... (``chem.pka``, PKA-1): the pKa of every acidic hydrogen and basic nitrogen of the selected molecule, or of a typed SMILES,
as a table and on a drawing, with the share that is charged at a pH; optionally from a measured relative and beside the measured value.
The calculations are on a worker thread."""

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
    QDoubleSpinBox,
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

from ..chem import pka as X
from .collapsible import more_options, tab_chain
from .forms import grow

WHAT = ("In water at 25 °C, each group on its own with the rest of the molecule neutral. For a base the number is the pKa of its cation: "
        "where it lies above the pH, the base carries its proton. The ± is the mean error for that kind of group.")
HEADERS = ("Atom", "Group", "Type", "pKa", "From the line", "Measured", "Charged at the pH")


def work(smiles: str, relatives, measured: bool, stop: threading.Event | None = None, tick=None, only: str = ""):
    """The worker thread's job: the result and what could not be looked up. ``only``: "acid" or "base" (``--acids``, ``--bases``)."""
    r = X.compute(smiles, relatives=relatives, should_stop=stop.is_set if stop else None, progress=tick, **({"only": only} if only else {}))
    return r, X.compare(r) if measured else []


class PkaDialog(QDialog):
    """Modeless. ``compute()`` runs; ``use_result(result, said)`` shows."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("pkaDialog")
        self.setWindowTitle("pKa")
        self.resize(760, 640)
        self.result_: X.Result | None = None
        self.said_: list[str] = []
        self._stop: threading.Event | None = None
        self._ticks = (0, 1)

        self.smiles = QLineEdit()
        self.smiles.setObjectName("pka_smiles")
        self.smiles.setPlaceholderText("SMILES; an ion is computed from its neutral form")
        self.rel_smiles = QLineEdit()
        self.rel_smiles.setObjectName("pka_relative")
        self.rel_smiles.setPlaceholderText("optional: SMILES of a relative with the same group and a measured pKa")
        self.rel_value = QDoubleSpinBox()
        self.rel_value.setObjectName("pka_relative_value")
        self.rel_value.setRange(-15.0, 40.0)
        self.rel_value.setDecimals(2)
        self.rel_value.setSingleStep(0.1)
        self.rel_value.setValue(4.76)
        self.find_btn = QPushButton("Look up")
        self.find_btn.setObjectName("pka_find")
        self.find_btn.setAutoDefault(False)
        self.find_btn.setToolTip("The relative's measured pKa: IUPAC's tables, then PubChem's records")
        self.find_btn.clicked.connect(self._find_relative)
        for w in (self.rel_smiles, self.rel_value):
            w.setToolTip("The error is much the same for close relatives, so the difference between two of them is more accurate than either value")
        rel = QHBoxLayout()
        rel.addWidget(self.rel_smiles, 1)
        rel.addWidget(self.rel_value)
        rel.addWidget(self.find_btn)
        self.ph = QDoubleSpinBox()
        self.ph.setObjectName("pka_ph")
        self.ph.setToolTip("The pH of the water the 'Charged at the pH' column is for")
        self.ph.setRange(-2.0, 16.0)
        self.ph.setSingleStep(0.5)
        self.ph.setValue(7.4)
        self.measured = QCheckBox("Compare with measured values")
        self.measured.setObjectName("pka_measured")
        self.measured.setToolTip("Looks the molecule up in IUPAC's tables and PubChem's records; point at the number for the sources")
        row = QHBoxLayout()
        row.addWidget(self.ph)
        row.addSpacing(12)
        row.addWidget(self.measured)
        row.addStretch(1)
        self.go = QPushButton("Compute")
        self.go.setObjectName("pka_go")
        self.go.setDefault(True)
        self.bar = QProgressBar()
        self.bar.setTextVisible(False)
        self.bar.hide()
        row.addWidget(self.bar, 1)
        row.addWidget(self.go)
        form = grow(QFormLayout())
        form.addRow("Molecule", self.smiles)
        form.addRow("Measured relative", rel)
        form.addRow("pH", row)
        self.more, more = more_options("pka_more", "acids or bases only")
        self.only = QComboBox()
        self.only.setObjectName("pka_only")
        for label, key in (("Acids and bases", ""), ("Acids only", "acid"), ("Bases only", "base")):
            self.only.addItem(label, key)
        self.only.setToolTip("Leave out the groups of the other kind: quicker for a molecule with many of them. The same as --acids and "
                             "--bases on the command line")
        more.addRow("Groups", self.only)

        self.drawing = QSvgWidget()
        self.drawing.setObjectName("pka_drawing")
        self.drawing.setMinimumHeight(180)
        self.drawing.renderer().setAspectRatioMode(Qt.AspectRatioMode.KeepAspectRatio)
        self.table = QTableWidget(0, len(HEADERS))
        self.table.setObjectName("pka_table")
        self.table.setHorizontalHeaderLabels(list(HEADERS))
        self.table.verticalHeader().hide()
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(1, QHeaderView.ResizeMode.Stretch)
        self.table.horizontalHeaderItem(0).setToolTip("Numbered as in the SMILES")
        self.table.horizontalHeaderItem(4).setToolTip("Without the measured relative")
        split = QSplitter(Qt.Orientation.Vertical)
        split.addWidget(self.drawing)
        split.addWidget(self.table)
        split.setSizes([300, 180])
        self.status = QLabel(WHAT)
        self.status.setObjectName("pka_status")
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
        tab_chain(self.ph, self.measured, self.go, self.more.toggle, self.only)
        lay.addWidget(split, 1)
        lay.addWidget(self.status)
        lay.addLayout(bottom)

        self.go.clicked.connect(self._go)
        self.ph.valueChanged.connect(self.refill)                  # arithmetic only: no new run
        self._timer = QTimer(self)
        self._timer.setInterval(200)
        self._timer.timeout.connect(self._tick)
        ok, why = X.available()
        if not ok:
            self.go.setEnabled(False)
            self.status.setText(f"Not available on this computer: {why}")

    # ------------------------------------------------------------------ running
    def _go(self) -> None:
        if self._stop is not None:
            self._stop.set()
            return
        self.compute()

    def compute(self) -> None:
        smiles, relative = self.smiles.text().strip(), self.rel_smiles.text().strip()
        if not smiles or self._stop is not None:
            return
        from . import workers

        stop = self._stop = threading.Event()
        self.clear()
        self._ticks = (0, 1)
        self.go.setText("Stop")
        self.bar.setRange(0, 0)
        self.bar.show()
        self._timer.start()

        def tick(i, n):
            self._ticks = (i, n)

        def ended():
            self._stop = None
            self._timer.stop()
            self.bar.hide()
            self.go.setText("Compute")

        def done(got):
            ended()
            self.use_result(*got)

        def failed(msg):
            ended()
            self.status.setText("Stopped." if stop.is_set() else msg.split(": ", 1)[-1].splitlines()[0])

        workers.start(workers.FunctionWorker(work, smiles, [(relative, self.rel_value.value())] if relative else [], self.measured.isChecked(),
                                             stop=stop, tick=tick, only=self.only.currentData()),
                      self.parent() or self, on_done=done, on_failed=failed)
        self._tick()

    def _tick(self) -> None:
        i, n = self._ticks
        self.bar.setRange(0, n if i else 0)
        self.bar.setValue(i)
        self.status.setText("The molecule with and without each proton: GFN2-xTB in water ...")

    def _find_relative(self) -> None:
        """The relative's measured pKa into its field."""
        smiles = self.rel_smiles.text().strip()
        if not smiles:
            return
        from ..cli_pka import relatives
        from . import workers

        said: list[str] = []
        self.find_btn.setEnabled(False)

        def done(got):
            self.find_btn.setEnabled(True)
            self.rel_value.setValue(got[0][1])
            self.status.setText(". ".join(said) + ".")

        def failed(msg):
            self.find_btn.setEnabled(True)
            self.status.setText(msg.split(": ", 1)[-1].splitlines()[0].replace("--like ", ""))

        workers.start(workers.FunctionWorker(relatives, [smiles], said.append), self.parent() or self, on_done=done, on_failed=failed)

    # ------------------------------------------------------------------ showing
    def clear(self) -> None:
        """No result: another molecule's must not stand beside this one's SMILES."""
        self.result_, self.said_ = None, []
        self.table.setRowCount(0)
        self.drawing.load(QByteArray())
        for b in (self.copy_btn, self.save_btn):
            b.setEnabled(False)
        if self.go.isEnabled():
            self.status.setText(WHAT)

    def use_result(self, r: X.Result, said=()) -> None:
        self.result_, self.said_ = r, list(said)
        from .viewer2d import _clean_svg, _svg_bytes

        dark = self.palette().window().color().lightness() < 128
        self.drawing.load(QByteArray(_svg_bytes(_clean_svg(X.picture(r, dark)))))
        self.drawing.renderer().setAspectRatioMode(Qt.AspectRatioMode.KeepAspectRatio)
        self.status.setText(WHAT + "".join(f" Note: {n}." for n in [*r.notes, *self.said_]))
        self.refill()
        for b in (self.copy_btn, self.save_btn):
            b.setEnabled(True)

    def refill(self, *_args) -> None:
        self.table.setRowCount(0)
        r, ph = self.result_, self.ph.value()
        if r is None:
            return
        for s in r.sites:
            share = "" if (x := s.share(ph)) is None else f"{X.share_text(x)} {'anion' if s.acid else 'cation'}"
            cells = [f"{s.element}{s.atom + 1}", s.label, "acid" if s.acid else "base", X.shown(s) if s.best is not None else "strong" if s.strong else "none",
                     f"{s.pka:.1f} ± {s.error:.1f}" if s.relative is not None and s.pka is not None else "", X.measured_text(s), share]
            tips = {3: s.note or ("outside the range that the line was fitted on" if s.outside and s.relative is None else ""),
                    5: "" if s.measured is None else "\n".join(f"{x.value:.2f}  {x.source}" for x in s.measured.sources)}
            row = self.table.rowCount()
            self.table.insertRow(row)
            for c, text in enumerate(cells):
                item = QTableWidgetItem(text)
                item.setToolTip(tips.get(c, ""))
                if c >= 3:
                    item.setTextAlignment(int(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter))
                self.table.setItem(row, c, item)

    def table_text(self) -> str:
        t = self.table
        return "\n".join("\t".join(x) for x in [HEADERS, *([t.item(r, c).text() for c in range(t.columnCount())]
                                                          for r in range(t.rowCount()))])

    def _save(self) -> None:
        path, _f = QFileDialog.getSaveFileName(self, "Save drawing", "pKa.svg", "SVG (*.svg)")
        if path and self.result_ is not None:
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(X.picture(self.result_))

    def closeEvent(self, event) -> None:
        if self._stop is not None:
            self._stop.set()
        super().closeEvent(event)


def show_for(win, smiles: str = "") -> QWidget:
    """The window's one dialog, with ``smiles`` in its field when it is not running."""
    dlg = getattr(win, "_pka_dialog", None)
    if dlg is None:
        dlg = win._pka_dialog = PkaDialog(win)
    if smiles and dlg._stop is None:
        if smiles != dlg.smiles.text().strip():
            dlg.clear()
        dlg.smiles.setText(smiles)
    dlg.show()
    dlg.raise_()
    dlg.activateWindow()
    return dlg
