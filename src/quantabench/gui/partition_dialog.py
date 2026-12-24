"""Tools > Partition coefficients... (``chem.partition``, PART-1): log Kaw with Henry's constant, log Kow and log Koa of the
selected molecule, or of a typed SMILES, from GFN2-xTB and CPCM-X; optionally with another solvent, from a measured
relative, and at a pH. The xtb runs are on a worker thread."""

from __future__ import annotations

import threading

from PySide6.QtCore import Qt, QTimer
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QCheckBox,
    QComboBox,
    QDialog,
    QDoubleSpinBox,
    QFormLayout,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QProgressBar,
    QPushButton,
    QSpinBox,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..chem import partition as P

ACCURACY = ("For the neutral molecule at 25 °C. The error is typically half a log unit to one log unit, by the kind of "
            "molecule; a measured relative makes it smaller.")
#: the coefficient a relative's measured value is for
RELATIVE_KEYS = (("log Kaw", "log_kaw"), ("log Kow", "log_kow"), ("log Koa", "log_koa"))


def work(smiles: str, solvents, relative: str, conformers: int, stop: threading.Event | None = None, tick=None):
    """The worker thread's job: ``(molecule, relative or None)``."""
    n = 2 if relative else 1
    out = []
    for i, s in enumerate([smiles, *([relative] if relative else [])]):
        out.append(P.compute(s, solvents, conformers=conformers, should_stop=stop.is_set if stop else None,
                             progress=(lambda a, b, i=i: tick(i + a / b, n)) if tick else None))
    return out[0], out[1] if relative else None


class PartitionDialog(QDialog):
    """Modeless. ``compute()`` runs; ``use_result(molecule, relative)`` shows."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("partitionDialog")
        self.setWindowTitle("Partition coefficients")
        self.resize(640, 520)
        self.result_: P.Partition | None = None
        self.relative_: P.Partition | None = None
        self._stop: threading.Event | None = None
        self._ticks = (0.0, 1)

        self.smiles = QLineEdit()
        self.smiles.setObjectName("partition_smiles")
        self.smiles.setPlaceholderText("SMILES of the neutral molecule")
        self.solvent = QComboBox()
        self.solvent.setObjectName("partition_solvent")
        self.solvent.addItem("none", "")
        for key, (label, _x) in P.SOLVENTS.items():
            if key not in P.BASE:
                self.solvent.addItem(label, key)
        self.solvent.setToolTip("Also the coefficients between this solvent and water, and air")
        self.conformers = QSpinBox()
        self.conformers.setRange(1, 50)
        self.conformers.setValue(P.DEFAULT_CONFORMERS)
        self.conformers.setToolTip("How many of the force field's lowest conformers are optimized with GFN2-xTB")
        row = QHBoxLayout()
        row.addWidget(self.solvent, 1)
        row.addWidget(QLabel("Conformers"))
        row.addWidget(self.conformers)

        self.rel_smiles = QLineEdit()
        self.rel_smiles.setObjectName("partition_relative")
        self.rel_smiles.setPlaceholderText("optional: SMILES of a close relative with a measured value")
        self.rel_key = QComboBox()
        for label, key in RELATIVE_KEYS:
            self.rel_key.addItem(label, key)
        self.rel_value = QDoubleSpinBox()
        self.rel_value.setRange(-30.0, 30.0)
        self.rel_value.setDecimals(2)
        self.rel_value.setSingleStep(0.1)
        rel = QHBoxLayout()
        rel.addWidget(self.rel_smiles, 1)
        rel.addWidget(self.rel_key)
        rel.addWidget(self.rel_value)
        tip = ("The method's error is much the same for close relatives (a longer chain, the same head group), so the "
               "difference between two of them is far more accurate than either value")
        for w in (self.rel_smiles, self.rel_key, self.rel_value):
            w.setToolTip(tip)

        self.ionizes = QCheckBox("Ionizes, pKa")
        self.pka = QDoubleSpinBox()
        self.pka.setRange(-15.0, 30.0)
        self.pka.setValue(5.0)
        self.kind = QComboBox()
        self.kind.addItem("acid", False)
        self.kind.addItem("base (its conjugate acid's pKa)", True)
        self.ph = QDoubleSpinBox()
        self.ph.setRange(-2.0, 16.0)
        self.ph.setValue(7.4)
        ion = QHBoxLayout()
        ion.addWidget(self.ionizes)
        ion.addWidget(self.pka)
        ion.addWidget(self.kind, 1)
        ion.addWidget(QLabel("at pH"))
        ion.addWidget(self.ph)

        self.go = QPushButton("Compute")
        self.go.setObjectName("partition_go")
        self.go.setDefault(True)
        self.bar = QProgressBar()
        self.bar.setRange(0, 1000)
        self.bar.setTextVisible(False)
        self.bar.hide()
        run = QHBoxLayout()
        run.addWidget(self.bar, 1)
        run.addStretch(1)
        run.addWidget(self.go)

        form = QFormLayout()
        form.addRow("Molecule", self.smiles)
        form.addRow("Other solvent", row)
        form.addRow("Measured relative", rel)
        form.addRow("", ion)
        self.table = QTableWidget(0, 6)
        self.table.setObjectName("partition_table")
        self.table.setHorizontalHeaderLabels(["", "Computed", "Uncorrected", "From the relative", "At the pH", "What it is"])
        self.table.verticalHeader().hide()
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeaderItem(2).setToolTip("Before the constants for aliphatic OH groups and iodine, which "
                                                      "CPCM-X solvates too weakly (docs/PARTITION.md)")
        self.table.horizontalHeader().setSectionResizeMode(5, QHeaderView.ResizeMode.Stretch)
        self.status = QLabel(ACCURACY)
        self.status.setObjectName("partition_status")
        self.status.setWordWrap(True)
        self.copy_btn = QPushButton("Copy table")
        self.copy_btn.setEnabled(False)
        self.copy_btn.clicked.connect(lambda: QApplication.clipboard().setText(self.table_text()))
        close = QPushButton("Close")
        close.clicked.connect(self.close)
        bottom = QHBoxLayout()
        bottom.addWidget(self.copy_btn)
        bottom.addStretch(1)
        bottom.addWidget(close)
        lay = QVBoxLayout(self)
        lay.addLayout(form)
        lay.addLayout(run)
        lay.addWidget(self.table, 1)
        lay.addWidget(self.status)
        lay.addLayout(bottom)

        self.go.clicked.connect(self._go)
        for s in (self.rel_value.valueChanged, self.rel_key.currentIndexChanged, self.pka.valueChanged,
                  self.ph.valueChanged, self.kind.currentIndexChanged, self.ionizes.toggled):
            s.connect(self.refill)                       # arithmetic only: no new run
        self.ionizes.toggled.connect(self._enable_ion)
        self._enable_ion(False)
        self._timer = QTimer(self)
        self._timer.setInterval(200)
        self._timer.timeout.connect(self._tick)
        ok, why = P.available()
        if not ok:
            self.go.setEnabled(False)
            self.status.setText(f"Not available on this computer: {why}")

    def _enable_ion(self, on: bool) -> None:
        for w in (self.pka, self.kind, self.ph):
            w.setEnabled(on)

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
        self._ticks = (0.0, 1)
        self.go.setText("Stop")
        self.bar.setValue(0)
        self.bar.show()
        self.status.setText("Conformers, GFN2-xTB geometries and CPCM-X solvation ...")
        self._timer.start()
        solvents = [self.solvent.currentData()] if self.solvent.currentData() else []

        def tick(i, n):
            self._ticks = (i, n)

        def ended():
            self._stop = None
            self._timer.stop()
            self.bar.hide()
            self.go.setText("Compute")

        def done(pair):
            ended()
            self.use_result(*pair)

        def failed(msg):
            ended()
            self.status.setText("Stopped." if stop.is_set() else msg.split(": ", 1)[-1].splitlines()[0])

        workers.start(workers.FunctionWorker(work, smiles, solvents, relative, self.conformers.value(), stop=stop, tick=tick),
                      self.parent() or self, on_done=done, on_failed=failed)

    def _tick(self) -> None:
        i, n = self._ticks
        self.bar.setValue(int(1000 * i / n))

    # ------------------------------------------------------------------ showing
    def use_result(self, p: P.Partition, relative: P.Partition | None = None) -> None:
        self.result_, self.relative_ = p, relative
        fixed = p.correction_text()
        self.status.setText(f"{p.formula}, {p.n_conformers} conformer{'' if p.n_conformers == 1 else 's'}"
                            + (f", corrected for {fixed}" if fixed else "") + f". {ACCURACY}"
                            + ("".join(f" Note: {n}." for n in p.notes)))
        self.refill()

    def refill(self, *_args) -> None:
        self.table.setRowCount(0)
        p = self.result_
        if p is None:
            return
        rel_key = self.rel_key.currentData()
        rel = P.from_relatives(p, [(self.relative_, self.rel_value.value())], rel_key) if self.relative_ else None
        raw = p.uncorrected().coefficients() if p.correction_text() else {}
        what = {"log_kaw": ("log Kaw", "air/water"), "log_kow": ("log Kow", "octanol/water"),
                "log_koa": ("log Koa", "octanol/air")}
        for key, value in p.coefficients().items():
            if key in what:
                label, text = what[key]
            else:
                _log, _k, s, other = key.split("_")
                label, text = "log K", f"{P.SOLVENTS[s][0]}/{other}"
            theirs = rel[0] if rel and key == rel_key else None
            before = raw.get(key) if key in what else None
            self._add([label, f"{value:.2f}", "" if before is None else f"{before:.2f}", "" if theirs is None else f"{theirs:.2f}",
                       self._at_ph(key, value if theirs is None else theirs), text])
            if key == "log_kaw":
                self._add(["H", P.henry_text(value), "" if before is None else P.henry_text(before), "" if theirs is None else P.henry_text(theirs), "",
                           "Henry's law constant, Pa m³/mol"])
        for s, g in p.dG.items():
            self._add([f"ΔG {P.SOLVENTS[s][0]}", f"{g + p.correction(s):.2f}", f"{g:.2f}" if p.correction(s) else "", "", "",
                       "free energy of solvation, kcal/mol"])
        self.copy_btn.setEnabled(True)

    def _at_ph(self, key: str, value: float) -> str:
        """The apparent coefficient between water and another phase; none for a coefficient without water."""
        if not self.ionizes.isChecked() or key == "log_koa" or key.endswith("_air"):
            return ""
        return f"{P.ionized(value, self.ph.value(), self.pka.value(), bool(self.kind.currentData())):.2f}"

    def _add(self, cells) -> None:
        r = self.table.rowCount()
        self.table.insertRow(r)
        for c, text in enumerate(cells):
            item = QTableWidgetItem(text)
            if 1 <= c <= 4:
                item.setTextAlignment(int(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter))
            self.table.setItem(r, c, item)

    def table_text(self) -> str:
        t = self.table
        head = [t.horizontalHeaderItem(c).text() for c in range(t.columnCount())]
        return "\n".join("\t".join(x) for x in [head, *([t.item(r, c).text() for c in range(t.columnCount())]
                                                       for r in range(t.rowCount()))])

    def closeEvent(self, event) -> None:
        if self._stop is not None:
            self._stop.set()
        super().closeEvent(event)


def show_for(win, smiles: str = "") -> QWidget:
    """The window's one dialog, with ``smiles`` in its field when it is not running."""
    dlg = getattr(win, "_partition_dialog", None)
    if dlg is None:
        dlg = win._partition_dialog = PartitionDialog(win)
    if smiles and dlg._stop is None:
        dlg.smiles.setText(smiles)
    dlg.show()
    dlg.raise_()
    dlg.activateWindow()
    return dlg
