"""Tools > Partition coefficients... (``chem.partition``, PART-1): log Kaw with Henry's constant, log Kow and log Koa of the
selected molecule, or of a typed SMILES, from GFN2-xTB and CPCM-X; optionally with another solvent, from a measured
relative, and at a pH. The xtb runs are on a worker thread."""

from __future__ import annotations

import contextlib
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

from ..chem import henry as H
from ..chem import partition as P
from ..chem import pubchem_measured as D
from .forms import grow

ACCURACY = ("For the neutral molecule at 25 °C. The error is typically half a log unit to one log unit, by the kind of "
            "molecule; a measured relative makes it smaller.")
#: the coefficient a relative's measured value is for
RELATIVE_KEYS = (("log Kaw", "log_kaw"), ("log Kow", "log_kow"), ("log Koa", "log_koa"))


def work(smiles: str, solvents, relative: str, conformers: int, measured: bool = False, stop: threading.Event | None = None, tick=None):
    """The worker thread's job: ``(molecule, relative or None, its page of Henry's law constants, None, or why there is none, its measured
    log Kow or None)``."""
    n = 2 if relative else 1
    out = []
    for i, s in enumerate([smiles, *([relative] if relative else [])]):
        out.append(P.compute(s, solvents, conformers=conformers, should_stop=stop.is_set if stop else None,
                             progress=(lambda a, b, i=i: tick(i + a / b, n)) if tick else None))
    known: H.Species | str | None = None
    kow = None
    if measured:
        try:
            known = H.look_up(smiles) or "Sander's compilation has no Henry's law constant for it"
        except H.HenryError as exc:
            known = str(exc)
        with contextlib.suppress(D.PubChemError):
            kow = (D.look_up(smiles, "log_kow") or (None, None))[1]
    return out[0], out[1] if relative else None, known, kow


class PartitionDialog(QDialog):
    """Modeless. ``compute()`` runs; ``use_result(molecule, relative, known, kow)`` shows."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("partitionDialog")
        self.setWindowTitle("Partition coefficients")
        self.resize(640, 520)
        self.result_: P.Partition | None = None
        self.relative_: P.Partition | None = None
        self.known_: H.Species | None = None
        self.kow_ = None                                 # the measured log Kow (thermoml.Estimate)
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
        self.find_btn = QPushButton("Look up")
        self.find_btn.setObjectName("partition_find")
        self.find_btn.setAutoDefault(False)
        self.find_btn.setToolTip("The relative's measured value: log Kaw from Sander's compilation of Henry's law constants (henrys-law.org), "
                                 "log Kow from PubChem's records")
        self.find_btn.clicked.connect(self._find_relative)
        rel.addWidget(self.find_btn)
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
        self.ionizes.setToolTip("For an acid or a base: how the coefficients change with the pH, from the neutral form's values and the pKa")
        self.pka.setToolTip("The pKa in water: type it, or Compute pKa fills it in")
        self.kind.setToolTip("Whether the group gives up a proton (acid) or takes one (base)")
        self.ph.setToolTip("The pH of the water the 'At the pH' column is for")
        ion = QHBoxLayout()
        ion.addWidget(self.ionizes)
        ion.addWidget(self.pka)
        ion.addWidget(self.kind, 1)
        ion.addWidget(QLabel("at pH"))
        ion.addWidget(self.ph)
        self.pka_btn = QPushButton("Compute pKa")
        self.pka_btn.setObjectName("partition_pka")
        self.pka_btn.setAutoDefault(False)
        self.pka_btn.setToolTip("The molecule's pKa from Tools > pKa..., of the group that is charged most at the pH, into these fields")
        self.pka_btn.clicked.connect(self._find_pka)
        ion.addWidget(self.pka_btn)

        self.measured = QCheckBox("Compare with measured values")
        self.measured.setObjectName("partition_measured")
        self.measured.setToolTip("Asks henrys-law.org, Sander's compilation of Henry's law constants, for the log Kaw values "
                                 "measured for this molecule, and PubChem for its measured log Kow. They fill the Measured column; "
                                 "point at it for the sources")
        self.go = QPushButton("Compute")
        self.go.setObjectName("partition_go")
        self.go.setDefault(True)
        self.bar = QProgressBar()
        self.bar.setRange(0, 1000)
        self.bar.setTextVisible(False)
        self.bar.hide()
        run = QHBoxLayout()
        run.addWidget(self.measured)
        run.addWidget(self.bar, 1)
        run.addStretch(1)
        run.addWidget(self.go)

        form = grow(QFormLayout())
        form.addRow("Molecule", self.smiles)
        form.addRow("Other solvent", row)
        form.addRow("Measured relative", rel)
        form.addRow("", ion)
        self.table = QTableWidget(0, 7)
        self.table.setObjectName("partition_table")
        self.table.setHorizontalHeaderLabels(["", "Computed", "Uncorrected", "From the relative", "At the pH", "Measured", "What it is"])
        self.table.verticalHeader().hide()
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeaderItem(2).setToolTip("Before the constants for aliphatic OH groups and iodine, which "
                                                      "CPCM-X solvates too weakly (docs/PARTITION.md)")
        self.table.horizontalHeader().setSectionResizeMode(6, QHeaderView.ResizeMode.Stretch)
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
        self.clear()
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

        def done(got):
            ended()
            self.use_result(*got)

        def failed(msg):
            ended()
            self.status.setText("Stopped." if stop.is_set() else msg.split(": ", 1)[-1].splitlines()[0])

        workers.start(workers.FunctionWorker(work, smiles, solvents, relative, self.conformers.value(), self.measured.isChecked(),
                                             stop=stop, tick=tick),
                      self.parent() or self, on_done=done, on_failed=failed)

    def _find_relative(self) -> None:
        """The relative's measured value of the chosen coefficient, into its field."""
        smiles = self.rel_smiles.text().strip()
        if not smiles:
            return
        from . import workers

        key = self.rel_key.currentData()
        if key == "log_koa":
            self.status.setText("Measured log Koa values are not looked up: type one, or take log Kaw or log Kow.")
            return
        self.find_btn.setEnabled(False)

        def done_kow(got):
            self.find_btn.setEnabled(True)
            if got is None:
                self.status.setText("PubChem's records have no measured log Kow for this relative.")
                return
            self.rel_value.setValue(got[1].value)
            self.status.setText(f"{got[0]}: measured log Kow {got[1].text()}: {'; '.join(s.source for s in got[1].sources)}.")

        def done(species):
            self.find_btn.setEnabled(True)
            est = H.estimate(species)
            if est is None:
                self.status.setText("Sander's compilation has no measured Henry's law constant for this relative.")
                return
            self.rel_key.setCurrentIndex(self.rel_key.findData("log_kaw"))
            self.rel_value.setValue(est.value)
            self.status.setText(f"{species.trivial or species.name}: measured log Kaw {est.text()}. " + _listed(species))

        def failed(msg):
            self.find_btn.setEnabled(True)
            self.status.setText(msg.split(": ", 1)[-1].splitlines()[0])

        if key == "log_kow":
            workers.start(workers.FunctionWorker(D.look_up, smiles, "log_kow"), self.parent() or self, on_done=done_kow, on_failed=failed)
        else:
            workers.start(workers.FunctionWorker(H.look_up, smiles), self.parent() or self, on_done=done, on_failed=failed)

    def _find_pka(self) -> None:
        """The computed pKa of the group that is charged most at the pH, into the fields."""
        from ..chem import pka as X
        from . import workers

        smiles = self.smiles.text().strip()
        if not smiles:
            return
        self.pka_btn.setEnabled(False)

        def done(r):
            self.pka_btn.setEnabled(True)
            ph = self.ph.value()
            if strong := next((s for s in r.sites if s.strong), None):
                self.status.setText(f"Its {strong.label} is an ion at every pH, so the neutral molecule's numbers describe none of it.")
                return
            s = max((s for s in r.sites if s.best is not None), key=lambda s: X.charged(s.best, ph, s.acid), default=None)
            if s is None:
                self.status.setText("Its " + ", ".join(f"{s.label}: {s.note}" for s in r.sites) + ".")
                return
            self.pka.setValue(s.best)
            self.kind.setCurrentIndex(self.kind.findData(not s.acid))
            self.ionizes.setChecked(True)
            self.status.setText(f"Computed pKa of the {s.label}: {X.shown(s)} ({X.share_text(X.charged(s.best, ph, s.acid))} charged at pH {ph:g}).")

        def failed(msg):
            self.pka_btn.setEnabled(True)
            self.status.setText(msg.split(": ", 1)[-1].splitlines()[0])

        workers.start(workers.FunctionWorker(X.compute, smiles), self.parent() or self, on_done=done, on_failed=failed)

    def _tick(self) -> None:
        i, n = self._ticks
        self.bar.setValue(int(1000 * i / n))

    # ------------------------------------------------------------------ showing
    def clear(self) -> None:
        """No result: another molecule's must not stand beside this one's SMILES."""
        self.result_ = self.relative_ = self.known_ = self.kow_ = None
        self.table.setRowCount(0)
        self.copy_btn.setEnabled(False)
        if self.go.isEnabled():
            self.status.setText(ACCURACY)

    def use_result(self, p: P.Partition, relative: P.Partition | None = None, known: H.Species | str | None = None, kow=None) -> None:
        self.result_, self.relative_, self.kow_ = p, relative, kow
        self.known_ = known if isinstance(known, H.Species) else None
        said = known if isinstance(known, str) else ""
        if self.known_ is not None and not self.known_.measured():
            said = "Nobody measured its Henry's law constant"
        fixed = p.correction_text()
        self.status.setText(f"{p.formula}, {p.n_conformers} conformer{'' if p.n_conformers == 1 else 's'}"
                            + (f", corrected for {fixed}" if fixed else "") + f". {ACCURACY}"
                            + ("".join(f" Note: {n}." for n in [*p.notes, *([said] if said else [])])))
        self.refill()

    def refill(self, *_args) -> None:
        self.table.setRowCount(0)
        p = self.result_
        if p is None:
            return
        rel_key = self.rel_key.currentData()
        rel = P.from_relatives(p, [(self.relative_, self.rel_value.value())], rel_key) if self.relative_ else None
        raw = p.uncorrected().coefficients() if p.correction_text() else {}
        known, tip = H.estimate(self.known_), "\n".join(H.lines(self.known_)) if self.known_ else ""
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
            if key == "log_kow" and self.kow_ is not None:
                n = len(self.kow_.sources)
                there = f"{self.kow_.value:.2f}" + (f" ({n} values)" if n > 1 else "")
                hint = "\n".join([*(f"{s.value:.2f}  {s.source}" for s in self.kow_.sources), D.ATTRIBUTION])
            else:
                there, hint = (_measured_text(known) if known else "", tip) if key == "log_kaw" else ("", "")
            self._add([label, f"{value:.2f}", "" if before is None else f"{before:.2f}", "" if theirs is None else f"{theirs:.2f}",
                       self._at_ph(key, value if theirs is None else theirs),
                       there, text], hint)
            if key == "log_kaw":
                self._add(["H", P.henry_text(value), "" if before is None else P.henry_text(before), "" if theirs is None else P.henry_text(theirs), "",
                           P.henry_text(known.value) if known else "", "Henry's law constant, Pa m³/mol"], tip)
        for s, g in p.dG.items():
            self._add([f"ΔG {P.SOLVENTS[s][0]}", f"{g + p.correction(s):.2f}", f"{g:.2f}" if p.correction(s) else "", "", "", "",
                       "free energy of solvation, kcal/mol"])
        self.copy_btn.setEnabled(True)

    def _at_ph(self, key: str, value: float) -> str:
        """The apparent coefficient between water and another phase; none for a coefficient without water."""
        if not self.ionizes.isChecked() or key == "log_koa" or key.endswith("_air"):
            return ""
        return f"{P.ionized(value, self.ph.value(), self.pka.value(), bool(self.kind.currentData())):.2f}"

    def _add(self, cells, measured_tip: str = "") -> None:
        r = self.table.rowCount()
        self.table.insertRow(r)
        for c, text in enumerate(cells):
            item = QTableWidgetItem(text)
            if c == 5:
                item.setToolTip(measured_tip)
            if 1 <= c <= 5:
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


def _measured_text(est) -> str:
    """"0.38 (5 values, −0.57 to 0.68)"."""
    if len(est.sources) == 1:
        return f"{est.value:.2f}"
    return f"{est.value:.2f} ({len(est.sources)} values, {est.sources[0].value:.2f} to {est.sources[-1].value:.2f})"


def _listed(species: H.Species) -> str:
    return "Sources: " + "; ".join(" ".join(x.split()) for x in H.lines(species)) + "."


def show_for(win, smiles: str = "") -> QWidget:
    """The window's one dialog, with ``smiles`` in its field when it is not running."""
    dlg = getattr(win, "_partition_dialog", None)
    if dlg is None:
        dlg = win._partition_dialog = PartitionDialog(win)
    if smiles and dlg._stop is None:
        if smiles != dlg.smiles.text().strip():
            dlg.clear()
        dlg.smiles.setText(smiles)
    dlg.show()
    dlg.raise_()
    dlg.activateWindow()
    return dlg
