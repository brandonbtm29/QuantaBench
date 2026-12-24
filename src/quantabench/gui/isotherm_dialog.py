"""Tools > Surface tension isotherm... (``analysis.isotherm``, ISO-1): measured surface tensions at several concentrations, to the
maximum surface excess, the area per molecule and the critical micelle concentration, with MD films beside the curve.

The data are a table in a text field: typed, pasted from a spreadsheet, or opened from a CSV file. The fit follows the text and the
options by itself, on a worker thread."""

from __future__ import annotations

import csv
import math
from pathlib import Path

from PySide6.QtCore import Qt, QTimer
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QComboBox,
    QDialog,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QPlainTextEdit,
    QPushButton,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..analysis import isotherm as I

HINT = "c (mM)\tsurface tension (mN/m)\n0\t72.0\n0.1\t71.2\n0.3\t69.5\n1\t64.9\n..."
WHAT = ("Paste a table with a column of concentrations and one of surface tensions, titles included, or open a CSV file. "
        "A row at concentration 0 is the water alone.")
UNITS = (("From the column's title", ""), ("mol/L", "mol/L"), ("mmol/L", "mmol/L"), ("µmol/L", "umol/L"), ("nmol/L", "nmol/L"),
         ("g/L", "g/L"), ("mg/L", "mg/L"), ("µg/L", "ug/L"), ("ng/L", "ng/L"))
KINDS = (("Neutral, or ionic with much added salt", 1.0), ("Ionic (1:1), no salt added", 2.0))
EQUATIONS = (("Automatic", "auto"), ("Langmuir (Szyszkowski)", "langmuir"), ("Volmer", "volmer"), ("Frumkin", "frumkin"))
PLATEAU = (("When the data show it", "auto"), ("None in these data", None))


def work(text: str, unit: str, mass: float | None, ions: float, model: str, kelvin: float, cmc, folders) -> tuple[I.Fit, list[dict]]:
    """The worker thread's job."""
    fit = I.fit_isotherm(I.read_text(text, unit=unit, molar_mass=mass), ions=ions, model=model, temperature=kelvin, cmc=cmc)
    return fit, I.compare_films(fit, I.read_films(folders)) if folders else []


class IsothermDialog(QDialog):
    """Modeless. ``set_text(text)`` puts a table in; ``fit()`` fits it; ``use_result(fit, films)`` shows."""

    def __init__(self, parent=None):
        super().__init__(parent)
        import pyqtgraph as pg

        self._pg = pg
        self.setObjectName("isothermDialog")
        self.setWindowTitle("Surface tension isotherm")
        self.resize(980, 660)
        self.fit_: I.Fit | None = None
        self.films_: list[dict] = []
        self.folders: list[str] = []
        self._busy = False
        self._again = False

        self.data = QPlainTextEdit()
        self.data.setObjectName("isotherm_data")
        self.data.setPlaceholderText(HINT)
        self.data.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        self.open_btn = QPushButton("Open CSV...")
        self.open_btn.clicked.connect(self._open)

        def combo(name, items):
            box = QComboBox()
            box.setObjectName(name)
            for label, value in items:
                box.addItem(label, value)
            box.currentIndexChanged.connect(self._later)
            return box

        self.unit = combo("isotherm_unit", UNITS)
        self.kind = combo("isotherm_kind", KINDS)
        self.kind.setToolTip("Gibbs' n: 1 or 2. An ionic surfactant alone brings its counterion to the surface with it, so the same "
                             "slope means half as many molecules there")
        self.model = combo("isotherm_model", EQUATIONS)
        self.model.setToolTip("Automatic takes Langmuir's equation unless another fits clearly better: Volmer's, for molecules that "
                              "move freely in the surface, or Frumkin's, for molecules that attract or repel each other")
        self.plateau = combo("isotherm_cmc", PLATEAU)
        self.plateau.setToolTip("The critical micelle concentration: above it the surface tension stays put")
        self.mass = QLineEdit()
        self.mass.setObjectName("isotherm_mass")
        self.mass.setPlaceholderText("g/mol, for concentrations by mass")
        self.mass.textChanged.connect(self._later)
        self.kelvin = QDoubleSpinBox()
        self.kelvin.setRange(260.0, 400.0)
        self.kelvin.setDecimals(2)
        self.kelvin.setValue(298.15)
        self.kelvin.setSuffix(" K")
        self.kelvin.valueChanged.connect(self._later)
        self.films_btn = QPushButton("Add films from MD...")
        self.films_btn.setToolTip("Folders of Film on water runs with their reports: each is put on the curve at its area per molecule")
        self.films_btn.clicked.connect(self._add_films)
        self.no_films_btn = QPushButton("Remove films")
        self.no_films_btn.clicked.connect(self._remove_films)
        self.no_films_btn.setEnabled(False)
        form = QFormLayout()
        form.addRow("Concentrations in", self.unit)
        form.addRow("Molar mass", self.mass)
        form.addRow("Surfactant", self.kind)
        form.addRow("Temperature", self.kelvin)
        form.addRow("Equation", self.model)
        form.addRow("Plateau (CMC)", self.plateau)
        left = QWidget()
        side = QVBoxLayout(left)
        side.setContentsMargins(0, 0, 0, 0)
        head = QHBoxLayout()
        head.addWidget(QLabel("Measured points"), 1)
        head.addWidget(self.open_btn)
        side.addLayout(head)
        side.addWidget(self.data, 1)
        side.addLayout(form)
        films = QHBoxLayout()
        films.addWidget(self.films_btn, 1)
        films.addWidget(self.no_films_btn)
        side.addLayout(films)

        self.plot = pg.PlotWidget()
        self.plot.setObjectName("isotherm_plot")
        self.plot.setMinimumSize(320, 220)
        pi = self.plot.getPlotItem()
        pi.showGrid(x=True, y=True, alpha=0.15)
        pi.setMenuEnabled(False)
        pi.setLogMode(x=True, y=False)
        self.table = QTableWidget(0, 3)
        self.table.setObjectName("isotherm_table")
        self.table.setHorizontalHeaderLabels(["", "Value", "Unit"])
        self.table.verticalHeader().hide()
        self.table.verticalHeader().setDefaultSectionSize(24)
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        right = QSplitter(Qt.Orientation.Vertical)
        right.addWidget(self.plot)
        right.addWidget(self.table)
        right.setSizes([330, 250])
        both = QSplitter(Qt.Orientation.Horizontal)
        both.addWidget(left)
        both.addWidget(right)
        both.setSizes([330, 650])

        self.status = QLabel(WHAT)
        self.status.setObjectName("isotherm_status")
        self.status.setWordWrap(True)
        self.copy_btn = QPushButton("Copy report")
        self.copy_btn.clicked.connect(lambda: QApplication.clipboard().setText(self.report()))
        self.save_btn = QPushButton("Save curve...")
        self.save_btn.setToolTip("The fitted line: concentration, surface tension and area per molecule (CSV)")
        self.save_btn.clicked.connect(self._save)
        close = QPushButton("Close")
        close.clicked.connect(self.close)
        bottom = QHBoxLayout()
        bottom.addWidget(self.copy_btn)
        bottom.addWidget(self.save_btn)
        bottom.addStretch(1)
        bottom.addWidget(close)
        lay = QVBoxLayout(self)
        lay.addWidget(both, 1)
        lay.addWidget(self.status)
        lay.addLayout(bottom)
        for b in (self.open_btn, self.films_btn, self.no_films_btn, self.copy_btn, self.save_btn, close):
            b.setAutoDefault(False)

        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(500)
        self._timer.timeout.connect(self.fit)
        self.data.textChanged.connect(self._later)
        self._clear()

    # ------------------------------------------------------------------ input
    def set_text(self, text: str) -> None:
        self.data.setPlainText(text)

    def _later(self, *_args) -> None:
        """Fit once the user pauses."""
        self._timer.start()

    def _open(self) -> None:
        path, _f = QFileDialog.getOpenFileName(self, "Open measured surface tensions", "", "Tables (*.csv *.tsv *.txt);;All files (*)")
        if path:
            self.set_text(Path(path).read_text(encoding="utf-8-sig", errors="replace"))

    def _add_films(self) -> None:
        folder = QFileDialog.getExistingDirectory(self, "A Film on water run with its report")
        if folder:
            self.add_folder(folder)

    def add_folder(self, folder: str) -> None:
        """A run's folder joins the films only when its report can be read, so that a wrong one does not stop the fit."""
        if folder in self.folders:
            return
        try:
            if not I.read_films([folder]):
                raise I.IsothermError(f"{Path(folder).name} is clean water: choose the run with the film")
        except (I.IsothermError, OSError, KeyError, TypeError, ValueError) as exc:
            self.status.setText(_sentence(str(exc)))
            return
        self.folders.append(folder)
        self.no_films_btn.setEnabled(True)
        self.fit()

    def _remove_films(self) -> None:
        self.folders.clear()
        self.no_films_btn.setEnabled(False)
        self.fit()

    # ------------------------------------------------------------------ the fit
    def fit(self) -> None:
        self._timer.stop()
        text = self.data.toPlainText()
        if not text.strip():
            self._clear()
            return
        if self._busy:                       # the text changed while a fit runs: fit again after it
            self._again = True
            return
        mass = None
        if self.mass.text().strip():
            try:
                mass = float(self.mass.text().replace(",", "."))
            except ValueError:
                self._clear("The molar mass is not a number.")
                return
        from . import workers

        self._busy = True

        def ended() -> bool:
            self._busy = False
            again, self._again = self._again, False
            if again:
                self.fit()
            return not again

        def done(result):
            if ended():
                self.use_result(*result)

        def failed(msg):
            if ended():
                self._clear(_sentence(msg.split(": ", 1)[-1].splitlines()[0]))

        workers.start(workers.FunctionWorker(work, text, self.unit.currentData(), mass, self.kind.currentData(), self.model.currentData(),
                                             self.kelvin.value(), self.plateau.currentData(), list(self.folders)),
                      self.parent() or self, on_done=done, on_failed=failed)

    def _clear(self, why: str = WHAT) -> None:
        self.fit_, self.films_ = None, []
        self.table.setRowCount(0)
        self.plot.getPlotItem().clear()
        self._axes()
        self.status.setText(why)
        for b in (self.copy_btn, self.save_btn):
            b.setEnabled(False)

    # ------------------------------------------------------------------ showing
    def use_result(self, fit: I.Fit, films: list[dict]) -> None:
        self.fit_, self.films_ = fit, films
        self.table.setRowCount(0)
        lines = list(I.rows(fit))
        for f in films:
            c = f["concentration_mM"]
            lines.append((f"Film {f['film']} ({f['area_A2']:.0f} Å², Π {f['pressure_mN_m']:.1f} mN/m) would need",
                          "denser than the fit allows" if c is None else f"{c:.3g}" + (" (above the CMC)" if f["beyond_cmc"] else ""),
                          "" if c is None else "mmol/L"))
        for line in lines:
            r = self.table.rowCount()
            self.table.insertRow(r)
            for k, cell in enumerate(line):
                item = QTableWidgetItem(cell)
                if k == 1:
                    item.setTextAlignment(int(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter))
                self.table.setItem(r, k, item)
        self.status.setText(f"{I.NAMES[fit.model]}, n = {fit.ions:g}: {fit.n_points} points, {fit.rms:.2f} mN/m around the line. ± is one standard error "
                            "from that scatter." + "".join(f" Note: {_sentence(n)}" for n in fit.notes))
        self._draw()
        for b in (self.copy_btn, self.save_btn):
            b.setEnabled(True)

    def _colors(self) -> tuple[str, str]:
        dark = self.palette().window().color().lightness() < 128
        return ("#e6e6e6", "#a8a8a8") if dark else ("#202020", "#606060")

    def _axes(self) -> None:
        fg, muted = self._colors()
        self.plot.setBackground(self.palette().base().color())
        pi = self.plot.getPlotItem()
        pi.setLabel("bottom", "Concentration (mmol/L)", color=muted)
        pi.setLabel("left", "Surface tension (mN/m)", color=muted)
        for side in ("left", "bottom"):
            pi.getAxis(side).enableAutoSIPrefix(False)
            pi.getAxis(side).setPen(muted)
            pi.getAxis(side).setTextPen(fg)

    def _draw(self) -> None:
        pg, pi, fit = self._pg, self.plot.getPlotItem(), self.fit_
        fg, muted = self._colors()
        pi.clear()
        self._axes()
        line = I.curve(fit)
        pi.addItem(pg.PlotDataItem([1e3 * c for c, _s, _a in line], [s for _c, s, _a in line], pen=pg.mkPen("#1f77b4", width=2.0)))
        pi.addItem(pg.PlotDataItem(1e3 * fit.data.c, fit.data.sigma, pen=None, symbol="o", symbolSize=8, symbolPen=pg.mkPen(fg),
                                   symbolBrush=None))
        if fit.cmc:
            pi.addItem(pg.InfiniteLine(math.log10(1e3 * fit.cmc), angle=90, pen=pg.mkPen(muted, style=Qt.PenStyle.DashLine), label="CMC",
                                       labelOpts={"position": 0.92, "color": muted, "movable": False}))
        placed = [f for f in self.films_ if f["concentration_mM"] is not None]
        if placed:
            pi.addItem(pg.PlotDataItem([f["concentration_mM"] for f in placed], [fit.sigma0 - f["pressure_mN_m"] for f in placed], pen=None,
                                       symbol="d", symbolSize=12, symbolPen=pg.mkPen(fg), symbolBrush=pg.mkBrush("#d95f02")))
        lo, hi = math.log10(1e3 * line[0][0]), math.log10(1e3 * line[-1][0])
        pi.getAxis("bottom").setTicks(ticks(lo, hi))
        pi.enableAutoRange()

    def report(self) -> str:
        return "" if self.fit_ is None else I.format_report(self.fit_, self.films_)

    def _save(self) -> None:
        path, _f = QFileDialog.getSaveFileName(self, "Save curve", "isotherm.csv", "CSV (*.csv)")
        if path and self.fit_ is not None:
            with open(path, "w", newline="", encoding="utf-8") as fh:
                w = csv.writer(fh)
                w.writerow(["c_mol_L", "sigma_mN_m", "area_per_molecule_A2"])
                w.writerows([f"{c:.6g}", f"{s:.4f}", f"{a:.4f}"] for c, s, a in I.curve(self.fit_))


def ticks(lo: float, hi: float) -> list[list[tuple[float, str]]]:
    """Labelled ticks at 1, 2, 5 (over four decades: 1) and plain ones at the other digits, for an axis of log10 values."""
    decades = range(math.floor(lo) - 1, math.ceil(hi) + 2)
    named = (1, 2, 5) if hi - lo < 4 else (1,)
    return [[(d + math.log10(k), _plain(k * 10.0**d)) for d in decades for k in named],
            [(d + math.log10(k), "") for d in decades for k in range(2, 10) if k not in named]]


def _plain(v: float) -> str:
    return f"{v:.12f}".rstrip("0").rstrip(".") if v < 1 else f"{v:.0f}"


def _sentence(text: str) -> str:
    text = text.strip()
    return text[:1].upper() + text[1:] + ("" if text.endswith((".", "?", "!")) else ".")


def show_for(win) -> IsothermDialog:
    """The window's one dialog."""
    dlg = getattr(win, "_isotherm_dialog", None)
    if dlg is None:
        dlg = win._isotherm_dialog = IsothermDialog(win)
    dlg.show()
    dlg.raise_()
    dlg.activateWindow()
    return dlg
