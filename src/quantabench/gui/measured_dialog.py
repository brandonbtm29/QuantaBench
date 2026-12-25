"""Tools > Measured properties... (``chem.measured``, DATA-1): what journal articles (NIST's ThermoML Archive) and
handbooks have for the selected molecule, or for a typed SMILES, name or CAS RN: one value per property at a
temperature from each, the sources behind it and a plot of every measured point against the temperature. The archive is
asked on a worker thread; its answers are cached."""

from __future__ import annotations

import threading

from PySide6.QtCore import Qt, QTimer
from PySide6.QtGui import QColor, QPalette
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QCheckBox,
    QDialog,
    QDoubleSpinBox,
    QFileDialog,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QPushButton,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..chem import measured as M
from ..chem import thermoml as T
from .plot_panel import _DARK, _LIGHT

#: colours of the articles in the plot (then they repeat)
SERIES = ("#2a78d6", "#eb6834", "#2f9e6e", "#b0489c", "#c79a1e", "#5b5bd6", "#1f9fb4", "#d1495b")
SYMBOLS = ("o", "s", "t", "d", "p", "h", "star", "t1")
ROOM_K = 298.15


def fetch(text: str, keys, stop: threading.Event | None = None, tick=None) -> M.Answer:
    """The worker thread's job."""
    return M.look_up(text, keys, progress=tick, should_stop=stop.is_set if stop else None)


class MeasuredDialog(QDialog):
    """Modeless. ``look_up(text)`` asks; ``use_answer(answer)`` shows what came back."""

    def __init__(self, parent=None):
        super().__init__(parent)
        import pyqtgraph as pg

        self._pg = pg
        self.setObjectName("measuredDialog")
        self.setWindowTitle("Measured properties")
        self.resize(900, 620)
        self.answer: M.Answer | None = None
        self.rows: list[M.Row] = []
        self._keys = list(T.DEFAULT_KEYS)
        self._stop: threading.Event | None = None
        self._ticks = (0, 0)

        self.compound = QLineEdit()
        self.compound.setObjectName("measured_compound")
        self.compound.setPlaceholderText("SMILES, name or CAS RN, e.g. perfluorohexane or 355-42-0")
        self.go = QPushButton("Look up")
        self.go.setDefault(True)
        self.temperature = QDoubleSpinBox()
        self.temperature.setRange(10.0, 2000.0)
        self.temperature.setDecimals(2)
        self.temperature.setSuffix(" K")
        self.temperature.setValue(ROOM_K)
        self.temperature.setKeyboardTracking(False)
        self.temperature.setToolTip("The table gives each property at this temperature, from the points measured near it")
        self.every = QCheckBox("All properties")
        self.every.setToolTip("Also heat capacity, thermal conductivity, refractive index, boiling and critical "
                              "points, ... (more requests). Off: " +
                              ", ".join(T.PROPERTIES[k].words for k in T.DEFAULT_KEYS))
        top = QHBoxLayout()
        top.addWidget(QLabel("Compound"))
        top.addWidget(self.compound, 1)
        top.addWidget(QLabel("at"))
        top.addWidget(self.temperature)
        top.addWidget(self.every)
        top.addWidget(self.go)
        self.status = QLabel("Densities, surface tensions, heats of vaporization and more, from the journal articles in "
                             "NIST's ThermoML Archive (2003 to 2019) and from handbooks.")
        self.status.setObjectName("measured_status")
        self.status.setWordWrap(True)

        self.table = _table(["Property", "Unit", "Articles", "±", "No.", "Handbooks", "±", "No.", "Note"], stretch=8)
        self.table.setObjectName("measured_table")
        self.table.itemSelectionChanged.connect(self._show_property)
        self.sources = _table(["Source", "Value", "±", "Points", "Sample", "Method"], stretch=5)
        self.sources.setObjectName("measured_sources")
        self.sources.setToolTip("Double-click an article to open it by its DOI")
        self.sources.itemDoubleClicked.connect(self._open_article)
        self.plot = pg.PlotWidget()
        self.plot.setObjectName("measured_plot")
        self.plot.setMinimumSize(280, 200)
        self.plot.getPlotItem().showGrid(x=True, y=True, alpha=0.15)
        self.plot.getPlotItem().setMenuEnabled(False)
        lower = QSplitter(Qt.Orientation.Horizontal)
        lower.addWidget(self.sources)
        lower.addWidget(self.plot)
        lower.setSizes([480, 400])
        both = QSplitter(Qt.Orientation.Vertical)
        both.addWidget(self.table)
        both.addWidget(lower)
        both.setSizes([210, 330])

        self.copy_btn = QPushButton("Copy table")
        self.copy_btn.clicked.connect(self.copy_table)
        self.export_btn = QPushButton("Export values...")
        self.export_btn.setToolTip("Every value measured in the articles, with its temperature, uncertainty, sample and "
                                   "article (CSV)")
        self.export_btn.clicked.connect(self._export)
        close = QPushButton("Close")
        close.clicked.connect(self.close)
        bottom = QHBoxLayout()
        bottom.addWidget(self.copy_btn)
        bottom.addWidget(self.export_btn)
        bottom.addStretch(1)
        bottom.addWidget(close)
        lay = QVBoxLayout(self)
        lay.addLayout(top)
        lay.addWidget(self.status)
        lay.addWidget(both, 1)
        lay.addLayout(bottom)

        self.go.clicked.connect(self._go)
        self.compound.returnPressed.connect(self._go)
        self.temperature.valueChanged.connect(self.refill)
        self._timer = QTimer(self)                       # the worker counts articles; the GUI thread shows the count
        self._timer.setInterval(200)
        self._timer.timeout.connect(self._tick)
        self._apply_theme()
        self._enable()

    # ------------------------------------------------------------------ asking
    def _go(self) -> None:
        if self._stop is not None:                       # the button says Stop while it reads
            self._stop.set()
            return
        self.look_up(self.compound.text())

    def look_up(self, text: str) -> None:
        text = str(text or "").strip()
        if not text or self._stop is not None:
            return
        from . import workers

        self.compound.setText(text)
        self._keys = list(T.PROPERTIES) if self.every.isChecked() else list(T.DEFAULT_KEYS)
        stop = self._stop = threading.Event()
        self._ticks = (0, 0)
        self.go.setText("Stop")
        self.status.setText(f"Asking the ThermoML Archive about {text} ...")
        self._timer.start()

        def tick(i, n):
            self._ticks = (i, n)

        def ended():
            self._stop = None
            self._timer.stop()
            self.go.setText("Look up")

        def done(answer):
            ended()
            self.use_answer(answer, stopped=stop.is_set())

        def failed(msg):
            ended()
            self.status.setText(f"Could not look up {text}: {msg.split(': ', 1)[-1]}")

        # owned by the main window, whose close waits for its worker threads
        workers.start(workers.FunctionWorker(fetch, text, tuple(self._keys), stop=stop, tick=tick), self.parent() or self,
                      on_done=done, on_failed=failed)

    def _tick(self) -> None:
        i, n = self._ticks
        if n:
            self.status.setText(f"Reading article {min(i + 1, n)} of {n} ...")

    # ------------------------------------------------------------------ showing
    def use_answer(self, ans: M.Answer, stopped: bool = False) -> None:
        self.answer = ans
        ids = [ans.inchikey, *([f"CAS {ans.cas}"] if ans.cas and ans.cas != ans.query else [])]
        n = len(ans.result.records)
        text = f"{ans.query}  ({', '.join(ids)}): " + (
            f"{n} values from {ans.result.articles} articles." if n else "no article has these for the pure compound.")
        notes = (["stopped before every article was read"] if stopped else []) + ans.all_notes()
        self.status.setText(text + (" Note: " + "; ".join(notes) + "." if notes else ""))
        self.refill()

    def refill(self, *_args) -> None:
        """The table at the temperature of the field."""
        keep = self.current_key()
        self.rows = M.rows(self.answer, self._keys, self.temperature.value()) if self.answer else []
        self.table.setRowCount(0)
        shown = {r.key for r in self.rows}
        for r in self.rows:
            cells = [r.prop.label, r.prop.unit]
            for e in (r.articles, r.handbooks or r.databases):
                cells += ["", "", ""] if e is None else [T.shown(e.value, r.prop), "" if e.error is None else T.shown(e.error, r.prop),
                                                         str(len(e.sources))]
            said = [f"articles: {r.articles.derived}"] if r.articles and r.articles.derived else []
            if r.databases and not r.handbooks:
                said.append("from PubChem's records" + (f": {r.databases.derived}" if r.databases.derived else ""))
            self._add([*cells, "; ".join(said)], r.key)
        for k in self._keys if self.answer else ():      # measured, but not near this temperature
            ts = [m.temperature_K for m in self.answer.records if m.property == k and m.temperature_K is not None]
            if k not in shown and ts:
                self._add([T.PROPERTIES[k].label, T.PROPERTIES[k].unit, "", "", "", "", "", "",
                           f"measured from {min(ts):.1f} to {max(ts):.1f} K"], k)
        for i in range(self.table.rowCount()):
            if self.table.item(i, 0).data(Qt.ItemDataRole.UserRole) == keep:
                self.table.selectRow(i)
                break
        else:
            if self.table.rowCount():
                self.table.selectRow(0)
        self._show_property()
        self._enable()

    def _add(self, cells: list[str], key: str) -> None:
        r = self.table.rowCount()
        self.table.insertRow(r)
        for c, text in enumerate(cells):
            item = QTableWidgetItem(text)
            item.setData(Qt.ItemDataRole.UserRole, key)
            if 2 <= c <= 7:
                item.setTextAlignment(int(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter))
            self.table.setItem(r, c, item)

    def current_key(self) -> str:
        items = self.table.selectedItems()
        return str(items[0].data(Qt.ItemDataRole.UserRole)) if items else ""

    def _show_property(self) -> None:
        """The selected property's articles and points."""
        key = self.current_key()
        self.sources.setRowCount(0)
        pi = self.plot.getPlotItem()
        pi.clear()
        if not key or self.answer is None:
            return
        prop, records = T.PROPERTIES[key], self.answer.records
        row = next((r for r in self.rows if r.key == key), None)
        est, books = (row.articles, row.handbooks or row.databases) if row else (None, None)
        plotted = key if any(r.property == key and r.temperature_K is not None for r in records) else \
            T.DERIVED.get(key, key)                      # a derived value: the points it was worked out from
        by_doi: dict[str, list[T.Measurement]] = {}
        for m in records:
            if m.property == plotted and m.temperature_K is not None and T.is_ambient(m):
                by_doi.setdefault(m.doi, []).append(m)
        color = {doi: SERIES[i % len(SERIES)] for i, doi in enumerate(by_doi)}
        for s in [*(est.sources if est else ()), *(books.sources if books else ())]:
            r = self.sources.rowCount()
            self.sources.insertRow(r)
            cells = [s.source, T.shown(s.value, prop), "" if s.uncertainty is None else T.shown(s.uncertainty, prop),
                     str(s.points) if s.points else "", s.purity, s.method if s.doi or s.method else "handbook"]
            for c, text in enumerate(cells):
                item = QTableWidgetItem(text)
                item.setData(Qt.ItemDataRole.UserRole, s.doi)
                item.setToolTip(f"doi:{s.doi}" if c == 0 and s.doi else text)
                if c == 0 and s.doi in color:            # the article's colour in the plot
                    item.setData(Qt.ItemDataRole.DecorationRole, QColor(color[s.doi]))
                self.sources.setItem(r, c, item)
        self._draw(T.PROPERTIES[plotted], by_doi, est if plotted == key else None, books if plotted == key else None)

    def _draw(self, prop: T.Property, by_doi: dict[str, list[T.Measurement]], est: T.Estimate | None,
              books: T.Estimate | None) -> None:
        pg, pi = self._pg, self.plot.getPlotItem()
        col = self._colors()
        for i, ms in enumerate(by_doi.values()):
            pi.addItem(pg.ScatterPlotItem(
                [m.temperature_K for m in ms], [m.value for m in ms], size=7, pxMode=True, pen=None,
                brush=pg.mkBrush(SERIES[i % len(SERIES)]), symbol=SYMBOLS[i % len(SYMBOLS)], hoverable=True, hoverSize=10,
                tip=lambda x, y, data, src=ms[0].source: f"{src}\n{x:.2f} K: {y:.{prop.digits}f} {prop.unit}"))
        if est is not None and est.temperature_K is not None:
            err = pg.ErrorBarItem(x=_arr([est.temperature_K]), y=_arr([est.value]), height=2 * (est.error or 0.0),
                                  beam=0.0, pen=pg.mkPen(col["fg"], width=1.5))
            pi.addItem(err)
            pi.addItem(pg.ScatterPlotItem([est.temperature_K], [est.value], size=13, pxMode=True, brush=None,
                                          pen=pg.mkPen(col["fg"], width=2.0)))
        if books is not None and books.temperature_K is not None:      # the handbooks' value: a hollow square
            pi.addItem(pg.ScatterPlotItem([books.temperature_K], [books.value], size=13, pxMode=True, brush=None, symbol="s",
                                          pen=pg.mkPen(col["muted"], width=2.0)))
        pi.setLogMode(False, False)
        pi.setLabel("bottom", "Temperature (K)", color=col["muted"])
        pi.setLabel("left", prop.label + (f" ({prop.unit})" if prop.unit else ""), color=col["muted"])
        pi.getAxis("left").enableAutoSIPrefix(False)
        pi.getAxis("bottom").enableAutoSIPrefix(False)
        pi.enableAutoRange()

    # ------------------------------------------------------------------ actions
    def _open_article(self, item) -> None:
        doi = item.data(Qt.ItemDataRole.UserRole)
        if doi:
            from .. import doi as D
            from .lookup_menu import open_url

            open_url(D.url(doi))

    def table_text(self) -> str:
        """The table as tab-separated text."""
        t = self.table
        head = [t.horizontalHeaderItem(c).text() for c in range(t.columnCount())]
        return "\n".join("\t".join(x) for x in [head, *([t.item(r, c).text() for c in range(t.columnCount())]
                                                       for r in range(t.rowCount()))])

    def copy_table(self) -> None:
        QApplication.clipboard().setText(self.table_text())

    def _export(self) -> None:
        name, _f = QFileDialog.getSaveFileName(self, "Export the measured values", "measured.csv", "CSV (*.csv)")
        if name and self.answer is not None:
            self.status.setText(f"Wrote {len(self.answer.records)} values to {T.write_csv(name, self.answer.records)}")

    def _enable(self) -> None:
        self.copy_btn.setEnabled(self.table.rowCount() > 0)
        self.export_btn.setEnabled(self.answer is not None and bool(self.answer.records))

    # ------------------------------------------------------------------ looks
    def _colors(self) -> dict:
        return _DARK if self.palette().color(QPalette.ColorRole.Window).lightness() < 128 else _LIGHT

    def _apply_theme(self) -> None:
        col = self._colors()
        self.plot.setBackground(col["bg"])
        for side in ("left", "bottom"):
            ax = self.plot.getPlotItem().getAxis(side)
            ax.setPen(col["muted"])
            ax.setTextPen(col["muted"])

    def changeEvent(self, event) -> None:
        super().changeEvent(event)
        if event.type() == event.Type.PaletteChange and hasattr(self, "_timer"):
            self._apply_theme()

    def closeEvent(self, event) -> None:
        if self._stop is not None:
            self._stop.set()
        super().closeEvent(event)


def _arr(xs):
    import numpy as np

    return np.asarray(xs, float)


def _table(titles: list[str], stretch: int) -> QTableWidget:
    t = QTableWidget(0, len(titles))
    t.setHorizontalHeaderLabels(titles)
    t.verticalHeader().hide()
    t.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
    t.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
    t.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
    t.setWordWrap(False)
    h = t.horizontalHeader()
    h.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
    h.setSectionResizeMode(stretch, QHeaderView.ResizeMode.Stretch)
    return t


def show_for(win, text: str = "", ask: bool = True) -> QWidget:
    """The window's one dialog, asked about ``text`` (else about the selected molecule's SMILES, not asked yet)."""
    dlg = getattr(win, "_measured_dialog", None)
    if dlg is None:
        dlg = win._measured_dialog = MeasuredDialog(win)
    if text:
        dlg.compound.setText(text)
    dlg.show()
    dlg.raise_()
    dlg.activateWindow()
    if text and ask:
        dlg.look_up(text)
    return dlg
