"""Simulate > Runs > Structure... (``md.liquid_structure``, MD-STRUCT-1): how the selected run's liquid and its surface are built, as three
plots and the report. Reads the frames the run saved; no new MD."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QApplication,
    QDialog,
    QDoubleSpinBox,
    QHBoxLayout,
    QLabel,
    QProgressBar,
    QPushButton,
    QSpinBox,
    QSplitter,
    QTabWidget,
    QTextBrowser,
    QVBoxLayout,
)

from ..md import liquid_structure as L
from .collapsible import tab_chain


class LiquidStructureDialog(QDialog):
    """Modeless. ``open_folder(folder)`` shows its saved result, or reads the frames; ``use_result(r)`` shows one."""

    ticked = Signal(int, int)

    def __init__(self, parent=None):
        super().__init__(parent)
        import pyqtgraph as pg

        self._pg = pg
        self.setObjectName("liquidStructureDialog")
        self.setWindowTitle("Structure of a simulated liquid")
        self.resize(960, 620)
        self.folder: Path | None = None
        self.result: dict | None = None
        self.running = False
        self._stop = False
        self.title = QLabel("")
        self.title.setObjectName("structure_title")
        self.title.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.tabs = QTabWidget()
        self.tabs.setObjectName("structure_tabs")
        self.plots = {}
        for key, label in (("rdf", "Neighbours"), ("torsions", "Shape"), ("surface", "Surface")):
            w = pg.PlotWidget()
            w.setObjectName(f"structure_{key}")
            pi = w.getPlotItem()
            pi.showGrid(x=True, y=True, alpha=0.15)
            pi.setMenuEnabled(False)
            pi.addLegend(offset=(10, 10) if key == "torsions" else (-10, 10))
            w.setBackground(self.palette().base().color())      # not pyqtgraph's black while the plot is empty
            self.plots[key] = w
            self.tabs.addTab(w, label)
        self.report = QTextBrowser()
        self.report.setObjectName("structure_report")
        split = QSplitter(Qt.Orientation.Horizontal)
        split.addWidget(self.tabs)
        split.addWidget(self.report)
        split.setSizes([480, 480])
        self.frames = QSpinBox()
        self.frames.setObjectName("structure_frames")
        self.frames.setRange(5, 5000)
        self.frames.setValue(L.MAX_FRAMES)
        self.frames.setToolTip("At most this many frames, spread over the production")
        self.r_max = QDoubleSpinBox()
        self.r_max.setObjectName("structure_r_max")
        self.r_max.setRange(5.0, 30.0)
        self.r_max.setDecimals(0)
        self.r_max.setSuffix(" Å")
        self.r_max.setValue(L.R_MAX)
        self.r_max.setToolTip("How far the pair distributions g(r) go. The same as --r-max on the command line")
        self.go_btn = QPushButton("Read the frames")
        self.go_btn.setToolTip("Read the run's saved frames and work out the neighbours, the chain shapes and the surface (a minute or two)")
        self.go_btn.setObjectName("structure_go")
        self.go_btn.clicked.connect(self._go)
        self.bar = QProgressBar()
        self.bar.setTextVisible(False)
        self.bar.hide()
        self.copy_btn = QPushButton("Copy report")
        self.copy_btn.clicked.connect(self._copy)
        row = QHBoxLayout()
        row.addWidget(QLabel("Frames"))
        row.addWidget(self.frames)
        row.addWidget(QLabel("g(r) out to"))
        row.addWidget(self.r_max)
        row.addWidget(self.go_btn)
        row.addWidget(self.bar, 1)
        row.addStretch(0)
        row.addWidget(self.copy_btn)
        lay = QVBoxLayout(self)
        lay.addWidget(self.title)
        lay.addWidget(split, 1)
        lay.addLayout(row)
        tab_chain(self.frames, self.r_max, self.go_btn)
        self.ticked.connect(self._tick)
        self._buttons()

    # ------------------------------------------------------------------ the job
    def open_folder(self, folder) -> None:
        """The folder's saved result if its frames have not grown since, else read them now."""
        if self.running:
            return
        self.folder = Path(folder)
        old = L.saved(self.folder)
        if old is not None:
            self.use_result(old)
        else:
            self.run()

    def run(self) -> bool:
        if self.running or self.folder is None:
            return False
        from . import workers

        folder, most, r_max = self.folder, self.frames.value(), float(self.r_max.value())
        self.running, self._stop = True, False
        self.title.setText(f"Reading {folder.name}...")
        self.bar.setRange(0, 0)
        self.bar.show()
        self._buttons()

        def work():
            r = L.analyze(folder, max_frames=most, r_max=r_max, progress=self.ticked.emit, should_stop=lambda: self._stop)
            L.write_report(folder, r)
            return r

        workers.start(workers.FunctionWorker(work), self.parent() or self, on_done=self._done, on_failed=self._failed)
        return True

    def _go(self) -> None:
        if self.running:
            self._stop = True
        else:
            self.run()

    def _tick(self, i: int, n: int) -> None:
        self.bar.setRange(0, max(1, n))
        self.bar.setValue(i)

    def _ended(self) -> None:
        self.running = False
        self.bar.hide()
        self._buttons()

    def _done(self, r: dict) -> None:
        self._ended()
        self.use_result(r)

    def _failed(self, message: str) -> None:
        self._ended()
        self.title.setText("Stopped." if self._stop else str(message).split(": ", 1)[-1].strip().splitlines()[0])

    def _buttons(self) -> None:
        self.go_btn.setText("Stop" if self.running else "Read the frames")
        self.go_btn.setEnabled(self.folder is not None)
        self.copy_btn.setEnabled(self.result is not None)

    # ------------------------------------------------------------------ the result
    def use_result(self, r: dict) -> None:
        self.result = r
        self.title.setText(f"{r['name']} at {r['temperature_K']:g} K: {r['frames']} frames, {r['molecules']} molecules")
        self.report.setMarkdown(L.format_report(r))
        c = r["curves"]
        plot = self._clear("rdf", "Distance (Å)", "g(r)")
        for i, (name, g) in enumerate(c["g"].items()):
            plot.plot(c["r_A"], g, pen=self._pen(i), name="molecules' centres" if name == "centre" else name.replace("-", "..."))
        plot.addItem(self._pg.InfiniteLine(pos=1.0, angle=0, pen=self._pg.mkPen(150, 150, 150, style=Qt.PenStyle.DotLine)))
        plot = self._clear("torsions", "Torsion |φ| (°)", "Share per 5° (%)")
        for i, (name, share) in enumerate(c["torsions"].items()):
            plot.plot(c["phi_deg"], [100 * s for s in share], pen=self._pen(i), name=name)
        plot = self._clear("surface", "", "Of the area (%)")
        rows = r["surface"]["groups"]
        x = list(range(len(rows)))
        plot.addItem(self._pg.BarGraphItem(x=[v - 0.2 for v in x], height=[100 * g["share"] for g in rows], width=0.36, brush=self._color(0),
                                           name="the vapour sees"))
        plot.addItem(self._pg.BarGraphItem(x=[v + 0.2 for v in x], height=[100 * g["in_a_cut"] for g in rows], width=0.36, brush=self._color(1),
                                           name="a cut through the middle"))
        plot.getAxis("bottom").setTicks([[(v, g["group"]) for v, g in zip(x, rows, strict=True)]])
        plot.setYRange(0, max(100 * max(g["share"], g["in_a_cut"]) for g in rows) * 1.35, padding=0)
        self._buttons()

    def _clear(self, key: str, bottom: str, left: str):
        dark = self.palette().window().color().lightness() < 128
        fg, muted = ("#e6e6e6", "#a8a8a8") if dark else ("#202020", "#606060")
        self.plots[key].setBackground(self.palette().base().color())
        pi = self.plots[key].getPlotItem()
        pi.clear()
        pi.legend.setLabelTextColor(fg)
        for side, text in (("bottom", bottom), ("left", left)):
            pi.setLabel(side, text, color=muted)
            pi.getAxis(side).enableAutoSIPrefix(False)
            pi.getAxis(side).setPen(muted)
            pi.getAxis(side).setTextPen(fg)
        return pi

    def _color(self, i: int):
        return self._pg.mkColor(("#2f7ed8", "#e07b39", "#2a9d6f", "#8e5bc0", "#c2455d", "#7a7a7a")[i % 6])

    def _pen(self, i: int):
        style = (Qt.PenStyle.SolidLine, Qt.PenStyle.DashLine, Qt.PenStyle.DashDotLine)[i // 6 % 3]
        return self._pg.mkPen(self._color(i), width=2, style=style)

    def _copy(self) -> None:
        if self.result is not None:
            QApplication.clipboard().setText(L.format_report(self.result))

    def closeEvent(self, event) -> None:  # noqa: N802 - Qt's name
        self._stop = True
        super().closeEvent(event)
