"""Simulate > Runs > Compare repeats... and Tools > Compare MD repeats... (``md.repeats``, MD-REPEATS-1): the runs of the same
liquid side by side as a table, with a flag where two of them differ too much, and two small plots (σ and the density of each run)."""

from __future__ import annotations

import html
from collections.abc import Iterable
from pathlib import Path

from PySide6.QtCore import Qt, QTimer, Signal
from PySide6.QtGui import QBrush, QColor, QFont
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QComboBox,
    QDialog,
    QFileDialog,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QProgressBar,
    QPushButton,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QTextBrowser,
    QVBoxLayout,
    QWidget,
)

from ..md import repeats as R

FOLDER = Qt.ItemDataRole.UserRole
GROUP = Qt.ItemDataRole.UserRole + 1
ACTION = "tools.compare_repeats"
WARN, FINE, CALM = "#c8641e", "#2a8a5c", "#2f7ed8"
TIP = ("Do the repeats of a liquid agree? The runs of the same liquid side by side, with a flag where their densities or surface "
       "tensions differ too much, where another isomer was built, or where a torsion ended in different states "
       "(quantabench-cli md compare)")


class RepeatsDialog(QDialog):
    """Modeless. ``set_runs(folders, selected)`` lists the liquid slabs and ticks ``selected`` with its repeats; every tick reads
    the ticked runs again on a worker thread (what their structure files said is kept while the window lives)."""

    ticked_progress = Signal(int, int)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("repeatsDialog")
        self.setWindowTitle("Compare repeats")
        self.resize(1180, 800)
        self.result: dict | None = None
        self.running = False
        self._again = False
        self._stop = False
        self._runs: dict[str, R.Run] = {}
        self._cache = R.Cache()
        self._shown: int | None = None

        self.liquid_box = QComboBox()
        self.liquid_box.setObjectName("repeats_liquid")
        self.liquid_box.setToolTip("Tick every run of one liquid")
        self.liquid_box.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.liquid_box.setMinimumContentsLength(18)
        self.liquid_box.activated.connect(lambda _i: self._pick_liquid())
        self.list = QListWidget()
        self.list.setObjectName("repeats_runs")
        self.list.itemChanged.connect(lambda _i: self._changed())
        self.all_btn = QPushButton("All")
        self.all_btn.setToolTip("Tick every run: each liquid's repeats are compared among themselves")
        self.all_btn.clicked.connect(lambda _c=False: self.tick(self._runs))
        self.none_btn = QPushButton("None")
        self.none_btn.clicked.connect(lambda _c=False: self.tick(()))
        self.add_btn = QPushButton("Add folder...")
        self.add_btn.setToolTip("A run folder, or a folder that holds runs (a campaign's)")
        self.add_btn.clicked.connect(lambda _c=False: self._add())
        lrow = QHBoxLayout()
        for b in (self.all_btn, self.none_btn, self.add_btn):
            lrow.addWidget(b)
        left = QWidget()
        ll = QVBoxLayout(left)
        ll.setContentsMargins(0, 0, 0, 0)
        ll.addWidget(QLabel("Liquid"))
        ll.addWidget(self.liquid_box)
        ll.addWidget(QLabel("Runs to compare"))
        ll.addWidget(self.list, 1)
        ll.addLayout(lrow)

        self.verdict = QLabel("")
        self.verdict.setObjectName("repeats_verdict")
        self.verdict.setWordWrap(True)
        self.verdict.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.table = QTableWidget(0, len(R.COLUMNS))
        self.table.setObjectName("repeats_table")
        self.table.setHorizontalHeaderLabels(list(R.COLUMNS))
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.table.verticalHeader().hide()
        self.table.setWordWrap(False)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.horizontalHeader().moveSection(len(R.COLUMNS) - 1, 1)       # the flags beside the run's name: seen without scrolling
        self.table.currentCellChanged.connect(lambda row, _c, _pr, _pc: self._on_row(row))
        self.notes = QTextBrowser()
        self.notes.setObjectName("repeats_notes")
        self.plots: dict[str, object] = {}
        self._pg = None
        plots = QWidget()
        pl = QHBoxLayout(plots)
        pl.setContentsMargins(0, 0, 0, 0)
        try:
            import pyqtgraph as pg

            self._pg = pg
            for key in ("sigma", "density"):
                w = pg.PlotWidget()
                w.setObjectName(f"repeats_plot_{key}")
                w.setMinimumHeight(170)
                pi = w.getPlotItem()
                pi.showGrid(x=False, y=True, alpha=0.15)
                pi.setMenuEnabled(False)
                pi.hideButtons()
                w.setMouseEnabled(x=False, y=False)
                self.plots[key] = w
                pl.addWidget(w, 1)
        except Exception as exc:  # noqa: BLE001 - no plots, the table works
            pl.addWidget(QLabel(f"No plots here ({type(exc).__name__}: {exc})"))
        right = QSplitter(Qt.Orientation.Vertical)
        right.setObjectName("repeats_right")
        for w in (self.table, plots, self.notes):
            right.addWidget(w)
        right.setSizes([300, 200, 220])
        top = QWidget()
        tl = QVBoxLayout(top)
        tl.setContentsMargins(0, 0, 0, 0)
        tl.addWidget(self.verdict)
        tl.addWidget(right, 1)
        split = QSplitter(Qt.Orientation.Horizontal)
        split.addWidget(left)
        split.addWidget(top)
        split.setSizes([260, 920])
        split.setStretchFactor(1, 1)

        self.bar = QProgressBar()
        self.bar.setTextVisible(False)
        self.bar.setMaximumWidth(220)
        self.bar.hide()
        self.state = QLabel("")
        self.state.setObjectName("repeats_state")
        self.copy_btn = QPushButton("Copy report")
        self.copy_btn.setToolTip("The comparison as Markdown, to paste into notes")
        self.copy_btn.clicked.connect(lambda _c=False: self.copy_report())
        self.save_btn = QPushButton("Save report...")
        self.save_btn.clicked.connect(lambda _c=False: self._save())
        close = QPushButton("Close")
        close.clicked.connect(self.close)
        bottom = QHBoxLayout()
        bottom.addWidget(self.bar)
        bottom.addWidget(self.state, 1)
        for b in (self.copy_btn, self.save_btn, close):
            bottom.addWidget(b)
        lay = QVBoxLayout(self)
        lay.addWidget(split, 1)
        lay.addLayout(bottom)
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.setInterval(150)
        self._timer.timeout.connect(self.refresh)
        self.ticked_progress.connect(self._tick)
        self._show(None)

    # ------------------------------------------------------------------ the runs
    def set_runs(self, folders: Iterable[str | Path], selected: str | Path | None = None) -> None:
        """List the liquid slabs among ``folders``; tick ``selected`` and its repeats, or every run when none is selected."""
        self.list.blockSignals(True)
        self.list.clear()
        self._runs.clear()
        self.list.blockSignals(False)
        self.add_runs(folders)
        me = self._runs.get(str(selected)) if selected else None
        self.tick(list(self._runs) if me is None else [k for k, r in self._runs.items() if r.group == me.group])

    def add_runs(self, folders: Iterable[str | Path]) -> int:
        n = 0
        self.list.blockSignals(True)
        for d in folders:
            key = str(d)
            if key in self._runs:
                continue
            try:
                r = R.read(d, structure=False)
            except R.RepeatsError:                       # another kind of run
                continue
            self._runs[key] = r
            it = QListWidgetItem(r.name + ("" if r.finished else " (not finished)"))
            it.setData(FOLDER, key)
            it.setToolTip(f"{r.liquid}, {r.forcefield}\n{key}")
            it.setFlags(it.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            it.setCheckState(Qt.CheckState.Unchecked)
            self.list.addItem(it)
            n += 1
        self.list.blockSignals(False)
        self._fill_liquids()
        return n

    def _fill_liquids(self) -> None:
        groups: dict[tuple, list[R.Run]] = {}
        for r in self._runs.values():
            groups.setdefault(r.group, []).append(r)
        self.liquid_box.blockSignals(True)
        self.liquid_box.clear()
        self.liquid_box.addItem("Choose a liquid...", None)
        for key, rs in sorted(groups.items(), key=lambda kv: kv[1][0].liquid.lower()):
            box = f", {rs[0].n_molecules} molecules" if sum(g[0] == key[0] for g in groups) > 1 else ""
            self.liquid_box.addItem(f"{rs[0].liquid}{box} ({len(rs)} run" + ("s)" if len(rs) != 1 else ")"), key)
        self.liquid_box.blockSignals(False)

    def _pick_liquid(self) -> None:
        key = self.liquid_box.currentData()
        if key is not None:
            self.tick([k for k, r in self._runs.items() if r.group == key])

    def _items(self) -> list[QListWidgetItem]:
        return [self.list.item(i) for i in range(self.list.count())]

    def ticked(self) -> list[str]:
        return [it.data(FOLDER) for it in self._items() if it.checkState() == Qt.CheckState.Checked]

    def tick(self, folders: Iterable[str]) -> None:
        want = {str(f) for f in folders}
        self.list.blockSignals(True)
        for it in self._items():
            it.setCheckState(Qt.CheckState.Checked if it.data(FOLDER) in want else Qt.CheckState.Unchecked)
        self.list.blockSignals(False)
        self.refresh()

    def _add(self) -> None:
        d = QFileDialog.getExistingDirectory(self, "A run folder, or a folder that holds runs")
        if d:
            self.add_folder(d)

    def add_folder(self, folder: str | Path) -> int:
        """List the runs in ``folder`` and tick the new ones; returns how many were new."""
        found = [str(p) for p in R.find_runs([folder])]
        new = [p for p in found if p not in self._runs]
        self.add_runs(new)
        new = [p for p in new if p in self._runs]
        self.tick([*self.ticked(), *new])
        if not new:
            self.state.setText("No new liquid slab in that folder.")
        return len(new)

    # ------------------------------------------------------------------ the job
    def _changed(self) -> None:
        self.liquid_box.setCurrentIndex(0)
        self._timer.start()

    def refresh(self) -> bool:
        """Compare the ticked runs (on a worker thread); a change while it reads starts it once more afterwards."""
        self._timer.stop()
        if self.running:
            self._again = True
            return False
        folders = self.ticked()
        if not folders:
            self._show(None)
            return False
        from . import workers

        self.running, self._again, self._stop = True, False, False
        self.state.setText(f"Reading {len(folders)} run" + ("s..." if len(folders) != 1 else "..."))
        self.bar.setRange(0, 0)
        self.bar.show()
        cache = self._cache

        def work():
            return R.compare(folders, cache=cache, progress=self.ticked_progress.emit, should_stop=lambda: self._stop)

        workers.start(workers.FunctionWorker(work), self, on_done=self._done, on_failed=self._failed)
        return True

    def _tick(self, i: int, n: int) -> None:
        self.bar.setRange(0, max(1, n))
        self.bar.setValue(i)

    def _ended(self) -> bool:
        self.running = False
        self.bar.hide()
        if self._again and not self._stop:
            self.refresh()
            return True
        return False

    def _done(self, c: dict) -> None:
        if not self._ended():
            self.state.setText("")
            self._show(c)

    def _failed(self, message: str) -> None:
        if not self._ended():
            self.state.setText("Stopped." if self._stop else str(message).split(": ", 1)[-1].strip().splitlines()[0])

    # ------------------------------------------------------------------ the result
    def _show(self, c: dict | None) -> None:
        self.result = c
        self.table.blockSignals(True)
        self.table.setRowCount(0)
        self.table.blockSignals(False)
        self._shown = None
        for b in (self.copy_btn, self.save_btn):
            b.setEnabled(c is not None)
        if c is None:
            self.verdict.setText("Tick two or more runs of a liquid, or choose a liquid. Runs are repeats when they share the molecule, "
                                 "the force field, the temperature and the box.")
            self.notes.setMarkdown("")
            self._plot(None)
            return
        flagged = [g for g in c["groups"] if g["flags"]]
        pairs = sum(len(g["runs"]) > 1 for g in c["groups"])
        if flagged:
            text = (f"<b style='color:{WARN}'>{len(flagged)} of {pairs} liquid" + ("s" if pairs != 1 else "") + " with repeats that "
                    "disagree:</b> " + html.escape(", ".join(g["liquid"] for g in flagged)) + ".")
        elif pairs:
            text = f"<b style='color:{FINE}'>The repeats agree</b> for {pairs} liquid" + ("s." if pairs != 1 else ".")
        else:
            text = "No two of the ticked runs are repeats of each other. Tick more runs of the same liquid."
        self.verdict.setText(text)
        self._fill_table(c)
        self.notes.setMarkdown(self._notes_markdown(c))
        first = next((i for i, g in enumerate(c["groups"]) if g["flags"]), 0) if c["groups"] else None
        self.show_group(first)

    def _fill_table(self, c: dict) -> None:
        t = self.table
        t.blockSignals(True)
        bold = QFont(t.font())
        bold.setBold(True)
        warn = QBrush(QColor(WARN))
        for gi, g in enumerate(c["groups"]):
            row = t.rowCount()
            t.insertRow(row)
            n = len(g["runs"])
            head = QTableWidgetItem(f"{g['liquid']} ({n} run" + ("s" if n != 1 else "") + f"). {R.verdict(g)}")
            head.setToolTip(R.heading(g))
            head.setFont(bold)
            head.setData(GROUP, gi)
            if g["flags"]:
                head.setForeground(warn)
            t.setItem(row, 0, head)
            t.setSpan(row, 0, 1, len(R.COLUMNS))
            for r, cells in zip(g["runs"], R.table_rows(g), strict=True):
                row = t.rowCount()
                t.insertRow(row)
                mine = [f["text"] for f in g["flags"] if r["name"] in f["runs"]]
                for col, text in enumerate(cells):
                    it = QTableWidgetItem(text)
                    it.setData(GROUP, gi)
                    if col == 0:
                        it.setToolTip(r["folder"])
                    elif 1 <= col <= 6:
                        it.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
                    if col == len(cells) - 1 and mine:
                        it.setForeground(warn)
                        it.setFont(bold)
                        it.setToolTip("\n\n".join(mine))
                    t.setItem(row, col, it)
        t.blockSignals(False)

    @staticmethod
    def _notes_markdown(c: dict) -> str:
        """Under the table: every group's flags, the settings that differ and the notes."""
        out = []
        for g in c["groups"]:
            if len(g["runs"]) < 2 and not R._notes(g):
                continue
            out += [f"**{g['liquid']}** ({len(g['runs'])} run" + ("s" if len(g["runs"]) != 1 else "") + f"). {R.verdict(g)}", ""]
            if g.get("isomers"):
                out += ["Isomers as built: " + "; ".join(f"{k} = `{v}`" for k, v in g["isomers"].items()) + ".", ""]
            esc = R.markdown_escape
            out += [f"- **{R.KINDS[f['kind']]}.** {esc(f['text'])}" for f in g["flags"]]
            if R._pooled_text(g):
                out.append(f"- {R._pooled_text(g)}")
            out += [f"- Settings differ. {esc(line)}" for line in R._difference_lines(g)]
            out += [f"- Note: {esc(n)}" for n in R._notes(g)]
            out.append("")
        if c.get("skipped"):
            out += [f"- Left out: {R.markdown_escape(s['why'])}" for s in c["skipped"]] + [""]
        out.append(R._limits_text())
        return "\n".join(out)

    def _on_row(self, row: int) -> None:
        it = self.table.item(row, 0) if row >= 0 else None
        if it is not None and it.data(GROUP) is not None and it.data(GROUP) != self._shown:
            self.show_group(int(it.data(GROUP)))

    def show_group(self, index: int | None) -> None:
        """Plot the group ``index`` of the result (the one whose row is selected in the table)."""
        c = self.result
        g = c["groups"][index] if c and index is not None and 0 <= index < len(c["groups"]) else None
        self._shown = index if g is not None else None
        self._plot(g)

    # ------------------------------------------------------------------ the plots
    def _plot(self, g: dict | None) -> None:
        pg = self._pg
        if pg is None:
            return
        dark = self.palette().window().color().lightness() < 128
        fg, muted = ("#e6e6e6", "#a8a8a8") if dark else ("#202020", "#606060")
        runs = g["runs"] if g else []
        names = short_names([r["name"] for r in runs])
        plateau = (g or {}).get("density_from") != "bulk"
        what = {"sigma": ("σ (mN/m)", [(r["sigma"], r["sigma_se"]) for r in runs]),
                "density": ("Density (g/cm³)" if plateau else "Bulk density (g/cm³)",
                            [(r["density"], r["density_se"]) if plateau else (r["bulk_density"], r["bulk_density_se"]) for r in runs])}
        for key, w in self.plots.items():
            label, values = what[key]
            w.setBackground(self.palette().base().color())
            pi = w.getPlotItem()
            pi.clear()
            for side, text in (("left", label), ("bottom", (g["liquid"] if g else ""))):
                pi.setLabel(side, text, color=muted)
                ax = pi.getAxis(side)
                if hasattr(ax, "setSIPrefixEnableRanges"):     # pyqtgraph 0.14 scales values under 1 all the same: 0.62 g/cm³ as "620"
                    ax.setSIPrefixEnableRanges(())
                ax.enableAutoSIPrefix(False)
                ax.setPen(muted)
                ax.setTextPen(fg)
            pi.getAxis("bottom").setTicks([[(i, n) for i, n in enumerate(names)]])
            have = [(i, v, e or 0.0) for i, (v, e) in enumerate(values) if v is not None]
            if not have:
                continue
            kinds = ("sigma",) if key == "sigma" else ("density",)
            bad = {n for f in g["flags"] if f["kind"] in kinds for n in f["runs"]}
            ys = [v for _i, v, _e in have]
            mean = sum(ys) / len(ys)
            if key == "density" and len(have) > 1:           # the band two repeats may lie in: 0.3 % of the mean, about it
                half = 0.5 * R.DENSITY_REL * mean
                band = pg.LinearRegionItem([mean - half, mean + half], orientation="horizontal", movable=False,
                                           brush=pg.mkBrush(120, 130, 140, 45), pen=pg.mkPen(None))
                pi.addItem(band, ignoreBounds=True)
            if key == "sigma" and g.get("pooled") and g["pooled"]["n"] > 1:
                pi.addItem(pg.InfiniteLine(pos=g["pooled"]["mean"], angle=0, pen=pg.mkPen(muted, width=1, style=Qt.PenStyle.DashLine)),
                           ignoreBounds=True)
            for flagged in (False, True):
                pts = [(i, v, e) for i, v, e in have if (runs[i]["name"] in bad) == flagged]
                if not pts:
                    continue
                color = pg.mkColor(WARN if flagged else CALM)
                xs, vs, es = ([p[k] for p in pts] for k in range(3))
                pi.addItem(pg.ErrorBarItem(x=_arr(xs), y=_arr(vs), height=2 * _arr(es), beam=0.12, pen=pg.mkPen(color, width=1.6)))
                pi.addItem(pg.ScatterPlotItem(x=xs, y=vs, size=10, symbol="o" if not flagged else "d", pen=pg.mkPen(color),
                                              brush=pg.mkBrush(color)))
            lo, hi = min(v - e for _i, v, e in have), max(v + e for _i, v, e in have)
            if key == "density":
                lo, hi = min(lo, mean * (1 - 0.6 * R.DENSITY_REL)), max(hi, mean * (1 + 0.6 * R.DENSITY_REL))
            pad = 0.15 * (hi - lo) or 0.01 * abs(mean) or 1.0
            pi.setYRange(lo - pad, hi + pad, padding=0)
            pi.setXRange(-0.6, len(runs) - 0.4, padding=0)

    # ------------------------------------------------------------------ out
    def report(self) -> str:
        return "" if self.result is None else R.format_markdown(self.result)

    def copy_report(self) -> None:
        QApplication.clipboard().setText(self.report())
        self.state.setText("Copied the report.")

    def _save(self) -> None:
        path, _ = QFileDialog.getSaveFileName(self, "Save the comparison", "repeats.md", "Markdown (*.md);;JSON (*.json)")
        if path:
            self.save(path if Path(path).suffix else path + ".md")

    def save(self, path: str | Path) -> None:
        if self.result is None:
            return
        try:
            json_ = Path(path).suffix.lower() == ".json"
            Path(path).write_text(R.to_json(self.result) + "\n" if json_ else self.report(), encoding="utf-8")
            self.state.setText(f"Saved {Path(path).name}.")
        except OSError as exc:
            self.state.setText(f"Could not save {path}: {exc}")

    def closeEvent(self, event) -> None:  # noqa: N802 - Qt's name
        self._stop = True
        self._timer.stop()
        super().closeEvent(event)


def _arr(values):
    import numpy as np

    return np.asarray(values, dtype=float)


def short_names(names: list[str]) -> list[str]:
    """The run names without what they all begin and end with ("pfdbe_1x_r1__tower", "pfdbe_1x_r2__tower" -> "r1", "r2"), for the
    plots' ticks; cut at a word's edge, and left whole when nothing or everything is shared."""
    import os
    import re

    if len(names) < 2:
        return list(names)
    head = os.path.commonprefix(names)
    head = head[: max((m.end() for m in re.finditer(r"[_\-. /]", head)), default=0)]
    tail = os.path.commonprefix([n[::-1] for n in names])[::-1]
    cut = re.search(r"[_\-. /]", tail)
    tail = tail[cut.start():] if cut else ""
    out = [n[len(head): len(n) - len(tail) if tail else None] for n in names]
    return out if all(out) and len(set(out)) == len(out) else list(names)


# ---------------------------------------------------------------------------------------------- the window
def show_for(win, folders: Iterable[str | Path] | None = None, selected: str | Path | None = None) -> RepeatsDialog:
    """The window of ``win`` (one, kept), on ``folders`` (default: the runs the Simulate dock lists, the one selected there and
    its repeats ticked)."""
    panel = getattr(win, "simulate_panel", None)
    if folders is None and panel is not None:
        folders, selected = [r["folder"] for r in panel.runs], panel.selected_run()
    dlg = getattr(win, "_repeats_dialog", None)
    if dlg is None:
        dlg = win._repeats_dialog = RepeatsDialog(win)
    dlg.set_runs(folders or [], selected)
    dlg.show()
    dlg.raise_()
    return dlg


def install(win) -> None:
    """Tools > Compare MD repeats... (the named action ``tools.compare_repeats``: found by Help > Search, a key on Settings >
    Controls). The Simulate dock's Runs step has the same as a button."""
    km = getattr(win, "keymap", None)
    menu = next((a.menu() for a in win.menuBar().actions() if a.menu() is not None and a.text().replace("&", "") == "Tools"), None)
    if km is None or menu is None:
        return
    win.a_compare_repeats = km.action(ACTION, "Compare MD repeats...", lambda _checked=False: show_for(win), TIP)
    menu.addAction(win.a_compare_repeats)
