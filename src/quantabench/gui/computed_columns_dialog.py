"""The Table dock's Columns > Compute more columns... (COL-1): the pKa, the partition coefficients or the weakest bond of every molecule the
table shows, as columns of the table.

``chem.extra_columns.run`` computes them on a worker thread, several molecules at a time, with a count and a Stop button. The answer is
written as a CSV file into the project's computed/ folder (with no project open: computed/ in the output folder) and joined to the table by id, as the
measured values are: the columns stay with the table and a project, can be plotted, used in formulas and fitted by Models. Stopping keeps
what is done."""

from __future__ import annotations

import os
import threading
from pathlib import Path

from PySide6.QtCore import Qt, QTimer
from PySide6.QtWidgets import (
    QDialog,
    QDoubleSpinBox,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QProgressBar,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
)

from ..chem import extra_columns as X
from .forms import grow
from .measured_columns_dialog import data_folder, table_queries

FOLDER = "computed"


class ComputedColumnsDialog(QDialog):
    """Modeless, one per window. ``start()`` computes, ``use_rows(rows)`` writes the file and joins it."""

    def __init__(self, panel, parent=None):
        super().__init__(parent or panel.window())
        self.panel = panel
        self.setObjectName("computedColumnsDialog")
        self.setWindowTitle("Compute more columns")
        self.resize(520, 380)
        self._stop: threading.Event | None = None
        self._ticks = (0, "")
        self._asked: tuple = ()
        self.written: Path | None = None

        self.kinds = QListWidget()
        self.kinds.setObjectName("computed_columns_kinds")
        for i, k in enumerate(X.KINDS.values()):
            ok, why = k.available()
            it = QListWidgetItem(f"{k.label} ({k.time} each)")
            it.setData(Qt.ItemDataRole.UserRole, k.key)
            it.setToolTip(k.tip if ok else f"Not available on this computer: {why}")
            it.setFlags((it.flags() | Qt.ItemFlag.ItemIsUserCheckable) if ok else Qt.ItemFlag.NoItemFlags)
            it.setCheckState(Qt.CheckState.Checked if ok and i == 0 else Qt.CheckState.Unchecked)
            self.kinds.addItem(it)
        self.kinds.itemChanged.connect(self._enable)
        self.ph = QDoubleSpinBox()
        self.ph.setObjectName("computed_columns_ph")
        self.ph.setRange(-2.0, 16.0)
        self.ph.setValue(7.4)
        self.ph.setToolTip("For the column ionized_fraction")
        self.jobs = QSpinBox()
        self.jobs.setObjectName("computed_columns_jobs")
        self.jobs.setRange(1, max(1, os.cpu_count() or 1))
        self.jobs.setValue(max(1, (os.cpu_count() or 2) // 2))
        self.jobs.setToolTip("Molecules at a time, one processor core each")
        self.what = QLabel()
        self.what.setWordWrap(True)
        self.bar = QProgressBar()
        self.bar.setVisible(False)
        self.status = QLabel()
        self.status.setObjectName("computed_columns_status")
        self.status.setWordWrap(True)
        self.go = QPushButton("Compute")
        self.go.setObjectName("computed_columns_go")
        self.go.setDefault(True)
        self.go.clicked.connect(self._go)
        close = QPushButton("Close")
        close.clicked.connect(self.close)
        form = grow(QFormLayout())
        form.addRow("pH", self.ph)
        form.addRow("At a time", self.jobs)
        buttons = QHBoxLayout()
        buttons.addStretch(1)
        buttons.addWidget(self.go)
        buttons.addWidget(close)
        lay = QVBoxLayout(self)
        lay.addWidget(self.what)
        lay.addWidget(self.kinds, 1)
        lay.addLayout(form)
        lay.addWidget(self.bar)
        lay.addWidget(self.status)
        lay.addLayout(buttons)
        self._timer = QTimer(self)
        self._timer.setInterval(200)
        self._timer.timeout.connect(self._tick)
        panel.model.refreshed.connect(self.fill)
        self.fill()

    # ------------------------------------------------------------------ what to compute
    def keys(self) -> list[str]:
        items = (self.kinds.item(i) for i in range(self.kinds.count()))
        return [it.data(Qt.ItemDataRole.UserRole) for it in items if it.checkState() == Qt.CheckState.Checked]

    def fill(self, *_args) -> None:
        if self._stop is not None:
            return
        n = len(table_queries(self.panel))
        self.what.setText(f"{n:,} molecule{'s' if n != 1 else ''} of the table"
                          + (" (its filter applies)" if len(self.panel.model.view_ids()) != self.panel.win.model.rowCount() else "")
                          + ". An ion is computed from its neutral form. The results become columns of the table.")
        self._enable()

    def _enable(self, *_args) -> None:
        self.go.setEnabled(self._stop is not None or bool(self.keys() and table_queries(self.panel)))

    # ------------------------------------------------------------------ computing
    def _go(self) -> None:
        if self._stop is not None:                       # the button says Stop while it computes
            self._stop.set()
            self.status.setText("Stopping ...")
            return
        self.start()

    def start(self) -> None:
        from . import workers

        queries, keys = table_queries(self.panel), self.keys()
        if self._stop is not None or not queries or not keys:
            return
        stop = self._stop = threading.Event()
        self._asked = (keys, len(queries))
        self._ticks = (0, "")
        self.bar.setRange(0, len(queries))
        self.bar.setValue(0)
        self.bar.setVisible(True)
        self.go.setText("Stop")
        self._timer.start()
        self._tick()

        def tick(i, ident):
            self._ticks = (i, ident)

        def failed(msg):
            self._ended()
            self.status.setText(f"Could not compute them: {msg.split(': ', 1)[-1].splitlines()[0]}")

        # owned by the main window, whose close waits for its worker threads
        workers.start(workers.FunctionWorker(X.run, queries, keys, ph=self.ph.value(), jobs=self.jobs.value(), progress=tick,
                                             should_stop=stop.is_set),
                      self.panel.win, on_done=self.use_rows, on_failed=failed)

    def _tick(self) -> None:
        i, ident = self._ticks
        self.bar.setValue(i)
        if self._stop is not None and not self._stop.is_set():
            self.status.setText(f"{i:,} of {self.bar.maximum():,} done" + (f", last {ident}" if ident else "") + " ...")

    def _ended(self) -> None:
        self._stop = None
        self._timer.stop()
        self.bar.setVisible(False)
        self.go.setText("Compute")
        self._enable()

    def use_rows(self, rows: list[dict]) -> None:
        """Write what was computed and join it to the table."""
        keys, asked = self._asked
        self._ended()
        names = [c for c in X.columns(keys) if any(r.get(c) not in ("", None) for r in rows)]
        if not names:
            notes = {r.get(X.NOTE) for r in rows} - {"", None}
            self.status.setText("Stopped before the first molecule was done." if not rows else
                                f"No values for {'this molecule' if len(rows) == 1 else 'these molecules'}. {'; '.join(sorted(notes)[:2])}")
            return
        stem = "computed_" + "_".join(keys)
        path, i = data_folder(self.panel.win, FOLDER) / f"{stem}.csv", 2
        while path.exists():
            path, i = path.with_name(f"{stem}-{i}.csv"), i + 1
        try:
            X.write_csv(path, rows, names)
        except OSError as exc:
            self.status.setText(f"Cannot write {path}: {exc}")
            return
        self.written = path
        self.panel.join_csv(path, "id", names, label=path.stem)
        noted = sum(bool((r.get(X.NOTE) or "").replace("of the neutral form", "").strip("; ")) for r in rows)
        self.status.setText((f"Stopped after {len(rows):,} of {asked:,}. " if len(rows) < asked else "")
                            + f"Added {len(names)} columns for {len(rows):,} molecules"
                            + (f", {noted:,} with a note (the file's last column)" if noted else "") + f". The file: {path}")

    def closeEvent(self, event) -> None:  # noqa: N802 - Qt's name
        if self._stop is not None:
            self._stop.set()
        super().closeEvent(event)
