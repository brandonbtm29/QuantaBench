"""The Table dock's Columns > Look up measured values... (DATA-1c): measured properties of every molecule the table shows, as
columns of the table.

``chem.measured.table`` asks NIST's ThermoML Archive and the handbook tables for each molecule on a worker thread, with a count and a
Stop button. The answer is written as a CSV file with a column for the value, its error and its source, into the project's
measured/ folder (with no project open: measured/ in the output folder) and joined to the table by id, as any joined file: the columns
stay with the table and a project, can be plotted, exported, used in formulas and fitted by Models. Stopping keeps what was read."""

from __future__ import annotations

import csv
import re
import threading
from pathlib import Path

from PySide6.QtCore import Qt, QTimer
from PySide6.QtWidgets import (
    QCheckBox,
    QDialog,
    QDoubleSpinBox,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QProgressBar,
    QPushButton,
    QVBoxLayout,
)

from ..chem import measured as M
from ..chem import thermoml as T
from .forms import grow

FOLDER = "measured"
MISSING = ("", None)


def column_names(key: str) -> dict[str, str]:
    """Column of the table -> column of ``M.table`` for one property: ``density_exp_g_cm3``, its error and its source."""
    unit = T.PROPERTIES[key].unit.translate(str.maketrans("⁰¹²³⁴⁵⁶⁷⁸⁹⁻·", "0123456789-_"))
    unit = re.sub(r"[^0-9A-Za-z-]+", "_", unit).strip("_")
    unit = re.sub(r"^10-(\d+)", r"1e-\1", unit)
    return {f"{key}_exp" + (f"_{unit}" if unit else ""): key, f"{key}_exp_error": f"{key}_error", f"{key}_exp_source": f"{key}_source"}


def write_columns(path: Path, rows: list[dict], keys) -> tuple[Path, list[str]]:
    """The answers under the table's column names, with the id; only the properties somebody measured. (path, columns)."""
    names: dict[str, str] = {}
    for k in keys:
        if any(r.get(k) not in MISSING for r in rows):
            names.update(column_names(k))
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.writer(fh)
        w.writerow(["id", *names, "measured_note"])
        w.writerows([r["id"], *(r.get(src, "") for src in names.values()), r.get("note", "")] for r in rows)
    return path, list(names)


def table_queries(panel) -> list:
    """The molecules the table shows that have a structure."""
    from ..chem.pubchem_enrich import Query

    rows = (panel.win.model.row(i) for i in panel.model.view_ids())
    return [Query(id=r.id, name=r.name or "", smiles=r.smiles) for r in rows if r is not None and r.smiles]


def data_folder(win, name: str) -> Path:
    """``name``/ of the open project, else of the output folder."""
    from .. import project as proj

    ctl = getattr(win, "project", None)
    if ctl is not None and getattr(ctl, "path", None) is not None:
        return proj.models_dir(ctl.path).parent / name
    return Path(win.s.output_path()) / name


def fetch(queries, keys, temperature: float, archive: bool, stop: threading.Event, tick) -> list[dict]:
    """The worker thread's job: ``M.table`` until it is stopped."""
    rows, _columns = M.table(queries, keys, temperature, archive=archive, progress=tick, should_stop=stop.is_set)
    return rows


class MeasuredColumnsDialog(QDialog):
    """Modeless, one per window. ``start()`` asks, ``use_rows(rows)`` writes the file and joins it."""

    def __init__(self, panel, parent=None):
        super().__init__(parent or panel.window())
        self.panel = panel
        self.setObjectName("measuredColumnsDialog")
        self.setWindowTitle("Look up measured values")
        self.resize(460, 480)
        self._stop: threading.Event | None = None
        self._ticks = (0, "")
        self._asked: tuple = ()
        self.written: Path | None = None

        self.properties = QListWidget()
        self.properties.setObjectName("measured_columns_properties")
        for k, p in T.PROPERTIES.items():
            it = QListWidgetItem(p.label + (f" ({p.unit})" if p.unit else ""))
            it.setData(Qt.ItemDataRole.UserRole, k)
            it.setFlags(it.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            it.setCheckState(Qt.CheckState.Checked if k in ("density", "surface_tension") else Qt.CheckState.Unchecked)
            self.properties.addItem(it)
        self.properties.itemChanged.connect(self._enable)
        self.temperature = QDoubleSpinBox()
        self.temperature.setObjectName("measured_columns_temperature")
        self.temperature.setRange(50.0, 1000.0)
        self.temperature.setDecimals(2)
        self.temperature.setValue(298.15)
        self.temperature.setSuffix(" K")
        self.articles = QCheckBox("Ask NIST's ThermoML Archive (journal articles)")
        self.articles.setObjectName("measured_columns_articles")
        self.articles.setChecked(True)
        self.articles.setToolTip("Needs the network: some seconds for a rare compound, a minute or more for a common solvent. Its "
                                 "answers are kept on this computer. Off: the handbook tables alone, which are instant")
        self.what = QLabel()
        self.what.setWordWrap(True)
        self.bar = QProgressBar()
        self.bar.setVisible(False)
        self.status = QLabel()
        self.status.setObjectName("measured_columns_status")
        self.status.setWordWrap(True)
        self.go = QPushButton("Look up")
        self.go.setObjectName("measured_columns_go")
        self.go.setDefault(True)
        self.go.clicked.connect(self._go)
        close = QPushButton("Close")
        close.clicked.connect(self.close)
        form = grow(QFormLayout())
        form.addRow("At", self.temperature)
        form.addRow("", self.articles)
        buttons = QHBoxLayout()
        buttons.addStretch(1)
        buttons.addWidget(self.go)
        buttons.addWidget(close)
        lay = QVBoxLayout(self)
        lay.addWidget(self.what)
        lay.addWidget(self.properties, 1)
        lay.addLayout(form)
        lay.addWidget(self.bar)
        lay.addWidget(self.status)
        lay.addLayout(buttons)
        self._timer = QTimer(self)
        self._timer.setInterval(200)
        self._timer.timeout.connect(self._tick)
        panel.model.refreshed.connect(self.fill)
        self.fill()

    # ------------------------------------------------------------------ what to ask
    def keys(self) -> list[str]:
        items = (self.properties.item(i) for i in range(self.properties.count()))
        return [it.data(Qt.ItemDataRole.UserRole) for it in items if it.checkState() == Qt.CheckState.Checked]

    def queries(self) -> list:
        return table_queries(self.panel)

    def fill(self, *_args) -> None:
        if self._stop is not None:
            return
        n, total = len(self.queries()), len(self.panel.model.view_ids())
        self.what.setText(f"{n:,} molecule{'s' if n != 1 else ''} of the table"
                          + (" (its filter applies)" if total != self.panel.win.model.rowCount() else "")
                          + (f"; {total - n:,} without a structure are left out" if total != n else "")
                          + ". The values become columns of the table, each with its error and source.")
        self._enable()

    def _enable(self, *_args) -> None:
        self.go.setEnabled(self._stop is not None or bool(self.keys() and self.queries()))

    # ------------------------------------------------------------------ asking
    def _go(self) -> None:
        if self._stop is not None:                       # the button says Stop while it reads
            self._stop.set()
            self.status.setText("Stopping after this molecule ...")
            return
        self.start()

    def start(self) -> None:
        from . import workers

        queries, keys = self.queries(), self.keys()
        if self._stop is not None or not queries or not keys:
            return
        stop = self._stop = threading.Event()
        self._asked = (keys, float(self.temperature.value()), len(queries))
        self._ticks = (0, queries[0].name or queries[0].id)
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
            self.status.setText(f"Could not look the values up: {msg.split(': ', 1)[-1]}")

        # owned by the main window, whose close waits for its worker threads
        workers.start(workers.FunctionWorker(fetch, queries, tuple(keys), self._asked[1], self.articles.isChecked(), stop, tick),
                      self.panel.win, on_done=self.use_rows, on_failed=failed)

    def _tick(self) -> None:
        i, ident = self._ticks
        self.bar.setValue(i)
        if self._stop is not None and not self._stop.is_set():
            self.status.setText(f"{ident} ({i + 1:,} of {self.bar.maximum():,}) ...")

    def _ended(self) -> None:
        self._stop = None
        self._timer.stop()
        self.bar.setVisible(False)
        self.go.setText("Look up")
        self._enable()

    def folder(self) -> Path:
        return data_folder(self.panel.win, FOLDER)

    def use_rows(self, rows: list[dict]) -> None:
        """Write what came back and join it to the table."""
        keys, temperature, asked = self._asked
        self._ended()
        have = [r for r in rows if any(r.get(k) not in MISSING for k in keys)]
        if not have:
            self.status.setText(f"Nothing measured was found for {'any of ' if len(rows) > 1 else ''}the {len(rows):,} "
                                f"molecule{'s' if len(rows) != 1 else ''} asked at {temperature:g} K. Nothing was added.")
            return
        stem = f"measured_{temperature:g}K"
        path, i = self.folder() / f"{stem}.csv", 2
        while path.exists():
            path, i = path.with_name(f"{stem}-{i}.csv"), i + 1
        try:
            path, columns = write_columns(path, rows, keys)
        except OSError as exc:
            self.status.setText(f"Cannot write {path}: {exc}")
            return
        self.written = path
        self.panel.join_csv(path, "id", columns, label=path.stem)
        counts = ", ".join(f"{T.PROPERTIES[k].words} for {sum(r.get(k) not in MISSING for r in rows):,}" for k in keys)
        self.status.setText((f"Stopped after {len(rows):,} of {asked:,}. " if len(rows) < asked else "")
                            + f"Added {counts} of {len(rows):,}. The file: {path}")

    def closeEvent(self, event) -> None:  # noqa: N802 - Qt's name
        if self._stop is not None:
            self._stop.set()
        super().closeEvent(event)
