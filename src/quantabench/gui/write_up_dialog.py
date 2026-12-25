"""Simulate > Runs > Write up... (``md.write_up``, WRITE-UP-1): the methods paragraph, references, results table and
checklist of the ticked MD runs, to read, copy or save."""

from __future__ import annotations

from collections.abc import Iterable
from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QApplication,
    QComboBox,
    QDialog,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QPushButton,
    QSplitter,
    QTextBrowser,
    QVBoxLayout,
    QWidget,
)

from ..md import write_up as W

STYLES = (("[1, 2]", "number"), ("[1, Tsige 2008; 2, ...]", "author-year"), ("LaTeX \\cite with BibTeX", "latex"))
FOLDER = Qt.ItemDataRole.UserRole


class WriteUpDialog(QDialog):
    """Modeless. ``set_runs(folders, selected)`` fills the list; every tick rewrites the text."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("writeUpDialog")
        self.setWindowTitle("Write up MD runs")
        self.resize(1040, 720)
        self.write_up: W.WriteUp | None = None
        self._facts: dict[str, W.Facts] = {}

        self.list = QListWidget()
        self.list.setObjectName("write_up_runs")
        self.list.itemChanged.connect(lambda _i: self.refresh())
        self.all_btn = QPushButton("All finished")
        self.all_btn.setToolTip("Tick every run that has reached its last step")
        self.all_btn.clicked.connect(lambda _c=False: self.tick(self.finished()))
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
        ll.addWidget(QLabel("Runs to describe"))
        ll.addWidget(self.list, 1)
        ll.addLayout(lrow)

        self.view = QTextBrowser()
        self.view.setObjectName("write_up_view")
        self.view.setOpenExternalLinks(True)
        self.style_box = QComboBox()
        self.style_box.setObjectName("write_up_style")
        self.style_box.setToolTip("How the references are cited in the paragraphs")
        for text, key in STYLES:
            self.style_box.addItem(text, key)
        self.style_box.currentIndexChanged.connect(lambda _i: self.refresh())
        self.todo = QLabel("")
        self.todo.setObjectName("write_up_todo")
        self.todo.setWordWrap(True)
        trow = QHBoxLayout()
        trow.addWidget(QLabel("Citations"))
        trow.addWidget(self.style_box)
        trow.addWidget(self.todo, 1)
        right = QWidget()
        rl = QVBoxLayout(right)
        rl.setContentsMargins(0, 0, 0, 0)
        rl.addLayout(trow)
        rl.addWidget(self.view, 1)
        split = QSplitter(Qt.Orientation.Horizontal)
        split.addWidget(left)
        split.addWidget(right)
        split.setSizes([300, 740])
        split.setStretchFactor(1, 1)

        self.copy_btn = QPushButton("Copy paragraphs")
        self.copy_btn.clicked.connect(lambda _c=False: self.copy_text())
        self.save_btn = QPushButton("Save report...")
        self.save_btn.clicked.connect(lambda _c=False: self._save("report", "Markdown (*.md)", ".md"))
        self.csv_btn = QPushButton("Save table...")
        self.csv_btn.setToolTip("The results table as CSV")
        self.csv_btn.clicked.connect(lambda _c=False: self._save("table", "CSV (*.csv)", ".csv"))
        self.bib_btn = QPushButton("Save references...")
        self.bib_btn.setToolTip("BibTeX, for LaTeX, Zotero or EndNote")
        self.bib_btn.clicked.connect(lambda _c=False: self._save("references", "BibTeX (*.bib)", ".bib"))
        close = QPushButton("Close")
        close.clicked.connect(self.close)
        bottom = QHBoxLayout()
        for b in (self.copy_btn, self.save_btn, self.csv_btn, self.bib_btn):
            bottom.addWidget(b)
        bottom.addStretch(1)
        bottom.addWidget(close)
        lay = QVBoxLayout(self)
        lay.addWidget(split, 1)
        lay.addLayout(bottom)
        self.refresh()

    # ------------------------------------------------------------------ the runs
    def set_runs(self, folders: Iterable[str | Path], selected: str | Path | None = None) -> None:
        """List the liquid runs of ``folders``; tick ``selected`` and its replicas (the same liquid, force field,
        temperature and box)."""
        self.list.blockSignals(True)
        self.list.clear()
        self._facts.clear()
        self.list.blockSignals(False)
        self.add_runs(folders)
        me = self._facts.get(str(selected)) if selected else None
        self.tick(() if me is None else [k for k, f in self._facts.items() if f.liquid == me.liquid])

    def add_runs(self, folders: Iterable[str | Path]) -> int:
        n = 0
        self.list.blockSignals(True)
        for d in folders:
            key = str(d)
            if key in self._facts:
                continue
            try:
                f = W.read(d)
            except W.WriteUpError:                       # another kind of run
                continue
            self._facts[key] = f
            it = QListWidgetItem(f.folder.name + ("" if W.finished(d) else " (not finished)"))
            it.setData(FOLDER, key)
            it.setToolTip(key)
            it.setFlags(it.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            it.setCheckState(Qt.CheckState.Unchecked)
            self.list.addItem(it)
            n += 1
        self.list.blockSignals(False)
        return n

    def _items(self) -> list[QListWidgetItem]:
        return [self.list.item(i) for i in range(self.list.count())]

    def finished(self) -> list[str]:
        return [k for k in self._facts if W.finished(k)]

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
            found = [str(p) for p in W.find_runs(d)]
            new = [p for p in found if p not in self._facts]
            self.add_runs(new)
            self.tick([*self.ticked(), *new])
            if not found:
                self.todo.setText("No liquid slab or bulk liquid in that folder.")

    # ------------------------------------------------------------------ the text
    def refresh(self) -> None:
        runs = self.ticked()
        self.write_up = None
        if runs:
            try:
                self.write_up = W.write_up(runs, cite=self.style_box.currentData())
            except W.WriteUpError as exc:
                self.view.setPlainText(str(exc))
        w = self.write_up
        if w is not None:
            at = self.view.verticalScrollBar().value()
            self.view.setMarkdown(w.markdown())
            self.view.verticalScrollBar().setValue(at)
            fix = [i.topic.lower() for i in w.items if i.status == "fix"]
            self.todo.setText("Nothing to fix in the checklist." if not fix else
                              "To fix before the numbers go out: " + ", ".join(dict.fromkeys(fix)) + ".")
        elif not runs:
            self.view.setMarkdown("Tick the runs to describe. You get a methods paragraph with its references, a results "
                                  "table and a checklist of what a reviewer will ask.")
            self.todo.setText("")
        for b in (self.copy_btn, self.save_btn, self.csv_btn, self.bib_btn):
            b.setEnabled(w is not None)

    def content(self, what: str) -> str:
        w = self.write_up
        return "" if w is None else {"report": w.markdown, "references": w.bibtex, "text": w.text,
                                     "table": lambda: W.table_csv(w.rows)}[what]()

    def copy_text(self) -> None:
        QApplication.clipboard().setText(self.content("text"))
        self.todo.setText("Copied the paragraphs.")

    def _save(self, what: str, filt: str, suffix: str) -> None:
        path, _ = QFileDialog.getSaveFileName(self, f"Save the {what}", f"md_{what}{suffix}", filt)
        if path:
            self.save(what, path if Path(path).suffix else path + suffix)

    def save(self, what: str, path: str | Path) -> None:
        try:
            Path(path).write_text(self.content(what), encoding="utf-8")
            self.todo.setText(f"Saved {Path(path).name}.")
        except OSError as exc:
            self.todo.setText(f"Could not save {path}: {exc}")
