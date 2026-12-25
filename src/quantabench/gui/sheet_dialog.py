"""Tools > Molecule sheet... (``chem.sheet``, SHEET-1): everything about the selected molecule, or a typed one, on one page: the recipes' numbers
beside the measured ones, with the structure. Saved as a web page, a PDF or Markdown.

The parts run one after another on a worker thread; Stop ends it. A part that cannot run on this computer is greyed out with its reason."""

from __future__ import annotations

import re
import threading
from pathlib import Path

from PySide6.QtCore import QByteArray, QMarginsF, QRectF, Qt, QTimer, QUrl
from PySide6.QtGui import QImage, QPageLayout, QPageSize, QPainter, QPdfWriter, QTextDocument
from PySide6.QtSvg import QSvgRenderer
from PySide6.QtWidgets import (
    QApplication,
    QCheckBox,
    QDialog,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QProgressBar,
    QPushButton,
    QTextBrowser,
    QVBoxLayout,
    QWidget,
)

from ..chem import sheet as S
from .collapsible import more_options, tab_chain
from .forms import grow

WHAT = "The recipes' numbers beside the measured ones, on one page to read, to save or to print."
SCHEME = "qb-sheet"


def work(text: str, name: str, parts, ph: float, runs="", stop: threading.Event | None = None, tick=None, kelvin: float = 298.15) -> S.Sheet:
    """The worker thread's job."""
    return S.make(text, parts, name=name, ph=ph, temperature_K=kelvin, runs=runs, progress=tick, should_stop=stop.is_set if stop else None)


def image(svg: str, width: int = 960) -> QImage:
    """A picture of the page, on white, sharp enough to print."""
    from .viewer2d import _clean_svg, _svg_bytes

    r = QSvgRenderer(QByteArray(_svg_bytes(_clean_svg(svg))))
    size = r.defaultSize()
    out = QImage(width, max(1, round(width * size.height() / max(1, size.width()))), QImage.Format.Format_ARGB32)
    out.fill(Qt.GlobalColor.white)
    p = QPainter(out)
    r.render(p, QRectF(0, 0, out.width(), out.height()))
    p.end()
    return out


def fill(doc: QTextDocument, sheet: S.Sheet) -> None:
    """The page into a Qt document, its pictures as resources."""
    for key, svg in sheet.pictures.items():
        doc.addResource(QTextDocument.ResourceType.ImageResource, QUrl(f"{SCHEME}:{key}"), image(svg))
    page = S.to_html(sheet, lambda key: f"{SCHEME}:{key}").replace("<table>", '<table width="100%" cellpadding="5">')
    style = page[page.index("<style>"):page.index("</style>")]
    points = re.sub(r"(\d+)px", lambda m: f"{0.7 * int(m.group(1)):g}pt", style).replace("1.6rem", "17pt").replace("1.1rem", "12pt")
    page = page.replace(style, points)                                        # Qt takes a pixel for one dot of the paper ...
    page = re.sub(r"(</t[hd]>)(?=<t[hd])", r"&nbsp;&nbsp;&nbsp;\1", page)                                 # ... and a cell's padding too
    doc.setHtml(page)


def write_pdf(path: str | Path, sheet: S.Sheet) -> None:
    writer = QPdfWriter(str(path))
    writer.setPageSize(QPageSize(QPageSize.PageSizeId.Letter))
    writer.setPageMargins(QMarginsF(16, 16, 16, 16), QPageLayout.Unit.Millimeter)
    writer.setTitle(sheet.name)
    doc = QTextDocument()
    fill(doc, sheet)
    doc.print_(writer)


class SheetDialog(QDialog):
    """Modeless. ``compute()`` runs on a worker thread; ``use_result(sheet)`` shows it."""

    def __init__(self, parent=None, smiles: str = "", name: str = ""):
        super().__init__(parent)
        self.setObjectName("sheetDialog")
        self.setWindowTitle("Molecule sheet")
        self.resize(820, 760)
        self.sheet: S.Sheet | None = None
        self._stop: threading.Event | None = None
        self._ticks = (0, 1, "")

        self.molecule = QLineEdit(smiles)
        self.molecule.setObjectName("sheet_molecule")
        self.molecule.setPlaceholderText("SMILES, name or CAS RN")
        self.title = QLineEdit(name)
        self.title.setObjectName("sheet_title")
        self.title.setPlaceholderText("optional: the page's title")
        self.boxes: dict[str, QCheckBox] = {}
        checks = QVBoxLayout()
        checks.setSpacing(2)
        for key, label in S.PARTS.items():
            box = QCheckBox(label)
            box.setObjectName(f"sheet_{key}")
            ok, why = S.available(key)
            box.setEnabled(ok)
            box.setChecked(ok and key != "bonds")
            if not ok:
                box.setToolTip(why)
            self.boxes[key] = box
            checks.addWidget(box)
        self.ph = QDoubleSpinBox()
        self.ph.setObjectName("sheet_ph")
        self.ph.setToolTip("The pH of the water that the sheet's values at a pH are for")
        self.ph.setRange(-2.0, 16.0)
        self.ph.setSingleStep(0.5)
        self.ph.setValue(7.4)
        self.bar = QProgressBar()
        self.bar.setTextVisible(False)
        self.bar.hide()
        self.go = QPushButton("Compute")
        self.go.setObjectName("sheet_go")
        self.go.setDefault(True)
        row = QHBoxLayout()
        row.addWidget(self.ph)
        row.addWidget(self.bar, 1)
        row.addStretch(0)
        row.addWidget(self.go)
        form = grow(QFormLayout())
        form.addRow("Molecule", self.molecule)
        form.addRow("Title", self.title)
        form.addRow("What", checks)
        form.addRow("pH", row)
        self.more, more = more_options("sheet_more", "temperature of the measured values")
        self.kelvin = QDoubleSpinBox()
        self.kelvin.setObjectName("sheet_kelvin")
        self.kelvin.setRange(10.0, 2000.0)
        self.kelvin.setDecimals(2)
        self.kelvin.setSuffix(" K")
        self.kelvin.setValue(298.15)
        self.kelvin.setToolTip("The measured values are given at this temperature, from the points measured near it. The computed ones stay "
                               "at 25 °C. The same as --at on the command line")
        more.addRow("Measured values at", self.kelvin)
        self.page = QTextBrowser()
        self.page.setObjectName("sheet_page")
        self.page.setOpenLinks(False)
        self.page.setStyleSheet("QTextBrowser { background: #ffffff; color: #1b1f24; }")           # a sheet of paper, in a dark window too
        self.status = QLabel(WHAT)
        self.status.setObjectName("sheet_status")
        self.status.setWordWrap(True)
        self.save_btn = QPushButton("Save...")
        self.copy_btn = QPushButton("Copy as Markdown")
        self.save_btn.clicked.connect(self._save)
        self.copy_btn.clicked.connect(lambda: QApplication.clipboard().setText(S.to_markdown(self.sheet)))
        for b in (self.save_btn, self.copy_btn):
            b.setEnabled(False)
        close = QPushButton("Close")
        close.clicked.connect(self.close)
        bottom = QHBoxLayout()
        bottom.addWidget(self.save_btn)
        bottom.addWidget(self.copy_btn)
        bottom.addStretch(1)
        bottom.addWidget(close)
        lay = QVBoxLayout(self)
        lay.addLayout(form)
        lay.addWidget(self.more)
        tab_chain(self.ph, self.go, self.more.toggle, self.kelvin, self.page)
        lay.addWidget(self.page, 1)
        lay.addWidget(self.status)
        lay.addLayout(bottom)
        self.go.clicked.connect(self._go)
        self._timer = QTimer(self)
        self._timer.setInterval(200)
        self._timer.timeout.connect(self._tick)

    # ------------------------------------------------------------------ running
    def parts(self) -> list[str]:
        return [k for k, b in self.boxes.items() if b.isChecked()]

    def runs_folder(self) -> str:
        """Where the window's MD runs are: the settings' output folder."""
        s = getattr(self.parent(), "s", None)
        return str(s.output_path()) if s is not None else ""

    def _go(self) -> None:
        if self._stop is not None:
            self._stop.set()
            return
        self.compute()

    def compute(self) -> None:
        text = self.molecule.text().strip()
        if not text or self._stop is not None:
            return
        from . import workers

        stop = self._stop = threading.Event()
        self.clear()
        self._ticks = (0, 1, "")
        self.go.setText("Stop")
        self.bar.setRange(0, 0)
        self.bar.show()
        self._timer.start()

        def tick(i, n, what):
            self._ticks = (i, n, what)

        def ended():
            self._stop = None
            self._timer.stop()
            self.bar.hide()
            self.go.setText("Compute")

        def done(sheet):
            ended()
            self.use_result(sheet)

        def failed(msg):
            ended()
            self.status.setText("Stopped." if stop.is_set() else msg.split(": ", 1)[-1].splitlines()[0])

        workers.start(workers.FunctionWorker(work, text, self.title.text().strip(), self.parts(), self.ph.value(), self.runs_folder(), stop=stop, tick=tick,
                                             kelvin=self.kelvin.value()),
                      self.parent() or self, on_done=done, on_failed=failed)

    def _tick(self) -> None:
        i, n, what = self._ticks
        self.bar.setRange(0, n if i else 0)
        self.bar.setValue(i)
        self.status.setText(f"{what} ..." if what else "Reading the molecule ...")

    # ------------------------------------------------------------------ showing
    def clear(self) -> None:
        """No page: another molecule's must not stand beside this one's SMILES."""
        self.sheet = None
        self.page.clear()
        for b in (self.save_btn, self.copy_btn):
            b.setEnabled(False)
        self.status.setText(WHAT)

    def use_result(self, sheet: S.Sheet) -> None:
        self.sheet = sheet
        fill(self.page.document(), sheet)
        self.page.verticalScrollBar().setValue(0)
        self.status.setText(WHAT)
        for b in (self.save_btn, self.copy_btn):
            b.setEnabled(True)

    def _save(self) -> None:
        name = "".join(c if c.isalnum() or c in " ._-" else "_" for c in self.sheet.name).strip() or "molecule"
        path, _f = QFileDialog.getSaveFileName(self, "Save the sheet", f"{name}.html", "Web page (*.html);;PDF (*.pdf);;Markdown (*.md);;JSON (*.json)")
        if path:
            self.save(path)

    def save(self, path: str) -> None:
        try:
            if path.lower().endswith(".pdf"):
                write_pdf(path, self.sheet)
            else:
                S.write(path, self.sheet)
        except (ValueError, OSError) as exc:
            self.status.setText(str(exc))
        else:
            self.status.setText(f"Saved {path}.")

    def closeEvent(self, event) -> None:
        if self._stop is not None:
            self._stop.set()
        super().closeEvent(event)


def show_for(win, smiles: str = "", name: str = "") -> QWidget:
    """The window's one dialog, with the molecule in its fields when it is not running."""
    dlg = getattr(win, "_sheet_dialog", None)
    if dlg is None:
        dlg = win._sheet_dialog = SheetDialog(win)
    if smiles and dlg._stop is None:
        if smiles != dlg.molecule.text().strip():
            dlg.clear()
        dlg.molecule.setText(smiles)
        dlg.title.setText(name)
    dlg.show()
    dlg.raise_()
    dlg.activateWindow()
    return dlg
