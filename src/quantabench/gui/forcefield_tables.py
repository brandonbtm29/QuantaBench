"""The tables of the Parameters dock (FF-PIPE): what each molecule got, one molecule in full, several side by side, and the
published values themselves.

    MoleculesTab    a row per molecule and force field: the grade, how much of it is not published, the charges, the torsions to
                    fit and the groups the published tables lack. Picking a row makes it the current one; the rows picked are
                    what Compare compares. Beside it, once a molecule was refused, the missing groups by how many molecules
                    need them.
    ParametersTab   the current molecule: every parameter with its value, status and source, under its kind, and below each
                    parameter the atoms that use it. Picking a line marks those atoms in the 2D and 3D views, where two to
                    four of them show their distance, angle or torsion. The other way round, "Only the selected atoms" lists
                    what the atoms picked in a view take part in.
    CompareTab      the parameters of several molecules, or of one molecule in several force fields, a column each.
    PublishedTab    the published tables the force fields of this computer are made of, with a search.

The numbers and their lining up come from ``md.ff_compare`` and ``md.ff_catalog``, which the ``ff`` commands use too. Energies are
shown in the unit of Settings > Display.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from PySide6.QtCore import QAbstractTableModel, QModelIndex, QSortFilterProxyModel, Qt, QTimer, Signal
from PySide6.QtGui import QAction, QBrush, QColor, QPalette
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QPushButton,
    QSplitter,
    QStyle,
    QTableView,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..md import ff_any as A
from ..md import ff_compare as FC
from . import keymap
from .elided_label import ElidedLabel
from .table_panel import set_clipboard_text

SORT = Qt.ItemDataRole.UserRole + 1
#: the colour of a status word on a light and on a dark background; "published" keeps the text's colour. The word itself is always shown.
STATUS_COLORS = {A.TRANSFERRED: ("#1f5fae", "#7fb2f0"), A.OVERRIDDEN: ("#7a3fa8", "#c79aec"), A.ANALOGY: ("#a35a00", "#f0ab5b"),
                 A.GENERIC: ("#b5321f", "#f58a78"), A.COMPUTED: ("#0f6f66", "#5fcabd")}
GRADE_COLORS = {A.GRADE_PUBLISHED: ("#1e7a43", "#6fcf97"), A.GRADE_SOME: STATUS_COLORS[A.ANALOGY], A.GRADE_MOSTLY: STATUS_COLORS[A.GENERIC]}
REFUSED_COLOR = ("#b5321f", "#f58a78")
STATUS_TIPS = {A.PUBLISHED: "From a published table", A.TRANSFERRED: "A published value used for a neighbouring group, or QuantaBench's own fit",
               A.OVERRIDDEN: "Replaced by the overrides file", A.ANALOGY: "A stand-in: the nearest type or a similar term",
               A.GENERIC: "A stand-in: an average or a value from the geometry", A.COMPUTED: "Calculated for this molecule"}
#: more columns than this are not lined up at once
MAX_COLUMNS = 40


def is_dark(widget: QWidget) -> bool:
    return widget.palette().color(QPalette.ColorRole.Window).lightness() < 128


def pick(pair: tuple[str, str] | None, widget: QWidget) -> QColor | None:
    """The colour of a (light, dark) pair for ``widget``'s background."""
    return QColor(pair[is_dark(widget)]) if pair else None


def atom_names(elements, atoms, mapping=None) -> str:
    """"C0-O4": elements with the numbers the views show (0-based), through ``mapping`` where the view numbers them its own way."""
    return "-".join(f"{elements[i]}{mapping[i] if mapping is not None else i}" for i in atoms)


# ---------------------------------------------------------------------------------------------- a small table
@dataclass(frozen=True)
class Col:
    title: str
    width: int = 90
    tip: str = ""
    right: bool = False           # numbers
    center: bool = False          # short words and numbers mixed

    def align(self) -> int:
        a = Qt.AlignmentFlag
        return int((a.AlignRight if self.right else a.AlignHCenter if self.center else a.AlignLeft) | a.AlignVCenter)


@dataclass
class Line:
    """One row: the texts, what they sort by where that differs, and the looks of single cells by column."""

    cells: list[str]
    keys: dict[int, object] = field(default_factory=dict)
    tips: dict[int, str] = field(default_factory=dict)
    colors: dict[int, QColor] = field(default_factory=dict)
    fills: dict[int, QColor] = field(default_factory=dict)
    data: object = None


class GridModel(QAbstractTableModel):
    def __init__(self, columns: list[Col], parent=None):
        super().__init__(parent)
        self.columns = list(columns)
        self.lines: list[Line] = []

    def set_lines(self, lines: list[Line], columns: list[Col] | None = None) -> None:
        self.beginResetModel()
        if columns is not None:
            self.columns = list(columns)
        self.lines = list(lines)
        self.endResetModel()

    def rowCount(self, parent=QModelIndex()) -> int:  # noqa: B008, N802 - Qt's signature
        return 0 if parent.isValid() else len(self.lines)

    def columnCount(self, parent=QModelIndex()) -> int:  # noqa: B008, N802
        return 0 if parent.isValid() else len(self.columns)

    def headerData(self, section, orientation, role=Qt.ItemDataRole.DisplayRole):  # noqa: N802
        if orientation != Qt.Orientation.Horizontal or not 0 <= section < len(self.columns):
            return None
        c = self.columns[section]
        if role == Qt.ItemDataRole.DisplayRole:
            return c.title
        if role == Qt.ItemDataRole.ToolTipRole:
            return c.tip or c.title
        if role == Qt.ItemDataRole.TextAlignmentRole:
            return c.align()
        return None

    def data(self, index, role=Qt.ItemDataRole.DisplayRole):
        if not index.isValid():
            return None
        line, c = self.lines[index.row()], index.column()
        text = line.cells[c] if c < len(line.cells) else ""
        if role == Qt.ItemDataRole.DisplayRole:
            return text
        if role == SORT:
            return line.keys.get(c, text.lower())
        if role == Qt.ItemDataRole.ToolTipRole:
            return line.tips.get(c) or text
        if role == Qt.ItemDataRole.ForegroundRole and c in line.colors:
            return QBrush(line.colors[c])
        if role == Qt.ItemDataRole.BackgroundRole and c in line.fills:
            return QBrush(line.fills[c])
        if role == Qt.ItemDataRole.TextAlignmentRole:
            return self.columns[c].align()
        return None


class Copying:
    """The Table dock's Copy, Copy with column titles and Select all for the tables of this page: the same keys, and a context menu."""

    COPY = (("table.copy", "Copy"), ("table.copy_with_titles", "Copy with column titles"), ("table.select_all", "Select all"))

    def add_copy_menu(self) -> None:
        self.setContextMenuPolicy(Qt.ContextMenuPolicy.ActionsContextMenu)
        for name, text in self.COPY:
            a = QAction(text, self)
            a.triggered.connect(lambda _on=False, n=name: self.do(n))
            self.addAction(a)

    def do(self, name: str) -> None:
        if name == "table.select_all":
            self.selectAll()
        elif text := self.copy_text(headers=name == "table.copy_with_titles"):
            set_clipboard_text(text)

    def keyPressEvent(self, event) -> None:  # noqa: N802 - Qt's name
        if name := keymap.pressed(event, self, [n for n, _text in self.COPY]):
            self.do(name)
            event.accept()
        else:
            super().keyPressEvent(event)


class Grid(Copying, QTableView):
    """A sortable read-only table of ``Line``s; Copy takes the selected rows or cells as tab-separated text."""

    def __init__(self, columns: list[Col], name: str, rows: bool = True, parent=None):
        super().__init__(parent)
        self.setObjectName(name)
        self.grid = GridModel(columns, self)
        self.proxy = QSortFilterProxyModel(self)
        self.proxy.setSourceModel(self.grid)
        self.proxy.setSortRole(SORT)
        self.setModel(self.proxy)
        b = QAbstractItemView.SelectionBehavior
        self.setSelectionBehavior(b.SelectRows if rows else b.SelectItems)
        self.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.setAlternatingRowColors(True)
        self.setShowGrid(False)
        self.setWordWrap(False)
        self.setHorizontalScrollMode(QAbstractItemView.ScrollMode.ScrollPerPixel)
        vh = self.verticalHeader()
        vh.setVisible(False)
        vh.setSectionResizeMode(QHeaderView.ResizeMode.Fixed)         # uniform rows: scrolling costs O(visible rows)
        vh.setDefaultSectionSize(self.fontMetrics().height() + 6)
        hh = self.horizontalHeader()
        hh.setStretchLastSection(True)
        hh.setHighlightSections(False)
        hh.setSortIndicator(-1, Qt.SortOrder.AscendingOrder)
        self.setSortingEnabled(True)
        self.add_copy_menu()
        self._widths()

    def _widths(self) -> None:
        for i, c in enumerate(self.grid.columns):
            self.setColumnWidth(i, c.width)

    def set_lines(self, lines: list[Line], columns: list[Col] | None = None) -> None:
        new = columns is not None and [c.title for c in columns] != [c.title for c in self.grid.columns]
        self.grid.set_lines(lines, columns)
        if new:
            self._widths()

    def line_at(self, index) -> Line | None:
        i = self.proxy.mapToSource(index).row() if index.isValid() else -1
        return self.grid.lines[i] if 0 <= i < len(self.grid.lines) else None

    def picked(self) -> list[Line]:
        """The selected rows, in the view's order."""
        rows = sorted({i.row() for i in self.selectionModel().selectedIndexes()})
        return [ln for r in rows if (ln := self.line_at(self.proxy.index(r, 0))) is not None]

    def shown(self) -> list[Line]:
        return [self.line_at(self.proxy.index(r, 0)) for r in range(self.proxy.rowCount())]

    def select_lines(self, want) -> None:
        """Select the rows whose ``data`` satisfies ``want``."""
        sel = self.selectionModel()
        sel.clearSelection()
        flag = sel.SelectionFlag.Select | sel.SelectionFlag.Rows
        first = None
        for r in range(self.proxy.rowCount()):
            ix = self.proxy.index(r, 0)
            if want(self.line_at(ix).data):
                sel.select(ix, flag)
                first = first or ix
        if first is not None:
            self.scrollTo(first)

    def copy_text(self, headers: bool = False) -> str:
        idx = self.selectionModel().selectedIndexes()
        cells = {(i.row(), i.column()) for i in idx}
        rows, cols = sorted({r for r, _ in cells}), sorted({c for _, c in cells})
        out = ["\t".join(self.grid.columns[c].title for c in cols)] if headers and rows else []
        out += ["\t".join(str(self.proxy.index(r, c).data() or "") if (r, c) in cells else "" for c in cols) for r in rows]
        return "\n".join(out)


def _bar(*widgets, stretch: int = -1) -> QHBoxLayout:
    row = QHBoxLayout()
    row.setContentsMargins(4, 2, 4, 0)
    row.setSpacing(6)
    for i, w in enumerate(widgets):
        if isinstance(w, str):
            w = QLabel(w)
        row.addWidget(w, 1 if i == stretch else 0)
    return row


def _search(name: str, hint: str, slot) -> QLineEdit:
    """A search box that calls ``slot`` a moment after the last key."""
    box = QLineEdit()
    box.setObjectName(name)
    box.setPlaceholderText(hint)
    box.setClearButtonEnabled(True)
    timer = QTimer(box)
    timer.setSingleShot(True)
    timer.setInterval(150)
    timer.timeout.connect(slot)
    box.textChanged.connect(timer.start)
    box.returnPressed.connect(slot)
    return box


def _button(text: str, name: str, tip: str, slot) -> QPushButton:
    b = QPushButton(text)
    b.setObjectName(name)
    b.setToolTip(tip)
    b.clicked.connect(lambda _c=False: slot())
    return b


def _gray(name: str = "") -> ElidedLabel:
    lab = ElidedLabel()
    lab.setObjectName(name)
    lab.setStyleSheet("color: gray;")
    return lab


def kind_box(name: str, slot) -> QComboBox:
    box = QComboBox()
    box.setObjectName(name)
    box.addItem("Every kind", "")
    for k in FC.KINDS:
        box.addItem(FC.KIND_LABELS[k], k)
    box.currentIndexChanged.connect(lambda _i: slot())
    return box


# ------------------------------------------------------------------------------------------------- Molecules
MOLECULE_COLUMNS = [
    Col("Molecule", 140), Col("Force field", 130, "The force field the parameters come from, with the options that differ from the defaults"),
    Col("Grade", 110, "All published, some fallbacks or mostly fallbacks. A grade says where the numbers come from, not whether they were "
                      "checked against this liquid."),
    Col("Missing groups", 170, "Groups that OPLS-AA/PF has no parameters for. OPLS-AA for any molecule may have published values for them."),
    Col("Not published", 96, "How many of the Lennard-Jones types and bonded terms are not values of a published table", center=True),
    Col("Torsions to fit", 98, "Bonds that turn on a stand-in torsion: the ones to fit to a scan first", center=True),
    Col("Charges", 100), Col("From", 150, "The folder or file it was read from")]
MISSING, NOT_PUBLISHED, TO_FIT, FROM = 3, 4, 5, 7


class MoleculesTab(QWidget):
    entryPicked = Signal(object)          # the row in front changed (an Entry)
    selectionChanged = Signal()
    opened = Signal(object)               # double-click: show it in full

    def __init__(self, panel, parent=None):
        super().__init__(parent)
        self.panel = panel
        self._filling = self._picking = False
        self._marked = None                                          # the current molecule the selection was last matched to
        self.count = _gray("ff_molecules_count")
        self.remove_btn = _button("Remove", "ff_remove", "Take the selected rows out of this table (the molecules stay in the Molecules list)",
                                  lambda: panel.remove(self.selected()))
        self.save_btn = _button("Save table...", "ff_save_table", "The table as a CSV file, with the missing groups of every molecule",
                                panel.save_coverage)
        self.table = Grid(MOLECULE_COLUMNS, "ff_molecules")
        self.table.selectionModel().selectionChanged.connect(self._on_selection)
        self.table.selectionModel().currentRowChanged.connect(self._on_current)
        self.table.clicked.connect(self._on_current)             # the row clicked last, again, after the list went elsewhere
        self.table.doubleClicked.connect(self._on_double)
        self.groups = Grid([Col("Missing group", 160), Col("Molecules", 74, "How many of the molecules here need it", True),
                            Col("Only this", 70, "Molecules that need nothing else: parameters for this group alone would cover them", True)],
                           "ff_groups")
        self.groups.selectionModel().selectionChanged.connect(self._on_group)
        self.group_note = QLabel()
        self.group_note.setObjectName("ff_group_note")
        self.group_note.setWordWrap(True)
        self.group_note.setStyleSheet("color: gray;")
        side = QWidget()
        sl = QVBoxLayout(side)
        sl.setContentsMargins(0, 0, 0, 0)
        sl.setSpacing(2)
        sl.addWidget(self.groups, 1)
        sl.addWidget(self.group_note)
        self.side = side
        self.split = QSplitter(Qt.Orientation.Horizontal)
        self.split.addWidget(self.table)
        self.split.addWidget(side)
        self.split.setStretchFactor(0, 3)
        self.split.setStretchFactor(1, 1)
        side.hide()
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(2)
        lay.addLayout(_bar(self.count, self.remove_btn, self.save_btn, stretch=0))
        lay.addWidget(self.split, 1)
        self.fill()

    def selected(self) -> list:
        return [ln.data for ln in self.table.picked()]

    def fill(self) -> None:
        """The panel's entries as rows, the selection kept."""
        entries, replaced = self.panel.entries, self.panel.replaced

        def now(e):
            while id(e) in replaced:
                e = replaced[id(e)][1]
            return e

        keep = {id(now(e)) for e in self.selected()}
        line = self.table.line_at(self.table.currentIndex())
        self._filling = True
        try:
            self.table.set_lines([self._line(e) for e in entries])
            self.table.setColumnHidden(FROM, not any(e.origin for e in entries))
            self._start_at(now(line.data) if line is not None else None)
            self.table.select_lines(lambda e: id(e) in keep)
        finally:
            self._filling = False
            replaced.clear()
        self.show_current()
        self._fill_groups(entries)
        grades = [e.grade for e in entries if e.tm is not None]
        n_off = sum(self.panel.not_available(e) for e in entries)
        n_ref = len(entries) - len(grades) - n_off
        bits = [f"{grades.count(g)} {g}" for g in A.GRADES if g in grades] + ([f"{n_ref} refused"] if n_ref else [])
        bits += [f"{n_off} not available here"] if n_off else []
        self.count.setText(f"{len(entries)} row{'s' if len(entries) != 1 else ''}: {', '.join(bits)}" if entries else
                           "No molecule has parameters yet. Select one in the Molecules list, or use the Force field panel's buttons.")
        self.save_btn.setEnabled(bool(entries))
        self.remove_btn.setEnabled(bool(self.selected()))
        self.selectionChanged.emit()

    def _line(self, e) -> Line:
        look = self.panel.look(e)
        colors, tips, keys = {}, {0: e.smiles}, {}
        if e.tm is None:
            off = self.panel.not_available(e)
            cells = [e.name, look.forcefield, "not available" if off else "refused", "" if off else ", ".join(e.missing) or "not known", "", "", "", look.origin]
            if not off:
                colors[2] = pick(REFUSED_COLOR, self)
            tips[2] = tips[MISSING] = e.error
            keys[NOT_PUBLISHED] = keys[TO_FIT] = 1e9
        else:
            cells = [e.name, look.forcefield, look.grade, ", ".join(e.missing), f"{look.not_published} of {look.scored}",
                     str(look.fits) if look.fits else "none", look.charges, look.origin]
            colors[2] = pick(GRADE_COLORS.get(look.grade), self) or self.palette().color(QPalette.ColorRole.Text)
            tips[2] = tips[NOT_PUBLISHED] = look.why
            keys[NOT_PUBLISHED], keys[TO_FIT] = look.not_published / max(look.scored, 1), look.fits
        tips[FROM] = e.origin
        return Line(cells, keys, tips, colors, data=e)

    def _fill_groups(self, entries) -> None:
        rows, note = self.panel.missing_groups()
        self.side.setVisible(bool(rows))
        if rows:
            self.groups.set_lines([Line([g.name, str(g.needed_by), str(g.alone)], {1: g.needed_by, 2: g.alone}, data=g) for g in rows])
            self.group_note.setText(note)

    def _on_group(self, *_a) -> None:
        """A missing group picks the molecules that need it."""
        names = {ln.data.name for ln in self.groups.picked()}
        if names:
            self.table.select_lines(lambda e: bool(names & set(e.missing)))

    def _on_selection(self, *_a) -> None:
        if not self._filling:
            self.remove_btn.setEnabled(bool(self.selected()))
            self.selectionChanged.emit()

    def _on_current(self, index, _old=None) -> None:
        line = self.table.line_at(index)
        if line is not None and not self._filling:
            self._picking = True                                     # the click itself selects, also with Ctrl or Shift
            try:
                self.entryPicked.emit(line.data)
            finally:
                self._picking = False

    def show_current(self) -> None:
        """Select the row the dock and the views are about when that changed, unless several rows are selected."""
        e, before, self._marked = self.panel.current, self._marked, self.panel.current
        if self._filling or self._picking or e is None:
            return
        rows = self.selected()
        if len(rows) > 1 or (rows and (rows[0] is e or e is before)):
            return
        self._filling = True
        try:
            self._start_at(e)
            self.table.select_lines(lambda x: x is e)
        finally:
            self._filling = False
        self.remove_btn.setEnabled(bool(self.selected()))

    def _start_at(self, e) -> None:
        """Shift+click and the arrow keys start at the row of ``e``. This selects or, with Ctrl held, deselects too: set the selection after."""
        at = next((i for i, ln in enumerate(self.table.shown()) if ln.data is e), None)
        if at is not None:
            self.table.setCurrentIndex(self.table.proxy.index(at, 0))

    def _on_double(self, index) -> None:
        if (line := self.table.line_at(index)) is not None:
            self.opened.emit(line.data)


# ---------------------------------------------------------------------------------------------- One molecule
class ParameterTree(Copying, QTreeWidget):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("ff_parameters")
        self.setHeaderLabels(["Parameter", "Atoms", "Value", "Status", "Source"])
        self.setAlternatingRowColors(True)
        self.setUniformRowHeights(True)
        self.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        for i, w in enumerate((190, 120, 270, 90)):
            self.setColumnWidth(i, w)
        self.add_copy_menu()

    def copy_text(self, headers: bool = False) -> str:
        items = sorted(self.selectedItems(), key=lambda it: self.visualItemRect(it).top())
        out = ["\t".join(self.headerItem().text(c) for c in range(self.columnCount()))] if headers and items else []
        return "\n".join(out + ["\t".join(it.text(c) for c in range(self.columnCount())) for it in items])


ATOMS = Qt.ItemDataRole.UserRole


class ParametersTab(QWidget):
    def __init__(self, panel, parent=None):
        super().__init__(parent)
        self.panel = panel
        self._rows: list = []
        self._marking = False              # the selection in the views is this tree's own doing
        self._for = None                                             # the entry ``_rows`` is of
        self._listed = None                                          # the entry the tree lists
        self.title = _gray("ff_parameters_title")
        self.find = _search("ff_parameters_find", "Find a type, a term or a source", self.fill)
        self.find.setMaximumWidth(260)
        self.odd = QCheckBox("Only what is not published")
        self.odd.setObjectName("ff_only_unpublished")
        self.odd.toggled.connect(lambda _on: self.fill())
        self.near = QCheckBox("Only the selected atoms")
        self.near.setObjectName("ff_only_selected")
        self.near.setToolTip("The parameters that the atoms selected in the 2D or 3D view take part in. Two selected atoms leave their bond "
                             "and every angle and torsion that holds both.")
        self.near.toggled.connect(lambda _on: self.fill())
        self.tree = ParameterTree()
        self.tree.currentItemChanged.connect(self._on_item)
        self.tree.itemClicked.connect(lambda it, _c: self._on_item(it))
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(2)
        lay.addLayout(_bar(self.title, self.find, self.odd, self.near, stretch=0))
        lay.addWidget(self.tree, 1)
        panel.win.selection.changed.connect(self._on_selection)
        self.fill()

    # ------------------------------------------------------------------ filling
    def show_entry(self) -> None:
        """The panel's current molecule changed (or its numbering in the view did)."""
        e = self.panel.current
        if e is not self._for:
            self._rows = FC.parameters(e) if e is not None and e.tm is not None else []
            self._for = e
        self.fill()

    def _wanted(self, row, sel: list[int]) -> list[tuple[int, ...]]:
        """The atoms or terms of ``row`` to list: all, or those the selected atoms take part in."""
        atoms = list(row.cells[0].atoms)
        if not self.near.isChecked():
            return atoms
        chosen = set(sel)
        if not chosen:
            return []
        return [t for t in atoms if (chosen <= set(t) or set(t) <= chosen)]

    def fill(self) -> None:
        e = self.panel.current
        tree = self.tree
        it = tree.currentItem() if self._listed is e else None
        at = (it.text(0), it.data(0, ATOMS)) if it is not None else None     # the selected line stays when only the numbers change
        self._listed = e
        tree.blockSignals(True)
        try:
            tree.clear()
            if e is None:
                self.title.setText("No molecule: select one in the Molecules list.")
                return
            if e.tm is None:
                self.title.setText(f"{e.name}: refused. {e.error}")
                return
            unit = self.panel.unit()
            back = self.panel.view_to_entry() if self.near.isChecked() else None
            sel = [back[i] for i in self.panel.win.selection.atoms if i in back] if back else []
            mapping = self.panel.mapping()
            words = self.find.text().lower().split()
            shown = 0
            for kind in FC.KINDS:
                rows = [r for r in self._rows if r.kind == kind]
                items, uses = [], 0
                for r in rows:
                    c = r.cells[0]
                    if self.odd.isChecked() and c.status == A.PUBLISHED:
                        continue
                    if words and not all(w in f"{r.name} {c.source} {c.status}".lower() for w in words):
                        continue
                    if terms := self._wanted(r, sel):
                        items.append(self._item(r, c, terms, e, unit, mapping))
                        uses += len(terms)
                if not items:
                    continue
                head = QTreeWidgetItem([FC.KIND_LABELS[kind], f"{uses}", f"{len(items)} value{'s' if len(items) != 1 else ''}"])
                f = head.font(0)
                f.setBold(True)
                head.setFont(0, f)
                head.addChildren(items)
                tree.addTopLevelItem(head)
                head.setExpanded(True)
                shown += len(items)
                if at is not None:
                    for it in (x for i in items for x in (i, *(i.child(k) for k in range(i.childCount())))):
                        if (it.text(0), it.data(0, ATOMS)) == at:
                            tree.setCurrentItem(it)
                            tree.scrollToItem(it)
            what = f"{e.name} · {self.panel.look(e).forcefield} · {e.grade}"
            if self.near.isChecked() and not sel:
                self.title.setText(f"{what}: select atoms in the 2D or 3D view")
            else:
                self.title.setText(f"{what}: {shown} of {len(self._rows)} parameters" if shown != len(self._rows) else
                                   f"{what}: {shown} parameters")
        finally:
            tree.blockSignals(False)

    def _item(self, row, c, terms, e, unit, mapping) -> QTreeWidgetItem:
        names = [atom_names(e.tm.elements, t, mapping) for t in terms]
        it = QTreeWidgetItem([row.name, names[0] if len(names) == 1 else f"{len(names)} places", FC.value_text(c, unit), c.status, c.source])
        it.setData(0, ATOMS, [list(t) for t in terms])
        it.setToolTip(3, STATUS_TIPS.get(c.status, ""))
        it.setToolTip(4, c.source)
        if color := pick(STATUS_COLORS.get(c.status), self):
            it.setForeground(3, QBrush(color))
        if len(names) > 1:
            for t, n in zip(terms, names, strict=True):
                child = QTreeWidgetItem(["", n])
                child.setData(0, ATOMS, [list(t)])
                it.addChild(child)
        return it

    # ------------------------------------------------------------------ the views
    def _on_item(self, item, _old=None) -> None:
        groups = item.data(0, ATOMS) if item is not None else None
        if not groups:
            return
        self._marking = True
        try:
            self.panel.mark([i for g in groups for i in g])
        finally:
            self._marking = False

    def _on_selection(self, _atoms) -> None:
        if self.near.isChecked() and not self._marking and self.isVisible():
            self.fill()


# ---------------------------------------------------------------------------------------------------- Compare
def disagree(row) -> bool:
    """Whether two molecules that both have this parameter have different values of it (a missing one is no disagreement)."""
    have = [c for c in row.cells if c is not None]
    return any(not FC.same_value(row.kind, have[0], c) for c in have[1:])


class CompareTab(QWidget):
    def __init__(self, panel, parent=None):
        super().__init__(parent)
        self.panel = panel
        self.comparison = None
        self.rows: list = []
        self.entries: list = []
        self._stale = True
        self.by = QComboBox()
        self.by.setObjectName("ff_compare_by")
        for key, text in (("auto", "Automatic"), ("name", "By parameter name"), ("atoms", "By atoms")):
            self.by.addItem(text, key)
        self.by.setToolTip("By atoms: the same molecule with other parameters, atom for atom, whatever the types are called.\n"
                           "By parameter name: different molecules, one line for each type and term.\nAutomatic takes the one that fits.")
        self.by.currentIndexChanged.connect(lambda _i: self.refresh())
        self.show_box = QComboBox()
        self.show_box.setObjectName("ff_compare_show")
        for key, text in (("all", "Everything"), ("differ", "Only what differs"), ("shared", "Only what all have")):
            self.show_box.addItem(text, key)
        self.show_box.currentIndexChanged.connect(lambda _i: self.fill())
        self.kind = kind_box("ff_compare_kind", self.fill)
        self.find = _search("ff_compare_find", "Find", self.fill)
        self.find.setMaximumWidth(180)
        self.count = _gray("ff_compare_count")
        self.save_btn = _button("Save table...", "ff_compare_save", "The lines shown here as a CSV or Markdown file", lambda: panel.save_comparison(self))
        self.table = Grid([Col("Kind", 96), Col("Parameter", 210)], "ff_compare", rows=False)
        self.table.clicked.connect(self._on_cell)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(2)
        lay.addLayout(_bar("Line up", self.by, "Show", self.show_box, self.kind, self.find, self.count, self.save_btn, stretch=6))
        lay.addWidget(self.table, 1)

    def showEvent(self, event) -> None:  # noqa: N802 - Qt's name
        super().showEvent(event)
        if self._stale:
            self.refresh()

    def touch(self) -> None:
        """What there is to compare changed: line it up again now, or when the tab is next looked at."""
        self._stale = True
        if self.isVisible():
            self.refresh()

    def refresh(self) -> None:
        self._stale = False
        chosen, self.scope = self.panel.to_compare()
        typed = [e for e in chosen if e.tm is not None]
        self.entries = typed[:MAX_COLUMNS]
        self.cut = len(typed) - len(self.entries)
        self.refused = len(chosen) - len(typed)
        self.comparison = FC.compare(self.entries, self.by.currentData()) if self.entries else None
        self.fill()

    def fill(self) -> None:
        c = self.comparison
        self.save_btn.setEnabled(c is not None)
        if c is None:
            self.rows = []
            self.table.set_lines([])
            self.count.setText("Nothing to compare yet: get the parameters of two molecules, or of one with two force fields.")
            return
        kinds = [k] if (k := self.kind.currentData()) else None
        self.rows = FC.select(c, self.show_box.currentData(), kinds, self.find.text())
        unit = self.panel.unit()
        tint = QColor(255, 175, 0, 60 if is_dark(self) else 52)
        gray = QColor("gray")
        grades = Line(["Grade", ""], {0: -1}, {1: "How much of each molecule's parameters comes from published tables"})
        for j, e in enumerate(self.entries, start=2):
            grades.cells.append(e.grade)
            grades.tips[j] = e.grade_why
            grades.colors[j] = pick(GRADE_COLORS.get(e.grade), self) or gray
        lines = [grades]
        for r in self.rows:
            clash = disagree(r)
            ln = Line([FC.KIND_LABELS[r.kind], r.name], {0: FC.KINDS.index(r.kind)}, data=r)
            for j, (cell, text) in enumerate(zip(r.cells, FC.row_texts(r, unit), strict=True)):
                col = j + 2
                if cell is None:
                    ln.cells.append("none")
                    ln.colors[col] = gray
                else:
                    ln.cells.append(text)
                    ln.keys[col] = float(cell.values[0]) if cell.values else 0.0
                    ln.tips[col] = "\n".join(x for x in (text, f"{cell.label}, used {cell.count} times", cell.status, cell.source) if x)
                    if color := pick(STATUS_COLORS.get(cell.status), self):
                        ln.colors[col] = color
                if clash and cell is not None:
                    ln.fills[col] = tint
            lines.append(ln)
        width = 200 if len(c.headings) > 2 else 270
        self.table.set_lines(lines, [Col("Kind", 96), Col("Parameter", 210)] + [Col(h, width) for h in c.headings])
        n, clash = len(c.headings), sum(disagree(r) for r in c.rows)
        bits = [self.scope, f"{len(c.rows)} parameters" + (f": {sum(not r.missing for r in c.rows)} in {'both' if n == 2 else 'every one'}, "
                                                           f"{clash} with different values" if n > 1 else "")]
        if len(self.rows) != len(c.rows):
            bits.append(f"{len(self.rows)} shown")
        if self.refused:
            bits.append(f"{self.refused} refused left out")
        if self.cut:
            bits.append(f"the first {MAX_COLUMNS}; {self.cut} left out")
        text = ". ".join(bits) + "."
        if n == 1:
            text = "One column. For more, press All molecules, or press Selected molecules, choose another force field and press it again."
        self.count.setText(text)
        self.count.setToolTip("\n".join(x for x in (text, c.note) if x))

    def _on_cell(self, index) -> None:
        """A value marks its atoms in the view, on the molecule of its column."""
        line, col = self.table.line_at(index), index.column() - 2
        if line is None or line.data is None or not 0 <= col < len(self.entries):
            return
        cell = line.data.cells[col]
        if cell is not None:
            self.panel.set_current(self.entries[col], show=True)
            self.panel.mark([i for t in cell.atoms for i in t])


# ------------------------------------------------------------------------------------------ Published values
class PublishedTab(QWidget):
    def __init__(self, panel, parent=None):
        super().__init__(parent)
        from ..md import ff_catalog as CAT

        self.CAT = CAT
        self.panel = panel
        self.values: list = []
        self._key = None
        self._error = ""
        self.box = QComboBox()
        self.box.setObjectName("ff_published_set")
        for ff in CAT.force_fields():
            if ff.has_table:
                self.box.addItem(ff.label, ff.key)
                self.box.setItemData(self.box.count() - 1, ff.covers, Qt.ItemDataRole.ToolTipRole)
        self.box.currentIndexChanged.connect(lambda _i: self.load())
        self.kind = kind_box("ff_published_kind", self.fill)
        self.find = _search("ff_published_find", "Find an atom type, a term, a group or a paper", self.fill)
        self.count = _gray("ff_published_count")
        self.table = Grid([Col("Kind", 96), Col("Name", 170), Col("What it is", 250), Col("Value", 280), Col("Status", 90), Col("Source", 420)],
                          "ff_published")
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(2)
        lay.addLayout(_bar(self.box, self.kind, self.find, self.count, stretch=2))
        lay.addWidget(self.table, 1)

    def showEvent(self, event) -> None:  # noqa: N802 - Qt's name
        super().showEvent(event)
        if self._key is None:
            self.load()

    def load(self) -> None:
        """The table of the force field in the box; the general one only when it is on this computer already."""
        self._key = self.box.currentData()
        self._error = ""
        try:
            self.values = self.CAT.table(self._key, offline=True)
        except (OSError, ValueError, RuntimeError) as exc:       # foyer's table is not here yet
            self.values, self._error = [], str(exc)
        self.fill()

    def fill(self) -> None:
        kinds = [k] if (k := self.kind.currentData()) else None
        rows = self.CAT.find(self.values, self.find.text(), kinds)
        unit = self.panel.unit()
        lines = []
        for v in rows:
            c = v.cell
            ln = Line([FC.KIND_LABELS[v.kind], v.name, v.what, FC.value_text(c, unit), c.status, c.source],
                      {0: FC.KINDS.index(v.kind), 3: float(c.values[0]) if c.values else 0.0}, {4: STATUS_TIPS.get(c.status, "")})
            if color := pick(STATUS_COLORS.get(c.status), self):
                ln.colors[4] = color
            lines.append(ln)
        self.table.set_lines(lines)
        self.count.setText(self._error or (f"{len(rows)} of {len(self.values)} values" if len(rows) != len(self.values) else
                                           f"{len(rows)} values"))


def folder_icon(widget: QWidget):
    return widget.style().standardIcon(QStyle.StandardPixmap.SP_DirOpenIcon)
