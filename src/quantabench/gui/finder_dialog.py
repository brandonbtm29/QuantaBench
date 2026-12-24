"""Tools > Find a property... (``finder``, FIND-1): type what you want to know; the window lists the ways QuantaBench gets it,
with how good each is, how long it takes, the command for the selected molecule, and a button that opens the right place."""

from __future__ import annotations

import html

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QApplication,
    QDialog,
    QFrame,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QPushButton,
    QScrollArea,
    QSplitter,
    QVBoxLayout,
    QWidget,
)

from .. import finder as F

#: what a route's button says and does, by the start of its action
BUTTONS = {"pipeline": "Show in the Pipeline", "dialog": "Open", "md": "Set it up in Simulate", "dock": "Show"}
COLORS = {F.MEASURED: "#2e7d32", F.ESTIMATE: "#8d6e00", F.QUANTUM: "#1565c0", F.MD: "#6a1b9a"}


def go(win, action: str) -> bool:
    """Open the place ``action`` names in ``win`` (``finder``'s docstring lists them). Nothing starts by itself."""
    what, _, arg = action.partition(":")
    if what == "dialog":
        {"monolayer": win.show_monolayer_calculator, "measured": win.show_measured_properties,
         "partition": win.show_partition_coefficients, "bonds": win.show_bond_strengths,
         "isotherm": win.show_isotherm, "binding": win.show_binding_energy,
         "pka": win.show_pka, "sheet": win.show_sheet}[arg]()
        return True
    if what == "md":
        if arg == "surface":
            win.open_surface_builder()
            return True
        win.workspaces.switch("simulate")
        panel = win.simulate_panel
        panel.kind.setCurrentIndex(max(0, panel.kind.findData(arg)))
        panel.use_selected(force=True)
        _front(win.simulate_dock)
        return True
    if what == "dock":
        win.workspaces.switch("analyze")
        _front(win.workspaces.dock(arg))
        return True
    if what == "pipeline":
        win.workspaces.switch("calculate")
        _front(win.pipeline_dock)
        if arg:
            stage, box = {"freq": ("properties", win.w_freq), "qm": ("qm", win.w_qm_on)}[arg]
            win.stage_accordion.open(stage)
            box.setChecked(box.isEnabled())
            from .help_search import Flash

            Flash(box)
        return True
    return False


def _front(dock) -> None:
    if dock is not None:
        dock.show()
        dock.raise_()


class RouteCard(QFrame):
    """One way to the property."""

    def __init__(self, route: F.Route, smiles: str, on_go, parent=None):
        super().__init__(parent)
        self.setFrameShape(QFrame.Shape.StyledPanel)
        self.route = route
        lay = QVBoxLayout(self)
        head = QLabel(f"<b style='color:{COLORS[route.kind]}'>{F.KINDS[route.kind]}</b> · {html.escape(route.how)}")
        head.setWordWrap(True)
        lay.addWidget(head)
        body = QLabel(f"{html.escape(route.good)}<br><span style='color:gray'>Time: {html.escape(route.time)}. Result: "
                      f"{html.escape(route.gives)}</span>")
        body.setWordWrap(True)
        lay.addWidget(body)
        row = QHBoxLayout()
        self.command = QLineEdit(F.command(route, smiles))
        self.command.setReadOnly(True)
        self.command.setCursorPosition(0)
        self.command.setToolTip("The same on the command line")
        self.command.setAccessibleName("Command")
        copy = QPushButton("Copy")
        copy.setToolTip("Copy the command")
        copy.setAutoDefault(False)
        copy.clicked.connect(lambda: QApplication.clipboard().setText(self.command.text()))
        row.addWidget(self.command, 1)
        row.addWidget(copy)
        if route.action:
            self.go_btn = QPushButton(BUTTONS[route.action.partition(":")[0]])
            self.go_btn.setObjectName("finder_go")
            self.go_btn.setAutoDefault(False)
            self.go_btn.setToolTip("Opens the place for it; nothing starts by itself")
            self.go_btn.clicked.connect(lambda: on_go(route.action))
            row.addWidget(self.go_btn)
        lay.addLayout(row)


class FinderDialog(QDialog):
    """Modeless. ``search(text)`` fills the list, ``show_property(key)`` the right side."""

    def __init__(self, win=None):
        super().__init__(win)
        self.win = win
        self.setObjectName("finderDialog")
        self.setWindowTitle("Find a property")
        self.resize(860, 560)
        self.smiles = ""
        self.cards: list[RouteCard] = []

        self.field = QLineEdit()
        self.field.setObjectName("finder_field")
        self.field.setPlaceholderText("What do you want to know? For example: heat of vaporization, log P, surface pressure")
        self.field.setClearButtonEnabled(True)
        self.field.textChanged.connect(self.search)
        self.field.returnPressed.connect(lambda: self.list.setFocus())
        self.list = QListWidget()
        self.list.setObjectName("finder_list")
        self.list.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.list.setTextElideMode(Qt.TextElideMode.ElideRight)
        self.list.currentItemChanged.connect(lambda item, _old: self._show_item(item))
        self.page = QWidget()
        self.page_lay = QVBoxLayout(self.page)
        self.page_lay.setAlignment(Qt.AlignmentFlag.AlignTop)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.Shape.NoFrame)
        scroll.setWidget(self.page)
        split = QSplitter()
        split.addWidget(self.list)
        split.addWidget(scroll)
        split.setStretchFactor(1, 1)
        split.setSizes([300, 560])
        lay = QVBoxLayout(self)
        lay.addWidget(self.field)
        lay.addWidget(split, 1)
        self.search("")

    # ------------------------------------------------------------------ the list
    def search(self, text: str) -> None:
        found, missing = F.search(text)
        self.list.blockSignals(True)
        self.list.clear()
        for p in found:
            item = QListWidgetItem(p.name)
            item.setData(Qt.ItemDataRole.UserRole, ("property", p.key))
            item.setToolTip(p.what)
            self.list.addItem(item)
        for m in missing:
            item = QListWidgetItem(f"{m.name} (not in QuantaBench)")
            item.setData(Qt.ItemDataRole.UserRole, ("missing", m.name))
            item.setForeground(self.palette().placeholderText())
            self.list.addItem(item)
        self.list.blockSignals(False)
        if self.list.count():
            self.list.setCurrentRow(0)
        else:
            self._show_item(None)

    def _show_item(self, item) -> None:
        kind, key = item.data(Qt.ItemDataRole.UserRole) if item is not None else ("", "")
        if kind == "property":
            self.show_property(key)
        else:
            m = next((m for m in F.MISSING if m.name == key), None)
            self._clear()
            self._label(f"<h3>{html.escape(m.name)}</h3>{html.escape(m.why)}" if m else
                        "Nothing here goes by that name. Try another word, or Help > User guide.")

    # ------------------------------------------------------------------ the page
    def _clear(self) -> None:
        self.cards = []
        while self.page_lay.count():
            w = self.page_lay.takeAt(0).widget()
            if w is not None:
                w.setParent(None)
                w.deleteLater()

    def _label(self, text: str) -> QLabel:
        lab = QLabel(text)
        lab.setWordWrap(True)
        lab.setTextInteractionFlags(Qt.TextInteractionFlag.TextBrowserInteraction)
        lab.linkActivated.connect(self._link)
        self.page_lay.addWidget(lab)
        return lab

    def show_property(self, key: str) -> None:
        p = F.get(key)
        self._clear()
        units = f" <span style='color:gray'>({html.escape(p.units)})</span>" if p.units else ""
        self._label(f"<h3 style='margin-bottom:2px'>{html.escape(p.name)}{units}</h3>{html.escape(p.what)}"
                    f" <a href='guide:{p.section}'>The recipe</a>")
        for r in p.routes:
            card = RouteCard(r, self.smiles, self._go)
            self.cards.append(card)
            self.page_lay.addWidget(card)

    def use_smiles(self, smiles: str) -> None:
        """The molecule the commands are shown for."""
        if smiles != self.smiles:
            self.smiles = smiles
            for c in self.cards:
                c.command.setText(F.command(c.route, smiles))
                c.command.setCursorPosition(0)

    def _go(self, action: str) -> None:
        if self.win is not None:
            go(self.win, action)

    def _link(self, url: str) -> None:
        if self.win is not None and url.startswith("guide:"):
            self.win.show_user_guide(F.RECIPES, url.partition(":")[2])


def show_for(win, smiles: str = "", text: str | None = None) -> FinderDialog:
    """The window's one dialog, with the commands for ``smiles``."""
    dlg = getattr(win, "_finder_dialog", None)
    if dlg is None:
        dlg = win._finder_dialog = FinderDialog(win)
    dlg.use_smiles(smiles)
    if text is not None:
        dlg.field.setText(text)
    dlg.show()
    dlg.raise_()
    dlg.activateWindow()
    dlg.field.setFocus()
    dlg.field.selectAll()
    return dlg


def help_search_items(win) -> list:
    """Help > Search's results for the properties: Enter opens the window at that property."""
    from .help_search import Item

    return [Item("property", p.name, "Find a property", p.what, keywords=p.words, target=p.key,
                 opener=lambda p=p: win.show_property_finder(text=p.name)) for p in F.PROPERTIES]


def install(win) -> None:
    from . import help_search

    help_search.register(help_search_items)
