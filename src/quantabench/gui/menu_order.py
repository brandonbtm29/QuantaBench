"""The order of the View and the Tools menu (UI-11). Every panel adds its own entry when it is installed, so the menus grow in the order the panels
came; ``arrange`` puts them in the order a person looks for them, in groups. Entries it does not know keep their place at the end of their menu."""

from __future__ import annotations

from PySide6.QtGui import QAction
from PySide6.QtWidgets import QDockWidget, QMenu

#: View: what is on the screen, then the panels as the workspaces have them (dock object names), then their arrangement
FIRST = ("Workspace", "Show 2D", "Hydrogens in 2D", "Mouse mode", "Open in OVITO viewport")
PANELS = (("molecules", "modelkit", "sketch", "appearance"), ("pipeline", "simulate", "forcefield", "parameters", "jobs", "run_queue", "machines", "campaigns"),
          ("results", "spectra", "table", "plot", "surfaces", "library"))
#: Tools, by the key map's ids: where to begin, one molecule, many measurements, the app
TOOLS = (("find_property", "sheet", "measured"), ("pka", "partition", "bond_strengths", "binding"), ("monolayer", "isotherm", "compare_repeats"),
         ("settings", "controls", "hardware_report"))


def _menu(win, title: str) -> QMenu | None:
    return next((a.menu() for a in win.menuBar().actions() if a.menu() is not None and a.text().replace("&", "") == title), None)


def _refill(menu: QMenu, groups: list[list[QAction]]) -> None:
    """The menu's actions in these groups, a line between them; nothing is deleted but the old lines."""
    for a in menu.actions():
        menu.removeAction(a)
        if a.isSeparator():
            a.deleteLater()
    for i, group in enumerate(g for g in groups if g):
        if i:
            menu.addSeparator()
        for a in group:
            menu.addAction(a)


def _sorted(actions: list[QAction], place) -> tuple[dict[int, list[QAction]], list[QAction]]:
    """({group: its actions in order}, the ones without a place)."""
    found: dict[int, list[tuple[int, QAction]]] = {}
    rest = []
    for a in actions:
        at = place(a)
        if at is None:
            rest.append(a)
        else:
            found.setdefault(at[0], []).append((at[1], a))
    return {g: [a for _i, a in sorted(x, key=lambda t: t[0])] for g, x in found.items()}, rest


def _where(groups, key: str) -> tuple[int, int] | None:
    return next(((g, names.index(key)) for g, names in enumerate(groups) if key in names), None)


def arrange_view(win) -> None:
    menu = _menu(win, "View")
    if menu is None:
        return
    docks = {d.toggleViewAction(): d.objectName() for d in win.findChildren(QDockWidget)}
    actions = [a for a in menu.actions() if not a.isSeparator()]

    def place(a: QAction):
        if a in docks:
            return _where(PANELS, docks[a]) or (len(PANELS), 0)
        text = a.text().replace("&", "")
        return next(((-1, i) for i, t in enumerate(FIRST) if text.startswith(t)), None)

    found, rest = _sorted(actions, place)
    _refill(menu, [found.get(-1, []), *(found.get(g, []) for g in range(len(PANELS) + 1)), rest])


def arrange_tools(win) -> None:
    menu = _menu(win, "Tools")
    if menu is None:
        return
    ids = {a: t for names in TOOLS for t in names for a in win.keymap.actions(f"tools.{t}")}
    found, rest = _sorted([a for a in menu.actions() if not a.isSeparator()], lambda a: _where(TOOLS, ids[a]) if a in ids else None)
    last = len(TOOLS) - 1
    _refill(menu, [*(found.get(g, []) for g in range(last)), rest, found.get(last, [])])


def arrange(win) -> None:
    arrange_view(win)
    arrange_tools(win)
