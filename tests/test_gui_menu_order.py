"""The View and Tools menus in the order one looks for things (UI-11)."""

import pytest
from test_gui_table import _app, _close, _window, needs_display

pytest.importorskip("PySide6")


def _texts(win, title):
    menu = next(a.menu() for a in win.menuBar().actions() if a.text().replace("&", "") == title)
    groups = [[]]
    for a in menu.actions():
        if a.isSeparator():
            groups.append([])
        else:
            groups[-1].append(a.text().replace("&", ""))
    return groups


@needs_display
def test_the_groups_of_the_two_menus(tmp_path):
    from PySide6.QtWidgets import QDockWidget

    app = _app()
    win = _window(tmp_path)
    try:
        view, tools = _texts(win, "View"), _texts(win, "Tools")
        assert all(view) and all(tools)                                                    # no two lines in a row, none at an end
        assert view[0][:4] == ["Workspace", "Show 2D", "Hydrogens in 2D", "Mouse mode"]
        assert view[1][0] == "Molecules" and view[2][:5] == ["Pipeline", "Simulate", "Force field", "Parameters", "Jobs"] and view[3][:4] == ["Results", "Spectra", "Table", "Plot"]
        flat = [t for g in view for t in g]
        assert len(flat) == len(set(flat)) and {"Reset layout", "Pop out panel", "Dock all panels"} <= set(view[-1])
        assert {d.toggleViewAction().text() for d in win.findChildren(QDockWidget)} <= set(flat)
        assert tools[0] == ["Find a property...", "Molecule sheet...", "Measured properties..."] and "pKa..." in tools[1]
        assert tools[-1] == ["Settings...", "Keyboard controls...", "Hardware report"] or tools[-1] == ["Keyboard controls...", "Hardware report"]
        before = view, tools
        from quantabench.gui import menu_order

        menu_order.arrange(win)
        assert (_texts(win, "View"), _texts(win, "Tools")) == before
    finally:
        _close(app, win)
