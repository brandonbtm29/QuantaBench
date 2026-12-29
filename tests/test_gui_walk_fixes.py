"""What the macOS walk-through of 2026-12-24 found (UI-13): the workspace icons at 2x, form fields that fill their row, a Machines panel
that scrolls, and plots in the window's colours before their first result."""

import pytest
from conftest import HAS_DISPLAY

pytest.importorskip("PySide6")
pytestmark = pytest.mark.skipif(not HAS_DISPLAY, reason="needs a display (run under xvfb-run on Linux)")


def _app():
    from PySide6.QtWidgets import QApplication

    return QApplication.instance() or QApplication([])


def test_the_workspace_icons_fill_their_2x_pixmap():
    """A Retina screen takes the 2x pixmap. It used to hold the icon at twice its size, so only its top left quarter was seen."""
    pytest.importorskip("PySide6.QtSvg")
    from PySide6.QtCore import QSize

    from quantabench.gui import workspaces

    _app()
    ic = workspaces.icon("library", "#000000", 28)
    sizes = sorted(s.width() for s in ic.availableSizes())
    assert sizes == [28, 56]
    for scale in (1, 2):
        img = ic.pixmap(QSize(28, 28), float(scale)).toImage()
        size = 28 * scale
        assert img.width() == size
        half = size // 2
        drawn = [(x, y) for x in range(size) for y in range(size) if img.pixelColor(x, y).alpha() > 60]
        assert drawn
        # the library icon ends with a leaning book at the right: ink in the right half, and none beyond 24/24 of the box
        assert any(x > half + size // 4 for x, _y in drawn)
        assert max(y for _x, y in drawn) < size * 22 / 24


def test_form_fields_fill_their_row_on_every_system():
    from PySide6.QtWidgets import QFormLayout

    from quantabench.gui import forms
    from quantabench.gui.partition_dialog import PartitionDialog

    _app()
    form = forms.grow(QFormLayout())
    assert form.fieldGrowthPolicy() == QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow
    d = PartitionDialog()
    try:
        d.show()
        _app().processEvents()
        assert all(f.fieldGrowthPolicy() == QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow for f in d.findChildren(QFormLayout))
        assert d.smiles.width() > d.width() * 0.6                      # the SMILES field takes the row (a third of it on macOS before)
    finally:
        d.close()


def test_the_structure_plots_start_in_the_windows_colours():
    pytest.importorskip("pyqtgraph")
    from quantabench.gui.liquid_structure_dialog import LiquidStructureDialog

    _app()
    d = LiquidStructureDialog()
    try:
        base = d.palette().base().color()
        for w in d.plots.values():
            assert w.backgroundBrush().color().name() == base.name()
    finally:
        d.close()


def test_the_machines_panel_scrolls_instead_of_widening_the_window(tmp_path):
    from PySide6.QtWidgets import QScrollArea

    from quantabench import settings as sm
    from quantabench.gui.main_window import MainWindow

    app = _app()
    w = MainWindow(sm.Settings(output_dir=str(tmp_path)))
    try:
        panel = w.machines_panel
        assert panel.findChild(QScrollArea, "machines_scroll") is not None
        assert panel.table.window() is w and panel.refresh_btn.isEnabled()
        assert panel.minimumSizeHint().width() < 300 and panel.minimumSizeHint().height() < 300
        assert w.simulate_panel.ovito_btn.text() == "OVITO viewport" and "OVITO" in w.simulate_panel.ovito_btn.toolTip()
    finally:
        w.close()
        for _ in range(200):
            app.processEvents()
            if w.closed:
                break
