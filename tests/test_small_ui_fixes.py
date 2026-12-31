"""Small fixes found while taking the User guide's pictures (FIX-12): a label that ends in "...", 0.00 for two conformers that
are the same, no traceback when the reader of the output has gone."""

import subprocess
import sys

import pytest
from conftest import HAS_DISPLAY

from quantabench import units


def test_identical_conformers_read_zero():
    d = units.EnergyDisplay()
    assert d.text(6.7e-9, units.KCAL) == "0.00" and d.text(-6.7e-9, units.KCAL) == "0.00"
    assert d.text(0.0007, units.KCAL) == "2.93e-03"                 # small, but a difference
    assert d.text(0.0, units.KCAL) == "0.00" and d.text(1.0, units.KCAL) == "4.18"


@pytest.mark.skipif(sys.platform == "win32", reason="a closed pipe raises something else there")
def test_a_closed_pipe_leaves_no_traceback():
    p = subprocess.Popen([sys.executable, "-m", "quantabench", "methods"], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    p.stdout.readline()
    p.stdout.close()                                                 # what head -1 does
    err = p.stderr.read().decode()
    p.stderr.close()
    assert p.wait(60) in (0, 1) and "Traceback" not in err and "BrokenPipe" not in err


@pytest.mark.skipif(not HAS_DISPLAY, reason="needs a display (run under xvfb-run on Linux)")
def test_elided_label():
    pytest.importorskip("PySide6")
    from PySide6.QtWidgets import QApplication

    from quantabench.gui.elided_label import ElidedLabel

    app = QApplication.instance() or QApplication([])
    text = "C6F14 · FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"
    lab = ElidedLabel(text)
    lab.resize(120, 20)
    lab.show()
    app.processEvents()
    lab.repaint()
    assert lab.text() == text and lab.shown().endswith("…") and lab.toolTip() == text
    lab.resize(1200, 20)
    lab.repaint()
    assert lab.shown() == text and lab.toolTip() == ""
    lab.resize(60, 20)
    for name in ("perfluorobutanesulfonic acid", "perfluorooctanoic acid", "perfluorohexanoic acid"):     # it follows its text
        lab.setText(name)
        lab.repaint()
        assert lab.shown() != name and lab.toolTip() == name
    lab.setText("PFOA")
    lab.repaint()
    assert lab.shown() == "PFOA" and lab.toolTip() == ""
    lab.setToolTip("mine")
    lab.setText(text)
    lab.resize(60, 20)
    lab.repaint()
    assert lab.toolTip() == "mine" and lab.minimumSizeHint().width() < 60
    lab.setToolTip("")
    lab.setText("<img src=x> is the name of another computer")     # plain text, in the tooltip too
    lab.repaint()
    assert lab.shown().endswith("…") and lab.toolTip() == "<qt>&lt;img src=x&gt; is the name of another computer</qt>"
    lab.resize(1200, 20)
    lab.repaint()
    assert lab.toolTip() == ""
    lab.close()
