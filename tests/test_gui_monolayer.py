"""Tools > Monolayer calculator (gui.monolayer_dialog): a molecule's areas fill the fields per orientation, a typed
area switches to "Typed area", the packing choices and the results line."""

import pytest
from conftest import HAS_DISPLAY

pytest.importorskip("PySide6")
pytestmark = pytest.mark.skipif(not HAS_DISPLAY,
                                reason="needs a display (run under xvfb-run on Linux)")

DESC = {"proj_area_min_A2_boltz": 37.2, "proj_area_max_A2_boltz": 62.7, "proj_area_mean_A2_boltz": 54.1,
        "proj_area_min_A2_best": 32.0, "proj_area_max_A2_best": 64.8, "proj_area_mean_A2_best": 55.6,
        "mol_weight": 414.07}


def _app():
    from PySide6.QtWidgets import QApplication

    return QApplication.instance() or QApplication([])


def test_dialog_follows_a_result_and_computes():
    from types import SimpleNamespace

    from quantabench.chem import monolayer as ML
    from quantabench.gui.monolayer_dialog import MonolayerDialog

    _app()
    dlg = MonolayerDialog()
    assert dlg.layer() is None and "Needs a projected area" in dlg.result.text()
    dlg.use_result(SimpleNamespace(descriptors=DESC, input=SimpleNamespace(id="PFOA", smiles="")))
    assert dlg.molecule.text() == "PFOA"
    assert dlg.area.value() == pytest.approx(37.2)                         # upright, Boltzmann average
    assert dlg.molar_mass.value() == pytest.approx(414.07)
    layer = dlg.layer()
    assert layer.packing == pytest.approx(ML.HEXAGONAL, abs=1e-4)
    assert f"{layer.gamma_max_umol_m2:.3f} µmol/m²" in dlg.result.text()
    dlg.orientation.setCurrentIndex(1)                                     # flat
    assert dlg.area.value() == pytest.approx(62.7)
    dlg.boltz.setChecked(False)
    assert dlg.area.value() == pytest.approx(64.8)
    dlg.area.setValue(40.0)                                                # a typed area
    assert dlg.orientation.currentData() == "typed" and dlg.layer().projected_area_A2 == 40.0
    dlg.packing.setCurrentIndex(1)                                         # random sequential adsorption
    assert dlg.layer().packing == pytest.approx(ML.RSA_JAMMING)
    assert not dlg.packing_value.isEnabled()
    dlg.packing.setCurrentIndex(2)
    assert dlg.packing_value.isEnabled()
    dlg.surface.setValue(1000.0)
    assert "1000 m² holds" in dlg.result.text()
    dlg.follow.setChecked(False)                                           # no longer follows the selection
    dlg.use_result(SimpleNamespace(descriptors={}, input=SimpleNamespace(id="other", smiles="C")))
    assert dlg.molecule.text() == "PFOA"
    dlg.close()


def test_estimate_from_a_smiles_runs_off_the_gui_thread():
    import time

    from quantabench.gui.monolayer_dialog import MonolayerDialog

    app = _app()
    dlg = MonolayerDialog()
    dlg.smiles.setText("FC(F)(F)F")
    dlg.estimate.click()
    end = time.monotonic() + 60
    while not dlg.estimate.isEnabled() and time.monotonic() < end:
        app.processEvents()
        time.sleep(0.02)
    assert dlg.estimate.isEnabled()
    assert dlg.molecule.text().startswith("FC(F)(F)F: 1 MMFF94s conformer,")
    assert not dlg.follow.isChecked()                          # the estimate stays when the selection changes
    assert 15 < dlg.area.value() < 20 and dlg.molar_mass.value() == pytest.approx(88.0, abs=0.1)
    dlg.close()
