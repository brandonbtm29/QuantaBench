"""Tools > Monolayer calculator... (``chem.monolayer``): the close-packed monolayer of the selected molecule, of a
SMILES (a quick MMFF94s estimate on a worker thread) or of a typed projected area."""

from __future__ import annotations

import math

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFormLayout,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QVBoxLayout,
    QWidget,
)

from ..chem import monolayer as ML
from .forms import grow

ORIENTATION_LABELS = [("upright", "Upright (minimum projected area)"), ("flat", "Flat (maximum)"),
                      ("random", "Random (mean over orientations)"), ("typed", "Typed area")]
PACKING_LABELS = [("hexagonal", f"Hexagonal discs ({ML.HEXAGONAL:.4f})"),
                  ("rsa", f"Random sequential adsorption ({ML.RSA_JAMMING:.3f})"), ("custom", "Other")]


class MonolayerDialog(QDialog):
    """Modeless: it follows the selected molecule while "Follow the selection" is on."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("monolayerDialog")
        self.setWindowTitle("Monolayer calculator")
        self.descriptors: dict = {}
        self.source = ""
        self._busy = False
        self._filling = False

        self.follow = QCheckBox("Follow the selection")
        self.follow.setChecked(True)
        self.molecule = QLabel("No molecule: select a built one, estimate from a SMILES, or type an area.")
        self.molecule.setWordWrap(True)
        self.smiles = QLineEdit()
        self.smiles.setPlaceholderText("SMILES, e.g. OC(=O)C(F)(F)C(F)(F)C(F)(F)F")
        self.estimate = QPushButton("Estimate")
        self.estimate.setToolTip("Projected areas from up to 10 MMFF94s conformers, Boltzmann-weighted at 298 K, "
                                 "with the radii of Settings > Surfaces & radii (a build's refined conformers "
                                 "are better)")
        smiles_row = QHBoxLayout()
        smiles_row.addWidget(self.smiles, 1)
        smiles_row.addWidget(self.estimate)

        self.orientation = QComboBox()
        for key, label in ORIENTATION_LABELS:
            self.orientation.addItem(label, key)
        self.area = _spin(0.0, 1e5, 2, " Å²")
        self.area.setToolTip("Projected area of one molecule. Editing it makes the orientation 'Typed area'.")
        self.boltz = QCheckBox("Boltzmann average (else the lowest conformer)")
        self.boltz.setChecked(True)
        self.packing = QComboBox()
        for key, label in PACKING_LABELS:
            self.packing.addItem(label, key)
        self.packing.setToolTip("Share of the surface the molecules' shadows cover. Hexagonal discs: the densest "
                                "layer of upright chains. Random sequential adsorption: molecules that stick where "
                                "they land.")
        self.packing_value = _spin(0.01, 1.0, 4, "")
        self.packing_value.setValue(ML.HEXAGONAL)
        self.packing_value.setSingleStep(0.01)
        pack_row = QHBoxLayout()
        pack_row.addWidget(self.packing, 1)
        pack_row.addWidget(self.packing_value)
        self.molar_mass = _spin(0.0, 1e6, 2, " g/mol")
        self.amount = _spin(0.0, 1e12, 4, "")
        self.amount.setValue(1.0)
        self.amount_unit = QComboBox()
        self.amount_unit.addItems(["mg", "µmol"])
        amount_row = QHBoxLayout()
        amount_row.addWidget(self.amount, 1)
        amount_row.addWidget(self.amount_unit)
        self.surface = _spin(0.0, 1e12, 3, " m²")
        self.surface.setValue(1.0)
        self.surface.setToolTip("A surface to fill. A sorbent's BET area in m²/g gives the capacity per gram of "
                                "sorbent.")
        self.result = QLabel()
        self.result.setTextFormat(Qt.TextFormat.RichText)
        self.result.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.result.setWordWrap(True)

        form = grow(QFormLayout())
        form.addRow(self.follow)
        form.addRow("Molecule", self.molecule)
        form.addRow("Or a SMILES", _wrap(smiles_row))
        form.addRow("Orientation", self.orientation)
        form.addRow("Projected area", self.area)
        form.addRow("", self.boltz)
        form.addRow("Packing fraction", _wrap(pack_row))
        form.addRow("Molar mass", self.molar_mass)
        form.addRow("Amount", _wrap(amount_row))
        form.addRow("Surface", self.surface)
        buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        buttons.rejected.connect(self.close)
        lay = QVBoxLayout(self)
        lay.addLayout(form)
        lay.addWidget(self.result)
        lay.addWidget(buttons)

        self.estimate.clicked.connect(self._estimate)
        self.smiles.returnPressed.connect(self._estimate)
        self.orientation.currentIndexChanged.connect(self._fill_area)
        self.boltz.toggled.connect(self._fill_area)
        self.area.valueChanged.connect(self._area_edited)
        self.packing.currentIndexChanged.connect(self._packing_chosen)
        for w in (self.packing_value, self.molar_mass, self.amount, self.surface):
            w.valueChanged.connect(self.update_result)
        self.amount_unit.currentIndexChanged.connect(self.update_result)
        self.packing_value.setEnabled(False)
        self.update_result()

    # ------------------------------------------------------------------ inputs
    def use_result(self, res) -> None:
        """Take the areas of a built molecule (``MoleculeResult``); ignored while "Follow the selection" is off."""
        if res is None or not self.follow.isChecked():
            return
        d = getattr(res, "descriptors", None) or {}
        name = getattr(getattr(res, "input", None), "id", "") or "molecule"
        self.set_descriptors(d, name if _has_areas(d) else
                             f"{name} has no projected areas (built before they existed): estimate it from its SMILES")
        if not _has_areas(d):
            smi = getattr(getattr(res, "input", None), "smiles", "") or ""
            if smi:
                self.smiles.setText(smi)

    def set_descriptors(self, descriptors: dict, source: str) -> None:
        self.descriptors, self.source = dict(descriptors or {}), source
        self.molecule.setText(source)
        mw = self.descriptors.get("mol_weight")
        if isinstance(mw, (int, float)) and math.isfinite(mw):
            self.molar_mass.setValue(float(mw))
        if self.orientation.currentData() == "typed" and _has_areas(self.descriptors):
            self.orientation.setCurrentIndex(0)
        self._fill_area()

    def _estimate(self) -> None:
        smi = self.smiles.text().strip()
        if not smi or self._busy:
            return
        from . import workers

        self._busy = True
        self.estimate.setEnabled(False)
        self.molecule.setText(f"Estimating {smi} ...")
        radii_set, overrides = ML.settings_radii()

        def done(d):
            self._busy = False
            self.estimate.setEnabled(True)
            self.follow.setChecked(False)          # keep the estimate when another molecule is selected
            self.set_descriptors(d, f"{smi}: {ML.estimate_note(d, radii_set)}")

        def failed(msg):
            self._busy = False
            self.estimate.setEnabled(True)
            self.molecule.setText(f"Could not estimate {smi}: {msg}")

        # owned by the main window, whose close waits for its worker threads
        workers.start(workers.FunctionWorker(ML.descriptors_for_smiles, smi, 10, radii_set, overrides),
                      self.parent() or self, on_done=done, on_failed=failed)

    def _fill_area(self, *_args) -> None:
        key = self.orientation.currentData()
        if key == "typed":
            self.update_result()
            return
        suffix = "_boltz" if self.boltz.isChecked() else "_best"
        value = self.descriptors.get(ML.ORIENTATIONS[key] + suffix)
        self._filling = True
        self.area.setValue(float(value) if isinstance(value, (int, float)) and math.isfinite(value) else 0.0)
        self._filling = False
        self.update_result()

    def _area_edited(self, _value) -> None:
        if not self._filling and self.orientation.currentData() != "typed":
            self.orientation.blockSignals(True)
            self.orientation.setCurrentIndex(len(ORIENTATION_LABELS) - 1)
            self.orientation.blockSignals(False)
        self.update_result()

    def _packing_chosen(self, _index) -> None:
        key = self.packing.currentData()
        if key in ML.PACKINGS:
            self.packing_value.setValue(ML.PACKINGS[key])
        self.packing_value.setEnabled(key == "custom")
        self.update_result()

    # ------------------------------------------------------------------ output
    def layer(self) -> ML.Monolayer | None:
        """The monolayer the fields describe (None without a positive area)."""
        if self.area.value() <= 0:
            return None
        mw = self.molar_mass.value() or None
        return ML.Monolayer(self.area.value(), self.packing_value.value(), mw, self.orientation.currentData())

    def update_result(self, *_args) -> None:
        layer = self.layer()
        if layer is None:
            self.result.setText("<i>Needs a projected area.</i>")
            return
        unit = self.amount_unit.currentText()
        moles = None
        if self.amount.value() > 0:
            if unit == "mg":
                moles = self.amount.value() * 1e-3 / layer.molar_mass if layer.molar_mass else None
            else:
                moles = self.amount.value() * 1e-6
        s = layer.summary(moles, self.surface.value() or None)
        lines = [f"Area per molecule: <b>{s['area_per_molecule_A2']:.1f} Å²</b> "
                 f"({s['area_per_molecule_nm2']:.3f} nm², {s['molecules_per_nm2']:.2f} molecules/nm²)",
                 f"Γmax: <b>{s['gamma_max_umol_m2']:.3f} µmol/m²</b> ({s['gamma_max_mol_m2']:.3e} mol/m²"
                 + (f", {s['gamma_max_mg_m2']:.3f} mg/m²)" if s["gamma_max_mg_m2"] is not None else ")")]
        if "area_covered_m2" in s:
            lines.append(f"{self.amount.value():g} {unit} covers {s['area_covered_m2']:.4g} m²")
        elif self.amount.value() > 0:
            lines.append(f"{self.amount.value():g} {unit}: needs the molar mass")
        if "fits_umol" in s:
            mg = f" = {s['fits_mg']:.4g} mg" if s.get("fits_mg") is not None else ""
            lines.append(f"{self.surface.value():g} m² holds {s['fits_umol']:.4g} µmol{mg}")
        lines.append("<span style='color:gray'>An upper bound: charged head groups, counter-ions and water keep "
                     "real monolayers looser.</span>")
        self.result.setText("<br>".join(lines))


def _has_areas(d: dict) -> bool:
    v = (d or {}).get("proj_area_min_A2_boltz")
    return isinstance(v, (int, float)) and math.isfinite(v)


def _spin(lo: float, hi: float, decimals: int, suffix: str) -> QDoubleSpinBox:
    w = QDoubleSpinBox()
    w.setRange(lo, hi)
    w.setDecimals(decimals)
    w.setSuffix(suffix)
    w.setKeyboardTracking(False)
    return w


def _wrap(layout) -> QWidget:
    w = QWidget()
    layout.setContentsMargins(0, 0, 0, 0)
    w.setLayout(layout)
    return w
