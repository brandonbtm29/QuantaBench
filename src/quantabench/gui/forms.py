"""Form layouts that look the same on every system. On macOS a ``QFormLayout`` keeps its fields at their size hint and centres
the form, so a SMILES field is a few characters wide and a list's text is cut; here the fields take the row's width as they do on Windows
and Linux. The labels keep the system's own alignment."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QFormLayout


def grow(form: QFormLayout) -> QFormLayout:
    """``form`` with fields that fill their row, the form at the top left."""
    form.setFieldGrowthPolicy(QFormLayout.FieldGrowthPolicy.AllNonFixedFieldsGrow)
    form.setFormAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignTop)
    return form
