"""A one-line label that ends in "..." where it is too narrow for its text, instead of cutting a word or wrapping. ``text()``
is always the whole text, and the tooltip shows it while it is cut (a tooltip set by the caller is kept)."""

from __future__ import annotations

from PySide6.QtCore import QSize, Qt
from PySide6.QtGui import QPainter
from PySide6.QtWidgets import QLabel


class ElidedLabel(QLabel):
    def __init__(self, text: str = "", parent=None, mode=Qt.TextElideMode.ElideRight):
        super().__init__(text, parent)
        self._mode = mode
        self._own_tip = False
        self.setTextFormat(Qt.TextFormat.PlainText)

    def shown(self) -> str:
        """The text as it is drawn at this width."""
        return self.fontMetrics().elidedText(self.text(), self._mode, self.contentsRect().width())

    def minimumSizeHint(self) -> QSize:
        hint = super().minimumSizeHint()
        return QSize(min(hint.width(), 4 * self.fontMetrics().averageCharWidth()), hint.height())

    def paintEvent(self, _event) -> None:
        text = self.shown()
        if text != self.text() and not self.toolTip():
            self._own_tip = True
            self.setToolTip(self.text())
        elif self._own_tip and (text == self.text() or self.toolTip() != self.text()):
            self._own_tip = False
            self.setToolTip("" if text == self.text() else self.text())
        p = QPainter(self)
        self.style().drawItemText(p, self.contentsRect(), int(self.alignment()), self.palette(), self.isEnabled(), text,
                                  self.foregroundRole())
