"""A one-line label that ends in "..." where it is too narrow for its text, instead of cutting a word or wrapping. ``text()``
is always the whole text, and the tooltip shows it while it is cut (a tooltip set by the caller is kept). ``set_text(text,
*shorter)`` gives it shorter ways to say the same, tried in this order before the last of them is cut."""

from __future__ import annotations

import html

from PySide6.QtCore import QSize, Qt
from PySide6.QtGui import QPainter
from PySide6.QtWidgets import QLabel


class ElidedLabel(QLabel):
    def __init__(self, text: str = "", parent=None, mode=Qt.TextElideMode.ElideRight):
        super().__init__(text, parent)
        self._mode = mode
        self._own_tip = False
        self.shorter: tuple[str, ...] = ()
        self.least = ""
        self.setTextFormat(Qt.TextFormat.PlainText)

    def set_text(self, text: str, *shorter: str, least: str = "") -> None:
        """The text, and shorter ones for where it does not fit. ``least``: shown instead where the last of them would be cut to little
        more than this."""
        self.shorter, self.least = shorter, least
        self.setText(text)
        self.update()                              # the same text with other short ones

    def shown(self) -> str:
        """The text as it is drawn at this width."""
        width, fm = self.contentsRect().width(), self.fontMetrics()
        texts = (self.text(), *self.shorter)
        whole = next((t for t in texts if fm.horizontalAdvance(t) <= width), None)
        if whole is not None:
            return whole
        cut = fm.elidedText(texts[-1], self._mode, width)
        return cut if not self.least or len(cut) > len(self.least) + 5 else fm.elidedText(self.least, self._mode, width)

    def minimumSizeHint(self) -> QSize:
        hint = super().minimumSizeHint()
        return QSize(min(hint.width(), 4 * self.fontMetrics().averageCharWidth()), hint.height())

    def paintEvent(self, _event) -> None:
        text, tip = self.shown(), self.text()
        if "<" in tip:                             # a tooltip would take a name such as "<b>x</b>" for markup
            tip = f"<qt>{html.escape(tip)}</qt>"
        if text != self.text() and not self.toolTip():
            self._own_tip = True
            self.setToolTip(tip)
        elif self._own_tip and (text == self.text() or self.toolTip() != tip):
            self._own_tip = False
            self.setToolTip("" if text == self.text() else tip)
        p = QPainter(self)
        self.style().drawItemText(p, self.contentsRect(), int(self.alignment()), self.palette(), self.isEnabled(), text,
                                  self.foregroundRole())
