"""What lets the window fit a small screen (UI-14): the bars get smaller first, and only what cannot get smaller scrolls.

    WrapRow      buttons side by side that go on in a second row where the first is full
    ShortScroll  a widget at its full height where there is room, and with a scroll bar where there is not
    Column       a dock's column of folding sections: scrolls up and down, never narrower than its widest section
    StatusText   a line of the status bar that takes at most a share of its width, and gives way below that
    narrow       a text whose long words (a SMILES, a path) do not set the width of the dock it is in
    first_size   the window's first size, no larger than the screen it opens on

``MainWindow`` can then be made about 1100 points wide and 650 high in every workspace. A 13-inch screen has 1440 x 900 points
on a MacBook, 1280 x 720 on a Windows laptop at 150 %. ``tests/test_gui_small_screen.py`` holds the limits: a new bar or
dock that needs more fails there."""

from __future__ import annotations

from collections.abc import Callable, Iterable

from PySide6.QtCore import QEvent, QRect, QSize, Qt
from PySide6.QtWidgets import QLabel, QScrollArea, QSizePolicy, QStatusBar, QStyle, QWidget, QWidgetItem

from .elided_label import ElidedLabel

#: the height (points) a panel in the bottom area always gets: its tab group is as high as its highest panel needs
DOCK_LEAST = 150


class WrapRow(QWidget):
    """``groups`` of widgets in one row; where it is too narrow for them, a group starts a row of its own, and a group that is wider than a
    row goes on in the next one. ``fill``: the widgets of a row share its whole width (else they keep their size, and the last group of
    a row with two or more stands at its right end)."""

    def __init__(self, *groups: Iterable[QWidget], fill: bool = False, parent: QWidget | None = None):
        super().__init__(parent)
        self.fill = fill
        self.groups: list[list[QWidgetItem]] = []
        policy = QSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Fixed)
        policy.setHeightForWidth(True)
        self.setSizePolicy(policy)
        self._height = 0
        for g in groups:
            self.groups.append([])
            for w in g:
                self.insert(w, group=len(self.groups) - 1)

    def insert(self, w: QWidget, before: QWidget | None = None, group: int = 0) -> None:
        """Put ``w`` before the widget ``before``, or at the end of a group."""
        shown = not w.isHidden() or not w.testAttribute(Qt.WidgetAttribute.WA_WState_ExplicitShowHide)
        w.setParent(self)
        if shown:
            w.show()
        at = next(((g, i) for g in self.groups for i, it in enumerate(g) if before is not None and it.widget() is before), None)
        items, i = at if at is not None else (self.groups[group], len(self.groups[group]))
        items.insert(i, QWidgetItem(w))
        row = self.widgets()
        for a, b in zip(row, row[1:], strict=False):          # Tab goes through them as they stand
            QWidget.setTabOrder(a, b)
        self._changed()

    def widgets(self) -> list[QWidget]:
        return [it.widget() for g in self.groups for it in g]

    # ------------------------------------------------------------------ sizes
    def _gap(self) -> int:
        st = self.style()
        gap = st.pixelMetric(QStyle.PixelMetric.PM_LayoutHorizontalSpacing, None, self)
        if gap < 0:                                            # macOS: it depends on what stands side by side
            button = QSizePolicy.ControlType.PushButton
            gap = st.layoutSpacing(button, button, Qt.Orientation.Horizontal, None, self)
        return max(4, gap)

    def _shown(self) -> list[list[QWidgetItem]]:
        """The groups without their hidden widgets."""
        return [g for g in ([it for it in g if not it.isEmpty()] for g in self.groups) if g]

    def _wide(self, items: list[QWidgetItem]) -> int:
        return sum(it.sizeHint().width() for it in items) + self._gap() * max(0, len(items) - 1)

    def rows(self, width: int) -> list[list[list[QWidgetItem]]]:
        """The rows for this width, each a list of (parts of) groups."""
        out: list[list[list[QWidgetItem]]] = []
        for g in self._shown():
            if out and self._wide([it for part in out[-1] for it in part] + g) <= width:
                out[-1].append(g)
                continue
            part: list[QWidgetItem] = []
            for it in g:
                if part and self._wide([*part, it]) > width:
                    out.append([part])
                    part = []
                part.append(it)
            out.append([part])
        return out

    def hasHeightForWidth(self) -> bool:  # noqa: N802 - Qt's name
        return True

    def heightForWidth(self, width: int) -> int:  # noqa: N802 - Qt's name
        rows = self.rows(width)
        return sum(max(it.sizeHint().height() for part in r for it in part) for r in rows) + self._gap() * max(0, len(rows) - 1)

    def _now(self) -> int:
        """The height at the width it has (before it has one: in a single row)."""
        return self.heightForWidth(self.width() if self.testAttribute(Qt.WidgetAttribute.WA_Resized) else 1 << 20)

    def sizeHint(self) -> QSize:  # noqa: N802 - Qt's name
        return QSize(self._wide([it for g in self._shown() for it in g]), self._now())

    def minimumSizeHint(self) -> QSize:  # noqa: N802 - Qt's name
        return QSize(max((it.sizeHint().width() for g in self._shown() for it in g), default=0), self._now())

    # ------------------------------------------------------------------ placing
    def _place(self) -> None:
        gap, y, width = self._gap(), 0, self.width()
        for row in self.rows(width):
            items = [it for part in row for it in part]
            hints = [it.sizeHint().width() for it in items]
            free = max(0, width - gap * (len(items) - 1) - sum(hints))
            high = max(it.sizeHint().height() for it in items)
            widths = _shared(hints, sum(hints) + free) if self.fill else [min(h, width) for h in hints]
            last = len(items) - len(row[-1]) if len(row) > 1 and not self.fill else -1
            x = 0
            for i, (it, w) in enumerate(zip(items, widths, strict=True)):
                x += free if i == last else 0
                h = it.sizeHint().height()
                it.setGeometry(QRect(x, y + (high - h) // 2, w, h))
                x += w + gap
            y += high + gap

    def _changed(self) -> None:
        self._height = self._now()
        self.updateGeometry()                                  # what it stands in gives it the new height, one event later

    def event(self, event) -> bool:
        done = super().event(event)
        if event.type() in (QEvent.Type.LayoutRequest, QEvent.Type.Show, QEvent.Type.StyleChange, QEvent.Type.FontChange):
            self._changed()                                    # a widget was shown, hidden or got another text
            self._place()
        return done

    def resizeEvent(self, event) -> None:  # noqa: N802 - Qt's name
        super().resizeEvent(event)
        self._place()
        if self._now() != self._height:
            self._changed()


def _shared(hints: list[int], width: int) -> list[int]:
    """``width`` in equal parts, but none smaller than its hint."""
    out = list(hints)
    small = sorted(range(len(hints)), key=lambda i: -hints[i])
    left = width
    for k, i in enumerate(small):                              # the widest first: it may need more than its part
        out[i] = max(hints[i], left // (len(small) - k))
        left -= out[i]
    return out


class ShortScroll(QScrollArea):
    """``inner`` at its full height where there is room. Where there is not, it gives way down to ``least`` points and scrolls. It takes no
    more than ``inner`` needs, so that the rest goes to the list or the plot beside it. ``grows``: it takes all the height there is, and
    ``inner`` with it (a whole panel)."""

    def __init__(self, inner: QWidget, least: int = 48, grows: bool = False, parent: QWidget | None = None):
        super().__init__(parent)
        self.least, self.grows = least, grows
        self.setWidgetResizable(True)
        self.setFrameShape(QScrollArea.Shape.NoFrame)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        # without a height for its width: a box layout would not make it shorter than that
        self.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Expanding if grows else QSizePolicy.Policy.Maximum)
        self.setWidget(inner)
        see_through(self, inner)                               # after setWidget, which has it paint its own background
        inner.installEventFilter(self)
        self._full = -1

    def full_height(self) -> int:
        inner = self.widget()
        if inner is None:
            return 0
        w = self.viewport().width() if self.testAttribute(Qt.WidgetAttribute.WA_Resized) else inner.sizeHint().width()
        tall = inner.heightForWidth(w) if inner.hasHeightForWidth() else inner.sizeHint().height()
        return max(tall, inner.minimumSizeHint().height(), inner.minimumHeight())

    def sizeHint(self) -> QSize:  # noqa: N802 - Qt's name
        inner = self.widget()
        return QSize(inner.sizeHint().width() if inner is not None else 0, self.full_height())

    def minimumSizeHint(self) -> QSize:  # noqa: N802 - Qt's name
        inner = self.widget()
        return QSize(inner.minimumSizeHint().width() if inner is not None else 0, min(self.least, self.full_height()))

    def _look(self) -> None:
        full = self.full_height()
        if full != self._full:
            self._full = full
            self.updateGeometry()

    def eventFilter(self, obj, event) -> bool:  # noqa: N802 - Qt's name
        if event.type() == QEvent.Type.LayoutRequest:
            self._look()
        return super().eventFilter(obj, event)

    def resizeEvent(self, event) -> None:  # noqa: N802 - Qt's name
        super().resizeEvent(event)
        self._look()


class Column(QScrollArea):
    """The scrolling column of a dock (the Pipeline's stages, Simulate's steps). It is never narrower than the widest of ``parts()``, also
    the ones that are folded now, so that opening one neither cuts it off nor widens the dock."""

    def __init__(self, inner: QWidget, parts: Callable[[], Iterable[QWidget]], parent: QWidget | None = None):
        super().__init__(parent)
        self.parts = parts
        self.setWidgetResizable(True)
        self.setFrameShape(QScrollArea.Shape.NoFrame)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.setWidget(inner)

    def minimumSizeHint(self) -> QSize:  # noqa: N802 - Qt's name
        bar = self.style().pixelMetric(QStyle.PixelMetric.PM_ScrollBarExtent, None, self)
        beside = self.widget().layout().contentsMargins()
        widest = max((p.minimumSizeHint().width() for p in self.parts()), default=0)
        return QSize(widest + beside.left() + beside.right() + bar, super().minimumSizeHint().height())


class StatusText(ElidedLabel):
    """A permanent text of the status bar, at most ``share`` of the bar's width, so that a message still has room at its left."""

    def __init__(self, bar: QStatusBar, share: float, text: str = ""):
        super().__init__(text, bar)
        self.share = share
        self.setContentsMargins(8, 0, 8, 0)
        bar.installEventFilter(self)

    def sizeHint(self) -> QSize:  # noqa: N802 - Qt's name
        hint, bar = super().sizeHint(), self.parentWidget()
        return hint if bar is None else QSize(min(hint.width(), int(self.share * bar.width())), hint.height())

    def eventFilter(self, obj, event) -> bool:  # noqa: N802 - Qt's name
        if event.type() == QEvent.Type.Resize:
            self.updateGeometry()
        return super().eventFilter(obj, event)


def narrow(label: QLabel) -> QLabel:
    """A long word in ``label`` (it wraps at spaces only) must not make its dock wider: it is cut at the dock's edge."""
    policy = label.sizePolicy()
    policy.setHorizontalPolicy(QSizePolicy.Policy.Ignored)
    label.setSizePolicy(policy)
    return label


def see_through(area: QScrollArea, inner: QWidget) -> None:
    """The area and its widget in the colour of what they stand on (some styles paint a scroll area's own)."""
    area.viewport().setAutoFillBackground(False)
    inner.setAutoFillBackground(False)


def first_size(screen: QRect | None, width: int = 1500, height: int = 920, frame: int = 32) -> QSize:
    """The size a new window opens with: ``width`` x ``height``, or what the screen has free, less its title bar (``frame``)."""
    if screen is None or screen.isEmpty():
        return QSize(width, height)
    return QSize(min(width, screen.width()), min(height, screen.height() - frame))
