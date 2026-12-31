"""What lets the window fit a small screen (UI-14): the bars get smaller first, and only what cannot get smaller scrolls.

    WrapRow      buttons side by side that go on in a second row where the first is full
    ShortScroll  a widget at its full height where there is room, and with a scroll bar where there is not
    Column       a dock's column of folding sections: scrolls up and down, never narrower than its widest section
    Body         a dock's content that is never lower than its texts need at its width
    StatusTexts  the permanent texts of the status bar: whole where there is room, and shorter ones before a message is cut
    narrow       a text whose long words (a SMILES, a path) do not set the width of the dock it is in
    first_size   the window's first size, no larger than the screen it opens on

``MainWindow`` can then be made about 1000 points wide and 660 high in every workspace (on Linux; the widgets of macOS are
larger). A 13-inch screen has 1440 x 900 points on a MacBook, 1280 x 720 on a Windows laptop at 150 %.
``tests/test_gui_small_screen.py`` holds the limits: a new bar or dock that needs more fails there."""

from __future__ import annotations

from collections.abc import Callable, Iterable

from PySide6.QtCore import QEvent, QObject, QRect, QSize, Qt
from PySide6.QtWidgets import (
    QDockWidget,
    QLabel,
    QScrollArea,
    QSizePolicy,
    QStatusBar,
    QStyle,
    QStyleOptionButton,
    QWidget,
    QWidgetItem,
)

from .elided_label import ElidedLabel

#: the height (points) a panel in the bottom area always gets: its tab group is as high as its highest panel needs
DOCK_LEAST = 156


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
        w.setAttribute(Qt.WidgetAttribute.WA_LayoutUsesWidgetRect)       # macOS: else a button reaches past the row, and is cut there
        if shown:
            w.show()
        at = next(((g, i) for g in self.groups for i, it in enumerate(g) if before is not None and it.widget() is before), None)
        items, i = at if at is not None else (self.groups[group], len(self.groups[group]))
        old = self.widgets()
        items.insert(i, QWidgetItem(w))
        # Tab goes through them as they stand, at the place the row has in the window: so the new one goes behind the first of the row,
        # and then each behind the one before it
        row = self.widgets()
        for a, b in zip([*old[:1], *row], row, strict=False):
            if a is not b:
                QWidget.setTabOrder(a, b)
        self._changed()

    def widgets(self) -> list[QWidget]:
        return [it.widget() for g in self.groups for it in g]

    # ------------------------------------------------------------------ sizes
    def _gap(self) -> int:
        st = self.style()
        gap = st.pixelMetric(QStyle.PixelMetric.PM_LayoutHorizontalSpacing, None, self)
        if gap >= 0:
            return max(4, gap)
        # macOS: it depends on what stands side by side, and is counted from the button that is seen, which is smaller than its widget
        kind = QSizePolicy.ControlType.PushButton
        opt = QStyleOptionButton()
        opt.rect = QRect(0, 0, 100, 40)
        seen = st.subElementRect(QStyle.SubElement.SE_PushButtonLayoutItem, opt, self)
        around = 100 - seen.width() if seen.isValid() else 0
        return max(0, st.layoutSpacing(kind, kind, Qt.Orientation.Horizontal, None, self) - around)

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
        """The height at the width it has. Before it has been on the screen, and in a dock behind another tab, that width is an old one, often
        the first and far too narrow one: then a single row, or the whole tab group would be as high as its buttons on three rows."""
        return self.heightForWidth(self.width() if on_screen(self) else 1 << 20)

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


def on_screen(w: QWidget) -> bool:
    """``w`` is shown, and its dock is not behind another tab (Qt calls such a dock visible)."""
    p = w
    while p is not None and not isinstance(p, QDockWidget):
        p = p.parentWidget()
    return w.isVisible() and (p is None or not p.visibleRegion().isEmpty())


def _shared(hints: list[int], width: int) -> list[int]:
    """``width`` in equal parts, but none smaller than its hint."""
    out = list(hints)
    small = sorted(range(len(hints)), key=lambda i: -hints[i])
    left = width
    for k, i in enumerate(small):                              # the widest first: it may need more than its part
        out[i] = max(hints[i], left // (len(small) - k))
        left -= out[i]
    return out


def least_height(w: QWidget, width: int) -> int:
    """The least height ``w`` can be laid out in at this width: texts on as many lines as they need there, lists at their least."""
    lay = w.layout()
    if lay is None:
        least = w.heightForWidth(width) if w.hasHeightForWidth() else w.minimumSizeHint().height()
    else:
        least = lay.minimumHeightForWidth(width) if lay.hasHeightForWidth() else lay.totalMinimumSize().height()
    return max(least, w.minimumHeight())


class ShortScroll(QScrollArea):
    """``inner`` at its full height where there is room. Where there is not, it gives way down to ``least`` points and scrolls. It takes no
    more than ``inner`` needs, so that the rest goes to the list or the plot beside it. ``grows`` (a whole panel, with lists of its own):
    it takes all the height there is, its lists get smaller first, and it scrolls only below their least height. Hiding or showing
    ``inner`` hides or shows it too."""

    def __init__(self, inner: QWidget, least: int = 48, grows: bool = False, parent: QWidget | None = None):
        super().__init__(parent)
        self.least, self.grows = least, grows
        # grows: ``_look`` gives inner its size, because Qt would give it the height it likes best, not its least
        self.setWidgetResizable(not grows)
        self.setFrameShape(QScrollArea.Shape.NoFrame)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.setFocusPolicy(Qt.FocusPolicy.NoFocus)            # no stop for Tab, but for a text that scrolls (_reach)
        # without a height for its width: a box layout would not make it shorter than that
        self.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Expanding if grows else QSizePolicy.Policy.Maximum)
        self._full = -1
        self.setWidget(inner)
        see_through(self, inner)                               # after setWidget, which has it paint its own background
        inner.installEventFilter(self)
        if not grows:
            self.verticalScrollBar().rangeChanged.connect(self._reach)

    def _reach(self, _low: int, high: int) -> None:
        """A text that scrolls can be reached with Tab and read with the arrow keys."""
        self.setFocusPolicy(Qt.FocusPolicy.TabFocus if high > 0 else Qt.FocusPolicy.NoFocus)

    def full_height(self) -> int:
        """The height above which nothing scrolls."""
        inner = self.widget()
        if inner is None:
            return 0
        w = self.viewport().width() if self.testAttribute(Qt.WidgetAttribute.WA_Resized) else inner.sizeHint().width()
        if self.grows:
            return least_height(inner, w)
        tall = inner.heightForWidth(w) if inner.hasHeightForWidth() else inner.sizeHint().height()
        return max(tall, inner.minimumSizeHint().height(), inner.minimumHeight())

    def sizeHint(self) -> QSize:  # noqa: N802 - Qt's name
        inner = self.widget()
        return QSize(inner.sizeHint().width() if inner is not None else 0, self.full_height())

    def minimumSizeHint(self) -> QSize:  # noqa: N802 - Qt's name
        inner, full = self.widget(), self.full_height()
        bar = self.style().pixelMetric(QStyle.PixelMetric.PM_ScrollBarExtent, None, self) if full > self.least else 0
        return QSize(inner.minimumSizeHint().width() + bar if inner is not None else 0, min(self.least, full))

    def _look(self) -> None:
        full = self.full_height()
        if self.grows and self.widget() is not None:
            self.widget().resize(self.viewport().width(), max(full, self.viewport().height()))
        if full != self._full:
            self._full = full
            self.updateGeometry()

    def eventFilter(self, obj, event) -> bool:  # noqa: N802 - Qt's name
        kind = event.type()
        if obj is self.widget():
            if kind == QEvent.Type.LayoutRequest:
                self._look()
            elif kind in (QEvent.Type.HideToParent, QEvent.Type.ShowToParent) and self.parentWidget() is not None:
                self.setVisible(not obj.isHidden())
        return super().eventFilter(obj, event)

    def viewportEvent(self, event) -> bool:  # noqa: N802 - Qt's name
        done = super().viewportEvent(event)
        if event.type() == QEvent.Type.LayoutRequest:          # from a label with another text: it has no layout to ask
            self._look()
        return done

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


class Body(QWidget):
    """A dock's content that is never lower than its texts and buttons need at the width it has now (a layout's own least height takes a
    text for one line)."""

    def minimumSizeHint(self) -> QSize:  # noqa: N802 - Qt's name
        hint = super().minimumSizeHint()
        return QSize(hint.width(), max(hint.height(), least_height(self, self.width()))) if on_screen(self) else hint

    def resizeEvent(self, event) -> None:  # noqa: N802 - Qt's name
        super().resizeEvent(event)
        if event.oldSize().width() != self.width():
            self.updateGeometry()


class StatusText(ElidedLabel):
    """A permanent text of the status bar. ``StatusTexts`` tells it how wide it may be."""

    LEAST = 100

    def __init__(self, bar: QStatusBar, text: str = ""):
        super().__init__(text, bar)
        self.allowed: int | None = None
        self.setContentsMargins(8, 0, 8, 0)

    def whole(self) -> int:
        """The width of its whole text."""
        return super().sizeHint().width()

    def narrowest(self) -> int:
        """The width of its shortest text."""
        if not self.shorter:
            return min(self.whole(), self.LEAST)
        m = self.contentsMargins()
        return min(self.whole(), self.fontMetrics().horizontalAdvance(self.shorter[-1]) + m.left() + m.right() + 2)

    def allow(self, width: int) -> None:
        if width != self.allowed:
            self.allowed = width
            self.updateGeometry()

    def sizeHint(self) -> QSize:  # noqa: N802 - Qt's name
        hint = super().sizeHint()
        return hint if self.allowed is None else QSize(self.allowed, hint.height())


class StatusTexts(QObject):
    """Shares the status bar out: ``MESSAGE`` of its width stays free for the messages at its left, and the permanent ``texts`` are whole
    where the rest is enough for them. Where it is not, they get shorter one after the other, the first one first."""

    MESSAGE = 0.3
    bar: QStatusBar | None = None                              # None again while Python takes it apart: Qt still sends events then

    def __init__(self, bar: QStatusBar, *texts: StatusText):
        super().__init__(bar)
        self.bar, self.texts = bar, texts
        bar.installEventFilter(self)

    def share(self) -> None:
        shown = [w for w in self.bar.children() if isinstance(w, QWidget) and not w.isHidden()]
        others = sum(min(w.sizeHint().width(), w.maximumWidth()) for w in shown if w not in self.texts)
        gap = max(0, self.bar.layout().spacing()) if self.bar.layout() is not None else 0
        room = int((1 - self.MESSAGE) * self.bar.width()) - others - gap * len(shown)
        over = sum(t.whole() for t in self.texts if t in shown) - room
        for t in self.texts:
            if t in shown:
                less = min(max(0, over), t.whole() - t.narrowest())
                t.allow(t.whole() - less)
                over -= less

    def eventFilter(self, obj, event) -> bool:  # noqa: N802 - Qt's name
        if self.bar is not None and obj is self.bar and event.type() in (QEvent.Type.Resize, QEvent.Type.LayoutRequest):
            self.share()
        return False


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
