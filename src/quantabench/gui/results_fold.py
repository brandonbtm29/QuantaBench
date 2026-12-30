"""The Results dock folds to its header row when the conformer table has one row or none (UI-8b).

A molecule with one conformer (or none built yet) leaves the Results dock mostly empty. While View > Fold Results for
one conformer is on (the default, remembered per machine), the dock shrinks to the table's header and its one row, and
the 3D view gets the height. A molecule with more conformers brings the height back, unless the dock was resized by
hand in between (then the hand-made height stays).

Only the Conformers tab of a docked, visible Results dock in front of its tab group is folded. A dock in a window of
its own is left as it is. Another tab of the group in front (Jobs, Run queue) or the Log gets the height back: the docks
of a group have one height, and a job's log in one row's height shows nothing (UI-14).
"""

from __future__ import annotations

from PySide6.QtCore import QObject, Qt, QTimer
from PySide6.QtGui import QAction
from PySide6.QtWidgets import QTabBar

SETTING = "results/fold_single"
MIN_GAIN_PX = 12             # fold only when it frees at least this much


def _setting(key, default):
    try:
        from .main_window import _window_settings

        value = _window_settings().value(key)
    except Exception:  # noqa: BLE001 - a preference
        return default
    return default if value is None else str(value).lower() in ("true", "1")


def _set_setting(key, value) -> None:
    try:
        from .main_window import _window_settings

        _window_settings().setValue(key, value)
    except Exception:  # noqa: BLE001, S110
        pass


class ResultsFolder(QObject):
    def __init__(self, win):
        super().__init__(win)
        self.win = win
        self.dock = win.results_dock
        self.table = win.conf_table
        self.folded_from: int | None = None     # the dock's height before it was folded
        self.folded_to: int | None = None       # the height it was folded to
        self.timer = QTimer(self)               # setRowCount(0) then setRowCount(n): look once both are done
        self.timer.setSingleShot(True)
        self.timer.setInterval(60)
        self.timer.timeout.connect(self.check)
        model = self.table.model()
        for sig in (model.rowsInserted, model.rowsRemoved, model.modelReset):
            sig.connect(self._later)               # a method: disconnected when the folder goes
        win.bottom_tabs.currentChanged.connect(self._later)
        self.dock.visibilityChanged.connect(self._later)       # another dock of its tab group comes to the front, or it does
        self.action = QAction("Fold Results for one conformer", win)
        self.action.setObjectName("fold_results")
        self.action.setCheckable(True)
        self.action.setChecked(_setting(SETTING, True))
        self.action.setToolTip("A molecule with one conformer: the Results dock shrinks to the table's header and "
                               "its row, and the 3D view gets the height")
        self.action.toggled.connect(self._on_toggled)

    def _later(self, *_args) -> None:
        self.timer.start()

    def enabled(self) -> bool:
        return self.action.isChecked()

    def can_resize(self) -> bool:
        d = self.dock
        return (d.isVisible() and not d.isFloating() and not d.visibleRegion().isEmpty()
                and self.win.bottom_tabs.currentWidget() is self.table)

    def behind(self) -> bool:
        """The Log, or another dock of the tab group, is in front of the table."""
        d = self.dock
        return d.isVisible() and not d.isFloating() and (
            self.win.bottom_tabs.currentWidget() is not self.table
            or (d.visibleRegion().isEmpty() and bool(self.win.tabifiedDockWidgets(d))))

    def _height(self) -> int:
        """The height of the dock's tab group: of the dock in front, because one behind it keeps an old height."""
        return next((d.height() for d in (self.dock, *self.win.tabifiedDockWidgets(self.dock)) if not d.visibleRegion().isEmpty()),
                    self.dock.height())

    def _resize(self, height: int) -> None:
        """The dock this high. ``resizeDocks`` counts the tab bar under a group with the docks."""
        bars = self.win.findChildren(QTabBar, options=Qt.FindChildOption.FindDirectChildrenOnly)
        title = self.dock.windowTitle()
        tabs = max((b.height() for b in bars if b.isVisible() and title in [b.tabText(i) for i in range(b.count())]), default=0)
        self.win.resizeDocks([self.dock], [height + tabs], Qt.Orientation.Vertical)

    def folded_height(self) -> int:
        """The dock's height with the table showing its header and rows (at most one) and nothing below."""
        t = self.table
        rows = t.verticalHeader().length() if t.rowCount() else 0
        chrome = self.dock.height() - t.viewport().height()
        return chrome + rows + 2

    def check(self) -> None:
        if self.folded_from is not None and self.behind():
            self.unfold()
            return
        if not self.enabled() or not self.can_resize():
            return
        if self.table.rowCount() <= 1:
            h = self.dock.height()
            target = self.folded_height()
            if target < h - MIN_GAIN_PX:
                if self.folded_from is None:
                    self.folded_from = h
                self._resize(target)
                # the layout applies the height later, and no lower than the dock's minimum
                self.folded_to = max(target, self.dock.minimumHeight(), self.dock.minimumSizeHint().height())
                QTimer.singleShot(0, self._record)
        else:
            self.unfold()

    def _record(self) -> None:
        """The height the layout gave the fold (it applies it later, and no lower than the dock's minimum). A height
        that is not below the one before the fold means a resize by hand got there first (a slow event loop runs this
        after it): keep the computed fold height, or unfolding would undo the user's resize."""
        if self.folded_from is not None and not self.dock.isFloating() and self.dock.height() < self.folded_from:
            self.folded_to = self.dock.height()

    def unfold(self) -> None:
        """Back to the height before folding, unless the dock was resized by hand since."""
        if self.folded_from is None:
            return
        if self.folded_to is not None and abs(self._height() - self.folded_to) <= 2 and not self.dock.isFloating():
            self._resize(self.folded_from)
        self.folded_from = self.folded_to = None

    def _on_toggled(self, on: bool) -> None:
        _set_setting(SETTING, on)
        if on:
            self.timer.start()
        else:
            self.unfold()


def install(win) -> None:
    """The folder (``win.results_folder``) and its View menu entry, after the docks' toggles (before Open in OVITO
    viewport)."""
    folder = ResultsFolder(win)
    win.results_folder = folder
    view = next((a.menu() for a in win.menuBar().actions()
                 if a.menu() is not None and a.text().replace("&", "") == "View"), None)
    if view is not None:
        before = getattr(win, "a_ovito", None)
        if before is not None and before in view.actions():
            view.insertAction(before, folder.action)
        else:
            view.addAction(folder.action)
    folder.timer.start()
