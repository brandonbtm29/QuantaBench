"""Task workspaces (UI-1): the activity bar on the left switches the window between Build, Calculate, Simulate, Force
fields, Analyze and Library (Alt+1 ... Alt+6; Command+Option+1 ... on macOS: the keymap's "workspace.<key>" actions,
``gui.keymap``. Force fields stands after Simulate and has the last number, because the others kept theirs).

A workspace is a set of docks around the shared 2D/3D view and playback bar: which docks are shown, where, and
which tab of a group is in front. The view, the molecule list, the selection and every panel are the same objects
in every workspace; only the arrangement changes, so nothing is rebuilt or reloaded on a switch.

- **Defaults** (``WORKSPACES``): each workspace lists its docks by object name per dock area, the first of a group
  in front. A dock that is not listed is hidden in that workspace (its View menu toggle still shows it).
- **The user's arrangement** is kept per workspace: leaving a workspace stores ``QMainWindow.saveState()`` under its
  key, coming back restores it, so a dock moved, closed or tabbed in Analyze stays that way in Analyze only.
  ``WorkspaceManager.save`` / ``load`` keep the states in the window settings (QSettings: per machine and user, the
  registry on Windows; an INI file under the tests), with the current workspace. View > Reset layout drops the
  current workspace's arrangement and applies its default again. A dock layout saved before workspaces existed is
  not carried over: the first start shows the defaults.
- **The bar's names** go away with View > Names under the workspace icons (UI-14; kept with the arrangements).
- Docks are found by object name, so a panel that failed to install (``MainWindow._install_panels``) is simply
  missing from the layout. Docks the window creates later (an OVITO viewport) are left alone.
"""

from __future__ import annotations

import time
from contextlib import contextmanager
from dataclasses import dataclass

from PySide6.QtCore import QByteArray, QEvent, QObject, QPropertyAnimation, QRectF, QSize, Qt, QTimer, Signal
from PySide6.QtGui import QAction, QActionGroup, QIcon, QPainter, QPixmap
from PySide6.QtWidgets import QDockWidget, QMainWindow, QTabBar, QToolBar, QWidget

from . import keymap
from .fit import on_screen

#: bump when the default layouts change incompatibly: saved arrangements of an older version are dropped
#: (2: Analyze gained the Table and Plot docks, UI-3; 3: Calculate gained the Jobs dock, UI-5; 4: Build gained the
#: Model Kit dock, UI-7; 5: Simulate gained the Campaigns dock, CAMPAIGN-2; 6: Simulate gained the Run queue
#: dock, RUN-QUEUE-1; 7: the Force fields workspace with its two docks, FF-PIPE)
STATE_VERSION = 7


@dataclass(frozen=True)
class Workspace:
    key: str
    label: str
    tip: str
    left: tuple[str, ...] = ()
    right: tuple[str, ...] = ()
    bottom: tuple[str, ...] = ()

    @property
    def docks(self) -> tuple[str, ...]:
        return self.left + self.right + self.bottom

    @property
    def action_name(self) -> str:
        """The workspace's action in the keymap (``gui.keymap``: its keys, Settings > Controls)."""
        return f"workspace.{self.key}"


WORKSPACES: tuple[Workspace, ...] = (
    Workspace("build", "Build",
              "Build: add molecules (SMILES, names, CAS, files, the 2D sketcher, the 3D Model Kit) and set how they "
              "look",
              left=("molecules",), right=("modelkit", "appearance"), bottom=("results",)),
    Workspace("calculate", "Calculate",
              "Calculate: the pipeline (conformers, refinement, ranking, properties, QM), the review before a run, "
              "the job queue and the machines that run it",
              left=("molecules",), right=("pipeline", "machines", "appearance"), bottom=("results", "jobs")),
    Workspace("simulate", "Simulate",
              "Simulate: molecular dynamics, set up step by step (a liquid slab; a molecule on a surface with the "
              "Surface builder) and run as jobs",
              left=("molecules",), right=("simulate", "appearance"), bottom=("results", "jobs", "run_queue", "campaigns")),
    # as in OVITO: the settings on the right, the data of what is in the view below it
    Workspace("forcefields", "Force fields",
              "Force fields: the parameters each molecule gets and where they come from, compared across molecules, "
              "force fields and fits",
              left=("molecules",), right=("forcefield", "appearance"), bottom=("parameters",)),
    # the table across the bottom (its plot on the right), with the selected molecule's conformers, spectra and
    # surfaces a tab away
    Workspace("analyze", "Analyze",
              "Analyze: the molecules x properties table with formula columns and fits, its plot, and the selected "
              "molecule's conformers, spectra and surfaces",
              left=("molecules",), right=("plot", "surfaces", "appearance"), bottom=("table", "results", "spectra")),
    Workspace("library", "Library",
              "Library: run folders on this computer and the synced ones; open or resume them",
              left=("molecules",), right=("library",), bottom=("results",)),
)
BY_KEY = {w.key: w for w in WORKSPACES}
DEFAULT = "calculate"          # the arrangement closest to the window before workspaces existed
#: every dock a workspace arranges (by object name)
MANAGED = tuple(dict.fromkeys(name for w in WORKSPACES for name in w.docks))

#: where a dock goes when a workspace does not use it (hidden)
_HOME = {"molecules": Qt.DockWidgetArea.LeftDockWidgetArea, "results": Qt.DockWidgetArea.BottomDockWidgetArea,
         "jobs": Qt.DockWidgetArea.BottomDockWidgetArea, "campaigns": Qt.DockWidgetArea.BottomDockWidgetArea,
         "run_queue": Qt.DockWidgetArea.BottomDockWidgetArea, "parameters": Qt.DockWidgetArea.BottomDockWidgetArea,
         "spectra": Qt.DockWidgetArea.BottomDockWidgetArea, "table": Qt.DockWidgetArea.BottomDockWidgetArea}
_AREAS = (("left", Qt.DockWidgetArea.LeftDockWidgetArea), ("right", Qt.DockWidgetArea.RightDockWidgetArea),
          ("bottom", Qt.DockWidgetArea.BottomDockWidgetArea))

# 24 x 24 line icons, drawn in the palette's text colour ({c})
_ICONS = {
    "build": ('<polygon points="12,3 19.8,7.5 19.8,16.5 12,21 4.2,16.5 4.2,7.5" fill="none" stroke="{c}" '
              'stroke-width="1.8" stroke-linejoin="round"/><circle cx="12" cy="12" r="4" fill="none" stroke="{c}" '
              'stroke-width="1.6"/>'),
    "calculate": ('<path d="M9 3h6M10 3v6l-5.5 9.5A1.6 1.6 0 0 0 5.9 21h12.2a1.6 1.6 0 0 0 1.4-2.5L14 9V3" fill="none" '
                  'stroke="{c}" stroke-width="1.8" stroke-linejoin="round" stroke-linecap="round"/>'
                  '<path d="M7.6 15h8.8" stroke="{c}" stroke-width="1.6" stroke-linecap="round"/>'),
    "simulate": ('<path d="M2.5 13c2.5-7 5-7 7.5 0s5 7 7.5 0 3-4 4-3" fill="none" stroke="{c}" stroke-width="1.8" '
                 'stroke-linecap="round"/><circle cx="6.2" cy="8.2" r="1.7" fill="{c}"/>'
                 '<circle cx="13.8" cy="17.8" r="1.7" fill="{c}"/>'),
    # two atoms and the spring between them: a bonded term
    "forcefields": ('<circle cx="4.6" cy="12" r="3" fill="none" stroke="{c}" stroke-width="1.8"/>'
                    '<circle cx="19.4" cy="12" r="3" fill="none" stroke="{c}" stroke-width="1.8"/>'
                    '<path d="M7.6 12l1.3-3.6 2 7.2 2.2-7.2 2 7.2 1.3-3.6" fill="none" stroke="{c}" stroke-width="1.6" '
                    'stroke-linejoin="round" stroke-linecap="round"/>'),
    "analyze": ('<path d="M4 3v17h17" fill="none" stroke="{c}" stroke-width="1.8" stroke-linecap="round" '
                'stroke-linejoin="round"/><circle cx="8.5" cy="15" r="1.6" fill="{c}"/><circle cx="12" cy="11.5" '
                'r="1.6" fill="{c}"/><circle cx="15.5" cy="12.5" r="1.6" fill="{c}"/><circle cx="18.5" cy="6.5" '
                'r="1.6" fill="{c}"/><path d="M7 17.5L20 5" stroke="{c}" stroke-width="1.2" stroke-dasharray="2 2"/>'),
    "library": ('<rect x="3.5" y="4" width="4" height="16" rx="0.8" fill="none" stroke="{c}" stroke-width="1.7"/>'
                '<rect x="9.5" y="4" width="4" height="16" rx="0.8" fill="none" stroke="{c}" stroke-width="1.7"/>'
                '<path d="M15.6 5.2l3.7-1 3.8 14.6-3.7 1z" fill="none" stroke="{c}" stroke-width="1.7" '
                'stroke-linejoin="round"/>'),
}


def icon(key: str, color: str, size: int = 28) -> QIcon:
    """The workspace's line icon in ``color`` (QIcon(), no icon, when QtSvg is not installed)."""
    try:
        from PySide6.QtSvg import QSvgRenderer
    except ImportError:          # a minimal Qt without the SVG module: text-only buttons
        return QIcon()
    svg = ('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 24 24">' + _ICONS[key].format(c=color)
           + "</svg>")
    out = QIcon()
    for scale in (1, 2):
        pm = QPixmap(size * scale, size * scale)
        pm.fill(Qt.GlobalColor.transparent)
        pm.setDevicePixelRatio(scale)
        p = QPainter(pm)
        QSvgRenderer(QByteArray(svg.encode())).render(p, QRectF(0, 0, size, size))   # in points: the 2x pixmap is 2 x 2 pixels a point
        p.end()
        out.addPixmap(pm)
    return out


class TabBarGuard(QObject):
    """Keeps Qt from crashing when a main window retires the tab bar of a dock group (TEST-WIN-1).

    Qt moves its docks and their tab bars with animation objects, which are children of what they move, and which it also uses
    (with no duration) when dock animations are off. When a dock group is taken apart its tab bar goes with ``deleteLater``. If
    one of its animations is still there then, the bar's destructor deletes it, the animation's ``destroyed`` signal makes the
    window's layout show the other groups' tab bars, and that walks through the children of the bar that is half gone: a read
    through a null pointer in ``QWidget::ensurePolished`` (Qt 6.12, ``qwidgetanimator.cpp`` and
    ``QMainWindowLayout::showTabBars``). So the animations are deleted here just before their bar is, while it is whole."""

    def __init__(self, win: QMainWindow):
        super().__init__(win)
        self.win = win
        win.installEventFilter(self)
        self.watch()

    def watch(self) -> None:
        """Every dock tab bar the window has now; later ones come in when Qt polishes them."""
        for bar in self.win.findChildren(QTabBar, options=Qt.FindChildOption.FindDirectChildrenOnly):
            bar.installEventFilter(self)            # a second time only moves the filter to the front

    def eventFilter(self, obj, event) -> bool:
        kind = event.type()
        if kind == QEvent.Type.ChildPolished:
            if obj is self.win and isinstance(event.child(), QTabBar):
                event.child().installEventFilter(self)
        elif kind == QEvent.Type.DeferredDelete and isinstance(obj, QTabBar):
            import shiboken6

            for a in obj.findChildren(QPropertyAnimation, options=Qt.FindChildOption.FindDirectChildrenOnly):
                shiboken6.delete(a)
        return False


class SideWidths(QObject):
    """The widths of the docks beside the view, per workspace. A narrow window squeezes them, and Qt leaves them squeezed when the window is
    wide again (half the screen and back, UI-14). Here they get back the widths they had. A dock that is dragged, a reset or another
    arrangement sets the widths to come back to."""

    AREAS = (Qt.DockWidgetArea.LeftDockWidgetArea, Qt.DockWidgetArea.RightDockWidgetArea)
    timer: QTimer | None = None                             # None again while Python takes it apart: Qt still sends events then

    def __init__(self, manager: WorkspaceManager):
        super().__init__(manager)
        self.manager, self.win = manager, manager.win
        self.wish: dict[str, dict] = {}                     # workspace -> area -> width
        self.at: dict[str, int] = {}                        # workspace -> the window's width when it was last looked at
        self._gave: dict[str, float] = {}                   # workspace -> when this object last set widths there itself
        self.timer = QTimer(self)                           # once the window or the docks have stopped changing
        self.timer.setSingleShot(True)
        self.timer.timeout.connect(self.settled)
        self.win.installEventFilter(self)
        manager.changed.connect(lambda _key: self.timer.start(50))

    def docks(self) -> dict:
        """The dock in front, in each area beside the view."""
        out: dict = {}
        for name in MANAGED:
            d = self.manager.dock(name)
            if d is None:
                continue
            d.installEventFilter(self)                      # a second time only moves the filter to the front
            if on_screen(d) and not d.isFloating() and self.win.dockWidgetArea(d) in self.AREAS:
                out.setdefault(self.win.dockWidgetArea(d), d)
        return out

    def settled(self) -> None:
        key, width, docks = self.manager.current, self.win.width(), self.docks()
        before = self.at.get(key, width)
        self.at[key] = width
        wish = self.wish.get(key, {})
        if before == width:                                 # the docks changed, not the window
            if time.monotonic() - self._gave.get(key, 0.0) > 1.0:
                self.wish[key] = {area: d.width() for area, d in docks.items()}
        elif width > before:
            back = {d: wish[area] for area, d in docks.items() if wish.get(area, 0) > d.width() + 2}
            self.wish[key] = {**wish, **{area: d.width() for area, d in docks.items() if d not in back}}
            if back:
                self._gave[key] = time.monotonic()
                self.win.resizeDocks(list(back), list(back.values()), Qt.Orientation.Horizontal)

    def forget(self, key: str) -> None:
        """The workspace's docks were given other widths."""
        self.wish.pop(key, None)

    def eventFilter(self, obj, event) -> bool:  # noqa: N802 - Qt's name
        if event.type() == QEvent.Type.Resize and self.timer is not None:
            self.timer.start(250)
        return False


class WorkspaceManager(QObject):
    """Switches ``win`` between the workspaces and keeps each one's arrangement (module docstring)."""

    changed = Signal(str)

    def __init__(self, win: QMainWindow):
        super().__init__(win)
        self.win = win
        self.current = ""
        self.states: dict[str, QByteArray] = {}
        #: the current workspace shows its default arrangement (not one restored from ``states``)
        self.showing_default = False
        self.tab_bars = TabBarGuard(win)
        self.bar = QToolBar("Workspaces", win)
        self.bar.setObjectName("activity_bar")
        self.bar.setOrientation(Qt.Orientation.Vertical)
        self.bar.setMovable(False)
        self.bar.setFloatable(False)
        self.bar.setIconSize(QSize(28, 28))
        self.bar.toggleViewAction().setEnabled(False)       # the bar is how one gets around: always there
        win.addToolBar(Qt.ToolBarArea.LeftToolBarArea, self.bar)
        self.group = QActionGroup(self)
        self.group.setExclusive(True)
        self.actions: dict[str, QAction] = {}
        color = win.palette().windowText().color().name()
        for ws in WORKSPACES:
            a = QAction(icon(ws.key, color), ws.label, win)
            a.setCheckable(True)
            keymap.bind(win, a, ws.action_name, ws.tip)       # its keys and the tooltip that shows them
            a.setStatusTip(ws.tip)
            a.triggered.connect(lambda _checked=False, k=ws.key: self.switch(k))
            self.group.addAction(a)
            self.bar.addAction(a)
            self.actions[ws.key] = a
            self.bar.widgetForAction(a).setObjectName(f"workspace_{ws.key}")
        self.names_action = QAction("Names under the workspace icons", win)
        self.names_action.setObjectName("workspace_names")
        self.names_action.setCheckable(True)
        self.names_action.setChecked(True)
        self.names_action.setToolTip("Off: icons only, and the view gets the width. Hovering an icon still says which workspace it is")
        self.names_action.toggled.connect(self.show_names)
        self.show_names(True)
        self.widths = SideWidths(self)

    def show_names(self, on: bool) -> None:
        """The bar's buttons with their names (all as wide as the widest) or as icons only."""
        style = Qt.ToolButtonStyle
        icons = not any(a.icon().isNull() for a in self.actions.values())
        self.bar.setToolButtonStyle(style.ToolButtonIconOnly if icons and not on else style.ToolButtonTextUnderIcon)
        for a in self.actions.values():
            self.bar.widgetForAction(a).setMinimumWidth(76 if on or not icons else 0)

    # ------------------------------------------------------------------ docks
    def dock(self, name: str) -> QDockWidget | None:
        d = self.win.findChild(QDockWidget, name)
        return d if isinstance(d, QDockWidget) and d.parent() is self.win else None

    def visible_docks(self) -> set[str]:
        """Object names of the managed docks that are shown now (shown = not hidden, even if behind a tab)."""
        return {n for n in MANAGED if (d := self.dock(n)) is not None and not d.isHidden()}

    @contextmanager
    def _still(self):
        """Re-arrange the docks at once, without Qt's dock animations (they would run over the next arrangement), and in a window that
        keeps its size: on the way two docks can stand side by side for a moment, and Qt makes the window wide enough for both."""
        self.tab_bars.watch()
        was, size = self.win.isAnimated(), self.win.size()
        self.win.setAnimated(False)
        try:
            yield
        finally:
            self.win.setAnimated(was)
            if self.win.size() != size:
                self.win.resize(size)                       # no smaller than the docks need now

    def apply_default(self, key: str) -> None:
        """Arrange the docks as workspace ``key``'s default: its docks in their areas, a tab group per area with the
        first in front, every other managed dock hidden."""
        with self._still():
            self._apply_default(key)

    def _apply_default(self, key: str) -> None:
        ws = BY_KEY[key]
        self.widths.forget(key)
        folder = getattr(self.win, "results_folder", None)
        if folder is not None:                              # the height before the fold was the old arrangement's
            folder.forget()
        # Take every managed dock out of the layout first: re-tabifying docks that are still in other tab groups
        # leaves those groups' tab bars behind (empty strips over the view)
        for name in MANAGED:
            d = self.dock(name)
            if d is not None:
                d.setFloating(False)
                self.win.removeDockWidget(d)
        for attr, area in _AREAS:
            docks = [d for n in getattr(ws, attr) if (d := self.dock(n)) is not None]
            if not docks:
                continue
            self.win.addDockWidget(area, docks[0])
            docks[0].show()
            for d in docks[1:]:
                self.win.tabifyDockWidget(docks[0], d)
                d.show()
            docks[0].raise_()
        # ... and put the others back hidden, each in its home area: saveState only records docks that are in the
        # layout, and restoreState leaves an unrecorded dock as it is, so a dock missing from one workspace's state
        # would stay visible after a switch
        for name in MANAGED:
            d = self.dock(name)
            if d is not None and name not in ws.docks:
                self.win.addDockWidget(_HOME.get(name, Qt.DockWidgetArea.RightDockWidgetArea), d)
                d.hide()
        sizes = getattr(self.win, "default_dock_sizes", None)
        if callable(sizes):
            sizes(key)

    # ------------------------------------------------------------------ switching
    def switch(self, key: str) -> None:
        """Show workspace ``key``: the arrangement it had when it was left, else its default."""
        if key not in BY_KEY:
            raise KeyError(f"no workspace {key!r}; one of {', '.join(BY_KEY)}")
        if key == self.current:
            self.actions[key].setChecked(True)
            return
        self._store()
        self.current = key
        state = self.states.get(key)
        with self._still():
            self.showing_default = state is None or not self.win.restoreState(state, STATE_VERSION)
            if self.showing_default:
                self._apply_default(key)
        self.actions[key].setChecked(True)
        self.changed.emit(key)

    def _store(self) -> None:
        """Keep the current workspace's arrangement, with the Results dock as high as it is unfolded (``gui.results_fold``)."""
        if not self.current:
            return
        folder = getattr(self.win, "results_folder", None)
        if folder is not None:
            with self._still():
                folder.before_storing()
        self.states[self.current] = self.win.saveState(STATE_VERSION)

    def reset(self) -> None:
        """View > Reset layout: the current workspace's default arrangement (its saved one is dropped)."""
        if not self.current:
            return
        self.states.pop(self.current, None)
        self.apply_default(self.current)
        self.showing_default = True

    def reset_all(self) -> None:
        self.states.clear()
        if self.current:
            self.apply_default(self.current)
            self.showing_default = True

    # ------------------------------------------------------------------ persistence
    def save(self, qs) -> None:
        """Store every workspace's arrangement (the current one as it is now) and the current workspace."""
        if self.current:
            self._store()
            qs.setValue("workspace/current", self.current)
        qs.setValue("workspace/names", self.names_action.isChecked())
        qs.setValue("workspace/version", STATE_VERSION)
        for ws in WORKSPACES:
            if ws.key in self.states:
                qs.setValue(f"workspace/{ws.key}", self.states[ws.key])
            else:
                qs.remove(f"workspace/{ws.key}")

    def load(self, qs) -> str:
        """Read the stored arrangements and switch to the stored workspace (``DEFAULT`` the first time). Window
        states saved before workspaces existed, or by an older ``STATE_VERSION``, are not used: the defaults are."""
        try:
            version = int(qs.value("workspace/version") or 0)
        except (TypeError, ValueError):
            version = 0
        if version == STATE_VERSION:
            for ws in WORKSPACES:
                value = qs.value(f"workspace/{ws.key}")
                if isinstance(value, (QByteArray, bytes)) and len(value):
                    self.states[ws.key] = QByteArray(value)
        self.names_action.setChecked(str(qs.value("workspace/names")).lower() not in ("false", "0"))
        key = str(qs.value("workspace/current") or DEFAULT)
        self.switch(key if key in BY_KEY else DEFAULT)
        return self.current


def placeholder(text: str) -> QWidget:
    """A plain explanatory page for a workspace whose tools are still to come."""
    from PySide6.QtWidgets import QLabel, QVBoxLayout

    w = QWidget()
    lay = QVBoxLayout(w)
    label = QLabel(text)
    label.setWordWrap(True)
    label.setTextFormat(Qt.TextFormat.RichText)
    label.setOpenExternalLinks(True)
    lay.addWidget(label)
    lay.addStretch(1)
    return w
