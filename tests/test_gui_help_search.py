"""UI-10: Help > Search. The ranking, the index (the menus, Settings read from the dialog itself, the key bindings,
the Methods guide), the Help menu's field (Windows, Linux) or item (a native menu bar), the search window's keys and
what Enter opens."""

import sys
import time

import pytest
from conftest import HAS_DISPLAY

pytest.importorskip("PySide6")
needs_display = pytest.mark.skipif(not HAS_DISPLAY, reason="needs a display (run under xvfb-run on Linux)")


def _app():
    from PySide6.QtWidgets import QApplication

    return QApplication.instance() or QApplication([])


def _wait(app, cond, timeout=10.0):
    t = time.time()
    while not cond() and time.time() - t < timeout:
        app.processEvents()
        time.sleep(0.02)
    return cond()


@pytest.fixture
def window(tmp_path):
    from quantabench import settings as sm
    from quantabench.gui.main_window import MainWindow

    app = _app()
    w = MainWindow(sm.Settings(output_dir=str(tmp_path / "runs")))
    yield w
    sw = getattr(w.help_search, "window_", None)
    if sw is not None:
        sw.close()
    guide = getattr(w, "methods_guide", None)
    if guide is not None:
        guide.close()
    w.close()
    assert _wait(app, lambda: w.closed, 30)


def _item(kind, title, path="", detail="", **kw):
    from quantabench.gui.help_search import Item

    return Item(kind, title, path, detail, **kw)


def _titles(results):
    return [r.title for r in results]


# ---------------------------------------------------------------------------------------------- ranking
def test_ranking_exact_then_prefix_then_word_then_place_then_fuzzy():
    from quantabench.gui import help_search as hs

    items = [
        _item("setting", "Run priority", "Compute > Threads and priority", "CPU priority of runs"),   # place only
        _item("setting", "Dynamic CREST threads", "Compute > Parallel lanes"),                       # a word
        _item("section", "Threads and priority", "Compute"),                                         # prefix
        _item("guide", "Lanes", "Concepts", "how many threads a lane gets"),                         # its text
        _item("setting", "Threads", "Elsewhere"),                                                    # exact
        _item("setting", "Molecules at once", "Compute > Parallel lanes"),                           # no match
    ]
    q = hs.Query.of("threads")
    tiers = {it.title: int(hs.score(it, q) // 1000) for it in items}
    assert tiers == {"Threads": hs.EXACT, "Threads and priority": hs.PREFIX, "Dynamic CREST threads": hs.WORD,
                     "Run priority": hs.PLACE, "Lanes": hs.FUZZY, "Molecules at once": 0}
    assert _titles(hs.search(items, "Threads")) == ["Threads", "Threads and priority", "Dynamic CREST threads",
                                                    "Run priority", "Lanes"]
    assert _titles(hs.search(items, "thr pri"))[0] == "Threads and priority"       # starts of words, any order
    assert _titles(hs.search(items, "priority threads"))[:1] == ["Threads and priority"]
    assert hs.search(items, "") == [] and hs.search(items, "nothing like it") == []


def test_typos_initials_synonyms_and_accents():
    from quantabench.gui import help_search as hs

    items = [_item("menu", "Settings...", "Tools", shortcut="Ctrl+,"), _item("menu", "Open project...", "File"),
             _item("menu", "Appearance", "View"), _item("menu", "Keyboard controls...", "Tools"),
             _item("setting", "Ångström units", "Display"), _item("menu", "Open output folder", "File")]
    assert _titles(hs.search(items, "setings"))[:1] == ["Settings..."]              # one letter missing
    assert _titles(hs.search(items, "stetings"))[:1] == ["Settings..."]             # two letters swapped
    assert _titles(hs.search(items, "opnprj")) == ["Open project..."]               # initials in order
    assert hs.initials("gpulin", ["gpu", "linear", "algebra"]) and not hs.initials("gpu", ["gpu"])
    assert not hs.initials("theme", ["minimize", "the", "model"])                   # from the first word only
    assert _titles(hs.search(items, "theme")) == ["Appearance"]                     # synonyms
    assert _titles(hs.search(items, "shortcuts"))[:1] == ["Keyboard controls..."]
    assert _titles(hs.search(items, "angstrom")) == ["Ångström units"]              # accents and case
    assert _titles(hs.search(items, "SETTINGS"))[:1] == ["Settings..."]


def test_within_a_rank_menus_first_and_enabled_before_disabled():
    _app()
    from PySide6.QtGui import QAction

    from quantabench.gui import help_search as hs

    on, off = QAction("Cancel"), QAction("Cancel")
    off.setEnabled(False)
    items = [_item("guide", "Cancel"), _item("key", "Cancel", "Build"), _item("menu", "Cancel", "Build", action=off),
             _item("setting", "Cancel"), _item("menu", "Cancel", "Jobs", action=on)]
    res = hs.search(items, "cancel")
    assert [(r.kind, r.path) for r in res] == [("menu", "Jobs"), ("menu", "Build"), ("setting", ""), ("key", "Build"),
                                               ("guide", "")]
    assert not res[1].enabled() and res[1].line2() == "Menu · Build · not available now"


def test_macos_application_menu_items(monkeypatch):
    """On macOS's own menu bar Qt moves About, Settings and Quit to the application menu: the path says so."""
    _app()
    from PySide6.QtGui import QAction

    from quantabench.gui import help_search as hs

    monkeypatch.setattr(hs.sys, "platform", "darwin")
    moved = [t for t in ("About QuantaBench", "Settings...", "Quit", "Open...", "Keyboard controls...")
             if hs._app_menu_item(QAction(t), native=True)]
    assert moved == ["About QuantaBench", "Settings...", "Quit"]
    assert not hs._app_menu_item(QAction("Settings..."), native=False)
    role = QAction("Methods guide...")
    role.setMenuRole(QAction.MenuRole.PreferencesRole)
    assert hs._app_menu_item(role, native=True)


# ---------------------------------------------------------------------------------------------- the Settings index
def _inside(w, page):
    """``w`` is part of another widget (a spin box's line edit, a combo box's list, a table's header) or a pop-up."""
    from PySide6.QtWidgets import QAbstractItemView, QAbstractSpinBox, QComboBox, QKeySequenceEdit

    p = w.parentWidget()
    while p is not None and p is not page:
        if isinstance(p, (QAbstractSpinBox, QComboBox, QKeySequenceEdit, QAbstractItemView)) or p.isWindow():
            return True
        p = p.parentWidget()
    return False


@needs_display
def test_every_settings_field_has_a_label_the_search_finds():
    """The index is read from the dialog: every page, section and field. A field with no label (no form row label,
    own text, accessible name, caption or placeholder) fails here: give it one (a form row or setAccessibleName)."""
    _app()
    from PySide6.QtWidgets import QWidget

    from quantabench import settings as sm
    from quantabench.gui import help_search as hs
    from quantabench.gui.settings_dialog import SettingsDialog

    d = SettingsDialog(sm.Settings(), None)
    try:
        idx = hs.settings_index(d)
        assert idx.unlabeled == [], "Settings fields Help > Search cannot name: " + "; ".join(idx.unlabeled)
        pages = [it.title for it in idx.items if it.kind == "page"]
        assert pages == [d.tabs.tabText(i).replace("&&", "&") for i in range(d.tabs.count())]
        indexed = {id(w) for w in idx.widgets.values()}
        missing = []
        for i in range(d.tabs.count()):
            page = d.tabs.widget(i)
            for w in page.findChildren(QWidget):
                if hs.is_field(w) and not _inside(w, page) and id(w) not in indexed:
                    missing.append(f"{pages[i]}: {type(w).__name__} {w.objectName()}")
        assert missing == []
        fields = [it for it in idx.items if it.kind == "setting"]
        assert len(fields) > 60
        for it in fields:                                  # each label finds its field, in the top rank
            assert it in hs.search(idx.items, it.title, limit=len(idx.items)), it.title
            assert hs.score(it, hs.Query.of(it.title)) // 1000 == hs.EXACT, it.title
        by_title = {it.title: it for it in fields}
        assert by_title["CPU threads"].path == "Compute > Threads and priority"
        assert by_title["dxtb on the GPU"].path == "Compute > Expert" and "CUDA" in by_title["dxtb on the GPU"].detail
        assert by_title["Strip these counter-ions"].path == "Build defaults > Fragments"     # its caption
        assert by_title["Output folder"].path == "Folders > Output folder"                   # its group box
        assert "Actions and their keys" in by_title and "Keymap" in by_title                 # Settings > Controls
        assert "OpenMM (fast on GPUs, reduced precision)" in by_title["MD engine"].keywords  # a combo's choices
        assert idx.widgets[by_title["CPU threads"].target] is d.threads
        sections = {it.title for it in idx.items if it.kind == "section"}
        assert {"Threads and priority", "GPU", "Expert", "Fragments", "Van der Waals radii"} <= sections
    finally:
        d.deleteLater()


def test_destructive_settings_buttons_only_open_their_page():
    """Brandon (2026-11-30): Settings buttons stay in the results, but one that resets, removes or clears settings
    only opens its page; it is never focused or pressed from the search. Other buttons are revealed as fields."""
    _app()
    from quantabench import settings as sm
    from quantabench.gui import help_search as hs
    from quantabench.gui.settings_dialog import SettingsDialog

    d = SettingsDialog(sm.Settings(), None)
    try:
        idx = hs.settings_index(d)
        fields = {it.title: it for it in idx.items if it.kind == "setting"}
        for title in ("Reset all", "Reset selected", "Reset to defaults", "Remove", "Use default",
                      "Reset to QuantaBench defaults", "Reset this action", "Clear"):
            it = fields[title]
            assert it.target == it.path.split(" > ")[0], title            # its page, not the button
            assert hs.is_destructive(_button(d, title)), title
        for title in ("Detect now", "Export..."):
            assert "::" in fields[title].target and not hs.is_destructive(_button(d, title)), title
        assert hs.reveal(d, field=fields["Reset all"].target) is d.tabs.currentWidget()     # the page itself
    finally:
        d.deleteLater()


def _button(d, text):
    from PySide6.QtWidgets import QPushButton

    return next(b for b in d.findChildren(QPushButton) if b.text() == text)


def test_a_field_without_a_label_is_reported():
    _app()
    from PySide6.QtWidgets import (
        QCheckBox,
        QDialog,
        QFormLayout,
        QGroupBox,
        QLineEdit,
        QSpinBox,
        QTabWidget,
        QVBoxLayout,
        QWidget,
    )

    from quantabench.gui import help_search as hs

    d = QDialog()
    try:
        d.tabs = QTabWidget(d)
        page = QWidget()
        lay = QVBoxLayout(page)
        form = QFormLayout()
        form.addRow("Named", QSpinBox())
        lay.addLayout(form)
        bare = QSpinBox()
        bare.setObjectName("bare_spin")
        lay.addWidget(bare)
        path = QLineEdit()
        path.setPlaceholderText(r"C:\some\folder")          # a path is not a label
        lay.addWidget(path)
        box = QGroupBox("Output")
        bl = QVBoxLayout(box)
        bl.addWidget(QLineEdit())                             # the one unnamed field of its group box: its title
        bl.addWidget(QCheckBox("Also this"))
        lay.addWidget(box)
        d.tabs.addTab(page, "Test")
        idx = hs.settings_index(d)
        assert len(idx.unlabeled) == 2 and any("bare_spin" in u for u in idx.unlabeled)
        assert all(u.startswith("Test: ") for u in idx.unlabeled)
        assert {it.title for it in idx.items if it.kind == "setting"} == {"Named", "Output", "Also this"}
    finally:
        d.deleteLater()


# ---------------------------------------------------------------------------------------------- the Help menu
def _with_field(w):
    """The window's search when its Help menu has the field (Windows, Linux), else one on a stand-in menu as Windows
    and Linux would have it (macOS's menu bar is the system's: the window's search is a menu item there)."""
    from PySide6.QtWidgets import QMenu

    from quantabench.gui.help_search import HelpSearch

    if w.help_search.field is not None:
        return w.help_search
    menu = QMenu("Help", w)
    menu.addAction("About")
    return HelpSearch(w, menu, native=False)


@needs_display
def test_help_menu_has_a_search_field_and_a_rebindable_key(window):
    from PySide6.QtWidgets import QWidgetAction

    from quantabench.gui import keymap as km

    w = window
    native = w.menuBar().isNativeMenuBar()
    acts = w.help_search.menu.actions()
    if native:                                  # macOS: an item, under the system's own search field
        assert acts[0] is w.help_search.action and w.help_search.field is None
    else:
        assert isinstance(acts[0], QWidgetAction) and acts[0].defaultWidget().isAncestorOf(w.help_search.field)
    assert acts[1].isSeparator() and acts[2] is w.a_check_updates and w.a_methods_guide in acts
    hs = _with_field(w)
    assert hs.action.objectName() == "help.search" and km.portable(hs.action.shortcut()) == "Ctrl+Shift+P"
    assert (w.help_search.action in w.actions()) != native and "help.search" in w.keymap.names()   # window-wide
    assert hs.field.placeholderText() == f"Search menus and settings ({km.native(hs.action.shortcut())})"
    st = km.KeymapState()
    st.set_keys("help.search", ["Ctrl+K"])                # Settings > Controls rebinds it
    w.keymap.set_state(st, save=False)
    assert km.portable(hs.action.shortcut()) == "Ctrl+K"
    assert hs.field.placeholderText().endswith(f"({km.native(km.seq('Ctrl+K'))})")
    assert w.keymap.conflicts() == {}


@needs_display
def test_a_native_menu_bar_gets_a_menu_item(window):
    """macOS (and Linux global menus): no field in the menu (the system's Help search stays); an item instead."""
    from PySide6.QtWidgets import QMenu, QWidgetAction

    from quantabench.gui.help_search import TITLE, HelpSearch

    menu = QMenu("Help", window)
    about = menu.addAction("About")
    hs = HelpSearch(window, menu, native=True)
    acts = menu.actions()
    assert acts[0] is hs.action and hs.action.text() == TITLE and acts[1].isSeparator() and acts[2] is about
    assert hs.field is None and not any(isinstance(a, QWidgetAction) for a in acts)


@needs_display
def test_typing_in_the_help_field_opens_the_search_window(window):
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest

    app = _app()
    hs = _with_field(window)
    QTest.keyClicks(hs.field, "thre")
    sw = hs.window_
    assert sw is not None and sw.isVisible() and sw.from_field
    assert sw.edit.text() == "thre" and hs.field.text() == ""     # the field handed over what was typed
    assert _wait(app, lambda: sw.settings_loaded)
    assert "CPU threads" in _titles(sw.results[:6])
    if sys.platform != "darwin":       # where the field is real; macOS CI closes this stand-in's popup meanwhile
        assert sw.isVisible()
    QTest.keyClick(sw.edit, Qt.Key.Key_Escape)
    assert not sw.isVisible() and not sw.from_field
    hs.action.trigger()                                          # Ctrl+Shift+P: the same window, empty
    assert sw.isVisible() and sw.edit.text() == "" and sw.results == [] and "Type to search" in sw.hint.text()
    sw.close()


# ---------------------------------------------------------------------------------------------- the search window
@needs_display
def test_menus_are_found_with_their_place_key_and_state(window):
    from quantabench.gui import keymap as km

    w = window
    items = w.help_search.items(settings=False)
    menus = {(it.path, it.title): it for it in items if it.kind == "menu"}
    assert menus[("File", "Open...")].shortcut == km.native(w.a_open.shortcut())
    mac = w.menuBar().isNativeMenuBar() and sys.platform == "darwin"     # About, Settings: the application menu
    assert ("View > Mouse mode", "Rotate") in menus and ("QuantaBench" if mac else "Help", "About QuantaBench") in menus
    assert ("QuantaBench" if mac else "Tools", "Settings...") in menus and ("Help", "Methods guide...") in menus
    assert not any(it.action is w.help_search.action for it in items if it.kind == "menu")   # not itself
    show2d = menus[("View", "Show 2D")]
    assert show2d.checked() is True and "on" in show2d.line2()
    assert not menus[("Build", "Cancel")].enabled()                 # nothing is running
    kinds = {it.kind for it in items}
    assert kinds == {"menu", "key", "guide", "user_guide", "property"}    # the User guide and the properties: providers
    keys = {it.target: it for it in items if it.kind == "key"}
    assert keys["help.search"].shortcut == km.native(km.seq("Ctrl+Shift+P"))
    assert keys["help.guide_find"].path == "Help"                   # the Methods guide's own key too


@needs_display
def test_keyboard_only_and_enabled_state(window):
    from PySide6.QtCore import Qt
    from PySide6.QtTest import QTest

    app = _app()
    w = window
    hs = w.help_search
    sw = hs.open("open")
    assert len(sw.results) > 4 and sw.list.currentRow() == 0
    QTest.keyClick(sw.edit, Qt.Key.Key_Down)
    QTest.keyClick(sw.edit, Qt.Key.Key_Down)
    assert sw.list.currentRow() == 2
    QTest.keyClick(sw.edit, Qt.Key.Key_Up)
    assert sw.list.currentRow() == 1
    QTest.keyClick(sw.edit, Qt.Key.Key_PageDown)
    assert sw.list.currentRow() == min(len(sw.results) - 1, 1 + sw.MAX_ROWS - 1)
    QTest.keyClick(sw.edit, Qt.Key.Key_PageUp)
    QTest.keyClick(sw.edit, Qt.Key.Key_PageUp)
    assert sw.list.currentRow() == 0
    assert "Open..." in sw.list.item(0).text() and "Menu" in sw.list.item(0).text()   # what a screen reader says
    # a disabled command: Enter only says so
    ran = []
    w.a_cancel.triggered.connect(lambda *_: ran.append(1))
    sw.set_query("cancel")
    assert sw.current().action is w.a_cancel and not sw.current().enabled()
    QTest.keyClick(sw.edit, Qt.Key.Key_Return)
    app.processEvents()
    assert sw.isVisible() and ran == [] and "not available now" in sw.hint.text()
    # an enabled one runs, as clicking it in the menu
    was = w.a_show2d.isChecked()
    sw.set_query("show 2d")
    assert sw.current().action is w.a_show2d
    QTest.keyClick(sw.edit, Qt.Key.Key_Enter)
    assert not sw.isVisible()
    assert _wait(app, lambda: w.a_show2d.isChecked() != was)
    w.a_show2d.setChecked(was)


@needs_display
def test_theme_finds_appearance_and_rows_paint_in_light_and_dark(window):
    from PySide6.QtGui import QColor, QPalette

    app = _app()
    hs = window.help_search
    sw = hs.open("theme")
    assert _wait(app, lambda: sw.settings_loaded)
    top = sw.results[0]
    assert (top.kind, top.title, top.path) == ("menu", "Appearance", "View")
    noise = {"Minimize the Model Kit's structure", "Strip these counter-ions"}     # "the m.e", "these": not "theme"
    assert not noise & set(_titles(sw.results))
    for window_color, text_color in ((QColor(240, 240, 240), QColor(20, 20, 20)), (QColor(40, 40, 40),
                                                                                  QColor(230, 230, 230))):
        pal = QPalette(sw.palette())
        pal.setColor(QPalette.ColorRole.Window, window_color)
        pal.setColor(QPalette.ColorRole.Base, window_color)
        pal.setColor(QPalette.ColorRole.Text, text_color)
        sw.setPalette(pal)
        image = sw.grab().toImage()
        assert not image.isNull() and image.width() >= sw.width()
    sw.close()


@needs_display
def test_enter_on_a_setting_opens_settings_with_it_focused_and_highlighted(window, monkeypatch):
    from PySide6.QtWidgets import QWidget

    from quantabench import settings as sm
    from quantabench.gui.settings_dialog import SettingsDialog

    app = _app()
    seen = {}

    def fake_exec(dlg):
        dlg.show()
        _wait(app, lambda: dlg.findChild(QWidget, "help_search_flash") is not None, 5)
        seen.update(tab=dlg.tabs.tabText(dlg.tabs.currentIndex()), expert=dlg.sections["compute_expert"].is_open(),
                    focus=dlg.focusWidget() is dlg.dxtb_gpu, flash=dlg.findChild(QWidget, "help_search_flash"))
        dlg.hide()
        return 0

    monkeypatch.setattr(SettingsDialog, "exec", fake_exec)
    monkeypatch.setattr(sm, "save", lambda *_a, **_k: None)
    sw = window.help_search.open("dxtb on the gpu")
    assert _wait(app, lambda: sw.settings_loaded)
    top = sw.current()
    assert (top.kind, top.title, top.path) == ("setting", "dxtb on the GPU", "Compute > Expert")
    assert sw.activate()
    assert _wait(app, lambda: bool(seen))
    assert seen["tab"] == "Compute" and seen["expert"] and seen["focus"] and seen["flash"] is not None


@needs_display
def test_enter_on_a_page_or_a_key_binding_opens_settings_there(window, monkeypatch):
    from PySide6.QtWidgets import QWidget

    from quantabench import settings as sm
    from quantabench.gui.settings_dialog import SettingsDialog

    app = _app()
    seen = []

    def fake_exec(dlg):
        dlg.show()
        _wait(app, lambda: dlg.findChild(QWidget, "help_search_flash") is not None, 5)
        seen.append((dlg.tabs.tabText(dlg.tabs.currentIndex()), dlg.controls.selected(),
                     dlg.focusWidget() is dlg.controls.table, dlg.findChild(QWidget, "help_search_flash") is not None))
        dlg.hide()
        return 0

    monkeypatch.setattr(SettingsDialog, "exec", fake_exec)
    monkeypatch.setattr(sm, "save", lambda *_a, **_k: None)
    hs = window.help_search
    sw = hs.open("look down the x axis")
    top = sw.current()
    assert (top.kind, top.target) == ("key", "view3d.along_x")
    assert sw.activate()
    assert _wait(app, lambda: len(seen) == 1)
    assert seen[0] == ("Controls", "view3d.along_x", True, True)
    sw = hs.open("display")
    assert _wait(app, lambda: sw.settings_loaded)
    top = sw.current()
    assert (top.kind, top.title) == ("page", "Display")
    assert sw.activate()
    assert _wait(app, lambda: len(seen) == 2)
    assert seen[1][0] == "Display" and seen[1][3]                    # its tab, highlighted


@needs_display
def test_enter_on_a_guide_entry_opens_the_methods_guide_there(window):
    app = _app()
    w = window
    sw = w.help_search.open("gfn2")
    top = sw.current()
    assert (top.kind, top.title) == ("guide", "GFN2-xTB")
    assert sw.activate()
    assert _wait(app, lambda: getattr(w, "methods_guide", None) is not None
                 and w.methods_guide.current_key == top.target)
    assert w.methods_guide.isVisible()


@needs_display
def test_the_user_guides_chapters_and_sections_are_found_and_opened(window):
    """USER-GUIDE-1 through UI-10's hook (2026-11-30): every chapter and every ## section of the User guide is a result
    ("User guide", the chapter as a section's place); Enter opens the guide at it."""
    from quantabench import user_guide as ug
    from quantabench.gui import help_search as hs
    from quantabench.gui import user_guide_window as uw

    app = _app()
    assert uw.help_search_items in hs.PROVIDERS                         # installed with the window's panels
    items = uw.help_search_items(window)
    assert {it.target for it in items} >= {c.key for c in ug.list_chapters()}
    sec = next(it for it in items if it.target == "10-getting-started#a-first-molecule")
    assert (sec.kind, sec.title, sec.line2()) == ("user_guide", "A first molecule", "User guide · Getting started")
    try:
        sw = window.help_search.open("getting started")
        assert _wait(app, lambda: sw.settings_loaded)
        top = sw.current()
        assert (top.kind, top.target, top.line2()) == ("user_guide", "10-getting-started", "User guide")
        assert sw.activate()
        assert _wait(app, lambda: getattr(window, "user_guide", None) is not None
                     and window.user_guide.current_key == "10-getting-started")
        sw = window.help_search.open("a first molecule")
        assert _wait(app, lambda: sw.settings_loaded)
        assert sw.current().target == "10-getting-started#a-first-molecule"
        assert sw.activate()
        assert _wait(app, lambda: window.user_guide.current_anchor == "a-first-molecule")
        assert window.user_guide.isVisible()
    finally:
        guide = getattr(window, "user_guide", None)
        if guide is not None:
            guide.close()


@needs_display
def test_other_modules_add_items_with_what_enter_does(window):
    """The hook (UI-10) the User guide uses: a provider's items are searched like the rest; Enter calls their
    opener; a provider that fails is left out. (A made-up page here: the User guide's own chapters are found too.)"""
    from quantabench.gui import help_search as hs

    app = _app()
    opened = []

    def pages(win):
        return [hs.Item("user_guide", "A provider's own page", "", "Made up for this test",
                        keywords=("zebrafish",), target="provider-page",
                        opener=lambda: opened.append(("provider-page", win)))]

    def broken(win):
        raise RuntimeError("no guide here")

    hs.register(pages)
    hs.register(broken)
    try:
        sw = window.help_search.open("a provider's own page")
        assert _wait(app, lambda: sw.settings_loaded)
        top = sw.current()
        assert (top.kind, top.title, top.line2()) == ("user_guide", "A provider's own page", "User guide")
        assert sw.activate()
        assert _wait(app, lambda: opened == [("provider-page", window)])
        assert "provider-page" in {it.target for it in window.help_search.items(settings=False)}
    finally:
        hs.unregister(pages)
        hs.unregister(broken)
    assert pages not in hs.PROVIDERS
    assert "provider-page" not in {it.target for it in window.help_search.items(settings=False)}
