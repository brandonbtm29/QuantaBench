"""Help > Search (UI-10): one search over the menus, Settings, the key bindings and the Methods guide.

Brandon (2026-11-29): "One thing I really like about Mac apps, is that on the Help tab, it's possible to search
settings. Can we add something similar to the Windows/Linux versions?"

Where it is:

- **Windows and Linux:** a search field at the top of the Help menu (a ``QWidgetAction``). It has the keyboard when
  the menu opens; the first key typed opens the search window over the menu's place with that text.
- **Every system:** Help > Search menus and settings... (the named action ``help.search``, Ctrl+Shift+P, ⇧⌘P on
  macOS, rebindable on Settings > Controls) opens the search window. On macOS, and on a Linux desktop with a global
  menu bar, the menu bar is the system's: the action is a Help menu item, and macOS keeps its own Help search over the
  menu items above it.

The search window (:class:`SearchWindow`) shows the results as you type; Up/Down (Page Up/Down) choose, Enter opens,
Esc closes, a click opens a row. What it finds, an :class:`Item` each:

- every **menu action** of the menu bar: its label, menu path and key; a disabled one is shown greyed and Enter on it
  only says it is not available now; Enter runs it otherwise (as clicking it in the menu);
- every **Settings page, section and field** (label, tooltip, choices): Enter opens Settings at that page with the
  field focused and highlighted for a moment (:func:`reveal`); a button that resets, removes or clears settings
  ("Reset all", "Remove", "Use default": :func:`is_destructive`) is found too, but Enter only opens its page: it is
  never focused or pressed from the search (Brandon, 2026-11-30);
- every **Methods guide entry** (name, aliases, family, summary): Enter opens the guide at that entry;
- every **key binding**: Enter opens Settings > Controls at that action;
- what other modules add with :func:`register`: the User guide's chapters and sections
  (``gui.user_guide_window.help_search_items``), each with what Enter does.

Ranking (:func:`search`): the exact label first, then labels that start with the text, then labels with every word
(a word may be the start of one: "thr pri"), then the item's place, choices or keywords, then its tooltip, and only
when that finds next to nothing, a near miss (a typo: "setings"; the letters in order: "opnprj"). Cheap synonyms widen a word ("theme" also looks for Appearance, "shortcut" for
keys); within a rank, menu commands come before Settings, key bindings and the guide, and an enabled command before a
disabled one.

The Settings index is read from the Settings dialog itself (:func:`settings_index` walks a dialog built for the
purpose and never shown): each tab, each folding section and group box, and each field with its label, taken from
the form row, the field's own text (check boxes, buttons), its accessible name, a caption label before it
("Strip these counter-ions:"), its placeholder, or the group box it is the only unlabelled field of. A new setting is
found without anything to update here; a field none of these name is listed in ``SettingsIndex.unlabeled``, and
``tests/test_gui_help_search.py`` fails on it (give it a form label or ``setAccessibleName``).
"""

from __future__ import annotations

import html
import re
import sys
import time
import unicodedata
from collections.abc import Callable
from dataclasses import dataclass, field

import shiboken6
from PySide6.QtCore import QEvent, QObject, QPoint, QRect, QSize, Qt, QTimer
from PySide6.QtGui import QAction, QColor, QFont, QFontMetrics, QIcon, QPainter, QPalette, QPen
from PySide6.QtWidgets import (
    QAbstractButton,
    QAbstractItemView,
    QAbstractSpinBox,
    QApplication,
    QBoxLayout,
    QComboBox,
    QFormLayout,
    QFrame,
    QGroupBox,
    QHBoxLayout,
    QHeaderView,
    QKeySequenceEdit,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMenu,
    QPlainTextEdit,
    QScrollArea,
    QSlider,
    QStyle,
    QStyledItemDelegate,
    QStyleOptionViewItem,
    QTextEdit,
    QToolButton,
    QVBoxLayout,
    QWidget,
    QWidgetAction,
)

from . import keymap as km

ACTION = "help.search"
APP_NAME = "QuantaBench"            # macOS's application menu
TITLE = "Search menus and settings..."
TIP = "Search the menus, Settings, the key bindings and the Methods guide"

#: what each kind of result is called on its second line
KIND_LABELS = {"menu": "Menu", "page": "Settings page", "section": "Settings section", "setting": "Setting",
               "user_guide": "User guide", "property": "Property", "key": "Key binding", "guide": "Methods guide"}
#: within one rank: menu commands first, then Settings pages, sections and fields, the User guide, key bindings, the
#: Methods guide (a provider's own kind: with the guides)
KIND_ORDER = {"property": 8, "menu": 7, "page": 6, "section": 5, "setting": 4, "user_guide": 3, "key": 2, "guide": 1}

EXACT, PREFIX, WORD, PLACE, FUZZY = 5, 4, 3, 2, 1

#: a word typed -> other words it also looks for (single words, as they appear in labels, places or keywords)
SYNONYMS: dict[str, tuple[str, ...]] = {
    "theme": ("appearance", "style", "color"), "themes": ("appearance", "style", "color"),
    "look": ("appearance", "style"), "colour": ("color",), "colours": ("color",), "colors": ("color",),
    "preferences": ("settings",), "preference": ("settings",), "prefs": ("settings",), "options": ("settings",),
    "config": ("settings",), "configuration": ("settings",),
    "shortcut": ("key", "keys", "keyboard", "keymap", "controls"),
    "shortcuts": ("key", "keys", "keyboard", "keymap", "controls"),
    "hotkey": ("key", "keymap", "controls"), "hotkeys": ("key", "keymap", "controls"),
    "keybinding": ("key", "keymap", "controls"), "keybindings": ("key", "keymap", "controls"),
    "bindings": ("key", "keymap", "controls"), "binding": ("key", "keymap", "controls"),
    "cpu": ("threads", "cores"), "cores": ("threads", "cpu"), "processor": ("cpu", "threads", "cores"),
    "ram": ("memory",), "vram": ("gpu", "memory"),
    "unit": ("units", "energies"), "units": ("unit", "energies"), "kcal": ("energies", "units"),
    "kj": ("energies", "units"), "hartree": ("energies", "units"),
    "decimals": ("digits",), "precision": ("digits",),
    "docs": ("guide",), "documentation": ("guide",), "manual": ("guide",), "help": ("guide",),
    "dft": ("qm",), "qm": ("dft",), "solvent": ("solvation",), "solvation": ("solvent",),
    "upgrade": ("updates",), "update": ("updates",),
    "exit": ("quit",), "directory": ("folder",), "directories": ("folder",), "path": ("folder", "programs"),
    "paths": ("folder", "programs"), "executable": ("programs",), "radius": ("radii",),
    "timeout": ("time", "limit"), "parallel": ("lanes",), "lane": ("lanes",), "workers": ("lanes", "machines"),
    "picture": ("screenshot",), "image": ("screenshot",), "find": ("search",), "search": ("find",),
}

_TAG = re.compile(r"<[^>]+>")
_WORD = re.compile(r"[^\W_]+")
_PATHLIKE = re.compile(r"^[~/\\]|^[A-Za-z]:[\\/]|\\")


# ====================================================================== text


def qt_text(text: str) -> str:
    """A Qt label as shown: the mnemonic & dropped, && as &, one line."""
    t = str(text or "").replace("&&", "\0").replace("&", "").replace("\0", "&")
    return " ".join(t.split())


def rich_text(text: str) -> str:
    """A QLabel's or a tooltip's text as plain words (rich text's tags dropped)."""
    t = str(text or "")
    if "<" in t and ">" in t:
        t = _TAG.sub(" ", t.replace("<br>", "\n"))
    return " ".join(html.unescape(t).split())


def label_text(text: str) -> str:
    """A form label: plain, without its colon."""
    return rich_text(text).rstrip(":").strip()


def norm(text: str) -> str:
    """Folded for matching: case and accents dropped ("Ångström" -> "angstrom")."""
    t = unicodedata.normalize("NFKD", str(text or "")).casefold()
    return "".join(c for c in t if not unicodedata.combining(c))


def words(text: str) -> list[str]:
    return _WORD.findall(norm(text))


def _joined(text: str) -> str:
    return " ".join(words(text))


def _distance(a: str, b: str, limit: int) -> int:
    """Edit distance with transpositions (optimal string alignment), stopping above ``limit``."""
    if abs(len(a) - len(b)) > limit:
        return limit + 1
    prev2: list[int] | None = None
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i] + [0] * len(b)
        for j, cb in enumerate(b, 1):
            cost = ca != cb
            cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + cost)
            if prev2 is not None and i > 1 and j > 1 and ca == b[j - 2] and a[i - 2] == cb:
                cur[j] = min(cur[j], prev2[j - 2] + 1)
        if min(cur) > limit:
            return limit + 1
        prev2, prev = prev, cur
    return prev[-1]


def near(token: str, word: str) -> bool:
    """``word`` is ``token`` mistyped (one edit, two from 8 letters), or starts with such a mistyping. Words under 6
    letters are left alone: one edit away from a short word there is another word ("theme", "these")."""
    if len(token) < 6 or len(word) < 4:
        return False
    limit = 1 if len(token) < 8 else 2
    if _distance(token, word, limit) <= limit:
        return True
    return len(word) > len(token) and _distance(token, word[:len(token)], limit) <= limit


def initials(q: str, title_words: list[str]) -> bool:
    """``q``'s letters in order from the title's first word on, each word that takes some starting with its first
    letter ("opnprj": Open project..., "gpulin": GPU linear algebra). Later words may be skipped; a letter never jumps
    into the middle of a word, and at least two words take part."""
    if not title_words or not q or title_words[0][:1] != q[0]:
        return False
    i = used = 0
    for w in title_words:
        if i == len(q):
            break
        if not w or w[0] != q[i]:
            continue
        used += 1
        for c in w:
            if i < len(q) and c == q[i]:
                i += 1
    return i == len(q) and used >= 2


# ====================================================================== items


@dataclass(eq=False)
class Item:
    """One result: ``kind`` (menu, page, section, setting, key, guide), its label and where it is."""

    kind: str
    title: str
    path: str = ""                  # where: "File > Open recent project", "Compute > GPU", "Tight binding (xTB)"
    detail: str = ""                # its tooltip or summary (searched; the row's tooltip)
    shortcut: str = ""
    keywords: tuple[str, ...] = ()  # other words that find it (a combo box's choices, an action's name)
    aliases: tuple[str, ...] = ()   # other names, matched as the title is (a guide entry's aliases)
    target: str = ""                # a Settings index id, an action name or a guide key
    action: QAction | None = None   # a menu item's action
    parents: tuple = ()             # a menu item's menus (their actions): disabled menus disable it
    opener: Callable[[], object] | None = None    # what Enter does, for a provider's item (``register``)
    _title: str = field(default="", init=False, repr=False)
    _names: tuple[str, ...] = field(default=(), init=False, repr=False)
    _title_words: frozenset = field(default=frozenset(), init=False, repr=False)
    _place_words: frozenset = field(default=frozenset(), init=False, repr=False)
    _detail_words: frozenset = field(default=frozenset(), init=False, repr=False)
    _title_list: list = field(default_factory=list, init=False, repr=False)

    def __post_init__(self):
        self._title = _joined(self.title)
        self._names = (self._title, *(_joined(a) for a in self.aliases if _joined(a)))
        self._title_words = frozenset(w for n in self._names for w in n.split())
        place = " ".join((self.path, self.shortcut, *self.keywords))
        self._place_words = frozenset(words(place)) - self._title_words
        self._detail_words = frozenset(words(self.detail)) - self._title_words - self._place_words
        self._title_list = self._title.split()

    def all_words(self) -> frozenset:
        return self._title_words | self._place_words

    def enabled(self) -> bool:
        """A menu command can run now (it and its menus are enabled); every other item can always open."""
        if self.action is None:
            return True
        if not shiboken6.isValid(self.action):
            return False
        return self.action.isEnabled() and all(shiboken6.isValid(p) and p.isEnabled() for p in self.parents)

    def checked(self) -> bool | None:
        a = self.action
        if a is None or not shiboken6.isValid(a) or not a.isCheckable():
            return None
        return a.isChecked()

    def line2(self) -> str:
        """The row's second line: what it is and where."""
        parts = [KIND_LABELS.get(self.kind, self.kind)]
        if self.path:
            parts.append(self.path)
        on = self.checked()
        if on is not None:
            parts.append("on" if on else "off")
        if not self.enabled():
            parts.append("not available now")
        return " · ".join(parts)

    def spoken(self) -> str:
        """The row as one sentence, for screen readers."""
        text = f"{self.title}. {self.line2()}"
        return f"{text}. {self.shortcut}" if self.shortcut else text


@dataclass
class Query:
    text: str
    tokens: list[str]
    alternatives: list[tuple[str, ...]]
    _near: dict[str, frozenset] = field(default_factory=dict)

    @classmethod
    def of(cls, text: str) -> Query:
        toks = list(dict.fromkeys(words(text)))
        return cls(" ".join(words(text)), toks, [(t, *SYNONYMS.get(t, ())) for t in toks])

    def near_words(self, token: str, vocabulary: frozenset) -> frozenset:
        if token not in self._near:
            self._near[token] = frozenset(w for w in vocabulary if near(token, w))
        return self._near[token]


def _quality(token: str, words_: frozenset) -> int:
    """3: a word is the token; 2: a word starts with it; 0: neither."""
    if token in words_:
        return 3
    return 2 if any(w.startswith(token) for w in words_) else 0


def _best(alternatives: tuple[str, ...], words_: frozenset) -> int:
    """The token's quality, or 1 when only one of its synonyms matches."""
    q = _quality(alternatives[0], words_)
    if q:
        return q
    return 1 if any(_quality(s, words_) for s in alternatives[1:]) else 0


def score(item: Item, q: Query, vocabulary: frozenset = frozenset(), loose: bool = True) -> float:
    """How well ``item`` matches: 0 for not at all; else rank * 1000 + a score within the rank (module docstring).
    ``loose``: near misses count too (a typo of a word in ``vocabulary``, the letters in order)."""
    if not q.tokens:
        return 0.0
    if q.text in item._names:
        tier, quality = EXACT, 3.0
    elif any(n.startswith(q.text) for n in item._names):
        tier, quality = PREFIX, 2.5
    else:
        title = [_best(a, item._title_words) for a in q.alternatives]
        if all(title):
            tier, quality = WORD, sum(title) / len(title)
        else:
            place = [t or _best(a, item._place_words) for t, a in zip(title, q.alternatives)]
            if all(place):
                tier, quality = PLACE, sum(place) / len(place)
            else:
                fuzzy = []
                for p, a in zip(place, q.alternatives):
                    tok = a[0]
                    if p:
                        fuzzy.append(p)
                    elif len(tok) >= 3 and _quality(tok, item._detail_words):
                        fuzzy.append(1)
                    elif loose and vocabulary and q.near_words(tok, vocabulary) & item.all_words():
                        fuzzy.append(1)
                    else:
                        fuzzy.append(0)
                if all(fuzzy):
                    tier, quality = FUZZY, sum(fuzzy) / len(fuzzy)
                else:
                    compact = q.text.replace(" ", "")
                    if loose and len(compact) >= 3 and initials(compact, item._title_list):
                        tier, quality = FUZZY, 0.3
                    else:
                        return 0.0
    depth = item.path.count(">")                    # File > Open... before View > Pop out panel > Molecules
    within = (200.0 * quality / 3.0 + 30.0 * KIND_ORDER.get(item.kind, 0) + (20.0 if item.enabled() else 0.0)
              + max(0.0, 120.0 - len(item.title)) - 6.0 * min(depth, 5))
    return tier * 1000.0 + max(0.0, min(within, 999.0))


#: near misses (typos, letters in order) are looked for only when fewer results than this match properly
FEW = 3


def search(items: list[Item], text: str, limit: int = 60) -> list[Item]:
    """``items`` matching ``text``, best first (ties keep the order of ``items``). Typos and letters-in-order count
    only when fewer than :data:`FEW` items match without them, so they never crowd out real matches."""
    q = Query.of(text)
    if not q.tokens:
        return []
    scored = [(score(it, q, loose=False), i, it) for i, it in enumerate(items)]
    scored = [s for s in scored if s[0] > 0]
    if len(scored) < FEW:
        vocabulary = frozenset().union(*(it.all_words() for it in items)) if items else frozenset()
        scored = [(score(it, q, vocabulary), i, it) for i, it in enumerate(items)]
        scored = [s for s in scored if s[0] > 0]
    scored.sort(key=lambda s: (-s[0], s[1]))
    return [it for _s, _i, it in scored[:limit]]


# ====================================================================== the index: menus, keys, guide


def _tip(action: QAction) -> str:
    tip = rich_text(action.statusTip() or action.toolTip())
    return "" if tip == qt_text(action.text()) else tip


#: the start (or, for About, the end) of a menu text Qt's text heuristic moves into macOS's application menu
_APP_MENU_WORDS = re.compile(r"^(about|config|preference|options|setting|setup|quit|exit)|about$", re.IGNORECASE)


def _app_menu_item(action: QAction, native: bool) -> bool:
    """On macOS's own menu bar, Qt moves About, Settings and Quit into the application menu (their menu role, or
    for the text heuristic role, their words as Qt reads them)."""
    if not native or sys.platform != "darwin":
        return False
    role = action.menuRole()
    if role in (QAction.MenuRole.AboutRole, QAction.MenuRole.AboutQtRole, QAction.MenuRole.PreferencesRole,
                QAction.MenuRole.QuitRole, QAction.MenuRole.ApplicationSpecificRole):
        return True
    return role == QAction.MenuRole.TextHeuristicRole and bool(_APP_MENU_WORDS.search(qt_text(action.text())))


def menu_items(win, skip: tuple = ()) -> list[Item]:
    """Every command of the window's menu bar, with its menu path. Each menu's ``aboutToShow`` is emitted first, so
    menus that fill or update themselves when they open (Open recent project, Pop out panel, Edit's Copy as) are
    indexed as they would be shown."""
    out: list[Item] = []
    seen: set[int] = set()

    def walk(menu: QMenu, path: tuple[str, ...], parents: tuple) -> None:
        if id(menu) in seen:
            return
        seen.add(id(menu))
        try:
            menu.aboutToShow.emit()
        except Exception:  # noqa: BLE001, S110 - a menu that cannot update itself is indexed as it is
            pass
        for a in menu.actions():
            if a.isSeparator() or not a.isVisible() or isinstance(a, QWidgetAction) or a in skip:
                continue
            text = qt_text(a.text())
            if not text:
                continue
            sub = a.menu()
            if sub is not None:
                walk(sub, (*path, text), (*parents, a))
                continue
            keys = a.shortcuts()
            where = APP_NAME if _app_menu_item(a, native) else " > ".join(path)
            out.append(Item("menu", text, where, _tip(a), km.native(keys[0]) if keys else "",
                            keywords=(a.objectName(), *(km.portable(k) for k in keys)), action=a, parents=parents))

    bar = win.menuBar()
    native = bar.isNativeMenuBar()
    for top in bar.actions():
        if top.menu() is not None and top.isVisible():
            walk(top.menu(), (qt_text(top.text()),), (top,))
    return out


def key_items(win) -> list[Item]:
    """Every action Settings > Controls lists (the window's and the Methods guide's), with its keys."""
    keymap = getattr(win, "keymap", None)
    if not isinstance(keymap, km.Keymap):
        return []
    have = set(keymap.names()) | {s.name for s in km.SPECS if s.scope == "guide"}
    out = []
    for spec in km.SPECS:
        if spec.name not in have:
            continue
        keys = keymap.keys(spec.name)
        out.append(Item("key", spec.title, spec.category, f"Works {km.SCOPE_LABELS[spec.scope]}",
                        ", ".join(km.native(k) for k in keys) or "no key",
                        keywords=("settings", "controls", "keys", spec.name, *(km.portable(k) for k in keys)),
                        target=spec.name))
    return out


_GUIDE: list[Item] = []


def guide_items() -> list[Item]:
    """Every entry of the Methods guide (``chem.method_guide``)."""
    if not _GUIDE:
        from ..chem import method_guide as guide

        for e in guide.ENTRIES.values():
            _GUIDE.append(Item("guide", e.name, e.family, guide.plain(e.summary), keywords=("methods", "guide"),
                               aliases=tuple(dict.fromkeys((e.key, *e.aliases))), target=e.key))
    return list(_GUIDE)


# ====================================================================== the index: other modules' items

#: functions ``provider(win) -> list[Item]`` whose items the search adds (``register``)
PROVIDERS: list[Callable[[object], list[Item]]] = []


def register(provider: Callable[[object], list[Item]]) -> Callable[[object], list[Item]]:
    """Add ``provider``'s items to every search: it is called with the main window each time the search window
    opens and returns :class:`Item` s with an ``opener`` (what Enter does). The User guide (USER-GUIDE-1) uses it:
    ``gui.user_guide_window.help_search_items`` gives each chapter and ``##`` section as ``Item("user_guide", title,
    path, detail, keywords=..., target=..., opener=lambda: win.show_user_guide(chapter, anchor))``, registered by
    ``user_guide_window.install``. Usable as a decorator."""
    if provider not in PROVIDERS:
        PROVIDERS.append(provider)
    return provider


def unregister(provider) -> None:
    if provider in PROVIDERS:
        PROVIDERS.remove(provider)


def provided_items(win) -> list[Item]:
    """The registered providers' items; a provider that fails is left out (and logged)."""
    out: list[Item] = []
    for provider in list(PROVIDERS):
        try:
            out += [it for it in provider(win) if isinstance(it, Item)]
        except Exception as exc:  # noqa: BLE001 - one broken provider must not break the search
            log = getattr(win, "log", None)
            if callable(log):
                log(f"Help > Search: {getattr(provider, '__name__', provider)} failed: {type(exc).__name__}: {exc}")
    return out


# ====================================================================== the index: Settings

#: input widgets that are Settings fields (a QToolButton is a section's arrow, an ⓘ or a field's clear button)
FIELD_TYPES = (QAbstractButton, QComboBox, QAbstractSpinBox, QLineEdit, QPlainTextEdit, QTextEdit, QAbstractItemView,
               QKeySequenceEdit, QSlider)
#: fields whose insides are not fields of their own (a spin box's line edit, a table's header, a combo's list)
COMPOSITE = (QAbstractSpinBox, QComboBox, QKeySequenceEdit, QAbstractItemView)


def is_field(w: QWidget) -> bool:
    """``w`` is a Settings field: an input a user changes or a button with text (not a "..." browse button, not a
    read-only text box such as a report, not a table's header)."""
    if not isinstance(w, FIELD_TYPES) or isinstance(w, (QToolButton, QHeaderView)):
        return False
    if isinstance(w, QAbstractButton) and qt_text(w.text()).strip(". …") == "":
        return False
    return not (isinstance(w, (QPlainTextEdit, QTextEdit)) and w.isReadOnly())


#: buttons that reset, remove or clear settings at a click: a search result for one only opens its page, never focuses
#: or presses it (Brandon, 2026-11-30: "Settings buttons stay in results but destructive ones only open their page")
DESTRUCTIVE = re.compile(r"^\s*(reset|remove|clear|delete|forget|discard|restore|use default)\b", re.IGNORECASE)


def is_destructive(w: QWidget, label: str = "") -> bool:
    """``w`` is a push button whose click resets, removes or clears something ("Reset all", "Reset to QuantaBench
    defaults", "Remove", "Clear", "Use default"): ``label`` or its own text says so (a check box is not one)."""
    if not isinstance(w, QAbstractButton) or w.isCheckable():
        return False
    return bool(DESTRUCTIVE.search(label or qt_text(w.text())))


def _container_title(w: QWidget) -> str:
    from .collapsible import Section

    if isinstance(w, Section):
        return qt_text(w.title())
    if isinstance(w, QGroupBox):
        return qt_text(w.title())
    return ""


def _section_info(w: QWidget) -> str:
    """A section's ⓘ text or a group box's tooltip."""
    button = getattr(w, "info_button", None)
    text = button.info_text() if button is not None and hasattr(button, "info_text") else w.toolTip()
    return rich_text(text)


@dataclass
class SettingsIndex:
    items: list[Item]
    unlabeled: list[str]                          # "Compute > GPU: QSpinBox" for each field no label names
    widgets: dict[str, QWidget]                   # id -> page, section, group box or field (while the dialog lives)
    fields: list[QWidget] = field(default_factory=list)


def _layout_items(layout):
    for i in range(layout.count()):
        yield layout.itemAt(i)


def _fields_of_item(item) -> list[QWidget]:
    """The fields inside a layout item (a widget, a layout of widgets), in order."""
    out: list[QWidget] = []
    if item is None:
        return out
    w = item.widget()
    if w is not None:
        if is_field(w):
            return [w]
        if not isinstance(w, COMPOSITE):
            out += [c for c in w.findChildren(QWidget) if is_field(c) and not _inside_composite(c, w)]
        return out
    lay = item.layout()
    if lay is not None:
        for sub in _layout_items(lay):
            out += _fields_of_item(sub)
    return out


def _inside_composite(w: QWidget, stop: QWidget) -> bool:
    p = w.parentWidget()
    while p is not None and p is not stop:
        if isinstance(p, COMPOSITE) or p.isWindow():
            return True
        p = p.parentWidget()
    return False


def _form_labels(page: QWidget) -> dict[QWidget, str]:
    """field -> its form row's label (the row's first field takes it)."""
    out: dict[QWidget, str] = {}
    for form in page.findChildren(QFormLayout):
        for r in range(form.rowCount()):
            li = form.itemAt(r, QFormLayout.ItemRole.LabelRole)
            fi = form.itemAt(r, QFormLayout.ItemRole.FieldRole)
            lw = li.widget() if li is not None else None
            text = label_text(lw.text()) if isinstance(lw, QLabel) else ""
            if not text:
                continue
            found = _fields_of_item(fi)
            if found:
                out.setdefault(found[0], text)
    return out


def _captions(page: QWidget) -> dict[QWidget, str]:
    """field -> the label just before it in a row or column ("Strip these counter-ions:"), when it ends with a colon."""
    out: dict[QWidget, str] = {}
    for lay in page.findChildren(QBoxLayout):
        prev = None
        for item in _layout_items(lay):
            w = item.widget()
            if w is not None and is_field(w) and isinstance(prev, QLabel) and not prev.isHidden():
                text = rich_text(prev.text())
                if text.endswith(":") and len(text) <= 80:
                    out.setdefault(w, text.rstrip(":").strip())
            prev = w
    return out


def _own_label(w: QWidget, forms, captions, buddies) -> str:
    if w in forms:
        return forms[w]
    if isinstance(w, QAbstractButton):
        text = qt_text(w.text())
        if text:
            return text
    if w.accessibleName().strip():
        return w.accessibleName().strip()
    if w in buddies:
        return buddies[w]
    if w in captions:
        return captions[w]
    if isinstance(w, (QLineEdit, QPlainTextEdit, QTextEdit)):
        ph = w.placeholderText().strip()
        if ph and not _PATHLIKE.search(ph):
            return ph
    return ""


def _keywords(w: QWidget) -> tuple[str, ...]:
    out = ["settings"]
    if isinstance(w, QComboBox):
        out += [w.itemText(i) for i in range(w.count())]
    if isinstance(w, (QLineEdit, QPlainTextEdit)):
        ph = w.placeholderText()
        if ph and not _PATHLIKE.search(ph):
            out.append(ph)
    return tuple(out)


def settings_index(dialog) -> SettingsIndex:
    """The Settings dialog's pages, sections and fields (module docstring). ``dialog`` has ``tabs`` (its QTabWidget)."""
    items: list[Item] = []
    unlabeled: list[str] = []
    widgets: dict[str, QWidget] = {}
    all_fields: list[QWidget] = []

    def unique(key: str) -> str:
        if key not in widgets:
            return key
        n = 2
        while f"{key}#{n}" in widgets:
            n += 1
        return f"{key}#{n}"

    tabs = dialog.tabs
    for i in range(tabs.count()):
        tab, page = qt_text(tabs.tabText(i)), tabs.widget(i)
        widgets[unique(tab)] = page
        items.append(Item("page", tab, "", keywords=("settings",), target=tab))
        forms, captions = _form_labels(page), _captions(page)
        buddies = {lab.buddy(): label_text(lab.text()) for lab in page.findChildren(QLabel) if lab.buddy() is not None}
        found: list[tuple[QWidget, tuple[str, ...], str, QGroupBox | None]] = []

        def walk(w: QWidget, ctx: tuple[str, ...], box: QGroupBox | None, tab=tab, forms=forms, captions=captions,
                 buddies=buddies, found=found) -> None:
            for ch in w.children():
                if not isinstance(ch, QWidget) or ch.isWindow():
                    continue
                c, b = ctx, box
                title = _container_title(ch)
                if title:
                    c = (*ctx, title)
                    b = ch if isinstance(ch, QGroupBox) else None
                    key = unique(f"{tab}::{'>'.join(c)}")
                    widgets[key] = ch
                    items.append(Item("section", title, " > ".join((tab, *ctx)), _section_info(ch),
                                      keywords=("settings",), target=key))
                if is_field(ch):
                    found.append((ch, c, _own_label(ch, forms, captions, buddies), b))
                if not isinstance(ch, COMPOSITE):
                    walk(ch, c, b)

        walk(page, (), None)
        # a group box names the one field in it that nothing else names (Folders > Output folder), and its tables
        loose: dict[int, list[int]] = {}
        for n, (_w, _c, label, box) in enumerate(found):
            if not label and box is not None:
                loose.setdefault(id(box), []).append(n)
        for n, (w, c, label, box) in enumerate(found):
            if not label and box is not None and (len(loose[id(box)]) == 1 or isinstance(w, QAbstractItemView)):
                found[n] = (w, c, qt_text(box.title()), box)
        for w, c, label, _box in found:
            all_fields.append(w)
            where = " > ".join((tab, *c))
            if not label:
                unlabeled.append(f"{where}: {type(w).__name__} {w.objectName() or ''}".strip())
                continue
            key = unique(f"{tab}::{'>'.join(c)}::{label}")
            widgets[key] = w
            target = tab if is_destructive(w, label) else key     # a destructive button: Enter opens its page only
            items.append(Item("setting", label, where, rich_text(w.toolTip()), keywords=_keywords(w), target=target))
    return SettingsIndex(items, unlabeled, widgets, all_fields)


# ====================================================================== reveal a field in the Settings dialog


class Flash(QWidget):
    """A frame in the palette's highlight colour over a widget (or a rectangle of it) that fades out: "here it is"."""

    DURATION_MS = 1600

    def __init__(self, target: QWidget, rect: QRect | None = None):
        host = target.window()
        super().__init__(host)
        self.setObjectName("help_search_flash")
        self.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents)
        self.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.target, self.rect_ = target, rect
        self.t0 = time.monotonic()
        self.timer = QTimer(self)
        self.timer.setInterval(40)
        self.timer.timeout.connect(self._tick)
        if not self._place():                   # nothing to point at (hidden, or gone)
            self.deleteLater()
            return
        self.show()
        self.raise_()
        self.timer.start()

    def progress(self) -> float:
        return min(1.0, (time.monotonic() - self.t0) * 1000.0 / self.DURATION_MS)

    def _place(self) -> bool:
        t = self.target
        if not shiboken6.isValid(t) or not t.isVisible():
            return False
        r = self.rect_ if self.rect_ is not None else t.rect()
        seen = t.visibleRegion().boundingRect()
        if not seen.isEmpty():
            r = r.intersected(seen) if r.intersects(seen) else r
        top_left = t.mapTo(self.parentWidget(), r.topLeft())
        self.setGeometry(QRect(top_left, r.size()).adjusted(-4, -4, 4, 4))
        return True

    def _tick(self) -> None:
        if self.progress() >= 1.0 or not self._place():
            self.timer.stop()
            self.hide()
            self.deleteLater()
            return
        self.raise_()
        self.update()

    def paintEvent(self, _event) -> None:  # noqa: N802 - Qt's name
        fade = (1.0 - self.progress()) ** 1.5
        color = QColor(self.palette().color(QPalette.ColorRole.Highlight))
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        fill = QColor(color)
        fill.setAlphaF(0.16 * fade)
        color.setAlphaF(fade)
        p.setPen(QPen(color, 3))
        p.setBrush(fill)
        p.drawRoundedRect(self.rect().adjusted(2, 2, -2, -2), 5, 5)
        p.end()


def _after_shown(dialog: QWidget, fn) -> None:
    """Run ``fn`` once ``dialog`` is on screen and laid out (now, if it already is)."""
    if dialog.isVisible():
        QTimer.singleShot(0, dialog, fn)
        return

    class _Once(QObject):
        def eventFilter(self, obj, event) -> bool:  # noqa: N802 - Qt's name
            if event.type() == QEvent.Type.Show:
                obj.removeEventFilter(self)
                QTimer.singleShot(60, dialog, fn)
                self.deleteLater()
            return False

    dialog.installEventFilter(_Once(dialog))


def reveal(dialog, field: str = "", key: str = "") -> QWidget | None:
    """Show ``field`` (a :func:`settings_index` id: a page, a section or a field) in the Settings ``dialog``: its
    page in front, its sections open, then, once the dialog is shown, scrolled into view, focused and highlighted
    for a moment. ``key``: an action's name, selected on the Controls page instead. Returns the widget (None when
    the id is not in this dialog: then only its page is shown, if there is one)."""
    if key:
        return _reveal_key(dialog, key)
    tab = field.split("::", 1)[0]
    if tab:
        dialog.show_tab(tab)
    target = settings_index(dialog).widgets.get(field) if field else None
    if target is None:
        return None
    from .collapsible import Section

    p = target
    while p is not None and p is not dialog:
        if isinstance(p, Section):
            p.set_open(True)
        p = p.parentWidget()
    tabs = dialog.tabs

    def finish():
        if not shiboken6.isValid(target):
            return
        if target is tabs.currentWidget():                 # a page: its tab
            bar = tabs.tabBar()
            Flash(bar, bar.tabRect(tabs.currentIndex()))
            return
        q = target.parentWidget()
        while q is not None and q is not dialog:
            if isinstance(q, QScrollArea):
                q.ensureWidgetVisible(target, 40, 40)
            q = q.parentWidget()
        if isinstance(target, Section):
            target.toggle.setFocus(Qt.FocusReason.OtherFocusReason)
            Flash(target.toggle.parentWidget())
            return
        if isinstance(target, QGroupBox):
            inside = [w for w in target.findChildren(QWidget) if is_field(w) and not is_destructive(w)]
            if inside:
                inside[0].setFocus(Qt.FocusReason.OtherFocusReason)
        else:
            target.setFocus(Qt.FocusReason.OtherFocusReason)
        Flash(target)

    _after_shown(dialog, finish)
    return target


def _reveal_key(dialog, name: str) -> QWidget | None:
    page = getattr(dialog, "controls", None)
    if page is None or not dialog.show_tab("Controls"):
        return None
    page.search.clear()
    page.select(name)
    row = page.row_of(name)
    table = page.table

    def finish():
        if not shiboken6.isValid(table) or row < 0:
            return
        table.setFocus(Qt.FocusReason.OtherFocusReason)
        model = table.model()
        rect = table.visualRect(model.index(row, 0)).united(table.visualRect(model.index(row, model.columnCount() - 1)))
        Flash(table.viewport(), rect)

    _after_shown(dialog, finish)
    return table


# ====================================================================== the search window

ROW_ROLE = Qt.ItemDataRole.UserRole + 1


class _RowDelegate(QStyledItemDelegate):
    """A result row: the label (and its key at the right) over a smaller line with what and where it is, in the
    palette's colours (light and dark themes alike); a disabled command in the disabled colours."""

    def __init__(self, window: SearchWindow):
        super().__init__(window)
        self.window_ = window

    def sizeHint(self, option, index) -> QSize:  # noqa: N802 - Qt's name
        fm = QFontMetrics(option.font)
        return QSize(200, fm.height() * 2 + 12)

    def paint(self, painter: QPainter, option, index) -> None:
        row = index.data(ROW_ROLE)
        results = self.window_.results
        if not isinstance(row, int) or not 0 <= row < len(results):
            return super().paint(painter, option, index)
        item = results[row]
        opt = QStyleOptionViewItem(option)
        self.initStyleOption(opt, index)
        opt.text = ""
        opt.icon = QIcon()
        widget = opt.widget
        style = widget.style() if widget is not None else QApplication.style()
        style.drawControl(QStyle.ControlElement.CE_ItemViewItem, opt, painter, widget)
        selected = bool(opt.state & QStyle.StateFlag.State_Selected)
        group = QPalette.ColorGroup.Normal if item.enabled() else QPalette.ColorGroup.Disabled
        pal = opt.palette
        fg = pal.color(group, QPalette.ColorRole.HighlightedText if selected else QPalette.ColorRole.Text)
        if selected:
            muted = QColor(fg)
            muted.setAlphaF(0.75)
        else:
            muted = pal.color(group, QPalette.ColorRole.PlaceholderText)
        r = opt.rect.adjusted(10, 5, -10, -5)
        fm = QFontMetrics(opt.font)
        top = QRect(r.left(), r.top(), r.width(), fm.height())
        painter.save()
        right = 0
        if item.shortcut:
            right = fm.horizontalAdvance(item.shortcut) + 16
            painter.setFont(opt.font)
            painter.setPen(muted)
            painter.drawText(top, int(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter), item.shortcut)
        bold = QFont(opt.font)
        bold.setWeight(QFont.Weight.DemiBold)
        bfm = QFontMetrics(bold)
        painter.setFont(bold)
        painter.setPen(fg)
        painter.drawText(top.adjusted(0, 0, -right, 0), int(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter),
                         bfm.elidedText(item.title, Qt.TextElideMode.ElideRight, max(10, top.width() - right)))
        small = QFont(opt.font)
        if opt.font.pointSizeF() > 0:
            small.setPointSizeF(max(6.0, opt.font.pointSizeF() * 0.88))
        sfm = QFontMetrics(small)
        second = QRect(r.left(), top.bottom() + 2, r.width(), max(sfm.height(), r.bottom() - top.bottom() - 2))
        painter.setFont(small)
        painter.setPen(muted)
        painter.drawText(second, int(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter),
                         sfm.elidedText(item.line2(), Qt.TextElideMode.ElideMiddle, second.width()))
        painter.restore()


class SearchWindow(QFrame):
    """The search window: a search field, the results as you type and a hint line. A popup: Esc or a click outside
    closes it; the keyboard stays in the field (Up/Down/Page Up/Page Down choose, Enter opens)."""

    MAX_ROWS = 10
    WIDTH = 640

    def __init__(self, hs: HelpSearch):
        super().__init__(hs.win, Qt.WindowType.Popup)
        self.hs = hs
        self.setObjectName("help_search_window")
        self.setFrameShape(QFrame.Shape.StyledPanel)
        self.setFrameShadow(QFrame.Shadow.Raised)
        self.setAccessibleName("Search menus and settings")
        self.edit = QLineEdit()
        self.edit.setObjectName("help_search_edit")
        self.edit.setPlaceholderText("Search menus, Settings, key bindings and the Methods guide")
        self.edit.setAccessibleName("Search menus, Settings, key bindings and the Methods guide")
        self.edit.setClearButtonEnabled(True)
        self.list = QListWidget()
        self.list.setObjectName("help_search_results")
        self.list.setAccessibleName("Search results")
        self.list.setFrameShape(QFrame.Shape.NoFrame)
        self.list.setFocusPolicy(Qt.FocusPolicy.NoFocus)     # the keyboard stays in the search field
        self.list.setUniformItemSizes(True)
        self.list.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.list.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.list.setItemDelegate(_RowDelegate(self))
        self.list.setMouseTracking(True)
        self.hint = QLabel()
        self.hint.setObjectName("help_search_hint")
        self._style_hint()
        lay = QVBoxLayout(self)
        lay.setContentsMargins(6, 6, 6, 6)
        lay.setSpacing(4)
        lay.addWidget(self.edit)
        lay.addWidget(self.list)
        lay.addWidget(self.hint)
        self.items: list[Item] = []
        self.results: list[Item] = []
        self.message = ""
        self.from_field = False
        self.settings_loaded = False
        self.edit.textChanged.connect(self._on_text)
        self.edit.installEventFilter(self)
        self.list.itemClicked.connect(lambda it: self.activate(self.list.row(it)))
        self.list.currentRowChanged.connect(self._on_row)
        self.setMinimumWidth(360)

    def _style_hint(self) -> None:
        """The hint line in the theme's placeholder colour (again at each opening: the theme may have changed)."""
        pal = QPalette(self.palette())
        pal.setColor(QPalette.ColorRole.WindowText, pal.color(QPalette.ColorRole.PlaceholderText))
        self.hint.setPalette(pal)

    def _on_row(self, row: int) -> None:
        """The highlighted result is the search field's accessible description (the keyboard stays in the field)."""
        item = self.results[row] if 0 <= row < len(self.results) else None
        self.edit.setAccessibleDescription(item.spoken() if item is not None else "")

    # -------------------------------------------------------------- showing
    def popup_at(self, anchor: QPoint | None = None) -> None:
        """Show over the main window's top centre, or with the search field at ``anchor`` (global: the Help menu's
        field, so the window opens where the menu was)."""
        win = self.hs.win
        screen = (win.screen() or QApplication.primaryScreen()).availableGeometry()
        width = min(self.WIDTH, max(360, screen.width() - 40))
        self.resize(width, self.sizeHint().height())
        if anchor is not None:
            pos = QPoint(anchor.x() - 6, anchor.y() - 6)
        else:
            g = win.frameGeometry()
            bar = win.menuBar().height() if win.menuBar() is not None else 0
            pos = QPoint(g.x() + (g.width() - width) // 2, g.y() + bar + 48)
        pos.setX(max(screen.left(), min(pos.x(), screen.right() - width)))
        pos.setY(max(screen.top(), min(pos.y(), screen.bottom() - 300)))
        self.move(pos)
        self._style_hint()
        self.items = self.hs.items(settings=False)
        self.settings_loaded = False
        self.message = ""
        self.show()
        self.raise_()
        self.activateWindow()
        self.edit.setFocus(Qt.FocusReason.PopupFocusReason)
        self.refresh()
        QTimer.singleShot(0, self, self.load_settings)

    def load_settings(self) -> None:
        """Add the Settings index after the menus (read from a Settings dialog the first time, which takes a
        moment; the menus are not walked again, so the actions of menus that refill themselves stay valid)."""
        if self.settings_loaded:
            return
        self.settings_loaded = True
        menus = [i for i in self.items if i.kind == "menu"]
        rest = [i for i in self.items if i.kind != "menu"]
        self.items = menus + self.hs.settings_items() + rest
        self.refresh()                   # also when the window has closed meanwhile: its results stay current

    def set_query(self, text: str) -> None:
        self.edit.setText(text)
        self.edit.setCursorPosition(len(text))

    def append(self, text: str) -> None:
        """Keys typed in the Help menu's field after it handed over (before this window had the keyboard)."""
        self.set_query(self.edit.text() + text)

    # -------------------------------------------------------------- results
    def _on_text(self, _text: str) -> None:
        self.message = ""
        self.refresh()

    def refresh(self) -> None:
        text = self.edit.text()
        self.results = search(self.items, text) if text.strip() else []
        self.list.clear()
        for i, item in enumerate(self.results):
            row = QListWidgetItem(item.spoken())
            row.setData(ROW_ROLE, i)
            if item.detail:
                row.setToolTip(f"<div style='max-width: 420px'>{html.escape(item.detail)}</div>")
            self.list.addItem(row)
        if self.results:
            self.list.setCurrentRow(0)
        rows = min(len(self.results), self.MAX_ROWS)
        self.list.setVisible(bool(rows))
        if rows:
            h = self.list.sizeHintForRow(0) * rows + 2 * self.list.frameWidth()
            self.list.setFixedHeight(h)
        self._update_hint()
        self.resize(self.width(), self.sizeHint().height())

    def _update_hint(self) -> None:
        text = self.edit.text().strip()
        keys = "↑ ↓ choose · Enter opens · Esc closes"
        if self.message:
            hint = self.message
        elif not text:
            hint = "Type to search the menus, Settings, the key bindings and the Methods guide.  " + keys
        elif not self.results:
            hint = f"Nothing found for “{text}”."
        else:
            n = len(self.results)
            hint = f"{n} found · {keys}"
        if text and not self.settings_loaded:
            hint += " (reading Settings...)"
        self.hint.setText(hint)

    def current(self) -> Item | None:
        r = self.list.currentRow()
        return self.results[r] if 0 <= r < len(self.results) else None

    def move_selection(self, step: int) -> None:
        n = len(self.results)
        if n:
            self.list.setCurrentRow(max(0, min(n - 1, self.list.currentRow() + step)))
            self.message = ""
            self._update_hint()

    def activate(self, row: int | None = None) -> bool:
        """Open result ``row`` (the current one by default): False when there is none or it is a disabled command
        (the hint line says so and the window stays)."""
        r = self.list.currentRow() if row is None else row
        if not 0 <= r < len(self.results):
            return False
        item = self.results[r]
        self.list.setCurrentRow(r)
        if not item.enabled():
            self.message = f"“{item.title}” is not available now ({item.path or KIND_LABELS[item.kind]})."
            self._update_hint()
            return False
        self.close()
        QTimer.singleShot(0, self.hs, lambda: self.hs.run(item))
        return True

    # -------------------------------------------------------------- keys
    def eventFilter(self, obj, event) -> bool:  # noqa: N802 - Qt's name
        if obj is self.edit and event.type() == QEvent.Type.KeyPress:
            k = event.key()
            page = max(1, self.MAX_ROWS - 1)
            if k == Qt.Key.Key_Down:
                self.move_selection(1)
            elif k == Qt.Key.Key_Up:
                self.move_selection(-1)
            elif k == Qt.Key.Key_PageDown:
                self.move_selection(page)
            elif k == Qt.Key.Key_PageUp:
                self.move_selection(-page)
            elif k in (Qt.Key.Key_Return, Qt.Key.Key_Enter):
                self.activate()
            elif k == Qt.Key.Key_Escape:
                self.close()
            else:
                return False
            return True
        return False

    def hideEvent(self, event) -> None:  # noqa: N802 - Qt's name
        self.from_field = False
        super().hideEvent(event)


# ====================================================================== the controller


class HelpSearch(QObject):
    """The window's search: the Help menu's field or item, the ``help.search`` action and the search window."""

    def __init__(self, win, menu: QMenu, native: bool | None = None):
        super().__init__(win)
        self.win, self.menu = win, menu
        self.native = win.menuBar().isNativeMenuBar() if native is None else bool(native)
        self.window_: SearchWindow | None = None
        self._settings: list[Item] | None = None
        self._settings_for = None
        self.unlabeled: list[str] = []
        self._indexing = False
        first = menu.actions()[0] if menu.actions() else None
        self.action = QAction(TITLE, win)
        self.action.triggered.connect(lambda _c=False: self.open())
        self.field: QLineEdit | None = None
        self.field_action: QWidgetAction | None = None
        if self.native:              # macOS (and global menu bars): a menu item; the system's Help search stays
            menu.insertAction(first, self.action)
        else:
            self.field_action = self._field_action(menu)
            menu.insertAction(first, self.field_action)
            menu.aboutToShow.connect(self._menu_opening)
        if first is not None:
            menu.insertSeparator(first)
        km.bind(win, self.action, ACTION, TIP)        # window-wide key; Settings > Controls rebinds it
        keymap = getattr(win, "keymap", None)
        if isinstance(keymap, km.Keymap):
            keymap.changed.connect(self._update_placeholder)
        self._update_placeholder()

    # -------------------------------------------------------------- the Help menu's field
    def _field_action(self, menu: QMenu) -> QWidgetAction:
        box = QWidget(menu)
        lay = QHBoxLayout(box)
        lay.setContentsMargins(6, 4, 6, 4)
        self.field = QLineEdit(box)
        self.field.setObjectName("help_menu_search")
        self.field.setClearButtonEnabled(True)
        self.field.setMinimumWidth(280)
        self.field.setAccessibleName("Search menus and settings")
        self.field.setToolTip(TIP + ": type, and the results open in the search window")
        lay.addWidget(self.field)
        self.field.textEdited.connect(self._field_typed)
        self.field.returnPressed.connect(lambda: self._hand_over(self.field.text()))
        wa = QWidgetAction(menu)
        wa.setObjectName("help_menu_search_action")
        wa.setDefaultWidget(box)
        return wa

    def _update_placeholder(self) -> None:
        if self.field is None or not shiboken6.isValid(self.field):
            return
        key = ", ".join(km.native(k) for k in self.action.shortcuts()[:1])
        self.field.setPlaceholderText(f"Search menus and settings ({key})" if key else "Search menus and settings")

    def _menu_opening(self) -> None:
        if not self._indexing:
            QTimer.singleShot(0, self.menu, self._focus_field)

    def _focus_field(self) -> None:
        """The field has the keyboard while the Help menu is open, as macOS's Help search does."""
        if self.menu.isVisible() and self.field is not None:
            self.menu.setActiveAction(self.field_action)
            self.field.setFocus(Qt.FocusReason.PopupFocusReason)

    def _field_typed(self, text: str) -> None:
        if not text:
            return
        w = self.window_
        if w is not None and w.isVisible() and w.from_field:
            self.field.clear()
            w.append(text)
            return
        self._hand_over(text)

    def _hand_over(self, text: str) -> None:
        """The search window takes over from the field, where the menu was, with what was typed."""
        anchor = self.field.mapToGlobal(QPoint(0, 0)) if self.field is not None and self.field.isVisible() else None
        if self.field is not None:
            self.field.clear()
        if self.menu.isVisible():
            self.menu.close()
        w = self.open(text, anchor)
        w.from_field = True

    # -------------------------------------------------------------- the index
    def settings_items(self) -> list[Item]:
        """The Settings index, read once from a Settings dialog built for it (again when the hardware report, which
        adds the This computer section and the GPU names, has changed)."""
        report = getattr(self.win, "report", None)
        if self._settings is None or self._settings_for is not report:
            from .settings_dialog import SettingsDialog

            dlg = None
            try:
                dlg = SettingsDialog(self.win.s, report, self.win)
                idx = settings_index(dlg)
                self._settings, self.unlabeled = idx.items, idx.unlabeled
            except Exception as exc:  # noqa: BLE001 - the menus and the guide are still searchable
                self._settings = []
                log = getattr(self.win, "log", None)
                if callable(log):
                    log(f"Help > Search: could not read the Settings dialog: {type(exc).__name__}: {exc}")
            finally:
                if dlg is not None:
                    dlg.deleteLater()
            self._settings_for = report
        return self._settings

    def items(self, settings: bool = True) -> list[Item]:
        """Everything the search finds: the menus (as they are now), Settings, the key bindings, the guide."""
        self._indexing = True
        try:
            out = menu_items(self.win, skip=(self.action,))
        finally:
            self._indexing = False
        if settings:
            out += self.settings_items()
        return out + provided_items(self.win) + key_items(self.win) + guide_items()

    def search(self, text: str, limit: int = 60) -> list[Item]:
        return search(self.items(), text, limit)

    # -------------------------------------------------------------- open and run
    def open(self, text: str = "", anchor: QPoint | None = None) -> SearchWindow:
        if self.window_ is None:
            self.window_ = SearchWindow(self)
        w = self.window_
        w.popup_at(anchor)
        w.set_query(text)
        return w

    def run(self, item: Item) -> None:
        """What Enter on ``item`` does."""
        win = self.win
        if item.opener is not None:              # a provider's item (register)
            item.opener()
        elif item.kind == "menu":
            if item.enabled():
                item.action.trigger()
        elif item.kind in ("page", "section", "setting"):
            win.open_settings(tab=item.target.split("::", 1)[0], field=item.target)
        elif item.kind == "key":
            win.open_settings(tab="Controls", key=item.target)
        elif item.kind == "guide":
            win.show_methods_guide(item.target)


def install(win) -> HelpSearch:
    """Help > Search on ``win``: the field (Windows, Linux) or item (a native menu bar) at the top of its Help menu."""
    menu = next((a.menu() for a in win.menuBar().actions()
                 if a.menu() is not None and a.text().replace("&", "") == "Help"), None)
    if menu is None:
        menu = win.menuBar().addMenu("&Help")
    hs = HelpSearch(win, menu)
    win.help_search = hs
    return hs
