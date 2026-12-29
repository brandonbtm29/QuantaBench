"""Help > User guide...: the chapters of ``quantabench.user_guide`` with a table of contents, a search and Find in page.

CONTRACT:

    show(win, chapter="", anchor="") -> UserGuideWindow
        Opens (or raises) the window owned by ``win`` at ``chapter`` (a key, slug, number or title, as
        ``user_guide.get``; "" = the chapter shown, else the first) and its section ``anchor``.
        ``MainWindow.show_user_guide`` calls it, and so can Help search (UI-10) for a ``user_guide.search`` hit.

    install(win)
        Registers ``help_search_items`` with Help > Search (UI-10): every chapter and every ``##`` section of the
        guide is a result of kind "user_guide"; Enter opens it with ``win.show_user_guide(chapter, anchor)``.

The left side lists the chapters by order, each with its ``##`` sections. Typing in the search box keeps the chapters
and sections that match (``user_guide.search``: titles, keywords and text) and lists the matches on the right with a
line of their text; Enter opens the first. A chapter is its Markdown, rendered by ``QTextBrowser.setMarkdown``.
Links (``user_guide.resolve``): another chapter or a section stays in the window, ``methods:`` opens the Methods guide
at that entry, a file of the repository opens on GitHub and a web page in the web browser. Find in page is the bar
under the page: Ctrl+F (the keymap's ``help.guide_find``, shared with the Methods guide's search box) puts the cursor
there, Enter finds the next match and Shift+Enter the previous one, and every match is highlighted.
"""

from __future__ import annotations

import html

from PySide6.QtCore import QEvent, Qt, QTimer, QUrl
from PySide6.QtGui import QColor, QDesktopServices, QTextCharFormat, QTextCursor, QTextDocument
from PySide6.QtWidgets import (
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QSplitter,
    QTextBrowser,
    QTextEdit,
    QToolButton,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .. import user_guide as ug
from . import keymap

TITLE = "User guide"
KEY_ROLE = Qt.ItemDataRole.UserRole            # (chapter key, section anchor); "" = the chapter
MATCH_BACKGROUND = QColor(255, 226, 110)
MATCH_FOREGROUND = QColor(0, 0, 0)
MAX_HIGHLIGHTS = 2000


class UserGuideWindow(QWidget):
    def __init__(self, parent=None, folder=None):
        super().__init__(parent, Qt.WindowType.Window)
        self.setWindowTitle(f"QuantaBench {TITLE}")
        self.setObjectName("user_guide")
        self.resize(1040, 740)
        self.folder = folder
        self.chapters = ug.list_chapters(folder)
        self.by_key = {c.key: c for c in self.chapters}
        self.open_external = QDesktopServices.openUrl          # web pages and repository files (a seam for tests)
        self.current_key = ""
        self.current_anchor = ""
        self.results_shown = False
        self.hits: list[ug.Hit] = []
        self.match_count = 0
        self._positions: dict[str, int] = {}

        self.search = QLineEdit()
        self.search.setPlaceholderText("Search the guide: titles, keywords and text (launcher, update, run folder)")
        self.search.setClearButtonEnabled(True)
        self.count_label = QLabel()
        self.count_label.setStyleSheet("color: gray;")
        self.tree = QTreeWidget()
        self.tree.setHeaderHidden(True)
        self.tree.setMinimumWidth(240)
        self.items: dict[tuple[str, str], QTreeWidgetItem] = {}
        for c in self.chapters:
            top = QTreeWidgetItem([c.title])
            top.setData(0, KEY_ROLE, (c.key, ""))
            top.setToolTip(0, ", ".join(c.keywords))
            font = top.font(0)
            font.setBold(True)
            top.setFont(0, font)
            self.tree.addTopLevelItem(top)
            self.items[(c.key, "")] = top
            for h in c.headings:
                if h.level == 2:
                    it = QTreeWidgetItem([h.title])
                    it.setData(0, KEY_ROLE, (c.key, h.anchor))
                    top.addChild(it)
                    self.items[(c.key, h.anchor)] = it
        self.browser = QTextBrowser()
        self.browser.setOpenLinks(False)             # every link goes through _on_anchor
        self.browser.anchorClicked.connect(self._on_anchor)
        if self.chapters:
            self.browser.setSearchPaths([str(self.chapters[0].path.parent)])     # pictures: img/...

        self.find_edit = QLineEdit()
        self.find_edit.setPlaceholderText("Find in page (Enter: next, Shift+Enter: previous)")
        self.find_edit.setClearButtonEnabled(True)
        self.find_edit.installEventFilter(self)
        self.browser.viewport().installEventFilter(self)     # a resize fits the pictures again
        self.find_prev = QToolButton()
        self.find_prev.setText("Previous")
        self.find_prev.clicked.connect(lambda _c=False: self.find(backward=True))
        self.find_next = QToolButton()
        self.find_next.setText("Next")
        self.find_next.clicked.connect(lambda _c=False: self.find())
        self.find_label = QLabel()
        self.find_label.setStyleSheet("color: gray;")
        find_row = QHBoxLayout()
        find_row.addWidget(self.find_edit, 1)
        find_row.addWidget(self.find_prev)
        find_row.addWidget(self.find_next)
        find_row.addWidget(self.find_label)
        page = QWidget()
        page_lay = QVBoxLayout(page)
        page_lay.setContentsMargins(0, 0, 0, 0)
        page_lay.addWidget(self.browser, 1)
        page_lay.addLayout(find_row)

        split = QSplitter(Qt.Orientation.Horizontal)
        split.addWidget(self.tree)
        split.addWidget(page)
        split.setStretchFactor(1, 1)
        split.setSizes([290, 750])
        top_row = QHBoxLayout()
        top_row.addWidget(self.search, 1)
        top_row.addWidget(self.count_label)
        lay = QVBoxLayout(self)
        lay.addLayout(top_row)
        lay.addWidget(split, 1)

        self.tree.currentItemChanged.connect(self._on_item)
        self.search.textChanged.connect(self.apply_filter)
        self.search.returnPressed.connect(self._open_first)
        self.find_edit.textChanged.connect(self._on_find_text)
        # Find (Ctrl+F): the keymap's action of the guide windows, with the main window's keys when it has them
        self.a_find = keymap.local_action(self, "help.guide_find", self.focus_find)
        keymap.bind(parent, self.a_find, "help.guide_find")
        self.count_label.setText(self._count_text())
        if self.chapters:
            self.show_chapter(self.chapters[0].key)
        else:
            self.browser.setPlainText(f"No User guide chapters were found in {ug.FOLDER}.")

    # ------------------------------------------------------------------ navigation
    def chapter(self) -> ug.Chapter | None:
        """The chapter shown (or the last one shown, while search results are on the page)."""
        return self.by_key.get(self.current_key)

    def show_chapter(self, name: str = "", anchor: str = "") -> bool:
        """Show chapter ``name`` (a key, slug, number or title; "" = the one shown, else the first) at section
        ``anchor``. False when there is no such chapter (nothing changes) or no such section (the chapter's top)."""
        c = self.by_key.get(name) or (ug.get(name, self.folder) if name else None)
        if c is None and not name:
            c = self.chapter() or (self.chapters[0] if self.chapters else None)
        if c is None:
            return False
        anchor = anchor or ""
        found = not anchor or anchor in c.anchors
        if not found:
            anchor = ""
        item = self.items.get((c.key, anchor)) or self.items.get((c.key, ""))
        if item is not None and (item.isHidden() or (item.parent() is not None and item.parent().isHidden())):
            self.search.blockSignals(True)               # a chapter the filter hides: clear the filter first
            self.search.clear()
            self.search.blockSignals(False)
            self.hits = []
            self._filter(None)
            self.count_label.setText(self._count_text())
        if c.key != self.current_key or self.results_shown:
            self.browser.setMarkdown(c.document)
            self.fit_pictures()
            self.current_key = c.key
            self.results_shown = False
            self._positions = self._heading_positions(c)
            self._highlight(self.find_edit.text())
        self.current_anchor = anchor
        if item is not None:
            self.tree.blockSignals(True)
            self.tree.setCurrentItem(item)
            self.tree.blockSignals(False)
            if item.parent() is not None:
                item.parent().setExpanded(True)
            else:
                item.setExpanded(True)
            self.tree.scrollToItem(item)
        if anchor:
            self.scroll_to(anchor)
        else:
            self.browser.moveCursor(QTextCursor.MoveOperation.Start)
            self.browser.verticalScrollBar().setValue(0)
        return found

    def fit_pictures(self) -> int:
        """Shrink the page's pictures to its width (``setMarkdown`` shows them at their full size); the number of
        pictures. They are never enlarged."""
        doc = self.browser.document()
        room = self.browser.viewport().width() - 2 * int(doc.documentMargin()) - 4
        n, b = 0, doc.begin()
        while b.isValid():
            it = b.begin()
            while not it.atEnd():
                frag = it.fragment()
                if frag.charFormat().isImageFormat():
                    fmt = frag.charFormat().toImageFormat()
                    picture = doc.resource(QTextDocument.ResourceType.ImageResource, QUrl(fmt.name()))
                    native = picture.width() / picture.devicePixelRatio() if hasattr(picture, "width") else 0
                    if native > 0 and room > 50:
                        n += 1
                        width = min(native, room)
                        if abs(fmt.width() - width) > 0.5:
                            fmt.setWidth(width)
                            cur = QTextCursor(doc)
                            cur.setPosition(frag.position())
                            cur.setPosition(frag.position() + frag.length(), QTextCursor.MoveMode.KeepAnchor)
                            cur.setCharFormat(fmt)
                it += 1
            b = b.next()
        return n

    def _heading_positions(self, c: ug.Chapter) -> dict[str, int]:
        """Anchor -> the document position of its heading block. The heading blocks of the page are the chapter's
        headings in order (after the title the page adds); if Qt saw a different number, by their text."""
        blocks = []
        b = self.browser.document().begin()
        while b.isValid():
            if b.blockFormat().headingLevel() > 0:
                blocks.append(b)
            b = b.next()
        if blocks and not c.body.lstrip().startswith("# "):
            blocks = blocks[1:]                          # the title the page adds (Chapter.document)
        if len(blocks) == len(c.headings):
            return {h.anchor: blk.position() for h, blk in zip(c.headings, blocks)}
        out, seen = {}, {}
        for blk in blocks:
            base = ug.anchor_of(blk.text())
            n = seen.get(base, 0)
            seen[base] = n + 1
            out.setdefault(base if n == 0 else f"{base}-{n}", blk.position())
        return out

    def scroll_to(self, anchor: str) -> bool:
        """Put section ``anchor``'s heading at the top of the page (and the cursor on it: Find starts there)."""
        pos = self._positions.get(anchor)
        if pos is None:
            return False
        block = self.browser.document().findBlock(pos)
        self.browser.setTextCursor(QTextCursor(block))

        def to_top():
            rect = self.browser.document().documentLayout().blockBoundingRect(block)
            self.browser.verticalScrollBar().setValue(int(rect.top()))

        to_top()
        QTimer.singleShot(0, to_top)                     # again once the page is laid out (a window just opened)
        return True

    def _on_item(self, item, _previous=None) -> None:
        if item is None:
            return
        key, anchor = item.data(0, KEY_ROLE)
        self.show_chapter(key, anchor)

    def _on_anchor(self, url: QUrl) -> None:
        c = self.chapter() or (self.chapters[0] if self.chapters else None)
        if c is None:
            return
        link = ug.resolve(c, url.toString())
        if link.kind == "chapter" and link.ok:
            self.show_chapter(link.target, link.anchor)
        elif link.kind == "methods" and link.ok:
            from . import method_guide_window

            method_guide_window.show(self.parentWidget() or self, link.target)
        elif link.url:
            self.open_external(QUrl(link.url))

    def _open_first(self) -> None:
        if self.hits:
            self.show_chapter(self.hits[0].chapter.key, self.hits[0].anchor)

    # ------------------------------------------------------------------ search
    def _count_text(self, hits: list[ug.Hit] | None = None) -> str:
        n = len(self.chapters)
        if hits is None:
            return f"{n} chapter{'s' if n != 1 else ''}"
        chapters = len({h.chapter.key for h in hits})
        return f"{len(hits)} match{'es' if len(hits) != 1 else ''} in {chapters} of {n} chapters"

    def apply_filter(self, text: str = "") -> None:
        """Keep the chapters and sections matching ``text`` in the list and show the matches on the page; empty
        text shows every chapter again (and the chapter that was shown)."""
        text = (text or "").strip()
        if not text:
            self.hits = []
            self._filter(None)
            self.count_label.setText(self._count_text())
            if self.results_shown:
                self.show_chapter(self.current_key)
            return
        self.hits = ug.search(text, self.folder)
        self._filter(self.hits)
        self.count_label.setText(self._count_text(self.hits))
        self._show_results(text, self.hits)

    def _filter(self, hits: list[ug.Hit] | None) -> None:
        """Hide the chapters and sections without a hit (None shows all). A chapter found as a whole (its title,
        keywords or opening text) keeps all its sections."""
        keys = None if hits is None else {(h.chapter.key, h.anchor) for h in hits}
        chapters = None if hits is None else {h.chapter.key for h in hits}
        for i in range(self.tree.topLevelItemCount()):
            top = self.tree.topLevelItem(i)
            key = top.data(0, KEY_ROLE)[0]
            whole = keys is None or (key, "") in keys
            top.setHidden(chapters is not None and key not in chapters)
            for j in range(top.childCount()):
                child = top.child(j)
                child.setHidden(not whole and tuple(child.data(0, KEY_ROLE)) not in keys)
            if chapters is not None:
                top.setExpanded(key in chapters)

    def _show_results(self, text: str, hits: list[ug.Hit]) -> None:
        parts = [f"<h2>Matching “{html.escape(text)}”</h2>"]
        if not hits:
            parts.append("<p>Nothing in the User guide matches. The Methods guide (Help &gt; Methods guide...) "
                         "explains the methods, basis sets and solvent models themselves.</p>")
        else:
            rows = []
            for h in hits:
                href = h.chapter.path.name + (f"#{h.anchor}" if h.anchor else "")
                snippet = f"<br><span style='color: gray;'>{html.escape(h.snippet)}</span>" if h.snippet else ""
                rows.append(f'<li><a href="{html.escape(href)}">{html.escape(h.title)}</a>{snippet}</li>')
            parts.append("<ul>" + "".join(rows) + "</ul>")
        self.browser.setHtml("\n".join(parts))
        self.results_shown = True
        self._positions = {}
        self._highlight(self.find_edit.text())

    def visible_keys(self) -> list[str]:
        """The chapters the list shows (keys, in order)."""
        return [k for (k, a), it in self.items.items() if not a and not it.isHidden()]

    def visible_sections(self, key: str) -> list[str]:
        """The anchors of chapter ``key``'s sections the list shows."""
        return [a for (k, a), it in self.items.items() if k == key and a and not it.isHidden()]

    # ------------------------------------------------------------------ find in page
    def focus_find(self) -> None:
        self.find_edit.setFocus(Qt.FocusReason.ShortcutFocusReason)
        self.find_edit.selectAll()

    def find(self, text: str | None = None, backward: bool = False) -> bool:
        """Select the next (``backward``: previous) match of ``text`` (default: the find box's) on the page, from
        the cursor and round the end; True when there is one."""
        text = self.find_edit.text() if text is None else text
        if not text:
            self._highlight("")
            return False
        flags = QTextDocument.FindFlag.FindBackward if backward else QTextDocument.FindFlag(0)
        found = self.browser.find(text, flags)
        if not found:                                    # round the end of the page
            cur = self.browser.textCursor()
            cur.movePosition(QTextCursor.MoveOperation.End if backward else QTextCursor.MoveOperation.Start)
            self.browser.setTextCursor(cur)
            found = self.browser.find(text, flags)
        self._highlight(text)
        return found

    def _on_find_text(self, text: str) -> None:
        """Typing: find from where the current match starts, so the match grows with the text."""
        cur = self.browser.textCursor()
        cur.setPosition(cur.selectionStart())
        self.browser.setTextCursor(cur)
        self.find(text)

    def _highlight(self, text: str) -> None:
        """Highlight every match of ``text`` on the page, and count them."""
        selections = []
        if text:
            doc = self.browser.document()
            fmt = QTextCharFormat()
            fmt.setBackground(MATCH_BACKGROUND)
            fmt.setForeground(MATCH_FOREGROUND)
            cur = doc.find(text, 0)
            while not cur.isNull() and len(selections) < MAX_HIGHLIGHTS:
                sel = QTextEdit.ExtraSelection()
                sel.cursor = cur
                sel.format = fmt
                selections.append(sel)
                cur = doc.find(text, cur)
        self.browser.setExtraSelections(selections)
        self.match_count = len(selections)
        if not text:
            self.find_label.setText("")
        else:
            n = self.match_count
            self.find_label.setText("No match" if n == 0 else f"{n} match{'es' if n != 1 else ''}")

    def eventFilter(self, obj, event) -> bool:  # noqa: N802 - Qt's name
        if obj is self.browser.viewport() and event.type() == QEvent.Type.Resize:
            QTimer.singleShot(0, self.fit_pictures)
        if obj is self.find_edit and event.type() == QEvent.Type.KeyPress \
                and event.key() in (Qt.Key.Key_Return, Qt.Key.Key_Enter):
            self.find(backward=bool(event.modifiers() & Qt.KeyboardModifier.ShiftModifier))
            return True
        return super().eventFilter(obj, event)


#: the most text of a section that Help > Search keeps for its lowest-ranked match (and the row's tooltip)
SEARCH_DETAIL_CHARS = 300


def _brief(markdown: str) -> str:
    text = " ".join(ug.plain_text(markdown).split())
    return text if len(text) <= SEARCH_DETAIL_CHARS else text[:SEARCH_DETAIL_CHARS].rsplit(" ", 1)[0] + " ..."


def help_search_items(win) -> list:
    """Help > Search's results for the User guide (UI-10's provider): each chapter (its title, keywords and opening
    text) and each of its ``##`` sections (path: the chapter's title). Enter opens it in ``win``'s User guide."""
    from .help_search import Item

    out = []
    for c in ug.list_chapters():
        intro = next((s for s in c.sections if not s.anchor), None)
        out.append(Item("user_guide", c.title, "", _brief(intro.markdown if intro else ""), keywords=c.keywords,
                        target=c.key, opener=lambda c=c: win.show_user_guide(c.key)))
        for s in c.sections:
            if s.anchor and s.level == 2:
                out.append(Item("user_guide", ug.plain_inline(s.title), c.title, _brief(s.markdown),
                                target=f"{c.key}#{s.anchor}",
                                opener=lambda c=c, s=s: win.show_user_guide(c.key, s.anchor)))
    return out


def install(win) -> None:
    """Add the User guide to Help > Search (once; ``help_search.register`` keeps one copy of a provider)."""
    from . import help_search

    help_search.register(help_search_items)


def show(win, chapter: str = "", anchor: str = "") -> UserGuideWindow:
    """Open (or raise) ``win``'s User guide at ``chapter`` and section ``anchor``."""
    w = getattr(win, "user_guide", None)
    if w is None:
        w = UserGuideWindow(win)
        win.user_guide = w
    w.show()
    w.raise_()
    w.activateWindow()
    if chapter or anchor:
        w.show_chapter(chapter, anchor)
    return w
