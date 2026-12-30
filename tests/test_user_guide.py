"""The User guide (USER-GUIDE-1): every chapter's header and links, the loader and its search, ``quantabench-cli guide``
and Help > User guide... (offscreen)."""

import re
from pathlib import Path

import pytest
from conftest import HAS_DISPLAY

from quantabench import user_guide as ug

ROOT = Path(__file__).resolve().parents[1]
gui = pytest.mark.skipif(not HAS_DISPLAY, reason="needs a display (run under xvfb-run on Linux)")
HEADER = "---\ntitle: {title}\norder: {order}\nkeywords: {kw}\n---\n"


def _write(folder: Path, name: str, text: str) -> None:
    (folder / name).write_text(text, encoding="utf-8")


# ================================================================================ what the chapters tell the reader to do
_PLACEHOLDER = re.compile(r"\.\.\.|[\[|<]|\b(?:DIR|FILE|NAME|SMILES|RUN|RUN_DIR|CHAPTER|COMPOUND|KEY|MOLECULE|TEXT|JOB|KIND|VALUE|PS|N|K)\b")
_QUOTED = re.compile(r"\"[^\"]*\"|'[^']*'")


def _commands(chapter):
    """(line, command) for every ``quantabench-cli ...`` of a chapter, in a code block or in backticks, that is written out in full
    (no DIR, FILE or [option] in it). A command that goes on after a backslash is one command."""
    text = re.sub(r"\\\n\s*", " ", chapter.body)
    fence = False
    for n, line in enumerate(text.split("\n"), 1):
        if line.lstrip().startswith("```"):
            fence = not fence
            continue
        found = [line.strip()] if fence and line.strip().startswith("quantabench-cli ") else \
            [] if fence else re.findall(r"`(quantabench-cli [^`]+)`", line)
        for c in found:
            c = c.split(" #")[0].strip()
            if not _PLACEHOLDER.search(_QUOTED.sub("", c)):
                yield n, c


def test_every_command_in_the_guide_is_one_the_command_line_takes():
    """A chapter written before an option was renamed would send the reader to an error (``columns --with``, 2026-12-25). A command
    named without its arguments ("`quantabench-cli pubchem` adds ...") is fine: only an option or a choice that does not exist fails."""
    import contextlib
    import io
    import shlex

    from quantabench import cli

    parser = cli.build_parser()
    checked, bad = 0, []
    for c in ug.list_chapters():
        if c.number == "50":                                    # generated, and it lists options, not commands to run
            continue
        for n, command in _commands(c):
            err = io.StringIO()
            try:
                with contextlib.redirect_stderr(err), contextlib.redirect_stdout(io.StringIO()):
                    parser.parse_args(shlex.split(command)[1:])
            except SystemExit as exc:
                said = err.getvalue().strip().splitlines()[-1:] or [""]
                if exc.code and "the following arguments are required" not in said[0]:
                    bad.append(f"{c.path.name}:{n}: {command}: {said[0]}")
            checked += 1
    assert not bad, "\n".join(bad)
    assert checked > 100


_MENU_PATH = re.compile(r"\b(File|Edit|Build|View|Tools|Help)\*{0,2} > ")
#: menus that fill themselves when they open, the guide's own placeholder, and Help's search (a menu entry on macOS only, a field elsewhere)
_DYNAMIC = ("view > pop out panel", "view > (a dock's name)", "file > open recent project", "help > search menus and settings")


@gui
def test_every_menu_path_in_the_guide_is_in_the_window(tmp_path):
    """"Tools > pKa..." in a chapter has to be where the window has it: the menus were regrouped once (UI-11) and will be again."""
    pytest.importorskip("PySide6")
    import time

    from quantabench import settings as sm
    from quantabench.gui.main_window import MainWindow

    def plain(text):
        return " ".join(text.replace("**", "").replace("*", "").replace("`", "").replace("&", "").split()).lower()

    app = _app()
    w = MainWindow(sm.Settings(output_dir=str(tmp_path)))
    try:
        have = set()

        def walk(menu, path):
            for a in menu.actions():
                if a.isSeparator() or not a.text():
                    continue
                here = [*path, a.text()]
                have.add(plain(" > ".join(here)))
                have.add(plain(" > ".join(here)).rstrip("."))
                if a.menu() is not None:
                    walk(a.menu(), here)

        for a in w.menuBar().actions():
            if a.menu() is not None:
                walk(a.menu(), [a.text()])
        assert "tools > find a property..." in have and "view > workspace > build" in have
        bad = []
        for c in ug.list_chapters():
            raw = " ".join(" ".join(line for _i, line in ug._outside_code(c.body)).split())     # a path may wrap over two lines
            for m in _MENU_PATH.finditer(raw):
                rest = plain(raw[m.start():m.start() + 120])
                if not any(rest.startswith(h) for h in have) and not rest.startswith(_DYNAMIC):
                    bad.append(f"{c.path.name}: {raw[m.start():m.start() + 60]!r}")
        assert not bad, "\n".join(bad)
    finally:
        w.close()
        t = time.time()
        while not w.closed and time.time() - t < 30:
            app.processEvents()


# ============================================================================================ the chapters
def test_every_chapter_has_its_header_and_every_link_resolves():
    chapters = ug.list_chapters()
    assert [c.key for c in chapters][:2] == ["00-about", "10-getting-started"]
    assert sorted(c.path.name for c in chapters) == sorted(p.name for p in ug.FOLDER.glob("*.md"))   # all read
    assert [c.order for c in chapters] == sorted(c.order for c in chapters)
    for c in chapters:
        assert ug.FILE_RE.match(c.path.name) and int(c.number) == c.order, c.path.name
        assert c.title and c.keywords and all(c.keywords), c.path.name
        assert c.headings, f"{c.path.name} has no sections"
    # headers, names, orders, titles, and every link and picture (chapters and their sections, Methods guide
    # entries, files of the repository and their sections)
    assert ug.problems() == []


def test_the_first_chapter_links_the_docs_and_the_methods_guide():
    c = ug.get("10")
    found = ug.links(c)
    kinds = {ln.kind for ln in found}
    assert {"chapter", "methods", "repo"} <= kinds and all(ln.ok for ln in found)
    repo = {ln.target for ln in found if ln.kind == "repo"}
    assert {"docs/INSTALL.md", "docs/ENGINES.md"} <= repo
    assert all((ROOT / t).is_file() for t in repo)
    assert {ln.target for ln in found if ln.kind == "methods"} >= {"mmff94s", "aimnet2"}
    for a in ("installing", "a-first-molecule", "the-workspaces", "updating", "where-files-live"):
        assert a in c.anchors


def test_the_chapters_ship_with_the_package():
    # hatch's wheel takes every file under src/quantabench (not only .py): the chapters and img/ go with it
    assert 'packages = ["src/quantabench"]' in (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    assert ug.FOLDER == (ROOT / "src" / "quantabench" / "user_guide").resolve()


# ============================================================================================ the loader
def test_headers_names_and_links_are_checked(tmp_path):
    _write(tmp_path, "10-first.md", HEADER.format(title="First", order=10, kw="alpha, beta") + (
        "Intro text.\n\n## A section\n\n"
        "See [the second](20-second.md#its-part), [here](#a-section), [missing](20-second.md#nope),\n"
        "[gone](30-gone.md), [ff](methods:mmff94s), [also](guide:6-31gs), [bad](methods:no-such-entry),\n"
        "[install](../../../docs/INSTALL.md#updating), [short](docs/INSTALL.md), [no file](docs/NOPE.md),\n"
        "[no section](docs/INSTALL.md#no-such-section), [web](https://example.org), ![pic](img/none.png),\n"
        "[odd](ftp://example.org/x)\n\n"
        "```\n[not a link](nowhere.md)\n```\n\n`[code](nowhere.md)` and a [split\nlink](20-second.md).\n"))
    _write(tmp_path, "20-second.md", HEADER.format(title="Second", order=20, kw="gamma")
           + "## Its part\n\nText.\n\n## Its part\n\nAgain.\n")
    _write(tmp_path, "25-bad.md", "no header here\n")
    _write(tmp_path, "30-wrong.md", HEADER.format(title="Wrong", order=31, kw="x"))
    _write(tmp_path, "40-noorder.md", "---\ntitle: No order\norder: x\nkeywords: a\n---\n")
    _write(tmp_path, "45-nokeys.md", "---\ntitle: No keys\norder: 45\n---\n")
    _write(tmp_path, "Upper.md", HEADER.format(title="Second", order=50, kw="y"))

    chapters = ug.list_chapters(tmp_path)
    assert [c.key for c in chapters] == ["10-first", "20-second", "30-wrong", "Upper"]
    first, second = chapters[0], chapters[1]
    assert first.keywords == ("alpha", "beta") and first.slug == "first" and first.number == "10"
    assert [h.anchor for h in second.headings] == ["its-part", "its-part-1"]       # repeats numbered, as GitHub
    assert first.document.startswith("# First\n\n")

    by = {ln.href: ln for ln in ug.links(first)}
    assert "nowhere.md" not in by                                                  # code is not read for links
    ok = {"20-second.md#its-part": ("chapter", "20-second"), "#a-section": ("chapter", "10-first"),
          "methods:mmff94s": ("methods", "mmff94s"), "guide:6-31gs": ("methods", "6-31g*"),
          "../../../docs/INSTALL.md#updating": ("repo", "docs/INSTALL.md"), "docs/INSTALL.md": ("repo", "docs/INSTALL.md"),
          "https://example.org": ("web", "https://example.org")}
    for href, (kind, target) in ok.items():
        assert (by[href].kind, by[href].target, by[href].ok) == (kind, target, True), href
    assert by["../../../docs/INSTALL.md#updating"].url == ug.REPO_URL + "docs/INSTALL.md#updating"
    assert by["#a-section"].url == ""
    bad = ["20-second.md#nope", "30-gone.md", "methods:no-such-entry", "docs/NOPE.md", "docs/INSTALL.md#no-such-section",
           "img/none.png", "ftp://example.org/x"]
    assert all(not by[h].ok and by[h].problem for h in bad)

    problems = "\n".join(ug.problems(tmp_path))
    for text in ("25-bad.md: no header", "40-noorder.md: order 'x' is not a whole number",
                 "45-nokeys.md: the header has no keywords", "30-wrong.md: its number 30 is not its order 31",
                 "Upper.md: name it NN-slug.md", "20-second.md, Upper.md: the same title 'Second'",
                 "no section #nope in 20-second.md", "no chapter 30-gone.md", "no Methods guide entry 'no-such-entry'",
                 "no docs/NOPE.md in the repository", "no section #no-such-section in docs/INSTALL.md",
                 "no picture img/none.png", "unknown kind of link ftp:", "a link split over two lines"):
        assert text in problems, text
    for href in ok:
        assert f"link {href!r}" not in problems


def test_get_finds_chapters_by_number_slug_key_and_title(tmp_path):
    _write(tmp_path, "10-first-steps.md", HEADER.format(title="First steps", order=10, kw="a"))
    _write(tmp_path, "20-files.md", HEADER.format(title="Files and formats", order=20, kw="b"))
    for name in ("10", "first-steps", "10-first-steps", "10-first-steps.md", "First Steps", "first", "Files and"):
        assert ug.get(name, tmp_path) is not None, name
    assert ug.get("10", tmp_path).key == "10-first-steps" and ug.get("files", tmp_path).key == "20-files"
    for name in ("", "30", "nothing", "f"):          # "f": both start with it
        assert ug.get(name, tmp_path) is None, name


def test_search_ranks_titles_keywords_headings_then_text(tmp_path):
    _write(tmp_path, "10-alpha.md", HEADER.format(title="Update QuantaBench", order=10, kw="pull, upgrade")
           + "Opening words.\n\n## Restart\n\nAfter an update, restart the worker.\n")
    _write(tmp_path, "20-beta.md", HEADER.format(title="Workers", order=20, kw="update, machines")
           + "## Update a worker\n\nIt keeps the old code.\n\n## Other\n\nNothing here.\n")
    _write(tmp_path, "30-gamma.md", HEADER.format(title="Files", order=30, kw="folders")
           + "## One\n\nAn UPDATE here.\n\n## Two\n\nand restart there.\n")
    hits = ug.search("update", tmp_path)
    assert [(h.chapter.key, h.anchor, h.where) for h in hits] == [
        ("10-alpha", "", "title"), ("20-beta", "", "keywords"), ("20-beta", "update-a-worker", "heading"),
        ("10-alpha", "restart", "text"), ("30-gamma", "one", "text")]
    assert hits[3].title == "Update QuantaBench > Restart" and "update, restart the worker" in hits[3].snippet
    # every word must be found; words spread over a chapter's sections make a hit for the chapter
    hits = ug.search("Update restart", tmp_path)
    assert [(h.chapter.key, h.anchor, h.where) for h in hits] == [("10-alpha", "restart", "text"),
                                                                    ("30-gamma", "", "text")]
    assert ug.search("no such words", tmp_path) == []
    assert [h.chapter.key for h in ug.search("", tmp_path)] == ["10-alpha", "20-beta", "30-gamma"]


def test_search_of_the_guide_finds_the_sections():
    hits = ug.search("check for updates")
    assert ("10-getting-started", "updating") in {(h.chapter.key, h.anchor) for h in hits}
    assert ug.search("launcher")[0].chapter.key == "10-getting-started"
    for h in ug.search("rocm"):
        assert not h.anchor or h.anchor in h.chapter.anchors


def test_a_chapter_with_its_own_title_heading(tmp_path):
    _write(tmp_path, "10-own.md", HEADER.format(title="Own title", order=10, kw="a")
           + "# Own title\n\nWords.\n\n## Part\n\nMore.\n")
    c = ug.get("10", tmp_path)
    assert c.document == c.body and [h.anchor for h in c.headings] == ["own-title", "part"]
    out = ug.text(c)
    assert out.startswith("Own title\n=========\n") and out.count("Own title") == 1


def test_text_for_the_terminal(tmp_path):
    _write(tmp_path, "10-a.md", HEADER.format(title="A chapter", order=10, kw="a") + (
        "Read [the next one](20-b.md), [its part](20-b.md#its-part), [below](#here), [ff](methods:mmff94s),\n"
        "[INSTALL](../../../docs/INSTALL.md#updating), [docs/ENGINES.md](../../../docs/ENGINES.md),\n"
        "[a page](https://example.org) and **bold** `code`.\n\n## Here\n\n![a picture](img/x.png)\n\n"
        "```\nquantabench-cli guide\n```\n"))
    _write(tmp_path, "20-b.md", HEADER.format(title="B chapter", order=20, kw="b") + "## Its part\n")
    out = ug.text(ug.get("10", tmp_path))
    assert out.startswith("A chapter\n=========\n\n")
    for piece in ('the next one (chapter "B chapter")', 'its part (chapter "B chapter")', 'below (section "Here")',
                  "ff (quantabench-cli methods mmff94s)", "INSTALL (docs/INSTALL.md#updating)",
                  "docs/ENGINES.md,", "a page <https://example.org>", "and bold code.", "Here\n----\n",
                  "[picture: a picture]", "    quantabench-cli guide"):
        assert piece in out, piece
    assert "](" not in out and "```" not in out


# ============================================================================================ the CLI
def test_cli_lists_prints_and_searches_the_chapters(capsys):
    from quantabench.cli import main

    assert main(["guide"]) == 0
    out = capsys.readouterr().out
    assert "About this guide" in out and "Getting started" in out
    assert main(["guide", "10"]) == 0
    out = capsys.readouterr().out
    assert out.startswith("Getting started\n===============\n")
    assert "(quantabench-cli methods mmff94s)" in out and "(docs/INSTALL.md#quick-install)" in out
    assert "](" not in out
    assert main(["guide", "getting-started"]) == 0 and capsys.readouterr().out == out
    assert main(["guide", "--search", "check for updates"]) == 0
    assert "10#updating" in capsys.readouterr().out
    assert main(["guide", "no-such-chapter"]) == 1
    assert "No chapter 'no-such-chapter'" in capsys.readouterr().err
    assert main(["guide", "--search", "zzqqxx"]) == 1


# ============================================================================================ the window
def _app():
    from PySide6.QtWidgets import QApplication

    return QApplication.instance() or QApplication([])


def _widest_picture(w) -> float:
    widest, b = 0.0, w.browser.document().begin()
    while b.isValid():
        it = b.begin()
        while not it.atEnd():
            f = it.fragment().charFormat()
            if f.isImageFormat():
                widest = max(widest, f.toImageFormat().width())
            it += 1
        b = b.next()
    return widest


@gui
def test_window_navigates_searches_follows_links_and_finds():
    pytest.importorskip("PySide6")
    from PySide6.QtCore import QUrl

    from quantabench.gui.user_guide_window import UserGuideWindow

    _app()
    w = UserGuideWindow()
    try:
        keys = [c.key for c in ug.list_chapters()]
        assert w.visible_keys() == keys and w.current_key == keys[0]
        assert w.count_label.text() == f"{len(keys)} chapters"
        assert "About this guide" in w.browser.toPlainText()
        assert w.tree.topLevelItemCount() == len(keys)
        # chapters and sections
        assert w.show_chapter("getting-started", "updating")
        assert (w.current_key, w.current_anchor) == ("10-getting-started", "updating")
        assert w.browser.textCursor().block().text() == "Updating"
        assert w.tree.currentItem() is w.items[("10-getting-started", "updating")]
        assert not w.show_chapter("no such chapter") and w.current_key == "10-getting-started"
        assert not w.show_chapter("10", "no-such-section") and w.current_anchor == ""
        for c in ug.list_chapters():                 # every heading is found on its page
            w.show_chapter(c.key)
            assert set(w._positions) == {h.anchor for h in c.headings}, c.key
        # the table of contents
        w.tree.setCurrentItem(w.items[("10-getting-started", "where-files-live")])
        assert (w.current_key, w.current_anchor) == ("10-getting-started", "where-files-live")
        # search
        w.search.setText("check for updates")
        assert w.results_shown and "Matching" in w.browser.toPlainText()
        assert "updating" in w.visible_sections("10-getting-started")
        assert w.count_label.text().endswith(f"of {len(keys)} chapters")
        w.search.returnPressed.emit()                # Enter: the first match
        assert not w.results_shown and w.current_key == w.hits[0].chapter.key
        w.search.setText("zzqqxx nothing")
        assert w.visible_keys() == [] and "Nothing in the User guide matches" in w.browser.toPlainText()
        w.search.clear()
        assert w.visible_keys() == keys and not w.results_shown
        w.search.setText("rocm")                     # a chapter the filter hides: opening it clears the filter
        assert "00-about" not in w.visible_keys()
        assert w.show_chapter("00-about") and w.search.text() == "" and "00-about" in w.visible_keys()
        # pictures shrink to the page and grow back to their own size, never beyond it
        from PySide6.QtCore import Qt

        w.setAttribute(Qt.WidgetAttribute.WA_DontShowOnScreen)       # a hidden window is not laid out
        w.show()
        w.show_chapter("20-workspaces")
        n = len([ln for ln in ug.links(ug.get("20-workspaces")) if ln.kind == "picture" or ln.target.endswith(".png")])
        assert w.fit_pictures() == n >= 2
        w.resize(700, 600)
        _app().processEvents()
        assert w.fit_pictures() == n and _widest_picture(w) <= w.browser.viewport().width()
        w.resize(2400, 900)
        _app().processEvents()
        w.fit_pictures()
        from PySide6.QtGui import QImage

        own = max(QImage(str(ug.FOLDER / ln.target)).width() for ln in ug.links(ug.get("20-workspaces"))
                  if ln.target.endswith(".png"))
        assert own > 1000 and abs(_widest_picture(w) - own) <= 1
        w.hide()
        w.resize(1040, 740)
        # links
        opened = []
        w.open_external = opened.append
        w.browser.anchorClicked.emit(QUrl("10-getting-started.md#where-files-live"))
        assert (w.current_key, w.current_anchor) == ("10-getting-started", "where-files-live")
        w.browser.anchorClicked.emit(QUrl("#updating"))
        assert w.current_anchor == "updating"
        w.browser.anchorClicked.emit(QUrl("../../../docs/INSTALL.md#updating"))
        assert opened[-1].toString() == ug.REPO_URL + "docs/INSTALL.md#updating"
        w.browser.anchorClicked.emit(QUrl("https://example.org/x"))
        assert opened[-1].toString() == "https://example.org/x"
        w.browser.anchorClicked.emit(QUrl("methods:mmff94s"))
        assert w.methods_guide.isVisible() and w.methods_guide.current_key == "mmff94s"
        w.methods_guide.close()
        # find in page
        w.show_chapter("10")
        w.find_edit.setText("launcher")
        assert w.match_count >= 3 and w.find_label.text() == f"{w.match_count} matches"
        assert len(w.browser.extraSelections()) == w.match_count
        first = w.browser.textCursor().selectionStart()
        assert w.browser.textCursor().selectedText().lower() == "launcher"
        assert w.find() and w.browser.textCursor().selectionStart() > first
        assert w.find(backward=True) and w.browser.textCursor().selectionStart() == first
        w.find_edit.setText("zzqqxx")
        assert w.match_count == 0 and w.find_label.text() == "No match"
        w.find_edit.clear()
        assert w.browser.extraSelections() == [] and w.find_label.text() == ""
        assert w.a_find.objectName() == "help.guide_find" and w.a_find.shortcuts()
    finally:
        w.close()
        w.deleteLater()


@gui
def test_help_menu_opens_the_user_guide(tmp_path):
    pytest.importorskip("PySide6")
    import time

    from quantabench import settings as sm
    from quantabench.gui import keymap as km
    from quantabench.gui.main_window import MainWindow

    app = _app()
    w = MainWindow(sm.Settings(output_dir=str(tmp_path)))
    try:
        help_menu = next(a.menu() for a in w.menuBar().actions() if a.text().replace("&", "") == "Help")
        texts = [a.text() for a in help_menu.actions() if not a.isSeparator()]
        assert texts.index("User guide...") + 1 == texts.index("Methods guide...") and texts[-1] == "About QuantaBench"
        assert km.BY_NAME["help.user_guide"].default == () and "help.user_guide" in w.keymap.names()
        assert w.a_user_guide.objectName() == "help.user_guide"
        w.a_user_guide.trigger()
        g = w.user_guide
        assert g.isVisible() and g.current_key == ug.list_chapters()[0].key
        assert w.show_user_guide("10", "updating") is g and g.current_anchor == "updating"
        w.show_methods_guide("mmff94s")            # both guide windows share the Find action without a conflict
        assert w.keymap.conflicts() == {}
        g.close()
        w.methods_guide.close()
    finally:
        w.close()
        t = time.time()
        while not w.closed and time.time() - t < 30:
            app.processEvents()
            time.sleep(0.02)
        assert w.closed
