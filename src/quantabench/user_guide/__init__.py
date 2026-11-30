"""The User guide (USER-GUIDE-1): how to do things in QuantaBench, one Markdown file per chapter in this folder.

The Methods guide (``chem.method_guide``, Help > Methods guide...) is the science reference: what each method, basis
set and solvent model is and when to trust it. This guide is about using the app: installing and starting it, the
workspaces, running jobs, the computers that run them, the settings, troubleshooting and the files QuantaBench
writes. Help > User guide... shows it (``gui.user_guide_window``); ``quantabench-cli guide [CHAPTER]`` prints a
chapter (``cli_guide``).

Chapters
--------
One file per chapter, ``NN-slug.md``: ``NN`` (two digits) is its place in the table of contents and equals its
``order``; the file name without ``.md`` is the chapter's key (``10-getting-started``). Each file starts with a
header block::

    ---
    title: Getting started
    order: 10
    keywords: install, launcher, update, first molecule
    ---

``title``, ``order`` (an integer) and ``keywords`` (comma-separated) are required; other ``name: value`` lines are
kept in ``Chapter.meta``. The body follows, in GitHub-flavoured Markdown as Qt's ``QTextBrowser.setMarkdown``
renders it: headings, lists, tables, code, links and pictures. The window and the CLI show the title above the body,
so the body can start with text or a ``##`` section; a body that starts with a ``#`` heading of its own (the title
again) is shown as it is.

Links in the body::

    [text](40-your-computers.md)                 another chapter, by its file name
    [text](40-your-computers.md#some-section)    a section of it: the heading's anchor as GitHub makes it (lower
                                                 case, punctuation dropped, spaces as hyphens)
    [text](#updating)                            a section of this chapter
    [text](methods:conformer-ranking)            a Methods guide entry: its key, alias or anchor
                                                 (``quantabench-cli methods`` lists them)
    [text](../../../docs/INSTALL.md#updating)    a file of the repository, relative to this folder so the link also
                                                 works on GitHub (``docs/INSTALL.md`` works too); the window opens it
                                                 on GitHub
    [text](https://...)                          a web page
    ![text](img/name.png)                        a picture, kept in ``img/`` here

Keep each link on one line (the checks and the CLI read the text line by line; a split link is reported).
``tests/test_user_guide.py`` checks every chapter's header and that every link and picture resolves (``problems``).

API (the window, the CLI and Help search, UI-10, use these)::

    list_chapters() -> list[Chapter]     every chapter, by order
    get(name) -> Chapter | None          by key, slug, number or title ("10", "getting-started", "Getting started")
    search(text) -> list[Hit]            the chapters and sections whose text has every word of ``text``, best first
    resolve(chapter, href) -> Link       what a link of a chapter points at
    links(chapter) -> list[Link]         every link and picture of a chapter
    problems() -> list[str]              what is wrong with the chapters' headers and links ([] when nothing is)
    text(chapter) -> str                 a chapter as plain text (the CLI)

No Qt here.
"""

from __future__ import annotations

import functools
import posixpath
import re
import unicodedata
from dataclasses import dataclass, field
from pathlib import Path

#: the folder of the chapters (package data: the wheel ships every file under src/quantabench)
FOLDER = Path(__file__).resolve().parent
IMAGES = "img"
REQUIRED = ("title", "order", "keywords")
FILE_RE = re.compile(r"^(\d{2})-([a-z0-9]+(?:-[a-z0-9]+)*)\.md$")
#: this folder's place in the repository: links to the repository's files are written relative to it
REPO_PATH = "src/quantabench/user_guide"
REPO_URL = "https://github.com/brandonbtm29/QuantaBench/blob/main/"
#: link schemes that open the Methods guide ("guide:" is the Methods guide's own, ``chem.method_guide``)
METHODS_SCHEMES = ("methods", "guide")
WHERE_SCORE = {"title": 4, "keywords": 3, "heading": 2, "text": 1}

_HEADING = re.compile(r"^ {0,3}(#{1,6})[ \t]+(.*?)(?:[ \t]+#+)?[ \t]*$")
_FENCE = re.compile(r"^ {0,3}(```|~~~)")
_LINK = re.compile(r"(!?)\[((?:[^\[\]]|\[[^\]]*\])*)\]\(\s*(<[^>]*>|[^)\s]+)(?:\s+(?:\"[^\"]*\"|'[^']*'))?\s*\)")
_CODE_SPAN = re.compile(r"(`+)(.+?)\1")
_HTML_ANCHOR = re.compile(r"<a\s[^>]*(?:id|name)=[\"']([^\"']+)[\"']", re.IGNORECASE)
_SCHEME = re.compile(r"^([a-zA-Z][a-zA-Z0-9+.\-]+):")


class GuideError(ValueError):
    """A chapter file that cannot be read: no header, a required field missing, an order that is not a number."""


# =========================================================================================== text helpers
def norm(text: str) -> str:
    """Text for matching: NFKC, case-folded, whitespace collapsed."""
    return " ".join(unicodedata.normalize("NFKC", str(text or "")).casefold().split())


def plain_inline(text: str) -> str:
    """One line of Markdown as the reader sees it: link and picture text without their targets, no emphasis
    markers, no backticks, no HTML tags, escapes resolved."""
    text = _LINK.sub(lambda m: m.group(2), str(text or ""))
    text = re.sub(r"<[^>]+>", "", text)
    text = text.replace("**", "").replace("__", "").replace("`", "")
    text = re.sub(r"(?<![\w*])\*(\S(?:.*?\S)?)\*(?![\w*])", r"\1", text)
    text = re.sub(r"(?<!\w)_(\S(?:.*?\S)?)_(?!\w)", r"\1", text)
    return re.sub(r"\\([\\`*_{}\[\]()#+\-.!|<>])", r"\1", text)


def anchor_of(title: str) -> str:
    """The anchor GitHub gives a heading: lower case, punctuation dropped (letters, digits, ``-`` and ``_`` stay),
    spaces as hyphens. A repeated heading gets ``-1``, ``-2``, ... (``headings_of``)."""
    s = plain_inline(title).strip().lower()
    s = re.sub(r"[^\w\- ]", "", s)
    return s.replace(" ", "-")


def _outside_code(body: str):
    """(line number, line) of every line that is not in a fenced code block or a fence itself."""
    fence = ""
    for i, line in enumerate(body.split("\n")):
        m = _FENCE.match(line)
        if m:
            if not fence:
                fence = m.group(1)
                continue
            if m.group(1) == fence:
                fence = ""
                continue
        if not fence:
            yield i, line


@dataclass(frozen=True)
class Heading:
    level: int           # 2 for "##", ...
    title: str           # as the reader sees it
    anchor: str          # GitHub's anchor
    line: int            # line of the body (0-based)


def headings_of(body: str) -> tuple[Heading, ...]:
    """The headings of a Markdown text, with GitHub's anchors (repeats numbered)."""
    out, seen = [], {}
    for i, line in _outside_code(body):
        m = _HEADING.match(line)
        if not m:
            continue
        base = anchor_of(m.group(2))
        n = seen.get(base, 0)
        seen[base] = n + 1
        out.append(Heading(len(m.group(1)), plain_inline(m.group(2)).strip(), base if n == 0 else f"{base}-{n}", i))
    return tuple(out)


def markdown_anchors(text: str) -> set[str]:
    """Every anchor a Markdown file has on GitHub: its headings' and explicit ``<a id="...">`` ones."""
    return {h.anchor for h in headings_of(text)} | set(_HTML_ANCHOR.findall(text))


def plain_text(markdown: str) -> str:
    """A Markdown text as plain words (for search and snippets)."""
    lines = []
    for _i, line in _outside_code(markdown):
        m = _HEADING.match(line)
        if m:
            line = m.group(2)
        elif line.lstrip().startswith("|"):          # a table row: its cells; the |---| row goes
            if re.fullmatch(r"\s*\|?[\s:|\-]*", line):
                continue
            line = "  ".join(cell.strip() for cell in line.strip().strip("|").split("|"))
        lines.append(plain_inline(line))
    return "\n".join(lines)


# ============================================================================================== chapters
@dataclass(frozen=True)
class Section:
    anchor: str          # "" for the text before the first heading
    title: str           # "" for that text
    level: int           # 0 for that text
    markdown: str        # the section's Markdown, without its heading line


@dataclass(frozen=True)
class Chapter:
    key: str                         # the file name without .md: "10-getting-started"
    title: str
    order: int
    keywords: tuple[str, ...]
    path: Path
    body: str                        # the Markdown after the header
    meta: dict = field(default_factory=dict, compare=False, hash=False)   # other header lines

    @property
    def slug(self) -> str:
        """"getting-started" for 10-getting-started.md."""
        m = FILE_RE.match(self.path.name)
        return m.group(2) if m else self.key

    @property
    def number(self) -> str:
        """"10" for 10-getting-started.md ("" for a file not named NN-slug.md)."""
        m = FILE_RE.match(self.path.name)
        return m.group(1) if m else ""

    @functools.cached_property
    def headings(self) -> tuple[Heading, ...]:
        return headings_of(self.body)

    @functools.cached_property
    def anchors(self) -> frozenset[str]:
        return frozenset(markdown_anchors(self.body))

    @functools.cached_property
    def sections(self) -> tuple[Section, ...]:
        """The text before the first heading, then one section per heading (any level)."""
        lines = self.body.split("\n")
        out, start, cur = [], 0, None
        for h in self.headings:
            out.append(Section(cur.anchor if cur else "", cur.title if cur else "", cur.level if cur else 0,
                               "\n".join(lines[start:h.line])))
            cur, start = h, h.line + 1
        out.append(Section(cur.anchor if cur else "", cur.title if cur else "", cur.level if cur else 0,
                           "\n".join(lines[start:])))
        return tuple(out)

    @property
    def document(self) -> str:
        """The Markdown the window shows: the title as a ``#`` heading, then the body (unless it has its own)."""
        if self.body.lstrip().startswith("# "):
            return self.body
        return f"# {self.title}\n\n{self.body}"

    def section(self, anchor: str) -> Section | None:
        return next((s for s in self.sections if s.anchor == anchor), None)


def parse(text: str, path: Path) -> Chapter:
    """A chapter from its file's text (``path`` names it). Raises GuideError when the header is wrong."""
    path = Path(path)
    lines = str(text).lstrip("﻿").replace("\r\n", "\n").split("\n")
    if not lines or lines[0].strip() != "---":
        raise GuideError(f"{path.name}: no header (the file must start with a '---' line, then title:, order: and "
                         "keywords:, then '---')")
    end = next((i for i in range(1, len(lines)) if lines[i].strip() == "---"), None)
    if end is None:
        raise GuideError(f"{path.name}: the header has no closing '---' line")
    meta: dict[str, str] = {}
    for line in lines[1:end]:
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        name, sep, value = line.partition(":")
        if not sep or not name.strip():
            raise GuideError(f"{path.name}: header line {line.strip()!r} is not 'name: value'")
        meta[name.strip().lower()] = value.strip()
    missing = [f for f in REQUIRED if not meta.get(f)]
    if missing:
        raise GuideError(f"{path.name}: the header has no {', '.join(missing)}")
    try:
        order = int(meta["order"])
    except ValueError:
        raise GuideError(f"{path.name}: order {meta['order']!r} is not a whole number") from None
    keywords = tuple(k.strip() for k in meta["keywords"].split(",") if k.strip())
    if not keywords:
        raise GuideError(f"{path.name}: the header has no keywords")
    title = meta["title"].strip()
    if len(title) >= 2 and title[0] == title[-1] and title[0] in "\"'":
        title = title[1:-1].strip()
    body = "\n".join(lines[end + 1:]).strip("\n") + "\n"
    extra = {k: v for k, v in meta.items() if k not in REQUIRED}
    return Chapter(path.stem, title, order, keywords, path, body, extra)


@functools.lru_cache(maxsize=16)
def _load(folder: str) -> tuple[tuple[Chapter, ...], tuple[str, ...]]:
    chapters, errors = [], []
    for p in sorted(Path(folder).glob("*.md")):
        try:
            chapters.append(parse(p.read_text(encoding="utf-8"), p))
        except (OSError, UnicodeDecodeError, GuideError) as exc:
            errors.append(str(exc))
    chapters.sort(key=lambda c: (c.order, c.key))
    return tuple(chapters), tuple(errors)


def _folder(folder: str | Path | None) -> str:
    return str(Path(folder).resolve() if folder is not None else FOLDER)


def reload() -> None:
    """Read the chapter files again at the next call (they are read once per process)."""
    _load.cache_clear()


def list_chapters(folder: str | Path | None = None) -> list[Chapter]:
    """Every chapter of ``folder`` (default: this package's), by order. A file that cannot be read is left out
    (``problems`` names it)."""
    return list(_load(_folder(folder))[0])


def get(name: str, folder: str | Path | None = None) -> Chapter | None:
    """The chapter called ``name``: its key ("10-getting-started"), file name, slug ("getting-started"), number
    ("10") or title (case does not matter); else the only chapter whose title or slug starts with it."""
    name = str(name or "").strip()
    if not name:
        return None
    chapters = list_chapters(folder)
    low = name.lower().removesuffix(".md")
    for c in chapters:
        if low in (c.key.lower(), c.slug, c.title.lower()):
            return c
    if low.isdigit():
        return next((c for c in chapters if c.order == int(low) or c.number == low), None)
    n = norm(name)
    starts = [c for c in chapters if norm(c.title).startswith(n) or c.slug.startswith(low)]
    return starts[0] if len(starts) == 1 else None


# ================================================================================================ search
@dataclass(frozen=True)
class Hit:
    chapter: Chapter
    anchor: str          # "" = the chapter as a whole (its title, keywords or opening text)
    title: str           # "Getting started" or "Getting started > Updating"
    where: str           # "title" | "keywords" | "heading" | "text": where the words were found
    snippet: str         # a line of the text around the first match ("" for title and keyword hits)
    score: int           # WHERE_SCORE[where]


def _snippet(markdown: str, words: list[str], width: int = 160) -> str:
    flat = " ".join(plain_text(markdown).split())
    low = flat.casefold()
    found = [p for p in (low.find(w) for w in words) if p >= 0]
    pos = min(found) if found else 0
    start = max(0, pos - 50)
    if start:
        space = flat.find(" ", start)
        start = space + 1 if 0 <= space < pos else start
    out = flat[start:start + width].strip()
    return ("…" if start else "") + out + ("…" if start + width < len(flat) else "")


def search(text: str, folder: str | Path | None = None) -> list[Hit]:
    """The chapters and sections that have every word of ``text`` (case does not matter, and a word may be part of a
    longer one), best first: a chapter whose title has them all, one whose title and keywords do, a section whose
    heading does, then a section whose heading and text do; a chapter whose words are spread over several sections is
    a "text" hit of its own. Within a score, the guide's order. Empty text: every chapter."""
    words = norm(text).split()
    chapters = list_chapters(folder)
    if not words:
        return [Hit(c, "", c.title, "title", "", 0) for c in chapters]
    found: list[tuple[tuple, Hit]] = []
    for ci, c in enumerate(chapters):
        title, kw = norm(c.title), norm(" ".join(c.keywords))
        whole = None
        if all(w in title for w in words):
            whole = "title"
        elif all(w in title or w in kw for w in words):
            whole = "keywords"
        if whole:
            found.append(((-WHERE_SCORE[whole], ci, -1), Hit(c, "", c.title, whole, "", WHERE_SCORE[whole])))
        any_section = False
        for si, s in enumerate(c.sections):
            head, body = norm(s.title), norm(plain_text(s.markdown))
            if s.anchor and all(w in head for w in words):
                where = "heading"
            elif all(w in head or w in body for w in words):
                where = "text"
            else:
                continue
            if not s.anchor and whole:
                continue                   # the opening text of a chapter already found as a whole
            any_section = True
            label = f"{c.title} > {s.title}" if s.anchor else c.title
            found.append(((-WHERE_SCORE[where], ci, si), Hit(c, s.anchor, label, where, _snippet(s.markdown, words),
                                                             WHERE_SCORE[where])))
        if not whole and not any_section:
            everything = " ".join((title, kw, norm(plain_text(c.body))))
            if all(w in everything for w in words):
                found.append(((-WHERE_SCORE["text"], ci, -1), Hit(c, "", c.title, "text", _snippet(c.body, words),
                                                                  WHERE_SCORE["text"])))
    found.sort(key=lambda t: t[0])
    return [h for _k, h in found]


# ================================================================================================= links
@dataclass(frozen=True)
class Link:
    href: str
    text: str
    kind: str            # "chapter" | "methods" | "repo" | "web" | "mail" | "image" | "unknown"
    target: str          # a chapter key, a Methods guide key, a path in the repository, a URL or a picture's path
    anchor: str = ""
    ok: bool = True
    problem: str = ""

    @property
    def url(self) -> str:
        """Where a web browser opens it: the page, or the repository file on GitHub ("" for chapters, the Methods
        guide and pictures)."""
        if self.kind in ("web", "mail"):
            return self.href
        if self.kind == "repo":
            return REPO_URL + self.target + (f"#{self.anchor}" if self.anchor else "")
        return ""


def _repo_root() -> Path | None:
    from ..settings import repo_root

    return repo_root()


def _methods_entry(name: str):
    from ..chem import method_guide

    name = name.strip()
    if not name:
        return None
    return method_guide.lookup(name) or method_guide.by_anchor(name)


def resolve(chapter: Chapter, href: str, text: str = "", image: bool = False) -> Link:
    """What ``href`` in ``chapter`` points at, and whether it exists (``ok``, else ``problem``)."""
    href = str(href or "").strip()
    if href.startswith("<") and href.endswith(">"):
        href = href[1:-1].strip()
    m = _SCHEME.match(href)
    if m:
        scheme = m.group(1).lower()
        rest = href[m.end():]
        if scheme in ("http", "https"):
            return Link(href, text, "web", href)
        if scheme == "mailto":
            return Link(href, text, "mail", href)
        if scheme in METHODS_SCHEMES:
            e = _methods_entry(rest)
            if e is None:
                return Link(href, text, "methods", rest, ok=False,
                            problem=f"no Methods guide entry {rest!r} (quantabench-cli methods lists them)")
            return Link(href, text, "methods", e.key)
        return Link(href, text, "unknown", href, ok=False, problem=f"unknown kind of link {scheme}:")
    path, _, anchor = href.partition("#")
    folder = chapter.path.parent
    if image:
        rel = posixpath.normpath(path) if path else ""
        if not path or not (folder / path).is_file():
            return Link(href, text, "image", rel, ok=False,
                        problem=f"no picture {rel or repr(href)} next to the chapter")
        return Link(href, text, "image", rel)
    if not path:
        return _chapter_link(href, text, chapter, anchor)
    name = posixpath.normpath(path)
    if "/" not in name and name.endswith(".md"):
        other = next((c for c in list_chapters(folder) if c.path.name == name), None)
        if other is not None:
            return _chapter_link(href, text, other, anchor)
        if FILE_RE.match(name):
            return Link(href, text, "chapter", name[:-3], anchor, ok=False, problem=f"no chapter {name}")
    rel = posixpath.normpath(posixpath.join(REPO_PATH, path))
    if rel.startswith(REPO_PATH + "/") and not (folder / path).exists():
        rel = name                                       # docs/INSTALL.md: from the repository's root
    if rel == ".." or rel.startswith("../") or posixpath.isabs(rel):
        return Link(href, text, "repo", rel, anchor, ok=False, problem=f"{path} is outside the repository")
    root = _repo_root()
    if root is not None:
        f = root / rel
        if not f.exists():
            return Link(href, text, "repo", rel, anchor, ok=False, problem=f"no {rel} in the repository")
        if anchor and f.suffix.lower() == ".md":
            try:
                have = markdown_anchors(f.read_text(encoding="utf-8"))
            except (OSError, UnicodeDecodeError):
                have = set()
            if anchor not in have:
                return Link(href, text, "repo", rel, anchor, ok=False, problem=f"no section #{anchor} in {rel}")
    return Link(href, text, "repo", rel, anchor)


def _chapter_link(href: str, text: str, chapter: Chapter, anchor: str) -> Link:
    if anchor and anchor not in chapter.anchors:
        return Link(href, text, "chapter", chapter.key, anchor, ok=False,
                    problem=f"no section #{anchor} in {chapter.path.name}")
    return Link(href, text, "chapter", chapter.key, anchor)


def _blank_code(line: str) -> str:
    """``line`` with its code spans blanked (same length), so a link written inside code is not taken for one."""
    return _CODE_SPAN.sub(lambda m: " " * len(m.group(0)), line)


def _links_in(line: str):
    """The link matches of ``line`` outside its code spans, matched on the original text."""
    for m in _LINK.finditer(_blank_code(line)):
        yield m.start(), m.end(), _LINK.match(line[m.start():m.end()])


def links(chapter: Chapter) -> list[Link]:
    """Every link and picture of the chapter's body (not those in code)."""
    out = []
    for _i, line in _outside_code(chapter.body):
        for _s, _e, m in _links_in(line):
            out.append(resolve(chapter, m.group(3), plain_inline(m.group(2)), image=bool(m.group(1))))
    return out


def problems(folder: str | Path | None = None) -> list[str]:
    """What is wrong with the chapters of ``folder``: files that cannot be read, names that are not ``NN-slug.md``
    with NN = order, repeated orders or titles, links and pictures that do not resolve."""
    chapters, errors = _load(_folder(folder))
    out = list(errors)
    for c in chapters:
        m = FILE_RE.match(c.path.name)
        if not m:
            out.append(f"{c.path.name}: name it NN-slug.md (two digits, then lower-case words joined by hyphens)")
        elif int(m.group(1)) != c.order:
            out.append(f"{c.path.name}: its number {m.group(1)} is not its order {c.order}")
    for attr in ("order", "title"):
        seen: dict = {}
        for c in chapters:
            seen.setdefault(getattr(c, attr), []).append(c.path.name)
        out += [f"{', '.join(names)}: the same {attr} {value!r}" for value, names in seen.items() if len(names) > 1]
    for c in chapters:
        out += [f"{c.path.name}: link {ln.href!r}: {ln.problem}" for ln in links(c) if not ln.ok]
        for _i, line in _outside_code(c.body):
            if "](" in _LINK.sub("", _blank_code(line)):     # the end of a link whose text began on the line above
                out.append(f"{c.path.name}: a link split over two lines at {line.strip()[:60]!r} (keep each link on "
                           "one line: the checks and the command line read the text line by line)")
    return out


# ================================================================================================== text
def text(chapter: Chapter) -> str:
    """The chapter as plain text for a terminal: the title and sections underlined, links as their text with
    where they go in brackets (a chapter's title, ``quantabench-cli methods KEY``, the repository file, the URL),
    code blocks indented."""
    titles = {c.key: c.title for c in list_chapters(chapter.path.parent)}
    own_title = chapter.body.lstrip().startswith("# ")
    out = [] if own_title else [chapter.title, "=" * len(chapter.title), ""]
    fence = ""
    for line in chapter.body.rstrip("\n").split("\n"):
        f = _FENCE.match(line)
        if f and (not fence or f.group(1) == fence):
            fence = "" if fence else f.group(1)
            continue
        if fence:
            out.append("    " + line)
            continue
        h = _HEADING.match(line)
        if h:
            title = _text_line(chapter, h.group(2), titles).strip()
            out.append(title)
            if len(h.group(1)) <= 2:
                out.append(("=" if len(h.group(1)) == 1 else "-") * len(title))
            continue
        out.append(_text_line(chapter, line, titles))
    return "\n".join(out).rstrip() + "\n"


def _text_line(chapter: Chapter, line: str, titles: dict[str, str]) -> str:
    def link(m) -> str:
        label = plain_inline(m.group(2))
        if m.group(1):
            return f"[picture: {label}]"
        ln = resolve(chapter, m.group(3), label)
        if ln.kind == "chapter":
            if ln.target == chapter.key:
                sec = chapter.section(ln.anchor)
                return f'{label} (section "{sec.title}")' if sec is not None and sec.title else label
            return f'{label} (chapter "{titles.get(ln.target, ln.target)}")'
        if ln.kind == "methods":
            return f"{label} (quantabench-cli methods {ln.target})"
        if ln.kind == "repo":
            where = ln.target + (f"#{ln.anchor}" if ln.anchor else "")
            return label if label in (ln.target, where) else f"{label} ({where})"
        return label if label == ln.href else f"{label} <{ln.href}>"

    pieces, pos = [], 0
    for start, end, m in _links_in(line):
        pieces.append(_plain_marks(line[pos:start]))
        pieces.append(link(m))
        pos = end
    pieces.append(_plain_marks(line[pos:]))
    return "".join(pieces)


def _plain_marks(text: str) -> str:
    return text.replace("**", "").replace("`", "")
