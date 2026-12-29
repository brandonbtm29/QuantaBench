"""Henry's law constants from Rolf Sander's compilation (HENRY-1): 46,434 values for 10,173 species in water from 995 references,
Atmos. Chem. Phys. 2023, 23, 10901-12440, https://www.henrys-law.org.

    species = HenryClient().species(inchikey)          # Species or None: one page of the site, cached on this computer
    estimate(species, temperature_K)                   # log Kaw from the measured constants, a thermoml.Estimate
    species.constants                                  # every row: value, temperature dependence, reference, type, notes

The compilation lists Hˢᶜᵖ = c(water)/p at 298.15 K in mol m⁻³ Pa⁻¹ and, for some, B = d ln Hˢᶜᵖ/d(1/T). Here they become the
air/water partition coefficient Kaw = c(gas)/c(water) = 1/(Hˢᶜᵖ R T), which ``chem.partition`` computes.

**Which values count as measured.** Each row has a type. L (evaluated in a literature review) and M (measured) do; where there are none,
V (vapour pressure over solubility), then R, T and X (recalculated, from thermodynamic data, original not seen). Q and E (QSPR and
estimates: EPI Suite, SPARC, COSMOtherm) are predictions and never enter the value, whatever their number. A row whose note says at
which temperature it holds is taken there. Measured values of one PFAS can lie two powers of ten apart, so the spread is the number
to look at first.

An answer is one web page, asked for by InChIKey, at most one a second, and kept for a year. A compound without a page is an error 500
there; it is remembered for a month.
"""

from __future__ import annotations

import contextlib
import logging
import math
import re
import sqlite3
import statistics
import threading
from collections.abc import Callable, Iterable
from dataclasses import asdict, dataclass, field
from html.parser import HTMLParser
from pathlib import Path

from . import thermoml as T
from .pubchem import USER_AGENT, RateLimiter, ResponseCache, Transport, urllib_transport

_log = logging.getLogger(__name__)

SITE = "https://www.henrys-law.org"
PAGE = SITE + "/henry/inchikey/{}"
DOI = "10.5194/acp-23-10901-2023"
ATTRIBUTION = f"Sander, Compilation of Henry's law constants 5.0.0, Atmos. Chem. Phys. 2023, 23, 10901 (doi:{DOI}, CC BY 4.0)"
T0 = 298.15
R = 8.31446261815324
YEAR_S, MONTH_S = 365 * 86400.0, 30 * 86400.0
KINDS = {"L": "evaluated in a literature review", "M": "measured", "V": "vapour pressure over solubility", "R": "recalculated",
         "T": "from thermodynamic data", "X": "original paper not seen", "C": "cited from another compilation", "Q": "QSPR", "E": "estimated",
         "?": "unknown", "W": "known to be wrong"}
#: the first group with a value is the measured one
MEASURED = (("L", "M"), ("V",), ("R", "T", "X"))
PREDICTED = ("Q", "E")
NEAR_K = T.REACH_K


class HenryError(Exception):
    """The compilation cannot be reached or its page cannot be read."""


@dataclass
class Constant:
    hscp: float                              # mol m⁻³ Pa⁻¹ at ``temperature_K``
    slope_K: float | None                    # d ln Hˢᶜᵖ / d(1/T)
    reference: str                           # "Lei et al. (2004)"
    kind: str                                # a key of KINDS
    notes: list[str] = field(default_factory=list)
    doi: str = ""
    citation: str = ""
    temperature_K: float = T0

    def hscp_at(self, kelvin: float) -> float | None:
        """None far from the temperature it was measured at when nobody measured how it changes."""
        if abs(kelvin - self.temperature_K) <= 1e-6:
            return self.hscp
        if self.slope_K is None:
            return self.hscp if abs(kelvin - self.temperature_K) <= NEAR_K else None
        return self.hscp * math.exp(self.slope_K * (1.0 / kelvin - 1.0 / self.temperature_K))

    def log_kaw(self, kelvin: float = T0) -> float | None:
        h = self.hscp_at(kelvin)
        return None if h is None else -math.log10(h * R * kelvin)

    @property
    def source(self) -> str:
        """"Lei et al. 2004"."""
        return re.sub(r"\((\d{4}[a-z]?)\)$", r"\1", self.reference)


@dataclass
class Species:
    name: str
    trivial: str = ""
    cas: str = ""
    inchikey: str = ""
    constants: list[Constant] = field(default_factory=list)

    def measured(self) -> list[Constant]:
        """The constants that count as measured (module docstring)."""
        for group in MEASURED:
            if got := [c for c in self.constants if c.kind in group]:
                return got
        return []

    def predicted(self) -> list[Constant]:
        return [c for c in self.constants if c.kind in PREDICTED]

    def to_dict(self) -> dict:
        d = asdict(self)
        for c, row in zip(self.constants, d["constants"], strict=True):
            row["log_kaw"] = c.log_kaw(c.temperature_K)
        return d


# ------------------------------------------------------------------------------------------------ the page
class _Page(HTMLParser):
    """The rows of every table (cells as text; <sup> as ^), the heading after its last arrow, and the references' list items."""

    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.rows: list[list[str]] = []
        self.items: list[tuple[str, str]] = []                                # (label in the comment, text)
        self.heads: list[str] = []
        self._row: list[str] | None = None
        self._text: list[str] | None = None
        self._where = ""
        self._label = ""

    def _open(self, where: str) -> None:
        self._close()
        self._where, self._text = where, []

    def _close(self) -> None:
        if self._text is None:
            return
        text = re.sub(r"\s+", " ", "".join(self._text).replace("\xa0", " ")).strip()
        if self._where == "td" and self._row is not None:
            self._row.append(text)
        elif self._where == "li":
            self.items.append((self._label, text))
        elif self._where == "h1":
            self.heads.append(text)
        self._text, self._label = None, ""

    def handle_starttag(self, tag, attrs):
        if tag == "tr":
            self._close()
            self._row = []
            self.rows.append(self._row)
        elif tag in ("td", "li", "h1"):
            self._open(tag)
        elif tag == "sup" and self._text is not None:
            self._text.append("^")
        elif tag == "h2":
            self._close()

    def handle_endtag(self, tag):
        if tag in ("td", "h1", "ul") or tag in ("tr", "table"):
            self._close()
        if tag in ("tr", "table"):
            self._row = None

    def handle_data(self, data):
        if self._text is not None:
            self._text.append(data)

    def handle_comment(self, data):
        if self._where == "li" and self._text is not None and not data.strip().isdigit():
            self._label = self._label or re.sub(r"\s+", " ", _unescape(data)).strip()


def _unescape(text: str) -> str:
    from html import unescape

    return unescape(text).replace("\xa0", " ")


_VALUE = re.compile(r"^([<>~≈]?)\s*(\d+(?:\.\d+)?)(?:×10\^([-−+]?\d+))?$")
_AT = re.compile(r"\bvalue (?:is )?(?:given )?(?:at|for) T\s*=\s*(\d{3}(?:\.\d+)?) ?K", re.I)


def _value(text: str) -> float | None:
    m = _VALUE.match(text.replace(" ", ""))
    if not m or m.group(1):                                                   # a bound is no value
        return None
    return float(m.group(2)) * 10.0 ** int((m.group(3) or "0").replace("−", "-"))


def parse(html: str) -> Species:
    """The species' page. Raises ``HenryError`` when it does not look like one."""
    p = _Page()
    p.feed(html)
    p.close()
    fact = {}
    for r in p.rows:
        if len(r) == 2 and r[0].rstrip().endswith(":"):
            fact[r[0].rstrip(" :").upper()] = r[1]
    notes = {r[0][:-1]: r[1].replace("^⊖", "") for r in p.rows if len(r) == 2 and re.fullmatch(r"\d+\)", r[0])}
    if not fact.get("INCHIKEY") and not fact.get("CAS RN") and "FORMULA" not in fact:
        raise HenryError("the page of the compilation of Henry's law constants does not look as expected")
    cites = {label: text for label, text in p.items if label}
    out = Species((p.heads[-1].rsplit("→", 1)[-1].strip() if p.heads else ""), fact.get("TRIVIAL NAME", ""), fact.get("CAS RN", ""),
                  fact.get("INCHIKEY", ""))
    for r in p.rows:
        if len(r) != 5 or r[3] not in KINDS:
            continue
        v = _value(r[0])
        if v is None or v <= 0:
            continue
        said = [notes.get(n, f"note {n}") for n in re.findall(r"(\d+)\)", r[4])]
        slope = r[1].replace("−", "-").replace(" ", "")
        cite = cites.get(r[2], "")
        doi = re.search(r"doi:(10\.\S+?)(?=[ ,;]|$)", cite)
        at = next((float(m.group(1)) for s in said if (m := _AT.search(s))), T0)
        out.constants.append(Constant(v, float(slope) if re.fullmatch(r"-?\d+(\.\d+)?", slope) else None, r[2], r[3], said,
                                      doi.group(1).lower() if doi else "", cite, at))
    return out


# ------------------------------------------------------------------------------------------------ one value at T
def estimate(species: Species | None, temperature_K: float = T0) -> T.Estimate | None:
    """log Kaw at the temperature: the median of the measured constants, one source per constant. The spread is half their range,
    from five on half the range of their middle two thirds, so that one odd value among thirty does not set it."""
    if species is None:
        return None
    prop = T.PROPERTIES["log_kaw"]
    group = species.measured()
    got = [(c, v) for c in group if (v := c.log_kaw(temperature_K)) is not None]
    if not got:
        return None
    sources = [T.SourceValue(v, None, 1, "measured" if abs(temperature_K - c.temperature_K) <= T.SAME_K else "line" if c.slope_K else "point",
                             c.source, c.doi, "", _how(c)) for c, v in sorted(got, key=lambda x: x[1])]
    values = [s.value for s in sources]
    kinds = {c.kind for c, _v in got}
    derived = "" if kinds & {"L", "M"} else KINDS[min(kinds)]
    return T.Estimate(prop.key, prop.label, statistics.median(values), prop.unit, temperature_K,
                      half_range(values), None, sources, derived, "source")


def half_range(values: list[float]) -> float | None:
    """The spread of sorted values as ``estimate`` states it; None for one value."""
    n = len(values)
    if n < 2:
        return None
    if n < 5:
        return 0.5 * (values[-1] - values[0])
    q = statistics.quantiles(values, n=6, method="inclusive")                 # 1/6 and 5/6: the middle two thirds
    return 0.5 * (q[-1] - q[0])


def _how(c: Constant) -> str:
    return "; ".join([KINDS[c.kind], *(n.rstrip(".") for n in c.notes)])


def measurements(species: Species | None) -> list[T.Measurement]:
    """The measured constants as rows for a table of every value (``measured --csv``), each at the temperature it holds at."""
    if species is None:
        return []
    out = []
    for c in species.measured():
        year = re.search(r"\((\d{4})", c.reference)
        out.append(T.Measurement("log_kaw", c.log_kaw(c.temperature_K), "", c.temperature_K, None, None, "", KINDS[c.kind], "", c.doi,
                                 year.group(1) if year else "", "", c.citation, re.sub(r"\s*\(\d{4}[a-z]?\)$", "", c.reference), species.name))
    return out


# ------------------------------------------------------------------------------------------------ the client
def default_cache_path() -> Path:
    return T.default_cache_path().parent.parent / "henry" / "henry_cache.sqlite"


class HenryClient:
    """The site, one page a compound, with an on-disk cache. Thread-safe."""

    def __init__(self, cache: str | Path | ResponseCache | bool | None = None, offline: bool = False, transport: Transport | None = None,
                 sleep: Callable[[float], None] | None = None, timeout: float = 40.0, log: Callable[[str], None] | None = None):
        if isinstance(cache, ResponseCache):
            self.cache: ResponseCache | None = cache
        elif cache is False:
            self.cache = None
        else:
            try:
                self.cache = ResponseCache(cache if cache not in (None, True) else default_cache_path(), max_age_s=YEAR_S)
            except (OSError, sqlite3.Error) as exc:
                (log or _log.warning)(f"cache of Henry's law constants not available ({exc}); continuing without it")
                self.cache = None
        self.offline, self.transport, self.timeout = offline, transport or urllib_transport, timeout
        self.limiter = RateLimiter(1.0, sleep=sleep)
        self.requests = 0
        self._lock = threading.RLock()

    def species(self, inchikey: str) -> Species | None:
        """The compound's page, None when the compilation has none. Raises ``HenryError`` when it cannot be asked."""
        url = PAGE.format(inchikey)
        with self._lock:
            hit = self._cached(url)
            if hit is None:
                if self.offline:
                    raise HenryError("not in the cache of Henry's law constants (offline)")
                hit = self._fetch(url)
        status, body = hit
        if status != 200:
            return None
        try:
            return parse(_decode(body))
        except HenryError:
            if self.cache is not None:                                        # a broken page must not stay
                with contextlib.suppress(Exception):
                    self.cache.put(f"GET {url}", url, 0, b"")
            raise

    def _cached(self, url: str) -> tuple[int, bytes] | None:
        if self.cache is None:
            return None
        hit = self.cache.get(f"GET {url}", stale_ok=self.offline)
        if hit is None or hit[0] == 0:
            return None
        if hit[0] != 200 and not self.offline:                                # "no page" is asked again after a month
            with self.cache._lock:
                row = self.cache._db.execute("SELECT fetched_utc FROM responses WHERE key = ?", (f"GET {url}",)).fetchone()
            if row is None or self.cache._age_s(row[0]) > MONTH_S:
                return None
        return hit

    def _fetch(self, url: str) -> tuple[int, bytes]:
        last = ""
        for attempt in range(3):
            self.limiter.wait()
            try:
                r = self.transport("GET", url, None, {"User-Agent": USER_AGENT, "Accept": "text/html"}, self.timeout)
            except OSError as exc:
                last = f"{type(exc).__name__}: {exc}"
            else:
                self.requests += 1
                # the site answers 500 with one line for an InChIKey it does not have
                missing = r.status == 404 or (r.status == 500 and len(r.body) < 200)
                if r.status == 200 or missing:
                    if self.cache is not None:
                        self.cache.put(f"GET {url}", url, r.status, r.body)
                    return r.status, r.body
                last = f"HTTP {r.status}"
            if attempt < 2:
                self.limiter.pause(2.0 ** (attempt + 1))
        raise HenryError(f"the compilation of Henry's law constants cannot be reached ({last})")

    def close(self) -> None:
        if self.cache is not None:
            self.cache.close()


def _decode(body: bytes) -> str:
    """The pages say ISO-8859-1 and are UTF-8."""
    try:
        return body.decode("utf-8")
    except UnicodeDecodeError:
        return body.decode("iso-8859-1")


def look_up(smiles: str, *, client: HenryClient | None = None, offline: bool = False) -> Species | None:
    """The compilation's page of a structure; without stereo when it has none for this stereoisomer."""
    from rdkit import Chem

    from .measured import _flat

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"not a SMILES: {smiles}")
    own = client is None
    if own:
        client = HenryClient(offline=offline)
    try:
        got = client.species(Chem.MolToInchiKey(mol))
        if got is None and (key := _flat(smiles)[0]):
            got = client.species(key)
        return got
    finally:
        if own:
            client.close()


def lines(species: Species, temperature_K: float = T0, every: bool = False) -> list[str]:
    """The rows in plain text, the measured ones, or ``every`` one with its type."""
    out = []
    for c in species.constants if every else species.measured():
        v = c.log_kaw(temperature_K)
        shown = f"{v:6.2f}" if v is not None else f"{c.log_kaw(c.temperature_K):6.2f} at {c.temperature_K:g} K"
        out.append(f"{shown}  {c.source}" + (f", doi:{c.doi}" if c.doi else "") + f" ({_how(c)})")
    return out


def spread(constants: Iterable[Constant], temperature_K: float = T0) -> tuple[float, float] | None:
    """(lowest, highest) log Kaw of the constants at the temperature."""
    got = [v for c in constants if (v := c.log_kaw(temperature_K)) is not None]
    return (min(got), max(got)) if got else None
