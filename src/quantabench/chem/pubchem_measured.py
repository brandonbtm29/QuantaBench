"""Measured values from PubChem's experimental records (DATA-3): log Kow and the solubility in water, which neither NIST's archive nor
Sander's compilation nor IUPAC's tables have, and a pKa, a vapour pressure, a boiling or a melting point where those know nothing.

    fetch(inchikey, client=None) -> Page | None           # the compound's "Experimental Properties", cached (chem.pubchem)
    values(page, key) -> [Value]                          # every number of the property that is one
    estimate(page, key, temperature_K) -> thermoml.Estimate | None

PubChem gathers what other databases say (the Hazardous Substances Data Bank, HMDB, the ILO's safety cards, Sangster's log P collection,
university laboratories) as short texts: "log Kow = 2.73", "In water, 526 mg/L at 25 °C", "0.37 ± 0.01 [log Psd at 298.15 K (Pa)]".
This reads the forms they use and leaves out what is no measurement or no number:

* estimates and predictions ("(est)", "/Estimated/", a reference to EPI Suite), and values at a pH (a log D);
* bounds ("less than 1 mg/mL", "<1.0") and screening ranges; solubilities in anything but water; "miscible";
* a vapour pressure without a temperature; a boiling point at another pressure than 1 atm, or where the compound sublimes or decomposes.

The databases copy one another, so equal numbers count as one source, which names them all. Values with a literature reference go
before those without: only when no value has one are the others used, and the answer says so.
"""

from __future__ import annotations

import math
import re
import statistics
from dataclasses import dataclass, field

from . import thermoml as T
from .pubchem import REST, PubChemClient, PubChemError, _clean, _float, default_client

ATTRIBUTION = "PubChem (pubchem.ncbi.nlm.nih.gov), experimental records gathered from the sources named"
#: our property -> PubChem's heading
HEADINGS = {"log_kow": "LogP", "water_solubility": "Solubility", "pka": "Dissociation Constants", "vapor_pressure": "Vapor Pressure",
            "boiling_point": "Boiling Point", "melting_point": "Melting Point"}
#: those only PubChem has here, and those it fills in where the other sources have nothing
OWN, FILLS = ("log_kow", "water_solubility"), ("pka", "vapor_pressure", "boiling_point", "melting_point")
NEAR_K = 2.0                                 # a value this near the temperature asked for stands for it
_NUM = r"[-+]?(?:\d{1,3}(?:,\d{3})+|\d+)(?:\.\d+)?(?:\s*[xX]\s*10\s*\^?\s*[-+]?\s*\d+|[eE][-+]?\d+)?"
_GUESS = re.compile(r"\best\b|\bestimat|\bpredict|\bcalculat|\bcomputed\b", re.I)
_GUESS_REF = re.compile(r"estimation program interface|\bEPI ?(?:Suite|win)|\bKOWWIN|\bMPBPWIN|\bQSAR calc|chemaxon|ALOGPS", re.I)
_BOUND = re.compile(r"[<>≤≥]|\bless than|\bgreater than|\bmore than|\babove\b|\bbelow\b|\bup to\b", re.I)
_PH = re.compile(r"\bpH\b")
_AT = re.compile(r"(?:\bat|@|\()\s*(-?\d+(?:\.\d+)?)\s*(?:deg(?:rees?)?\.?\s*|°\s*|º\s*)?([CFK])\b")
_PRESSURES = {"mmhg": 0.133322368, "torr": 0.133322368, "kpa": 1.0, "pa": 1e-3, "atm": 101.325, "bar": 100.0, "mbar": 0.1}
_P = r"\[?\s*(mm\s*Hg|torr|kPa|Pa|atm|mbar|bar)\b\s*\]?"
_MASS = {"mg/l": 1.0, "ug/l": 1e-3, "ng/l": 1e-6, "g/l": 1e3, "mg/ml": 1e3, "ug/ml": 1.0, "g/ml": 1e6, "g/100ml": 1e4, "mg/100ml": 10.0, "ppm": 1.0,
         "ppb": 1e-3}
_C = r"(?:(ng|ug|mg|g)\s*/\s*(100\s*ml|ml|l)\b|(ppm|ppb)\b)"


@dataclass
class Text:
    """One string of the page."""

    heading: str
    text: str
    database: str                            # "HSDB"
    reference: str                           # the literature it names, "" for none


@dataclass
class Page:
    cid: int
    name: str
    texts: list[Text] = field(default_factory=list)

    @property
    def url(self) -> str:
        return f"https://pubchem.ncbi.nlm.nih.gov/compound/{self.cid}#section=Experimental-Properties"


@dataclass
class Value:
    """One number a text gives. ``points``: with a vapour pressure, every (K, kPa) of the text."""

    value: float
    uncertainty: float | None
    temperature_K: float | None
    database: str
    reference: str
    text: str
    points: list[tuple[float, float]] = field(default_factory=list)

    @property
    def source(self) -> str:
        """"Sanemasa 1982 (HSDB)"."""
        who = short_reference(self.reference)
        return f"{who} ({self.database})" if who else self.database

    @property
    def doi(self) -> str:
        m = re.search(r"\b(10\.\d{4,9}/[^\s;]+)", self.reference)
        return m.group(1).rstrip(".,)").lower() if m else ""


# ------------------------------------------------------------------------------------------------ the page
def _short_database(name: str) -> str:
    """"Hazardous Substances Data Bank (HSDB)" -> "HSDB"."""
    m = re.search(r"\(([A-Za-z][\w-]{2,})\)\s*$", name)
    return m.group(1) if m else re.split(r"[,;]", name)[0].strip()


def short_reference(text: str) -> str:
    """"Sanemasa I et al; Bull Chem Soc Japan 55: 1054-62 (1982)" -> "Sanemasa 1982"; "" for none."""
    t = re.sub(r"^PMID:\d+;?\s*", "", text.strip())
    if not t or t.lower().startswith("http"):
        return ""
    years = re.findall(r"\b(?:1[89]|20)\d\d\b", t)
    if re.match(r"(?:J|Int|Bull|Environ|Chem|Phys)\.? ", t) and years:                 # no author, a journal
        return t[:t.index(years[0]) + 4].rstrip(" ,;")
    first = re.split(r"[,;:]|\.(?=\s|$)| et al| and ", re.sub(r"\bU\.\s?S\.", "US", t), maxsplit=1)[0].strip()
    words = first.split()
    if len(words) > 1 and re.fullmatch(r"[A-Z]{1,3}", words[-1]):                    # "Sanemasa I"
        words = words[:-1]
    who = " ".join(words[:4])
    who = who.title() if who.isupper() and len(who) > 4 else who
    return f"{who} {years[-1]}".strip() if years else who


def parse(doc: dict | None) -> Page | None:
    """The page from PUG View's JSON; None without a record."""
    rec = (doc or {}).get("Record") or {}
    if not rec:
        return None
    names = {r.get("ReferenceNumber"): r.get("SourceName", "") for r in rec.get("Reference", [])}
    page = Page(int(rec.get("RecordNumber") or 0), rec.get("RecordTitle", ""))
    want = set(HEADINGS.values())

    def walk(sections):
        for s in sections or []:
            if s.get("TOCHeading") in want:
                for info in s.get("Information", []):
                    for t in (info.get("Value") or {}).get("StringWithMarkup", []):
                        if t.get("String"):
                            page.texts.append(Text(s["TOCHeading"], t["String"].strip(), _short_database(names.get(info.get("ReferenceNumber"), "")),
                                                   "; ".join(info.get("Reference") or [])))
            walk(s.get("Section"))

    walk(rec.get("Section"))
    return page


def fetch(inchikey: str, client: PubChemClient | None = None) -> Page | None:
    """The compound's page, or None when PubChem does not know it or has no experimental record; ``PubChemError`` when it cannot be asked."""
    client = client or default_client()
    ids = client.get_json(f"{REST}/compound/inchikey/{inchikey}/cids/JSON")
    cids = ((ids or {}).get("IdentifierList") or {}).get("CID") or []
    if not cids or not int(cids[0]):
        return None
    return parse(client.view(int(cids[0])))


def look_up(smiles: str, key: str, client: PubChemClient | None = None) -> tuple[str, T.Estimate] | None:
    """(the compound's name, its measured ``key``) for a SMILES, without its stereo when only that is known; None when nobody measured it."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"not a SMILES: {smiles}")
    keys = [Chem.MolToInchiKey(mol)]
    Chem.RemoveStereochemistry(mol)
    for k in dict.fromkeys([*keys, Chem.MolToInchiKey(mol)]):
        page = fetch(k, client)
        if (e := estimate(page, key)) is not None:
            return page.name, e
    return None


# ------------------------------------------------------------------------------------------------ the texts
def _number(text: str) -> float:
    return _float(text.replace(",", ""))


def _kelvin(value: str, unit: str) -> float:
    v = float(value)
    return v + 273.15 if unit.upper() == "C" else (v - 32.0) / 1.8 + 273.15 if unit.upper() == "F" else v


def _temperature(text: str) -> float | None:
    m = _AT.search(text)
    return _kelvin(*m.groups()) if m else None


def _log_kow(s: str) -> list[tuple[float, float | None, float | None]]:
    if _PH.search(s) or _BOUND.search(s):
        return []
    m = re.fullmatch(rf"(?:log\s*(?:Kow|K\s*o/?w|P(?:ow|oct)?)\s*[=:]?\s*)?({_NUM})(?:\s*(?:±|\+/-)\s*(\d+(?:\.\d+)?))?(?:\s*/\s*({_NUM}))?"
                     r"\s*(?:\(.*\)|(?:at|@)\s.*)?\.?", s, re.I)
    if not m:
        return []
    out = [(_number(m.group(1)), float(m.group(2)) if m.group(2) else None, _temperature(s))]
    if m.group(3):                                                                    # "4.00/5.18": two values
        out.append((_number(m.group(3)), None, None))
    return [x for x in out if -10.0 < x[0] < 15.0]


def _pka(s: str) -> list[tuple[float, float | None, float | None]]:
    """The first dissociation only: "pKa2 = ..." and conjugate acids are other numbers."""
    out = []
    for part in s.split(";"):
        if _BOUND.search(part) or re.search(r"\bpKb|cation|conjugate|range", part, re.I):
            continue
        m = re.match(rf"\s*(?:pKa?\s*(?:\(?1\)?)?\s*[=:]\s*)?({_NUM})(?:\s*(?:±|\+/-)\s*(\d+(?:\.\d+)?))?\s*(?=$|\(|at\b|@|,|\.)", part, re.I)
        if m and not re.match(r"\s*pKa?\s*\(?[2-9]", part, re.I):
            out.append((_number(m.group(1)), float(m.group(2)) if m.group(2) else None, _temperature(part)))
            break
    return [x for x in out if -15.0 < x[0] < 40.0]


def _solubility(s: str, database: str) -> list[tuple[float, float | None, float | None]]:
    """mg/L in water."""
    if re.search(r"\bpH\b|seawater|buffer|miscible", s, re.I):
        return []
    m = re.match(rf"Solubility in water,\s*{_C}(?:\s*at\s*(-?\d+(?:\.\d+)?)\s*°\s*C)?\s*:\s*({_NUM})", s, re.I)                       # the safety cards
    if m:
        unit = (m.group(3) or f"{m.group(1)}/{m.group(2)}").replace(" ", "").lower()
        return [(_number(m.group(5)) * _MASS[unit], None, float(m.group(4)) + 273.15 if m.group(4) else None)] if unit in _MASS else []
    if not (re.match(r"(?:in|water solubility)\b[^;]{0,20}\bwater|water solubility", s, re.I) or database in ("HMDB", "DrugBank")):
        return []
    head = s.split(";")[0]
    if _BOUND.search(head) or re.search(r"alcohol|ethanol|ether|benzene", head, re.I):
        return []
    m = re.search(rf"(?<![\d.])({_NUM})\s*{_C}", head, re.I)
    if not m or re.search(rf"{_NUM}\s*(?:to|-)\s*$", head[:m.start()]):
        return []
    unit = (m.group(4) or f"{m.group(2)}/{m.group(3)}").replace(" ", "").lower()
    c = _number(m.group(1)) * _MASS.get(unit, 0.0)
    return [(c, None, _temperature(head))] if 0 < c < 9.9e5 else []                     # 1 kg/L is a way to say miscible


def _vapor(s: str) -> tuple[float | None, list[tuple[float, float]]]:
    """(uncertainty of ln P, [(K, kPa)])."""
    m = re.match(rf"\s*({_NUM})\s*(?:±\s*(\d+(?:\.\d+)?))?\s*\[?log\s*P\w*\s*at\s*(\d+(?:\.\d+)?)\s*K\s*\((k?Pa)\)", s, re.I)
    if m:
        kpa = 10.0 ** _number(m.group(1)) * _PRESSURES[m.group(4).lower()]
        return (float(m.group(2)) * math.log(10) if m.group(2) else None), [(float(m.group(3)), kpa)]
    m = re.match(rf"Vapou?r pressure,\s*{_P}\s*at\s*(-?\d+(?:\.\d+)?)\s*°\s*C\s*:\s*({_NUM})", s, re.I)
    if m:
        return None, [(float(m.group(2)) + 273.15, _number(m.group(3)) * _PRESSURES[m.group(1).replace(" ", "").lower()])]
    out = []
    for part in s.split(";"):
        if _BOUND.search(part):
            continue
        m = re.search(rf"({_NUM})\s*{_P}[^;\d]{{0,12}}?(?:\bat|@)\s*(-?\d+(?:\.\d+)?)\s*(?:deg\.?\s*|°\s*|º\s*)?([CFK])\b", part, re.I)
        if m:
            out.append((_kelvin(m.group(3), m.group(4)), _number(m.group(1)) * _PRESSURES[m.group(2).replace(" ", "").lower()]))
            continue
        m = re.search(rf"(-?\d+(?:\.\d+)?)\s*°\s*([CF])\s*at\s*({_NUM})\s*{_P}", part, re.I)                                             # the CRC Handbook's way
        if m:
            out.append((_kelvin(m.group(1), m.group(2)), _number(m.group(3)) * _PRESSURES[m.group(4).replace(" ", "").lower()]))
    return None, [p for p in out if p[1] > 0]


def _transition(s: str, boiling: bool) -> list[tuple[float, float | None, float | None]]:
    if re.search(r"sublim|decomp|\bdec\b|polymer", s, re.I) or _BOUND.search(s):
        return []
    if boiling and (m := re.search(rf"(?:\bat|@)\s*({_NUM})\s*{_P}", s, re.I)):
        if abs(_number(m.group(1)) * _PRESSURES[m.group(2).replace(" ", "").lower()] - 101.325) > 1.5:
            return []
    m = re.match(rf"\s*(?:approximately\s*|about\s*)?({_NUM})\s*(?:°\s*([CF])\s*)?(?:(?:-|to)\s*({_NUM})\s*)?(?:°|º|deg\.?)\s*([CF])\b", s, re.I)
    if not m:
        return []
    a = _kelvin(str(_number(m.group(1))), m.group(4))
    b = _kelvin(str(_number(m.group(3))), m.group(4)) if m.group(3) else a
    if abs(b - a) > 10.0:
        return []
    return [(0.5 * (a + b), 0.5 * abs(b - a) or None, None)]


def values(page: Page | None, key: str) -> list[Value]:
    """Every measured number of ``key`` on the page, in PubChem's order."""
    out = []
    for t in page.texts if page is not None else []:
        if t.heading != HEADINGS.get(key) or _GUESS_REF.search(t.reference):
            continue
        s = re.sub(r"\s+", " ", _clean(t.text)).replace("µ", "u").replace("μ", "u")
        if _GUESS.search(s) or re.search(r"\b(?:potassium|sodium|ammonium|lithium|hydrochloride)\b|\bsalt\b", s, re.I):
            continue
        if key == "vapor_pressure":
            err, points = _vapor(s)
            if points:
                k, p = min(points, key=lambda x: abs(x[0] - 298.15))
                out.append(Value(p, None if err is None else p * err, k, t.database, t.reference, t.text, points))
            continue
        got = (_log_kow(s) if key == "log_kow" else _pka(s) if key == "pka" else _solubility(s, t.database) if key == "water_solubility"
               else _transition(s, key == "boiling_point"))
        out += [Value(v, e, k, t.database, t.reference, t.text) for v, e, k in got]
    return out


def says_miscible(page: Page | None) -> bool:
    """Whether a source calls the compound miscible with water, which is no number."""
    return any(t.heading == "Solubility" and re.search(r"in water[,:]? miscible|miscible with water|solubility in water: miscible", t.text, re.I)
               for t in (page.texts if page is not None else []))


# ------------------------------------------------------------------------------------------------ one value
def _at(v: Value, key: str, temperature_K: float) -> tuple[float, str] | None:
    """(the value at the temperature, how) or None."""
    if key == "vapor_pressure":
        pts = sorted(v.points)
        near = min(pts, key=lambda p: abs(p[0] - temperature_K))
        if abs(near[0] - temperature_K) <= T.SAME_K:
            return near[1], "measured"
        for (t1, p1), (t2, p2) in zip(pts, pts[1:], strict=False):
            if t1 < temperature_K < t2:
                f = (1 / t1 - 1 / temperature_K) / (1 / t1 - 1 / t2)
                return math.exp(math.log(p1) + f * math.log(p2 / p1)), "line"
        return (near[1], "point") if abs(near[0] - temperature_K) <= T.SAME_K else None
    if key == "water_solubility":
        if v.temperature_K is None:
            return (v.value, "point") if abs(temperature_K - 298.15) <= 5.0 else None
        return (v.value, "measured" if abs(v.temperature_K - temperature_K) <= T.SAME_K else "point") \
            if abs(v.temperature_K - temperature_K) <= NEAR_K else None
    return v.value, "measured"


def _same(a: float, b: float, key: str) -> bool:
    if key in ("log_kow", "pka"):
        return abs(a - b) < 0.0151
    if key in ("boiling_point", "melting_point"):
        return abs(a - b) < 0.75                                                      # whole degrees, Celsius and Fahrenheit
    return abs(a - b) <= 0.03 * max(a, b)


def estimate(page: Page | None, key: str, temperature_K: float = 298.15) -> T.Estimate | None:
    """One value: the median over the sources with a literature reference (over the others only when there is none)."""
    prop = T.PROPERTIES[key]
    got = [(v, *x) for v in values(page, key) if (x := _at(v, key, temperature_K)) is not None]
    if not got:
        return None
    got.sort(key=lambda g: bool(re.search(r"\d\s*°\s*F\b", g[0].text)))                 # degrees Celsius first: fewer were rounded
    named = [g for g in got if short_reference(g[0].reference)]
    groups: list[list] = []
    for g in named or got:
        home = next((q for q in groups if _same(q[0][1], g[1], key)), None)
        if home is None:
            groups.append([g])
        else:
            home.append(g)
    sources = []
    for q in groups:
        extra = [g for g in got if g not in q and named and _same(q[0][1], g[1], key)]   # unnamed ones that say the same
        who = list(dict.fromkeys([v.source for v, _x, _h in q] + [v.database for v, _x, _h in extra if v.database not in q[0][0].source]))
        v, x, how = q[0]
        sources.append(T.SourceValue(x, v.uncertainty, 1, how, ", ".join(who), v.doi, "", v.text[:160]))
    sources.sort(key=lambda s: s.value)
    mid = statistics.median(s.value for s in sources)
    near = min(sources, key=lambda s: abs(s.value - mid))
    spread = 0.5 * (sources[-1].value - sources[0].value) if len(sources) > 1 else None
    return T.Estimate(prop.key, prop.label, mid, prop.unit, temperature_K if prop.at_temperature else None, spread, near.uncertainty,
                      sources, "" if named else "no literature reference given", "source")


def measurements(page: Page | None, keys) -> list[T.Measurement]:
    """The numbers as rows for a table of every value (``measured --csv``)."""
    out = []
    for key in keys:
        for v in values(page, key) if key in HEADINGS else []:
            years = re.findall(r"\b(?:1[89]|20)\d\d\b", v.reference)
            out.append(T.Measurement(key, v.value, T.PROPERTIES[key].unit, v.temperature_K, None, v.uncertainty, "", v.database, "", v.doi,
                                     years[-1] if years else "", "", v.reference or v.text, short_reference(v.reference).rsplit(" ", 1)[0], page.name))
    return out


__all__ = ["ATTRIBUTION", "FILLS", "HEADINGS", "OWN", "Page", "PubChemError", "Value", "estimate", "fetch", "look_up", "measurements", "parse", "says_miscible",
           "short_reference", "values"]
