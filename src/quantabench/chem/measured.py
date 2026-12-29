"""A compound's measured properties from every source (DATA-1): the articles of NIST's ThermoML Archive
(``chem.thermoml``, online with a cache) and the handbooks' compiled correlations (``chem.compiled``, offline, optional).

    look_up(text, keys, ...) -> Answer            # SMILES, InChIKey, name or CAS RN
    rows(answer, keys, temperature_K) -> [Row]    # one per property that either source has
    table(queries, keys, ...) -> (rows, columns)  # a molecule list (chem.pubchem_enrich.read_queries), one row each
    references(smiles, kind, temperature_K)       # the values an MD report compares with (md --refs measured)

The property ``log_kaw`` comes from neither: Sander's compilation of Henry's law constants (``chem.henry``) has it, and its values stand
in the articles' place, each one measurement of its own. ``pka`` and ``pkah`` (of a base's conjugate acid) come from IUPAC's tables
(``chem.iupac_pka``) in the same place. ``log_kow`` and ``water_solubility`` come from PubChem's experimental records
(``chem.pubchem_measured``), which also fill in the vapour pressure, the boiling and the melting point, and a pKa, where the others know nothing.

The two are kept apart, never averaged: an article's value is one measurement with its sample and uncertainty, a
handbook's is a fit whose data may include that article. A structure drawn with stereo that neither source knows is
asked for again without it, and the answer says so (most measurements name no stereoisomer).
"""

from __future__ import annotations

import csv
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, field
from pathlib import Path

from . import compiled as C
from . import henry as H
from . import iupac_pka as I
from . import pubchem_measured as D
from . import thermoml as T
from .pubchem import PubChemClient, PubChemError, default_client


@dataclass
class Answer:
    query: str
    inchikey: str
    smiles: str = ""
    how: str = ""                                    # how the compound was recognized
    result: T.Result = None                          # the archive's answer (empty when it could not be asked)
    cas: str = ""                                    # what the handbook tables file it under
    notes: list[str] = field(default_factory=list)
    henry: H.Species | None = None                   # the compilation's page, when log_kaw was asked for
    pkas: list[I.Value] = field(default_factory=list)            # IUPAC's rows, when a pKa was asked for
    page: D.Page | None = None                       # PubChem's experimental records, when a property needed them
    page_keys: tuple[str, ...] = ()                  # the properties they were read for

    @property
    def records(self) -> list[T.Measurement]:
        return [*(self.result.records if self.result is not None else []), *H.measurements(self.henry),
                *I.measurements(self.pkas, I.PROPERTIES), *D.measurements(self.page, self.page_keys)]

    def all_notes(self) -> list[str]:
        return [*self.notes, *(self.result.notes() if self.result is not None else [])]


@dataclass
class Row:
    key: str
    articles: T.Estimate | None
    handbooks: T.Estimate | None
    databases: T.Estimate | None = None              # PubChem's records

    @property
    def prop(self) -> T.Property:
        return T.PROPERTIES[self.key]

    @property
    def best(self) -> T.Estimate:
        """A measured article value first, then a handbook's, a database's, and one derived from the articles last."""
        if self.articles is not None and not self.articles.derived:
            return self.articles
        return self.handbooks or self.databases or self.articles


def _flat(smiles: str) -> tuple[str, str]:
    """(InChIKey, SMILES) without stereo; ("", "") when the structure has none."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles) if smiles else None
    if mol is None:
        return "", ""
    before = Chem.MolToSmiles(mol)
    Chem.RemoveStereochemistry(mol)
    after = Chem.MolToSmiles(mol)
    return ("", "") if after == before else (Chem.MolToInchiKey(mol), after)


def look_up(text: str, keys: Sequence[str] = T.DEFAULT_KEYS, *, client: T.ThermoMLClient | None = None,
            offline: bool = False, archive: bool = True, max_articles: int = T.MAX_ARTICLES,
            progress: Callable[[int, int], None] | None = None, should_stop: Callable[[], bool] | None = None,
            lookup: Callable[[str], dict] | None = None, henry: H.HenryClient | None = None,
            pubchem: PubChemClient | None = None, pkas: I.Table | None = None) -> Answer:
    """Ask the sources (module docstring): the compilation of Henry's law constants when ``keys`` have log_kaw, IUPAC's tables for a pKa,
    PubChem's records for its own properties and for those the others lack. ``archive=False`` leaves everything online out. An archive that cannot be reached is
    a note as long as the handbook tables are there; without them it raises ``ThermoMLError``."""
    inchikey, smiles, how = T.identify(text, lookup)
    have, why = C.available()
    own = archive and client is None and any(not T.PROPERTIES[k].elsewhere for k in keys)
    if own:
        client = T.ThermoMLClient(offline=offline)
    try:
        ans = _ask(text, inchikey, smiles, how, keys, client if archive else None, max_articles, progress, should_stop, have)
        if not ans.records and not (ans.cas and C.estimates(inchikey, keys)):
            key, flat = _flat(smiles)
            if key and key != inchikey:
                again = _ask(text, key, flat, how, keys, client if archive else None, max_articles, progress, should_stop, have)
                if again.records or again.cas:
                    again.notes.insert(0, "nothing for this stereoisomer; these are for the compound without stereo")
                    ans = again
    finally:
        if own:
            client.close()
    offline = offline or getattr(client, "offline", False)
    if archive and "log_kaw" in keys:
        _ask_henry(ans, henry, offline)
    if archive and any(k in I.PROPERTIES for k in keys):
        _ask_iupac(ans, pkas, offline)
    if archive:
        _ask_pubchem(ans, keys, pubchem, offline)
    if not have and any(not T.PROPERTIES[k].elsewhere for k in keys):
        ans.notes.append(f"no handbook values: {why}")
    return ans


def _ask_henry(ans: Answer, client: H.HenryClient | None, offline: bool) -> None:
    own = client is None
    if own:
        client = H.HenryClient(offline=offline)
    try:
        ans.henry = client.species(ans.inchikey)
        if ans.henry is None and (key := _flat(ans.smiles)[0]):
            ans.henry = client.species(key)
            if ans.henry is not None:
                ans.notes.append("log Kaw: nothing for this stereoisomer; the value is for the compound without stereo")
    except H.HenryError as exc:
        ans.notes.append(f"no log Kaw: {exc}")
        return
    finally:
        if own:
            client.close()
    if ans.henry is None:
        return
    if not ans.henry.measured():
        n = len(ans.henry.predicted())
        ans.notes.append("log Kaw: nobody measured it" + (f" (the compilation has {n} predictions)" if n else ""))
    elif (e := H.estimate(ans.henry)) and (e.spread or 0.0) > 0.5:
        sp = H.spread(ans.henry.measured())
        ans.notes.append(f"log Kaw: the measured values lie between {sp[0]:.1f} and {sp[1]:.1f}; look at how each was measured")


def _ask_iupac(ans: Answer, table: I.Table | None, offline: bool) -> None:
    try:
        table = table or I.load(offline=offline)
    except I.IupacError as exc:
        ans.notes.append(f"no pKa from IUPAC's tables: {exc}")
        return
    ans.pkas = table.rows(ans.inchikey)
    if not ans.pkas and (key := _flat(ans.smiles)[0]) and table.rows(key):
        ans.pkas = table.rows(key)
        ans.notes.append("pKa: nothing for this stereoisomer; the values are for the compound without stereo")
    for k in I.PROPERTIES:
        e = I.estimate(ans.pkas, k)
        if e is not None and (e.spread or 0.0) > 0.3:
            ans.notes.append(f"{T.PROPERTIES[k].label}: the articles lie between {e.sources[0].value:.2f} and {e.sources[-1].value:.2f}; "
                             "look at how each was measured")


def _ask_pubchem(ans: Answer, keys: Sequence[str], client: PubChemClient | None, offline: bool) -> None:
    """PubChem's page, for its own properties and for those neither the articles nor the handbooks measured at all."""
    have = {r.property for r in ans.records} | {e.property for e in (C.estimates(ans.inchikey, keys) if ans.cas else [])}
    want = tuple(k for k in keys if (k in D.OWN or k in D.FILLS) and k not in have)
    if not want:
        return
    if client is None:
        client = PubChemClient(offline=True) if offline else default_client()
    try:
        page = D.fetch(ans.inchikey, client)
        if not any(D.values(page, k) for k in want) and (key := _flat(ans.smiles)[0]):
            if (flat := D.fetch(key, client)) is not None and any(D.values(flat, k) for k in want):
                page = flat
                ans.notes.append("PubChem's records: nothing for this stereoisomer; the values are for the compound without stereo")
    except PubChemError as exc:
        ans.notes.append(f"no records from PubChem: {exc}")
        return
    ans.page, ans.page_keys = page, want
    if "water_solubility" in want and D.says_miscible(page):
        ans.notes.append("solubility in water: it mixes with water in every proportion")
    for k in ("log_kow", "pka"):
        e = D.estimate(page, k) if k in want else None
        if e is not None and (e.spread or 0.0) > 0.5:
            ans.notes.append(f"{T.PROPERTIES[k].words}: the sources lie between {e.sources[0].value:.1f} and {e.sources[-1].value:.1f}")


def _ask(text, inchikey, smiles, how, keys, client, max_articles, progress, should_stop, have) -> Answer:
    ans = Answer(text, inchikey, smiles, how, T.Result(inchikey), C.cas_of(inchikey) if have else "")
    if client is not None:
        try:
            ans.result = client.measurements(inchikey, keys, max_articles=max_articles, progress=progress,
                                             should_stop=should_stop)
        except T.ThermoMLError as exc:
            if not have:
                raise
            ans.notes.append(f"no articles: {exc}")
    return ans


def rows(ans: Answer, keys: Sequence[str] = T.DEFAULT_KEYS, temperature_K: float = 298.15) -> list[Row]:
    """The properties any source has at the temperature, in the order asked."""
    books = {e.property: e for e in C.estimates(ans.inchikey, keys, temperature_K)} if ans.cas else {}
    out = []
    archive = ans.result.records if ans.result is not None else []
    for k in keys:
        own = T.PROPERTIES[k].elsewhere
        a = (H.estimate(ans.henry, temperature_K) if own == "henry" else I.estimate(ans.pkas, k, temperature_K) if own == "iupac"
             else None if own else T.estimate(archive, k, temperature_K))
        d = D.estimate(ans.page, k, temperature_K) if k in ans.page_keys else None
        if a is not None or d is not None or k in books:
            out.append(Row(k, a, books.get(k), d))
    return out


# ------------------------------------------------------------------------------------------------ for an MD run's report
#: kind of MD folder -> what its report compares with: the field of ``md.simulate.SlabChoices`` and the property
MD_REFERENCES: dict[str, dict[str, str]] = {
    "liquid-slab": {"sigma_ref": "surface_tension", "density_ref": "density"},
    "water-liquid": {"sigma_ref": "interfacial_tension_water"},
    "bulk-liquid": {"density_ref": "density", "dhvap_ref": "heat_of_vaporization"},
    "liquid-transport": {"viscosity_ref": "viscosity", "diffusion_ref": "self_diffusion", "density_ref": "density"},
    "solvation": {"logkaw_ref": "log_kaw"},
}


def references(smiles: str, kind: str, temperature_K: float = 298.15, given: Iterable[str] = (), **kwargs) -> tuple[dict, str]:
    """``({field: value}, note)`` of the measured values for a run of ``kind`` that are not ``given`` already: each property's ``best``
    at the temperature. The note names every source, and what was not found. ``kwargs`` go to ``look_up``."""
    want = {f: k for f, k in MD_REFERENCES.get(kind, {}).items() if f not in set(given)}
    if not want or not smiles:
        return {}, ""
    got = {r.key: r.best for r in rows(look_up(smiles, tuple(want.values()), **kwargs), tuple(want.values()), temperature_K)}
    out, said, missing = {}, [], []
    for f, k in want.items():
        e = got.get(k)
        if e is None:
            missing.append(T.PROPERTIES[k].words)
            continue
        out[f] = float(e.value)
        first = e.sources[0].source if e.sources else ""
        said.append(f"{T.PROPERTIES[k].words} {e.text()}" + (f", {first}" if first else "")
                    + (f" and {len(e.sources) - 1} more" if len(e.sources) > 1 else ""))
    note = LOOKED_UP + "; ".join(said) if said else ""
    if missing:
        note += ("; " if note else "") + NOT_FOUND + " and ".join(missing)
    return out, note


#: how the note of an MD folder marks the values that ``references`` found; the rest of the note is what the user typed
LOOKED_UP = "looked up: "
NOT_FOUND = "nothing measured was found for "
#: what a report calls a value to compare with that was typed in when the folder was set up
GIVEN = "reference value given at set-up"
_BRUSSEAU = "Brusseau 2019, doi:10.1016/j.watres.2018.12.057"      # ``surface_activity.measured``'s source, as folders before 2026-12-25 have it


def reference_words(key: str) -> str:
    return "log K_ia" if key == "log_kia" else T.PROPERTIES[key].words


def looked_up_note(key: str, value_text: str, source: str) -> str:
    """The note of one value that was looked up, as ``references`` writes it and ``looked_up`` reads it."""
    return f"{LOOKED_UP}{reference_words(key)} {value_text}" + (f", {source}" if source else "")


def split_note(note: str) -> tuple[str, list[str]]:
    """(what the user typed, the entries that were looked up) of a folder's reference note."""
    own, _, found = (note or "").partition(LOOKED_UP)
    if not _:
        own, found = note or "", ""
    own = own.split(NOT_FOUND)[0]
    entries = [x.strip() for x in found.split(NOT_FOUND)[0].split("; ") if x.strip()]
    return own.strip().rstrip(";").strip(), entries


def looked_up(note: str, key: str) -> bool:
    """Whether the value of property ``key`` that a folder's report compares with came from the measured-data look-up, by the folder's
    note. A value that was typed in at set-up, with or without a note of its own, did not."""
    words = reference_words(key)
    if any(e.startswith(words + " ") for e in split_note(note)[1]):
        return True
    return key == "log_kia" and _BRUSSEAU in (note or "")


def reference_label(note: str, key: str) -> str:
    """"measured" for a value that was looked up, with its source in the note; else ``GIVEN``. A report must not call a number
    "measured" because somebody typed it into the field for a measured value."""
    return "measured" if looked_up(note, key) else GIVEN


def reference_foot(note: str, keys: Iterable[str]) -> list[str]:
    """Sentences for the foot of a report: where each of the values it compares with is from."""
    keys = list(keys)
    own, found = split_note(note)
    if not found and _BRUSSEAU in (note or ""):
        own, found = "", [note.strip()]
    given = [reference_words(k) for k in keys if not looked_up(note, k)]
    out = []
    if found:
        out.append("Measured, looked up: " + "; ".join(found) + ".")
    if given:
        names = " and ".join(given)
        kind = f"is a {GIVEN}" if len(given) == 1 else f"are {GIVEN.replace('value', 'values')}"
        out.append(f"The {names} to compare with {kind}, not looked up"
                   + (f": {own}." if own else ", and no source was noted."))
    elif own:
        out.append(f"Note: {own}.")
    if NOT_FOUND in (note or ""):
        out.append("Nothing measured was found for " + note.split(NOT_FOUND, 1)[1].rstrip(". ") + ".")
    return out


# ------------------------------------------------------------------------------------------------ a molecule list
def table_columns(keys: Sequence[str]) -> list[str]:
    out = ["id", "name", "cas", "smiles", "inchikey", "temperature_K"]
    for k in keys:
        out += [k, f"{k}_error", f"{k}_source", f"{k}_articles", f"{k}_n_articles", f"{k}_handbooks", f"{k}_n_handbooks"]
    return [*out, "note"]


def table(queries: Iterable, keys: Sequence[str] = T.DEFAULT_KEYS, temperature_K: float = 298.15, *,
          client: T.ThermoMLClient | None = None, archive: bool = True, max_articles: int = T.MAX_ARTICLES,
          progress: Callable[[int, str], None] | None = None, should_stop: Callable[[], bool] | None = None
          ) -> tuple[list[dict], list[str]]:
    """One row per molecule of a list (``chem.pubchem_enrich.Query``): each property's best value (``Row.best``) with its
    error and source, and both sources' own columns. A molecule that fails gets a note, never an exception. ``should_stop``
    ends it before the next molecule; the one being read then is left out."""
    out = []
    henry = H.HenryClient(offline=client is not None and client.offline) if archive and "log_kaw" in keys else None
    for i, q in enumerate(queries):
        if should_stop is not None and should_stop():
            break
        if progress is not None:
            progress(i, q.id)
        row = {"id": q.id, "name": q.name, "cas": q.cas, "smiles": q.smiles, "temperature_K": f"{temperature_K:g}"}
        out.append(row)
        text = q.smiles or q.inchikey or q.cas or q.name
        if not text:
            row["note"] = "no SMILES, InChIKey, CAS RN or name"
            continue
        try:
            ans = look_up(text, keys, client=client, archive=archive, max_articles=max_articles, should_stop=should_stop,
                          henry=henry)
        except (ValueError, T.ThermoMLError) as exc:
            row["note"] = str(exc)
            continue
        if should_stop is not None and should_stop():          # stopped while its articles were read: half an answer
            out.pop()
            break
        row.update(inchikey=ans.inchikey, cas=q.cas or ans.cas, smiles=q.smiles or ans.smiles, note="; ".join(ans.notes))
        for r in rows(ans, keys, temperature_K):
            best = r.best
            row[r.key] = T.shown(best.value, r.prop, 1)
            row[f"{r.key}_error"] = "" if best.error is None else T.shown(best.error, r.prop, 1)
            row[f"{r.key}_source"] = "databases" if best is r.databases else "compilation" if r.prop.elsewhere else (
                "articles, derived" if best.derived else "articles") if best is r.articles else "handbooks"
            for name, e in (("articles", r.articles), ("handbooks", r.handbooks)):
                if e is not None:
                    row[f"{r.key}_{name}"], row[f"{r.key}_n_{name}"] = T.shown(e.value, r.prop, 1), str(len(e.sources))
    if henry is not None:
        henry.close()
    return out, table_columns(keys)


def write_table(path: str | Path, data: Sequence[dict], columns: Sequence[str]) -> Path:
    path = Path(path).expanduser()
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=list(columns), extrasaction="ignore")
        w.writeheader()
        w.writerows({c: r.get(c, "") for c in columns} for r in data)
    return path
