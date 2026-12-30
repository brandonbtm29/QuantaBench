"""The force-field parameters of several molecules, or of one molecule under several force fields, side by side.

**Entries.** An ``Entry`` is one molecule with its parameters: typed here (``type_one``, ``type_many``, with a ``Choice`` of force field and
options) or read from a folder of ``ff build``, an MD run folder or a ``molecule.json`` (``read_entries``). A molecule the force field
refuses is an entry too, with the reason and the groups that are missing in the published tables (``md.ff_census``).

**Comparing.** ``compare`` lines the parameters of several entries up in one table, in one of two ways:

* *by atoms*, when every entry is the same molecule: atoms, bonds, angles, torsions and impropers are matched one by one, whatever each
  force field calls them, and those that have the same parameter in every entry become one row. A molecule read from a folder can have
  its atoms in another order; then they are matched by the bonds between them;
* *by name*, for different molecules: one row per name of a parameter.

A torsion is compared by its energy over the full circle, not by the way it is written: OPLS V1 to V4 and the same torsion as a Fourier
series are equal, and a constant that only shifts the energy does not count. All Fourier terms that a force field lists for one torsion
(GAFF2 has one entry per term) are taken together. When the atoms are matched, a torsion or improper that a force field leaves out is 0.

**Numbers.** Cells hold LAMMPS ``real`` units: Å, e, degrees, kcal/mol. K of a bond or angle is LAMMPS' K, E = K (x - x0)², half the k of
GROMACS files. ``value_text`` writes a cell for people, in kJ/mol unless told otherwise.

**Statuses** (published, transferred, overridden, by analogy, generic, computed) and the grade are ``md.ff_any``'s (``ff_any.stated``), so a grade
here is the one ``ff report`` prints.
"""

from __future__ import annotations

import csv
import functools
import io
import json
import math
import subprocess
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from rdkit import Chem, rdBase

from .. import units as U
from . import ff_any as A
from . import ff_census
from . import forcefield as F
from . import oplsaa_pf as PF
from .forcefield import ForceFieldError, TypedMolecule

KINDS = ("lj", "charge", "bond", "angle", "dihedral", "improper")
KIND_LABELS = {"lj": "Lennard-Jones", "charge": "Charge", "bond": "Bond", "angle": "Angle", "dihedral": "Torsion", "improper": "Improper"}
#: what the numbers of a cell are, by its ``text_kind``
UNITS = {"lj": "sigma Å, epsilon kcal/mol", "charge": "e", "bond": "K kcal/mol/Å², r0 Å; E = K (r - r0)²",
         "angle": "K kcal/mol/rad², theta0 degrees; E = K (theta - theta0)²",
         "opls": "V1 V2 V3 V4 kcal/mol; E = V1/2 (1 + cos phi) + V2/2 (1 - cos 2 phi) + V3/2 (1 + cos 3 phi) + V4/2 (1 - cos 4 phi)",
         "fourier": "K kcal/mol, n, phase degrees, for each term; E = sum of K (1 + cos(n phi - phase))",
         "cvff": "K kcal/mol, d, n; E = K (1 + d cos(n phi))"}
SHOW = ("all", "differ", "shared")
BY = ("auto", "name", "atoms")

#: two values closer than this are the same: Å, e, kcal/mol (epsilon), kcal/mol (a torsion's energy at any angle), degrees, and a share of K
TOL_SIGMA, TOL_CHARGE, TOL_EPSILON, TOL_TORSION, TOL_LENGTH, TOL_ANGLE, TOL_K = 1e-4, 1e-4, 1e-5, 1e-4, 1e-4, 0.01, 1e-3
_FUZZ = 1e-9
_PHI = np.radians(np.arange(0.0, 360.0, 1.0))

#: the JSON files a run folder keeps its molecules in
SETUP_FILES = ("molecule.json", "liquid_setup.json", "bulk_setup.json", "transport_setup.json", "water_slab_setup.json",
               "solvation_setup.json", "water_surface_setup.json")
WHERE = "a folder of ff build, an MD run folder, or a molecule.json"


# ------------------------------------------------------------------------------------------------- entries
@dataclass(frozen=True)
class Choice:
    """How to type a molecule. Every default is ``forcefield.type_molecule``'s."""

    ff: str = ""                       # "": the default force field with its automatic fallback
    charges: str = "auto"              # oplsaa-any
    fccf_torsion: str = "gromacs"
    ether_torsions: str = ""           # "": the molecule's own default
    ligpargen_charges: str = "raw"
    overrides_file: str = ""
    seed: int = 42

    def label(self) -> str:
        """The choice in a few words: "oplsaa-pf, refit2026, overrides fit3.json"; "default" when nothing is set."""
        bits = [self.ff or "default"]
        if self.charges != "auto":
            bits.append(f"{self.charges} charges")
        if self.fccf_torsion != "gromacs":
            bits.append(f"F-C-C-F {self.fccf_torsion}")
        if self.ether_torsions:
            bits.append(self.ether_torsions)
        if self.ligpargen_charges != "raw":
            bits.append(f"{self.ligpargen_charges} charges")
        if self.overrides_file:
            bits.append(f"overrides {Path(self.overrides_file).name}")
        if self.seed != 42:
            bits.append(f"seed {self.seed}")
        return ", ".join(bits)


def _charge_words(tm: TypedMolecule) -> str:
    """Where the charges are from, in a word or two."""
    v = A.stated(tm)
    if (v.options.get("overridden") or {}).get("charges"):
        return "overridden"
    qi = v.options.get("charges") or {}
    if qi.get("status", A.PUBLISHED) != A.COMPUTED:
        return "published"
    label = str(qi.get("label") or "")
    return {"cm5": label.split(" (")[0] or "CM5", "gfn2": "GFN2-xTB", "mmff": "MMFF94"}.get(str(qi.get("scheme")), str(qi.get("scheme") or "computed"))


@dataclass(eq=False)
class Entry:
    """One molecule with its parameters, or with the reason the force field refused it. Two entries are equal only when they are the same object."""

    name: str
    smiles: str
    tm: TypedMolecule | None           # None: refused
    error: str = ""                    # the force field's reason, one line
    origin: str = ""                   # "": typed here; else the folder or file it was read from
    choice: Choice = Choice()          # how it was typed; for one read from a folder what the folder records
    ident: str = ""                    # the caller's id
    groups: list[str] = field(default_factory=list)       # groups the published tables miss, when oplsaa-pf refuses the molecule

    @property
    def forcefield(self) -> str:
        return self.tm.forcefield if self.tm is not None else self.choice.ff

    def _facts(self) -> tuple[str, str, int, int, str]:
        if self.tm is None:
            return "", "", 0, 0, ""
        got = self.__dict__.get("_known")
        if got is None or got[0] is not self.tm:
            v = A.stated(self.tm)
            counts = [n for kind, n in A.summary(v).items() if kind != "charge"]
            total = sum(sum(n.values()) for n in counts)
            got = (self.tm, (*A.grade(v), total - sum(n.get(A.PUBLISHED, 0) for n in counts), total, _charge_words(self.tm)))
            self.__dict__["_known"] = got
        return got[1]

    @property
    def grade(self) -> str:
        """``ff_any.GRADES``; "" when refused."""
        return self._facts()[0]

    @property
    def grade_why(self) -> str:
        return self._facts()[1]

    @property
    def not_published(self) -> int:
        """How many of the Lennard-Jones types (per atom) and bonded terms are not published values, as ``ff_any.grade`` counts them."""
        return self._facts()[2]

    @property
    def scored(self) -> int:
        """All Lennard-Jones types (per atom) and bonded terms."""
        return self._facts()[3]

    @property
    def charges(self) -> str:
        """Where the charges are from: "published", "0.65 x CM5", "AM1-BCC", "overridden" ..."""
        return self._facts()[4]

    @property
    def missing(self) -> list[str]:
        """The ``groups`` that matter here: all of them when the molecule is refused or has values that are not published, none when another force field
        (``oplsaa-any``) has published values for every one."""
        return list(self.groups) if self.groups and (self.tm is None or self.not_published) else []

    @property
    def column(self) -> str:
        """A heading for this entry alone: its name, and what was chosen or where it was read from. ``headings`` makes shorter ones for several."""
        what = Path(self.origin).name if self.origin else "" if self.choice == Choice() else self.choice.label()
        return f"{self.name} ({what})" if what and what != self.name else self.name


def _one_line(text) -> str:
    return " ".join(str(text).split())


def _reason(exc: Exception) -> str:
    """A refusal in one line, without the advice for the command line; for the default force field the reason of the wider one it tried last."""
    text = _one_line(exc)
    text = text.split(f"{F.FALLBACK_FF}, tried next: ", 1)[-1].split(" Try --ff", 1)[0]
    for head in ("OPLS-AA/PF: ", f"{A.KEY}: "):
        text = text.removeprefix(head)
    return text.rstrip(". ") or type(exc).__name__


def read_overrides(path) -> dict | None:
    """An overrides file (``TypedMolecule.apply_overrides``); None without one. ``ValueError`` when it is not one."""
    if not path:
        return None
    p = Path(path).expanduser()
    try:
        data = json.loads(p.read_text(encoding="utf-8"))
    except OSError as exc:
        raise ValueError(f"overrides {p.name}: {exc.strerror or exc}") from exc
    except ValueError as exc:
        raise ValueError(f"overrides {p.name}: not a JSON file ({exc})") from exc
    if not isinstance(data, dict):
        raise ValueError(f"overrides {p.name}: not a JSON object with lj, charges or dihedrals")
    return data


def _flat(smiles: str) -> Chem.Mol:
    """The molecule with hydrogens and every atom at the origin: enough to ask whether the tables have its groups."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ForceFieldError(f"cannot parse SMILES {smiles!r}")
    if len(Chem.GetMolFrags(mol)) != 1:
        raise ForceFieldError("one molecule or ion at a time (the SMILES has several fragments)")
    mol = Chem.AddHs(mol)
    mol.AddConformer(Chem.Conformer(mol.GetNumAtoms()), assignId=True)
    return mol


def _quick(smiles: str, seed: int) -> Chem.Mol:
    """One embedded and relaxed conformer; QuantaBench's conformer search only when that fails."""
    from rdkit.Chem import AllChem

    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if len(Chem.GetMolFrags(mol)) != 1 or AllChem.EmbedMolecule(mol, randomSeed=int(seed)) != 0:
        return F.prepare_molecule(smiles, seed=seed)
    if AllChem.MMFFHasAllMoleculeParams(mol):
        AllChem.MMFFOptimizeMolecule(mol, mmffVariant="MMFF94s")
    return mol


def type_one(smiles: str, name: str = "", choice: Choice = Choice(), ident: str = "", quick: bool = False) -> Entry:
    """Type one molecule or ion as ``choice`` says. A refusal is an entry with ``tm`` None and the reason in ``error``, never an exception.

    ``quick`` leaves out the conformer search, for counting a long list. Types, statuses and the grade are the same. The published tables need no
    geometry, so such an entry has none (every atom at the origin); the other force fields get one conformer, and the lengths and angles of generic terms,
    which are measured in it, can differ a little."""
    smiles = (smiles or "").strip()
    entry = Entry(name or smiles, smiles, None, choice=choice, ident=ident)
    if not smiles:
        entry.error = "no SMILES"
        return entry
    kw = {"ions": True, "charges": choice.charges, "fccf_torsion": choice.fccf_torsion, "ether_torsions": choice.ether_torsions or None,
          "ligpargen_charges": choice.ligpargen_charges, "seed": choice.seed}
    with rdBase.BlockLogs():
        entry.groups = ff_census.missing(smiles)[0]
        try:
            kw["overrides"] = read_overrides(choice.overrides_file)
            flat = _flat(smiles)
            if choice.ff in ("", "oplsaa", "oplsaa-pf"):         # the tables alone decide, so a refusal needs no conformer search
                typed = F.type_molecule(smiles, entry.name, choice.ff or None, mol=flat, **kw)
                if quick:
                    entry.tm = typed
                    return entry
            elif choice.ff == A.KEY:
                A.assign(flat)
            mol = _quick(smiles, choice.seed) if quick else F.prepare_molecule(smiles, seed=choice.seed)
            entry.tm = F.type_molecule(smiles, entry.name, choice.ff or None, mol=mol, **kw)
        except (ValueError, RuntimeError, OSError, subprocess.SubprocessError) as exc:
            entry.error = _reason(exc)
    return entry


def type_many(items: Sequence[tuple[str, str, str]], choice: Choice = Choice(), progress: Callable[[int, int], None] | None = None,
              stop: Callable[[], bool] | None = None, on_entry: Callable[[Entry], None] | None = None, quick: bool = False) -> list[Entry]:
    """``type_one`` for each (ident, name, smiles). ``on_entry`` gets each entry as it is ready, then ``progress(done, total)``; ``stop()``
    is asked before each molecule and ends the list there."""
    out: list[Entry] = []
    for ident, name, smiles in items:
        if stop is not None and stop():
            break
        out.append(type_one(smiles, name, choice, ident, quick))
        if on_entry is not None:
            on_entry(out[-1])
        if progress is not None:
            progress(len(out), len(items))
    return out


def molecules_in(path) -> list[TypedMolecule]:
    """The typed molecules a folder or JSON file holds, in the order they are written; a run folder can hold the same one more than once."""
    path = Path(path)
    files = [path] if path.is_file() else [path / n for n in SETUP_FILES if (path / n).is_file()] or sorted(path.glob("*_setup.json"))
    out = []
    for f in files:
        data = json.loads(f.read_text(encoding="utf-8"))

        def walk(x) -> None:
            if isinstance(x, dict):
                if {"atom_types", "lj_types", "charges", "elements"} <= set(x):
                    out.append(TypedMolecule.from_dict({k: v for k, v in x.items() if k in TypedMolecule.__dataclass_fields__}))
                    return
                for v in x.values():
                    walk(v)
            elif isinstance(x, list):
                for v in x:
                    walk(v)

        walk(data)
    return out


def _model_key(tm: TypedMolecule) -> str:
    """The same for two copies of one typed molecule, whatever file they are in and whatever conformer they have."""
    d = tm.to_dict()
    return json.dumps({k: d[k] for k in ("name", "smiles", "forcefield", "elements", "atom_types", "lj_types", "bonds", "angles", "dihedrals", "impropers",
                                         "bond_types", "angle_types", "dihedral_types", "improper_types")}
                      | {"charges": [round(q, 6) for q in d["charges"]]}, sort_keys=True)


def recorded_choice(tm: TypedMolecule) -> Choice:
    """The force field and options a stored molecule was typed with, so that typing its SMILES with them gives the same model again. Overrides are values,
    not a file, and are left out. The default ``Choice`` for a water model."""
    if tm.forcefield not in F.BACKENDS:
        return Choice()
    o = tm.options or {}
    q = o.get("charges") or {}
    asked = str(q.get("requested") or "auto")                             # has the scale of cm5x1.2, which the scheme does not
    charges = asked if asked != "auto" else str(q.get("scheme") or "auto")
    averaged = (o.get("ligpargen") or {}).get("charges_averaged")
    return Choice(ff=tm.forcefield, charges=charges if tm.forcefield == A.KEY else "auto", fccf_torsion=str(o.get("fccf_torsion") or "gromacs"),
                  ether_torsions=F.recorded_ether_torsions(tm), ligpargen_charges="symmetric" if averaged else "raw")


def read_entries(path) -> list[Entry]:
    """The molecules of a folder of ``ff build``, an MD run folder (a mixture has several) or a ``molecule.json``, each once. A folder that
    holds none itself is searched one level down, so a folder of builds or runs gives them all; one of those that cannot be read is an entry with
    ``tm`` None and the reason, after the others. ``ValueError`` with the reason when nothing is there."""
    p = Path(path).expanduser()
    if not p.exists():
        raise ValueError(f"{p}: no such file or folder")

    def read(where: Path) -> list[Entry]:
        try:
            found = molecules_in(where)
        except (OSError, ValueError, TypeError, KeyError, AttributeError) as exc:
            raise ValueError(f"{where}: cannot be read as typed molecules ({type(exc).__name__}: {_one_line(exc)})") from exc
        seen, out = set(), []
        for tm in found:
            key = _model_key(tm)
            if key not in seen:
                seen.add(key)
                groups = ff_census.missing(tm.smiles)[0] if tm.forcefield in F.BACKENDS and tm.smiles else []      # not for a water model
                out.append(Entry(tm.name or tm.smiles, tm.smiles, tm, origin=str(where), choice=recorded_choice(tm), groups=groups))
        return out

    out = read(p)
    if not out and p.is_dir():
        bad = []
        for d in sorted(x for x in p.iterdir() if x.is_dir()):
            try:
                out += read(d)
            except ValueError as exc:                                     # a run that was cut off, or is still being synced
                bad.append(Entry(d.name, "", None, error=_one_line(exc), origin=str(d)))
        if bad and not out:
            raise ValueError(bad[0].error)
        out += bad
    if not out:
        raise ValueError(f"{p}: no typed molecule found ({WHERE})")
    return out


# ------------------------------------------------------------------------------------------------ headings
def _traits(e: Entry) -> list[str]:
    """What can tell two entries of one name apart, the most telling first; "" for what does not apply."""
    c, tm = e.choice, e.tm
    ether = F.recorded_ether_torsions(tm) if tm is not None else c.ether_torsions
    fccf = str((tm.options or {}).get("fccf_torsion") or "") if tm is not None and (tm.options or {}).get("fccf_dihedrals") else ""
    over = f"overrides {Path(c.overrides_file).name}" if c.overrides_file else "overrides" if tm is not None and tm.overrides else "no overrides"
    return [e.forcefield or "default", ether, f"F-C-C-F {fccf}" if fccf else "", over, f"{e.charges} charges" if tm is not None else "",
            Path(e.origin).name if e.origin else f"charges {c.charges}", f"seed {c.seed}" if c.seed != 42 else "", str(Path(e.origin).parent.name) if e.origin else "", e.ident]


def split_headings(entries: Sequence[Entry]) -> list[tuple[str, str]]:
    """(name, what sets it apart from the others of that name, "" when nothing has to)."""
    out: list[tuple[str, str]] = [("", "")] * len(entries)
    by_name: dict[str, list[int]] = {}
    for i, e in enumerate(entries):
        by_name.setdefault(e.name, []).append(i)
    for name, idx in by_name.items():
        traits = {i: _traits(entries[i]) for i in idx}
        used: list[int] = []
        for k in range(len(traits[idx[0]])):
            before = {tuple(traits[i][u] for u in used) for i in idx}
            if len(before) == len(idx):
                break
            if len({tuple(traits[i][u] for u in (*used, k)) for i in idx}) > len(before):      # this one tells some of them apart
                used.append(k)
        seen: dict[str, int] = {}
        for i in idx:
            what = ", ".join(x for x in (traits[i][u] for u in used) if x)
            seen[what] = n = seen.get(what, 0) + 1
            out[i] = (name, f"{what}, no. {n}" if what and n > 1 else f"no. {n}" if n > 1 else what)
    return out


def headings(entries: Sequence[Entry]) -> list[str]:
    """A short heading for each entry, all different: the name alone where the names differ, and in brackets what else differs where they do not
    (force field, torsion set, charges, overrides, folder)."""
    out: list[str] = []
    for name, what in split_headings(entries):
        h, n = f"{name} ({what})" if what else name, 1
        while h in out:                                                   # a molecule whose own name looks like another's heading
            n += 1
            h = f"{name} ({what + ', ' if what else ''}no. {n})"
        out.append(h)
    return out


# --------------------------------------------------------------------------------------------- cells and rows
@dataclass(frozen=True)
class Cell:
    """One parameter in one entry."""

    values: tuple[float, ...]                    # stored units (``UNITS``)
    text_kind: str                               # "lj", "charge", "bond", "angle", "opls", "fourier", "cvff", or the LAMMPS style of another form
    status: str                                  # ``ff_any.STATUSES``; "" for a torsion the force field leaves out
    source: str
    count: int                                   # how many atoms or terms of this entry use it
    label: str                                   # the parameter's name in this entry
    atoms: tuple[tuple[int, ...], ...] = ()      # those atoms or terms, 0-based, in this entry's own atom order


@dataclass(frozen=True)
class Row:
    kind: str
    name: str
    cells: tuple[Cell | None, ...]
    differs: bool = False                        # two present cells disagree, or one is missing

    @property
    def missing(self) -> bool:
        """Whether an entry has no such parameter."""
        return any(c is None for c in self.cells)


@dataclass(frozen=True)
class Comparison:
    by: str                                      # "name" or "atoms"
    headings: list[str]
    rows: list[Row]
    note: str                                    # how the rows were lined up, and a rule of the force fields that differs


@dataclass
class _Use:
    """One parameter of a molecule with every atom or term that has it."""

    kind: str
    label: str
    values: tuple[float, ...]
    text_kind: str
    status: str
    source: str
    atoms: list[tuple[int, ...]]

    def cell(self, atoms: Iterable[tuple[int, ...]] | None = None) -> Cell:
        at = tuple(self.atoms if atoms is None else atoms)
        return Cell(self.values, self.text_kind, self.status, self.source, len(at), self.label, at)


def _forward(t: tuple[int, ...]) -> tuple[int, ...]:
    """A bond, angle or torsion read from the end with the smaller number (i-j-k-l and l-k-j-i are one torsion)."""
    return min(t, t[::-1])


def _worst(statuses: Iterable[str]) -> str:
    return max(statuses, key=lambda s: A.STATUSES.index(s) if s in A.STATUSES else -1, default=A.PUBLISHED)


def _fourier_as_opls(terms: Sequence[tuple[float, float, float]]) -> tuple[float, ...] | None:
    """V1..V4 of a Fourier series that ``oplsaa_pf.opls_to_fourier`` could have written; None for any other."""
    v = [0.0] * 4
    for k, n, d in terms:
        if k == 0.0:
            continue
        i = int(n) - 1
        if n != int(n) or not 0 <= i < 4 or v[i] or abs(d - (0.0 if i % 2 == 0 else 180.0)) > 1e-6:
            return None
        v[i] = 2.0 * k
    return tuple(v)


def _torsion(tm: TypedMolecule, labels: Sequence[str]) -> tuple[tuple[float, ...], str]:
    """(values, text kind) of all the terms one torsion has. An OPLS-AA torsion that LAMMPS gets as a Fourier series, because another torsion of the
    molecule needs one, is given back as the V1 to V4 it is."""
    found = [tm.dihedral_types[x] for x in labels]
    styles = {t.style for t in found}
    if styles == {"opls"} and len(found) == 1:
        return tuple(float(c) for c in found[0].coeffs), "opls"
    if not styles <= {"opls", "fourier"}:
        return tuple(float(c) for t in found for c in t.coeffs), "+".join(sorted(styles))
    terms = []
    for t in found:
        c = [float(x) for x in (PF.opls_to_fourier(tuple(t.coeffs)) if t.style == "opls" else t.coeffs)]
        terms += [(c[i], c[i + 1], c[i + 2]) for i in range(0, len(c) - 2, 3)]
    if tm.forcefield in (*F.OPLS_BACKENDS, *F.LIGPARGEN_FFS) and (v := _fourier_as_opls(terms)) is not None:
        return v, "opls"
    return tuple(x for t in sorted(terms, key=lambda t: (t[1], t[2])) for x in t), "fourier"


def _plain(label: str) -> str:
    """A bonded type's name without the numbers some force fields add to it (GAFF2 ``c3-f:363.8:1.3497``, OpenFF ``b84:2``)."""
    return label.split(":")[0]


def _uses(tm: TypedMolecule) -> list[_Use]:
    """Every parameter the molecule uses, in the order of ``ff_any.provenance``; the terms of one torsion together."""
    v = A.stated(tm)
    over = set((v.options.get("overridden") or {}).get("lj", ()))
    status = [A.OVERRIDDEN if t in over else s for t, s in zip(v.atom_types, v.options.get("atom_status") or [A.PUBLISHED] * v.n_atoms)]
    found = A.provenance(v)
    out: list[_Use] = []
    for r in found:
        if r["kind"] == "lj":
            t = v.lj_types[r["name"]]
            at = [(i,) for i, x in enumerate(v.atom_types) if x == r["name"] and status[i] == r["status"]]
            out.append(_Use("lj", r["name"], (float(t.sigma), float(t.epsilon)), "lj", r["status"], r["source"], at))
        elif r["kind"] == "charge":
            hit = [i for i, (x, q) in enumerate(zip(v.atom_types, v.charges)) if x == r["name"] and round(float(q), 4) == r["value"]]
            out.append(_Use("charge", r["name"], (float(np.mean([v.charges[i] for i in hit])),), "charge", r["status"], r["source"], [(i,) for i in hit]))
    said = {(r["kind"], r["name"]): r for r in found}
    for kind, terms, types in (("bond", v.bonds, v.bond_types), ("angle", v.angles, v.angle_types),
                               ("dihedral", v.dihedrals, v.dihedral_types), ("improper", v.impropers, v.improper_types)):
        place = {label: i for i, label in enumerate(types)}
        of_term: dict = {}                                                # one bond, angle, torsion or improper -> its atoms, the labels it has
        for *at, label in terms:
            t = tuple(int(i) for i in at)
            key = frozenset(t) if kind == "improper" else _forward(t)
            of_term.setdefault(key, (t if kind == "improper" else key, []))[1].append(label)
        groups: dict[tuple[str, ...], list[tuple[int, ...]]] = {}
        for at, labels in of_term.values():
            groups.setdefault(tuple(sorted(labels, key=lambda x: place[x])), []).append(at)
        made = []
        for labels in sorted(groups, key=lambda x: [place[y] for y in x]):
            if kind == "dihedral":
                values, form = _torsion(v, labels)
            else:
                values = tuple(float(c) for x in labels for c in types[x].coeffs)
                style = "+".join(sorted({types[x].style for x in labels}))
                form = kind if style == "harmonic" and len(labels) == 1 else style
            made.append((labels, _Use(kind, " + ".join(dict.fromkeys(_plain(x) for x in labels)), values, form,
                                      _worst(said[kind, x]["status"] for x in labels), "; ".join(dict.fromkeys(said[kind, x]["source"] for x in labels)),
                                      groups[labels])))
        numbers: dict[str, set] = {}
        for _labels, u in made:
            numbers.setdefault(u.label, set()).add((u.values, u.status))
        merged: dict[str, _Use] = {}
        for labels, u in made:
            if len(numbers[u.label]) > 1:                                 # one name with several values: the force field's full labels tell them apart
                u.label = " + ".join(labels)
            if u.label in merged:
                merged[u.label].atoms += u.atoms
            else:
                merged[u.label] = u
        out += merged.values()
    return [u for u in out if u.atoms]


# ---------------------------------------------------------------------------------------------- the same or not
def _near(a: float, b: float, tol: float) -> bool:
    return abs(a - b) <= tol + _FUZZ


def _near_k(a: float, b: float) -> bool:
    return abs(a - b) <= TOL_K * max(abs(a), abs(b)) + _FUZZ


def torsion_energy(cell: Cell, phi: np.ndarray) -> np.ndarray:
    """The energy (kcal/mol) of a torsion or improper cell at the angles ``phi`` (radians), as its style defines it."""
    v, e = cell.values, np.zeros_like(phi, dtype=float)
    if cell.text_kind == "opls":
        for n, x in enumerate(v, start=1):
            e += x / 2.0 * (1.0 + (1.0 if n % 2 else -1.0) * np.cos(n * phi))
    elif cell.text_kind in ("fourier", "cvff"):
        for k, a, b in zip(v[::3], v[1::3], v[2::3]):
            e += k * (1.0 + np.cos(a * phi - math.radians(b))) if cell.text_kind == "fourier" else k * (1.0 + a * np.cos(b * phi))
    else:
        raise ValueError(f"no energy for the style {cell.text_kind!r}")
    return e


def same_value(kind: str, a: Cell, b: Cell) -> bool:
    """Whether two cells of one kind are the same parameter, within the tolerances of this module."""
    x, y = a.values, b.values
    if kind == "charge":                                                  # by type, an entry can have several
        return all(any(_near(p, q, TOL_CHARGE) for q in y) for p in x) and all(any(_near(p, q, TOL_CHARGE) for p in x) for q in y)
    if kind in ("dihedral", "improper") and {a.text_kind, b.text_kind} <= {"opls", "fourier", "cvff"}:
        d = torsion_energy(a, _PHI) - torsion_energy(b, _PHI)
        return float(np.abs(d - d.mean()).max()) <= TOL_TORSION + _FUZZ   # a constant exerts no force
    if a.text_kind != b.text_kind or len(x) != len(y):
        return False
    if kind == "lj":
        return _near(x[1], y[1], TOL_EPSILON) and (_near(x[0], y[0], TOL_SIGMA) or max(x[1], y[1]) < TOL_EPSILON)
    if a.text_kind in ("bond", "angle"):
        return _near_k(x[0], y[0]) and _near(x[1], y[1], TOL_LENGTH if kind == "bond" else TOL_ANGLE)
    return all(_near_k(p, q) for p, q in zip(x, y))


def _row(kind: str, name: str, cells: Sequence[Cell | None]) -> Row:
    there = [c for c in cells if c is not None]
    return Row(kind, name, tuple(cells), len(there) < len(cells) or any(not same_value(kind, there[0], c) for c in there[1:]))


# ------------------------------------------------------------------------------------------------ one molecule
def _graph(tm: TypedMolecule, marks: Sequence | None = None, known: dict | None = None) -> Chem.Mol:
    """The atoms and bonds of ``tm`` for a graph match; ``marks`` (one per atom) have to match as well."""
    m = Chem.RWMol()
    for i, el in enumerate(tm.elements):
        a = Chem.Atom(0 if el == "M" else el)                             # M: the charge site of a four-site water
        a.SetNoImplicit(True)
        if marks is not None and known is not None:
            a.SetIsotope(known.setdefault(marks[i], len(known) + 1))
        m.AddAtom(a)
    for i, j, *_ in tm.bonds:
        m.AddBond(int(i), int(j), Chem.BondType.SINGLE)
    return m.GetMol()


def bond_graph(tm: TypedMolecule) -> Chem.Mol:
    """The atoms and bonds of ``tm`` in its own numbering as an RDKit molecule, every bond single and without coordinates: enough to draw it when its
    SMILES cannot be read."""
    return _graph(tm)


def _bond_set(tm: TypedMolecule) -> set[tuple[int, int]]:
    return {(min(i, j), max(i, j)) for i, j, *_ in tm.bonds}


def match_atoms(ref: TypedMolecule, tm: TypedMolecule) -> list[int] | None:
    """The atom of ``ref`` that each atom of ``tm`` is, by elements and bonds; None when they are not the same molecule.

    The same numbering is kept when it fits. Otherwise atoms that are equivalent by their bonds could be matched in several ways, so a match in which
    types and charges agree too is tried first: two copies of one model then show no difference that is only a matter of numbering."""
    if len(ref.elements) != len(tm.elements) or sorted(ref.elements) != sorted(tm.elements) or len(ref.bonds) != len(tm.bonds):
        return None
    if list(ref.elements) == list(tm.elements) and _bond_set(ref) == _bond_set(tm):
        return list(range(tm.n_atoms))
    with rdBase.BlockLogs():
        for places in (4, 3, None):
            known: dict = {}
            marks = [None if places is None else [(t, round(float(q), places)) for t, q in zip(x.atom_types, x.charges)] for x in (tm, ref)]
            hit = _graph(tm, marks[0], known).GetSubstructMatch(_graph(ref, marks[1], known))         # ref atom -> tm atom
            if len(hit) == tm.n_atoms:
                back = [0] * tm.n_atoms
                for i, j in enumerate(hit):
                    back[j] = i
                return back
    return None


def _typed(entries: Sequence[Entry]) -> list[Entry]:
    return [e for e in entries if e.tm is not None]


def same_molecule(entries: Sequence[Entry]) -> bool:
    """Whether all typed entries are one molecule: the same atoms with the same bonds between them (stereo and bond orders do not count). False when none is typed."""
    tms = [e.tm for e in _typed(entries)]
    return bool(tms) and all(match_atoms(tms[0], tm) is not None for tm in tms[1:])


# ---------------------------------------------------------------------------------------------- lining them up
_CLASSES = {"bond": 2, "angle": 3, "dihedral": 4}


def _either_way(kind: str, label: str) -> str:
    """``label`` with its atom classes read from the end that sorts first, so that CT-OS and OS-CT are one name."""
    words = label.split(" ")
    hit = [i for i, w in enumerate(words) if len(w.split("-")) == _CLASSES.get(kind, 0)]
    if len(hit) == 1:
        parts = words[hit[0]].split("-")
        words[hit[0]] = "-".join(min(parts, parts[::-1]))
    return " ".join(words)


def _together(kind: str, uses: list[_Use]) -> Cell:
    """One cell for the uses of one name in one entry: a type with several charges, or typed exactly on some atoms and by analogy on others."""
    values = tuple(sorted({u.values[0] for u in uses})) if kind == "charge" else uses[0].values
    status = _worst(u.status for u in uses)
    atoms = tuple(sorted(a for u in uses for a in u.atoms)) if len(uses) > 1 else tuple(uses[0].atoms)
    return Cell(values, uses[0].text_kind, status, next(u.source for u in uses if u.status == status), len(atoms), uses[0].label, atoms)


def _by_name(all_uses: list[list[_Use]]) -> list[Row]:
    names: dict[tuple[str, str], str] = {}
    columns: list[dict[tuple[str, str], list[_Use]]] = []
    for uses in all_uses:
        col: dict[tuple[str, str], list[_Use]] = {}
        for u in uses:
            name = u.label.removesuffix(" ~")                             # a term typed by analogy is the same term: its status says how it was typed
            key = (u.kind, _either_way(u.kind, name))
            if key in col and u.kind not in ("lj", "charge") and col[key][0].values != u.values:       # one name, maybe read backwards, with other numbers
                name = u.label
                key = (u.kind, name + " ")
            col.setdefault(key, []).append(u)
            names.setdefault(key, name)
        columns.append(col)
    rows = [_row(key[0], name, [_together(key[0], col[key]) if key in col else None for col in columns]) for key, name in names.items()]
    return sorted(rows, key=lambda r: KINDS.index(r.kind))


def _zero(kind: str, atoms: Iterable[tuple[int, ...]]) -> Cell:
    at = tuple(atoms)
    form, values = ("opls", (0.0, 0.0, 0.0, 0.0)) if kind == "dihedral" else ("cvff", (0.0, -1.0, 2.0))
    return Cell(values, form, "", "this force field has no term for these atoms, so its value is 0", len(at), "", at)


def _by_atoms(tms: list[TypedMolecule], all_uses: list[list[_Use]], maps: list[list[int]]) -> list[Row]:
    ref = tms[0]
    where: dict[tuple[str, object], list[tuple[_Use, tuple[int, ...]] | None]] = {}
    shown: dict[tuple[str, object], tuple[int, ...]] = {}                  # the instance in the first column's numbers, for the row's name
    for c, (uses, to_ref) in enumerate(zip(all_uses, maps)):
        for u in uses:
            for at in u.atoms:
                there = tuple(to_ref[i] for i in at)
                if u.kind != "improper" and there != _forward(there):
                    there, at = there[::-1], at[::-1]
                key = (u.kind, frozenset(there) if u.kind == "improper" else there)
                where.setdefault(key, [None] * len(tms))[c] = (u, at)
                shown.setdefault(key, there)
    back = [{r: i for i, r in enumerate(m)} for m in maps]
    groups: dict[tuple, list] = {}
    for key in sorted(where, key=lambda k: (KINDS.index(k[0]), shown[k])):
        groups.setdefault((key[0], *(None if x is None else id(x[0]) for x in where[key])), []).append(key)
    rows = []
    for (kind, *_ids), keys in groups.items():
        cells: list[Cell | None] = []
        for c in range(len(tms)):
            first = where[keys[0]][c]
            if first is not None:
                cells.append(first[0].cell(where[k][c][1] for k in keys))  # type: ignore[index]
            else:
                cells.append(_zero(kind, [tuple(back[c][i] for i in shown[k]) for k in keys]) if kind in ("dihedral", "improper") else None)
        at = shown[keys[0]]
        more = f" and {len(keys) - 1} more" if len(keys) > 1 else ""
        rows.append(_row(kind, f"{'-'.join(ref.elements[i] for i in at)} ({'-'.join(map(str, at))}{more})", cells))
    return rows


def _rules_differ(tms: Sequence[TypedMolecule]) -> str:
    """A sentence on the rules between atoms that differ between the columns, "" when they are the same: they change the model as much as a parameter does."""
    bits = []
    if len({tm.mixing for tm in tms}) > 1:
        bits.append("the mixing rule (" + " / ".join(tm.mixing for tm in tms) + ")")
    for what, scale in (("Lennard-Jones", [tm.special_lj[2] for tm in tms]), ("Coulomb", [tm.special_coul[2] for tm in tms])):
        if max(scale) - min(scale) > 1e-3:
            bits.append(f"the 1-4 {what} factor (" + " / ".join(f"{x:.3g}" for x in scale) + ")")
    return f" The columns also differ in {' and '.join(bits)}, which no row shows." if bits else ""


def compare(entries: Sequence[Entry], by: str = "auto") -> Comparison:
    """The parameters of the typed entries in one table; refused ones are left out. ``by``: "atoms" (one molecule), "name", or "auto", which takes
    atoms for one molecule and names otherwise."""
    if by not in BY:
        raise ValueError(f"by {by!r}: choose {', '.join(BY)}")
    use = _typed(entries)
    if not use:
        return Comparison("name", [], [], "There is nothing to compare: no molecule was typed.")
    tms = [e.tm for e in use]
    maps = [match_atoms(tms[0], tm) for tm in tms] if by != "name" else []
    heads, all_uses = headings(use), [_uses(tm) for tm in tms]
    if by != "name" and all(m is not None for m in maps):
        note = "Each row is one parameter with the atoms that have it." if len(use) == 1 else "The columns are one molecule, so the rows are matched atom by atom."
        if any(m != list(range(len(m))) for m in maps):
            note = ("The columns are one molecule with its atoms in a different order, so the atoms are matched by the bonds between them; "
                    "the atom numbers are those of the first column.")
        return Comparison("atoms", heads, _by_atoms(tms, all_uses, maps), note + _rules_differ(tms))
    note = ("These are different molecules, so the rows are matched by the parameters' names, not by atoms." if by != "name" else
            "The rows are matched by the parameters' names.")
    if len({"opls" if tm.forcefield in F.OPLS_BACKENDS else tm.forcefield for tm in tms}) > 1:
        note += " Two force fields can use one name for different things."
    return Comparison("name", heads, _by_name(all_uses), note + _rules_differ(tms))


def parameters(entry: Entry) -> list[Row]:
    """The parameters of one entry as rows with one cell, in the order of ``ff_any.provenance``, each with every atom or term that uses it. A type
    with several charges has a row for each. Empty for a refused molecule."""
    return [Row(u.kind, u.label, (u.cell(),)) for u in _uses(entry.tm)] if entry.tm is not None else []


def select(c: Comparison, show: str = "all", kinds: Sequence[str] | None = None, find: str = "") -> list[Row]:
    """The rows to show: ``all``, those that ``differ``, or those ``shared`` by every column; of some ``kinds`` only; with every word of ``find`` in the
    name, a label, a status or a source (capitals do not matter)."""
    if show not in SHOW:
        raise ValueError(f"show {show!r}: choose {', '.join(SHOW)}")
    words = find.casefold().split()
    out = []
    for r in c.rows:
        if (kinds and r.kind not in kinds) or (show == "differ" and not r.differs) or (show == "shared" and r.missing):
            continue
        text = " ".join([KIND_LABELS[r.kind], r.name, *(f"{x.label} {x.status} {x.source}" for x in r.cells if x is not None)]).casefold() if words else ""
        if all(w in text for w in words):
            out.append(r)
    return out


# ------------------------------------------------------------------------------------------------------ text
#: decimals of (epsilon, K of a bond or angle, a torsion's V or K) in each unit
_PLACES = {U.KJ: (3, 0, 2), U.KCAL: (4, 1, 3)}


def _num(x: float, places: int) -> str:
    """``x`` with ``places`` decimals, more when it would read as zero, and "0" for zero (and for the 0.00001 that a converted Ryckaert-Bellemans
    series can leave)."""
    if abs(x) < 5e-5:
        return "0"
    while places < 7 and float(f"{x:.{places}f}") == 0:
        places += 1
    if places > 2 and abs(x) < 10.0 ** (1 - places):                       # at least two digits of a small number
        places += 1
    return f"{x:.{places}f}"


def _degrees(x: float, places: int) -> str:
    return f"{x:.0f}" if abs(x - round(x)) < 0.05 and places == 0 else f"{x:.{max(places, 1)}f}"


def value_text(cell: Cell | None, energy: str = U.KJ, unit: bool = True, extra: int = 0) -> str:
    """A cell for people: "σ 2.950 Å, ε 0.222 kJ/mol", "-0.1200 e", "K 1121 kJ/mol/Å², r0 1.529 Å", "V1 6.98, V2 0.30, V3 -3.81, V4 0 kJ/mol". ``energy``
    is the unit (``units.UNITS``), ``unit=False`` leaves the units out (for a table that names them once), ``extra`` adds decimals. "" for a missing cell."""
    if cell is None:
        return ""
    energy = U.normalize(energy)
    f = U.factor(U.KCAL, energy)
    p_eps, p_k, p_v = (n + extra for n in _PLACES.get(energy) or [U.resolution_decimals(n, U.KCAL, energy) for n in _PLACES[U.KCAL]])
    v, kind = cell.values, cell.text_kind

    def u(text: str) -> str:
        return f" {text}" if unit else ""

    if kind == "lj":
        return f"σ {_num(v[0], 3 + extra)}{u('Å')}, ε {_num(v[1] * f, p_eps)}{u(energy)}"
    if kind == "charge":
        if not v:
            return "set per molecule"
        if len(v) == 1:
            text = f"{v[0]:.{4 + extra}f}"
            return f"{text if float(text) else text.lstrip('-')}{u('e')}"
        lo, hi = min(v), max(v)
        places = (3 if hi - lo >= 0.01 else 4 if hi - lo >= 0.001 else 5) + extra
        return f"{lo:.{places}f} to {hi:.{places}f}{u('e')} ({len(v)} values)"
    if kind == "bond":
        return f"K {_num(v[0] * f, p_k)}{u(f'{energy}/Å²')}, r0 {_num(v[1], 3 + extra)}{u('Å')}"
    if kind == "angle":
        return f"K {_num(v[0] * f, p_k)}{u(f'{energy}/rad²')}, θ0 {v[1]:.{1 + extra}f}°"
    if kind == "opls":
        return ", ".join(f"V{n} {_num(x * f, p_v)}" for n, x in enumerate(v, start=1)) + u(energy) if any(v) else "0"
    if kind == "fourier":
        terms = [f"K {_num(k * f, p_v)} (n {n:g}, {_degrees(d, extra)}°)" for k, n, d in zip(v[::3], v[1::3], v[2::3]) if abs(k * f) >= 5e-5]
        return ", ".join(terms) + u(energy) if terms else "0"
    if kind == "cvff":
        found: dict[tuple[float, ...], int] = {}
        for t in zip(v[::3], v[1::3], v[2::3]):
            if t[0]:
                found[t] = found.get(t, 0) + 1
        terms = [f"K {_num(k * f, p_v)}{u(energy)}, d {d:g}, n {n:g}" + (f" (x{m}, in {m} atom orders)" if m > 1 else "") for (k, d, n), m in found.items()]
        return "; ".join(terms) or "0"
    return f"{kind} {' '.join(f'{x:g}' for x in v)}"


def row_texts(row: Row, energy: str = U.KJ, unit: bool = True) -> list[str]:
    """``value_text`` of every cell of a row, with as many decimals as it takes for two that differ to read differently. "" for a missing cell."""
    base = [value_text(c, energy, unit) for c in row.cells]
    if row.differs:
        pairs = [(i, j) for i, a in enumerate(row.cells) for j, b in enumerate(row.cells) if i < j and a is not None and b is not None and base[i] == base[j]
                 and not same_value(row.kind, a, b)]
        for extra in range(1, 6):
            if not pairs:
                break
            base = [value_text(c, energy, unit, extra) for c in row.cells]
            pairs = [(i, j) for i, j in pairs if base[i] == base[j]]
    return base


def what(row: Row) -> str:
    """What the tables call the atom type of a Lennard-Jones or charge row ("alkane CH3" for opls_135), read from its source; "" when no source says it."""
    for x in row.cells:
        _, _, rest = (x.source if x is not None and row.kind in ("lj", "charge") else "").partition(f"{x.label if x is not None else ''} (")
        if "): " in rest:
            return rest.split("): ", 1)[0]
    return ""


def rows_to_csv(c: Comparison, rows: Sequence[Row], energy: str = U.KJ) -> str:
    """``rows`` of ``c`` as CSV text: the values of every column first, then what each is called there, its status, how often it is used and its source."""
    fh = io.StringIO()
    w = csv.writer(fh, lineterminator="\n")
    details = [("name", lambda x: x.label), ("status", lambda x: x.status), ("used", lambda x: x.count), ("source", lambda x: x.source)]
    details = details if c.by == "atoms" else details[1:]
    w.writerow(["kind", "parameter", "differs", *c.headings, *(f"{h}: {d}" for h in c.headings for d, _get in details)])
    for r in rows:
        w.writerow([KIND_LABELS[r.kind], r.name, "yes" if r.differs else "no", *row_texts(r, energy),
                    *("" if x is None else get(x) for x in r.cells for _d, get in details)])
    return fh.getvalue()


def coverage_csv(entries: Sequence[Entry]) -> str:
    """The entries as CSV text, a line for each: force field, grade, how many values are not published, charges, missing groups, and the reason of a
    refusal (``ff coverage -o``, the window's Molecules table)."""
    fh = io.StringIO()
    w = csv.writer(fh, lineterminator="\n")
    w.writerow(["id", "name", "smiles", "forcefield", "options", "grade", "not_published", "of", "charges", "missing_groups", "refused_because", "read_from",
                "grade_why"])
    for e in entries:
        typed = e.tm is not None
        w.writerow([e.ident, e.name, e.smiles, e.forcefield if typed else "", "" if e.origin else e.choice.label(), e.grade or "refused", *([e.not_published, e.scored]
                    if typed else ["", ""]), e.charges, "; ".join(e.missing), e.error, e.origin, e.grade_why])
    return fh.getvalue()


def entry_json(e: Entry) -> dict:
    """An entry as data, without its parameters (``to_json`` has those)."""
    return {"id": e.ident, "name": e.name, "smiles": e.smiles, "typed": e.tm is not None, "forcefield": e.forcefield if e.tm is not None else "",
            "options": "" if e.origin else e.choice.label(), "read_from": e.origin, "grade": e.grade, "grade_why": e.grade_why, "not_published": e.not_published,
            "scored": e.scored, "charges": e.charges, "missing_groups": e.missing, "error": e.error}


def _md(text: str) -> str:
    return text.replace("|", "/").replace("\n", " ")


def rows_to_markdown(c: Comparison, rows: Sequence[Row], energy: str = U.KJ) -> str:
    """``rows`` of ``c`` as a Markdown table with the note above it."""
    out = [c.note, "", "| Kind | Parameter | " + " | ".join(_md(h) for h in c.headings) + " | Differs |", "|---" * (len(c.headings) + 3) + "|"]
    for r in rows:
        out.append(f"| {KIND_LABELS[r.kind]} | {_md(r.name)} | " + " | ".join(_md(t) or "none" for t in row_texts(r, energy)) + f" | {'yes' if r.differs else 'no'} |")
    out += ["", "K of a bond or angle is LAMMPS' K, E = K (x - x0)², half the k of GROMACS files."]
    return "\n".join(out) + "\n"


def cell_json(cell: Cell | None) -> dict | None:
    if cell is None:
        return None
    return {"label": cell.label, "values": list(cell.values), "form": cell.text_kind, "status": cell.status, "source": cell.source, "count": cell.count,
            "atoms": [list(a) for a in cell.atoms]}


def to_json(c: Comparison, rows: Sequence[Row]) -> dict:
    """``rows`` of ``c`` as data: numbers in stored units, which ``units`` names for each form."""
    forms = {x.text_kind for r in rows for x in r.cells if x is not None}
    return {"by": c.by, "note": c.note, "columns": list(c.headings), "units": {k: v for k, v in UNITS.items() if k in forms},
            "rows": [{"kind": r.kind, "name": r.name, "differs": r.differs, "cells": [cell_json(x) for x in r.cells]} for r in rows]}


@functools.cache
def _kind_words() -> dict[str, str]:
    return {**{k: k for k in KINDS}, **{v.casefold(): k for k, v in KIND_LABELS.items()}, "torsion": "dihedral", "torsions": "dihedral", "charges": "charge"}


def kind_of(text: str) -> str:
    """A kind as people write it ("torsion", "Lennard-Jones") -> its key; ``ValueError`` for anything else."""
    got = _kind_words().get(str(text).casefold())
    if got is None:
        raise ValueError(f"kind {text!r}: choose {', '.join('torsion' if k == 'dihedral' else k for k in KINDS)}")
    return got
