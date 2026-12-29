"""The force fields QuantaBench offers, and the published values of those it holds tables of.

``force_fields`` describes every backend of ``md.forcefield``: what it covers, where its charges come from, and what is known about the
liquids it was tried on. The last one repeats docs/FORCEFIELDS.md and docs/METHODS.md and claims no more than they do.

``table`` lists the values themselves, for ``oplsaa``, ``oplsaa-pf`` and ``oplsaa-any``: every Lennard-Jones type, charge, bond, angle, torsion
and improper in the tables a molecule is typed from, with its source. Names, numbers and sources are the ones a typed molecule carries, made by the
same conversions, so a row here can be found again in ``ff build``'s report and the other way round. OpenFF, GAFF2 and LigParGen are programs of
other people that QuantaBench runs, so there is no table of theirs here. The general OPLS-AA table behind ``oplsaa-any`` is foyer's file,
which is on this computer once that force field or ``ff table`` fetched it (``md.ff_table``).

``find`` searches a table by words: a type's name, what it is in a chemist's words, or its source.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Iterable, Iterator, Sequence
from dataclasses import dataclass

from . import ff_any as A
from . import ff_table
from . import forcefield as F
from . import oplsaa as O
from . import oplsaa_pf as PF
from .ff_compare import KINDS, Cell

KJ = O.KJ_PER_KCAL
#: the force fields ``table`` can list
WITH_TABLE = ("oplsaa", "oplsaa-pf", A.KEY)


@dataclass(frozen=True)
class ForceField:
    """One force field in plain sentences."""

    key: str                           # what ``--ff`` takes
    label: str
    role: str                          # "default", "automatic fallback", "choice", "comparison"
    covers: str
    charges: str
    checked: str                       # what is known about liquids
    needs: str                         # "" or what has to be installed or fetched
    references: list[str]
    has_table: bool


@dataclass(frozen=True)
class Value:
    """One published value."""

    kind: str                          # ``ff_compare.KINDS``
    name: str                          # as a typed molecule names it
    what: str                          # the atom type or the atoms of a term, in words
    cell: Cell


_CONDA = "Needs AmberTools and the OpenFF toolkit in a conda environment (docs/ENGINES.md)."
_AMBER = "Needs AmberTools in a conda environment (docs/ENGINES.md)."
_LPG = ("Needs your own copy of LigParGen 3 with BOSS (https://jorgensenresearch.com/ligpargen/). Where it is: quantabench-cli settings --engine-path "
        "ligpargen=PATH.")
_BCC = ("Jakalian, Jack, Bayly. Fast, efficient generation of high-quality atomic charges. AM1-BCC model: II. J. Comput. Chem. 2002, 23, 1623-1641. "
        "doi:10.1002/jcc.10128")
#: key -> (label, role, covers, charges, checked, needs); a test fails for a backend that is not here
_TEXTS: dict[str, tuple[str, str, str, str, str, str]] = {
    "oplsaa": (
        "OPLS-AA", "default",
        "Alkanes, perfluoroalkanes with Watkins and Jorgensen's types, benzene and fluorobenzenes.",
        "Published, by atom type.",
        "Perfluorohexane's surface tension came out at 12.46 ± 0.40 mN/m against 12.23 measured, and its density within 1 %. Other perfluorinated liquids with "
        "the same values came out 4 to 14 % high in surface tension, part of it because of the box. Hexane's density was 1.0 % low in a short run.",
        ""),
    "oplsaa-pf": (
        "OPLS-AA/PF", "automatic fallback",
        "What OPLS-AA covers with the same values, and in addition semifluorinated chains, CF3, CH3 and Br on benzene rings, monoalkyl fluorides, "
        "alcohols, 1H,1H-perfluoroalcohols, ethers, perfluoroethers, hydrofluoroethers, perfluoroalkanesulfonates, trifluoroacetate, Li+, Na+ and K+.",
        "Published, by atom type, and never redistributed: a molecule whose charges do not add up is refused.",
        "The densities of six liquids came out 0.3 to 2.5 % low in short runs, and HFE-7000's within 0.2 %. The surface tension of six perfluorinated liquids "
        "came out 2 to 14 % above the measured one in the default box, part of it because of the box. Perfluorodiglyme came out 5 % too dense with the "
        "published ether torsions; the refitted ones have not been compared with a measured density yet, and nothing was tested in water.",
        ""),
    A.KEY: (
        "OPLS-AA/any", "choice",
        "Any molecule of H, C, N, O, F, P, S, Cl, Br and I: published OPLS-AA values where a group has them, and labelled fallbacks elsewhere, with a grade.",
        "Published when every atom has one and they add up, otherwise computed for the molecule (0.65 x CM5 with xtb, MMFF94 without it).",
        "Not validated: no liquid has been run with its fallbacks or computed charges, so compare a density with a measured one before anything else.",
        "Needs foyer's OPLS-AA table, which is fetched once (0.4 MB, quantabench-cli ff table)."),
    "openff": (
        "OpenFF Sage", "choice",
        "Organic molecules of the common elements, fluorinated ones included, with types from substructure patterns.",
        "Computed for each molecule: AM1-BCC.",
        "A cross-check: it has not been run on a fluorinated liquid here, and no published test on one was found.",
        _CONDA),
    "gaff2": (
        "GAFF2", "choice",
        "Organic molecules of the common elements; terms it lacks are filled in by analogy (parmchk2).",
        "Computed for each molecule: AM1-BCC.",
        "Not for fluorinated liquids: perfluorohexane came out 10 % too dense, with 2.6 times the measured surface tension.",
        _AMBER),
    F.LIGPARGEN_FF: (
        "LigParGen", "comparison",
        "Organic molecules, with BOSS's OPLS-AA types and terms as LigParGen gives them.",
        "Computed for each molecule by LigParGen: 1.14*CM1A-LBCC, for neutral molecules only.",
        "For comparison only: LigParGen's output, not validated for fluorinated liquids.",
        _LPG),
    F.LIGPARGEN_WJ_FF: (
        "LigParGen with W&J's perfluoroalkyl Lennard-Jones", "comparison",
        "The same molecules as LigParGen; the perfluoroalkyl C and F take the Lennard-Jones values OPLS-AA/PF gives them.",
        "Computed for each molecule by LigParGen: 1.14*CM1A-LBCC, for neutral molecules only.",
        "For comparison only: a mix made in QuantaBench, not LigParGen's output as it stands, and not validated for fluorinated liquids.",
        _LPG),
}


def _references(key: str) -> list[str]:
    if key == "oplsaa":
        return [O.REFERENCES[k] for k in ("jorgensen1996", "watkins2001", "jorgensen2004", "caleman2012", "gromacs", "foyer")]
    if key == "oplsaa-pf":
        return list(PF.REFERENCES.values())
    if key == A.KEY:
        return [f"{A.FOYER_CITE} ({ff_table.SITE})", *PF.REFERENCES.values(), A.CLP2008, A.PRICE2001, A.RIZZO1999]
    if key == "openff":
        return ["Boothroyd et al. Development and benchmarking of Open Force Field 2.0.0: the Sage small molecule force field. J. Chem. Theory Comput. 2023, "
                "19, 3251-3275. doi:10.1021/acs.jctc.3c00039", _BCC]
    if key == "gaff2":
        return ["Wang, Wolf, Caldwell, Kollman, Case. Development and testing of a general amber force field. J. Comput. Chem. 2004, 25, 1157-1174. "
                "doi:10.1002/jcc.20035 (GAFF; GAFF2 is its AmberTools update)", _BCC]
    if key in F.LIGPARGEN_FFS:
        from . import ligpargen as LPG

        return [*LPG.REFERENCES, *([O.REFERENCES["watkins2001"], PF.REFERENCES["black2017"]] if key == F.LIGPARGEN_WJ_FF else [])]
    return []


def force_fields() -> list[ForceField]:
    """Every force field ``--ff`` takes, in the order of ``forcefield.BACKENDS``. One without a text here gets its backend's description."""
    out = []
    for key, b in F.BACKENDS.items():
        label, role, covers, charges, checked, needs = _TEXTS.get(key, (key, "choice", b.description, "", "", ""))
        out.append(ForceField(key, label, role, covers, charges, checked, needs, _references(key), key in WITH_TABLE))
    return out


def available(key: str) -> tuple[bool, str]:
    """(whether this computer can type with ``key``, the reason when it cannot or the program it uses): ``forcefield.backend_available``."""
    return F.backend_available(key)


# ----------------------------------------------------------------------------------------------- classes in words
_COMMON = {"CT": "sp3 carbon", "HC": "H on an sp3 carbon", "F": "fluorine", "Br": "bromine", "X": "any atom", "": "any atom", "OH": "alcohol O", "HO": "alcohol H"}
_GMX = {**_COMMON, "CT_4": "CH2 of trifluoroethanol", "CA": "aromatic carbon", "HA": "aromatic H", "OS": "ether O"}
_CLP = {**_COMMON, "CF": "fluorinated carbon", "FB": "F beside a sulfonate", "SB": "sulfonate S", "OB": "sulfonate O", "CO": "carboxylate carbon",
        "O2": "carboxylate O"}
_PFE = {**_COMMON, "CF": "fluorinated carbon", "OS": "ether O", "CT": "CH2 of a -CF2CH2OH end", "H": "hydrogen"}
_HFE = {**_COMMON, "OS": "hydrofluoroether O", "CF": "fluorinated carbon", "CF1": "CF on the O", "CF2": "CF2 on the O", "CF3": "CF3 on the O"}
_SULF = {**_COMMON, "SO": "sulfate or sulfonate S", "OS": "terminal O of a sulfate or sulfonate", "OC": "ester O of a sulfate"}
#: foyer's classes, from the descriptions of their types; a class none of its types has is a name only
_FOYER = {**_GMX, "HC": "H on a carbon", "OH": "alcohol or acid O", "HO": "alcohol or acid H", "C": "amide, acid or carboxylate carbon", "C_2": "aldehyde, ketone or ester carbonyl carbon",
          "CM": "alkene carbon", "CO": "acetal carbon", "CZ": "nitrile or alkyne carbon", "CY": "small-ring carbon", "C!": "aromatic carbon between two rings",
          "CQ": "pyrimidine carbon", "CS": "carbon 3 of a pyrrole, furan or thiophene", "CW": "carbon 2 of a pyrrole, furan or thiophene", "Cl": "chlorine", "I": "iodine",
          "H": "H on N", "HS": "thiol H", "N": "amide N", "NA": "pyrrole N", "NC": "pyridine or pyrimidine N", "NO": "nitro N", "NT": "amine N", "NZ": "nitrile N",
          "O": "amide or carbonate carbonyl O", "O_2": "aldehyde, ketone or ester carbonyl O", "O_3": "acid or carboxylate O", "O2": "phosphate P=O oxygen", "ON": "nitro O",
          "OS": "ether, ester or phosphate O", "OY": "sulfone or sulfoxide O", "P": "phosphate P", "S": "sulfide, disulfide or thiophene S", "SH": "thiol S",
          "SY2": "sulfone S", "SZ": "sulfoxide S"}


def _words(classes: Iterable[str], names: dict[str, str]) -> str:
    return " - ".join(names.get(c) or f"class {c}" for c in classes)


# --------------------------------------------------------------------------------------------------- the tables
def _value(kind: str, name: str, what: str, form: str, values: Iterable[float], source: str, status: str = "") -> Value:
    return Value(kind, name, what, Cell(tuple(float(x) for x in values), form, status or A.status_of(source), source, 0, name))


def _type(name: str, what: str, sigma: float, epsilon: float, charge: float | None, source: str, status: str = "") -> Iterator[Value]:
    yield _value("lj", name, what, "lj", (sigma, epsilon), source, status)
    yield _value("charge", name, what, "charge", () if charge is None else (charge,), source)


def _term(kind: str, t: PF.Term, what: str) -> Value:
    form = kind if t.style == "harmonic" else t.style
    return _value(kind, t.label, what, form, t.coeffs, t.source + (f"; TRANSFER: {t.transfer}" if t.transfer else ""))


def _gromacs(line: int, comment: str) -> str:
    return f"GROMACS oplsaa.ff/ffbonded.itp line {line} ({comment})"


def _oplsaa() -> Iterator[Value]:
    """The tables of ``md.oplsaa``."""
    for t in O.ATOM_TYPES.values():
        yield from _type(t.name, t.description, t.sigma_A, t.epsilon_kcal, t.charge, t.source)
    for key, (_r, _k, line, comment) in O.BONDS.items():
        yield _value("bond", "-".join(key), _words(key, _GMX), "bond", O.lammps_bond(key), _gromacs(line, comment) + " = foyer oplsaa.xml")
    for key, (_t, _k, line, comment) in O.ANGLES.items():
        yield _value("angle", "-".join(key), _words(key, _GMX), "angle", O.lammps_angle(key), _gromacs(line, comment) + " = foyer oplsaa.xml")
    for key, (rb, line, comment) in O.DIHEDRALS_RB.items():
        yield _value("dihedral", "-".join(key), _words(key, _GMX), "opls", O.rb_to_opls(rb), _gromacs(line, comment) + " = foyer oplsaa.xml <Proper>")
    yield from _perfluoro_torsions()
    yield _value("improper", "Z-CA-X-Y", _AROMATIC_IMPROPER, "cvff", O.lammps_improper_ca(), PF.improper_aromatic().source)


_AROMATIC_IMPROPER = "keeps an aromatic carbon flat"


def _perfluoro_torsions() -> Iterator[Value]:
    """Watkins and Jorgensen's own C-C-C-C, and their F-C-C-F, which is an option (``fccf_torsion``)."""
    label, v, source = O.dihedral_parameters(*["opls_962"] * 4)
    yield _value("dihedral", label, "four carbons of a perfluoroalkyl chain", "opls", v, source)
    label, v, source = O.wj2001_fccf()
    yield _value("dihedral", label, _words(("F", "CT", "CT", "F"), _GMX), "opls", v, source)


def _harmonic(kind: str, prefix: str, table: dict, names: dict[str, str], convert: Callable, source: Callable) -> Iterator[Value]:
    for key, entry in table.items():
        yield _value(kind, prefix + "-".join(key), _words(key, names), kind, convert(*entry[:2]), source(key, entry))


def _nm(r0: float, k: float) -> tuple[float, float]:               # nm, kJ/mol/nm² with E = k/2 (r - r0)²
    return k / 2.0 / KJ / 100.0, r0 * 10.0


def _half(x0: float, k: float) -> tuple[float, float]:             # Å or degrees, kJ/mol with E = k/2 (x - x0)²
    return k / 2.0 / KJ, x0


def _black(_key, entry) -> str:
    return f"PFE.xml line {entry[-1]} (Black et al. 2017)"


def _clandp(key, entry) -> str:
    junction = len(key) == 3 and {"CT", "CF"} <= set(key)
    return f"CL&P il.ff line {entry[-1]}" + (" (fluoroalkyl junction, W&J 2001 / Pádua 2002)" if junction else "")


def _itp(_key, entry) -> str:
    return _gromacs(*entry[-2:])


def _oplsaa_pf() -> Iterator[Value]:
    """The tables of ``md.oplsaa_pf``, its option values and the terms QuantaBench fitted or transferred."""
    for t in PF.TYPES.values():
        yield from _type(t.name, t.description, t.sigma_A, t.epsilon_kcal, t.charge, t.cite(), A.TRANSFERRED if t.family == "hfe" else "")
    yield from _harmonic("bond", "", PF.GMX_BONDS, _GMX, _nm, _itp)
    yield from _harmonic("bond", "", PF.ETHER_BONDS, _GMX, _nm, lambda key, _e: PF._ether_line(key))
    yield from _harmonic("bond", "clp ", PF.CLP_BONDS, _CLP, _half, _clandp)
    yield from _harmonic("bond", "pfe ", PF.PFE_BONDS, _PFE, _nm, _black)
    yield from _harmonic("angle", "", PF.GMX_ANGLES, _GMX, _half, _itp)
    yield from _harmonic("angle", "", PF.ETHER_ANGLES, _GMX, _half, lambda key, _e: PF._ether_line(key))
    yield from _harmonic("angle", "clp ", PF.CLP_ANGLES, _CLP, _half, _clandp)
    yield from _harmonic("angle", "pfe ", PF.PFE_ANGLES, _PFE, lambda th, k: _half(math.degrees(th), k), _black)
    yield _term("angle", PF.angle_parameters("opls_181", PF.HFE_O, "pfpe_139"), _words(("CT", "OS", "CF"), _HFE))
    for key, (rb, line, comment) in PF.GMX_DIHEDRALS.items():
        yield _value("dihedral", "-".join(key), _words(key, _GMX), "opls", O.rb_to_opls(rb), _gromacs(line, comment))
    yield _term("dihedral", PF.dihedral_parameters("opls_962", PF.SILVA_CF2, "opls_160", "opls_162"),
                "C-C-C-O of a 1H,1H-perfluoroalcohol, read as a hydrocarbon alcohol's")
    for key, rb in PF.ETHER_DIHEDRALS.items():
        yield _value("dihedral", "-".join(key), _words(key, _GMX), "opls", O.rb_to_opls(rb), PF._ether_line(key))
    yield _term("dihedral", PF.dihedral_parameters("opls_135", "opls_136", "opls_182", "opls_180"), _words(("CT", "CT", "CT", "OS"), _GMX))
    yield from _perfluoro_torsions()
    for key, (v, line) in PF.CLP_DIHEDRALS.items():
        junction = PF.line_is_junction(line)
        yield _value("dihedral", ("padua " if junction else "clp ") + "-".join(key), _words(key, _CLP), "opls", PF._opls(v),
                     _clandp(key, (line,)) + (" (fluoroalkyl/hydrocarbon junction, Pádua 2002)" if junction else ""))
    for key, (terms, line) in PF.PFE_DIHEDRALS.items():
        yield _term("dihedral", PF.pfe_torsion(terms, "pfe " + "-".join(key), line), _words(key, _PFE))
    atom = {"OS": "pfpe_180", "CF": "pfpe_139", "F": "pfpe_965"}       # one type of each class, to ask for the refit's own terms
    for key in PF.PFE_REFIT:
        yield _term("dihedral", PF.dihedral_parameters(*(atom[c] for c in key), ether="refit2026"), _words(key, _PFE))  # type: ignore[misc]
    carbon = {n: t for t, n in PF.HFE_CARBONS.items()}
    for n, end in PF.HFE_DIHEDRALS:
        t = PF.dihedral_parameters("opls_181", PF.HFE_O, carbon[n], {"CF": "opls_961", "F": "pfpe_965"}[end])
        yield _term("dihedral", t, _words(("CT", "OS", f"CF{n}", end), _HFE))
    for end in PF.HFE_ALKYL_DIHEDRALS:
        t = PF.dihedral_parameters({"CT": "opls_135", "HC": "opls_185"}[end], "opls_182", PF.HFE_O, "pfpe_139")
        yield _term("dihedral", t, _words((end, "CT", "OS", "CF"), _HFE))
    yield _term("improper", PF.improper_aromatic(), _AROMATIC_IMPROPER)
    yield _term("improper", PF.improper_carboxylate(), "keeps a carboxylate flat")


def _general() -> Iterator[Value]:
    """What ``oplsaa-any`` has beside those: CL&P's alkyl sulfates and sulfonates, and foyer's general OPLS-AA table."""
    for name in A.SULF_TYPES:
        t = A.type_record(name)
        yield from _type(name, A.SULF_TYPES[name][-1], t.sigma_A, t.epsilon_kcal, t.charge, t.source)

    def cite(_key, entry) -> str:
        return (f"CL&P il.ff line {entry[-1]} (alkylsulfates and alkylsulfonates; Canongia Lopes, Pádua, Shimizu 2008, doi:10.1021/jp800281e)")

    yield from _harmonic("bond", "clp ", A.SULF_BONDS, _SULF, _half, cite)
    yield from _harmonic("angle", "clp ", A.SULF_ANGLES, _SULF, _half, cite)
    for key, (v, line) in A.SULF_DIHEDRALS.items():
        yield _value("dihedral", "clp " + "-".join(key), _words(key, _SULF), "opls", PF._opls(v), cite(key, (line,)))
    g = A.general()
    for name, t in g["types"].items():
        if name not in PF.TYPES:                                       # the same type with the same numbers: ``type_record`` takes the one above
            what = t.source.split(f"): {A.FOYER_CITE}")[0].removeprefix(f"OPLS-AA {name} (").strip()
            yield from _type(name, _words((t.cls,), _FOYER) if what == "no description" else what, t.sigma_A, t.epsilon_kcal, t.charge, t.source)
    for kind, terms in (("bond", g["bonds"]), ("angle", g["angles"]), ("dihedral", g["propers"])):
        for key, v in terms.items():
            name = "-".join(c or "X" for c in key)
            yield _value(kind, name, _words(key, _FOYER), "opls" if kind == "dihedral" else kind, A._coeffs(kind, v)[1], f"OPLS-AA {kind} {name}: {A.FOYER_CITE}")
    yield from _flat_centres()


def _flat_centres() -> Iterator[Value]:
    """The impropers of ``oplsaa-any``, as it gives them to benzene and to acetone."""
    from .ff_compare import _flat

    for smiles, what in (("c1ccccc1", _AROMATIC_IMPROPER), ("CC(C)=O", "keeps a carbonyl carbon flat")):
        mol = _flat(smiles)
        _at, t = A._planar_impropers(mol, A.assign(mol))[0]
        yield _value("improper", t.label, what, t.style, t.coeffs, t.source, t.status)


def table(key: str, offline: bool = True) -> list[Value]:
    """The published values of one force field, Lennard-Jones types first, then charges, bonds, angles, torsions and impropers. A value is "published", or
    "transferred" where it is QuantaBench's own fit or rule. ``offline=False`` lets ``oplsaa-any`` fetch foyer's table when it is not here yet;
    otherwise that is an ``ff_table.TableError``. ``ValueError`` for a force field that has no table here."""
    if key not in WITH_TABLE:
        if key not in F.BACKENDS:
            raise ValueError(f"unknown force field {key!r}: choose {', '.join(WITH_TABLE)}")
        raise ValueError(f"QuantaBench has no table of the values of {key}: another program gives them for each molecule. Tables: {', '.join(WITH_TABLE)}")
    if key == "oplsaa":
        rows = list(_oplsaa())
    else:
        if key == A.KEY and not A.general.cache_info().currsize:       # not read yet: a missing file is said here, before anything is fetched
            ff_table.load(offline=offline)
        rows = [*_oplsaa_pf(), *(_general() if key == A.KEY else ())]
    return sorted(rows, key=lambda v: KINDS.index(v.kind))


def find(values: Sequence[Value], text: str = "", kinds: Sequence[str] | None = None) -> list[Value]:
    """The values of ``kinds`` that have every word of ``text`` in their name, description, status or source. Capitals do not matter."""
    words = text.casefold().split()
    out = []
    for v in values:
        if kinds and v.kind not in kinds:
            continue
        if words:
            hay = f"{v.name} {v.what} {v.cell.status} {v.cell.source}".casefold()
            if not all(w in hay for w in words):
                continue
        out.append(v)
    return out
