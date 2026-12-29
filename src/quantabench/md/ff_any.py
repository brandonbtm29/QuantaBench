"""``oplsaa-any`` (FF-PIPE): OPLS-AA parameters for any organic molecule of H, C, N, O, F, P, S, Cl, Br and I, with the
source of every number and a grade that says how much of it is published.

What it does, in this order (``type_any``):

1. **Published first.** A molecule ``oplsaa-pf`` types is returned exactly as ``oplsaa-pf`` types it.
2. **Atom types** by the rules in ``RULES`` (RDKit patterns, the first match wins). A rule is *exact* when the atom
   is in the environment its OPLS-AA type was published for, and an *analogue* when the type is only the closest one by
   element, hybridisation and neighbours. Types come from ``oplsaa-pf``'s tables (``md.oplsaa_pf``), from the general
   OPLS-AA table (foyer's oplsaa.xml, fetched on first use: ``md.ff_table``) and from
   CL&P's alkylsulfate and alkylsulfonate anions (``SULF_*`` below).
3. **Bonded terms**, each looked up in this order: ``oplsaa-pf``'s own lookup when all its atoms carry ``oplsaa-pf``
   types; CL&P's sulfate and sulfonate terms; the general table by bond class, as OPLS-AA itself looks terms up; the
   general table with one or more classes replaced by the nearest class of the same element (*by analogy*); a
   *generic* value: bond lengths and angles from the molecule's own geometry with the mean published force constant of
   that kind of term, torsions as the median of the published torsions about the same kind of central bond.
4. **Charges.** The types' published charges when every atom is typed exactly and they add up to the molecule's charge;
   otherwise computed for the whole molecule (``md.ff_charges``: xtb's GFN1 CM5 charges scaled to OPLS-AA's level, or
   MMFF94 charges without xtb), averaged over equivalent atoms.
5. **Provenance and grade** (``provenance``, ``grade``): every parameter with its value, source and status
   (published, transferred, by analogy, generic, computed), and one of ``GRADES`` for the molecule. The grade is stored in
   the molecule (``TypedMolecule.tier``, ``.recipe``, ``.options``) so that every README, check and methods paragraph
   written from it repeats it.

A fallback is a starting point for a fit, not a validated parameter. ``torsions_to_fit`` lists the torsions that are
fallbacks, the most important first, and ``overrides_template`` writes the file that takes the fitted values back in
(``TypedMolecule.apply_overrides``, ``--overrides``).

Refused: silicon, boron, metals and any other element; radicals; several fragments.
"""

from __future__ import annotations

import functools
import itertools
import json
import math
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
from rdkit import Chem

from . import ff_charges as Q
from . import ff_table
from . import oplsaa as O
from . import oplsaa_pf as PF

KEY = "oplsaa-any"
#: what a label says after the grade (``_grade`` puts the grade in front: every report of a run prints the label)
LABEL = "published OPLS-AA tables where they apply, labelled fallbacks elsewhere (FF-PIPE)"
KJ = O.KJ_PER_KCAL
ELEMENTS = frozenset({"H", "C", "N", "O", "F", "P", "S", "Cl", "Br", "I"})
CHARGE_CHOICES = ("auto", "published", *Q.METHODS)          # and cm5x<number> (``charge_choice``)


def charge_choice(text: str) -> str:
    """``text`` if it is a way to get charges (``CHARGE_CHOICES`` or ``cm5x<number>``); ``ValueError`` otherwise (argparse's type)."""
    if text not in ("auto", "published"):
        Q.parse_scheme(text)
    return text


#: statuses of a parameter, best first ("overridden": replaced by the user's ``--overrides``, a fitted torsion for example)
PUBLISHED, TRANSFERRED, OVERRIDDEN, ANALOGY, GENERIC, COMPUTED = ("published", "transferred", "overridden", "by analogy", "generic",
                                                                  "computed")
STATUSES = (PUBLISHED, TRANSFERRED, OVERRIDDEN, ANALOGY, GENERIC, COMPUTED)
FALLBACKS = (ANALOGY, GENERIC)
#: grades of a molecule, best first
GRADE_PUBLISHED, GRADE_SOME, GRADE_MOSTLY = "all published", "some fallbacks", "mostly fallbacks"
GRADES = {
    GRADE_PUBLISHED: "every Lennard-Jones type, charge and bonded term comes from a published table (that says where the numbers come "
                     "from, not that they were checked against this liquid)",
    GRADE_SOME: "some parameters are not published values: not a validated force field, a starting point for a fit",
    GRADE_MOSTLY: "half or more of the Lennard-Jones types and bonded terms are fallbacks: a rough model only, not a validated force field",
}
#: the force field's name with its grade, the first words of ``TypedMolecule.label`` (no colon or bracket: other modules cut there)
HEADS = {GRADE_PUBLISHED: "OPLS-AA/any with published parameters only", GRADE_SOME: "OPLS-AA/any with some fallback parameters",
         GRADE_MOSTLY: "OPLS-AA/any with mostly fallback parameters"}
#: how a fallback is written into a parameter's source, so that every reader of the molecule can tell (the pre-flight
#: check ``guessed-parameters`` looks for these words too)
MARK_ANALOGY = "FALLBACK by analogy"
MARK_GENERIC = "FALLBACK generic"

FOYER_CITE = f"foyer oplsaa.xml (MIT), commit {O.FOYER_COMMIT[:10]}"
CLP2008 = ("Canongia Lopes, Pádua, Shimizu. Molecular force field for ionic liquids IV: trialkylimidazolium and "
           "alkoxycarbonyl-imidazolium cations; alkylsulfonate and alkylsulfate anions. J. Phys. Chem. B 2008, 112, 5039-5046. "
           "doi:10.1021/jp800281e")
PRICE2001 = ("Price, Ostrovsky, Jorgensen. Gas-phase and liquid-state properties of esters, nitriles, and nitro compounds with "
             "the OPLS-AA force field. J. Comput. Chem. 2001, 22, 1340-1352. doi:10.1002/jcc.1092")
RIZZO1999 = ("Rizzo, Jorgensen. OPLS all-atom model for amines: resolution of the amine hydration problem. J. Am. Chem. Soc. "
             "1999, 121, 4827-4836. doi:10.1021/ja984106u")
TANG2014 = ("Tang, Koenig, Larson. Molecular dynamics simulations of sodium dodecyl sulfate micelles in water: the effect of the force "
            "field. J. Phys. Chem. B 2014, 118, 3864-3880. doi:10.1021/jp410689m (abstract only)")
#: said with every alkylsulfate or alkylsulfonate anion: published numbers are not the same as a model that behaves
HEAD_NOTE = ("sulfate and sulfonate heads: OPLS-AA models of sodium dodecyl sulfate are known to bind sodium too closely to the head's oxygens "
             "(Tang, Koenig, Larson 2014, doi:10.1021/jp410689m: large micelles became flat bicelles). Look at the Na-O radial "
             "distribution before trusting a film of this anion")
#: references by the DOI foyer's file gives a type
DOI_REFERENCES = {"10.1002/jcc.1092": PRICE2001, "10.1021/ja984106u": RIZZO1999,
                  "10.1021/ja9621760": O.REFERENCES["jorgensen1996"], "10.1021/jp0484579": O.REFERENCES["jorgensen2004"],
                  "10.1021/ct200731v": O.REFERENCES["caleman2012"], "10.1021/jp004071w": O.REFERENCES["watkins2001"]}

#: CL&P il.ff (commit ``PF.CLP_COMMIT``), "alkylsulfates" and "alkylsulfonates JPCB 112 (2008) 5039": name -> (CL&P class,
#: element, mass, charge e, sigma Å, epsilon kJ/mol, line, description)
SULF_TYPES: dict[str, tuple[str, str, float, float, float, float, int, str]] = {
    "clp_SO": ("SO", "S", 32.066, 1.18, 3.55, 1.04600, 169, "S of an alkylsulfate or alkylsulfonate anion"),
    "clp_OS4": ("OS", "O", 15.999, -0.65, 3.15, 0.83700, 170, "terminal O of an alkylsulfate anion"),
    "clp_OC4": ("OC", "O", 15.999, -0.45, 2.90, 0.58600, 171, "ester O of an alkylsulfate anion, C-O-S"),
    "clp_CS4": ("CT", "C", 12.011, 0.22, 3.50, 0.27600, 172, "carbon on the ester O of an alkylsulfate anion"),
    "clp_HS4": ("HC", "H", 1.008, 0.00, 2.50, 0.12600, 173, "H on the first carbon of an alkylsulfate anion"),
    "clp_OS3": ("OS", "O", 15.999, -0.68, 3.15, 0.83700, 175, "O of an alkylsulfonate anion"),
    "clp_CS3": ("CT", "C", 12.011, -0.14, 3.50, 0.27600, 176, "carbon on the S of an alkylsulfonate anion"),
    "clp_HS3": ("HC", "H", 1.008, 0.00, 2.50, 0.12600, 177, "H on the first carbon of an alkylsulfonate anion"),
}
#: (r0 Å, k kJ mol-1 Å-2 in k/2 form, line)
SULF_BONDS = {("CT", "OC"): (1.402, 745.8, 260), ("OS", "SO"): (1.455, 5331.0, 261), ("OC", "SO"): (1.633, 1789.6, 262),
              ("CT", "SO"): (1.792, 1970.0, 264)}
#: (θ0 degrees, k kJ mol-1 rad-2 in k/2 form, line)
SULF_ANGLES = {("OS", "SO", "OS"): (114.0, 969.0, 381), ("OC", "SO", "OS"): (103.5, 1239.6, 382),
               ("CT", "OC", "SO"): (116.6, 300.5, 383), ("HC", "CT", "OC"): (109.7, 488.7, 384),
               ("CT", "CT", "OC"): (107.8, 765.6, 385), ("CT", "SO", "OS"): (104.5, 870.0, 387),
               ("HC", "CT", "SO"): (107.3, 390.3, 388), ("CT", "CT", "SO"): (113.3, 583.0, 389)}
#: (OPLS V1..V4 kJ/mol, line)
SULF_DIHEDRALS = {("OS", "SO", "OC", "CT"): ((0.0, 0.0, 2.4815, 0.0), 535), ("SO", "OC", "CT", "HC"): ((0.0, 0.0, 1.6858, 0.0), 536),
                  ("SO", "OC", "CT", "CT"): ((-6.0142, -3.1133, 1.4941, 0.0), 537), ("OC", "CT", "CT", "HC"): ((0.0, 0.0, 2.0698, 0.0), 538),
                  ("OC", "CT", "CT", "CT"): ((4.3893, -1.8273, 2.9705, 0.0), 539), ("OS", "SO", "CT", "HC"): ((0.0, 0.0, 1.6250, 0.0), 541),
                  ("OS", "SO", "CT", "CT"): ((0.0, 0.0, 1.3938, 0.0), 542), ("SO", "CT", "CT", "HC"): ((0.0, 0.0, 1.3797, 0.0), 543),
                  ("SO", "CT", "CT", "CT"): ((-16.1000, -2.0046, 0.7674, 0.0), 544)}


class AnyTypingError(ValueError):
    """``oplsaa-any`` cannot type the molecule (an element outside its table, a radical, several fragments)."""


# ------------------------------------------------------------------------------------------- the general table
@dataclass(frozen=True)
class GType:
    name: str
    cls: str
    element: str
    mass: float
    charge: float | None
    sigma_A: float
    epsilon_kcal: float
    source: str
    reference: str = ""


@functools.lru_cache(maxsize=1)
def general() -> dict:
    """The general OPLS-AA table: ``types`` (name -> GType), ``bonds``, ``angles`` (keys of classes -> values in the
    file's units), ``propers`` (keys with "" for any -> OPLS V1..V4 kcal/mol; terms the four-term form cannot hold are
    left out and counted in ``dropped``), ``element`` (class -> element)."""
    raw = ff_table.read(ff_table.load())
    types = {}
    for name, (cls, el, mass, q, sig, eps, desc, doi) in raw["types"].items():
        types[name] = GType(name, cls, el, mass, q, sig * 10.0, eps / KJ,
                            f"OPLS-AA {name} ({desc or 'no description'}): {FOYER_CITE}" + (f"; doi:{doi}" if doi else ""),
                            DOI_REFERENCES.get(doi, ""))
    bonds = {(a, b): (r, k) for a, b, r, k in raw["bonds"]}
    angles = {(a, b, c): (th, k) for a, b, c, th, k in raw["angles"]}
    propers, dropped = {}, 0
    for a, b, c, d, *rb in raw["propers"]:
        try:
            propers[(a, b, c, d)] = O.rb_to_opls(tuple(rb))
        except ValueError:
            dropped += 1
    element = {t.cls: t.element for t in types.values()}
    return {"types": types, "bonds": bonds, "angles": angles, "propers": propers, "element": element, "dropped": dropped,
            "source": raw["source"]}


def type_record(name: str) -> GType:
    """The type ``name`` of any of the three tables, in one form."""
    if name in SULF_TYPES:
        cls, el, mass, q, sig, eps, line, desc = SULF_TYPES[name]
        return GType(name, cls, el, mass, q, sig, eps / KJ, f"{name} ({desc}): CL&P il.ff line {line} (MIT, commit "
                     f"{PF.CLP_COMMIT[:10]}); Canongia Lopes, Pádua, Shimizu 2008, doi:10.1021/jp800281e", CLP2008)
    if name in PF.TYPES:
        t = PF.TYPES[name]
        return GType(name, {"CT_4": "CT"}.get(t.btype, t.btype), t.element, t.mass, t.charge, t.sigma_A, t.epsilon_kcal, t.cite(),
                     PF.REFERENCES.get(t.reference, ""))
    g = general()["types"]
    if name in g:
        return g[name]
    raise KeyError(name)


# ----------------------------------------------------------------------------------------------- typing rules
#: a carbon with only F and sp3 carbons around it (a perfluoroalkyl carbon as Watkins & Jorgensen's types mean it)
_PFC = "!$(C[!F;!$([CX4])])"
#: ... with a fluorinated carbon without H beside it (a CF2 or CF inside a perfluoroalkyl block, not one alone in a hydrocarbon)
_PFN = "$(C[CX4;H0]F)"
#: an N with only H and non-fluorinated sp3 carbons (an alkylamine)
_AM = "!$(N[!#1;!$([CX4;!$(CF)])])"
_B6 = "[c;$(c1ccccc1)]"                       # a carbon of a six-membered ring of aromatic carbons
_CC = "[c;!$(c:[!c])]"
_BZ = f"$({_CC}1{_CC}{_CC}{_CC}{_CC}{_CC}1);R1"
#: a ring carbon whose two ring neighbours carry H, F or an alkyl group (what the ring C-F types were published for)
_RS = "$(c[#1]),$(cF),$(c[CX4;!$(C[!#6;!#1])])"
_RN = f"$(c(:[c;{_RS}]):[c;{_RS}])"
#: (pattern of the atom, type, exact?). First match wins, so the specific rules come first.
RULES: list[tuple[str, str, bool]] = [
    # ---- sp3 carbon with fluorine
    ("[CX4](F)(F)(F)F", "opls_964", True),
    (f"[CX4;H0](F)(F)(F){_B6}", "opls_725", True),
    (f"[CX4;H0;{_PFC}](F)(F)F", "opls_961", True),
    ("[CX4;H0](F)(F)F", "opls_961", False),
    (f"[CX4;H0;{_PFC};{_PFN}](F)F", "opls_962", True),
    ("[CX4;H0](F)F", "opls_962", False),
    ("[CX4;H0;!$(C[CX4]F)](F)([CX4])([CX4])[CX4]", "opls_960", True),
    ("[CX4;H0;!$(C[CX4]F);!$(C(F)F)](F)([Cl,Br])([Cl,Br])[CX4,Cl,Br]", "opls_960", True),     # foyer's definition of opls_960
    ("[CX4;H1;!$(C[CX4]F);!$(C(F)F)](F)([Cl,Br])[CX4,Cl,Br]", "opls_959", True),              # and of opls_959
    (f"[CX4;H0;{_PFC};{_PFN}]F", "opls_963", True),
    ("[CX4;H0]F", "opls_963", False),
    ("[CX4;H2;!$(C[CX4]F)](F)[CX4]", "opls_957", True),
    ("[CX4;H1;!$(C[CX4]F);!$(C(F)F)](F)([CX4])[CX4]", "opls_959", True),
    ("[CX4;H1,H2](F)F", "opls_962", False),
    ("[CX4;H2,H3]F", "opls_957", False),
    ("[CX4;H1]F", "opls_959", False),
    # ---- sp3 carbon on a benzene ring
    (f"[CX4;H2]({_B6})[OX2H1]", "opls_218", True),
    (f"[CX4;H3;!$(C[!#6;!#1])]{_B6}", "opls_148", True),
    (f"[CX4;H2;!$(C[!#6;!#1])]({_B6})[CX4]", "opls_149", True),
    ("[CX4;H3;!$(C[!#6;!#1])]c", "opls_148", False),
    ("[CX4;H2;!$(C[!#6;!#1])](c)[CX4]", "opls_149", False),
    # ---- sp3 carbon on oxygen
    ("[CX4;H2,H3;!$(C[!#6;!#1;!O]);!$(C(O)O);!$(C[CX4]F)][OX2H1]", "opls_157", True),
    ("[CX4;H1;!$(C[!#6;!#1;!O]);!$(C(O)O);!$(C[CX4]F)][OX2H1]", "opls_158", True),
    ("[CX4;H0;!$(C[!#6;!#1;!O]);!$(C(O)O);!$(C[CX4]F)][OX2H1]", "opls_159", True),
    ("[CX4;H2,H3][OX2H1]", "opls_157", False),
    ("[CX4;H1][OX2H1]", "opls_158", False),
    ("[CX4][OX2H1]", "opls_159", False),
    ("[CX4;H3][OX2][CX3]=O", "opls_468", True),
    ("[CX4;H2;!$(C[CX4]F);!$(Cc)]([OX2][CX3]=O)[CX4]", "opls_490", True),
    ("[CX4][OX2][CX3]=O", "opls_490", False),
    ("[CX4;H3][OX2][PX4](=O)([OX2])[OX2]", "opls_443", True),
    ("[CX4][OX2]P", "opls_443", False),
    ("[CX4;H2,H3;!$(C[CX4]F)][OX2][SX4](=O)(=O)[O-]", "clp_CS4", True),
    ("[CX4][OX2][SX4](=O)(=O)[O-]", "clp_CS4", False),
    ("[CX4;H2]([OX2][CX4])[OX2][CX4]", "opls_189", True),
    ("[CX4;H1]([OX2][CX4])([OX2][CX4])[CX4]", "opls_193", True),
    ("[CX4;H3][OX2;!$(O[!$([CX4;!$(CF)])])]", "opls_181", True),
    ("[CX4;H2;!$(C[!#6;!#1;!O]);!$(C[CX4]F)][OX2;!$(O[!$([CX4;!$(CF)])])]", "opls_182", True),
    ("[CX4;H1;!$(C[!#6;!#1;!O]);!$(C[CX4]F)][OX2;!$(O[!$([CX4;!$(CF)])])]", "opls_183", True),
    ("[CX4;H0;!$(C[!#6;!#1;!O]);!$(C[CX4]F)][OX2;!$(O[!$([CX4;!$(CF)])])]", "opls_184", True),
    ("[CX4;H3][OX2]", "opls_181", False),
    ("[CX4;H2][OX2]", "opls_182", False),
    ("[CX4;H1][OX2]", "opls_183", False),
    ("[CX4][OX2,O-]", "opls_184", False),
    # ---- sp3 carbon on nitrogen
    ("[CX4;H3][N+](=O)[O-]", "opls_762", True),
    ("[CX4;H2;!$(C[!#6;!#1;!N])][N+](=O)[O-]", "opls_764", True),
    ("[CX4;H1;!$(C[!#6;!#1;!N])][N+](=O)[O-]", "opls_765", True),
    ("[CX4][N+](=O)[O-]", "opls_765", False),
    ("[CX4;H3][NX3;H1][CX3]=O", "opls_242", True),
    ("[CX4;H3][NX3;H0][CX3]=O", "opls_243", True),
    ("[CX4][NX3][CX3]=O", "opls_245", False),
    (f"[CX4;H3][NX3;H2;{_AM}]", "opls_903", True),
    (f"[CX4;H3][NX3;H1;{_AM}]", "opls_904", True),
    (f"[CX4;H3][NX3;H0;{_AM}]", "opls_905", True),
    (f"[CX4;H2;!$(C[!#6;!#1;!N])][NX3;H2;{_AM}]", "opls_906", True),
    (f"[CX4;H2;!$(C[!#6;!#1;!N])][NX3;H1;{_AM}]", "opls_907", True),
    (f"[CX4;H2;!$(C[!#6;!#1;!N])][NX3;H0;{_AM}]", "opls_908", True),
    (f"[CX4;H1;!$(C[!#6;!#1;!N])][NX3;H2;{_AM}]", "opls_912", True),
    (f"[CX4;H1;!$(C[!#6;!#1;!N])][NX3;H1;{_AM}]", "opls_914", True),
    (f"[CX4;H0;!$(C[!#6;!#1;!N])][NX3;H2;{_AM}]", "opls_913", True),
    ("[CX4;H3][#7]", "opls_905", False),
    ("[CX4;H2][#7]", "opls_908", False),
    ("[CX4][#7]", "opls_914", False),
    ("[CX4;H3]C#N", "opls_755", True),
    ("[CX4;H2;!$(C[!#6;!#1])]C#N", "opls_756", True),
    ("[CX4;H1;!$(C[!#6;!#1])]C#N", "opls_757", True),
    ("[CX4;H0;!$(C[!#6;!#1])]C#N", "opls_758", True),
    # ---- sp3 carbon on a halogen
    ("[CX4;H2;!$(C[!#6;!#1;!Cl])]Cl", "opls_152", True),
    ("[CX4;H1;!$(C[!#6;!#1;!Cl]);!$(C(Cl)(Cl)Cl)](Cl)Cl", "opls_152b", True),
    ("[CX4;H0;!$(C[!#6;!#1;!Cl])](Cl)(Cl)Cl", "opls_152c", True),
    ("[CX4]Cl", "opls_152", False),
    ("[CX4;H2;!$(C[!#6;!#1;!Br])]Br", "opls_152d", True),
    ("[CX4;H1;!$(C[!#6;!#1;!Br])](Br)Br", "opls_152e", True),
    ("[CX4]Br", "opls_152d", False),
    ("[CX4;H2;!$(C[!#6;!#1;!I])]I", "opls_152a", True),
    ("[CX4]I", "opls_152a", False),
    # ---- sp3 carbon on sulfur
    ("[CX4;H2,H3;!$(CF);!$(C[!#6;!#1;!S])][SX4](=O)(=O)[O-]", "clp_CS3", True),
    ("[CX4;!$(CF)][SX4](=O)(=O)[O-]", "clp_CS3", False),
    ("[CX4;H3][SX2H1]", "opls_217", True),
    ("[CX4;H2;!$(C[!#6;!#1;!S])][SX2H1]", "opls_206", True),
    ("[CX4;H1;!$(C[!#6;!#1;!S])][SX2H1]", "opls_207", True),
    ("[CX4;H0;!$(C[!#6;!#1;!S])][SX2H1]", "opls_208", True),
    ("[CX4;H3][SX2][SX2]", "opls_213", True),
    ("[CX4;H2;!$(C[!#6;!#1;!S])][SX2][SX2]", "opls_214", True),
    ("[CX4;H1;!$(C[!#6;!#1;!S])][SX2][SX2]", "opls_215", True),
    ("[CX4;H0;!$(C[!#6;!#1;!S])][SX2][SX2]", "opls_216", True),
    ("[CX4;H3][SX2][#6]", "opls_209", True),
    ("[CX4;H2;!$(C[!#6;!#1;!S])][SX2][#6]", "opls_210", True),
    ("[CX4;H1;!$(C[!#6;!#1;!S])][SX2][#6]", "opls_211", True),
    ("[CX4;H0;!$(C[!#6;!#1;!S])][SX2][#6]", "opls_212", True),
    ("[CX4;H3][SX3](=O)[#6]", "opls_498", True),
    ("[CX4][SX4]", "opls_484", False),
    ("[CX4][#16]", "opls_210", False),
    # ---- plain alkyl carbon, then whatever sp3 carbon is left
    ("[CX4;r3;H2;!$(C[!#6;!#1])]", "opls_711", True),
    ("[CX4;r3;H1;!$(C[!#6;!#1])]", "opls_712", True),
    ("[CX4;r3;H0;!$(C[!#6;!#1])]", "opls_713", True),
    ("[CX4;H3;!$(C[!#6;!#1])]", "opls_135", True),
    ("[CX4;H2;!$(C[!#6;!#1])]", "opls_136", True),
    ("[CX4;H1;!$(C[!#6;!#1])]", "opls_137", True),
    ("[CX4;H4]", "opls_138", True),
    ("[CX4;H0;!$(C[!#6;!#1])]", "opls_139", True),
    ("[CX4;H3]", "opls_135", False),
    ("[CX4;H2]", "opls_136", False),
    ("[CX4;H1]", "opls_137", False),
    ("[CX4]", "opls_139", False),
    # ---- carbonyl carbon
    ("[CX3;$(C[#6,#1])](=O)[OX2H1]", "opls_267", True),
    ("[CX3](=O)[OX2H1]", "opls_267", False),
    ("[CX3;$(C[CX4;!$(CF)])](=O)[O-]", "opls_271", True),
    ("[CX3](=O)[O-]", "opls_271", False),
    ("[CX3](=O)([O,N])[O,N]", "opls_772", False),
    (f"[CX3]({_B6})(=O)[OX2][CH3]", "opls_471", True),
    ("[CX3](c)(=O)[OX2][#6]", "opls_471", False),
    ("[CX3;!$(C[CX4]F);$(C[#6,#1])](=O)[OX2][#6]", "opls_465", True),
    ("[CX3](=O)[OX2]", "opls_465", False),
    ("[CX3;!$(C[CX4]F);$(C[#6,#1])](=O)[NX3]", "opls_235", True),
    ("[CX3](=O)[NX3]", "opls_235", False),
    ("[CX3H1;!$(C[CX4]F)](=O)[#6]", "opls_277", True),
    ("[CX3H1]=O", "opls_277", False),
    ("[CX3;!$(C[CX4]F)](=O)([CX4])[CX4]", "opls_280", True),
    (f"[CX3](=O)({_B6})[CX4;H3]", "opls_233", True),
    ("[CX3]=O", "opls_280", False),
    # ---- alkene carbon and other sp2 carbon
    ("[CX3;H1;!$(C[!#6;!#1;!Cl])](Cl)=[CX3]", "opls_227", False),
    ("[CX3;H0;!r6;!$(C[!#6;!#1]);!$(C[CX4]F)]=[CX3]", "opls_141", True),
    ("[CX3;H1;!$(C[!#6;!#1]);!$(C[CX4]F)]=[CX3]", "opls_142", True),
    ("[CX3;H2]=[CX3]", "opls_143", True),
    ("[CX3;H1]", "opls_142", False),
    ("[CX3;H2]", "opls_143", False),
    ("[CX3]", "opls_141", False),
    # ---- aromatic carbon
    (f"[c;R2,R3;$({_CC}1{_CC}{_CC}{_CC}{_CC}{_CC}1);!$(c[!c])]", "opls_147", True),
    ("[c;R2,R3]", "opls_147", False),
    (f"[c;{_BZ}][#1]", "opls_145", True),
    (f"[c;{_BZ};{_RN};$(c(F)(:cF):cF)]", "opls_720", True),
    (f"[c;{_BZ};{_RN};$(c(F):cF)]", "opls_727", True),
    (f"[c;{_BZ};{_RN}]F", "opls_718", True),
    ("[c;$(c(F)(:cF):cF)]", "opls_720", False),
    ("[c;$(c(F):cF)]", "opls_727", False),
    ("cF", "opls_718", False),
    (f"[c;{_BZ}][CX4;H0](F)(F)F", "opls_724", True),
    (f"[c;{_BZ}]Cl", "opls_263", True),
    (f"[c;{_BZ}]Br", "opls_729", True),
    (f"[c;{_BZ}][OX2H1]", "opls_166", True),
    (f"[c;{_BZ}][OX2][CH3]", "opls_199", True),
    ("c[OX2][CX4]", "opls_199", False),
    (f"[c;{_BZ}][OX2]c", "opls_472", True),
    ("c[NX3;H2]", "opls_916", False),
    (f"[c;{_BZ}][N+](=O)[O-]", "opls_768", True),
    (f"[c;{_BZ}]C#N", "opls_260", True),
    (f"[c;{_BZ}][SX2H1]", "opls_735", True),
    (f"[c;{_BZ}][CX4;H2][OX2H1]", "opls_221", True),
    (f"[c;{_BZ}][CX4;!$(CF);!$(C[!#6;!#1])]", "opls_145", True),
    ("c", "opls_145", False),
    # ---- sp carbon
    (f"[CX2](#N){_B6}", "opls_261", True),
    ("[CX2](#N)c", "opls_261", False),
    ("[CX2;$(C[CX4;!$(CF)])]#N", "opls_754", True),
    ("[CX2]#N", "opls_754", False),
    ("[CX2;H1]#[CX2]", "opls_925", True),
    ("[CX2;$(C[CX4;H2,H3])]#[CX2]", "opls_927", True),
    ("[CX2]", "opls_927", False),
    # ---- oxygen with two neighbours
    ("[OX2H1][CX3]=O", "opls_268", True),
    ("[OX2H1]c", "opls_167", True),
    ("[OX2H1][CX4;!$(CF);!$(C[CX4]F);!$(C(O)O)]", "opls_154", True),
    ("[OX2H1]", "opls_154", False),
    ("[OX2]([CX3]=O)[CX3]=O", "opls_467", False),
    ("[OX2;$(O[CX3;$(C[#6,#1])]=O)][CX4,c]", "opls_467", True),
    ("[OX2][CX3]=O", "opls_467", False),
    ("[OX2]([PX4;$(P(=O)([OX2])([OX2])[OX2])])[CX4]", "opls_442", True),
    ("[OX2]P", "opls_442", False),
    ("[OX2]([CX4])[SX4](=O)(=O)[O-]", "clp_OC4", True),
    ("[OX2;!R]([CX4;H0;$(CF)])[CX4;H0;$(CF)]", "pfpe_180", True),
    ("[OX2]([CX4;$(CF)])[CX4;$(CF)]", "pfpe_180", False),
    ("[OX2]([CX4;$(CF)])[CX4]", PF.HFE_O, False),
    (f"[OX2]({_B6})[CX4]", "opls_179", True),
    ("[OX2](c)[CX4]", "opls_179", False),
    ("[OX2](c)c", "opls_473", True),
    ("[OX2;$(O[CX4][OX2])]([CX4])[CX4]", "opls_186", True),
    ("[OX2;!R]([CX4])[CX4]", "opls_180", True),
    ("o", "opls_566", False),
    ("[OX2]", "opls_180", False),
    # ---- oxygen with one neighbour
    ("[OX1]=[CX3][OX2H1]", "opls_269", True),
    ("[OX1]=[CX3]([O,N])[O,N]", "opls_771", False),
    ("[OX1]=[CX3;$(C[#6,#1])][OX2]", "opls_466", True),
    ("[OX1]=[CX3][OX2]", "opls_466", False),
    ("[OX1]=[CX3][NX3]", "opls_236", True),
    ("[OX1]=[CX3H1]", "opls_278", True),
    ("[OX1;$(O=[CX3][O-]),$([O-][CX3]=O)]", "opls_272", True),
    ("[OX1]=[CX3]([#6])[#6]", "opls_281", True),
    ("[OX1]=[CX3]", "opls_281", False),
    ("[OX1;$(O=[N+][O-]),$([O-][N+]=O)]", "opls_761", True),
    ("[OX1;$(O~[SX4;$(S(=O)(=O)[O-]);$(S[OX2][CX4])])]", "clp_OS4", True),
    ("[OX1;$(O~[SX4;$(S(=O)(=O)[O-]);$(S[CX4;!$(CF)])])]", "clp_OS3", True),
    ("[OX1;$(O~[SX4;$(S(=O)(=O)[O-])])]", "clp_OS3", False),
    ("[OX1;$(O=[SX4](=O)([#6])[#6])]", "opls_494", True),
    ("[OX1]=[SX3]([#6])[#6]", "opls_497", True),
    ("[OX1]~[#16]", "opls_494", False),
    ("[OX1]=[PX4;$(P(=O)([OX2])([OX2])[OX2])]", "opls_441", True),
    ("[OX1]~[#15]", "opls_441", False),
    ("[OX1]", "opls_281", False),
    # ---- nitrogen
    (f"[NX1]#[CX2]{_B6}", "opls_262", True),
    ("[NX1]#[CX2]c", "opls_262", False),
    ("[NX1]#[CX2][CX4;!$(CF)]", "opls_753", True),
    ("[NX1]#[CX2]", "opls_753", False),
    (f"[N+](=O)([O-]){_B6}", "opls_767", True),
    ("[N+](=O)([O-])c", "opls_767", False),
    ("[N+](=O)([O-])[CX4]", "opls_760", True),
    ("[N+](=O)[O-]", "opls_760", False),
    ("[NX3;H2][CX3]=O", "opls_237", True),
    ("[NX3;H1]([CX3]=O)[#6]", "opls_238", True),
    ("[NX3;H0]([CX3]=O)([#6])[#6]", "opls_239", True),
    ("[NX3][CX3]=O", "opls_239", False),
    (f"[NX3;H2;{_AM}]", "opls_900", True),
    (f"[NX3;H1;{_AM}]", "opls_901", True),
    (f"[NX3;H0;{_AM}]", "opls_902", True),
    ("[NX3;H2]", "opls_900", False),
    ("[NX3;H1]", "opls_901", False),
    ("[NX3]", "opls_902", False),
    ("[nX3]", "opls_542", False),
    ("[nX2]", "opls_520", False),
    ("[NX2]", "opls_520", False),
    ("[#7]", "opls_902", False),
    # ---- sulfur
    ("[SX2H1]c", "opls_734", True),
    ("[SX2H1]", "opls_200", True),
    ("[SX2]([#6])[SX2]", "opls_203", True),
    ("s", "opls_633", False),
    ("[SX2]([#6])[#6]", "opls_202", True),
    ("[SX4](=O)(=O)([O-])[OX2][CX4]", "clp_SO", True),
    ("[SX4](=O)(=O)([O-])[CX4;!$(CF)]", "clp_SO", True),
    ("[SX4](=O)(=O)[O-]", "clp_SO", False),
    ("[SX4](=O)(=O)([#6])[#6]", "opls_493", True),
    ("[SX3](=O)([#6])[#6]", "opls_496", True),
    ("[SX4,SX3]", "opls_493", False),
    ("[#16]", "opls_202", False),
    # ---- phosphorus
    ("[PX4](=O)([OX2])([OX2])[OX2]", "opls_440", True),
    ("[#15]", "opls_440", False),
    # ---- chlorine, bromine, iodine
    ("Cl[CX4;$(C(Cl)(Cl)(F)[#6,#1])]", "opls_151c", True),
    ("Cl[CX4;$(CF)]", "opls_151c", False),
    ("Cl[CX4;$(C(Cl)(Cl)Cl);!$(C[!#6;!#1;!Cl])]", "opls_151b", True),
    ("Cl[CX4;H1;$(C(Cl)Cl);!$(C[!#6;!#1;!Cl])]", "opls_151a", True),
    ("Cl[CX4;H2;!$(C[!#6;!#1;!Cl])]", "opls_151", True),
    ("Cl[c;$(c1ccccc1)]", "opls_264", True),
    ("Cl[CX3]", "opls_226", False),
    ("Cl", "opls_151", False),
    ("Br[c;$(c1ccccc1)]", "opls_730", True),
    ("Br[CX4;H2;!$(C[!#6;!#1;!Br])]", "opls_722", True),
    ("Br[CX4;$(C(Br)Br);!$(C[!#6;!#1;!Br])]", "opls_722a", True),
    ("Br", "opls_722", False),
    ("I[CX4;H1]([CX4])[CX4]", "opls_732", True),
    ("I", "opls_732", False),
]
#: H and F take their type from the atom they sit on: host type -> type (the exactness is the host's)
H_ON = {**{t: "opls_185" for t in ("opls_181", "opls_182", "opls_183", "opls_184")}, "opls_468": "opls_469", "opls_490": "opls_469",
        "opls_957": "opls_958", "opls_959": "opls_958", "opls_152": "opls_153", "opls_152d": "opls_153", "opls_152a": "opls_153a",
        "opls_152b": "opls_153b", "opls_152e": "opls_153b", "opls_152c": "opls_153c",
        **{t: "opls_759" for t in ("opls_755", "opls_756", "opls_757")}, "opls_762": "opls_763", "opls_764": "opls_763",
        "opls_765": "opls_763", **{t: "opls_911" for t in ("opls_903", "opls_904", "opls_905", "opls_906", "opls_907", "opls_908",
                                                           "opls_912", "opls_914")},
        "opls_443": "opls_444", "clp_CS4": "clp_HS4", "clp_CS3": "clp_HS3", "opls_189": "opls_190", "opls_193": "opls_194",
        "opls_145": "opls_146", "opls_147": "opls_146", "opls_277": "opls_279", "opls_141": "opls_144", "opls_142": "opls_144",
        "opls_143": "opls_144", "opls_227": "opls_144", "opls_925": "opls_926", "opls_154": "opls_155", "opls_167": "opls_168",
        "opls_268": "opls_270", "opls_237": "opls_240", "opls_238": "opls_241", "opls_900": "opls_909", "opls_901": "opls_910",
        "opls_200": "opls_204", "opls_734": "opls_204", "opls_542": "opls_545"}
F_ON = {"opls_961": "opls_965", "opls_962": "opls_965", "opls_963": "opls_965", "opls_964": "opls_965", "opls_725": "opls_726",
        "opls_718": "opls_719", "opls_727": "opls_728", "opls_720": "opls_721", "opls_957": "opls_956", "opls_959": "opls_956",
        "opls_960": "opls_956"}
#: carbons whose H is OPLS-AA's alkane H (opls_140) in the published models
PLAIN_H_HOSTS = frozenset({"opls_135", "opls_136", "opls_137", "opls_138", "opls_148", "opls_149", "opls_157", "opls_158", "opls_218",
                           "opls_206", "opls_207", "opls_209", "opls_210", "opls_211", "opls_213", "opls_214", "opls_215", "opls_217",
                           "opls_498", "opls_242", "opls_243", "opls_711", "opls_712"})
#: OPLS-AA's own cyclopropane carbons
SMALL_RING_TYPES = frozenset({"opls_711", "opls_712", "opls_713"})
#: H on a heteroatom whose type has no H of its own in the table: by the heteroatom's element
H_ON_ELEMENT = {"O": "opls_155", "N": "opls_909", "S": "opls_204", "P": "opls_155"}


@functools.lru_cache(maxsize=1)
def _compiled() -> list[tuple[Chem.Mol, str, bool, str]]:
    out = []
    for smarts, name, exact in RULES:
        patt = Chem.MolFromSmarts(smarts)
        if patt is None:  # pragma: no cover - a test compiles every rule
            raise AnyTypingError(f"bad typing rule {smarts!r}")
        out.append((patt, name, exact, smarts))
    return out


@dataclass
class Assignment:
    types: list[str]
    exact: list[bool]
    rules: list[str]                     # the pattern (or host rule) that typed each atom


def assign(mol: Chem.Mol) -> Assignment:
    """Type of every atom of ``mol`` (explicit hydrogens) by ``RULES``; ``AnyTypingError`` for what the tables cannot hold."""
    if any(a.GetTotalNumHs(includeNeighbors=False) > 0 for a in mol.GetAtoms() if a.GetSymbol() != "H"):
        raise AnyTypingError("the molecule needs explicit hydrogens (Chem.AddHs)")
    if len(Chem.GetMolFrags(mol)) != 1:
        raise AnyTypingError("one molecule or ion at a time (the SMILES has several fragments)")
    for a in mol.GetAtoms():
        if a.GetSymbol() not in ELEMENTS:
            raise AnyTypingError(f"atom {a.GetIdx()} ({a.GetSymbol()}) is not H, C, N, O, F, P, S, Cl, Br or I: the OPLS-AA tables "
                                 "here have no type for it, and no analogue either")
        if a.GetNumRadicalElectrons():
            raise AnyTypingError(f"atom {a.GetIdx()} ({a.GetSymbol()}) is a radical")
    n = mol.GetNumAtoms()
    types, exact, rules = [""] * n, [False] * n, [""] * n
    for patt, name, ex, smarts in _compiled():
        for (i, *_rest) in mol.GetSubstructMatches(patt, uniquify=False, maxMatches=100000):
            if not types[i] and mol.GetAtomWithIdx(i).GetSymbol() not in ("H", "F"):
                types[i], exact[i], rules[i] = name, ex, smarts
    ri = mol.GetRingInfo()
    for i in range(n):                                       # three- and four-membered rings: the types were published for open chains
        if exact[i] and types[i] not in SMALL_RING_TYPES and (ri.IsAtomInRingOfSize(i, 3) or ri.IsAtomInRingOfSize(i, 4)):
            exact[i], rules[i] = False, f"{rules[i]}, in a small ring"
    for a in mol.GetAtoms():
        i, sym = a.GetIdx(), a.GetSymbol()
        if sym not in ("H", "F"):
            if not types[i]:
                raise AnyTypingError(f"atom {i} ({sym}) is bonded in a way no typing rule covers (an isocyanide, for example)")
            continue
        nb = a.GetNeighbors()
        if len(nb) != 1:
            raise AnyTypingError(f"atom {i} ({sym}) is not bonded to exactly one atom")
        host, hsym = types[nb[0].GetIdx()], nb[0].GetSymbol()
        if not host:
            raise AnyTypingError(f"atom {i} ({sym}) sits on another H or F")
        if sym == "F":
            t = F_ON.get(host)
            if t:
                types[i], exact[i], rules[i] = t, exact[nb[0].GetIdx()], f"F on {host}"
            elif hsym == "C" and nb[0].GetDegree() == 3:
                types[i], exact[i], rules[i] = "opls_719", False, "F on an sp2 carbon: the aromatic F"
            else:
                types[i], exact[i], rules[i] = "opls_965", False, f"F on {hsym}: the perfluoroalkyl F"
        else:
            t = H_ON.get(host)
            if t:
                types[i], exact[i], rules[i] = t, exact[nb[0].GetIdx()], f"H on {host}"
            elif hsym == "C":
                arom = nb[0].GetIsAromatic()
                alpha = nb[0].GetDegree() == 4 and any(x.GetSymbol() == "C" and x.GetDegree() == 3 and any(
                    y.GetSymbol() == "O" and y.GetDegree() == 1 for y in x.GetNeighbors()) and not any(
                    y.GetSymbol() in ("O", "N") and y.GetDegree() > 1 for y in x.GetNeighbors()) for x in nb[0].GetNeighbors())
                if arom:
                    types[i], exact[i], rules[i] = "opls_146", exact[nb[0].GetIdx()], "H on an aromatic carbon"
                elif alpha:
                    types[i], exact[i], rules[i] = "opls_282", exact[nb[0].GetIdx()], "H on the carbon beside a ketone or aldehyde C=O"
                else:
                    plain = host in PLAIN_H_HOSTS
                    types[i], exact[i], rules[i] = "opls_140", plain and exact[nb[0].GetIdx()], f"H on {host}: the alkane H"
            elif hsym in H_ON_ELEMENT:
                types[i], exact[i], rules[i] = H_ON_ELEMENT[hsym], False, f"H on {host}: the nearest H on {hsym}"
            else:
                raise AnyTypingError(f"atom {i} (H) sits on {hsym}, which has no H type")
    return Assignment(types, exact, rules)


# -------------------------------------------------------------------------------------------- bonded lookups
@dataclass(frozen=True)
class Found:
    style: str
    coeffs: tuple[float, ...]
    label: str
    source: str
    status: str


def _alternatives(atom: Chem.Atom, own: str) -> list[str]:
    """Classes to try for ``atom``, its own first, then the nearest classes of the same element."""
    sym, deg = atom.GetSymbol(), atom.GetDegree()
    alt: list[str]
    if sym == "C":
        if atom.GetIsAromatic():
            alt = ["CA"]
        elif deg == 4:
            alt = ["CT"]
        elif deg == 3:
            alt = ["C_2", "C", "CM"] if any(x.GetSymbol() == "O" and x.GetDegree() == 1 for x in atom.GetNeighbors()) else ["CM", "CA", "C_2"]
        else:
            alt = ["CZ"]
    elif sym == "H":
        host = atom.GetNeighbors()[0] if atom.GetDegree() else None
        hs = host.GetSymbol() if host is not None else "C"
        alt = {"O": ["HO"], "N": ["H"], "S": ["HS"]}.get(hs, ["HA", "HC"] if host is not None and host.GetIsAromatic() else ["HC"])
    elif sym == "O":
        alt = ["OH", "OS"] if deg == 2 and any(x.GetSymbol() == "H" for x in atom.GetNeighbors()) else (["OS"] if deg == 2 else ["O_2", "O", "O2", "OY", "ON"])
    elif sym == "N":
        alt = ["NZ"] if deg == 1 else (["NC", "NA"] if atom.GetIsAromatic() or deg == 2 else ["NT", "N", "NO"])
    elif sym == "S":
        alt = ["S", "SH"] if deg <= 2 else ["SY2", "SZ", "S"]
    else:
        alt = [sym]
    return list(dict.fromkeys([c for c in (own, *alt) if c]))


#: classes an end carbon of an angle or torsion may also be read as: any carbon class, the commonest first
_END_ALTERNATIVES = {"C": ("CT", "CA", "CM", "C_2", "C")}


def _keys(classes: tuple[str, ...]):
    yield classes
    yield classes[::-1]


def _general_term(kind: str, classes: tuple[str, ...]):
    """(key, value) of the general table for ``classes`` as OPLS-AA looks a term up: both ways round, torsions then with the ends open."""
    g = general()
    table = g[{"bond": "bonds", "angle": "angles", "dihedral": "propers"}[kind]]
    for k in _keys(classes):
        if k in table:
            return k, table[k]
    if kind == "dihedral":
        a, b, c, d = classes
        for k in ((a, b, c, ""), ("", b, c, d), (d, c, b, ""), ("", c, b, a), ("", b, c, ""), ("", c, b, "")):
            if k in table:
                return k, table[k]
    return None


def _coeffs(kind: str, value) -> tuple[str, tuple[float, ...]]:
    if kind == "bond":
        r, k = value
        return "harmonic", (k / 2.0 / KJ / 100.0, r * 10.0)
    if kind == "angle":
        th, k = value
        return "harmonic", (k / 2.0 / KJ, round(math.degrees(th), 6))
    return "opls", tuple(float(x) for x in value)


@functools.cache
def _mean_constant(kind: str, e1: str, e2: str = "") -> tuple[float, int]:
    """(mean published force constant in LAMMPS units, how many entries): bonds between elements ``e1`` and ``e2``, angles
    about ``e1``; over the whole table when no entry fits."""
    g = general()
    el = g["element"]
    if kind == "bond":
        ks = [k for (a, b), (_r, k) in g["bonds"].items() if {el.get(a), el.get(b)} == {e1, e2}]
        ks = ks or [k for _key, (_r, k) in g["bonds"].items()]
        return float(np.mean(ks)) / 2.0 / KJ / 100.0, len(ks)
    ks = [k for (_a, b, _c), (_t, k) in g["angles"].items() if el.get(b) == e1]
    ks = ks or [k for _key, (_t, k) in g["angles"].items()]
    return float(np.mean(ks)) / 2.0 / KJ, len(ks)


@functools.cache
def _mean_torsion(c1: str, c2: str) -> tuple[tuple[float, float, float, float], int]:
    """(term-by-term median V1..V4, how many) of the published torsions about a ``c1``-``c2`` bond; zeros when there is none. The
    median, because a few large terms of special groups would pull a mean away from what a plain torsion about such a bond looks like."""
    vs = [v for (_a, b, c, _d), v in general()["propers"].items() if (b, c) in ((c1, c2), (c2, c1))]
    if not vs:
        return (0.0, 0.0, 0.0, 0.0), 0
    return tuple(float(x) + 0.0 for x in np.median(np.array(vs), axis=0).round(4)), len(vs)   # type: ignore[return-value]


def _measure(kind: str, pos: np.ndarray, idx: tuple[int, ...]) -> float:
    if kind == "bond":
        return float(np.linalg.norm(pos[idx[0]] - pos[idx[1]]))
    u, v = pos[idx[0]] - pos[idx[1]], pos[idx[2]] - pos[idx[1]]
    norm = float(np.linalg.norm(u) * np.linalg.norm(v))
    if norm < 1e-6:
        raise AnyTypingError("two bonded atoms are at the same place: the molecule needs a 3D conformer")
    return float(np.degrees(np.arccos(np.clip(np.dot(u, v) / norm, -1.0, 1.0))))


class _Lookup:
    """Bonded terms of one molecule: looks each term up, remembers what it gave each label."""

    def __init__(self, mol: Chem.Mol, asg: Assignment, pos: np.ndarray, geometry: str, fccf: str, ether: str | None = None):
        self.mol, self.asg, self.pos, self.geometry, self.fccf, self.ether = mol, asg, pos, geometry, fccf, ether
        self.recs = [type_record(t) for t in asg.types]
        self.fb: dict[tuple[str, tuple[str, ...]], list[tuple[int, ...]]] = {}     # generic bonds and angles: their atoms

    def _pf(self, kind: str, types: tuple[str, ...]) -> Found | None:
        if not all(t in PF.TYPES for t in types):
            return None
        try:
            if kind == "bond":
                t = PF.bond_parameters(*types)
            elif kind == "angle":
                t = PF.angle_parameters(*types)
            else:
                t = PF.dihedral_parameters(*types, fccf=self.fccf, ether=self.ether)
        except PF.PFTypingError:
            return None
        return Found(t.style, tuple(t.coeffs), t.label, t.source + (f"; TRANSFER: {t.transfer}" if t.transfer else ""),
                     TRANSFERRED if t.transfer else PUBLISHED)

    def _sulf(self, kind: str, idx: tuple[int, ...]) -> Found | None:
        if not any(self.asg.types[i] in SULF_TYPES for i in idx):
            return None
        cls = tuple(self.recs[i].cls if self.asg.types[i] in SULF_TYPES else {"C": "CT", "H": "HC"}.get(self.recs[i].element, "?")
                    for i in idx)
        table = {"bond": SULF_BONDS, "angle": SULF_ANGLES, "dihedral": SULF_DIHEDRALS}[kind]
        for k in _keys(cls):
            if k in table:
                *val, line = table[k]
                src = f"CL&P il.ff line {line} (alkylsulfates and alkylsulfonates; Canongia Lopes, Pádua, Shimizu 2008, doi:10.1021/jp800281e)"
                if kind == "bond":
                    return Found("harmonic", (val[1] / 2.0 / KJ, val[0]), "clp " + "-".join(k), src, PUBLISHED)
                if kind == "angle":
                    return Found("harmonic", (val[1] / 2.0 / KJ, val[0]), "clp " + "-".join(k), src, PUBLISHED)
                return Found("opls", tuple(x / KJ + 0.0 for x in val[0]), "clp " + "-".join(k), src, PUBLISHED)
        return None

    def find(self, kind: str, idx: tuple[int, ...]) -> Found:
        types = tuple(self.asg.types[i] for i in idx)
        own = tuple(self.recs[i].cls for i in idx)
        all_exact = all(self.asg.exact[i] for i in idx)
        hit = self._pf(kind, types) or self._sulf(kind, idx)
        if hit:
            if hit.status == PUBLISHED and not all_exact:
                return Found(hit.style, hit.coeffs, hit.label + " ~", f"{MARK_ANALOGY}: an atom of this term is typed by analogy; the "
                             f"term itself is {hit.source}", ANALOGY)
            return hit
        if all(own):
            got = _general_term(kind, own)
            if got:
                key, val = got
                style, co = _coeffs(kind, val)
                name = "-".join(x or "X" for x in key)
                src = f"OPLS-AA {kind} {name}: {FOYER_CITE}"
                if all_exact:
                    return Found(style, co, name, src, PUBLISHED)
                return Found(style, co, name + " ~", f"{MARK_ANALOGY}: an atom of this term is typed by analogy; the term itself is {src}",
                             ANALOGY)
        atoms = [self.mol.GetAtomWithIdx(i) for i in idx]
        alts = [_alternatives(a, c) for a, c in zip(atoms, own)]
        if kind != "bond":                                   # the ends matter least: an end carbon may be any carbon class
            for e in (0, -1):
                alts[e] = list(dict.fromkeys([*alts[e], *_END_ALTERNATIVES.get(atoms[e].GetSymbol(), ())]))
        for cand in itertools.product(*alts):
            if cand == own:
                continue
            got = _general_term(kind, cand)
            if got:
                key, val = got
                style, co = _coeffs(kind, val)
                name = "-".join(x or "X" for x in key)
                return Found(style, co, f"{'-'.join(c or '?' for c in own)} as {name}",
                             f"{MARK_ANALOGY} with OPLS-AA {kind} {name} ({FOYER_CITE}): no term for {'-'.join(c or '?' for c in own)}", ANALOGY)
        return self._generic(kind, idx, own, atoms)

    def _generic(self, kind: str, idx, own, atoms) -> Found:
        name = "-".join(c or a.GetSymbol() for c, a in zip(own, atoms))
        if kind == "dihedral":
            b, c = own[1] or _alternatives(atoms[1], "")[0], own[2] or _alternatives(atoms[2], "")[0]
            v, n = _mean_torsion(b, c)
            if not n:
                b, c = _alternatives(atoms[1], "")[0], _alternatives(atoms[2], "")[0]
                v, n = _mean_torsion(b, c)
            how = (f"the term-by-term median of the {n} published OPLS-AA torsions about a {b}-{c} bond" if n else
                   f"zero: the table has no torsion about a {b}-{c} bond")
            return Found("opls", v, f"generic {name}", f"{MARK_GENERIC} torsion, {how} ({FOYER_CITE}); fit it to a scan", GENERIC)
        label = f"generic {name}"
        self.fb.setdefault((kind, (label,)), []).append(tuple(idx))
        if kind == "bond":
            k, n = _mean_constant("bond", *sorted((atoms[0].GetSymbol(), atoms[1].GetSymbol())))
            return Found("harmonic", (k, 0.0), label, f"{MARK_GENERIC} bond: the length from this molecule's {self.geometry} geometry, "
                         f"the constant the mean of {n} published OPLS-AA bonds of these elements ({FOYER_CITE})", GENERIC)
        k, n = _mean_constant("angle", atoms[1].GetSymbol())
        return Found("harmonic", (k, 0.0), label, f"{MARK_GENERIC} angle: the angle from this molecule's {self.geometry} geometry, the "
                     f"constant the mean of {n} published OPLS-AA angles about this element ({FOYER_CITE})", GENERIC)

    def rest_values(self) -> dict[tuple[str, str], float]:
        """(kind, label) -> the mean length or angle of a generic term over all its atoms in this geometry."""
        return {(kind, label): float(np.mean([_measure(kind, self.pos, i) for i in idxs]))
                for (kind, (label,)), idxs in self.fb.items()}


# ------------------------------------------------------------------------------------------------- the molecule
def _planar_impropers(mol: Chem.Mol, asg: Assignment) -> list[tuple[tuple[int, int, int, int], Found]]:
    """Impropers that keep sp2 centres flat: OPLS-AA's aromatic term for ring and alkene carbons and planar N, the carbonyl term for a
    carbon or nitrogen with a doubly bonded O."""
    k_ar, d_ar, n_ar = O.lammps_improper_ca()
    v_co, line_co = PF.CLP_IMPROPERS[("CF", "O2", "CO", "O2")]
    ar_src = f"GROMACS oplsaa.ff/ffbonded.itp line {O.IMPROPER_CA_LINE} (improper_Z_CA_X_Y)"
    co_src = (f"the carbonyl improper as CL&P il.ff line {line_co} carries it (V2 = {v_co[1]} kJ/mol, which il.ff cites to AMBER, "
              "J. Am. Chem. Soc. 1995, 117, 5179)")
    out = []
    for a in mol.GetAtoms():
        if a.GetDegree() != 3 or a.GetSymbol() not in ("C", "N"):
            continue
        i = a.GetIdx()
        nb = sorted(x.GetIdx() for x in a.GetNeighbors())
        oxo = [x.GetIdx() for x in a.GetNeighbors() if x.GetSymbol() == "O" and x.GetDegree() == 1]
        t = asg.types[i]
        if a.GetSymbol() == "C" and type_record(t).cls == "CA" and asg.exact[i]:
            out.append(((nb[0], nb[1], i, nb[2]), Found("cvff", (k_ar, d_ar, n_ar), "Z-CA-X-Y", ar_src, PUBLISHED)))
        elif a.GetSymbol() == "C" and oxo:
            rest = [x for x in nb if x != oxo[0]]
            if asg.exact[i]:
                out.append(((rest[0], rest[1], i, oxo[0]), Found("cvff", (v_co[1] / 2.0 / KJ, -1, 2), "X-X-C-O", co_src, PUBLISHED)))
            else:
                out.append(((rest[0], rest[1], i, oxo[0]), Found("cvff", (v_co[1] / 2.0 / KJ, -1, 2), "X-X-C-O ~",
                            f"{MARK_ANALOGY}: a carbonyl carbon typed by analogy takes {co_src}", ANALOGY)))
        elif a.GetSymbol() == "C" or a.GetIsAromatic():
            out.append(((nb[0], nb[1], i, nb[2]), Found("cvff", (k_ar, d_ar, n_ar), "Z-CA-X-Y ~",
                        f"{MARK_ANALOGY}: an sp2 atom outside a plain benzene ring takes {ar_src}", ANALOGY)))
        elif a.GetSymbol() == "N" and len(oxo) == 2:
            out.append(((oxo[0], oxo[1], i, next(x for x in nb if x not in oxo)), Found(
                "cvff", (v_co[1] / 2.0 / KJ, -1, 2), "O-O-N-X ~", f"{MARK_ANALOGY}: a nitro N takes {co_src}", ANALOGY)))
        elif a.GetSymbol() == "N" and any(x.GetSymbol() == "C" and x.GetDegree() == 3 and any(
                y.GetSymbol() == "O" and y.GetDegree() == 1 for y in x.GetNeighbors()) for x in a.GetNeighbors()):
            out.append(((nb[0], nb[1], i, nb[2]), Found("cvff", (k_ar, d_ar, n_ar), "X-X-N-X ~",
                        f"{MARK_ANALOGY}: an amide N takes {ar_src}", ANALOGY)))
    return out


def _from_pf(tm) -> None:
    """Mark a molecule ``oplsaa-pf`` typed as this force field's, grade included (nothing else changes)."""
    tm.options["oplsaa_pf_tier"] = tm.tier
    # the O of a hydrofluoroether is QuantaBench's mean of two published ones (FF-1f): a transfer, not a published value
    tm.options["atom_status"] = [TRANSFERRED if PF.TYPES[t].family == "hfe" else PUBLISHED for t in tm.atom_types]
    tm.options["charges"] = {"scheme": "published", "label": "the types' published charges (oplsaa-pf)", "status": PUBLISHED}
    tm.notes.insert(0, f"{KEY}: oplsaa-pf types this molecule, and its parameters are used unchanged")
    _grade(tm)


def type_any(mol: Chem.Mol, name: str = "", smiles: str = "", *, fccf: str = O.FCCF_DEFAULT, charges: str = "auto",
             charge_timeout: float = 3600.0, ether: str | None = None):
    """The ``oplsaa-any`` typing of ``mol`` (explicit H, one conformer) as a ``TypedMolecule``.

    ``charges``: ``auto`` (published where the tables give them for every atom, else computed: scaled CM5 with xtb, MMFF94
    charges without), ``published`` (the tables' charges or an error), or a scheme of ``md.ff_charges`` (``cm5``, ``cm5x1.2``,
    ``gfn2``, ``mmff``: computed, whatever the tables have). ``ether``: the torsions beside a perfluoroether O
    (``md.oplsaa_pf.PFE_TORSION_SETS``). None: the default of ``oplsaa-pf`` for a molecule it types, whatever the charges; the published set for any
    other, so also for a perfluoroether with its O in a ring (the refit is of open chains)."""
    from . import forcefield as F

    try:
        charge_choice(charges)
    except ValueError as exc:
        raise F.ForceFieldError(f"charges {charges!r}: choose from {', '.join(CHARGE_CHOICES)}, or cm5x<number> ({exc})") from exc
    chosen = ether is not None
    try:
        ether = PF.check_pfe_torsions(ether)
        if not chosen:                                                    # a perfluoroether's own default, with computed charges too
            ether = PF.default_pfe_torsions(PF.assign(mol).types)
    except PF.PFTypingError:
        pass                                                              # not a molecule of the PF tables: the published set
    except ValueError as exc:
        raise F.ForceFieldError(str(exc)) from exc
    smiles = smiles or Chem.MolToSmiles(Chem.RemoveHs(mol))
    name = name or smiles
    if charges in ("auto", "published"):
        try:
            tm = F.type_oplsaa_pf(mol, name, smiles, fccf, ether if chosen else None)
        except F.ForceFieldError:
            tm = None
        if tm is not None:
            tm.forcefield = KEY
            tm.label = f"{LABEL}; here identical to {tm.label}"
            _from_pf(tm)
            return tm
    try:
        asg = assign(mol)
    except AnyTypingError as exc:
        raise F.ForceFieldError(f"{KEY}: {exc}") from exc
    recs = [type_record(t) for t in asg.types]
    formal = Chem.GetFormalCharge(mol)
    pos = np.array(mol.GetConformer().GetPositions(), dtype=float) if mol.GetNumConformers() else np.zeros((mol.GetNumAtoms(), 3))
    geometry = "MMFF94s" if mol.GetNumConformers() else "missing"
    # ---- charges
    table_q = [r.charge for r in recs]
    table_ok = (all(q is not None for q in table_q) and all(asg.exact) and abs(sum(table_q) - formal) < 1e-6)
    notes: list[str] = []
    refs: list[str] = []
    if charges == "published" or (charges == "auto" and table_ok):
        if not table_ok:
            why = ("an atom is typed by analogy" if not all(asg.exact) else f"they sum to {sum(q or 0.0 for q in table_q):+.3f} e, "
                   f"not {formal:+d}")
            raise F.ForceFieldError(f"{KEY}: the tables' charges cannot be used for this molecule ({why}); use computed charges")
        q = np.array(table_q, dtype=float)
        qinfo = {"scheme": "published", "label": "the types' published charges", "status": PUBLISHED}
    else:
        scheme = charges
        if scheme == "auto":
            scheme = "cm5" if Q.xtb_available()[0] else "mmff"
            if scheme == "mmff":
                notes.append("charges: xtb is not installed, so MMFF94 charges stand in for CM5 charges")
        try:
            got = Q.compute(mol, scheme, timeout=charge_timeout)
        except Q.ChargeError as exc:
            raise F.ForceFieldError(f"{KEY}: {exc}") from exc
        q = got.charges
        if got.positions is not None:
            pos, geometry = got.positions, got.geometry
        notes += [f"charges: {x}" for x in got.notes]
        refs += got.references
        why = ("asked for" if charges != "auto" else "an atom is typed by analogy" if not all(asg.exact) else
               "the tables' charges do not add up to the molecule's charge")
        qinfo = {"scheme": got.method, "label": got.label, "status": COMPUTED, "why": why, "requested": charges}
    # ---- the molecule
    bonds, angles, dihedrals = F._topology(mol)
    lj = {r.name: F.LJType(r.name, r.element, r.mass, r.epsilon_kcal, r.sigma_A, r.source) for r in recs}
    tm = F.TypedMolecule(
        name=name, smiles=smiles, forcefield=KEY, label=LABEL, elements=[a.GetSymbol() for a in mol.GetAtoms()], positions=pos,
        atom_types=list(asg.types), charges=np.array(q, dtype=float), lj_types=lj,
        styles={"bond": "harmonic", "angle": "harmonic", "dihedral": "opls", "improper": "cvff"},
        mixing=O.MIXING, special_lj=O.SPECIAL_LJ, special_coul=O.SPECIAL_COUL, formal_charge=formal,
        versions={"oplsaa_general": f"foyer {O.FOYER_COMMIT[:10]}", "oplsaa_pf_tables": f"GROMACS {O.GROMACS_COMMIT[:10]}, CL&P {PF.CLP_COMMIT[:10]}"})
    look = _Lookup(mol, asg, pos, geometry, fccf, ether)
    for kind, terms, table, store in (("bond", bonds, tm.bond_types, tm.bonds), ("angle", angles, tm.angle_types, tm.angles),
                                      ("dihedral", dihedrals, tm.dihedral_types, tm.dihedrals)):
        for idx in terms:
            f = look.find(kind, tuple(idx))
            table.setdefault(f.label, F.TermType(f.style, list(f.coeffs), f.source))
            store.append((*idx, f.label))
    try:
        rest = look.rest_values()
    except AnyTypingError as exc:
        raise F.ForceFieldError(f"{KEY}: {exc} (generic bonds and angles take their lengths and angles from it)") from exc
    for (kind, label), value in rest.items():
        t = (tm.bond_types if kind == "bond" else tm.angle_types)[label]
        t.coeffs[1] = round(value, 4 if kind == "bond" else 2)
    for idx, f in _planar_impropers(mol, asg):
        tm.improper_types.setdefault(f.label, F.TermType(f.style, list(f.coeffs), f.source))
        tm.impropers.append((*idx, f.label))
    if any(t.style == "fourier" for t in tm.dihedral_types.values()):
        for lbl, t in list(tm.dihedral_types.items()):
            if t.style == "opls":
                tm.dihedral_types[lbl] = F.TermType("fourier", list(PF.opls_to_fourier(tuple(t.coeffs))),
                                                    t.source + "; written as the equivalent fourier series")
        tm.styles["dihedral"] = "fourier"
    tm.options["atom_status"] = [PUBLISHED if e else ANALOGY for e in asg.exact]
    tm.options["atom_rules"] = list(asg.rules)
    if {"clp_OS4", "clp_OS3"} & set(asg.types):
        notes.append(HEAD_NOTE)
        refs.append(TANG2014)
    tm.options["charges"] = qinfo
    tm.options["geometry"] = geometry
    tm.notes += notes
    keys = [O.REFERENCES["jorgensen1996"]] + [r.reference for r in recs if r.reference] + refs + [
        f"{general()['source']} (MIT, Copyright (c) 2015 Vanderbilt University): the general OPLS-AA table"]
    tm.references = list(dict.fromkeys(keys))
    F._fccf_record(tm, fccf)
    F._ether_record(tm, ether, chosen=chosen)
    _grade(tm)
    return tm


# ------------------------------------------------------------------------------------- provenance and grade
def status_of(source: str) -> str:
    """The status a parameter's source text carries."""
    if MARK_GENERIC in source:
        return GENERIC
    if MARK_ANALOGY in source:
        return ANALOGY
    return TRANSFERRED if "TRANSFER:" in source else PUBLISHED


def term_status(tm, kind: str, label: str) -> str:
    """The status of a bonded type of ``tm``: ``status_of`` its source, or overridden (``after_overrides``)."""
    if label in (tm.options.get("overridden") or {}).get(kind, ()):
        return OVERRIDDEN
    return status_of(getattr(tm, f"{kind}_types")[label].source)


def before_overrides(tm) -> dict:
    """What ``after_overrides`` compares with: the Lennard-Jones, torsion and charge values as they are now."""
    return {"lj": {k: (t.sigma, t.epsilon, t.source) for k, t in tm.lj_types.items()},
            "dihedral": {k: (list(t.coeffs), t.source) for k, t in tm.dihedral_types.items()}, "charges": np.array(tm.charges, dtype=float)}


def after_overrides(tm, before: dict) -> None:
    """Grade ``tm`` again after ``TypedMolecule.apply_overrides``: a value that changed is ``overridden``, and one that an overrides
    file only repeats (an unedited template) keeps its source and its status."""
    was = tm.options.get("overridden") or {}
    over = {"lj": set(was.get("lj", ())), "dihedral": set(was.get("dihedral", ())), "charges": bool(was.get("charges"))}
    for k, t in tm.lj_types.items():
        sigma, eps, source = before["lj"][k]
        if t.source != source:
            if abs(t.sigma - sigma) < 1e-4 and abs(t.epsilon - eps) < 1e-5:
                t.source = source
            else:
                over["lj"].add(k)
    for k, t in tm.dihedral_types.items():
        old = before["dihedral"].get(k)
        if old and t.source != old[1]:
            if len(t.coeffs) == len(old[0]) and np.allclose(t.coeffs, old[0], atol=1.1e-4):
                t.source = old[1]
            else:
                over["dihedral"].add(k)
    over["charges"] = over["charges"] or not np.allclose(tm.charges, before["charges"], atol=1e-4)
    tm.options["overridden"] = {"lj": sorted(over["lj"]), "dihedral": sorted(over["dihedral"]), "charges": over["charges"]}
    _grade(tm)


def _computed_charges(tm) -> str:
    """The charge model of a force field whose charges a program computes; "" for the others."""
    from . import forcefield as F

    if tm.forcefield in ("openff", "gaff2"):
        return "AM1-BCC"
    lpg = (tm.options or {}).get("ligpargen") or {}
    if lpg or tm.forcefield in F.LIGPARGEN_FFS:
        return str(lpg.get("charges") or "1.14*CM1A-LBCC") + (", averaged" if lpg.get("charges_averaged") else "")
    return ""


def stated(tm):
    """``tm`` with the statuses its own typing does not record, for a molecule of any force field: the user's overrides, the O of a
    hydrofluoroether, its fitted C-O-C angle, and charges that a program computed (AM1-BCC, 1.14*CM1A-LBCC). ``tm`` itself is not changed."""
    from . import forcefield as F

    for label, t in tm.angle_types.items():
        if label.startswith("hfe ") and "TRANSFER:" not in t.source:      # fitted here, and the source text does not carry the mark a torsion's has
            marked = replace(t, source=f"{t.source}; TRANSFER: {PF.HFE_WHY}")
            tm = replace(tm, angle_types={**tm.angle_types, label: marked})
            break
    if tm.forcefield == KEY:
        return tm
    o = dict(tm.options or {})
    if tm.forcefield == "oplsaa-pf" and not o.get("atom_status"):
        o["atom_status"] = [TRANSFERRED if t in PF.TYPES and PF.TYPES[t].family == "hfe" else PUBLISHED for t in tm.atom_types]
    if (model := _computed_charges(tm)) and not o.get("charges"):
        o["charges"] = {"scheme": model, "label": f"{model} charges", "status": COMPUTED}
    if tm.overrides and not o.get("overridden"):
        labels = [k.removeprefix("dihedral ") for k in tm.overrides if k.startswith("dihedral ")]
        o["overridden"] = {"lj": [t for t in tm.lj_types if t in tm.overrides], "charges": any(k.startswith("charge") for k in tm.overrides),
                           "dihedral": [k for k in tm.dihedral_types if any(F._same_dihedral(x, k) for x in labels)]}
    return replace(tm, options=o)


def charge_model(tm) -> dict:
    """Where the charges of ``tm`` are from (``label``, ``status``), in one place for the provenance table and every line that says it."""
    o = stated(tm).options
    if (o.get("overridden") or {}).get("charges"):
        return {"label": "the user's overrides", "status": OVERRIDDEN}
    return o.get("charges") or {"scheme": "published", "label": "the force field's own charges", "status": PUBLISHED}


def provenance(tm) -> list[dict]:
    """One row per parameter of ``tm``: kind, name, where it is used, value, unit, source, status (``stated``). Works for a molecule of any
    force field; for those typed elsewhere every table value counts as published unless its source says otherwise."""
    tm = stated(tm)
    rows: list[dict] = []
    atom_status = tm.options.get("atom_status") or [PUBLISHED] * tm.n_atoms
    over = tm.options.get("overridden") or {}
    atom_status = [OVERRIDDEN if t in over.get("lj", ()) else s for t, s in zip(tm.atom_types, atom_status)]
    for name, t in tm.lj_types.items():
        atoms = [i for i, x in enumerate(tm.atom_types) if x == name]
        st = sorted({atom_status[i] for i in atoms}, key=STATUSES.index)
        rules = tm.options.get("atom_rules") or []
        how = "; ".join(dict.fromkeys(rules[i] for i in atoms if i < len(rules) and atom_status[i] != PUBLISHED))
        for s in st:
            n = sum(1 for i in atoms if atom_status[i] == s)
            rows.append({"kind": "lj", "name": name, "count": n, "value": [round(t.sigma, 5), round(t.epsilon, 6)],
                         "unit": "sigma Å, epsilon kcal/mol", "status": s,
                         "source": t.source if s not in FALLBACKS else f"{MARK_ANALOGY}: the nearest OPLS-AA type by element, hybridisation "
                                   f"and neighbours (rule {how or 'see atom_rules'}); the type itself is {t.source}"})
    qi = charge_model(tm)
    by_type: dict[tuple[str, float], int] = {}
    for t, q in zip(tm.atom_types, tm.charges):
        by_type[(t, round(float(q), 4))] = by_type.get((t, round(float(q), 4)), 0) + 1
    for (t, q), n in by_type.items():
        src = ("replaced by the user's overrides (listed below)" if qi["status"] == OVERRIDDEN else tm.lj_types[t].source if qi["status"] == PUBLISHED else
               f"computed: {qi['label']}" + (f" (why not the tables' charges: {qi['why']})" if qi.get("why") else ""))
        rows.append({"kind": "charge", "name": t, "count": n, "value": q, "unit": "e", "status": qi["status"], "source": src})
    for kind, terms, types, k, unit in (("bond", tm.bonds, tm.bond_types, 2, "K kcal/mol/Å², r0 Å"),
                                        ("angle", tm.angles, tm.angle_types, 3, "K kcal/mol/rad², θ0 degrees"),
                                        ("dihedral", tm.dihedrals, tm.dihedral_types, 4, "V1..V4 kcal/mol (opls) or K, n, phase (fourier)"),
                                        ("improper", tm.impropers, tm.improper_types, 4, "K kcal/mol, d, n (cvff)")):
        count: dict[str, int] = {}
        for t in terms:
            count[t[k]] = count.get(t[k], 0) + 1
        for label, t in types.items():
            rows.append({"kind": kind, "name": label, "count": count.get(label, 0), "value": [round(float(c), 5) for c in t.coeffs],
                         "unit": unit, "status": term_status(tm, kind, label), "source": t.source})
    for name, v in (tm.overrides or {}).items():
        rows.append({"kind": "override", "name": name, "count": 1, "value": {k: x for k, x in v.items() if k != "source"}, "unit": "",
                     "status": OVERRIDDEN, "source": str(v.get("source", "")) or "user override"})
    return rows


def summary(tm) -> dict:
    """Counts behind the grade: per kind and status, instances in the molecule (an atom's Lennard-Jones type, an atom's charge, a bond...)."""
    out: dict[str, dict[str, int]] = {}
    for r in provenance(tm):
        if r["kind"] == "override":
            continue
        out.setdefault(r["kind"], {}).setdefault(r["status"], 0)
        out[r["kind"]][r["status"]] += r["count"]
    return out


def grade(tm) -> tuple[str, str]:
    """(grade, one sentence saying why) of ``tm``: ``GRADES``."""
    s = summary(tm)
    scored = [k for k in ("lj", "bond", "angle", "dihedral", "improper") if k in s]
    total = sum(sum(s[k].values()) for k in scored)
    fb = sum(s[k].get(x, 0) for k in scored for x in FALLBACKS)
    computed = s.get("charge", {}).get(COMPUTED, 0)
    tr = sum(s[k].get(TRANSFERRED, 0) for k in scored)
    ov = sum(s[k].get(OVERRIDDEN, 0) for k in scored)
    qov = s.get("charge", {}).get(OVERRIDDEN, 0)
    share = fb / total if total else 0.0
    if not (fb or computed or tr or ov or qov):
        g = GRADE_PUBLISHED
        why = f"all {total} Lennard-Jones types and bonded terms and all charges are published values"
    else:
        g = GRADE_MOSTLY if share >= 0.5 else GRADE_SOME
        bits = []
        if fb:
            bits.append(f"{fb} of {total} Lennard-Jones types and bonded terms are fallbacks ({100 * share:.0f} %)")
        if tr:
            bits.append(f"{tr} of {total} are transfers or QuantaBench's own fits that oplsaa-pf labels (docs/FORCEFIELDS.md)")
        if ov or qov:
            bits.append((f"{ov} of {total} are replaced by the user's overrides" if ov else "") + (" and " if ov and qov else "")
                        + ("the charges are the user's overrides" if qov else ""))
        if computed:
            bits.append(f"the charges are computed ({(stated(tm).options.get('charges') or {}).get('label', '')})")
        why = "; ".join(bits)
    return g, why


def _grade(tm) -> None:
    """Write the grade into ``tm``: tier, recipe, options, the first note and the first words of the label (again after overrides)."""
    g, why = grade(tm)
    if tm.options.get("grade"):
        tm.label = tm.label.split(": ", 1)[-1]
        tm.notes = [x for x in tm.notes if not x.startswith("parameter grade: ")]
    tm.label = f"{HEADS[g]}: {tm.label}"
    tm.tier, tm.recipe = g, why
    tm.options["grade"] = g
    tm.options["grade_why"] = why
    tm.options["grade_counts"] = summary(tm)
    tm.notes.insert(0, f"parameter grade: {g.upper()} ({why}). {GRADES[g][0].upper() + GRADES[g][1:]}")


def grade_lines(tm) -> list[str]:
    """What a README says about the grade (empty for other force fields)."""
    if tm.forcefield != KEY or not tm.options.get("grade"):
        return []
    g = tm.options["grade"]
    out = [f"Parameter grade: {g.upper()}: {tm.options.get('grade_why', '')}."]
    out.append(f"That means: {GRADES[g]}." + ("" if g == GRADE_PUBLISHED else " Do not quote results of this run as from a validated "
                                              "force field."))
    return out


# --------------------------------------------------------------------------------------- torsions to fit
def torsions_to_fit(tm, mol: Chem.Mol | None = None) -> list[dict]:
    """The fallback torsions of ``tm`` grouped by the bond they turn about, the ones to fit first at the top: generic before analogy,
    chain bonds before ring bonds, and the bond that moves the most atoms first (the smaller side's heavy atoms)."""
    n = tm.n_atoms
    nbrs: dict[int, set[int]] = {i: set() for i in range(n)}
    for i, j, _t in tm.bonds:
        nbrs[i].add(j)
        nbrs[j].add(i)

    def side(start: int, block: int) -> set[int] | None:
        seen, stack = {start}, [start]
        while stack:
            x = stack.pop()
            for y in nbrs[x]:
                if y == block and x == start:
                    continue
                if y == block:
                    return None                         # reached the other end another way: a ring bond
                if y not in seen:
                    seen.add(y)
                    stack.append(y)
        return seen

    groups: dict[tuple[int, int], dict] = {}
    for i, j, k, m, label in tm.dihedrals:
        st = term_status(tm, "dihedral", label)
        if st not in FALLBACKS:
            continue
        key = (min(j, k), max(j, k))
        g = groups.setdefault(key, {"bond": [j, k], "labels": {}, "atoms": []})
        g["labels"][label] = st
        g["atoms"].append([i, j, k, m])
    out = []
    for (j, k), g in groups.items():
        a, b = side(j, k), side(k, j)
        ring = a is None or b is None
        moved = 0 if ring else min(sum(1 for x in s if tm.elements[x] != "H") for s in (a, b))
        worst = GENERIC if GENERIC in g["labels"].values() else ANALOGY
        out.append({"bond": [j, k], "bond_elements": f"{tm.elements[j]}-{tm.elements[k]}", "bond_types": [tm.atom_types[j], tm.atom_types[k]],
                    "in_ring": ring, "heavy_atoms_moved": moved, "status": worst, "labels": g["labels"], "dihedrals": g["atoms"],
                    "current": {lbl: [round(float(c), 4) for c in tm.dihedral_types[lbl].coeffs] for lbl in g["labels"]}})
    out.sort(key=lambda r: (r["status"] != GENERIC, r["in_ring"], -r["heavy_atoms_moved"], r["bond"]))
    for rank, r in enumerate(out, 1):
        r["rank"] = rank
    return out


def overrides_template(tm) -> dict:
    """An ``--overrides`` file with this molecule's fallback torsions at their current values, to be replaced by fitted ones. Applied
    to the same molecule it changes nothing."""
    labels = {}
    for lbl, t in tm.dihedral_types.items():
        if term_status(tm, "dihedral", lbl) in FALLBACKS:
            c = [round(float(x), 4) for x in t.coeffs]
            labels[lbl] = c if t.style == "opls" else [c[i:i + 3] for i in range(0, len(c), 3)]      # fourier: [K, n, phase] each
    return {"source": f"overrides for {tm.name}: put the fitted V1..V4 (kcal/mol) below and say here where they come from", "dihedrals": labels}


# ------------------------------------------------------------------------------------------------- the report
def report(tm) -> str:
    """The provenance report of ``tm`` as Markdown."""
    rows = provenance(tm)
    g, why = grade(tm)
    s = summary(tm)
    qi = charge_model(tm)
    out = [f"# Force field report: {tm.name}", "",
           f"- SMILES: `{tm.smiles}`", f"- Force field: `{tm.forcefield}`. {tm.label}",
           f"- **Parameter grade: {g.upper()}.** {why[0].upper() + why[1:]}. {GRADES[g][0].upper() + GRADES[g][1:]}.",
           f"- Charges: {qi['label']} ({qi['status']}). They sum to "
           f"{float(np.sum(tm.charges)):+.4f} e; the molecule's charge is {f'{tm.formal_charge:+d}' if tm.formal_charge else 0}.",
           f"- Geometry used for the lengths and angles of generic terms: {tm.options.get('geometry', 'not needed')}.", "",
           "## Counts", "", "| Kind | " + " | ".join(STATUSES) + " |", "|---" * 7 + "|"]
    names = {"lj": "Lennard-Jones type, per atom", "charge": "charge, per atom", "bond": "bonds", "angle": "angles",
             "dihedral": "torsions", "improper": "impropers"}
    for kind, label in names.items():
        if kind in s:
            out.append(f"| {label} | " + " | ".join(str(s[kind].get(x, 0)) for x in STATUSES) + " |")
    fits = torsions_to_fit(tm)
    out += ["", "## Torsions to fit, most important first", ""]
    if fits:
        out += ["| Rank | Bond (atoms) | Types | Status | Heavy atoms it moves | Torsion labels |", "|---|---|---|---|---|---|"]
        for r in fits:
            out.append(f"| {r['rank']} | {r['bond_elements']} ({r['bond'][0]}-{r['bond'][1]}) | {' , '.join(r['bond_types'])} | {r['status']} | "
                       f"{'ring bond' if r['in_ring'] else r['heavy_atoms_moved']} | {'; '.join(r['labels'])} |")
        out += ["", "Fit each to a relaxed quantum-chemical scan about its bond, as the hydrofluoroether torsions were (docs/FORCEFIELDS.md), "
                "put the fitted V1 to V4 into `overrides_template.json`, and run with `--overrides`."]
    else:
        out.append("None: no torsion is a fallback.")
    out += ["", "## Every parameter", "", "| Kind | Name | Used | Value | Unit | Status | Source |", "|---|---|---|---|---|---|---|"]
    for r in rows:
        val = r["value"] if not isinstance(r["value"], list) else " ".join(f"{v:g}" for v in r["value"])
        out.append(f"| {r['kind']} | {r['name']} | {r['count']} | {val} | {r['unit']} | {r['status']} | {str(r['source']).replace('|', '/')} |")
    if tm.notes:
        out += ["", "## Notes", ""] + [f"- {x}" for x in tm.notes]
    if tm.references:
        out += ["", "## References", ""] + [f"- {x}" for x in tm.references]
    return "\n".join(out) + "\n"


def write_folder(tm, folder: Path) -> list[Path]:
    """Write the build's files into ``folder`` and return them: the report, the provenance table, the typed molecule, the torsions to fit
    and the overrides template."""
    folder.mkdir(parents=True, exist_ok=True)
    g, why = grade(tm)
    files = {
        "ff_report.md": report(tm),
        "ff_provenance.json": json.dumps({"molecule": tm.name, "smiles": tm.smiles, "forcefield": tm.forcefield, "grade": g, "grade_why": why,
                                          "counts": summary(tm), "charges": tm.options.get("charges", {}),
                                          "parameters": provenance(tm)}, indent=1, ensure_ascii=False) + "\n",
        "molecule.json": json.dumps(tm.to_dict(), ensure_ascii=False) + "\n",
        "torsions_to_fit.json": json.dumps(torsions_to_fit(tm), indent=1) + "\n",
        "overrides_template.json": json.dumps(overrides_template(tm), indent=1, ensure_ascii=False) + "\n",
    }
    out = []
    for name, text in files.items():
        p = folder / name
        p.write_text(text, encoding="utf-8")
        out.append(p)
    return out
