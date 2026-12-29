"""Which chemical groups keep ``oplsaa-pf`` from typing the molecules of a list, and in what order adding them would unlock the most
molecules (FF-PIPE).

``coverage`` types every molecule with ``md.oplsaa_pf`` as it is today. For each refused one it finds the missing groups by the patterns in
``GROUPS``: a group is the smallest set of atom types and bonded terms that has to exist before the molecule can be typed, named in a
chemist's words. A group counts for every molecule that needs it, for those that need it alone, and in the greedy order (``greedy``: the
group that unlocks the most molecules first, given the groups already added). Typing needs no geometry, so a list of a thousand molecules
takes seconds.

``groups_of`` answers the same question for one molecule. ``report`` writes the tables as Markdown (``scripts/ff_census.py``); the command
``ff coverage --groups`` and the window use ``coverage``. RDKit's messages are silenced only while a molecule is looked at.
"""

from __future__ import annotations

import collections
import functools
from collections.abc import Callable, Sequence
from dataclasses import dataclass

from rdkit import Chem, rdBase

from . import forcefield as F

#: (group, SMARTS patterns; a molecule needs the group when one matches). Explicit hydrogens are added first.
GROUPS: list[tuple[str, tuple[str, ...]]] = [
    # partly fluorinated carbons
    ("CHF2 end of a fluorinated chain (omega-H, -CF2-CF2H)", ("[CX4;H1](F)(F)[CX4]F",)),
    ("O-CHF2 or O-CHF (difluoromethyl ether)", ("[CX4;H1,H2](F)[OX2]",)),
    ("CH2F or CHF beside a fluorinated carbon (hydrofluoroalkane)", ("[CX4;H1,H2;!$(C(F)F)](F)[CX4]F",)),
    ("CHF2 on an alkyl carbon, CH2F2, CH3F",
     ("[CX4;H1;!$(C[CX4]F);!$(CO)](F)(F)[#6]", "[CX4;H2](F)F", "[CX4;H3]F")),
    ("CH2F or CHF beside a carbonyl, ring or heteroatom", ("[CX4;H1,H2;!$(C(F)F)](F)[CX3,c,N,S,P,Si]",)),
    ("CF2 or CF inside a hydrocarbon (gem-difluoroalkane)",
     ("[CX4;H0;!$(C(F)(F)F);!$(C[CX4]F);!$(C[!#6;!F]);!$(C[c,CX3,CX2]);!$(C[CX4][Cl,Br,I]);!$(C(F)([CX4])([CX4])[CX4])](F)[CX4;!$(CF)]",)),
    ("O-CH2-CF link (ether or ester of a 1H,1H-perfluoroalcohol)", ("[CX4;H2,H1]([OX2;!H1])[CX4]F",)),
    ("C-OH beside a fluorinated carbon other than -CF2CH2OH (HFIP type)",
     ("[CX4;H1,H0]([OX2H1])[CX4]F", "[CX4;H2]([OX2H1])[CX4;H0;!$(C(F)F)]F", "[CX4]([OX2H1])F")),
    # unsaturated carbon
    ("fluoroalkene C=C (F or CF3 on the double bond)", ("[CX3]=[CX3]F", "[CX3]=[CX3][CX4]F")),
    ("alkene C=C without fluorine on it", ("[CX3;!$(C(F));!$(C[CX4]F)]=[CX3;!$(C(F));!$(C[CX4]F)]",)),
    ("alkyne", ("[CX2]#[CX2]",)),
    ("aromatic C-F beside a ring carbon with a CF3 or other group",
     ("[c;$(cF)]:[c;!$(c[#1]);!$(cF);!$(c[CX4;!$(CF)]);!$(c(:c)(:c):c)]",)),
    ("fused benzene rings (naphthalene)", ("[c;R2]",)),
    ("biphenyl bond between two rings", ("c-!@c",)),
    ("heteroaromatic ring (pyridine, thiophene, azoles)", ("[n,o,s,nH]",)),
    ("fluorinated carbon on a benzene ring other than CF3", ("c[CX4;!$(C(F)(F)F)]F",)),
    ("benzylic carbon bonded to O, N, S or halogen", ("c[CX4;!$(CF)][O,N,S,Cl,Br,I]",)),
    ("alkyl CH or C on a benzene ring, or between two rings", ("c[CX4;H1,H0;!$(CF);!$(C[O,N,S,Cl,Br,I])]", "c[CX4]c")),
    # oxygen
    ("carboxylic ester -C(=O)O-", ("[CX3;!$(C(=O)(O)[O,N])](=O)[OX2][#6]",)),
    ("carboxylic acid -COOH", ("[CX3;!$(C(=O)(O)[O,N])](=O)[OX2H1]",)),
    ("ketone C=O", ("[#6][CX3](=O)[#6]",)),
    ("aldehyde", ("[CX3H1](=O)[#6]",)),
    ("acyl halide", ("[CX3](=O)[F,Cl,Br]",)),
    ("carbonate, carbamate or urea", ("[CX3](=O)([O,N])[O,N]",)),
    ("amide -C(=O)N-", ("[CX3;!$(C(=O)(N)[O,N])](=O)[NX3]",)),
    ("fluorinated carbon beside a carbonyl (CFn-C=O)", ("[CX4](F)[CX3]=O",)),
    ("carbonyl on a benzene ring (benzoate, aryl ketone)", ("c[CX3]=O",)),
    ("ring ether O (epoxide, cyclic ether, dioxolane)", ("[OX2;R]([#6])[#6]",)),
    ("aryl ether or phenol O", ("c[OX2]",)),
    ("ether O on a CH or quaternary carbon, or other uncovered ether",
     ("[OX2;!R]([CX4;H1,H0;!$(CF);!$(C=O)])[CX4]", "[OX2]([CX4])[CX3]=[CX3]", "[OX2]([CX4]O)")),
    ("methanol or other alcohol outside the recipes", ("[CH3][OX2H1]", "[OX2H1][CX4]([OX2H1])", "[OX2H1][CX4;H2,H1,H0][CX3,CX2]")),
    ("peroxide, hypofluorite or other O-O, O-F, O-N", ("[OX2][OX2,F,N]",)),
    # nitrogen
    ("tertiary perfluoroamine N (N(CF2-)3)", ("[NX3]([CX4]F)([CX4]F)[CX4]F",)),
    ("amine N (alkyl or partly fluorinated)", ("[NX3;!$(N(C(F))(C(F))C(F));!$(N[CX3]=[O,S,N]);!$(N[S,P]);!$(Nc);!$(N=*);!$(N[N,O])]([#6,#1])",)),
    ("aromatic amine N (aniline)", ("c[NX3;+0;!$(N[CX3]=O);!$(N[S,P])]",)),
    ("nitrile", ("[CX2]#[NX1]",)),
    ("nitro on a benzene ring", ("c[N+](=O)[O-]",)),
    ("nitro on an sp3 carbon", ("[CX4][N+](=O)[O-]",)),
    ("quaternary ammonium or other charged N", ("[NX4+]", "[N+;!$([N+](=O)[O-])]", "[n+]", "[N-]")),
    ("imine, azo, hydrazine, N-oxide or other N", ("[NX2]=[#6,#7]", "[NX3][NX3]", "[NX3][OX2]", "[NX2]=O", "[N]=[N]")),
    # sulfur
    ("sulfonyl fluoride or chloride -SO2X", ("[SX4](=O)(=O)[F,Cl]",)),
    ("sulfonamide -SO2N", ("[SX4](=O)(=O)[NX3,NX2-]",)),
    ("sulfonic acid or sulfonate ester -SO2-O", ("[SX4](=O)(=O)([#6])[OX2]",)),
    ("sulfone", ("[SX4](=O)(=O)([#6])[#6]",)),
    ("sulfoxide, sulfinate, sulfoximine or other S(IV)", ("[SX3]", "[SX4;!$(S(=O)=O)]")),
    ("sulfonate anion on a carbon that is not perfluoroalkyl (alkylsulfonate)", ("[SX4](=O)(=O)([O-])[#6;!$([CX4;H0](F)(F))]",)),
    ("sulfate ester anion R-O-SO3- (alkyl sulfate)", ("[SX4](=O)(=O)([O-])[OX2][#6]",)),
    ("thioether, thiol or disulfide S", ("[SX2]",)),
    ("other sulfur (sulfuric diester or acid, SF5, thiocarbonyl)", ("[SX6]", "[SX1]", "[SX4](=O)(=O)([OX2])[OX2]")),
    # phosphorus, silicon
    ("phosphate or phosphonate ester P(=O)-O-C", ("[PX4](=O)[OX2][#6]",)),
    ("P-F (fluorophosphate)", ("[P]F",)),
    ("phosphoramide P-N", ("[P][NX3]",)),
    ("phosphonic or phosphoric acid P-OH, or its anion", ("[PX4](=O)[OX2H1,OX1-]",)),
    ("other phosphorus (phosphine and its oxide, phosphonium, PF6)", ("[PX3]", "[P+]", "[PX6]", "[PX5]", "[PX4](=O)([#6])([#6])[#6]")),
    ("silane or siloxane Si", ("[Si]",)),
    # halogens
    ("C-Cl on an sp3 carbon (chlorofluoroalkane)", ("[CX4]Cl",)),
    ("C-Cl on a double bond (chlorofluoroalkene)", ("[CX3]Cl",)),
    ("aromatic C-Cl", ("cCl",)),
    ("C-Br on an sp3 carbon or a double bond", ("[CX4,CX3]Br",)),
    ("C-I (perfluoroalkyl or other iodide)", ("[#6]I",)),
    # ions
    ("carboxylate anion beyond trifluoroacetate (perfluoroalkanoate)", ("[CX3](=O)([O-])[#6;!$([CX4](F)(F)F)]",)),
    ("alkoxide, phenoxide or other O-", ("[O-;!$(O[N+]);!$(OC=O);!$(OS);!$(OP)]",)),
]
OTHER_ELEMENT = "another element (B, Se, Sn, Ge, As, metals)"
FRAGMENTS = "several fragments (a salt or mixture written as one SMILES)"
SINGLE = "a single atom or ion outside Li+, Na+, K+"
UNKNOWN = "not classified by the patterns"
KNOWN_ELEMENTS = {"C", "H", "F", "O", "S", "Br", "N", "P", "Si", "Cl", "I", "Li", "Na", "K"}
_OTHER_O = "is O outside"
#: refusal texts that name a group when no pattern above matched
BY_TEXT = [
    ("with no perfluorinated carbon neighbour", "CF2 or CF inside a hydrocarbon (gem-difluoroalkane)"),
    ("perfluoroether carbon", "perfluoroether carbon outside Black et al.'s types"),
    ("C-OH next to a fluorinated carbon", "C-OH beside a fluorinated carbon other than -CF2CH2OH (HFIP type)"),
    ("CF next to CH2OH", "C-OH beside a fluorinated carbon other than -CF2CH2OH (HFIP type)"),
    ("CF2 of -CF2CH2OH", "C-OH beside a fluorinated carbon other than -CF2CH2OH (HFIP type)"),
    ("OH on a carbon that is not a plain sp3 C", "methanol or other alcohol outside the recipes"),
    ("methanol", "methanol or other alcohol outside the recipes"),
    ("ring C(F) next to", "aromatic C-F beside a ring carbon with a CF3 or other group"),
    ("fluorinated carbon on a benzene ring", "fluorinated carbon on a benzene ring other than CF3"),
    ("alkyl carbon on two rings", "alkyl CH or C on a benzene ring, or between two rings"),
    ("two ring bonds", "fused benzene rings (naphthalene)"),
    (_OTHER_O, "ether O on a CH or quaternary carbon, or other uncovered ether"),
    ("partly fluorinated carbon", "CH2F or CHF beside a carbonyl, ring or heteroatom"),
    ("sum to", "published group charges that do not add up to the molecule's charge"),
    ("no published", "a bonded term with no published parameters between covered groups"),
]
NO_SMILES = "no readable SMILES"
_ETHER = Chem.MolFromSmarts("[OX2]([#6])[#6]")
#: names ``groups_of`` gives to what no parameters would help
NOT_GROUPS = (NO_SMILES, FRAGMENTS)


@functools.lru_cache(maxsize=1)
def _compiled() -> list[tuple[str, list[Chem.Mol]]]:
    out = []
    for name, pats in GROUPS:
        mols = [Chem.MolFromSmarts(s) for s in pats]
        if any(m is None for m in mols):  # pragma: no cover - a test compiles every pattern
            raise ValueError(f"a pattern of the group {name!r} is not valid SMARTS")
        out.append((name, mols))
    return out


def refusal(mol: Chem.Mol, smiles: str) -> str:
    """Why ``oplsaa-pf`` refuses the molecule ("" when it types it); typing needs no geometry."""
    m = Chem.Mol(mol)
    m.AddConformer(Chem.Conformer(m.GetNumAtoms()), assignId=True)
    try:
        F.type_oplsaa_pf(m, smiles, smiles).check()
        return ""
    except F.ForceFieldError as exc:
        return str(exc).removeprefix("OPLS-AA/PF: ")


def groups_of(mol: Chem.Mol, why: str = "") -> list[str]:
    """The missing groups of a refused molecule (explicit hydrogens)."""
    if len(Chem.GetMolFrags(mol)) != 1:
        return [FRAGMENTS]
    if mol.GetNumAtoms() == 1:
        return [SINGLE]
    out = [name for name, pats in _compiled() if any(mol.HasSubstructMatch(p) for p in pats)]
    if any(a.GetSymbol() not in KNOWN_ELEMENTS for a in mol.GetAtoms()):
        out.append(OTHER_ELEMENT)
    if not out:
        text, name = next((x for x in BY_TEXT if x[0] in why), ("", UNKNOWN))
        out = [UNKNOWN if text == _OTHER_O and not mol.HasSubstructMatch(_ETHER) else name]      # the O of water or CO2 is no ether
    return out


def missing(smiles: str) -> tuple[list[str], str]:
    """(missing groups, why ``oplsaa-pf`` refuses it) of one molecule; ([], "") when it types it."""
    with rdBase.BlockLogs():
        m = Chem.MolFromSmiles(smiles) if smiles else None
        if m is None:
            return [NO_SMILES], ""
        m = Chem.AddHs(m)
        why = refusal(m, smiles)
        return (groups_of(m, why), why) if why else ([], "")


def census(smiles: Sequence[str], progress: Callable[[int, int], None] | None = None, stop: Callable[[], bool] | None = None
           ) -> tuple[int, list[tuple[int, list[str], str]]]:
    """(molecules typed, [(row, groups, refusal)] for the refused ones). ``progress(done, total)`` after each molecule; ``stop()`` true ends
    the census with the molecules looked at so far."""
    typed, refused = 0, []
    for i, smi in enumerate(smiles):
        if stop is not None and stop():
            break
        groups, why = missing(smi)
        if groups:
            refused.append((i, groups, why))
        else:
            typed += 1
        if progress is not None:
            progress(i + 1, len(smiles))
    return typed, refused


def greedy(needs: list[frozenset[str]]) -> list[tuple[str, int, int]]:
    """[(group, molecules unlocked by adding it now, cumulative)]: at each step the group that unlocks the most
    molecules given those already added; on a tie (or when none unlocks any) the group that brings the most molecules
    to one missing group, then the one most molecules need."""
    have: set[str] = set()
    left = list(needs)
    out, total = [], 0
    while left:
        scores = {g: (sum(1 for s in left if s <= have | {g}), sum(1 for s in left if g in s and len(s - have) == 2),
                      sum(1 for s in left if g in s)) for g in sorted({g for s in left for g in s} - have)}
        best = max(scores, key=lambda g, sc=scores: sc[g])
        n = scores[best][0]
        have.add(best)
        left = [s for s in left if not s <= have]
        total += n
        out.append((best, n, total))
    return out


@dataclass(frozen=True)
class Group:
    """A missing group: how many molecules need it, how many of them miss nothing else, and their row numbers."""

    name: str
    needed_by: int
    alone: int
    molecules: tuple[int, ...]


@dataclass(frozen=True)
class Coverage:
    """What ``oplsaa-pf`` types of a list, and what the rest needs."""

    total: int                                               # molecules looked at (fewer than the list has when it was stopped)
    typed: int
    refused: list[tuple[int, list[str], str]]                # (row, missing groups, the force field's reason)
    groups: list[Group]                                      # most needed first
    order: list[tuple[str, int, int]]                        # greedy(): group, unlocked at this step, unlocked so far


def groups_table(refused: Sequence[tuple[int, list[str], str]]) -> list[Group]:
    """The missing groups of ``census``'s refused molecules, most needed first."""
    rows: dict[str, list[int]] = {}
    alone: collections.Counter[str] = collections.Counter()
    for i, groups, _why in refused:
        names = dict.fromkeys(groups)
        for g in names:
            rows.setdefault(g, []).append(i)
        if len(names) == 1:
            alone[groups[0]] += 1
    return sorted((Group(g, len(r), alone[g], tuple(r)) for g, r in rows.items()), key=lambda g: (-g.needed_by, g.name))


def coverage(smiles: Sequence[str], progress: Callable[[int, int], None] | None = None, stop: Callable[[], bool] | None = None) -> Coverage:
    """How far ``oplsaa-pf`` reaches into a list of SMILES (``census``), with the missing groups counted and put in order."""
    typed, refused = census(smiles, progress, stop)
    return Coverage(typed + len(refused), typed, refused, groups_table(refused), greedy([frozenset(g) for _i, g, _w in refused]))


def report(smiles: list[str], names: list[str], show_names: bool, top: int | None) -> str:
    """The census of ``smiles`` as Markdown tables; ``show_names`` lists the refused molecules by ``names``, ``top`` cuts each table."""
    typed, refused = census(smiles)
    needs = [frozenset(g) for _i, g, _w in refused]
    count = collections.Counter(g for s in needs for g in s)
    alone = collections.Counter(next(iter(s)) for s in needs if len(s) == 1)
    per = sorted(collections.Counter(len(s) for s in needs).items())
    lines = [f"Molecules: {len(smiles)}. Typed by `oplsaa-pf` today: {typed}. Refused: {len(refused)}.", "",
             "Refused molecules by the number of groups they miss: " + ", ".join(f"{k}: {v}" for k, v in per) + ".", "",
             "| Missing group | Molecules that need it | Typed if it alone is added |", "|---|---|---|"]
    for g, n in sorted(count.items(), key=lambda kv: (-kv[1], kv[0]))[:top]:
        lines.append(f"| {g} | {n} | {alone.get(g, 0)} |")
    lines += ["", "Greedy order:", "", "| Step | Group to add | Unlocked at this step | Typed so far, of the refused | Typed, of all |",
              "|---|---|---|---|---|"]
    for k, (g, n, tot) in enumerate(greedy(needs)[:top], 1):
        lines.append(f"| {k} | {g} | {n} | {tot} | {typed + tot} |")
    if show_names:
        lines += ["", "Refused molecules and their groups:", ""]
        for i, g, _why in refused:
            lines.append(f"- {names[i]}: " + "; ".join(g))
    return "\n".join(lines)
