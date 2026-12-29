"""FF-PIPE census: which chemical groups keep ``--ff oplsaa-pf`` from typing the molecules of a list, and in what
order adding them unlocks the most molecules.

    python scripts/ff_census.py LIST.csv [--where set="training set"] [--smiles smiles] [--name name] [--names]

Reads a CSV with a SMILES column, types every molecule with today's ``md.oplsaa_pf``, and for each refused molecule
finds the missing groups by the patterns in ``GROUPS`` (a group is the smallest set of atom types and bonded terms
that has to exist before the molecule can be typed, named in a chemist's words). Prints, as Markdown: how many
molecules need each group, how many need that group alone, and the greedy order (the group that unlocks the most
molecules first, given the groups already added). ``--names`` lists the molecules per group. The list stays where
it is: nothing is copied, and no column but the SMILES and the name is read.
"""

from __future__ import annotations

import argparse
import collections
import csv
import sys
from pathlib import Path

from rdkit import Chem, RDLogger

from quantabench.md import forcefield as F

RDLogger.DisableLog("rdApp.*")
csv.field_size_limit(10 ** 9)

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
    ("is O outside", "ether O on a CH or quaternary carbon, or other uncovered ether"),
    ("partly fluorinated carbon", "CH2F or CHF beside a carbonyl, ring or heteroatom"),
    ("sum to", "published group charges that do not add up to the molecule's charge"),
    ("no published", "a bonded term with no published parameters between covered groups"),
]
_COMPILED = [(name, [Chem.MolFromSmarts(s) for s in pats]) for name, pats in GROUPS]
if any(p is None for _name, _pats in _COMPILED for p in _pats):
    raise SystemExit("a pattern in GROUPS is not valid SMARTS")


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
    out = [name for name, pats in _COMPILED if any(mol.HasSubstructMatch(p) for p in pats)]
    if any(a.GetSymbol() not in KNOWN_ELEMENTS for a in mol.GetAtoms()):
        out.append(OTHER_ELEMENT)
    if not out:
        out = [name for text, name in BY_TEXT if text in why][:1]
    return out or [UNKNOWN]


def census(smiles: list[str]) -> tuple[int, list[tuple[int, list[str], str]]]:
    """(molecules typed, [(row, groups, refusal)] for the refused ones)."""
    typed, refused = 0, []
    for i, smi in enumerate(smiles):
        m = Chem.MolFromSmiles(smi) if smi else None
        if m is None:
            refused.append((i, ["no readable SMILES"], ""))
            continue
        m = Chem.AddHs(m)
        why = refusal(m, smi)
        if not why:
            typed += 1
        else:
            refused.append((i, groups_of(m, why), why))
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


def report(smiles: list[str], names: list[str], show_names: bool, top: int | None) -> str:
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


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("csv", type=Path)
    ap.add_argument("--smiles", default="smiles", help="the SMILES column (default: smiles)")
    ap.add_argument("--name", default="name", help="the name column, for --names (default: name)")
    ap.add_argument("--where", action="append", default=[], metavar="COLUMN=VALUE", help="keep only these rows (may repeat)")
    ap.add_argument("--names", action="store_true", help="list the refused molecules with their groups")
    ap.add_argument("--top", type=int, help="only the first N rows of each table")
    a = ap.parse_args(argv)
    with open(a.csv, encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    for cond in a.where:
        col, _, val = cond.partition("=")
        rows = [r for r in rows if r.get(col) == val]
    print(report([r[a.smiles] for r in rows], [r.get(a.name, "") for r in rows], a.names, a.top))
    return 0


if __name__ == "__main__":
    sys.exit(main())
