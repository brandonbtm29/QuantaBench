"""Force fields for liquid MD (MD-2): a SMILES becomes a typed molecule with charges, Lennard-Jones types and
bonded terms in LAMMPS ``real`` units, with the source of every parameter.

Backends (``BACKENDS``, chosen with ``type_molecule(..., ff=)``):

``oplsaa``
    OPLS-AA (Jorgensen et al. 1996) with Watkins & Jorgensen's 2001 perfluoroalkane types, typed in process by
    ``md.oplsaa`` (alkanes, perfluoroalkanes, (fluoro)benzenes; everything else is refused). Geometric mixing,
    1-4 scaling 0.5/0.5. Needs nothing beyond the core install.
``oplsaa-pf``
    OPLS-AA/PF (FF-1, ``md.oplsaa_pf``): the same OPLS-AA family extended, from published tables only, to
    semifluorinated chains (Pádua 2002 junction torsions), fluorinated aromatics, monoalkyl fluorides, alcohols,
    2,2,2-trifluoroethanol and 1H,1H-perfluoroalcohols (Silva et al. 2016), and perfluoroalkanesulfonate /
    trifluoroacetate anions (CL&P). Types every molecule ``oplsaa`` types with the same types and terms. Each
    molecule is labelled with the published recipe it follows, or "composed". In process. Design note:
    docs/FORCEFIELDS.md.
``openff``
    OpenFF Sage (``openff-2.3.0.offxml`` by default) with AM1-BCC charges from AmberTools' sqm, exported by
    OpenFF Interchange's LAMMPS writer. Lorentz-Berthelot mixing, 1-4 scaling 0.5 (LJ) / 0.8333 (Coulomb).
``gaff2``
    GAFF2 with AM1-BCC charges: antechamber, parmchk2 and tleap from AmberTools, read back with ParmEd.
    Lorentz-Berthelot mixing, 1-4 scaling 0.5 (LJ, scnb 2.0) / 0.8333 (Coulomb, scee 1.2).
``ligpargen-cm1a-lbcc``
    FF-2 (``md.ligpargen``): OPLS-AA atom types, Lennard-Jones and bonded terms from LigParGen 3 (BOSS), the
    Jorgensen group's local program, with its 1.14*CM1A-LBCC charges; any neutral organic molecule LigParGen
    types. Geometric mixing, 1-4 scaling 0.5/0.5. LigParGen's atoms are mapped onto the molecule by graph
    isomorphism; results are cached by InChIKey with LigParGen's version and the charge model. Never chosen
    automatically: ``oplsaa-pf`` stays the choice wherever it types (Brandon, 2026-12-02).
``ligpargen-cm1a-lbcc-wjlj``
    FF-2 with OPLS-AA/PF's Lennard-Jones on the perfluoroalkyl carbons and fluorines (Watkins & Jorgensen 2001;
    ``md.ligpargen.wj_lj_atoms`` says which atoms count); LigParGen's atom types, charges and bonded terms otherwise.
    The FF-2 diagnostic's next arm (2026-12-08): BOSS's generic F made FF-2's perfluorinated chains too dense. Never
    chosen automatically either.

The default (``ff=None``; the CLI without ``--ff``) is ``oplsaa``; when ``oplsaa`` refuses a molecule that
``oplsaa-pf`` types, ``oplsaa-pf`` is used instead, with a note, and the choice (requested, used, why) is recorded in
``TypedMolecule.ff_choice`` (README.txt, liquid_setup.json, run.json). An explicit ``ff="oplsaa"`` still refuses
(FF-1b, Brandon 2026-11-28). For every molecule ``oplsaa`` types, ``oplsaa-pf`` gives the same model, so the switch
never changes a molecule ``oplsaa`` covers.

Option of the two OPLS-AA backends: ``fccf_torsion`` (``--fccf-torsion``), the F-C-C-F torsion of fluoroalkyl chains:
``gromacs`` (the default, GROMACS' 1,2-difluoride term with V3 = 0, as the validated pilots ran) or ``wj2001`` (Watkins
& Jorgensen 2001's own term, V3 = 0.25 kcal/mol); recorded in ``TypedMolecule.options`` and in ff.params.

The last two are the cross-check route and cover any organic molecule their force field covers. OpenFF and
AmberTools are conda-forge packages (no PyPI wheels), so they run in their own environment through
``md/ff_driver.py``, the way Psi4 does (``chem.qm``): QuantaBench finds that environment's Python next to its
``antechamber`` (``chem.external``: settings key ``antechamber``, ``QUANTABENCH_ANTECHAMBER``, PATH, conda envs) and
hands the driver the molecule as a MOL block, so the atom order is QuantaBench's. Install::

    conda create -n qbmd -c conda-forge python=3.12 ambertools packmol openff-toolkit-base \\
        openff-interchange-base openff-forcefields

Hook for refits: ``TypedMolecule.apply_overrides`` replaces Lennard-Jones parameters by atom type and records the
source; the setup JSON then lists the overridden types. Lennard-Jones only: Träg & Zahn's GAFF2 fluorocarbon refit
(J. Mol. Model. 2019, 25, 39) changes torsions, which need torsion overrides first (BACKLOG FF-1c).
"""

from __future__ import annotations

import json
import math
import os
import subprocess
import sys
import tempfile
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np
from rdkit import Chem

from . import oplsaa as O
from . import oplsaa_pf as PF

AVOGADRO = 6.02214076e23
DRIVER = Path(__file__).with_name("ff_driver.py")
DEFAULT_OPENFF = "openff-2.3.0.offxml"
#: the default force field, and the one used when it refuses a molecule (FF-1b)
DEFAULT_FF = "oplsaa"
FALLBACK_FF = "oplsaa-pf"
OPLS_BACKENDS = ("oplsaa", "oplsaa-pf")
#: FF-2's force field (md.ligpargen.FF_KEY)
LIGPARGEN_FF = "ligpargen-cm1a-lbcc"
#: FF-2 with W&J's perfluoroalkyl LJ (md.ligpargen.WJ_FF_KEY)
LIGPARGEN_WJ_FF = "ligpargen-cm1a-lbcc-wjlj"
#: the force fields LigParGen types (they take --ligpargen-charges)
LIGPARGEN_FFS = (LIGPARGEN_FF, LIGPARGEN_WJ_FF)
FCCF_TORSIONS = O.FCCF_TORSIONS
STRICT_NOTE = "--ff oplsaa keeps the strict behaviour (it refuses this molecule)"


class ForceFieldError(ValueError):
    """A force field cannot type this molecule, or its backend is not installed."""


@dataclass
class LJType:
    name: str
    element: str
    mass: float          # g/mol
    epsilon: float       # kcal/mol
    sigma: float         # Å
    source: str


@dataclass
class TermType:
    """One bonded type: LAMMPS style and its coefficients in ``real`` units, as ``*_coeff`` takes them."""

    style: str
    coeffs: list[float]
    source: str


@dataclass
class TypedMolecule:
    name: str
    smiles: str
    forcefield: str                       # backend key: "oplsaa" | "openff" | "gaff2"
    label: str                            # what the force field is, in words
    elements: list[str]
    positions: np.ndarray                 # (n, 3) Å, one conformer
    atom_types: list[str]                 # per atom: key of lj_types
    charges: np.ndarray                   # e
    lj_types: dict[str, LJType]
    bonds: list[tuple[int, int, str]] = field(default_factory=list)
    angles: list[tuple[int, int, int, str]] = field(default_factory=list)
    dihedrals: list[tuple[int, int, int, int, str]] = field(default_factory=list)
    impropers: list[tuple[int, int, int, int, str]] = field(default_factory=list)
    bond_types: dict[str, TermType] = field(default_factory=dict)
    angle_types: dict[str, TermType] = field(default_factory=dict)
    dihedral_types: dict[str, TermType] = field(default_factory=dict)
    improper_types: dict[str, TermType] = field(default_factory=dict)
    styles: dict[str, str] = field(default_factory=dict)   # bond / angle / dihedral / improper
    mixing: str = "geometric"
    special_lj: tuple[float, float, float] = (0.0, 0.0, 0.5)
    special_coul: tuple[float, float, float] = (0.0, 0.0, 0.5)
    formal_charge: int = 0
    notes: list[str] = field(default_factory=list)
    references: list[str] = field(default_factory=list)
    versions: dict[str, str] = field(default_factory=dict)
    overrides: dict[str, dict] = field(default_factory=dict)
    recipe: str = ""                      # oplsaa-pf: the published recipe the molecule follows (or "composed ...")
    tier: str = ""                        # oplsaa-pf: "published" | "composed" | "transferred"
    #: how the force field was chosen (FF-1b): {"requested": "default" | key, "default": .., "used": key,
    #: "automatic": bool, "reason": ..}; empty for molecules typed before FF-1b
    ff_choice: dict = field(default_factory=dict)
    #: force-field options (FF-1b): {"fccf_torsion": "gromacs" | "wj2001", "fccf_dihedrals": n} for the OPLS backends
    options: dict = field(default_factory=dict)

    @property
    def n_atoms(self) -> int:
        return len(self.elements)

    @property
    def mass(self) -> float:
        return float(sum(self.lj_types[t].mass for t in self.atom_types))

    @property
    def net_charge(self) -> float:
        return float(np.sum(self.charges))

    def check(self) -> None:
        """Consistency checks a writer relies on; raises ``ForceFieldError``."""
        n = self.n_atoms
        if self.positions.shape != (n, 3) or len(self.atom_types) != n or len(self.charges) != n:
            raise ForceFieldError("atoms, positions, types and charges disagree in length")
        if abs(self.net_charge - self.formal_charge) > 1e-3:
            raise ForceFieldError(f"charges sum to {self.net_charge:+.4f} e, the formal charge is {self.formal_charge:+d}")
        for terms, types, k in ((self.bonds, self.bond_types, 2), (self.angles, self.angle_types, 3),
                                (self.dihedrals, self.dihedral_types, 4), (self.impropers, self.improper_types, 4)):
            for t in terms:
                if t[k] not in types or any(not 0 <= i < n for i in t[:k]):
                    raise ForceFieldError(f"bad term {t}")
        for t in self.atom_types:
            if t not in self.lj_types:
                raise ForceFieldError(f"atom type {t} has no Lennard-Jones parameters")

    def apply_overrides(self, overrides: dict) -> None:
        """Replace Lennard-Jones parameters by type name: ``{"lj": {"f": {"epsilon": .., "sigma": ..}},
        "source": "who and where"}`` (kcal/mol, Å). An unknown type name is an error, not ignored."""
        src = str(overrides.get("source") or "user override")
        for name, p in (overrides.get("lj") or {}).items():
            if name not in self.lj_types:
                raise ForceFieldError(f"override for unknown atom type {name!r} (types: {', '.join(self.lj_types)})")
            old = self.lj_types[name]
            self.lj_types[name] = LJType(name, old.element, old.mass, float(p.get("epsilon", old.epsilon)),
                                         float(p.get("sigma", old.sigma)), f"{src} (was ε {old.epsilon:.5g}, "
                                         f"σ {old.sigma:.5g}: {old.source})")
            self.overrides[name] = {"epsilon": self.lj_types[name].epsilon, "sigma": self.lj_types[name].sigma,
                                    "source": src}

    def to_dict(self) -> dict:
        d = asdict(self)
        d["positions"] = np.asarray(self.positions).round(6).tolist()
        d["charges"] = [float(x) for x in self.charges]
        return d

    @classmethod
    def from_dict(cls, d: dict) -> TypedMolecule:
        d = dict(d)
        d["positions"] = np.asarray(d["positions"], dtype=float)
        d["charges"] = np.asarray(d["charges"], dtype=float)
        d["lj_types"] = {k: LJType(**v) for k, v in d["lj_types"].items()}
        for key in ("bond_types", "angle_types", "dihedral_types", "improper_types"):
            d[key] = {k: TermType(**v) for k, v in d.get(key, {}).items()}
        for key, k in (("bonds", 2), ("angles", 3), ("dihedrals", 4), ("impropers", 4)):
            d[key] = [tuple([*map(int, t[:k]), str(t[k])]) for t in d.get(key, [])]
        d["special_lj"] = tuple(d.get("special_lj", (0, 0, 0.5)))
        d["special_coul"] = tuple(d.get("special_coul", (0, 0, 0.5)))
        return cls(**d)


# ------------------------------------------------------------------------------------------- the molecule
def prepare_molecule(smiles: str, seed: int = 42) -> Chem.Mol:
    """The molecule of ``smiles`` with explicit hydrogens and its lowest MMFF94s conformer (QuantaBench's own
    conformer search, ``chem.conformers``: ETKDGv3 + MMFF94s, up to 30 conformers). No protonation step: a
    pure liquid is the neutral molecule as written."""
    from ..chem import conformers

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ForceFieldError(f"cannot parse SMILES {smiles!r}")
    if len(Chem.GetMolFrags(mol)) != 1:
        raise ForceFieldError("one molecule per liquid: the SMILES has several fragments")
    mol = Chem.AddHs(mol)
    cs = conformers.generate(mol, max_conformers=30, seed=seed, timeout_s=0)
    best = cs.mol.GetConformer(cs.conf_ids[0])
    out = Chem.Mol(cs.mol)
    out.RemoveAllConformers()
    out.AddConformer(Chem.Conformer(best), assignId=True)
    return out


def _topology(mol: Chem.Mol) -> tuple[list[tuple[int, int]], list[tuple[int, int, int]], list[tuple[int, int, int, int]]]:
    bonds = sorted((min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()), max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
                   for b in mol.GetBonds())
    nb = {a.GetIdx(): sorted(n.GetIdx() for n in a.GetNeighbors()) for a in mol.GetAtoms()}
    angles = [(i, j, k) for j in nb for ii, i in enumerate(nb[j]) for k in nb[j][ii + 1:]]
    dihedrals = []
    for j, k in bonds:
        for i in nb[j]:
            if i == k:
                continue
            for m in nb[k]:
                if m in (j, i):
                    continue
                dihedrals.append((i, j, k, m))
    return bonds, angles, dihedrals


# ----------------------------------------------------------------------------------------------- OPLS-AA
def _fccf_record(tm: TypedMolecule, fccf: str) -> None:
    """Record the F-C-C-F torsion option and say what it changed (FF-1b)."""
    n = sum(1 for d in tm.dihedrals if d[4].startswith("F-CT-CT-F"))     # the term the option switches
    tm.options["fccf_torsion"] = fccf
    tm.options["fccf_dihedrals"] = n
    if fccf != O.FCCF_DEFAULT:
        tm.label += f"; F-C-C-F torsion: {fccf} ({O.FCCF_TORSIONS[fccf]})"
        tm.notes.append(f"F-C-C-F torsion option {fccf}: {O.FCCF_TORSIONS[fccf]}; {n} F-C-C-F dihedrals per molecule"
                        + ("" if n else " (none here: the option changes nothing)"))


def _type_oplsaa(mol: Chem.Mol, name: str, smiles: str, fccf: str = O.FCCF_DEFAULT) -> TypedMolecule:
    try:
        types = O.assign_types(mol)
    except O.OplsTypingError as exc:
        raise ForceFieldError(str(exc)) from exc
    bonds, angles, dihedrals = _topology(mol)
    lj = {t: LJType(t, O.ATOM_TYPES[t].element, O.ATOM_TYPES[t].mass, O.ATOM_TYPES[t].epsilon_kcal,
                    O.ATOM_TYPES[t].sigma_A, O.ATOM_TYPES[t].source) for t in dict.fromkeys(types)}
    tm = TypedMolecule(
        name=name, smiles=smiles, forcefield="oplsaa",
        label="OPLS-AA (Jorgensen et al. 1996) with the Watkins-Jorgensen 2001 perfluoroalkane types",
        elements=[a.GetSymbol() for a in mol.GetAtoms()], positions=mol.GetConformer().GetPositions(),
        atom_types=types, charges=np.array([O.ATOM_TYPES[t].charge for t in types]), lj_types=lj,
        styles={"bond": "harmonic", "angle": "harmonic", "dihedral": "opls", "improper": "cvff"},
        mixing=O.MIXING, special_lj=O.SPECIAL_LJ, special_coul=O.SPECIAL_COUL,
        formal_charge=Chem.GetFormalCharge(mol),
        references=[O.REFERENCES[k] for k in ("jorgensen1996", "watkins2001", "jorgensen2004", "gromacs", "foyer")],
        versions={"oplsaa_table": f"GROMACS {O.GROMACS_COMMIT[:10]}, foyer {O.FOYER_COMMIT[:10]}"},
    )
    for i, j in bonds:
        key = O.bond_key(types[i], types[j])
        label = "-".join(key)
        if label not in tm.bond_types:
            b0, kb, line, comment = O.BONDS[key]
            tm.bond_types[label] = TermType("harmonic", list(O.lammps_bond(key)),
                                            f"GROMACS oplsaa.ff/ffbonded.itp line {line} ({comment}) = foyer oplsaa.xml")
        tm.bonds.append((i, j, label))
    for i, j, k in angles:
        key = O.angle_key(types[i], types[j], types[k])
        label = "-".join(key)
        if label not in tm.angle_types:
            line, comment = O.ANGLES[key][2:]
            tm.angle_types[label] = TermType("harmonic", list(O.lammps_angle(key)),
                                             f"GROMACS oplsaa.ff/ffbonded.itp line {line} ({comment}) = foyer oplsaa.xml")
        tm.angles.append((i, j, k, label))
    for i, j, k, m in dihedrals:
        label, v, source = O.dihedral_parameters(types[i], types[j], types[k], types[m], fccf=fccf)
        if label not in tm.dihedral_types:
            tm.dihedral_types[label] = TermType("opls", list(v), source)
        tm.dihedrals.append((i, j, k, m, label))
    for a in mol.GetAtoms():
        if types[a.GetIdx()] in O.AROMATIC_C:
            n1, n2, n3 = sorted(n.GetIdx() for n in a.GetNeighbors())
            if "Z-CA-X-Y" not in tm.improper_types:
                tm.improper_types["Z-CA-X-Y"] = TermType(
                    "cvff", list(O.lammps_improper_ca()),
                    f"GROMACS oplsaa.ff/ffbonded.itp line {O.IMPROPER_CA_LINE} (improper_Z_CA_X_Y); not in foyer's XML")
            tm.impropers.append((n1, n2, a.GetIdx(), n3, "Z-CA-X-Y"))
    if any(t in O.PERFLUORO_CARBONS for t in types):
        tm.notes.append("perfluoroalkyl C-C-C-C torsions use Watkins & Jorgensen's own torsion (GROMACS "
                        "dih_perfluoroalkane_CT_CT_CT_CT), not the hydrocarbon one a bond-type lookup would give")
    if mol.GetRingInfo().NumRings() and any(t in O.PERFLUORO_CARBONS for t in types):
        tm.notes.append("a ring of perfluoro carbons: Watkins & Jorgensen fitted linear chains")
    if any(t in ("opls_720", "opls_727") for t in types):
        tm.references.append(O.REFERENCES["caleman2012"])
    _fccf_record(tm, fccf)
    return tm


# ------------------------------------------------------------------------------------------- OPLS-AA/PF
def type_oplsaa_pf(mol: Chem.Mol, name: str = "", smiles: str = "", fccf: str = O.FCCF_DEFAULT) -> TypedMolecule:
    """OPLS-AA/PF typing of ``mol`` (explicit H, one conformer; an ion is allowed here, a liquid slab refuses it).
    ``fccf``: the F-C-C-F torsion option (``md.oplsaa.FCCF_TORSIONS``)."""
    O.check_fccf(fccf)
    try:
        asg = PF.assign(mol)
        tier, recipe = PF.recipe_of(asg)
    except PF.PFTypingError as exc:
        raise ForceFieldError(f"OPLS-AA/PF: {exc}") from exc
    smiles = smiles or Chem.MolToSmiles(Chem.RemoveHs(mol))
    name = name or smiles
    types = asg.types
    bonds, angles, dihedrals = _topology(mol)
    lj = {t: LJType(t, PF.TYPES[t].element, PF.TYPES[t].mass, PF.TYPES[t].epsilon_kcal, PF.TYPES[t].sigma_A,
                    PF.TYPES[t].cite()) for t in dict.fromkeys(types)}
    tm = TypedMolecule(
        name=name, smiles=smiles, forcefield="oplsaa-pf",
        label="OPLS-AA/PF: OPLS-AA (Jorgensen et al. 1996) with Watkins-Jorgensen 2001 perfluoroalkyl types and "
              "published fluorinated-group parameters (FF-1)",
        elements=[a.GetSymbol() for a in mol.GetAtoms()],
        positions=(mol.GetConformer().GetPositions() if mol.GetNumConformers() else np.zeros((mol.GetNumAtoms(), 3))),
        atom_types=list(types), charges=np.array(asg.charges, dtype=float), lj_types=lj,
        styles={"bond": "harmonic", "angle": "harmonic", "dihedral": "opls", "improper": "cvff"},
        mixing=PF.MIXING, special_lj=PF.SPECIAL_LJ, special_coul=PF.SPECIAL_COUL,
        formal_charge=Chem.GetFormalCharge(mol), recipe=recipe, tier=tier,
        versions={"oplsaa_pf_tables": f"GROMACS {O.GROMACS_COMMIT[:10]}, CL&P {PF.CLP_COMMIT[:10]}"},
    )
    transfers: list[str] = []
    try:
        for i, j in bonds:
            t = PF.bond_parameters(types[i], types[j])
            tm.bond_types.setdefault(t.label, TermType(t.style, list(t.coeffs), t.source))
            tm.bonds.append((i, j, t.label))
        for i, j, k in angles:
            t = PF.angle_parameters(types[i], types[j], types[k])
            tm.angle_types.setdefault(t.label, TermType(t.style, list(t.coeffs), t.source))
            tm.angles.append((i, j, k, t.label))
        for i, j, k, m in dihedrals:
            t = PF.dihedral_parameters(types[i], types[j], types[k], types[m], fccf=fccf)
            if t.label not in tm.dihedral_types:
                tm.dihedral_types[t.label] = TermType(t.style, list(t.coeffs), t.source + (
                    f"; TRANSFER: {t.transfer}" if t.transfer else ""))
                if t.transfer:
                    transfers.append(t.transfer)
            tm.dihedrals.append((i, j, k, m, t.label))
    except PF.PFTypingError as exc:
        raise ForceFieldError(f"OPLS-AA/PF: {exc}") from exc
    for a in mol.GetAtoms():
        tt = types[a.GetIdx()]
        if tt in PF.AROMATIC_C:
            n1, n2, n3 = sorted(n.GetIdx() for n in a.GetNeighbors())
            t = PF.improper_aromatic()
            tm.improper_types.setdefault(t.label, TermType(t.style, list(t.coeffs), t.source))
            tm.impropers.append((n1, n2, a.GetIdx(), n3, t.label))
        elif tt == "clp_CO2":
            c = next(n.GetIdx() for n in a.GetNeighbors() if n.GetSymbol() == "C")
            o1, o2 = sorted(n.GetIdx() for n in a.GetNeighbors() if n.GetSymbol() == "O")
            t = PF.improper_carboxylate()
            tm.improper_types.setdefault(t.label, TermType(t.style, list(t.coeffs), t.source))
            tm.impropers.append((c, o1, a.GetIdx(), o2, t.label))
    if any(t.style == "fourier" for t in tm.dihedral_types.values()):
        # a torsion with phase angles (Black et al.'s perfluoroethers): one dihedral style for the molecule, so every
        # OPLS torsion is written as the exactly equivalent fourier series
        for lbl, t in list(tm.dihedral_types.items()):
            if t.style == "opls":
                tm.dihedral_types[lbl] = TermType("fourier", list(PF.opls_to_fourier(tuple(t.coeffs))),
                                                  t.source + "; written as the equivalent fourier series")
        tm.styles["dihedral"] = "fourier"
        tm.notes.append("torsions with phase angles (Black et al.'s perfluoroethers): dihedral_style fourier; the OPLS "
                        "torsions are written as their exact fourier equivalents")
    if transfers:
        tm.tier = "transferred"
    tm.notes.append(f"recipe ({tm.tier}): {recipe}")
    for i, why in asg.charge_notes.items():
        tm.notes.append(f"atom {i} ({types[i]}) charge {why}")
    for why in dict.fromkeys(transfers):
        tm.notes.append(f"transfer: {why}")
    tm.notes += asg.notes
    if any(t in O.PERFLUORO_CARBONS for t in types) and len(set(types) & O.PERFLUORO_CARBONS) and any(
            lbl.startswith("perfluoro") for lbl in tm.dihedral_types):
        tm.notes.append("perfluoroalkyl C-C-C-C torsions use Watkins & Jorgensen's own torsion (GROMACS "
                        "dih_perfluoroalkane_CT_CT_CT_CT), not the hydrocarbon one a bond-type lookup would give")
    keys = ["jorgensen1996", "watkins2001", "gromacs"]
    for fams, _j, _label, refs in PF.RECIPES:
        if fams <= asg.families | {"alkane"}:
            keys += list(refs)
    if any(t.source.startswith("CL&P") for t in (*tm.bond_types.values(), *tm.angle_types.values(),
                                                 *tm.dihedral_types.values())) or any(t.startswith("clp_") for t in types):
        keys += ["clp"]
    if any(lbl.startswith("padua") for lbl in tm.dihedral_types):
        keys += ["padua2002", "clp"]
    tm.references = [PF.REFERENCES[k] for k in dict.fromkeys(keys) if k in PF.REFERENCES]
    _fccf_record(tm, fccf)
    return tm


# --------------------------------------------------------------------------------------- external backends
def driver_python() -> str | None:
    """The Python of the environment with AmberTools (and OpenFF), found next to its antechamber."""
    from ..chem import external

    return external.find_python_with("antechamber")


def _run_driver(task: dict, timeout: float = 1800.0) -> dict:
    py = driver_python()
    if py is None:
        raise ForceFieldError("AmberTools not found: the openff and gaff2 force fields run in a conda environment "
                              "with ambertools (and openff-toolkit-base, openff-interchange-base, openff-forcefields): "
                              "see quantabench.md.forcefield")
    env = dict(os.environ)
    bindir = str(Path(py).parent)
    env["PATH"] = bindir + os.pathsep + env.get("PATH", "")
    prefix = Path(py).parent.parent if os.name != "nt" else Path(py).parent
    if not env.get("AMBERHOME") and (prefix / "dat" / "leap").is_dir():
        env["AMBERHOME"] = str(prefix)
    with tempfile.TemporaryDirectory(prefix="qb_ff_") as tmp:
        tpath, rpath = Path(tmp) / "task.json", Path(tmp) / "result.json"
        tpath.write_text(json.dumps(task), encoding="utf-8")
        cp = subprocess.run([py, "-I", str(DRIVER), str(tpath), str(rpath)], cwd=tmp, env=env,  # noqa: S603
                            capture_output=True, text=True, timeout=timeout, stdin=subprocess.DEVNULL, errors="replace")
        if not rpath.is_file():
            tail = "\n".join((cp.stderr or cp.stdout or "").strip().splitlines()[-15:])
            raise ForceFieldError(f"force-field driver failed (exit {cp.returncode}):\n{tail}")
        result = json.loads(rpath.read_text(encoding="utf-8"))
    if not result.get("ok"):
        raise ForceFieldError(f"{task['backend']}: {result.get('error', 'failed')}")
    return result


def _type_external(mol: Chem.Mol, name: str, smiles: str, backend: str, offxml: str) -> TypedMolecule:
    task = {"backend": backend, "molblock": Chem.MolToMolBlock(mol), "net_charge": Chem.GetFormalCharge(mol),
            "offxml": offxml, "name": name}
    r = _run_driver(task)
    elements = [a.GetSymbol() for a in mol.GetAtoms()]
    if r["elements"] != elements:
        raise ForceFieldError(f"{backend}: the driver changed the atom order")
    d = {k: r[k] for k in ("label", "atom_types", "lj_types", "bonds", "angles", "dihedrals", "impropers",
                           "bond_types", "angle_types", "dihedral_types", "improper_types", "styles", "mixing",
                           "special_lj", "special_coul", "notes", "references", "versions")}
    d.update(name=name, smiles=smiles, forcefield=backend, elements=elements, charges=r["charges"],
             positions=mol.GetConformer().GetPositions(), formal_charge=Chem.GetFormalCharge(mol))
    tm = TypedMolecule.from_dict(d)
    # AM1-BCC charges come rounded from sqm/antechamber (GAFF2's sum to ±0.002 e for C6F14 and hexane): spread a
    # residue below 0.01 e evenly so the molecule is exactly neutral, and say so
    resid = tm.formal_charge - tm.net_charge
    if abs(resid) > 0.01:
        raise ForceFieldError(f"{backend}: charges sum to {tm.net_charge:+.4f}, not {tm.formal_charge:+d}")
    if abs(resid) > 1e-9:
        tm.charges = tm.charges + resid / tm.n_atoms
        tm.notes.append(f"the charges summed to {tm.formal_charge - resid:+.5f} e (rounding); {resid / tm.n_atoms:+.2e} e "
                        "added to every atom")
    return tm


@dataclass(frozen=True)
class Backend:
    key: str
    description: str
    external: bool


BACKENDS: dict[str, Backend] = {
    "oplsaa": Backend("oplsaa", "OPLS-AA + Watkins-Jorgensen perfluoroalkanes (alkanes, perfluoroalkanes, "
                                "(fluoro)benzenes), in process", False),
    "oplsaa-pf": Backend("oplsaa-pf", "OPLS-AA/PF: oplsaa + published fluorinated groups (semifluorinated chains, "
                                      "fluoroaromatics, alkyl fluorides, (fluoro)alcohols; FF-1), in process", False),
    "openff": Backend("openff", f"OpenFF Sage ({DEFAULT_OPENFF}) + AM1-BCC, through OpenFF Interchange (conda env)", True),
    "gaff2": Backend("gaff2", "GAFF2 + AM1-BCC through AmberTools antechamber/parmchk2/tleap and ParmEd (conda env)", True),
    LIGPARGEN_FF: Backend(LIGPARGEN_FF, "FF-2: OPLS-AA + 1.14*CM1A-LBCC charges from LigParGen 3 (BOSS), the local "
                                        "program, for neutral molecules the OPLS-AA backends refuse", True),
    LIGPARGEN_WJ_FF: Backend(LIGPARGEN_WJ_FF, "FF-2 with Watkins-Jorgensen 2001's Lennard-Jones on the perfluoroalkyl C "
                                              "and F (as oplsaa-pf types them); LigParGen's types, charges and bonded "
                                              "terms otherwise", True),
}


def backend_available(key: str) -> tuple[bool, str]:
    if key not in BACKENDS:
        return False, f"unknown force field {key!r} (choose from {', '.join(BACKENDS)})"
    if not BACKENDS[key].external:
        return True, ""
    if key in LIGPARGEN_FFS:
        from . import ligpargen as LPG

        prog = LPG.find_program()
        if prog is None:
            return False, ("LigParGen not found (molecules in its cache still type; " + LPG.SITE + ", or "
                           "quantabench-cli settings --engine-path ligpargen=PATH)")
        return True, f"LigParGen {prog.version} (BOSS {prog.boss or '?'}): {prog.path}"
    py = driver_python()
    return (py is not None), (py or "AmberTools not found (see quantabench.md.forcefield)")


def _refusal_reason(exc: Exception) -> str:
    """``oplsaa``'s refusal without its "Try --ff ..." advice (the switch is the advice taken)."""
    return str(exc).split(" Try --ff", 1)[0].rstrip(".") + "."


def type_molecule(smiles: str, name: str = "", ff: str | None = None, *, mol: Chem.Mol | None = None, seed: int = 42,
                  offxml: str = DEFAULT_OPENFF, overrides: dict | None = None,
                  fccf_torsion: str = O.FCCF_DEFAULT, ligpargen_charges: str = "raw") -> TypedMolecule:
    """Type ``smiles`` (or ``mol``: explicit H and one conformer, atom order kept) with force field ``ff``.

    ``ff=None`` is the default, ``oplsaa``, and switches to ``oplsaa-pf`` when ``oplsaa`` refuses a molecule
    ``oplsaa-pf`` types (with a note; ``TypedMolecule.ff_choice`` records it). An explicit ``ff="oplsaa"`` refuses.
    ``fccf_torsion``: the F-C-C-F torsion of the OPLS backends, ``gromacs`` (default) or ``wj2001``.
    ``ligpargen_charges``: the LigParGen force fields only: ``raw`` (default, LigParGen's charges) or ``symmetric``
    (averaged over symmetry-equivalent atoms)."""
    if ligpargen_charges not in ("raw", "symmetric"):
        raise ForceFieldError(f"LigParGen charges {ligpargen_charges!r}: choose raw or symmetric")
    if ligpargen_charges != "raw" and ff not in LIGPARGEN_FFS:
        raise ForceFieldError(f"the LigParGen charge option is for --ff {' or '.join(LIGPARGEN_FFS)}, not "
                              f"{ff or 'the default'}")
    if ff is not None and ff not in BACKENDS:
        raise ForceFieldError(f"unknown force field {ff!r} (choose from {', '.join(BACKENDS)})")
    if fccf_torsion not in FCCF_TORSIONS:
        raise ForceFieldError(f"F-C-C-F torsion {fccf_torsion!r}: choose {' or '.join(FCCF_TORSIONS)}")
    if ff is not None and ff not in OPLS_BACKENDS and fccf_torsion != O.FCCF_DEFAULT:
        raise ForceFieldError(f"the F-C-C-F torsion option is for the OPLS-AA force fields ({', '.join(OPLS_BACKENDS)}), "
                              f"not {ff}")
    if mol is None:
        mol = prepare_molecule(smiles, seed=seed)
    elif mol.GetNumConformers() == 0:
        raise ForceFieldError("the molecule needs a 3D conformer")
    if Chem.GetFormalCharge(mol) != 0:
        extra = ("; and LigParGen's 1.14*CM1A-LBCC charges are for neutral molecules only (LigParGen offers CM1A "
                 "charges for ions: md.ligpargen.typed_molecule(..., cgen='CM1A'))" if ff in LIGPARGEN_FFS else "")
        raise ForceFieldError(f"a pure liquid of ions is not set up here (net charge must be 0){extra}")
    smiles = smiles or Chem.MolToSmiles(Chem.RemoveHs(mol))
    name = name or smiles
    if ff is None:
        try:
            tm = _type_oplsaa(mol, name, smiles, fccf_torsion)
            choice = {"requested": "default", "default": DEFAULT_FF, "used": DEFAULT_FF, "automatic": False,
                      "reason": f"the default force field ({DEFAULT_FF}) types this molecule"}
        except ForceFieldError as exc1:
            why = _refusal_reason(exc1)
            try:
                tm = type_oplsaa_pf(mol, name, smiles, fccf_torsion)
            except ForceFieldError as exc2:
                raise ForceFieldError(f"the default force field refuses this molecule. {DEFAULT_FF}: {why} "
                                      f"{FALLBACK_FF}, tried next: {str(exc2).removeprefix('OPLS-AA/PF: ')}. Try --ff "
                                      f"{LIGPARGEN_FF} (OPLS-AA with LigParGen's charges, FF-2), or --ff openff or "
                                      "--ff gaff2 (cross-checks)") from exc2
            choice = {"requested": "default", "default": DEFAULT_FF, "used": FALLBACK_FF, "automatic": True,
                      "reason": f"{DEFAULT_FF} refused it: {why}", "strict": STRICT_NOTE}
            tm.notes.insert(0, f"force field: {FALLBACK_FF} chosen automatically because the default {DEFAULT_FF} "
                               f"refused this molecule ({why}); {STRICT_NOTE}")
    elif ff == "oplsaa":
        tm = _type_oplsaa(mol, name, smiles, fccf_torsion)
        choice = {"requested": ff, "used": ff, "automatic": False, "reason": "chosen explicitly"}
    elif ff == "oplsaa-pf":
        tm = type_oplsaa_pf(mol, name, smiles, fccf_torsion)
        choice = {"requested": ff, "used": ff, "automatic": False, "reason": "chosen explicitly"}
    elif ff in LIGPARGEN_FFS:
        from . import ligpargen as LPG

        tm = LPG.typed_molecule(mol, name, smiles, charges=ligpargen_charges,
                                lj="wj2001" if ff == LIGPARGEN_WJ_FF else "boss")
        choice = {"requested": ff, "used": ff, "automatic": False, "reason": "chosen explicitly"}
    else:
        tm = _type_external(mol, name, smiles, ff, offxml)
        choice = {"requested": ff, "used": ff, "automatic": False, "reason": "chosen explicitly"}
    tm.ff_choice = choice
    if overrides:
        tm.apply_overrides(overrides)
    tm.check()
    return tm


def choice_lines(tm: TypedMolecule) -> list[str]:
    """Plain-text lines on how the force field was chosen and its options (README.txt, the CLI); empty for a
    molecule typed before FF-1b."""
    c, out = tm.ff_choice, []
    if c:
        if c.get("automatic"):
            out.append(f"Force field: {c['used']}, chosen automatically. Requested: the default "
                       f"({c.get('default', DEFAULT_FF)}). Why: {c['reason']} {c.get('strict', STRICT_NOTE)}.")
        elif c.get("requested") == "default":
            out.append(f"Force field: {c.get('used', tm.forcefield)} (the default).")
        else:
            out.append(f"Force field: {c.get('used', tm.forcefield)} (chosen explicitly).")
    f, n = tm.options.get("fccf_torsion"), tm.options.get("fccf_dihedrals", 0)
    if f and (n or f != O.FCCF_DEFAULT):          # said where it matters; always recorded in options and ff.params
        out.append(f"F-C-C-F torsion: {f}, {FCCF_TORSIONS.get(f, '')}; {n} F-C-C-F dihedrals per molecule "
                   "(--fccf-torsion gromacs|wj2001).")
    if (tm.options or {}).get("ligpargen"):       # FF-2: where the parameters came from
        from . import ligpargen as LPG

        out.append("Parameters: " + LPG.provenance_line(tm))
    return out


def molar_volume_A3(tm: TypedMolecule, density_g_cm3: float) -> float:
    """Volume per molecule (Å³) at a mass density."""
    return tm.mass / density_g_cm3 / AVOGADRO * 1e24


def estimate_density(mol: Chem.Mol) -> tuple[float, str]:
    """Liquid density guess for packing the box (g/cm³, how): QuantaBench's packing-coefficient estimate
    (``chem.estimates``, about 3 % on organic liquids), else Girolami's rule, else 1.0."""
    from ..chem import estimates

    d, _notes = estimates.estimate(mol, d4=False)
    for key, how in (("density_packing_g_cm3", "packing-coefficient estimate (chem.estimates)"),
                     ("density_girolami_g_cm3", "Girolami estimate (chem.estimates)")):
        v = d.get(key)
        if v and math.isfinite(v) and 0.3 < v < 4.0:
            return float(v), how
    return 1.0, "no estimate: 1.0 g/cm³ assumed"


def describe_backends(file=sys.stdout) -> None:
    for key, b in BACKENDS.items():
        ok, why = backend_available(key)
        print(f"{key:9s} {'yes' if ok else 'no ':3s} {b.description}" + ("" if ok else f" [{why}]"), file=file)
    print(f"Default (no --ff): {DEFAULT_FF}; a molecule it refuses but {FALLBACK_FF} types gets {FALLBACK_FF}, with a "
          f"note and the choice recorded in run.json; --ff {DEFAULT_FF} refuses it. Option of the OPLS-AA force "
          f"fields: --fccf-torsion gromacs (default) | wj2001. {LIGPARGEN_FF} and {LIGPARGEN_WJ_FF} are used only when "
          "asked for.", file=file)
