"""How strong each bond of a molecule is (BDE-1): the enthalpy at 298.15 K of breaking it into two fragments in the gas phase.

    A-B  ->  A* + B*          BDE = H(A) + H(B) - H(A-B)

The method: the lowest conformer from RDKit and GFN2-xTB; the same bond cut in that geometry and each fragment relaxed;
enthalpy corrections (zero point and thermal) from GFN2-xTB frequencies; the electronic energies from a better method at
those geometries: a density functional through Psi4 (``DEFAULT_LEVEL``) or g-xTB (``"gxtb"``), which is instant. GFN2-xTB's
own energies are 20 kcal/mol off for bonds and are never used for them. A bare halogen atom also gets its spin-orbit energy.
docs/BOND_STRENGTHS.md compares the levels with Active Thermochemical Tables' bond enthalpies.

Only single bonds outside rings are broken: each fragment of a neutral molecule is then a radical (a doublet). For an anion
the extra electron can go either way: an odd number of electrons gives a doublet, an even one a closed shell, and the
cheaper of the two is reported with the charge on the fragment that keeps it (a carboxylate then loses CO2).

Bonds that are alike by symmetry are computed once (``Bond.count``), and so is a fragment that several bonds share (F, H).
"""

from __future__ import annotations

import csv
import json
import math
from collections.abc import Callable, Sequence
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

T_K = 298.15
KCAL_PER_EV = 23.060547830619
EV_PER_HARTREE = 27.211386245988
ATOM_H_EV = 2.5 * 8.617333262e-5 * T_K                # 5/2 RT of an atom: its whole enthalpy above its energy
CM1_EV = 1.239841984e-4
#: what spin-orbit coupling lowers a bare halogen atom by, eV: a third of its measured 2P splitting (NIST Atomic Spectra
#: Database, cm-1). No level here has it; in a molecule or a larger radical it is all but gone.
SPIN_ORBIT_EV = {z: -d / 3 * CM1_EV for z, d in ((9, 404.141), (17, 882.352), (35, 3685.24), (53, 7602.97))}
GXTB = "gxtb"
DEFAULT_LEVEL = "wb97m-v/def2-tzvppd"               # the best of those compared in docs/BOND_STRENGTHS.md
GEOMETRY_ENGINES = ("tblite-gfn2", "xtb-gfn2", "gfn2-xtb")
CONFORMERS = 3                                       # of the force field's lowest, optimized with GFN2-xTB


class BondStrengthError(ValueError):
    """A molecule or level the bond strengths cannot be computed for."""


# ------------------------------------------------------------------------------------------------- the bonds
@dataclass(frozen=True)
class Bond:
    """One kind of bond: atom indices of a representative (hydrogens included), and how many are like it."""

    i: int
    j: int
    label: str                               # "C2-C3": element and number as in the SMILES
    count: int
    fragments: tuple[str, str]               # SMILES of the pieces as they are drawn, radicals

    @property
    def kind(self) -> str:
        return "-".join(sorted(("".join(c for c in x if c.isalpha()) for x in self.label.split("-")), key=lambda s: (s != "C", s)))


def molecule(smiles: str):
    """The molecule with its hydrogens; refuses what has no single bond to break."""
    from rdkit import Chem, rdBase

    quiet = rdBase.BlockLogs()
    try:
        mol = Chem.MolFromSmiles(smiles)
    finally:
        del quiet
    if mol is None:
        raise BondStrengthError(f"RDKit cannot read the SMILES {smiles!r}")
    if len(Chem.GetMolFrags(mol)) > 1:
        raise BondStrengthError("one molecule at a time: this SMILES has several fragments")
    if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        raise BondStrengthError("the molecule is a radical already")
    if Chem.GetFormalCharge(mol) not in (0, -1):
        raise BondStrengthError("neutral molecules and singly charged anions only")
    return Chem.AddHs(mol)


def bonds(mol, hydrogens: bool = True, only: Sequence[str] = ()) -> list[Bond]:
    """The kinds of breakable bonds, in the molecule's order. ``only``: labels ("C2-C3") or kinds ("C-F") to keep."""
    from rdkit import Chem

    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    seen: dict[tuple, list] = {}
    for b in mol.GetBonds():
        a, c = b.GetBeginAtom(), b.GetEndAtom()
        if b.GetBondType() != Chem.BondType.SINGLE or b.IsInRing() or not hydrogens and "H" in (a.GetSymbol(), c.GetSymbol()):
            continue
        if a.GetFormalCharge() * c.GetFormalCharge() < 0:            # N+-O-: a dative bond drawn single
            continue
        key = tuple(sorted((ranks[a.GetIdx()], ranks[c.GetIdx()])))
        seen.setdefault(key, []).append((a.GetIdx(), c.GetIdx()))
    out = []
    for pairs in seen.values():
        i, j = pairs[0]
        label = "-".join(f"{mol.GetAtomWithIdx(k).GetSymbol()}{'' if mol.GetAtomWithIdx(k).GetSymbol() == 'H' else k + 1}"
                         for k in (i, j))
        out.append(Bond(i, j, label, len(pairs), tuple(_smiles(mol, x) for x in split(mol, i, j))))
    want = {w.strip().upper() for w in only if w.strip()}
    if want:
        keep = [b for b in out if {b.label.upper(), "-".join(reversed(b.label.split("-"))).upper(), b.kind.upper(),
                                   "-".join(reversed(b.kind.split("-"))).upper()} & want]
        if not keep:
            raise BondStrengthError(f"no such bond: {', '.join(only)}. There are {', '.join(b.label for b in out)}")
        out = keep
    if not out:
        raise BondStrengthError("no single bond outside a ring to break")
    return out


def split(mol, i: int, j: int) -> tuple[list[int], list[int]]:
    """The atoms on ``i``'s side and on ``j``'s side of the bond."""
    side, stack = {i}, [i]
    while stack:
        for n in mol.GetAtomWithIdx(stack.pop()).GetNeighbors():
            k = n.GetIdx()
            if k not in side and k != j:
                side.add(k)
                stack.append(k)
    return sorted(side), [k for k in range(mol.GetNumAtoms()) if k not in side]


def _smiles(mol, atoms: Sequence[int]) -> str:
    """The fragment's SMILES with its radical: a name for it, the same for the same fragment of another bond."""
    from rdkit import Chem

    keep = set(atoms)
    rw = Chem.RWMol(mol)
    for b in list(mol.GetBonds()):
        a, c = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if (a in keep) != (c in keep):
            k = a if a in keep else c
            rw.RemoveBond(a, c)
            rw.GetAtomWithIdx(k).SetNumRadicalElectrons(1)
            rw.GetAtomWithIdx(k).SetNoImplicit(True)
    for k in sorted(set(range(mol.GetNumAtoms())) - keep, reverse=True):
        rw.RemoveAtom(k)
    frag = rw.GetMol()
    frag.UpdatePropertyCache(strict=False)
    return Chem.MolToSmiles(Chem.RemoveHs(frag, sanitize=False)) if frag.GetNumHeavyAtoms() else "[H]"


# ------------------------------------------------------------------------------------------------- the results
@dataclass
class Strength:
    bond: Bond
    bde_kcal: float                          # enthalpy at 298.15 K
    products: tuple[str, str]
    charges: tuple[int, int] = (0, 0)
    electronic_kcal: float = 0.0             # without the zero point and thermal terms
    notes: list[str] = field(default_factory=list)

    @property
    def bde_kj(self) -> float:
        return self.bde_kcal * 4.184


@dataclass
class Result:
    name: str
    smiles: str
    level: str
    strengths: list[Strength]
    formula: str = ""
    notes: list[str] = field(default_factory=list)

    @property
    def weakest(self) -> Strength:
        return min(self.strengths, key=lambda s: s.bde_kcal)

    def to_json(self) -> dict:
        return {"name": self.name, "smiles": self.smiles, "formula": self.formula, "level": self.level, "temperature_K": T_K,
                "notes": self.notes, "bonds": [{**asdict(s), "bde_kJ_mol": s.bde_kj, "kind": s.bond.kind} for s in self.strengths]}


def available(level: str = "") -> tuple[bool, str]:
    """Whether ``level`` can run here ("" = the default or, without Psi4, g-xTB), and why not."""
    if not geometry_engine():
        return False, "no GFN2-xTB here: pip install tblite, or the xtb program (docs/ENGINES.md)"
    ok, why = _level_available(choose_level(level))
    return ok, why if ok or level else f"needs Psi4 or g-xTB. {why}"


def geometry_engine() -> str:
    from . import engines

    return next((k for k in GEOMETRY_ENGINES if engines.available(k, quick=True)[0]), "")


def _level_available(level: str) -> tuple[bool, str]:
    if level == GXTB:
        from . import eng_gxtb

        return eng_gxtb.available()
    from . import qm

    return qm.available()


def choose_level(level: str = "") -> str:
    """The level as it is run: ``GXTB`` or ``functional/basis``; "" takes the default where Psi4 is there, else g-xTB."""
    from . import qm

    text = (level or "").strip().lower()
    if not text:
        return DEFAULT_LEVEL if qm.available()[0] or not _level_available(GXTB)[0] else GXTB
    if text in (GXTB, "g-xtb"):
        return GXTB
    try:
        return "/".join(qm.parse_level(text))
    except ValueError as exc:
        raise BondStrengthError(str(exc)) from exc


# ------------------------------------------------------------------------------------------------- the calculation
@dataclass
class _Species:
    numbers: list[int]
    positions: np.ndarray
    charge: int
    multiplicity: int
    correction_ev: float = 0.0               # enthalpy at 298.15 K above the electronic energy
    energy_ev: float = 0.0                   # at the level asked for
    notes: list[str] = field(default_factory=list)

    @property
    def enthalpy_ev(self) -> float:
        return self.energy_ev + self.correction_ev


def _relax(sp: _Species, engine: str, should_stop=None) -> float:
    """Optimize with GFN2-xTB and set the enthalpy correction; the GFN2 energy in eV."""
    from ase import Atoms

    from . import engines, vibrations
    from .optimize import optimize

    if len(sp.numbers) == 1:
        sp.correction_ev = ATOM_H_EV + (SPIN_ORBIT_EV.get(sp.numbers[0], 0.0) if sp.multiplicity == 2 else 0.0)
        return 0.0
    atoms = Atoms(sp.numbers, sp.positions)
    atoms.calc = engines.make_calculator(engine, sp.numbers, charge=sp.charge, multiplicity=sp.multiplicity)
    opt = optimize(atoms, fmax=0.01, steps=1000, should_stop=should_stop)
    v = vibrations.analyze(atoms, engine, charge=sp.charge, multiplicity=sp.multiplicity, temperature=T_K, ir=False, imag_retries=2,
                           should_stop=should_stop)
    sp.positions = np.asarray(v.positions if getattr(v, "positions", None) is not None else atoms.positions, float)
    sp.correction_ev = float(v.thermo.enthalpy_ev - v.thermo.potential_energy_ev)
    if not opt.converged:
        sp.notes.append("the GFN2-xTB geometry did not converge")
    if v.n_imaginary:
        sp.notes.append(f"{v.n_imaginary} imaginary frequency left")
    return float(v.thermo.potential_energy_ev)


def _energy(sp: _Species, level: str, folder: Path, threads: int, should_stop=None) -> float:
    return level_energy(sp.numbers, sp.positions, level, folder, charge=sp.charge, multiplicity=sp.multiplicity, threads=threads,
                        should_stop=should_stop)


def level_energy(numbers: Sequence[int], positions, level: str, folder: Path, *, charge: int = 0, multiplicity: int = 1,
                 threads: int = 1, ghosts: Sequence[int] = (), should_stop=None) -> float:
    """The gas-phase electronic energy at ``level`` (``GXTB`` or ``functional/basis``), eV. ``ghosts``: atoms that lend only their
    basis functions (a density functional's counterpoise correction)."""
    if level == GXTB:
        from . import eng_gxtb

        return EV_PER_HARTREE * eng_gxtb.single_point(folder, numbers, positions, charge, multiplicity, threads=threads,
                                                       should_stop=should_stop)
    from rdkit import Chem

    from . import external, qm

    table = Chem.GetPeriodicTable()
    method, basis = level.split("/", 1)
    task = {"symbols": [table.GetElementSymbol(int(z)) for z in numbers], "ghosts": [int(i) for i in ghosts],
            "conformers": [{"id": 0, "positions_A": np.round(np.asarray(positions, float), 8).tolist()}], "charge": charge,
            "multiplicity": multiplicity, "method": method, "basis": basis, "task": "energy", "properties": False,
            "polarizability": False, "cubes": False, "hessian": False, "threads": threads, "memory_gb": qm.memory_gb(None),
            "solvent_pcm": None, "output": qm.PSI4_OUTPUT}
    out = qm.run_driver(task, folder, external.find_python_with("psi4", "psi4_python"), threads=threads,
                        should_stop=should_stop or (lambda: False))
    return EV_PER_HARTREE * float(out["conformers"][0]["energy_hartree"])


def _parent(mol, engine: str, threads: int, seed: int, should_stop) -> _Species:
    """The molecule in its lowest conformer."""
    from rdkit import Chem

    from . import conformers as confs

    cs = confs.generate(mol, max_conformers=30, seed=seed, threads=threads, timeout_s=0, window_kcal=10.0)
    numbers = [a.GetAtomicNum() for a in cs.mol.GetAtoms()]
    best: tuple[float, _Species] | None = None
    for i in cs.conf_ids[:CONFORMERS]:
        sp = _Species(numbers, cs.mol.GetConformer(int(i)).GetPositions(), Chem.GetFormalCharge(mol), 1)
        e = _relax(sp, engine, should_stop)
        if best is None or e < best[0]:
            best = (e, sp)
    return best[1]


def _charge_options(charge: int, drawn: tuple[int, int]) -> list[tuple[int, int]]:
    return [(0, 0)] if charge == 0 and drawn == (0, 0) else list(dict.fromkeys([drawn, (charge, 0), (0, charge)]))


def compute(smiles: str, level: str = "", *, name: str = "", hydrogens: bool = True, only: Sequence[str] = (), threads: int = 1,
            seed: int = 42, should_stop: Callable[[], bool] | None = None,
            progress: Callable[[int, int, str], None] | None = None) -> Result:
    """The strength of every kind of bond in ``smiles``, weakest first."""
    from rdkit.Chem import rdMolDescriptors

    from . import external

    mol = molecule(smiles)
    kinds = bonds(mol, hydrogens, only)
    level = choose_level(level)
    ok, why = _level_available(level)
    engine = geometry_engine()
    if not engine:
        raise BondStrengthError(available(level)[1])
    if not ok:
        raise BondStrengthError(f"{level}: {why}")
    charge = sum(a.GetFormalCharge() for a in mol.GetAtoms())

    # what has to be computed: the molecule and every distinct (fragment, charge)
    jobs: dict[tuple[str, int], tuple[Bond, int]] = {}
    plans: list[tuple[Bond, list[tuple[int, int]]]] = []
    for b in kinds:
        sides = split(mol, b.i, b.j)
        drawn = tuple(sum(mol.GetAtomWithIdx(k).GetFormalCharge() for k in s) for s in sides)
        options = _charge_options(charge, drawn)
        plans.append((b, options))
        for q in options:
            for side in (0, 1):
                jobs.setdefault((b.fragments[side], q[side]), (b, side))
    total, done = 1 + len(jobs), 0

    def step(text: str) -> None:
        nonlocal done
        done += 1
        if progress:
            progress(done, total, text)

    with external.work_dir("bonds") as d:
        parent = _parent(mol, engine, threads, seed, should_stop)
        parent.energy_ev = _energy(parent, level, d / "molecule", threads, should_stop)
        step("the molecule")
        species: dict[tuple[str, int], _Species] = {}
        for n, ((frag, q), (b, side)) in enumerate(jobs.items()):
            atoms = split(mol, b.i, b.j)[side]
            numbers = [mol.GetAtomWithIdx(k).GetAtomicNum() for k in atoms]
            sp = _Species(numbers, parent.positions[atoms], q, 1 if (sum(numbers) - q) % 2 == 0 else 2)
            _relax(sp, engine, should_stop)
            sp.energy_ev = _energy(sp, level, d / f"f{n}", threads, should_stop)
            species[frag, q] = sp
            step(frag)

    out = []
    for b, options in plans:
        best = None
        for q in options:
            pair = [species[b.fragments[s], q[s]] for s in (0, 1)]
            h = sum(p.enthalpy_ev for p in pair) - parent.enthalpy_ev
            if best is None or h < best[0]:
                best = (h, q, sum(p.energy_ev for p in pair) - parent.energy_ev, [n for p in pair for n in p.notes])
        out.append(Strength(b, best[0] * KCAL_PER_EV, b.fragments, best[1], best[2] * KCAL_PER_EV, best[3]))
    out.sort(key=lambda s: s.bde_kcal)
    return Result(name or smiles, smiles, level, out, rdMolDescriptors.CalcMolFormula(mol), parent.notes)


# ------------------------------------------------------------------------------------------------- output
COLUMNS = ("name", "smiles", "bond", "kind", "count", "bde_kcal_mol", "bde_kJ_mol", "fragment_1", "fragment_2", "charge_1", "charge_2",
           "level", "notes")


def rows(r: Result) -> list[dict]:
    return [dict(zip(COLUMNS, (r.name, r.smiles, s.bond.label, s.bond.kind, s.bond.count, round(s.bde_kcal, 2), round(s.bde_kj, 1),
                               *s.products, *s.charges, r.level, "; ".join(s.notes)), strict=True)) for s in r.strengths]


def write_csv(path: str | Path, results: Sequence[Result]) -> Path:
    path = Path(path)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, COLUMNS)
        w.writeheader()
        for r in results:
            w.writerows(rows(r))
    return path


def report(r: Result) -> list[str]:
    """The table for a terminal, weakest bond first."""
    L = [f"{r.name} ({r.formula}): bond enthalpies at 298 K in the gas phase, {level_text(r.level)}", ""]
    products = [" + ".join(p + (" (-)" if q < 0 else "") for p, q in zip(s.products, s.charges, strict=True)) for s in r.strengths]
    w = max(5, *(len(s.bond.label) for s in r.strengths))
    L.append(f"  {'bond':<{w}}  alike  kcal/mol  kJ/mol  breaks into")
    L += [f"  {s.bond.label:<{w}}  {s.bond.count:>5}  {s.bde_kcal:8.1f}  {s.bde_kj:6.0f}  {p}" + (f"   [{'; '.join(s.notes)}]" if s.notes else "")
          for s, p in zip(r.strengths, products, strict=True)]
    gap = r.strengths[1].bde_kcal - r.strengths[0].bde_kcal if len(r.strengths) > 1 else math.inf
    if gap < 2.0:
        L += ["", f"  The two weakest bonds are {gap:.1f} kcal/mol apart, less than the method can tell apart."]
    return L + [f"  {n}" for n in r.notes]


def picture(r: Result, dark: bool = False) -> str:
    """The structure as SVG with every bond's strength (kcal/mol) on it and the weakest one marked. A C-H strength stands at
    its atom, the lowest where an atom has several kinds."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit.Chem.Draw import rdMolDraw2D

    full = molecule(r.smiles)
    ranks = list(Chem.CanonicalRankAtoms(full, breakTies=False))
    by_ranks = {tuple(sorted((ranks[s.bond.i], ranks[s.bond.j]))): s for s in r.strengths}
    mol = Chem.RemoveHs(full)
    if not mol.GetNumBonds():
        mol = full
    AllChem.Compute2DCoords(mol)
    weak, marked, atoms = r.weakest, [], []
    for b in mol.GetBonds():                                         # heavy atoms keep their indices
        s = by_ranks.get(tuple(sorted((ranks[b.GetBeginAtomIdx()], ranks[b.GetEndAtomIdx()]))))
        if s is not None:
            b.SetProp("bondNote", f"{s.bde_kcal:.0f}")
            if s is weak:
                marked.append(b.GetIdx())
    for a in full.GetAtoms():
        if a.GetAtomicNum() > 1 and mol is not full:
            hs = [by_ranks.get(tuple(sorted((ranks[a.GetIdx()], ranks[n.GetIdx()])))) for n in a.GetNeighbors()
                  if n.GetAtomicNum() == 1]
            hs = [h for h in hs if h is not None]
            if hs:
                low = min(hs, key=lambda x: x.bde_kcal)
                mol.GetAtomWithIdx(a.GetIdx()).SetProp("atomNote", f"H {low.bde_kcal:.0f}")
                if low is weak:
                    atoms.append(a.GetIdx())
    d = rdMolDraw2D.MolDraw2DSVG(640, 380)
    o = d.drawOptions()
    if dark:
        rdMolDraw2D.SetDarkMode(o)
    o.clearBackground = False
    o.annotationFontScale = 0.65
    note = (0.62, 0.78, 1.0) if dark else (0.10, 0.30, 0.65)
    o.setAnnotationColour(note)
    o.setAtomNoteColour(note)
    o.setBondNoteColour(note)
    o.setHighlightColour((0.55, 0.36, 0.05) if dark else (1.0, 0.80, 0.45))
    o.highlightRadius = 0.35
    rdMolDraw2D.PrepareAndDrawMolecule(d, mol, highlightAtoms=atoms, highlightBonds=marked)
    d.FinishDrawing()
    return d.GetDrawingText()


def level_text(level: str) -> str:
    return ("g-xTB" if level == GXTB else level) + " on GFN2-xTB geometries"


def to_json(results: Sequence[Result]) -> str:
    return json.dumps([r.to_json() for r in results], ensure_ascii=False, indent=1)
