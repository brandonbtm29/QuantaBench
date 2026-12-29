"""pKa from quantum chemistry (PKA-1): for every acidic hydrogen of a molecule the pH at which half of it is gone, and for every basic nitrogen
the pKa of its ammonium form.

    r = compute("OC(=O)C(F)(F)C(F)(F)F")                 # Result: its sites, the lowest acid pKa first
    r = compute(smiles, relatives=[("OC(=O)C(F)(F)F", 0.03)])     # the same from a measured relative of the same kind
    state(r, ph=7.4)                                     # the share of each site that is charged

**How.** A proton leaves: HA -> A- + H+. The energies of HA and A- come from GFN2-xTB in water (ALPB): the three best conformers of the neutral
molecule are relaxed, then the same three without (or with one more) proton, and the lowest of each counts. Their difference D follows the measured pKa along a straight line, one line per kind of group:

    pKa = a D + b

The lines (in ``KINDS``) are fitted by ``scripts/fit_pka.py`` to IUPAC's graded values (``chem.iupac_pka``) at 25 °C. The slope is far from the 0.73
per kcal/mol of a perfect calculation, because a continuum exaggerates what substituents do to an ion; the fit takes care of that, as long as the
molecule is of the kinds it saw. The proton itself, the zero point energy and the entropy are the same for a kind of group, so they are in b;
frequencies were tried and changed nothing.

**A relative.** With the measured pKa of a molecule with the same group, only the difference in D is needed: pKa = pKa(relative) + a (D - D(relative)).

**What a number means.** The pKa of one site while all the others stay as they are in the neutral molecule (microscopic). For a molecule with two
acid groups the second pKa is higher than its own number here, because the first charge holds the proton back.
"""

from __future__ import annotations

import csv
import json
import math
import os
from collections.abc import Callable, Iterable, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

KCAL_PER_EV = 23.060547830619026
CONFORMERS, KEEP = 12, 3
LEVEL = "GFN2-xTB in water (ALPB)"


class PkaError(ValueError):
    """The molecule cannot be done, or the program is missing."""


@dataclass(frozen=True)
class Kind:
    """A kind of group. ``smarts``: its first atom loses or takes the proton. The line's ``mae`` is the mean error for molecules left out
    of the fit."""

    key: str
    label: str
    smarts: str
    acid: bool
    slope: float = 0.0
    intercept: float = 0.0
    mae: float = 0.0
    n: int = 0
    low: float = 0.0                         # the range of D it was fitted on, kcal/mol
    high: float = 0.0
    near: float = 0.0                        # the mean error of going by the most similar measured relative instead
    note: str = ""

    @property
    def fitted(self) -> bool:
        return self.n > 0


_AMINE = "!$(N-[!#6;!#1]);!$(N-C=[O,N,S]);!$(N-c);!$(N-C=C);!$(N-C#N);+0"
_NO_LINE = "no measured values to calibrate this kind of group"
#: tried in this order: an atom belongs to the first kind that matches it
KINDS: tuple[Kind, ...] = (
    Kind("sulfonic", "sulfonic acid", "[OX2H1]S(=O)(=O)", True, note="a strong acid: its pKa lies below 0"),
    Kind("sulfonimide", "N-H between two sulfonyls", "[NX3;H1]([SX4](=O)=O)([SX4](=O)=O)", True, note="a strong acid: its pKa lies below 2"),
    Kind("phosphonic", "phosphonic or phosphinic acid", "[OX2H1]P(=O)", True),
    Kind("peroxy", "hydroperoxide or peroxy acid", "[OX2H1][OX2]", True),
    Kind("carboxylic", "carboxylic acid", "[OX2H1][CX3]=O", True,
         0.1541, -14.887, 0.42, 60, 100.7, 125.4, 0.12),
    Kind("hydroxamic", "hydroxamic acid", "[OX2H1][NX3]C=O", True,
         0.1194, -7.346, 0.34, 32, 121.6, 138.9, 0.22),
    Kind("oxime", "oxime", "[OX2H1][NX2]=C", True,
         0.2136, -18.951, 0.67, 50, 111.7, 148.3, 0.48),
    Kind("lactim", "OH or SH beside a ring nitrogen", "[O,S;X2;H1]c[n;X2]", True, note="mostly in its other form, with the hydrogen on the nitrogen: draw that"),
    Kind("phenol", "phenol", "[OX2H1]c", True,
         0.1877, -16.353, 0.40, 60, 104.9, 144.2, 0.40),
    Kind("enol", "enol", "[OX2H1][CX3]=[CX3]", True),
    Kind("alcohol", "alcohol", "[OX2H1][CX4]", True,
         0.1961, -14.799, 1.17, 36, 97.3, 160.0, 0.64),
    Kind("thioacid", "thioacid", "[SX2H1][CX3]=[O,S,N]", True),
    Kind("thiol", "thiol", "[SX2H1][CX4,c]", True,
         0.3403, -35.417, 0.78, 60, 112.9, 138.3, 0.53),
    Kind("acylsulfonamide", "N-H between a carbonyl and a sulfonyl", "[#7;X3;H1]([#6]=[O,S])[SX4](=O)=O", True),
    Kind("sulfonamide", "sulfonamide", "[NX3;H1,H2;!$(N-C=[O,S])][SX4](=O)=O", True,
         0.1759, -13.668, 1.04, 32, 106.8, 132.6, 1.13),
    Kind("imide", "N-H between two carbonyls", "[#7;X3;H1]([#6]=[O,S])[#6]=[O,S]", True,
         0.2174, -18.290, 0.47, 60, 114.2, 133.3, 0.38),
    Kind("azole-nh", "N-H of an azole", "[nX3;H1;r5]", True,
         0.2105, -17.426, 1.35, 60, 103.0, 142.2, 0.63),
    Kind("primary-amine", "primary amine", f"[NX3;H2;{_AMINE}][CX4]", False,
         0.3325, -30.836, 0.75, 60, 92.2, 125.0, 0.63),
    Kind("secondary-amine", "secondary amine", f"[NX3;H1;{_AMINE}]([CX4])[CX4]", False,
         0.2400, -18.822, 0.78, 60, 104.5, 121.3, 0.36),
    Kind("tertiary-amine", "tertiary amine", f"[NX3;H0;{_AMINE}]([CX4])([CX4])[CX4]", False,
         0.3898, -36.894, 1.02, 60, 103.8, 121.0, 1.34),
    Kind("amidine", "amidine or guanidine", "[NX2;+0;!$(N-[!#6;!#1]);!$(N-C=[O,S]);!$(N-S)]=[CX3][NX3;!$(N-C=[O,S]);!$(N-S)]", False),
    Kind("aniline", "aromatic amine", "[NX3;H0,H1,H2;!$(N-[C,S]=[O,N,S]);!$(N-S);!$(N-[N,O]);!$(N(c)c);+0][$(c1ccccc1)]", False,
         0.2304, -20.824, 0.70, 60, 91.4, 114.6, 0.39),
    Kind("pyridine", "pyridine or quinoline", "[nX2;r6;$(n1ccccc1);+0]", False,
         0.2682, -25.707, 0.69, 60, 91.9, 123.6, 0.61),
    Kind("azine", "ring nitrogen of a diazine or triazine", "[nX2;r6;+0]", False,
         0.2469, -24.819, 0.85, 24, 98.7, 115.2, 0.58),
    Kind("imidazole", "imidazole", "[nX2;r5;$(n1cncc1);+0]", False,
         0.3223, -32.488, 0.50, 60, 105.3, 124.4, 0.32),
    Kind("azole", "ring nitrogen of another azole", "[nX2;r5;+0]", False,
         0.4158, -43.316, 1.24, 60, 89.4, 116.3, 0.49),
)
BY_KEY = {k.key: k for k in KINDS}
#: without a line and stronger than anything that has one: gone at every pH of interest
STRONG = ("sulfonic", "sulfonimide")


@dataclass
class Site:
    atom: int                                # of the molecule as drawn (heavy atoms), from 0
    element: str
    kind: str
    label: str
    acid: bool
    partner: str                             # SMILES of the form after the proton left, or came
    dE_kcal: float                           # E(without the proton) - E(with it), in water
    pka: float | None = None
    error: float | None = None               # the mean error of the line, or of the way over a relative
    outside: bool = False                    # beyond the range the line was fitted on
    relative: float | None = None            # from the measured relatives
    relative_error: float | None = None
    note: str = ""
    measured: object | None = None           # thermoml.Estimate, of the strongest acid and the strongest base (``compare``)

    @property
    def best(self) -> float | None:
        return self.relative if self.relative is not None else self.pka

    @property
    def best_error(self) -> float | None:
        return self.relative_error if self.relative is not None else self.error

    @property
    def strong(self) -> bool:
        return self.best is None and self.kind in STRONG

    def share(self, ph: float) -> float | None:
        """The share (0 to 1) that is charged at the pH; None when that is not known."""
        return 1.0 if self.strong else None if self.best is None else charged(self.best, ph, self.acid)


@dataclass
class Result:
    name: str
    smiles: str                              # the neutral form that was computed
    sites: list[Site]
    engine: str
    relatives: list[dict] = field(default_factory=list)          # what the relatives gave
    notes: list[str] = field(default_factory=list)
    order: list[int] = field(default_factory=list)               # the atoms of ``smiles`` as numbered in ``sites``

    @property
    def acids(self) -> list[Site]:
        return [s for s in self.sites if s.acid]

    @property
    def bases(self) -> list[Site]:
        return [s for s in self.sites if not s.acid]

    def to_dict(self) -> dict:
        d = asdict(self)
        for s, x in zip(d["sites"], self.sites, strict=True):
            s["best"], s["best_error"] = x.best, x.best_error
        d.pop("order")
        for s in d["sites"]:
            s["dE_kcal"] = s["dE_kcal"] if math.isfinite(s["dE_kcal"]) else None
        return {**d, "level": LEVEL}


# ------------------------------------------------------------------------------------------------ the molecule and its sites
def molecule(smiles: str):
    """The neutral molecule of a SMILES and whether that differs from what was drawn."""
    from rdkit import Chem, rdBase
    from rdkit.Chem.MolStandardize import rdMolStandardize

    quiet = rdBase.BlockLogs()
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            raise PkaError(f"{smiles}: not a SMILES")
        if len(Chem.GetMolFrags(mol)) > 1:
            raise PkaError(f"{smiles}: one molecule at a time; leave the counter-ion out")
        if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
            raise PkaError(f"{smiles}: a radical")
        neutral = rdMolStandardize.Uncharger(canonicalOrder=True).uncharge(mol)
        Chem.SanitizeMol(neutral)
    finally:
        del quiet
    return neutral, Chem.MolToSmiles(neutral) != Chem.MolToSmiles(mol)


def _shifted(mol, atom: int, protons: int):
    """The molecule with a proton more (+1) or less (-1) on the atom; None when that is no molecule."""
    from rdkit import Chem

    m = Chem.RWMol(mol)
    a = m.GetAtomWithIdx(atom)
    h = a.GetTotalNumHs() + protons
    if h < 0:
        return None
    a.SetNoImplicit(True)
    a.SetNumExplicitHs(h)
    a.SetFormalCharge(a.GetFormalCharge() + protons)
    try:
        Chem.SanitizeMol(m)
    except (ValueError, RuntimeError):
        return None
    return m.GetMol()


def find_sites(mol, only: str = "") -> list[tuple[int, Kind, object]]:
    """(atom, kind, the molecule without or with the proton) of each different site; ``only``: "acid" or "base"."""
    from rdkit import Chem

    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    taken: set[int] = set()
    out, seen = [], set()
    for kind in KINDS:
        patt = Chem.MolFromSmarts(kind.smarts)
        for match in mol.GetSubstructMatches(patt, uniquify=False):
            i = match[0]
            if i in taken:
                continue
            taken.add(i)
            if (kind.acid and only == "base") or (not kind.acid and only == "acid") or (ranks[i], kind.acid) in seen:
                continue
            seen.add((ranks[i], kind.acid))
            other = _shifted(mol, i, -1 if kind.acid else 1)
            if other is not None:
                out.append((i, kind, other))
    return out


# ------------------------------------------------------------------------------------------------ energies in water
def engine() -> str:
    """The GFN2-xTB that runs here: the xtb program (quicker), else tblite; "" without either."""
    from . import engines

    return next((k for k in ("xtb-gfn2", "tblite-gfn2") if engines.available(k, quick=True)[0]), "")


def available() -> tuple[bool, str]:
    return (True, "") if engine() else (False, "GFN2-xTB is missing: pip install tblite, or the xtb program")


def _relax(m, starts, engine_: str, threads: int, should_stop) -> tuple[list[tuple[float, np.ndarray]], str]:
    """GFN2-xTB in water from each start of the molecule ``m`` (hydrogens included): (kcal/mol, positions), lowest first, of those that still
    are the molecule, and what became of the others."""
    from ase import Atoms
    from rdkit import Chem

    from . import engines, external
    from .binding import changed
    from .optimize import optimize

    numbers = [a.GetAtomicNum() for a in m.GetAtoms()]
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds()]
    charge = Chem.GetFormalCharge(m)

    def one(start):
        atoms = Atoms(numbers, start)
        try:
            if engine_ == "xtb-gfn2":
                from . import eng_xtb

                e = eng_xtb.native_optimize(atoms, 0.03, 500, should_stop, method=engine_, charge=charge, solvent="water", threads=1).energy_ev
            else:
                atoms.calc = engines.make_calculator(engine_, numbers, charge=charge, solvent="water", threads=1)
                optimize(atoms, fmax=0.03, steps=500, should_stop=should_stop)
                e = float(atoms.get_potential_energy())
        except external.ExternalProgramError:
            return math.nan, None, "GFN2-xTB could not relax it"
        return e * KCAL_PER_EV, atoms.get_positions(), changed(numbers, atoms.get_positions(), bonds)

    with ThreadPoolExecutor(max(1, min(threads, len(starts)))) as pool:
        got = list(pool.map(one, starts))
    good = sorted(((e, p) for e, p, why in got if not why and math.isfinite(e)), key=lambda x: x[0])
    return good, next((why for _e, _p, why in got if why), "")


def _ion(m, positions: np.ndarray, atom: int, acid: bool):
    """The molecule ``m`` (hydrogens included) at ``positions`` without a proton of ``atom``, or with one more: (molecule, positions)."""
    from rdkit import Chem
    from rdkit.Geometry import Point3D

    m = Chem.RWMol(m)
    conf = Chem.Conformer(m.GetNumAtoms())
    for i, p in enumerate(positions):
        conf.SetAtomPosition(i, Point3D(*map(float, p)))
    m.RemoveAllConformers()
    m.AddConformer(conf)
    a = m.GetAtomWithIdx(atom)
    a.SetNoImplicit(True)
    a.SetFormalCharge(a.GetFormalCharge() + (-1 if acid else 1))
    if acid:
        a.SetNumExplicitHs(0)
        m.RemoveAtom(next(n.GetIdx() for n in a.GetNeighbors() if n.GetAtomicNum() == 1))
        out = m.GetMol()
        Chem.SanitizeMol(out)
    else:
        a.SetNumExplicitHs(1)
        out = m.GetMol()
        Chem.SanitizeMol(out)
        out = Chem.AddHs(out, addCoords=True)
    return out, out.GetConformer().GetPositions()


def losses(mol, sites, name: str = "", *, engine_: str = "", threads: int = 1, seed: int = 42, should_stop=None, step=lambda: None) -> list:
    """D of each site (``find_sites``), the GFN2-xTB energy in water without the proton minus with it (kcal/mol), or a text when the ion does not
    hold together. Both forms relax from the same conformers: an alkoxide that starts elsewhere may lose HF at once."""
    from rdkit import Chem

    from . import conformers as confs

    engine_ = engine_ or engine()
    cs = confs.generate(Chem.AddHs(mol), max_conformers=CONFORMERS, seed=seed, threads=1, timeout_s=0, window_kcal=10.0)
    m = Chem.Mol(cs.mol)
    neutral, why = _relax(m, [m.GetConformer(int(i)).GetPositions() for i in cs.conf_ids[:KEEP]], engine_, threads, should_stop)
    if not neutral:
        raise PkaError(f"{name or Chem.MolToSmiles(mol)}: {why}")
    step()
    out = []
    for i, kind, _other in sites:
        ions = [_ion(m, p, i, kind.acid) for _e, p in neutral]
        got, why = _relax(ions[0][0], [p for _m, p in ions], engine_, threads, should_stop)
        out.append((got[0][0] - neutral[0][0] if kind.acid else neutral[0][0] - got[0][0]) if got else why)
        step()
    return out


# ------------------------------------------------------------------------------------------------ the calculation
def _line(site: Site, kind: Kind) -> None:
    if kind.fitted:
        site.pka = kind.slope * site.dE_kcal + kind.intercept
        site.error = kind.mae
        margin = 0.1 * (kind.high - kind.low)
        site.outside = not kind.low - margin <= site.dE_kcal <= kind.high + margin
    else:
        site.note = kind.note or _NO_LINE


def compute(smiles: str, *, name: str = "", only: str = "", relatives: Sequence[tuple[str, float]] = (), threads: int = 0, seed: int = 42,
            progress: Callable[[int, int], None] | None = None, should_stop: Callable[[], bool] | None = None) -> Result:
    """Every site's pKa (module docstring). ``only``: "acid" or "base". ``relatives``: (SMILES, measured pKa) of molecules with the same kind of
    group; each gives its strongest acid's, or strongest base's, value to the sites of that kind."""
    from rdkit import Chem

    eng = engine()
    if not eng:
        raise PkaError(available()[1])
    threads = threads or min(KEEP, os.cpu_count() or 1)
    mol, changed = molecule(smiles)
    found = find_sites(mol, only)
    if not found:
        raise PkaError(f"{name or smiles}: no acid hydrogen and no basic nitrogen of a kind that is known here" if not only else
                       f"{name or smiles}: no {'acid hydrogen' if only == 'acid' else 'basic nitrogen'} of a kind that is known here")
    done, total = 0, 1 + len(found) + sum(1 + len([f for f in find_sites(molecule(x)[0]) if f[1].fitted]) for x, _v in relatives)

    def step() -> None:
        nonlocal done
        done += 1
        if progress is not None:
            progress(done, total)

    if progress is not None:
        progress(0, total)
    sites = []
    for (i, kind, other), d in zip(found, losses(mol, found, name, engine_=eng, threads=threads, seed=seed, should_stop=should_stop, step=step),
                                   strict=True):
        s = Site(i, mol.GetAtomWithIdx(i).GetSymbol(), kind.key, kind.label, kind.acid, Chem.MolToSmiles(other), math.nan if isinstance(d, str) else d)
        if isinstance(d, str):
            s.note = f"the ion does not hold together: {d}"
        else:
            _line(s, kind)
        sites.append(s)
    r = Result(name or smiles, Chem.MolToSmiles(mol), sites, eng)
    r.order = list(mol.GetPropsAsDict(True, True)["_smilesAtomOutputOrder"])
    if changed:
        r.notes.append("computed from the neutral molecule")
    if relatives:
        _from_relatives(r, relatives, eng, threads, seed, step, should_stop)
    r.sites.sort(key=lambda s: (not s.acid, (-99.0 if s.strong else 99.0) if s.best is None else s.best if s.acid else -s.best))
    if len(r.acids) > 1 or len(r.bases) > 1:
        r.notes.append("each value is for its own site with the rest of the molecule neutral; after the first proton the next one is harder to move")
    return r


def _from_relatives(r: Result, relatives, eng, threads, seed, step, should_stop) -> None:
    by_kind: dict[str, list[tuple[float, float]]] = {}
    for smi, value in relatives:
        rel, _changed = molecule(smi)
        found = [f for f in find_sites(rel) if f[1].fitted]
        if not {f[1].key for f in found} & {s.kind for s in r.sites}:
            raise PkaError(f"{smi}: has none of the groups of {r.name} ({', '.join(sorted({s.label for s in r.sites}))})")
        got = losses(rel, found, smi, engine_=eng, threads=threads, seed=seed, should_stop=should_stop, step=step)
        ds = [(f[1], d) for f, d in zip(found, got, strict=True) if not isinstance(d, str)]
        if not ds:
            raise PkaError(f"{smi}: {got[0]}")
        kind, d = min(ds, key=lambda x: abs(x[0].slope * x[1] + x[0].intercept - value))        # the group that the measured value is for
        if kind.key not in {s.kind for s in r.sites}:
            raise PkaError(f"{smi}: {value:g} is the pKa of its {kind.label}, which {r.name} does not have")
        by_kind.setdefault(kind.key, []).append((d, value))
        r.relatives.append({"smiles": smi, "kind": kind.key, "measured": value, "dE_kcal": d})
    for s in r.sites:
        kind = BY_KEY[s.kind]
        if s.kind in by_kind and math.isfinite(s.dE_kcal):
            got = [v + kind.slope * (s.dE_kcal - d) for d, v in by_kind[s.kind]]
            s.relative = float(np.mean(got))
            s.relative_error = max(0.5 * (max(got) - min(got)), kind.near, 0.2)


# ------------------------------------------------------------------------------------------------ measured values
def measured(smiles: str, acid: bool = True):
    """The molecule's measured pKa (its strongest acid group's, or with ``acid=False`` that of its strongest base's cation) as a
    ``thermoml.Estimate``: IUPAC's tables, then for an acid PubChem's records; None when neither has it. Raises ``PkaError`` when IUPAC's table
    cannot be had and PubChem does not know."""
    from . import iupac_pka as I
    from . import pubchem_measured as D

    why = ""
    try:
        if (e := I.look_up(smiles, "pka" if acid else "pkah")) is not None:
            return e
    except I.IupacError as exc:
        why = str(exc)
    if acid:
        try:
            if (got := D.look_up(smiles, "pka")) is not None:
                return got[1]
        except D.PubChemError as exc:
            why = why or str(exc)
    if why:
        raise PkaError(why)
    return None


def strongest(sites: Sequence[Site]) -> Site | None:
    """Of a molecule's acids, or of its bases, the one that a measured pKa belongs to. None when that cannot be told: a group whose kind has no
    line stands beside another."""
    if not sites:
        return None
    if strong := next((s for s in sites if s.strong), None):
        return strong
    if len(sites) > 1 and any(not BY_KEY[s.kind].fitted for s in sites):
        return None
    return sites[0]


def compare(r: Result) -> list[str]:
    """Fill ``Site.measured`` of the strongest acid and the strongest base; what could not be looked up."""
    said = []
    for sites in (r.acids, r.bases):
        s = strongest(sites)
        if s is None:
            continue
        try:
            s.measured = measured(r.smiles, s.acid)
        except PkaError as exc:
            said.append(str(exc))
    return list(dict.fromkeys(said))


def measured_text(s: Site) -> str:
    """"4.76 (4 values)"."""
    e = s.measured
    return "" if e is None else f"{e.value:.2f}" + (f" ({len(e.sources)} values)" if len(e.sources) > 1 else "")


# ------------------------------------------------------------------------------------------------ at a pH
def charged(pka: float, ph: float, acid: bool) -> float:
    """The share (0 to 1) of an acid that has lost its proton, or of a base that carries one."""
    x = (ph - pka) if acid else (pka - ph)
    return 1.0 / (1.0 + 10.0 ** -max(-300.0, min(300.0, x)))


def share_text(share: float) -> str:
    """"98.5 %", "under 0.01 %"."""
    return "under 0.01 %" if share < 1e-4 else f"{100 * share:.3g} %"


# ------------------------------------------------------------------------------------------------ output
def shown(s: Site) -> str:
    """"3.4 ± 0.5", or why there is no number."""
    if s.best is None:
        return s.note
    return f"{s.best:.1f}" + (f" ± {s.best_error:.1f}" if s.best_error else "")


def rows(r: Result, ph: float = 7.4) -> list[dict]:
    return [{"name": r.name, "smiles": r.smiles, "atom": f"{s.element}{s.atom + 1}", "group": s.label, "type": "acid" if s.acid else "base",
             "pka": "" if s.best is None else round(s.best, 2), "error": "" if s.best_error is None else round(s.best_error, 2),
             "from": "" if s.best is None else "relative" if s.relative is not None else "line", "outside_range": "yes" if s.outside else "",
             f"charged_at_pH_{ph:g}": "" if (share := s.share(ph)) is None else round(share, 4),
             "measured": "" if s.measured is None else round(s.measured.value, 3), "dE_kcal": round(s.dE_kcal, 2) if math.isfinite(s.dE_kcal) else "",
             "form": s.partner, "note": s.note} for s in r.sites]


def write_csv(path: str | Path, results: Iterable[Result], ph: float = 7.4) -> Path:
    path = Path(path).expanduser()
    data = [x for r in results for x in rows(r, ph)]
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=list(data[0]) if data else ["name"])
        w.writeheader()
        w.writerows(data)
    return path


def report(r: Result, ph: float = 7.4) -> list[str]:
    out = [f"{r.name}  {r.smiles}  ({LEVEL}, 25 °C)"]
    for s in r.sites:
        where = f"{s.element}{s.atom + 1}"
        head = f"  {where:4s} {s.label:32s}"
        if s.best is None:
            out.append(f"{head} {s.note}")
        else:
            out.append(f"{head} pKa{' of its cation' if not s.acid else ''} {shown(s)}   {share_text(s.share(ph))} {'an anion' if s.acid else 'a cation'} "
                       f"at pH {ph:g}" + ("  (outside the range the line was fitted on)" if s.outside and s.relative is None else ""))
        if s.relative is not None and s.pka is not None:
            out.append(f"       from the line alone {s.pka:.1f} ± {s.error:.1f}")
        if s.measured is not None:
            out.append(f"       measured {measured_text(s)}: " + "; ".join(x.source for x in s.measured.sources[:6]))
    out += [f"  relative: {x['smiles']}, measured {x['measured']:.2f}" for x in r.relatives]
    return out + [f"  note: {n}" for n in r.notes]


def picture(r: Result, dark: bool = False) -> str:
    """The structure as SVG with each group's pKa at its atom: "pKa" for an acid, "pKaH" for a base (the pKa of its cation)."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from rdkit.Chem.Draw import rdMolDraw2D

    mol = Chem.MolFromSmiles(r.smiles)
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    order = [int(x) for x in r.order] if r.order else list(range(mol.GetNumAtoms()))
    AllChem.Compute2DCoords(mol)
    red, blue = ((0.75, 0.35, 0.35), (0.35, 0.50, 0.85)) if dark else ((1.0, 0.75, 0.72), (0.70, 0.82, 1.0))
    marked = {}
    for s in r.sites:
        if s.best is None:
            continue
        here = order.index(s.atom)
        for a in mol.GetAtoms():
            if ranks[a.GetIdx()] == ranks[here]:
                a.SetProp("atomNote", f"{'pKa' if s.acid else 'pKaH'} {s.best:.1f}")
                marked[a.GetIdx()] = red if s.acid else blue
    d = rdMolDraw2D.MolDraw2DSVG(640, 320)
    o = d.drawOptions()
    if dark:
        rdMolDraw2D.SetDarkMode(o)
    o.clearBackground = False
    o.annotationFontScale = 0.75
    o.setAtomNoteColour((0.86, 0.86, 0.86) if dark else (0.10, 0.10, 0.10))
    o.highlightRadius = 0.38
    rdMolDraw2D.PrepareAndDrawMolecule(d, mol, highlightAtoms=list(marked), highlightAtomColors=marked, highlightBonds=[])
    d.FinishDrawing()
    return d.GetDrawingText()


def to_json(results: Sequence[Result]) -> str:
    return json.dumps([r.to_dict() for r in results], indent=1, ensure_ascii=False)
