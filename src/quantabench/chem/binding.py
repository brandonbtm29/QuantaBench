"""How strongly two molecules hold each other (BIND-1): a PFAS and a group of a sorbent, in a solvent or in the gas phase.

    host + guest  ->  complex          ΔG(bind) = ΔE + ΔG(thermal) + ΔΔG(solvation), 298.15 K, 1 mol/L

    b = compute("quaternary ammonium", "[O-]C(=O)C(F)(F)...")            # Binding: ΔG and its parts, the best pose, the others
    for b in screen(hosts, guests): ...                                  # every pair; each molecule alone is computed once

The method:

1. Each molecule alone: RDKit's lowest conformers, relaxed with GFN2-xTB in the solvent (ALPB).
2. The complex: the guest is slid against the host from ``poses`` directions with random orientations; a host with a hollow, such as a
   cyclodextrin, has the guest threaded through it, either way round, in half of the starts. Every start is relaxed with the GFN-FF force
   field, the lowest distinct ones with GFN2-xTB, all in the solvent. A pose in which a proton moved or a bond broke is another chemical
   species and is left out (and said).
3. For the lowest ``refine`` poses and for each molecule alone, at those geometries: the electronic energy at ``level`` in the gas phase
   (g-xTB, a density functional through Psi4, or GFN2-xTB itself), the thermal free energy from GFN2-xTB frequencies (quasi-harmonic),
   and the free energy of solvation from CPCM-X, or from ALPB where xtb has no CPCM-X.
4. ΔG for 1 mol/L of each; the poses are weighed by their free energies.

**What the number is good for.** A first guess at differences between groups for one PFAS, or between PFAS for one group. The absolute
value of a pair of opposite ions in water is a small difference between two numbers of a hundred kcal/mol and more, and a continuum has no
room for a bridging water; expect errors of several kcal/mol. docs/BINDING.md has the tests: with GFN2-xTB and CPCM-X sulfonates against
carboxylates on one site come out right, the length of a perfluoroalkyl chain for the most part, the chains on a quaternary nitrogen and
the acids in β-cyclodextrin do not.

**A molecule alone must be in its lowest shape.** Each pose records what its shape in the pair costs each molecule (``Pose.strain_kcal``).
Below zero the search for the molecule alone missed a better shape, and that much is wrongly counted as binding: the result then carries a
note (``lower_alone``). β-cyclodextrin does this by up to 15 kcal/mol (BIND-1f).
"""

from __future__ import annotations

import csv
import json
import math
from collections.abc import Callable, Iterable, Iterator, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from functools import lru_cache
from importlib import resources
from pathlib import Path

import numpy as np

from . import bond_strength as B

T_K = B.T_K
KCAL_PER_EV = B.KCAL_PER_EV
RT_KCAL = 1.987204259e-3 * T_K
STANDARD_STATE_KCAL = -RT_KCAL * math.log(24.4654)              # 1 atm -> 1 mol/L for A + B -> AB
GFN2 = "gfn2"
POSES, KEEP, REFINE = 60, 8, 3
SAME_KCAL, SAME_A = 0.05, 0.15                                  # two poses this alike are one
WINDOW_KCAL = 6.0                                               # poses higher than this are not refined


@dataclass(frozen=True)
class Group:
    """A sorbent's functional group as a small molecule, its bond to the polymer capped with a methyl."""

    key: str
    label: str
    smiles: str


GROUPS: dict[str, Group] = {g.key: g for g in (
    Group("quaternary-ammonium", "quaternary ammonium", "C[N+](C)(C)C"),
    Group("primary-ammonium", "primary ammonium (protonated amine)", "C[NH3+]"),
    Group("tertiary-ammonium", "tertiary ammonium (protonated amine)", "C[NH+](C)C"),
    Group("guanidinium", "guanidinium", "CNC(N)=[NH2+]"),
    Group("imidazolium", "imidazolium", "Cn1cc[n+](C)c1"),
    Group("primary-amine", "primary amine", "CN"),
    Group("tertiary-amine", "tertiary amine", "CN(C)C"),
    Group("amide", "amide", "CC(=O)NC"),
    Group("urethane", "urethane", "COC(=O)NC"),
    Group("urea", "urea", "CNC(=O)NC"),
    Group("hydroxyl", "hydroxyl", "CO"),
    Group("ether", "ether (one PEG unit, capped)", "COCCOC"),
    Group("carboxylic-acid", "carboxylic acid", "CC(=O)O"),
    Group("carboxylate", "carboxylate", "CC(=O)[O-]"),
    Group("phenyl", "phenyl", "Cc1ccccc1"),
    Group("alkyl", "alkyl chain", "CCCC"),
    Group("fluoroalkyl", "fluoroalkyl chain", "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)F"),
)}


#: hosts with a hollow, whose open ring a conformer search does not find: ``hosts.json`` has their relaxed structures (scripts/build_cyclodextrins.py)
HOSTS: dict[str, Group] = {g.key: g for g in (
    Group("alpha-cyclodextrin", "α-cyclodextrin", ""), Group("beta-cyclodextrin", "β-cyclodextrin", ""),
    Group("gamma-cyclodextrin", "γ-cyclodextrin", ""),
)}
STRAIN_NOTE_KCAL = 2.0                                          # a molecule this much lower in the pair's shape than alone gets a note
HOLLOW_A = 1.8                                                  # Å between the middle of a host and its nearest atom's surface that make a hollow


class BindingError(ValueError):
    """A pair or level the binding cannot be computed for."""


# ------------------------------------------------------------------------------------------------- the results
@dataclass
class Molecule:
    """One species with everything the free energy is made of (kcal/mol, but for the energy)."""

    name: str
    smiles: str
    numbers: list[int]
    positions: np.ndarray
    charge: int
    bonds: list[tuple[int, int]]
    energy_ev: float = 0.0                   # at the level, gas phase
    thermal_kcal: float = 0.0                # G(1 atm) above the electronic energy
    solvation_kcal: float = 0.0
    notes: list[str] = field(default_factory=list)

    @property
    def free_kcal(self) -> float:
        return self.energy_ev * KCAL_PER_EV + self.thermal_kcal + self.solvation_kcal


@dataclass
class Pose:
    energy_kcal: float                       # ΔE at the level, gas phase, at the solvent's geometries
    thermal_kcal: float                      # with the change to 1 mol/L
    solvation_kcal: float
    positions: np.ndarray
    contacts: list[str] = field(default_factory=list)
    pairs: list[tuple[int, int]] = field(default_factory=list)                  # the contacts' atoms
    counterpoise_kcal: float | None = None   # what the basis set superposition adds to ΔE (already in energy_kcal)
    strain_kcal: tuple[float, float] | None = None    # host, guest: its shape in the pair against the molecule alone (``_strain``)

    @property
    def free_kcal(self) -> float:
        return self.energy_kcal + self.thermal_kcal + self.solvation_kcal


@dataclass
class Binding:
    host: str
    guest: str
    host_smiles: str
    guest_smiles: str
    charges: tuple[int, int]
    level: str
    solvent: str                             # "" = the gas phase
    solvation_model: str
    numbers: list[int]
    poses: list[Pose]                        # lowest free energy first
    bonds: list[tuple[int, int]] = field(default_factory=list)
    n_host: int = 0                          # the host's atoms come first
    tried: int = 0
    notes: list[str] = field(default_factory=list)

    @property
    def best(self) -> Pose:
        return self.poses[0]

    @property
    def free_kcal(self) -> float:
        """ΔG(bind) at 1 mol/L, the refined poses weighed together."""
        g = [p.free_kcal for p in self.poses]
        low = min(g)
        return low - RT_KCAL * math.log(sum(math.exp(-(x - low) / RT_KCAL) for x in g))

    @property
    def log_k(self) -> float:
        """log10 of the association constant, L/mol."""
        return -self.free_kcal / (RT_KCAL * math.log(10))

    def xyz(self, pose: int = 0) -> str:
        from rdkit import Chem

        table = Chem.GetPeriodicTable()
        lines = [f"{table.GetElementSymbol(int(z))} {x:.6f} {y:.6f} {w:.6f}" for z, (x, y, w) in
                 zip(self.numbers, self.poses[pose].positions, strict=True)]
        return "\n".join([str(len(lines)), f"{self.host} + {self.guest}, dG(bind) {self.poses[pose].free_kcal:.2f} kcal/mol, charge "
                                           f"{sum(self.charges)}", *lines]) + "\n"

    def to_dict(self) -> dict:
        return {**row(self), "poses": [{"dG_kcal": p.free_kcal, "dE_kcal": p.energy_kcal, "thermal_kcal": p.thermal_kcal,
                                        "solvation_kcal": p.solvation_kcal, "counterpoise_kcal": p.counterpoise_kcal,
                                        "strain_kcal": list(p.strain_kcal) if p.strain_kcal else None,
                                        "contacts": p.contacts, "xyz": self.xyz(i)} for i, p in enumerate(self.poses)]}


# ------------------------------------------------------------------------------------------------- what can run here
def group(text: str) -> tuple[str, str]:
    """``(name, SMILES)`` of a group's or a host's key or label, "NAME=SMILES" or a SMILES."""
    key = text.strip().lower().replace(" ", "-").replace("_", "-").replace("α", "alpha").replace("β", "beta").replace("γ", "gamma")
    if key in HOSTS:
        return HOSTS[key].label, _hosts()[key]["smiles"]
    g = GROUPS.get(key) or next((g for g in GROUPS.values() if g.label.lower() == text.strip().lower()), None)
    if g:
        return g.label, g.smiles
    from ..cli_partition import split_name

    return split_name(text.strip())


@lru_cache(maxsize=1)
def _hosts() -> dict[str, dict]:
    return json.loads(resources.files(__package__).joinpath("hosts.json").read_text(encoding="utf-8"))


def stored_structure(mol) -> np.ndarray | None:
    """The positions of a built-in host's relaxed structure in the order of ``mol``'s atoms (hydrogens included); None for another molecule."""
    from rdkit import Chem

    smiles = Chem.MolToSmiles(Chem.RemoveHs(mol))
    for h in _hosts().values():
        if Chem.CanonSmiles(h["smiles"]) == smiles:
            ref = Chem.AddHs(Chem.MolFromSmiles(h["smiles"]))
            match = mol.GetSubstructMatch(ref, useChirality=True)
            if len(match) == mol.GetNumAtoms():
                out = np.zeros((len(match), 3))
                out[list(match)] = np.array(h["positions_A"], dtype=float).reshape(-1, 3)
                return out
    return None


def available(level: str = "") -> tuple[bool, str]:
    from . import eng_xtb

    ok, why = eng_xtb.available()
    if not ok:
        return False, why
    level = choose_level(level)
    return (True, "") if level == GFN2 else B._level_available(level)


def choose_level(level: str = "") -> str:
    """``GFN2``, ``bond_strength.GXTB`` or functional/basis; "" takes g-xTB where it is installed, else GFN2-xTB."""
    text = (level or "").strip().lower()
    if not text:
        return B.GXTB if B._level_available(B.GXTB)[0] else GFN2
    if text in (GFN2, "gfn2-xtb", "xtb-gfn2"):
        return GFN2
    try:
        return B.choose_level(text)
    except B.BondStrengthError as exc:
        raise BindingError(str(exc)) from exc


def level_text(level: str) -> str:
    return "GFN2-xTB" if level == GFN2 else "g-xTB" if level == B.GXTB else level


def solvent_names() -> list[str]:
    """The solvents both ALPB and CPCM-X know."""
    from . import partition, solvents

    out = []
    for key in partition.SOLVENTS:
        try:
            if solvents.for_engine(solvents.canonical(key), "alpb") is not None:
                out.append(key)
        except (ValueError, KeyError):
            continue
    return out


# ------------------------------------------------------------------------------------------------- the calculation
@dataclass
class Setup:
    """How ``compute`` and ``screen`` calculate."""

    level: str = ""
    solvent: str = "water"
    poses: int = POSES
    keep: int = KEEP
    refine: int = REFINE
    counterpoise: bool = False
    threads: int = 1
    seed: int = 42
    solvation_model: str = ""                # "cpcm-x" or "alpb"; "" = CPCM-X where xtb has it


def compute(host: str, guest: str, level: str = "", *, solvent: str = "water", progress: Callable[[int, int, str], None] | None = None,
            should_stop: Callable[[], bool] | None = None, **options) -> Binding:
    """The binding of one pair; ``host`` and ``guest`` as ``group`` reads them, ``options`` are ``Setup``'s."""
    return next(screen([host], [guest], Setup(level=level, solvent=solvent, **options), progress=progress, should_stop=should_stop))


def screen(hosts: Sequence[str], guests: Sequence[str], setup: Setup | None = None, *,
           progress: Callable[[int, int, str], None] | None = None, should_stop: Callable[[], bool] | None = None,
           on_error: Callable[[str, str, Exception], None] | None = None) -> Iterator[Binding]:
    """Every guest with every host. A pair that fails goes to ``on_error(host, guest, exception)`` if given, else raises."""
    s = _checked(setup or Setup())
    pairs = [(group(h), group(g)) for g in guests for h in hosts]
    names = list(dict.fromkeys(x for p in pairs for x in p))
    total, done = len(names) + 4 * len(pairs), 0
    alone: dict[tuple[str, str], Molecule | Exception] = {}

    def tell(text: str, n: int = 1) -> None:
        nonlocal done
        done += n
        if progress:
            progress(min(done, total), total, text)

    if progress:
        progress(0, total, "")
    for h, g in pairs:
        try:
            for x in (h, g):
                if x not in alone:
                    try:
                        alone[x] = _alone(x[0], x[1], s, should_stop)
                    except (ValueError, RuntimeError) as exc:
                        alone[x] = exc
                    tell(x[0] or x[1])
                if isinstance(alone[x], Exception):
                    raise alone[x]
            yield _bind(alone[h], alone[g], s, tell, should_stop)
        except (ValueError, RuntimeError) as exc:
            if on_error is None:
                raise
            on_error(h[0] or h[1], g[0] or g[1], exc)


def _checked(s: Setup) -> Setup:
    from dataclasses import replace

    from . import partition, solvents

    level = choose_level(s.level)
    ok, why = available(level)
    if not ok:
        raise BindingError(why)
    solvent = "" if s.solvent.strip().lower() in ("", "gas", "none", "vacuum") else partition.solvent_key(s.solvent)
    if solvent and solvents.for_engine(solvents.canonical(solvent), "alpb") is None:
        raise BindingError(f"no ALPB parameters for {solvent}: one of {', '.join(solvent_names())}, or gas")
    model = s.solvation_model if solvent else ""
    if solvent and not model:
        model = "cpcm-x" if partition.available()[0] else "alpb"
    return replace(s, level=level, solvent=solvent, solvation_model=model, poses=max(1, int(s.poses)), keep=max(1, int(s.keep)),
                   refine=max(1, int(s.refine)), threads=max(1, int(s.threads)))


def _structure(name: str, smiles: str):
    from rdkit import Chem, rdBase

    quiet = rdBase.BlockLogs()
    try:
        mol = Chem.MolFromSmiles(smiles)
    finally:
        del quiet
    if mol is None:
        raise BindingError(f"{name or smiles}: not a SMILES, nor one of {', '.join([*GROUPS, *HOSTS])}")
    if len(Chem.GetMolFrags(mol)) > 1:
        raise BindingError(f"{name or smiles}: one molecule at a time; leave the counter-ion out")
    if any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        raise BindingError(f"{name or smiles}: a radical")
    return Chem.AddHs(mol)


def _alone(name: str, smiles: str, s: Setup, should_stop) -> Molecule:
    """A molecule alone, in its lowest conformer in the solvent."""
    from rdkit import Chem

    from . import conformers as confs

    mol = _structure(name, smiles)
    charge = Chem.GetFormalCharge(mol)
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]
    numbers = [a.GetAtomicNum() for a in mol.GetAtoms()]
    if len(numbers) == 1:
        starts = [np.zeros((1, 3))]
    elif (stored := stored_structure(mol)) is not None:
        starts = [stored]
    else:
        cs = confs.generate(mol, max_conformers=30, seed=s.seed, threads=s.threads, timeout_s=0, window_kcal=10.0)
        starts = [cs.mol.GetConformer(int(i)).GetPositions() for i in cs.conf_ids[:s.keep]]
    relaxed = _relax_all(numbers, starts, charge, "xtb-gfn2", 0.03, s, should_stop)
    if not relaxed:
        raise BindingError(f"{name or smiles}: GFN2-xTB could not relax it")
    out = Molecule(name or smiles, smiles, numbers, relaxed[0][1], charge, bonds)
    out.positions, out.thermal_kcal, notes = _thermal(out, out.positions, s, should_stop)
    out.notes += notes
    out.energy_ev = _energy(out.numbers, out.positions, charge, s, should_stop)
    out.solvation_kcal = _solvation(out.numbers, out.positions, charge, s, should_stop)
    return out


def _bind(host: Molecule, guest: Molecule, s: Setup, tell, should_stop) -> Binding:
    n = len(host.numbers)
    numbers, charge = host.numbers + guest.numbers, host.charge + guest.charge
    bonds = host.bonds + [(i + n, j + n) for i, j in guest.bonds]
    title = f"{host.name} + {guest.name}"
    starts = place(host, guest, s.poses, s.seed)
    rough = _relax_all(numbers, starts, charge, "gfnff", 0.2, s, should_stop)
    tell(f"{title}: {len(rough)} poses with GFN-FF")
    notes = [*(f"{host.name}: {x}" for x in host.notes), *(f"{guest.name}: {x}" for x in guest.notes)]
    kept = distinct(rough, n)[:s.keep]
    if not kept:
        raise BindingError(f"{title}: no pose survived the force field")
    fine = distinct(_relax_all(numbers, [p for _e, p in kept], charge, "xtb-gfn2", 0.03, s, should_stop), n)
    whole = [(e, p) for e, p in fine if not changed(numbers, p, bonds)]
    if len(whole) < len(fine):
        what = changed(numbers, next(p for _e, p in fine if changed(numbers, p, bonds)), bonds)
        notes.append(f"{len(fine) - len(whole)} of {len(fine)} poses became another species ({what}) and were left out")
    if not whole:
        raise BindingError(f"{title}: every pose became another species ({what}); draw the product and compute that")
    tell(f"{title}: the lowest with GFN2-xTB")
    low = whole[0][0]
    whole = [(e, p) for e, p in whole if (e - low) * KCAL_PER_EV <= WINDOW_KCAL][:s.refine]
    poses = []
    parts = Molecule(title, "", numbers, np.zeros((0, 3)), charge, bonds)
    for _e, start in whole:
        pos, thermal, said = _thermal(parts, start, s, should_stop)
        if what := changed(numbers, pos, bonds):
            notes.append(f"a pose became another species in the frequency step ({what}) and was left out")
            continue
        notes += [x for x in said if x not in notes]
        de = (_energy(numbers, pos, charge, s, should_stop) - host.energy_ev - guest.energy_ev) * KCAL_PER_EV
        cp = None
        if s.counterpoise and "/" in s.level:
            cp = _counterpoise(host, guest, pos, s, should_stop)
            de += cp
        solv = _solvation(numbers, pos, charge, s, should_stop) - host.solvation_kcal - guest.solvation_kcal
        poses.append(Pose(de, thermal - host.thermal_kcal - guest.thermal_kcal + STANDARD_STATE_KCAL, solv, pos,
                          *contacts(numbers, pos, n), cp, _strain(host, guest, pos, s, should_stop)))
    if not poses:
        raise BindingError(f"{title}: no pose kept its bonds; a proton moves between these two")
    tell(f"{title}: frequencies, energies and solvation", 2)
    poses.sort(key=lambda p: p.free_kcal)
    notes += lower_alone((host.name, guest.name), poses[0].strain_kcal)
    return Binding(host.name, guest.name, host.smiles, guest.smiles, (host.charge, guest.charge), s.level, s.solvent, s.solvation_model,
                   numbers, poses, bonds, n, len(starts), notes)


# ------------------------------------------------------------------------------------------------- geometry
def _radii(numbers: Sequence[int], covalent: bool = False) -> np.ndarray:
    from rdkit import Chem

    t = Chem.GetPeriodicTable()
    return np.array([t.GetRcovalent(int(z)) if covalent else t.GetRvdw(int(z)) for z in numbers])


def hollow(m: Molecule) -> np.ndarray | None:
    """The direction of the axis through a ring-shaped molecule's hollow; None for a molecule that has none (``HOLLOW_A``)."""
    x = m.positions - m.positions.mean(0)
    if len(x) < 40 or (np.linalg.norm(x, axis=1) - _radii(m.numbers)).min() < HOLLOW_A:
        return None
    heavy = x[np.array(m.numbers) > 1]
    return np.linalg.svd(heavy - heavy.mean(0))[2][-1]


def thread(host: Molecule, guest: Molecule, axis: np.ndarray, n: int, seed: int = 42) -> list[np.ndarray]:
    """``n`` start geometries with the guest's long axis along the hollow's, every other one the other way round, turned about it and shifted along it.
    They may overlap a little with the rim, which the force field relaxes."""
    from scipy.spatial.transform import Rotation

    a, b = host.positions - host.positions.mean(0), guest.positions - guest.positions.mean(0)
    rng = np.random.default_rng(seed + 1)
    long = np.linalg.svd(b, full_matrices=False)[2][0] if len(b) > 1 else axis
    out = []
    for i in range(n):
        up = axis if i % 2 else -axis
        turn = Rotation.from_rotvec(up * rng.uniform(0.0, 2.0 * math.pi)) * Rotation.align_vectors([up], [long])[0]
        out.append(np.vstack([a, turn.apply(b) + axis * rng.uniform(-4.0, 4.0)]))
    return out


def place(host: Molecule, guest: Molecule, n: int, seed: int = 42) -> list[np.ndarray]:
    """``n`` start geometries: the guest, randomly turned, slid along a line towards an atom of the host until the van der Waals
    spheres touch. The lines' directions cover the sphere evenly and their targets go round the host's atoms. Half of them are ``thread``'s
    when the host has a hollow."""
    if (axis := hollow(host)) is not None:
        inside = (n + 1) // 2
        return thread(host, guest, axis, inside, seed) + (_around(host, guest, n - inside, seed) if n > inside else [])
    return _around(host, guest, n, seed)


def _around(host: Molecule, guest: Molecule, n: int, seed: int) -> list[np.ndarray]:
    from scipy.spatial.transform import Rotation

    a = host.positions - host.positions.mean(0)
    b = guest.positions - guest.positions.mean(0)
    reach = 0.95 * (_radii(host.numbers)[:, None] + _radii(guest.numbers)[None, :])
    turns = Rotation.random(n, random_state=seed).as_matrix()
    k = np.arange(n) + 0.5
    z, phi = 1.0 - 2.0 * k / n, math.pi * (1.0 + math.sqrt(5.0)) * k
    dirs = np.c_[np.sqrt(1 - z**2) * np.cos(phi), np.sqrt(1 - z**2) * np.sin(phi), z]
    order = np.random.default_rng(seed).permutation(len(a))
    out = []
    for i in range(n):
        g, u, target = b @ turns[i].T, dirs[i], a[order[i % len(a)]]
        w = a[:, None, :] - target - g[None, :, :]                            # host atom seen from the guest atom at t = 0
        along = w @ u
        inside = along**2 - (w**2).sum(-1) + reach**2
        t = float((along + np.sqrt(np.maximum(inside, 0.0)))[inside > 0].max(initial=0.0))
        out.append(np.vstack([a, g + target + t * u]))
    return out


def distinct(found: Iterable[tuple[float, np.ndarray]], n_host: int) -> list[tuple[float, np.ndarray]]:
    """Lowest first, without repeats: poses with the same energy and the same distances between the two molecules' atoms."""
    out: list[tuple[float, np.ndarray, np.ndarray]] = []
    for e, p in sorted(found, key=lambda x: x[0]):
        d = np.sort(np.linalg.norm(p[:n_host, None] - p[None, n_host:], axis=-1).ravel())
        if not any(abs(e - e2) * KCAL_PER_EV < SAME_KCAL and np.abs(d - d2).mean() < SAME_A for e2, _p, d2 in out):
            out.append((e, p, d))
    return [(e, p) for e, p, _d in out]


def changed(numbers: Sequence[int], positions: np.ndarray, bonds: Sequence[tuple[int, int]]) -> str:
    """What bond of the drawn structures broke or which proton moved ("" = none)."""
    from rdkit import Chem

    t = Chem.GetPeriodicTable()
    r = _radii(numbers, covalent=True)
    d = np.linalg.norm(positions[:, None] - positions[None, :], axis=-1)
    np.fill_diagonal(d, np.inf)
    names = [t.GetElementSymbol(int(z)) for z in numbers]
    for i, j in bonds:
        if numbers[i] == 1 or numbers[j] == 1:
            h, x = (i, j) if numbers[i] == 1 else (j, i)
            rel = d[h] / (r + r[h])
            near = int(np.argmin(np.where(np.array(numbers) == 1, np.inf, rel)))
            if numbers[x] != 1 and near != x:
                return f"a proton moved from {names[x]} to {names[near]}"
        if d[i, j] > 1.35 * (r[i] + r[j]):
            return f"a {names[i]}-{names[j]} bond broke"
    drawn = {tuple(sorted(b)) for b in bonds}
    close = np.argwhere(np.triu(d < 1.15 * (r[:, None] + r[None, :])))
    for i, j in close:
        if (int(i), int(j)) not in drawn and numbers[i] > 1 and numbers[j] > 1:
            return f"a {names[i]}-{names[j]} bond formed"
    return ""


def contacts(numbers: Sequence[int], positions: np.ndarray, n_host: int, most: int = 3) -> tuple[list[str], list[tuple[int, int]]]:
    """The closest contacts between the two, against the sum of the van der Waals radii: "H...O 1.72 Å", and their atoms."""
    from rdkit import Chem

    t = Chem.GetPeriodicTable()
    r = _radii(numbers)
    d = np.linalg.norm(positions[:n_host, None] - positions[None, n_host:], axis=-1)
    rel = d - r[:n_host, None] - r[None, n_host:]
    out, pairs, seen = [], [], set()
    for k in np.argsort(rel, axis=None):
        i, j = np.unravel_index(k, rel.shape)
        if rel[i, j] > 0 or len(out) >= most:
            break
        if (i in seen) or (n_host + j in seen):
            continue
        seen |= {i, n_host + j}
        out.append(f"{t.GetElementSymbol(int(numbers[i]))}...{t.GetElementSymbol(int(numbers[n_host + j]))} {d[i, j]:.2f} Å")
        pairs.append((int(i), int(n_host + j)))
    return out, pairs


# ------------------------------------------------------------------------------------------------- the engines
def _solvent(s: Setup) -> str:
    from . import solvents

    return solvents.canonical(s.solvent) if s.solvent else ""


def _relax_all(numbers, starts, charge: int, method: str, fmax: float, s: Setup, should_stop) -> list[tuple[float, np.ndarray]]:
    """(energy in eV, positions) of every start that relaxes, lowest first, ``threads`` at a time."""
    from ase import Atoms

    from . import eng_xtb, external

    def one(start):
        atoms = Atoms(numbers, start)
        try:
            opt = eng_xtb.native_optimize(atoms, fmax, 500, should_stop, method=method, charge=charge, solvent=_solvent(s), threads=1)
        except external.ExternalProgramError:
            return None                                                       # a start xtb cannot untangle
        return (opt.energy_ev, np.asarray(atoms.positions, float)) if math.isfinite(opt.energy_ev) else None

    if len(numbers) == 1:
        return [(0.0, np.asarray(starts[0], float))]
    with ThreadPoolExecutor(s.threads) as pool:
        return sorted((x for x in pool.map(one, starts) if x is not None), key=lambda x: x[0])


def _thermal(m: Molecule, positions: np.ndarray, s: Setup, should_stop) -> tuple[np.ndarray, float, list[str]]:
    """(geometry, G(1 atm) above the electronic energy in kcal/mol, notes) from GFN2-xTB frequencies in the solvent."""
    from ase import Atoms

    from . import engines, vibrations
    from .optimize import optimize

    engine = B.geometry_engine() or "xtb-gfn2"
    atoms = Atoms(m.numbers, positions)

    def calculator():
        return engines.make_calculator(engine, m.numbers, charge=m.charge, multiplicity=1, solvent=_solvent(s), threads=s.threads)

    notes = []
    if len(m.numbers) > 1:
        atoms.calc = calculator()
        if not optimize(atoms, fmax=0.01, steps=600, should_stop=should_stop).converged:
            notes.append("the geometry did not converge fully")
    v = vibrations.analyze(atoms, engine, charge=m.charge, multiplicity=1, temperature=T_K, ir=False, imag_retries=2, calc=calculator(),
                           should_stop=should_stop)
    if v.n_imaginary:
        notes.append(f"{v.n_imaginary} imaginary frequency left")
    pos = np.asarray(v.positions if getattr(v, "positions", None) is not None else atoms.positions, float)
    return pos, (v.thermo.gibbs_ev - v.thermo.potential_energy_ev) * KCAL_PER_EV, notes


def _energy(numbers, positions, charge: int, s: Setup, should_stop, ghosts: Sequence[int] = ()) -> float:
    """The gas-phase electronic energy at the level, eV."""
    from . import eng_xtb, external

    with external.work_dir("binding") as d:
        if s.level == GFN2:
            return eng_xtb.HARTREE_EV * eng_xtb.run_xtb(d, "xtb-gfn2", numbers, positions, charge=charge, threads=s.threads, grad=False,
                                                        should_stop=should_stop).energy_eh
        return B.level_energy(numbers, positions, s.level, d, charge=charge, threads=s.threads, ghosts=ghosts, should_stop=should_stop)


def _strain(host: Molecule, guest: Molecule, pos: np.ndarray, s: Setup, should_stop) -> tuple[float, float]:
    """What its shape in the pair costs each molecule (host, guest; kcal/mol): the energy at the level and the solvation of the molecule
    cut out of the pair, less those of the molecule alone. Above 0 when the molecule alone is in its lowest shape; below 0 the search
    for it alone missed a better one, and ΔG is too negative by as much (``lower_alone``)."""
    n = len(host.numbers)
    out = []
    for m, x in ((host, pos[:n]), (guest, pos[n:])):
        if len(m.numbers) == 1:
            out.append(0.0)
            continue
        out.append((_energy(m.numbers, x, m.charge, s, should_stop) - m.energy_ev) * KCAL_PER_EV
                   + _solvation(m.numbers, x, m.charge, s, should_stop) - m.solvation_kcal)
    return out[0], out[1]


def lower_alone(names: Sequence[str], strain: Sequence[float] | None) -> list[str]:
    """A note for each molecule that is more than ``STRAIN_NOTE_KCAL`` lower in the pair's shape than alone."""
    return [f"{name} alone is not in its lowest shape: cut out of the best pose it is {-x:.1f} kcal/mol lower by itself, so ΔG is too "
            "negative by about as much" for name, x in zip(names, strain or (), strict=False) if x < -STRAIN_NOTE_KCAL]


def _counterpoise(host: Molecule, guest: Molecule, pos: np.ndarray, s: Setup, should_stop) -> float:
    """Boys and Bernardi's correction (kcal/mol, above 0): what each molecule gains in the complex from the other's basis functions."""
    n = len(host.numbers)
    numbers, everything = host.numbers + guest.numbers, range(len(pos))
    out = 0.0
    for m, own in ((host, everything[:n]), (guest, everything[n:])):
        alone = _energy(m.numbers, pos[own[0]:own[-1] + 1], m.charge, s, should_stop)
        both = _energy(numbers, pos, m.charge, s, should_stop, ghosts=[i for i in everything if i not in own])
        out += (alone - both) * KCAL_PER_EV
    return out


def _solvation(numbers, positions, charge: int, s: Setup, should_stop) -> float:
    """The free energy of solvation at the geometry, kcal/mol. An xtb without CPCM-X changes ``s`` to ALPB for all that follows."""
    from . import eng_xtb, external, partition

    if not s.solvent:
        return 0.0
    if s.solvation_model == "cpcm-x":
        try:
            with external.work_dir("binding") as d:
                return partition.cpcmx(d, numbers, positions, s.solvent, threads=s.threads, charge=charge, should_stop=should_stop)
        except partition.NoCpcmx:
            s.solvation_model = "alpb"                                        # the first call tells: nothing was computed with CPCM-X yet
    got = eng_xtb.properties(numbers, positions, charge, method="xtb-gfn2", solvent=_solvent(s), threads=s.threads, should_stop=should_stop)
    return float(got["gfn2_gsolv_kcal"])


# ------------------------------------------------------------------------------------------------- output
COLUMNS = ("guest", "host", "dG_kcal", "log_K", "dE_kcal", "thermal_kcal", "solvation_kcal", "guest_charge", "host_charge", "contacts", "poses", "level", "solvent",
           "solvation", "guest_smiles", "host_smiles", "notes")


def row(b: Binding) -> dict:
    p = b.best
    return {"guest": b.guest, "host": b.host, "dG_kcal": round(b.free_kcal, 2), "log_K": round(b.log_k, 2), "dE_kcal": round(p.energy_kcal, 2),
            "thermal_kcal": round(p.thermal_kcal, 2), "solvation_kcal": round(p.solvation_kcal, 2),
            "guest_charge": b.charges[1], "host_charge": b.charges[0], "contacts": ", ".join(p.contacts), "poses": len(b.poses), "level": b.level,
            "solvent": b.solvent or "gas", "solvation": b.solvation_model, "guest_smiles": b.guest_smiles, "host_smiles": b.host_smiles,
            "notes": "; ".join(b.notes)}


def write_csv(path: str | Path, results: Sequence[Binding]) -> Path:
    path = Path(path).expanduser()
    with open(path, "w", encoding="utf-8-sig", newline="") as fh:              # so that Excel shows β-cyclodextrin
        w = csv.DictWriter(fh, COLUMNS)
        w.writeheader()
        w.writerows(row(b) for b in results)
    return path


def report(results: Sequence[Binding]) -> list[str]:
    """One table per guest, strongest first."""
    if not results:
        return []
    r = results[0]
    where = f"in {r.solvent}" if r.solvent else "in the gas phase"
    out = [f"Binding {where} at 298 K, kcal/mol for 1 mol/L: {level_text(r.level)} energies, GFN2-xTB geometries and frequencies"
           + (f", {r.solvation_model.upper()} solvation" if r.solvent else "")]
    for guest in dict.fromkeys(b.guest for b in results):
        mine = sorted((b for b in results if b.guest == guest), key=lambda b: b.free_kcal)
        w = max(4, *(len(b.host) for b in mine))
        out += ["", f"  {guest}", f"  {'with':<{w}}      ΔG   log K      ΔE  thermal  solvation  closest contacts"]
        for b in mine:
            p = b.best
            out.append(f"  {b.host:<{w}}  {b.free_kcal:6.1f}  {b.log_k:6.1f}  {p.energy_kcal:6.1f}  {p.thermal_kcal:7.1f}  {p.solvation_kcal:9.1f}  "
                       + ", ".join(p.contacts))
        out += [f"  note, {b.host}: {n}" for b in mine for n in b.notes]
    if len(results) > 1:
        out += ["", "  Compare the rows with each other; a difference below 2 kcal/mol is none, and the absolute numbers are several kcal/mol uncertain."]
    return out
