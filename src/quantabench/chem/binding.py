"""How strongly two molecules hold each other (BIND-1): a PFAS and a group of a sorbent, in a solvent or in the gas phase.

    host + guest  ->  complex          ΔG(bind) = ΔE + ΔG(thermal) + ΔΔG(solvation), 298.15 K, 1 mol/L

    b = compute("quaternary ammonium", "[O-]C(=O)C(F)(F)...")            # Binding: ΔG and its parts, the best pose, the others
    for b in screen(hosts, guests): ...                                  # every pair; each molecule alone is computed once

The method:

1. Each molecule alone: RDKit's lowest conformers, relaxed with GFN2-xTB in the solvent (ALPB). The lowest ``refine`` shapes get the full
   free energy and the lowest of them is the molecule alone. A built-in host starts from its stored structure, which is the lowest of a
   search of its own (scripts/build_cyclodextrins.py).
2. The complex: the guest is slid against the host from ``poses`` directions with random orientations; a host with a hollow, such as a
   cyclodextrin, has the guest threaded through it, either way round, in half of the starts. Every start is relaxed with the GFN-FF force
   field, the lowest distinct ones with GFN2-xTB, all in the solvent. A pose in which a proton moved or a bond broke is another chemical
   species and is left out (and said).
3. Each molecule is cut out of the kept poses and relaxed by itself. A shape that is lower than the molecule alone becomes the molecule
   alone, for this pair and for every other pair of the screen, and the poses of the pair are relaxed once more with that shape put in
   (``_improve``, BIND-1f). So a pair can never gain from a shape that the molecule alone was not allowed to take.
4. For the lowest ``refine`` poses and for each molecule alone, at those geometries: the electronic energy at ``level`` in the gas phase
   (g-xTB, a density functional through Psi4, or GFN2-xTB itself), the thermal free energy from GFN2-xTB frequencies (quasi-harmonic),
   and the free energy of solvation from CPCM-X, or from ALPB where xtb has no CPCM-X.
5. ΔG for 1 mol/L of each; the poses are weighed by their free energies.
6. When the run is done, each pair that has a related one in it is tried in the poses of its relative (``chem.pose_check``, BIND-1i). A pose that is
   better than the pair's own is a warning that its search failed (``Binding.warning``). It changes no number.

**What the number is good for.** A first guess at differences between groups for one PFAS, or between PFAS for one group. The absolute
value of a pair of opposite ions in water is a small difference between two numbers of a hundred kcal/mol and more, and a continuum has no
room for a bridging water; expect errors of several kcal/mol. docs/BINDING.md has the tests and a list of what is not balanced between the
pair and the two molecules alone.

**A molecule alone must be in its lowest shape.** Each pose records what its shape in the pair costs each molecule (``Pose.strain_kcal``).
It cannot be below zero when the molecule alone is in its lowest shape. Step 3 sees to that; where a pose still has a molecule more than
``STRAIN_NOTE_KCAL`` below its shape alone, the result carries a note (``lower_alone``).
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
RESEED_KCAL = 0.5                                               # a molecule alone that got this much lower has the pair's poses relaxed again with the new shape
ROUNDS = 2                                                      # how often a pair's poses are searched for lower shapes of its molecules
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
    search_ev: float = math.inf              # GFN2-xTB in the solvent at the relaxed geometry: what the search for shapes goes by
    found: str = ""                          # where the shape came from: "conformer search", "stored structure", "the pair with ..."
    shapes: int = 1                          # distinct relaxed shapes the lowest was chosen from
    version: int = 0                         # goes up whenever a lower shape replaces this one (``_adopt``)
    passed: list[float] = field(default_factory=list)     # search energies of shapes that were evaluated and were not lower

    @property
    def free_kcal(self) -> float:
        return self.energy_ev * KCAL_PER_EV + self.thermal_kcal + self.solvation_kcal

    def xyz(self) -> str:
        return _xyz(self.numbers, self.positions, f"{self.name} alone, charge {self.charge}, {self.found}")


def _xyz(numbers: Sequence[int], positions: np.ndarray, title: str) -> str:
    from rdkit import Chem

    table = Chem.GetPeriodicTable()
    lines = [f"{table.GetElementSymbol(int(z))} {x:.6f} {y:.6f} {w:.6f}" for z, (x, y, w) in zip(numbers, positions, strict=True)]
    return "\n".join([str(len(lines)), title, *lines]) + "\n"


def read_xyz(text: str) -> np.ndarray:
    """The positions of an XYZ text as ``Binding.xyz`` and ``Molecule.xyz`` write it."""
    lines = text.splitlines()
    return np.array([[float(v) for v in line.split()[1:4]] for line in lines[2:2 + int(lines[0])]])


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
    pair_kcal: tuple[float, float, float] | None = None      # the pair by itself: energy at the level, G(1 atm) above it, solvation
    cut_kcal: tuple[float, float] | None = None       # host, guest cut out of the pose: energy at the level plus solvation
    search_ev: float = math.inf              # GFN2-xTB in the solvent, as the search ranked the pose

    @property
    def free_kcal(self) -> float:
        return self.energy_kcal + self.thermal_kcal + self.solvation_kcal

    @property
    def total_kcal(self) -> float:
        """The free energy of the pair by itself: two poses of one pair compare by it, whatever the molecules alone are."""
        return sum(self.pair_kcal) + (self.counterpoise_kcal or 0.0)


@dataclass
class Missed:
    """A pose that the search of a pair did not find, though a related molecule sits in it (``chem.pose_check``)."""

    lender: str                              # the related molecule whose pose it was
    borrower: str                            # the molecule of this pair that was laid into it
    lower_kcal: float                        # how far it is below the best pose of the pair's own search, in free energy
    pose: Pose
    alone: list[tuple[str, float]] = field(default_factory=list)        # (molecule, by how many kcal/mol its shape there is better for it alone too)
    alone_kcal: float = 0.0                  # how much that takes off ΔG's gain, all together
    twice: bool = False                      # a molecule with itself: a better shape of it alone counts for both

    @property
    def change_kcal(self) -> float:
        """What this pose, and the better shapes of the molecules alone, would do to ΔG."""
        return self.alone_kcal - self.lower_kcal

    @property
    def free_kcal(self) -> float:
        """ΔG of the pose against the molecules alone in their better shapes (``pose.free_kcal`` is against the shapes that were found for them)."""
        return self.pose.free_kcal + self.alone_kcal

    @property
    def shapes(self) -> str:
        """What to say about the molecules alone, with a space in front ("" = nothing)."""
        return "".join(f" The shape of {name} there is also {x:.1f} kcal/mol better for the molecule alone{', which counts twice here' if self.twice else ''}"
                       + (", so its other pairs can be too strong by as much." if x > RESEED_KCAL else ".") for name, x in self.alone)

    @property
    def explained(self) -> str:
        """The note for a pose that is lower only because of such a shape."""
        return f"{self._lower}, but ΔG would hardly change.{self.shapes}".rstrip(".")

    @property
    def unclear(self) -> str:
        """The note for a pose that is lower while it is not known what the molecules alone would gain."""
        return f"{self._lower}, but it could not be computed what that does to ΔG"

    @property
    def _lower(self) -> str:
        return f"with {self.borrower} laid into the pose of {self.lender}, the pair is {self.lower_kcal:.1f} kcal/mol lower"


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
    alone: tuple[Molecule, Molecule] | None = None      # host, guest: shared by the pairs of a screen and updated when a lower shape turns up
    searched: tuple[float, float] = (0.0, 0.0)          # the free energies of the two alone that the poses were searched with
    revised: int = 0                                    # how often a lower shape of a molecule alone, found in another pair, changed the numbers
    tried_in: list[str] = field(default_factory=list)   # the related molecules in whose poses this pair was tried (``chem.pose_check``)
    missed: Missed | None = None                        # a better pose found there

    @property
    def warning(self) -> str:
        """What the person must know before reading ΔG ("" = nothing)."""
        if self.missed is None:
            return ""
        m = self.missed
        return (f"the pose search missed a better pose. With {m.borrower} laid into the pose of {m.lender}, the pair is {m.lower_kcal:.1f} kcal/mol lower in "
                f"free energy than in the best pose that its own search refined.{m.shapes} ΔG was not changed and is probably too "
                f"{'weak' if m.change_kcal < 0 else 'strong'}. Compute the pair again with more start poses and more of them refined")

    @property
    def search_kcal(self) -> float | None:
        """The lowest pose less the two alone at the level of the search (GFN2-xTB in the solvent, no thermal part): a cheap check of ΔG's order."""
        if self.alone is None or not all(math.isfinite(x) for x in (*(p.search_ev for p in self.poses), *(m.search_ev for m in self.alone))):
            return None
        return (min(p.search_ev for p in self.poses) - self.alone[0].search_ev - self.alone[1].search_ev) * KCAL_PER_EV

    def rebase(self) -> None:
        """The poses' numbers against the two molecules alone as they are now (a lower shape may have turned up since)."""
        if self.alone is None:
            return
        host, guest = self.alone
        for p in self.poses:
            self.set_against_alone(p)
        self.poses.sort(key=lambda p: p.free_kcal)
        self.notes = [x for x in self.notes if LOWER_ALONE not in x] + lower_alone((host.name, guest.name), self.poses[0].strain_kcal)

    def set_against_alone(self, p: Pose) -> None:
        """One pose's numbers against the two molecules alone."""
        if p.pair_kcal is None:
            return
        host, guest = self.alone
        e, th, solv = p.pair_kcal
        p.energy_kcal = e - (host.energy_ev + guest.energy_ev) * KCAL_PER_EV + (p.counterpoise_kcal or 0.0)
        p.thermal_kcal = th - host.thermal_kcal - guest.thermal_kcal + STANDARD_STATE_KCAL
        p.solvation_kcal = solv - host.solvation_kcal - guest.solvation_kcal
        if p.cut_kcal is not None:
            p.strain_kcal = tuple(0.0 if len(m.numbers) == 1 else c - m.energy_ev * KCAL_PER_EV - m.solvation_kcal
                                  for m, c in zip((host, guest), p.cut_kcal, strict=True))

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
        return _xyz(self.numbers, self.poses[pose].positions, f"{self.host} + {self.guest}, dG(bind) {self.poses[pose].free_kcal:.2f} kcal/mol, "
                                                               f"charge {sum(self.charges)}")

    def missed_xyz(self) -> str:
        """The better pose that the search missed, as an XYZ text."""
        m = self.missed
        return _xyz(self.numbers, m.pose.positions, f"{self.host} + {self.guest}, a pose that the search missed, dG(bind) {m.free_kcal:.2f} kcal/mol, "
                                                    f"charge {sum(self.charges)}")

    def to_dict(self) -> dict:
        out = {**row(self), "poses": [{"dG_kcal": p.free_kcal, "dE_kcal": p.energy_kcal, "thermal_kcal": p.thermal_kcal,
                                       "solvation_kcal": p.solvation_kcal, "counterpoise_kcal": p.counterpoise_kcal,
                                       "strain_kcal": list(p.strain_kcal) if p.strain_kcal else None,
                                       "contacts": p.contacts, "xyz": self.xyz(i)} for i, p in enumerate(self.poses)],
               "warning": self.warning, "tried_in_poses_of": list(self.tried_in), "missed_pose": None}
        if (m := self.missed) is not None:
            out["missed_pose"] = {"pose_of": m.lender, "molecule": m.borrower, "lower_kcal": m.lower_kcal, "dG_kcal": m.free_kcal,
                                  "alone_lower_kcal": [{"molecule": name, "kcal": x} for name, x in m.alone],
                                  "contacts": m.pose.contacts, "xyz": self.missed_xyz()}
        if self.alone is not None:
            out["search_dE_kcal"] = self.search_kcal
            out["alone"] = {k: {"name": m.name, "smiles": m.smiles, "found": m.found, "shapes": m.shapes, "free_kcal": m.free_kcal,
                                "search_ev": m.search_ev if math.isfinite(m.search_ev) else None, "xyz": m.xyz()}
                            for k, m in zip(("host", "guest"), self.alone, strict=True)}
        return out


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
    shapes: dict[str, list] = field(default_factory=dict)     # more start shapes of a molecule alone, by its SMILES (``Molecule.xyz`` of an earlier run)
    pose_check: bool = True                  # try each pair in the poses of related ones (``chem.pose_check``)
    known: Sequence[Binding] = ()            # pairs of earlier runs whose poses serve for that too


def compute(host: str, guest: str, level: str = "", *, solvent: str = "water", progress: Callable[[int, int, str], None] | None = None,
            should_stop: Callable[[], bool] | None = None, **options) -> Binding:
    """The binding of one pair; ``host`` and ``guest`` as ``group`` reads them, ``options`` are ``Setup``'s."""
    s = Setup(level=level, solvent=solvent, **options)
    b = next(screen([host], [guest], s, progress=progress, should_stop=should_stop))
    if s.pose_check and s.known:                                              # ``screen`` comes to that after its last pair
        _check_poses(b, s.known, _checked(s), should_stop)
    return b


def screen(hosts: Sequence[str], guests: Sequence[str], setup: Setup | None = None, *,
           progress: Callable[[int, int, str], None] | None = None, should_stop: Callable[[], bool] | None = None,
           on_error: Callable[[str, str, Exception], None] | None = None,
           on_revised: Callable[[Binding], None] | None = None) -> Iterator[Binding]:
    """Every guest with every host. A pair that fails goes to ``on_error(host, guest, exception)`` if given, else raises.

    The molecules alone are shared by the pairs. When a later pair finds a lower shape of one, the numbers of the earlier pairs with it are
    set against the new shape at once (the ``Binding`` objects that were handed out change), and when the last pair is done those pairs are
    searched once more from that shape. At the very end each pair is tried in the poses of related pairs (``Setup.pose_check``), which can add
    a warning to it. ``on_revised(binding)`` tells of every such change."""
    s = _checked(setup or Setup())
    pairs = [(group(h), group(g)) for g in guests for h in hosts]
    names = list(dict.fromkeys(x for p in pairs for x in p))
    checks = s.pose_check and (len(pairs) > 1 or bool(s.known))
    total, done = len(names) + (4 + checks) * len(pairs), 0
    alone: dict[tuple[str, str], Molecule | Exception] = {}
    made: list[Binding] = []

    def tell(text: str, n: int = 1) -> None:
        nonlocal done
        done += n
        if progress:
            progress(min(done, total), total, text)

    def rebased(but: Binding | None = None) -> None:
        for old in made:
            if old is not but and old.alone and tuple(m.free_kcal for m in old.alone) != getattr(old, "_based", None):
                _note_lower(old)
                old.rebase()
                old._based = tuple(m.free_kcal for m in old.alone)
                old.revised += 1
                if on_revised:
                    on_revised(old)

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
            b = _bind(alone[h], alone[g], s, tell, should_stop)
            b._based = tuple(m.free_kcal for m in b.alone)
            made.append(b)
            rebased(but=b)
            yield b
        except (ValueError, RuntimeError) as exc:
            if on_error is None:
                raise
            on_error(h[0] or h[1], g[0] or g[1], exc)
    for old in made:                                                          # pairs that were searched before a better shape was known
        if should_stop is not None and should_stop():
            break
        if max(was - m.free_kcal for was, m in zip(old.searched, old.alone, strict=True)) > RESEED_KCAL:
            try:
                _search_again(old, s, tell, should_stop)
            except (ValueError, RuntimeError) as exc:
                old.notes.append(f"the second search, from the lower shape, failed: {str(exc).splitlines()[0]}")
            rebased()
            old.revised += 1
            if on_revised:
                on_revised(old)
    for b in made if checks else ():
        if should_stop is not None and should_stop():
            break
        tell(f"{b.host} + {b.guest}: check with the poses of related molecules", 0)
        notes = len(b.notes)
        _check_poses(b, [*s.known, *made], s, should_stop)
        tell(f"{b.host} + {b.guest}: checked")
        if on_revised and (b.missed or len(b.notes) > notes):
            on_revised(b)


def _check_poses(b: Binding, others: Sequence[Binding], s: Setup, should_stop) -> None:
    """Try the pair in the poses of related ones. Its numbers are done, so whatever goes wrong here only leaves a note."""
    from . import optimize, pose_check

    try:
        if near := pose_check.neighbours(b, others):
            pose_check.check(b, near, s, should_stop)
    except optimize.Cancelled:
        raise
    except Exception as exc:
        why = (str(exc).splitlines() or [type(exc).__name__])[0]
        b.notes.append(f"the check with the poses of related molecules failed: {why}")


def _note_lower(b: Binding) -> None:
    host, guest = b.alone
    for m, was in zip((host, guest), b._based, strict=True):
        if was - m.free_kcal > 1e-6:
            b.notes = [x for x in b.notes if not x.startswith(f"{m.name} alone: a lower shape")]
            b.notes.append(f"{m.name} alone: a lower shape turned up in {m.found}; ΔG is set against it")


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
    """A molecule alone, in the lowest shape that the search finds in the solvent: as many starts relaxed with GFN2-xTB as a pair has
    (``keep``), and as many of the lowest given the full free energy (``refine``), of which the lowest counts. ``_improve`` adds the
    shapes that the molecule takes in the poses."""
    from rdkit import Chem

    from . import conformers as confs

    mol = _structure(name, smiles)
    charge = Chem.GetFormalCharge(mol)
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]
    numbers = [a.GetAtomicNum() for a in mol.GetAtoms()]
    out = Molecule(name or smiles, smiles, numbers, np.zeros((len(numbers), 3)), charge, bonds)
    given = [np.asarray(x, float) for x in s.shapes.get(smiles, ()) if np.shape(x) == (len(numbers), 3)]
    if len(numbers) == 1:
        starts, out.found = [np.zeros((1, 3))], "a single atom"
    elif (stored := stored_structure(mol)) is not None:
        starts, out.found = [stored], "its stored structure"
    else:
        cs = confs.generate(mol, max_conformers=30, seed=s.seed, threads=s.threads, timeout_s=0, window_kcal=10.0)
        starts = [cs.mol.GetConformer(int(i)).GetPositions() for i in cs.conf_ids[:s.keep]]
        out.found = "a conformer search"
    relaxed = [x for x in _relax_all(numbers, [*starts, *given], charge, "xtb-gfn2", 0.03, s, should_stop) if not changed(numbers, x[1], bonds)]
    relaxed = distinct_shapes(relaxed)
    if not relaxed:
        raise BindingError(f"{name or smiles}: GFN2-xTB could not relax it")
    out.shapes = len(relaxed)
    low = relaxed[0][0]
    for e, pos in [(e, p) for e, p in relaxed if (e - low) * KCAL_PER_EV <= WINDOW_KCAL][:s.refine]:
        m = _evaluated(out, pos, e, s, should_stop)
        if not math.isfinite(out.search_ev) or m.free_kcal < out.free_kcal:
            _take(out, m)
    return out


def _evaluated(like: Molecule, positions: np.ndarray, search_ev: float, s: Setup, should_stop) -> Molecule:
    """``like`` in another shape with everything its free energy is made of."""
    m = Molecule(like.name, like.smiles, like.numbers, positions, like.charge, like.bonds, search_ev=search_ev, found=like.found)
    m.positions, m.thermal_kcal, m.notes = _thermal(m, positions, s, should_stop)
    m.energy_ev = _energy(m.numbers, m.positions, m.charge, s, should_stop)
    m.solvation_kcal = _solvation(m.numbers, m.positions, m.charge, s, should_stop)
    return m


def _take(m: Molecule, new: Molecule) -> None:
    """``m`` takes the shape and the numbers of ``new``; every pair that holds ``m`` sees it."""
    m.positions, m.energy_ev, m.thermal_kcal, m.solvation_kcal = new.positions, new.energy_ev, new.thermal_kcal, new.solvation_kcal
    m.search_ev, m.notes, m.found = new.search_ev, list(new.notes), new.found


def _adopt(m: Molecule, relaxed: Sequence[tuple[float, np.ndarray]], found: str, s: Setup, should_stop) -> float:
    """Give the lowest of ``relaxed`` (GFN2-xTB energy in eV, positions) its full free energy if the search ranks it below ``m``, and
    let ``m`` take it if it is lower there too. Returns by how many kcal/mol the molecule alone came down."""
    below = [(e, p) for e, p in sorted(relaxed, key=lambda x: x[0]) if (m.search_ev - e) * KCAL_PER_EV > SAME_KCAL
             and not any(abs(e - x) * KCAL_PER_EV < SAME_KCAL for x in m.passed)]
    if not below:
        return 0.0
    e, pos = below[0]
    new = _evaluated(m, pos, e, s, should_stop)
    new.found = found
    gain = m.free_kcal - new.free_kcal
    if gain <= 0.0:
        m.passed.append(e)                                                    # lower for the search, not in free energy: not again
        return 0.0
    _take(m, new)
    m.version += 1
    m.shapes += 1
    return gain


def distinct_shapes(found: Iterable[tuple[float, np.ndarray]]) -> list[tuple[float, np.ndarray]]:
    """Lowest first, without repeats: shapes of one molecule with the same energy and the same distances between its atoms."""
    out: list[tuple[float, np.ndarray, np.ndarray]] = []
    for e, p in sorted(found, key=lambda x: x[0]):
        d = np.sort(np.linalg.norm(p[:, None] - p[None, :], axis=-1).ravel())
        if not any(abs(e - e2) * KCAL_PER_EV < SAME_KCAL and np.abs(d - d2).mean() < SAME_A for e2, _p, d2 in out):
            out.append((e, p, d))
    return [(e, p) for e, p, _d in out]


def _poses(numbers, starts, charge: int, bonds, n: int, s: Setup, should_stop) -> tuple[list[tuple[float, np.ndarray]], str, int]:
    """Relax ``starts`` with GFN2-xTB: (the distinct poses that kept their bonds, what became of one that did not, how many did not)."""
    fine = distinct(_relax_all(numbers, starts, charge, "xtb-gfn2", 0.03, s, should_stop), n)
    whole = [(e, p) for e, p in fine if not changed(numbers, p, bonds)]
    what = changed(numbers, next(p for _e, p in fine if changed(numbers, p, bonds)), bonds) if len(whole) < len(fine) else ""
    return whole, what, len(fine) - len(whole)


def fitted(shape: np.ndarray, onto: np.ndarray, numbers: Sequence[int]) -> np.ndarray:
    """``shape`` laid on ``onto`` (the same atoms in another shape) so that the heavy atoms agree as well as they can."""
    from scipy.spatial.transform import Rotation

    heavy = np.array(numbers) > 1 if sum(1 for z in numbers if z > 1) >= 3 else np.ones(len(numbers), bool)
    a, b = onto[heavy] - onto[heavy].mean(0), shape[heavy] - shape[heavy].mean(0)
    if len(a) < 2:
        return shape - shape[heavy].mean(0) + onto[heavy].mean(0)
    return Rotation.align_vectors(a, b)[0].apply(shape - shape[heavy].mean(0)) + onto[heavy].mean(0)


def _improve(host: Molecule, guest: Molecule, whole: list[tuple[float, np.ndarray]], s: Setup, should_stop,
             tell: Callable[[str], None] | None = None) -> tuple[list[tuple[float, np.ndarray]], tuple[float, float]]:
    """Look in the poses for lower shapes of the two molecules (BIND-1f). Each molecule is cut out of every pose and relaxed alone with
    GFN2-xTB in the solvent. One that the search ranks below the molecule alone gets its free energy, and replaces the molecule alone if
    it is lower. Then every pose is relaxed again with that shape laid in the molecule's place, so that the pair has it wherever it
    helps. Returns the poses, lowest first."""
    n = len(host.numbers)
    numbers, charge = host.numbers + guest.numbers, host.charge + guest.charge
    bonds = host.bonds + [(i + n, j + n) for i, j in guest.bonds]
    looked: set[int] = set()
    seeded = (host.free_kcal, guest.free_kcal)
    for _round in range(ROUNDS):
        new = [(e, p) for e, p in whole if id(p) not in looked]
        looked |= {id(p) for _e, p in new}
        better = []
        for m, other, part in ((host, guest, slice(0, n)), (guest, host, slice(n, None))):
            if len(m.numbers) < 3 or not new:
                continue
            cut = [x for x in _relax_all(m.numbers, [p[part] for _e, p in new], m.charge, "xtb-gfn2", 0.03, s, should_stop)
                   if not changed(m.numbers, x[1], m.bonds)]
            gain = _adopt(m, cut, f"the pair with {other.name}", s, should_stop)
            if tell and gain > 0.0:
                tell(f"{m.name} alone: a shape {gain:.1f} kcal/mol lower, out of the pair with {other.name}")
            if gain > RESEED_KCAL:
                better.append((m, part))
        if not better:
            break
        starts = []
        for _e, p in whole:
            q = p.copy()
            for m, part in better:
                q[part] = fitted(m.positions, p[part], m.numbers)
            starts.append(q)
        again, _what, _lost = _poses(numbers, starts, charge, bonds, n, s, should_stop)
        whole = distinct([*whole, *again], n)
        seeded = (host.free_kcal, guest.free_kcal)
    return whole, seeded


def _refined(host: Molecule, guest: Molecule, start: np.ndarray, search_ev: float, s: Setup, should_stop, notes: list[str]) -> Pose | None:
    """The pose with frequencies, the energy at the level and solvation; None if it became another species on the way."""
    n = len(host.numbers)
    numbers, charge = host.numbers + guest.numbers, host.charge + guest.charge
    bonds = host.bonds + [(i + n, j + n) for i, j in guest.bonds]
    parts = Molecule(f"{host.name} + {guest.name}", "", numbers, np.zeros((0, 3)), charge, bonds)
    pos, thermal, said = _thermal(parts, start, s, should_stop)
    if what := changed(numbers, pos, bonds):
        notes.append(f"a pose became another species in the frequency step ({what}) and was left out")
        return None
    notes += [x for x in said if x not in notes]
    e = _energy(numbers, pos, charge, s, should_stop) * KCAL_PER_EV
    cp = _counterpoise(host, guest, pos, s, should_stop) if s.counterpoise and "/" in s.level else None
    solv = _solvation(numbers, pos, charge, s, should_stop)
    cut = tuple(0.0 if len(m.numbers) == 1 else _energy(m.numbers, x, m.charge, s, should_stop) * KCAL_PER_EV
                + _solvation(m.numbers, x, m.charge, s, should_stop) for m, x in ((host, pos[:n]), (guest, pos[n:])))
    return Pose(0.0, 0.0, 0.0, pos, *contacts(numbers, pos, n), cp, None, (e, thermal, solv), cut, search_ev)


def _bind(host: Molecule, guest: Molecule, s: Setup, tell, should_stop) -> Binding:
    n = len(host.numbers)
    numbers, charge = host.numbers + guest.numbers, host.charge + guest.charge
    bonds = host.bonds + [(i + n, j + n) for i, j in guest.bonds]
    title = f"{host.name} + {guest.name}"
    starts = place(host, guest, s.poses, s.seed)
    rough = _relax_all(numbers, starts, charge, "gfnff", 0.2, s, should_stop)
    tell(f"{title}: {len(rough)} poses with GFN-FF")
    kept = distinct(rough, n)[:s.keep]
    if not kept:
        raise BindingError(f"{title}: no pose survived the force field")
    whole, what, lost = _poses(numbers, [p for _e, p in kept], charge, bonds, n, s, should_stop)
    notes = [f"{lost} of {lost + len(whole)} poses became another species ({what}) and were left out"] if lost else []
    if not whole:
        raise BindingError(f"{title}: every pose became another species ({what}); draw the product and compute that")
    whole, searched = _improve(host, guest, whole, s, should_stop, lambda text: tell(text, 0))
    tell(f"{title}: the lowest with GFN2-xTB")
    low = whole[0][0]
    whole = [(e, p) for e, p in whole if (e - low) * KCAL_PER_EV <= WINDOW_KCAL][:s.refine]
    poses = [p for e, start in whole if (p := _refined(host, guest, start, e, s, should_stop, notes)) is not None]
    if not poses:
        raise BindingError(f"{title}: no pose kept its bonds; a proton moves between these two")
    tell(f"{title}: frequencies, energies and solvation", 2)
    notes = [*(f"{host.name}: {x}" for x in host.notes), *(f"{guest.name}: {x}" for x in guest.notes), *notes]
    out = Binding(host.name, guest.name, host.smiles, guest.smiles, (host.charge, guest.charge), s.level, s.solvent, s.solvation_model,
                  numbers, poses, bonds, n, len(starts), notes, (host, guest), searched)
    out.rebase()
    return out


def _search_again(b: Binding, s: Setup, tell, should_stop) -> None:
    """A pair that was searched before a lower shape of one of its molecules was known: relax its poses with that shape laid in, and
    refine those that the search ranks below the lowest pose so far."""
    host, guest = b.alone
    n = b.n_host
    charge = sum(b.charges)
    starts = []
    for p in b.poses:
        q = p.positions.copy()
        for m, part, was in ((host, slice(0, n), b.searched[0]), (guest, slice(n, None), b.searched[1])):
            if was - m.free_kcal > RESEED_KCAL:
                q[part] = fitted(m.positions, q[part], m.numbers)
        starts.append(q)
    tell(f"{b.host} + {b.guest}: once more, from the lower shape", 0)
    again, _what, _lost = _poses(b.numbers, starts, charge, b.bonds, n, s, should_stop)
    again, b.searched = _improve(host, guest, again, s, should_stop)
    low = min(p.search_ev for p in b.poses)
    for e, start in again[:s.refine]:
        if e < low and (p := _refined(host, guest, start, e, s, should_stop, b.notes)) is not None:
            b.poses.append(p)
    b.rebase()
    b.poses[:] = b.poses[:max(s.refine, 1)]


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


LOWER_ALONE = "alone is not in its lowest shape"


def lower_alone(names: Sequence[str], strain: Sequence[float] | None) -> list[str]:
    """A note for each molecule that is more than ``STRAIN_NOTE_KCAL`` lower in the pair's shape than alone."""
    return [f"{name} {LOWER_ALONE}: cut out of the best pose it is {-x:.1f} kcal/mol lower by itself, so ΔG is too "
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
            "notes": "; ".join([*([f"WARNING: {b.warning}"] if b.warning else []), *b.notes])}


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
        out += [f"  WARNING, {b.host}: {b.warning}" for b in mine if b.warning]
        out += [f"  note, {b.host}: {n}" for b in mine for n in b.notes]
    if len(results) > 1:
        out += ["", "  Compare the rows with each other; a difference below 2 kcal/mol is none, and the absolute numbers are several kcal/mol uncertain."]
    if tried := sum(1 for b in results if b.tried_in or b.missed):
        failed = sum(1 for b in results if b.missed)
        out += [*([] if len(results) > 1 else [""]), f"  Pose check: {tried} of {len(results)} pairs were tried in the poses of related molecules. "
                + (f"The search of {failed} missed a better pose (WARNING above)." if failed else
                   "No pose there would change ΔG by more than 0.5 kcal/mol, which is no proof that none does.")]
    return out
