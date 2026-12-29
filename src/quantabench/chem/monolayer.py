"""Monolayer calculator: how much of a molecule fits on a surface as one close-packed layer.

From a projected area A_p (Å², the ``proj_area_*_A2`` descriptors of ``chem.projected_area`` or a typed value) and
the packing fraction φ of the layer (the share of the surface the molecules' shadows cover):

    area per molecule        a = A_p / φ                  Å² (nm² = Å² / 100)
    molecules per nm²        100 / a
    maximum surface excess   Γmax = 1 / (N_A a)           mol/m², with a in m² (µmol/m² = 10⁶ mol/m²)
    area an amount covers    S = n N_A a                  m², n in mol (from a mass m: n = m / M)
    amount on an area        n = S Γmax, mass = n M       a BET area in m²/g gives the capacity per gram of sorbent

Orientation chooses the projected area:

- ``upright`` (the default): the molecule stands on its end, the minimum projected area. Perfluoroalkyl acids and
  sulfonates stand this way at an air-water interface and on hydrophobic surfaces at full coverage.
- ``flat``: lying down, the maximum projected area.
- ``random``: the mean over orientations.

Packing fraction. The default, π / (2√3) = 0.9069, is the densest packing of equal discs (hexagonal), the limit for
upright chains whose cross-sections are close to circles. ``rsa`` = 0.547 is the jamming limit of random sequential
adsorption of discs (Feder, *J. Theor. Biol.* 1980, 87, 237): molecules that stick where they land and never move
cover no more than that. Any value in (0, 1] can be given.

Γmax from these areas is an upper bound: charged head groups, counter-ions and water keep real monolayers looser.
"""

from __future__ import annotations

import math
import re
from dataclasses import asdict, dataclass

#: Avogadro constant (1/mol), exact in the 2019 SI.
AVOGADRO = 6.02214076e23
#: Hexagonal packing of equal discs, π / (2√3).
HEXAGONAL = math.pi / (2.0 * math.sqrt(3.0))
#: Jamming limit of random sequential adsorption of equal discs (Feder 1980).
RSA_JAMMING = 0.547
PACKINGS = {"hexagonal": HEXAGONAL, "hex": HEXAGONAL, "rsa": RSA_JAMMING}

#: Orientation -> the projected-area descriptor it uses.
ORIENTATIONS = {"upright": "proj_area_min_A2", "flat": "proj_area_max_A2", "random": "proj_area_mean_A2"}
DEFAULT_ORIENTATION = "upright"
DEFAULT_PACKING = HEXAGONAL

_AMOUNT_UNITS = {"mol": 1.0, "mmol": 1e-3, "umol": 1e-6, "µmol": 1e-6, "μmol": 1e-6, "nmol": 1e-9,
                 "g": 1.0, "mg": 1e-3, "ug": 1e-6, "µg": 1e-6, "μg": 1e-6, "ng": 1e-9, "kg": 1e3}
_MASS_UNITS = {"g", "mg", "ug", "µg", "μg", "ng", "kg"}


def packing_fraction(value) -> float:
    """A packing fraction from a number in (0, 1] or a name (``hexagonal``/``hex``, ``rsa``)."""
    if isinstance(value, str):
        key = value.strip().lower()
        if key in PACKINGS:
            return PACKINGS[key]
        try:
            value = float(key)
        except ValueError:
            raise ValueError(f"packing fraction {value!r}: a number in (0, 1] or one of "
                             f"{', '.join(sorted(PACKINGS))}") from None
    phi = float(value)
    if not 0.0 < phi <= 1.0:
        raise ValueError(f"packing fraction {phi:g} is not in (0, 1]")
    return phi


def parse_amount(text: str, molar_mass: float | None = None) -> float:
    """Moles from "5 mg", "2.5 umol", "1e-3 mol", "10 µg" (a mass needs ``molar_mass``, g/mol)."""
    m = re.fullmatch(r"\s*([-+0-9.eE]+)\s*([A-Za-zµμ]+)\s*", str(text))
    if not m or m.group(2).lower().replace("μ", "µ") not in {u.lower() for u in _AMOUNT_UNITS}:
        raise ValueError(f"amount {text!r}: a number and a unit ({', '.join(sorted(set(_AMOUNT_UNITS)))})")
    unit = m.group(2).lower().replace("μ", "µ")
    value = float(m.group(1)) * _AMOUNT_UNITS[unit]
    if unit in _MASS_UNITS:
        if not molar_mass:
            raise ValueError(f"amount {text!r} is a mass: the molar mass is needed")
        return value / float(molar_mass)
    return value


@dataclass(frozen=True)
class Monolayer:
    """One close-packed monolayer of a molecule (module docstring). Areas in Å² unless named otherwise."""
    projected_area_A2: float
    packing: float = DEFAULT_PACKING
    molar_mass: float | None = None       # g/mol, for masses
    orientation: str = "typed"            # upright | flat | random | typed

    def __post_init__(self):
        if not self.projected_area_A2 > 0:
            raise ValueError(f"projected area {self.projected_area_A2!r} must be positive")
        packing_fraction(self.packing)

    @property
    def area_per_molecule_A2(self) -> float:
        return self.projected_area_A2 / self.packing

    @property
    def area_per_molecule_nm2(self) -> float:
        return self.area_per_molecule_A2 / 100.0

    @property
    def molecules_per_nm2(self) -> float:
        return 100.0 / self.area_per_molecule_A2

    @property
    def gamma_max_mol_m2(self) -> float:
        return 1.0 / (AVOGADRO * self.area_per_molecule_A2 * 1e-20)

    @property
    def gamma_max_umol_m2(self) -> float:
        return self.gamma_max_mol_m2 * 1e6

    @property
    def gamma_max_mg_m2(self) -> float | None:
        return self.gamma_max_mol_m2 * self.molar_mass * 1e3 if self.molar_mass else None

    def area_covered_m2(self, moles: float) -> float:
        """Surface (m²) ``moles`` of the molecule cover as this monolayer."""
        return float(moles) * AVOGADRO * self.area_per_molecule_A2 * 1e-20

    def moles_on(self, area_m2: float) -> float:
        """Moles that fit on ``area_m2`` as this monolayer."""
        return float(area_m2) * self.gamma_max_mol_m2

    def mass_on_g(self, area_m2: float) -> float | None:
        """Grams that fit on ``area_m2`` (None without a molar mass)."""
        return self.moles_on(area_m2) * self.molar_mass if self.molar_mass else None

    def summary(self, amount_mol: float | None = None, surface_m2: float | None = None) -> dict:
        """The numbers as a flat dict (the CLI's JSON and table)."""
        out = {**asdict(self), "area_per_molecule_A2": self.area_per_molecule_A2,
               "area_per_molecule_nm2": self.area_per_molecule_nm2, "molecules_per_nm2": self.molecules_per_nm2,
               "gamma_max_mol_m2": self.gamma_max_mol_m2, "gamma_max_umol_m2": self.gamma_max_umol_m2,
               "gamma_max_mg_m2": self.gamma_max_mg_m2}
        if amount_mol is not None:
            out["amount_mol"] = float(amount_mol)
            out["area_covered_m2"] = self.area_covered_m2(amount_mol)
        if surface_m2 is not None:
            out["surface_m2"] = float(surface_m2)
            out["fits_umol"] = self.moles_on(surface_m2) * 1e6
            g = self.mass_on_g(surface_m2)
            out["fits_mg"] = g * 1e3 if g is not None else None
        return out


def from_descriptors(descriptors: dict, orientation: str = DEFAULT_ORIENTATION, packing=DEFAULT_PACKING,
                     suffix: str = "_boltz") -> Monolayer:
    """The monolayer of a molecule from its descriptors: the orientation's projected area (``suffix`` "_boltz",
    the Boltzmann average, or "_best") and ``mol_weight``."""
    if orientation not in ORIENTATIONS:
        raise ValueError(f"orientation {orientation!r}: one of {', '.join(ORIENTATIONS)}")
    key = ORIENTATIONS[orientation] + suffix
    try:
        area = float(descriptors[key])
    except (KeyError, TypeError, ValueError):
        raise ValueError(f"no {key} in the descriptors") from None
    if not math.isfinite(area):
        raise ValueError(f"no {key} in the descriptors")
    mw = descriptors.get("mol_weight")
    try:
        mw = float(mw) if mw not in (None, "") else None
    except (TypeError, ValueError):
        mw = None
    return Monolayer(area, packing_fraction(packing), mw, orientation)


def settings_radii(radii_set: str | None = None) -> tuple[str, dict]:
    """The radii set and per-element overrides of Settings > Surfaces & radii (``radii_set`` replaces the set, and
    then the overrides only apply when it is the settings' own set); Bondi when the settings cannot be read."""
    try:
        from ..settings import load

        s = load().surfaces
    except Exception:              # unreadable settings: Bondi
        return radii_set or "bondi", {}
    if radii_set and radii_set != s.radii_set:
        return radii_set, {}
    return s.radii_set, dict(s.radii_overrides)


def ensemble_areas(mol, conf_ids, weights, radii) -> dict:
    """``proj_area_*_A2_best`` (the first conformer) and ``_boltz`` (weighted by ``weights``) of ``mol``'s
    conformers ``conf_ids``, with per-atom ``radii`` (Å)."""
    from .projected_area import KEYS, projected_areas

    per = [projected_areas(mol.GetConformer(int(c)).GetPositions(), radii) for c in conf_ids]
    if not per:
        return {}
    out = {f"{k}_best": per[0][k] for k in KEYS}
    w = [float(x) for x in weights]
    total = sum(w) or 1.0
    out.update({f"{k}_boltz": sum(wi * p[k] for wi, p in zip(w, per)) / total for k in KEYS})
    return out


def descriptors_for_smiles(smiles: str, n_conformers: int = 10, radii_set: str = "bondi", overrides=None,
                           temperature_k: float = 298.15, seed: int = 42) -> dict:
    """Projected areas of a SMILES without a build: up to ``n_conformers`` MMFF94s conformers (``chem.conformers``),
    Boltzmann weights from their force-field energies at ``temperature_k``, ``proj_area_*_A2_best`` / ``_boltz``,
    ``mol_weight``, ``formula`` and ``n_conformers``. A build's descriptors (refined geometries, the run's ranking)
    are better; this is the quick estimate."""
    from rdkit import Chem
    from rdkit.Chem import Descriptors, rdMolDescriptors

    from . import conformers as confs
    from . import radii as radii_mod

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"cannot read SMILES {smiles!r}")
    cs = confs.generate(Chem.AddHs(mol), max_conformers=max(1, int(n_conformers)), seed=seed, timeout_s=0)
    e0 = min(cs.energies_kcal)
    weights = confs.boltzmann_weights([e - e0 for e in cs.energies_kcal], temperature_k)
    r = radii_mod.radii([a.GetAtomicNum() for a in cs.mol.GetAtoms()], radii_set, overrides)
    return {"formula": rdMolDescriptors.CalcMolFormula(cs.mol), "mol_weight": Descriptors.MolWt(cs.mol),
            "n_conformers": len(cs.conf_ids), "forcefield": cs.forcefield,
            **ensemble_areas(cs.mol, cs.conf_ids, weights, r)}


def estimate_note(descriptors: dict, radii_set: str) -> str:
    """"3 MMFF94s conformers, bondi radii": where ``descriptors_for_smiles``'s areas came from."""
    n = int(descriptors.get("n_conformers") or 0)
    return f"{n} {descriptors.get('forcefield') or 'force-field'} conformer{'' if n == 1 else 's'}, {radii_set} radii"
