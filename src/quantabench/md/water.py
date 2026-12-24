"""Rigid water models and counter-ions for the MD code (MD-WATER-1).

A water molecule here is a ``TypedMolecule`` like any other, with two additions that ``rigid`` describes: its bonds and its
angle are held fixed, and a four-site model has a massless charge site M on the bisector of the H-O-H angle. The OpenMM engine
takes both from the run folder's ``"rigid"`` record (``openmm_engine.rigid_model``).

Which one. The water model sets the surface tension of clean water, and with it where a surface film stands. TIP3P's is about
20 mN/m too low and SPC/E's about 10 mN/m, TIP4P/2005's is close to the measured one and OPC's slightly above it with full
long-range dispersion (Vega and de Miguel 2007; Chen and Smith 2007; Tempra, Ollila and Javanainen 2022). Too low a surface
tension opens holes in a film where the real one is whole (Tempra 2022). So ``tip4p2005`` is the default.

The Lennard-Jones terms between water and a molecule follow the molecule's force field's own mixing rule.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

from .forcefield import ForceFieldError, LJType, TermType, TypedMolecule, type_molecule

MASS_O, MASS_H = 15.9994, 1.008
#: only a record of what a flexible model would have (OPLS-AA/TIP3P's constants): these terms are never evaluated
K_BOND, K_ANGLE = 553.0, 75.0


@dataclass(frozen=True)
class WaterModel:
    key: str
    label: str
    r_OH: float                            # Å
    angle: float                           # degrees
    epsilon: float                         # kcal/mol, on O
    sigma: float                           # Å
    q_H: float                             # e
    r_OM: float                            # Å; 0: the negative charge sits on O
    source: str
    surface: str                           # its surface tension against the measured one, in words

    @property
    def sites(self) -> int:
        return 4 if self.r_OM else 3

    @property
    def w_H(self) -> float:
        """The weight of each H in the position of the charge site: M = (1 − 2w) O + w (H1 + H2)."""
        return self.r_OM / (2.0 * self.r_OH * math.cos(math.radians(self.angle) / 2.0)) if self.r_OM else 0.0

    def positions(self) -> np.ndarray:
        """O at the origin, the H's in the xz plane on the +z side, M between them."""
        h = math.radians(self.angle) / 2.0
        x, z = self.r_OH * math.sin(h), self.r_OH * math.cos(h)
        p = [(0.0, 0.0, 0.0), (x, 0.0, z), (-x, 0.0, z)]
        return np.array([*p, (0.0, 0.0, self.r_OM)] if self.r_OM else p)

    def typed(self) -> TypedMolecule:
        """The model as a ``TypedMolecule``: atoms O, H, H (, M)."""
        four = self.sites == 4
        types = ["OW", "HW", "HW", *(["MW"] if four else [])]
        q = [0.0 if four else -2.0 * self.q_H, self.q_H, self.q_H, *([-2.0 * self.q_H] if four else [])]
        lj = {"OW": LJType("OW", "O", MASS_O, self.epsilon, self.sigma, self.source),
              "HW": LJType("HW", "H", MASS_H, 0.0, 1.0, f"{self.label}: no Lennard-Jones on H")}
        bonds = [(0, 1, "OW-HW"), (0, 2, "OW-HW")]
        bt = {"OW-HW": TermType("harmonic", [K_BOND, self.r_OH], f"{self.source}; held rigid")}
        if four:
            lj["MW"] = LJType("MW", "M", 0.0, 0.0, 1.0, f"{self.label}: the massless charge site")
            bonds.append((0, 3, "OW-MW"))
            bt["OW-MW"] = TermType("harmonic", [K_BOND, self.r_OM], f"{self.source}; placed from O, H, H")
        return TypedMolecule(
            name="water", smiles="O", forcefield=self.key, label=f"{self.label}, rigid", elements=["O", "H", "H", "M"][:3 + four],
            positions=self.positions(), atom_types=types, charges=np.array(q), lj_types=lj, bonds=bonds,
            angles=[(1, 0, 2, "HW-OW-HW")], bond_types=bt,
            angle_types={"HW-OW-HW": TermType("harmonic", [K_ANGLE, self.angle], f"{self.source}; held rigid")},
            styles={"bond": "harmonic", "angle": "harmonic"}, references=[self.source])


MODELS: dict[str, WaterModel] = {m.key: m for m in (
    WaterModel("tip4p2005", "TIP4P/2005", 0.9572, 104.52, 0.1852, 3.1589, 0.5564, 0.1546,
               "Abascal, Vega. A general purpose model for the condensed phases of water: TIP4P/2005. J. Chem. Phys. 2005, 123, "
               "234505. doi:10.1063/1.2121687", "close to the measured one"),
    WaterModel("opc", "OPC", 0.87243313, 103.6, 0.21280, 3.166552, 0.679142, 0.1594,
               "Izadi, Anandakrishnan, Onufriev. Building water models: a different approach. J. Phys. Chem. Lett. 2014, 5, "
               "3863-3871. doi:10.1021/jz501780a", "slightly above the measured one"),
    WaterModel("spce", "SPC/E", 1.0, 109.47, 0.15535, 3.166, 0.4238, 0.0,
               "Berendsen, Grigera, Straatsma. The missing term in effective pair potentials. J. Phys. Chem. 1987, 91, "
               "6269-6271. doi:10.1021/j100308a038", "about 10 mN/m below the measured one"),
    WaterModel("tip4p", "TIP4P", 0.9572, 104.52, 0.15504, 3.15365, 0.52, 0.15,
               "Jorgensen, Chandrasekhar, Madura, Impey, Klein. Comparison of simple potential functions for simulating liquid "
               "water. J. Chem. Phys. 1983, 79, 926-935. doi:10.1063/1.445869", "about 15 mN/m below the measured one"),
    WaterModel("tip3p", "TIP3P", 0.9572, 104.52, 0.1521, 3.15061, 0.417, 0.0,
               "Jorgensen, Chandrasekhar, Madura, Impey, Klein. Comparison of simple potential functions for simulating liquid "
               "water. J. Chem. Phys. 1983, 79, 926-935. doi:10.1063/1.445869", "about 20 mN/m below the measured one"),
)}
DEFAULT = "tip4p2005"
CATIONS = {"Li": "[Li+]", "Na": "[Na+]", "K": "[K+]"}


def model(key: str) -> WaterModel:
    if key not in MODELS:
        raise ForceFieldError(f"unknown water model {key!r} (there are: {', '.join(MODELS)})")
    return MODELS[key]


def cation(element: str) -> TypedMolecule:
    """OPLS-AA's Li⁺, Na⁺ or K⁺ (Åqvist 1990)."""
    if element not in CATIONS:
        raise ForceFieldError(f"counter-ion {element!r}: {', '.join(CATIONS)}")
    return type_molecule(CATIONS[element], f"{element}+", "oplsaa-pf", ions=True)


def surface_tension(kelvin: float) -> float:
    """The measured surface tension of water (mN/m), the IAPWS formula: B τ^1.256 (1 − 0.625 τ), τ = 1 − T/Tc."""
    tau = 1.0 - float(kelvin) / 647.096
    return 235.8 * tau**1.256 * (1.0 - 0.625 * tau)
