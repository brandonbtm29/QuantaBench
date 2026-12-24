"""How strongly a molecule gathers at the surface of water, estimated from its size and charge in no time (SURF-1).

    e = estimate("PFOA=OC(=O)C(F)(F)...")        # Estimate: log K_ia with its error, where the surface tension starts to fall
    e.sigma_at(1e-3)                            # the surface tension of a 1 mmol/L solution, mN/m
    e.excess_at(1e-6)                           # mol/m² on the surface

**K_ia**, the air-water interfacial adsorption coefficient, is the amount on the surface divided by the concentration in the water, a length: 1 cm² of
surface holds as much as K_ia cm³ of the solution. It decides how much of a PFAS a foam, a spray or the water films in a soil hold back.

**The estimate.** Hydrophobic molecules go to the surface because a cavity in water costs energy, so log K_ia grows in step with the molar volume (Brusseau
2019, who found one line for 42 PFAS and 4 hydrocarbon surfactants). ``TRAINING`` has his values, from surface tensions in deionized water, for the molecules
whose structure his names give. Here the volume is Girolami's (``chem.estimates``: from the formula), and an ion gets a constant of its own, because its charge
keeps it in the water: ``fit()`` gives ``COEFFICIENTS``. Leaving each molecule out in turn, the others predict it within ``ERRORS`` on average: 0.4 log units over all.

**In salt water** an ion goes to the surface more readily: about ``SALT`` times from 0.01 mol/L on (Brusseau and Van Glubt 2021), and hardly more at higher
concentrations.

**The surface tension** follows Szyszkowski's equation, σ = σ0 [1 − b ln(1 + c/a)], with b from their correlation with the volume and a from
K_ia = σ0 b / (n R T a), Gibbs' n being 2 for an ion without salt. The curve is as good as K_ia: a factor of 2.5 either way along the concentration.
It knows nothing of the critical micelle concentration, above which σ stays put, and nothing of the precipitation of a poorly soluble compound.
"""

from __future__ import annotations

import math
from collections.abc import Sequence
from dataclasses import dataclass, field

import numpy as np

R = 8.31446261815324


def _rf(n: int) -> str:
    return "FC(F)(F)" + "C(F)(F)" * (n - 1)


def _hf(n: int) -> str:
    return "FC(F)" + "C(F)(F)" * (n - 1)


_ACIDS = (1.52e-7, 7.14e-7, 1.72e-6, 5.84e-6, 2.20e-5, 5.76e-5, 2.32e-4, 9.34e-4, 3.72e-3, 1.90e-2)
_SULFONATES = ((4, 1.78e-5), (6, 9.72e-5), (7, 5.14e-4), (8, 2.30e-3), (9, 3.70e-2))
_GLYCOL = "OCC" * 3 + "OC"
#: (name, SMILES, K_ia in cm): Brusseau 2019, Table 1, deionized water at 0.1 mg/L or less
TRAINING: tuple[tuple[str, str, float], ...] = (
    *((f"C{n} perfluorocarboxylate", _rf(n - 1) + "C(=O)[O-]", k) for n, k in enumerate(_ACIDS, start=2)),
    ("perfluoro-6-methylheptanoate", "FC(F)(F)C(F)(C(F)(F)F)" + "C(F)(F)" * 4 + "C(=O)[O-]", 2.39e-4),
    ("perfluoro-8-methylnonanoate", "FC(F)(F)C(F)(C(F)(F)F)" + "C(F)(F)" * 6 + "C(=O)[O-]", 6.94e-3),
    *((f"C{n} perfluorosulfonate", _rf(n) + "S(=O)(=O)[O-]", k) for n, k in _SULFONATES),
    ("9H-hexadecafluorononanoate", _hf(8) + "C(=O)[O-]", 2.00e-4),
    ("7H-dodecafluoroheptanoate", _hf(6) + "C(=O)[O-]", 4.84e-5),
    ("p-perfluorononenyloxybenzenesulfonate", "FC(F)(F)" + "C(F)(F)" * 6 + "C(F)=C(F)Oc1ccc(cc1)S(=O)(=O)[O-]", 6.69e-1),
    ("perfluorohexyloxyethanesulfonate", _rf(6) + "OC(F)(F)C(F)(F)S(=O)(=O)[O-]", 1.67e-3),
    ("10-perfluorohexyldecanoate", _rf(6) + "C" * 9 + "C(=O)[O-]", 8.00e-1),
    ("11-perfluorobutylundecyltrimethylammonium", _rf(4) + "C" * 11 + "[N+](C)(C)C", 4.93e-3),
    ("6-perfluorooctylhexyltrimethylammonium", _rf(8) + "C" * 6 + "[N+](C)(C)C", 1.60e-2),
    ("3-perfluoropentylpropanesulfonate", _rf(5) + "CCCS(=O)(=O)[O-]", 1.00e-4),
    ("perfluorohexylethylthio diethoxylate", _rf(6) + "CCS" + "CCO" * 2, 1.10),
    ("perfluorohexylethylthio triethoxylate", _rf(6) + "CCS" + "CCO" * 3, 1.80),
    ("perfluorohexylethylthio pentaethoxylate", _rf(6) + "CCS" + "CCO" * 5, 6.50),
    ("N-(2-hydroxypropyl)perfluorooctanamide", _rf(7) + "C(=O)NCC(O)C", 5.35e-2),
    ("perfluorobutylmethyl triglycol methyl ether", _rf(4) + "C" + _GLYCOL, 5.58e-2),
    ("perfluorohexylmethyl triglycol methyl ether", _rf(6) + "C" + _GLYCOL, 7.50e-1),
    ("H-octafluorobutylmethyl triglycol methyl ether", _hf(4) + "C" + _GLYCOL, 2.00e-2),
    ("H-dodecafluorohexylmethyl triglycol methyl ether", _hf(6) + "C" + _GLYCOL, 2.31e-1),
    ("8:1 fluorotelomer alcohol", _rf(8) + "CO", 1.66e-2),
    ("1H,1H,8H,8H-dodecafluorooctane-1,8-diol", "OC" + "C(F)(F)" * 6 + "CO", 4.12e-3),
    ("dodecylbenzenesulfonate", "C" * 12 + "c1ccc(cc1)S(=O)(=O)[O-]", 1.10e-1),
    ("dodecyl sulfate", "C" * 12 + "OS(=O)(=O)[O-]", 2.36e-4),
    ("hexadecyltrimethylammonium", "C" * 16 + "[N+](C)(C)C", 1.30e-3),
    ("octylphenol pentaethoxylate", "CC(C)(C)CC(C)(C)c1ccc(cc1)" + "OCC" * 5 + "O", 6.46e-1),
)
#: log K_ia (cm) = constant + slope · volume (cm³/mol) + anion or cation: ``fit()`` on ``TRAINING``
COEFFICIENTS = (-7.082, 0.017033, -0.742, -2.629)
#: mean error in log units, each molecule predicted from the others: neutral molecules, anions; for cations, of which there are three, the mean of all
ERRORS = {0: 0.62, -1: 0.34, 1: 0.40}
SALT, SALT_FROM = 8.0, 0.01                  # how much more of an ion is on the surface with salt in the water, and from which mol/L on
SZYSZKOWSKI_B = (0.26, -0.00032)             # b = constant + slope · volume
B_LEAST = 0.06                               # the smallest b of their data
FALL = 0.025                                 # the surface tension "starts to fall" where it is lower by this share (their critical reference concentration)
LOWEST = 15.0                                # mN/m: no solution in water goes below this
VOLUMES = (70.0, 510.0)
#: groups that have lost their proton in any water one would study: drawn as the acid, they are taken as the ion
STRONG_ACIDS = ("[CX3](=O)[OX2H1]", "[SX4](=O)(=O)[OX2H1]", "[PX4](=O)[OX2H1]")
REFERENCES = ("Brusseau. The influence of molecular structure on the adsorption of PFAS to fluid-fluid interfaces. Water Res. 2019, 152, 148-158. "
              "doi:10.1016/j.watres.2018.12.057",
              "Brusseau, Van Glubt. The influence of molecular structure on PFAS adsorption at air-water interfaces in electrolyte solutions. "
              "Chemosphere 2021, 281, 130829. doi:10.1016/j.chemosphere.2021.130829")


class SurfaceActivityError(ValueError):
    """The molecule cannot be estimated."""


def volume(mol) -> float:
    """Girolami's molar volume (cm³/mol) without his corrections for hydrogen bonds and rings: five times the sum of the atoms' relative volumes."""
    from rdkit import Chem

    from .estimates import _girolami_volume

    parts = [(a.GetSymbol(), _girolami_volume(a.GetAtomicNum())) for a in Chem.AddHs(mol).GetAtoms()]
    if missing := {s for s, v in parts if v is None}:
        raise SurfaceActivityError(f"no atomic volume for {', '.join(sorted(missing))}")
    return 5.0 * sum(v for _s, v in parts)


def _row(v: float, charge: int) -> list[float]:
    return [1.0, v, float(charge < 0), float(charge > 0)]


def fit() -> tuple[tuple[float, ...], dict[int, float]]:
    """(coefficients, mean leave-one-out error by the sign of the charge) of ``TRAINING``."""
    from rdkit import Chem

    a, y, sign = [], [], []
    for _name, smiles, k in TRAINING:
        mol = Chem.MolFromSmiles(smiles)
        q = Chem.GetFormalCharge(mol)
        a.append(_row(volume(mol), q))
        y.append(math.log10(k))
        sign.append(int(np.sign(q)))
    a, y, sign = np.array(a), np.array(y), np.array(sign)
    x = np.linalg.lstsq(a, y, rcond=None)[0]
    out = np.abs((y - a @ x) / (1.0 - np.einsum("ij,ji->i", a, np.linalg.pinv(a))))
    return tuple(float(v) for v in x), {s: float(out[sign == s].mean()) for s in (0, -1, 1)}


@dataclass
class Estimate:
    name: str
    smiles: str                              # as it is in the water
    charge: int
    volume: float                            # cm³/mol
    log_kia: float                           # K_ia in cm
    error: float                             # log units
    b: float                                 # Szyszkowski's
    salt: bool
    temperature: float
    molar_mass: float                        # g/mol
    notes: list[str] = field(default_factory=list)

    @property
    def kia_cm(self) -> float:
        return 10.0**self.log_kia

    @property
    def ions(self) -> float:
        """Gibbs' n."""
        return 1.0 if self.salt or not self.charge else 2.0

    @property
    def sigma0(self) -> float:
        from ..md.water import surface_tension

        return surface_tension(self.temperature)

    @property
    def a(self) -> float:
        """Szyszkowski's a: the concentration (mol/L) at which half of the surface is taken."""
        return 1e-3 * self.sigma0 * self.b / (self.ions * R * self.temperature * 1e-2 * self.kia_cm) * 1e-3

    @property
    def fall(self) -> float:
        """The concentration (mol/L) at which the surface tension has fallen by 2.5 %: up to it K_ia is constant."""
        return self.a * (math.exp(FALL / self.b) - 1.0)

    def sigma_at(self, c):
        """mN/m at mol/L, below the critical micelle concentration."""
        return self.sigma0 * (1.0 - self.b * np.log1p(np.asarray(c, dtype=float) / self.a))

    def excess_at(self, c):
        """mol/m² on the surface at mol/L."""
        c = np.asarray(c, dtype=float)
        return 1e-2 * self.kia_cm * 1e3 * c / (1.0 + c / self.a)

    def to_dict(self) -> dict:
        return {"name": self.name, "smiles": self.smiles, "charge": self.charge, "volume_cm3_mol": round(self.volume, 1),
                "log_kia_cm": round(self.log_kia, 2), "error": round(self.error, 2), "kia_cm": float(f"{self.kia_cm:.3g}"), "salt": self.salt,
                "temperature_K": self.temperature, "szyszkowski_a_mol_L": float(f"{self.a:.3g}"), "szyszkowski_b": round(self.b, 3),
                "tension_starts_to_fall_mol_L": float(f"{self.fall:.3g}"), "tension_starts_to_fall_mg_L": float(f"{1e3 * self.fall * self.molar_mass:.3g}"),
                "notes": list(self.notes)}


def in_water(mol) -> tuple[object, list[str]]:
    """(the molecule with its strong acids as ions, what was changed)."""
    from rdkit import Chem

    found = {m[-1] for s in STRONG_ACIDS for m in mol.GetSubstructMatches(Chem.MolFromSmarts(s))}
    if not found:
        return mol, []
    out = Chem.RWMol(mol)
    for i in found:
        atom = out.GetAtomWithIdx(i)
        atom.SetFormalCharge(-1)
        atom.SetNoImplicit(True)
        atom.SetNumExplicitHs(0)
    Chem.SanitizeMol(out)
    return out.GetMol(), ["taken as the ion it is in water (its acid has given up the proton)"]


def estimate(smiles: str, name: str = "", *, salt: bool = False, kelvin: float = 298.15) -> Estimate:
    """``salt``: 0.01 mol/L of a salt or more in the water."""
    from rdkit import Chem, rdBase
    from rdkit.Chem import Descriptors

    quiet = rdBase.BlockLogs()
    mol = Chem.MolFromSmiles(smiles.strip()) if smiles.strip() else None
    del quiet
    if mol is None:
        raise SurfaceActivityError(f"{name or smiles or 'nothing'}: not a SMILES")
    if len(Chem.GetMolFrags(mol)) > 1:
        raise SurfaceActivityError(f"{name or smiles}: more than one molecule; leave out the counter-ion")
    mol, notes = in_water(mol)
    charge, v = Chem.GetFormalCharge(mol), volume(mol)
    sign = int(np.sign(charge))
    log_k = float(np.dot(COEFFICIENTS, _row(v, charge)))
    salt = bool(salt and charge)
    if salt:
        log_k += math.log10(SALT)
        notes.append(f"with salt in the water: {SALT:g} times the value without")
    if not VOLUMES[0] <= v <= VOLUMES[1]:
        notes.append(f"its volume ({v:.0f} cm³/mol) lies outside those of the measured molecules ({VOLUMES[0]:.0f} to {VOLUMES[1]:.0f})")
    if abs(charge) > 1:
        notes.append("no molecule with more than one charge was measured")
    if not charge and any(a.GetFormalCharge() for a in mol.GetAtoms()):
        notes.append("a zwitterion: none was measured, and it is taken as a neutral molecule")
    elif not charge and not mol.HasSubstructMatch(Chem.MolFromSmarts("[#7,#8]")):
        notes.append("no polar group: every measured neutral molecule has an OH group or an ether chain, so take this as a rough guess")
    if not charge and mol.HasSubstructMatch(Chem.MolFromSmarts("[NX3;!$(N[C,S]=[O,S]);!$(N~[c,#7,#8])]")):
        notes.append("an amine carries a proton in neutral water: draw it as the ammonium ion")
    b = max(B_LEAST, SZYSZKOWSKI_B[0] + SZYSZKOWSKI_B[1] * v)
    return Estimate(name or smiles, Chem.MolToSmiles(mol), charge, v, log_k, ERRORS[sign], b, salt, float(kelvin), Descriptors.MolWt(mol), notes)


def measured(smiles: str) -> tuple[float | None, str]:
    """(the measured log K_ia of one of ``TRAINING``'s molecules, where it is from); (None, why) for another one."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles.strip())
    if mol is None:
        return None, f"{smiles}: not a SMILES"
    mine = Chem.MolToSmiles(in_water(mol)[0])
    for name, s, k in TRAINING:
        if Chem.CanonSmiles(s) == mine:
            return math.log10(k), f"{name}, from surface tensions (Brusseau 2019, doi:10.1016/j.watres.2018.12.057)"
    return None, "nothing measured was found for its adsorption at the surface of water"


def curve(e: Estimate, lo: float | None = None, hi: float | None = None, n: int = 120) -> list[tuple[float, float]]:
    """(mol/L, mN/m) along the estimated curve: by default from where nothing happens to where a third of the water's surface tension is gone."""
    lo = lo or 0.03 * e.fall
    hi = hi or e.a * (math.exp(min(12.0, 0.33 / e.b)) - 1.0)
    c = np.logspace(math.log10(lo), math.log10(max(hi, 10.0 * lo)), n)
    return list(zip(c.tolist(), e.sigma_at(c).tolist(), strict=True))


def amount(mol_per_l: float, molar_mass: float) -> str:
    """A concentration in mmol/L (or µmol/L, nmol/L) and by mass."""
    for unit, f in (("mol/L", 1.0), ("mmol/L", 1e3), ("µmol/L", 1e6), ("nmol/L", 1e9)):
        if mol_per_l * f >= 0.95 or unit == "nmol/L":
            break
    mass = 1e3 * mol_per_l * molar_mass
    weight = f"{_two(mass / 1e3)} g/L" if mass >= 1e3 else f"{_two(mass)} mg/L" if mass >= 0.95 else f"{_two(1e3 * mass)} µg/L"
    return f"{_two(mol_per_l * f)} {unit} ({weight})"


def _two(x: float) -> str:
    """Two significant figures, never as a power of ten above 0.0001."""
    return f"{float(f'{x:.2g}'):g}"


def lines(e: Estimate, at: Sequence[float] = ()) -> list[str]:
    """The estimate in words; ``at``: concentrations (mol/L)."""
    water = "water with salt" if e.salt else "deionized water" if e.charge else "water"
    out = [f"{e.name}: log K_ia {e.log_kia:.1f} ± {e.error:.1f} (K_ia {e.kia_cm:.1e} cm) at the surface of {water}",
           f"  the surface tension starts to fall at about {amount(e.fall, e.molar_mass)}, within a factor of {10**e.error:.1f}"]
    for c in at:
        out.append(f"  at {amount(c, e.molar_mass)}: about {float(e.sigma_at(c)):.0f} mN/m, {1e6 * float(e.excess_at(c)):.2g} µmol/m² on the surface"
                   + ("" if e.sigma_at(c) > LOWEST else " (lower than any surfactant reaches: the curve has ended at the critical micelle concentration)"))
    return out + [f"  note: {n}" for n in e.notes]
