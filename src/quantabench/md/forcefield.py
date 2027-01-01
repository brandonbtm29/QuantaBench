"""Force fields for liquid MD (MD-2): a SMILES becomes a typed molecule with charges, Lennard-Jones types and
bonded terms in LAMMPS ``real`` units, with the source of every parameter.

Backends (``BACKENDS``, chosen with ``type_molecule(..., ff=)``):

``oplsaa``
    OPLS-AA (Jorgensen et al. 1996) with Watkins & Jorgensen's 2001 perfluoroalkane types, typed in process by
    ``md.oplsaa`` (alkanes, perfluoroalkanes, (fluoro)benzenes; everything else is refused). Geometric mixing,
    1-4 scaling 0.5/0.5. Needs nothing beyond the core install.
``oplsaa-pf``
    OPLS-AA/PF (FF-1, ``md.oplsaa_pf``): the same OPLS-AA family extended, from published tables, to
    semifluorinated chains (Pádua 2002 junction torsions), fluorinated aromatics, monoalkyl fluorides, alcohols,
    2,2,2-trifluoroethanol and 1H,1H-perfluoroalcohols (Silva et al. 2016), and perfluoroalkanesulfonate /
    trifluoroacetate anions (CL&P). Types every molecule ``oplsaa`` types with the same types and terms. Each
    molecule is labelled with the published recipe it follows, or "composed". In process. Design note:
    docs/FORCEFIELDS.md.
``oplsaa-any``
    OPLS-AA/any (FF-PIPE, ``md.ff_any``): parameters for any organic molecule of H, C, N, O, F, P, S, Cl, Br and I. A
    molecule ``oplsaa-pf`` types comes out identical; for the rest it uses published OPLS-AA types where their group is
    present (foyer's oplsaa.xml, fetched on first use), the nearest type or a generic term elsewhere, each
    marked as a fallback in its source, and computes charges (xtb's GFN1 CM5 charges scaled to OPLS-AA's level, ``md.ff_charges``) when the tables
    have none that fit. The molecule carries a grade (all published, some fallbacks, mostly fallbacks) that READMEs,
    checks and methods paragraphs repeat. Never chosen automatically. In process; xtb for the charges.
``openff``
    OpenFF Sage (``openff-2.3.0.offxml`` by default) with AM1-BCC charges from AmberTools' sqm, exported by
    OpenFF Interchange's LAMMPS writer. Lorentz-Berthelot mixing, 1-4 scaling 0.5 (LJ) / 0.8333 (Coulomb).
``gaff2``
    GAFF2 with AM1-BCC charges: antechamber, parmchk2 and tleap from AmberTools, read back with ParmEd.
    Lorentz-Berthelot mixing, 1-4 scaling 0.5 (LJ, scnb 2.0) / 0.8333 (Coulomb, scee 1.2).
``ligpargen-cm1a-lbcc``
    LigParGen's values, for comparison (FF-2, ``md.ligpargen``): OPLS-AA atom types, Lennard-Jones and bonded terms
    from LigParGen 3 (BOSS), the Jorgensen group's local program, with its 1.14*CM1A-LBCC charges; any neutral organic
    molecule LigParGen types. Geometric mixing, 1-4 scaling 0.5/0.5. LigParGen's atoms are mapped onto the molecule by
    graph isomorphism; results are cached by InChIKey with LigParGen's version and the charge model. Not validated for
    fluorinated liquids. Never chosen automatically.
``ligpargen-cm1a-lbcc-wjlj``
    The same with OPLS-AA/PF's Lennard-Jones on the perfluoroalkyl carbons and fluorines (Watkins & Jorgensen 2001;
    ``md.ligpargen.wj_lj_atoms`` says which atoms count); LigParGen's atom types, charges and bonded terms otherwise.
    For comparison too, not validated, and never chosen automatically.

The default (``ff=None``; the CLI without ``--ff``) is ``oplsaa``; when ``oplsaa`` refuses a molecule that
``oplsaa-pf`` types, ``oplsaa-pf`` is used instead, with a note, and the choice (requested, used, why) is recorded in
``TypedMolecule.ff_choice`` (README.txt, liquid_setup.json, run.json). An explicit ``ff="oplsaa"`` still refuses
(FF-1b, Brandon 2026-11-28). For every molecule ``oplsaa`` types, ``oplsaa-pf`` gives the same model, so the switch
never changes a molecule ``oplsaa`` covers.

Option of the two OPLS-AA backends: ``fccf_torsion`` (``--fccf-torsion``), the F-C-C-F torsion of fluoroalkyl chains:
``gromacs`` (the default, GROMACS' 1,2-difluoride term with V3 = 0, as the validated pilots ran) or ``wj2001`` (Watkins
& Jorgensen 2001's own term, V3 = 0.25 kcal/mol); recorded in ``TypedMolecule.options`` and in ff.params.
Option of ``oplsaa-pf`` (and of ``oplsaa-any``, which takes its parameters): ``ether_torsions`` (``--ether-torsions``), the
torsions beside a perfluoroether O: ``black2017`` (as published) or ``refit2026`` (refitted to relaxed quantum chemistry scans,
FF-1g). Without it a perfluoroether (carbon, fluorine and ether O only) gets the refit and any other molecule, such as a
hydrofluoroether, the published set (``md.oplsaa_pf.default_pfe_torsions``). The set used is recorded in ``options``, and a run
folder keeps the parameters it was written with.

``openff`` and ``gaff2`` are the cross-check route and cover any organic molecule their force field covers. OpenFF and
AmberTools are conda-forge packages (no PyPI wheels), so they run in their own environment through
``md/ff_driver.py``, the way Psi4 does (``chem.qm``): QuantaBench finds that environment's Python next to its
``antechamber`` (``chem.external``: settings key ``antechamber``, ``QUANTABENCH_ANTECHAMBER``, PATH, conda envs) and
hands the driver the molecule as a MOL block, so the atom order is QuantaBench's. Install::

    conda create -n qbmd -c conda-forge python=3.12 ambertools packmol openff-toolkit-base \\
        openff-interchange-base openff-forcefields

Hook for refits: ``TypedMolecule.apply_overrides`` replaces Lennard-Jones parameters and charges by atom type, and
torsions by their label, and records the source; the setup JSON then lists what was overridden. Träg & Zahn's GAFF2
fluorocarbon refit (J. Mol. Model. 2019, 25, 39) changes torsions; its numbers are not shipped (BACKLOG FF-1c).
"""

from __future__ import annotations

import copy
import json
import math
import os
import subprocess
import sys
import tempfile
from collections.abc import Mapping
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np

try:
    from rdkit import Chem
except ModuleNotFoundError:             # OpenMM's own Python (envs/openmm.yml): it runs prepared folders and types no molecule
    Chem = None

from . import oplsaa as O
from . import oplsaa_pf as PF
from . import ring_types as RT

AVOGADRO = 6.02214076e23
DRIVER = Path(__file__).with_name("ff_driver.py")
DEFAULT_OPENFF = "openff-2.3.0.offxml"
#: the default force field, and the one used when it refuses a molecule (FF-1b)
DEFAULT_FF = "oplsaa"
FALLBACK_FF = "oplsaa-pf"
OPLS_BACKENDS = ("oplsaa", "oplsaa-pf", "oplsaa-any")
ETHER_BACKENDS = ("oplsaa-pf", "oplsaa-any")       # the ones that type a perfluoroether, so ``ether_torsions`` is an option of theirs
#: LigParGen's parameters, a comparison set (md.ligpargen.FF_KEY)
LIGPARGEN_FF = "ligpargen-cm1a-lbcc"
#: the same with W&J's perfluoroalkyl LJ (md.ligpargen.WJ_FF_KEY)
LIGPARGEN_WJ_FF = "ligpargen-cm1a-lbcc-wjlj"
#: the force fields LigParGen types (they take --ligpargen-charges)
LIGPARGEN_FFS = (LIGPARGEN_FF, LIGPARGEN_WJ_FF)
FCCF_TORSIONS = O.FCCF_TORSIONS
STRICT_NOTE = "--ff oplsaa keeps the strict behaviour (it refuses this molecule)"


#: a list of charges printed with few decimals may miss the formal charge by this much (e); the rest is spread evenly
CHARGE_ROUNDING = 0.01


class ForceFieldError(ValueError):
    """A force field cannot type this molecule, or its backend is not installed."""


def _same_dihedral(label: str, key: str) -> bool:
    """Whether ``label`` names the dihedral type ``key``: the key itself, or its four atom types either way round
    (GAFF2's keys carry the term after a colon: ``c3-c3-c3-f:0.1:3:0``)."""
    name = key.split(":")[0]
    if label in (key, name):
        return True
    a, b = label.split("-"), name.split("-")
    return len(a) == 4 and a[::-1] == b


def _dihedral_coeffs(label: str, value, style: str) -> list[float]:
    """The LAMMPS coefficients of a dihedral override in ``style`` (V1..V4, or (K, n, phase) terms)."""
    try:
        if style == "opls":
            c = [float(x) for x in value]
            if len(c) != 4:
                raise ValueError("opls wants four numbers, V1 V2 V3 V4 in kcal/mol")
            return c
        if style == "fourier":
            out = []
            for t in value:
                k, n, d = (float(x) for x in t)
                if n != int(n) or n < 0:
                    raise ValueError("the multiplicity n is a whole number")
                out += [k, n, d]
            if not out:
                raise ValueError("fourier wants [[K, n, phase], ...] (kcal/mol, whole number, degrees)")
            return out
    except (TypeError, ValueError) as exc:
        why = str(exc) if str(exc).startswith(("opls", "fourier", "the multi")) else \
            "opls wants [V1, V2, V3, V4], fourier wants [[K, n, phase], ...]"
        raise ForceFieldError(f"dihedral override {label!r}: {why}") from exc
    raise ForceFieldError(f"dihedral override {label!r}: style {style!r} has no overrides")


#: what an overrides file may hold (``TypedMolecule.apply_overrides``)
OVERRIDE_SECTIONS = ("lj", "charges", "dihedrals", "ether_torsions", "source", "note")


def check_override_sections(overrides: Mapping) -> None:
    unknown = sorted(set(overrides) - set(OVERRIDE_SECTIONS))
    if unknown:
        raise ForceFieldError(f"overrides: unknown section(s) {', '.join(map(repr, unknown))} ({', '.join(OVERRIDE_SECTIONS)})")
    ether = overrides.get("ether_torsions")
    if ether and ether not in PF.PFE_TORSION_SETS:
        raise ForceFieldError(f"overrides: perfluoroether torsions {ether!r}: choose {' or '.join(PF.PFE_TORSION_SETS)}")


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
    #: the stereoisomer that was built (STEREO-1, ``stereo_record``): {"open": [...], "built_smiles": ..,
    #: "isomers": n, "distinct": n, "rule": .., "candidates": [...]}; empty for molecules typed before STEREO-1
    stereo: dict = field(default_factory=dict)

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
        """Replace parameters of this molecule, with their source (a refit, a scan arm)::

            {"source": "who and where",
             "lj": {"f": {"epsilon": .., "sigma": ..}},                          kcal/mol, Å, by atom type
             "charges": {"types": {"opls_956": -0.264}, "balance": "opls_957"},  e, by atom type
             "charges": {"atoms": [q0, q1, ...]},                                or every atom, in this atom order
             "dihedrals": {"F-CT-CT-F": [-2.5, 0.0, 0.25, 0.0]},                 the molecule's own dihedral style
             "ether_torsions": "black2017"}                                      optional: the set these values belong to

        ``balance`` names the type whose atoms take up what the other changes add to the net charge, in equal parts;
        without it the new charges must keep the molecule at its formal charge. ``dihedrals`` goes by the label of
        the torsion (as ff.params lists them, read either way round; GAFF2's ``c3-c3-f-f:K:n:phase`` terms by the four
        types) and replaces every term of that label: V1..V4 (``opls``) or ``[[K, n, phase], ...]`` (``fourier``).
        Anything unknown is an error, never ignored: a section, a type, a label. Nothing is changed when one part
        is wrong. ``ring6_C`` and ``ring6_F`` name the atoms of a perfluorinated ring of six (``md.ring_types``): a file with
        such a name gives them types of their own, and ``opls_962`` and the others then mean the atoms outside the ring."""
        check_override_sections(overrides)
        if RT.named(overrides) and RT.ring_sizes(self.atom_types, self.bonds):
            own = copy.deepcopy(self)
            try:
                RT.split(own)
            except ValueError as exc:
                raise ForceFieldError(f"overrides: {exc}") from exc
            own.apply_overrides(overrides)
            vars(self).update(vars(own))
            return
        if (want := overrides.get("ether_torsions")) and want != (has := recorded_ether_torsions(self)):
            raise ForceFieldError(f"overrides: they belong to the perfluoroether torsions {want}, and this molecule has "
                                  + (f"{has} (--ether-torsions {want})" if has else
                                     'none of them in this force field. Take "ether_torsions" out of the file if its values are meant for it'))
        src = str(overrides.get("source") or "user override")
        before = None
        if self.forcefield == "oplsaa-any":                 # FF-PIPE: its grade is worked out again below
            from . import ff_any

            before = ff_any.before_overrides(self)
        lj = self._lj_overrides(overrides.get("lj") or {}, src)
        charges, qrec, qnotes = self._charge_overrides(overrides.get("charges") or {}, src)
        dih = self._dihedral_overrides(overrides.get("dihedrals") or {}, src)
        for name, new in lj.items():
            self.lj_types[name] = new
            self.overrides[name] = {"epsilon": new.epsilon, "sigma": new.sigma, "source": src}
        if charges is not None:
            self.charges = charges
            self.overrides.update(qrec)
            self.notes += qnotes
        for label, (old_keys, term) in dih.items():
            self._replace_dihedral(label, old_keys, term)
            self.overrides[f"dihedral {label}"] = {"style": term.style, "coeffs": list(term.coeffs), "source": src}
        if lj or dih or charges is not None:
            what = [w for w, x in (("Lennard-Jones", lj), ("charges", charges is not None), ("torsions", dih)) if x]
            self.label += f"; {', '.join(what)} overridden ({src})"
        if before is not None:
            ff_any.after_overrides(self, before)

    def _lj_overrides(self, lj: dict, src: str) -> dict[str, LJType]:
        out = {}
        for name, p in lj.items():
            if name not in self.lj_types:
                raise ForceFieldError(f"override for unknown atom type {name!r} (types: {', '.join(self.lj_types)})" + (
                    f". {name} is for a ring of {name[4:-2]} carbons that all have one of Watkins and Jorgensen's perfluoroalkyl types (opls_961 to "
                    "opls_964), and this molecule has none" if RT.is_ring_type(name) else ""))
            bad = sorted(set(p) - {"epsilon", "sigma"})
            if bad:
                raise ForceFieldError(f"override of {name!r}: unknown key(s) {', '.join(map(repr, bad))} (epsilon, sigma)")
            old = self.lj_types[name]
            new = LJType(name, old.element, old.mass, float(p.get("epsilon", old.epsilon)),
                         float(p.get("sigma", old.sigma)), f"{src} (was ε {old.epsilon:.5g}, "
                         f"σ {old.sigma:.5g}: {old.source})")
            if RT.is_ring_type(name) and abs(new.epsilon - old.epsilon) < 1e-6 and abs(new.sigma - old.sigma) < 1e-6:
                continue                 # named for the type's sake (reweight.next_overrides): nothing is overridden
            out[name] = new
        return out

    def _charge_overrides(self, spec: dict, src: str) -> tuple[np.ndarray | None, dict[str, dict], list[str]]:
        """(new charges, records, notes); (None, {}, []) without charge overrides."""
        if not spec:
            return None, {}, []
        bad = sorted(set(spec) - {"types", "balance", "atoms"})
        if bad:
            raise ForceFieldError(f"charge overrides: unknown key(s) {', '.join(map(repr, bad))} (types, balance, atoms)")
        old, notes = np.array(self.charges, dtype=float), []
        if spec.get("atoms") is not None:
            if spec.get("types") or spec.get("balance"):
                raise ForceFieldError("charge overrides: give either 'atoms' or 'types' (with 'balance'), not both")
            q = np.array([float(x) for x in spec["atoms"]])
            if len(q) != self.n_atoms:
                raise ForceFieldError(f"charge overrides: {len(q)} charges for {self.n_atoms} atoms (order: "
                                      f"{' '.join(self.elements)})")
            miss = self.formal_charge - float(q.sum())
            if 1e-9 < abs(miss) <= CHARGE_ROUNDING:          # charges rounded for printing: as antechamber's are
                q += miss / self.n_atoms
                notes.append(f"overridden charges summed to {self.formal_charge - miss:+.4f} e: {miss:+.4f} e spread evenly")
            rec = {"charges (all atoms)": {"charges": [round(float(x), 6) for x in q], "source": src}}
        else:
            q, rec = old.copy(), {}
            types = np.array(self.atom_types)
            wanted = dict(spec.get("types") or {})
            balance = spec.get("balance")
            for name in [*wanted, *([balance] if balance else [])]:
                if name not in self.lj_types:
                    raise ForceFieldError(f"charge override for unknown atom type {name!r} "
                                          f"(types: {', '.join(self.lj_types)})")
            if not wanted:
                raise ForceFieldError("charge overrides: 'types' is empty")
            if balance in wanted:
                raise ForceFieldError(f"charge overrides: {balance!r} is both set and the balance")
            for name, value in wanted.items():
                q[types == name] = float(value)
            if balance:
                hit = types == balance
                q[hit] += (self.formal_charge - q.sum()) / hit.sum()
            for name in [*wanted, *([balance] if balance else [])]:
                hit = types == name
                both = list(dict.fromkeys(zip((round(float(x), 6) for x in q[hit]), (round(float(x), 6) for x in old[hit]))))
                # the first atom's, but lists for a ring's carbons, where a CF and a CF2 share the type
                new, was = map(list, zip(*both)) if len(both) > 1 and RT.is_ring_type(name) else both[0]
                rec[f"charge {name}"] = {"charge": new, "was": was, "source": src + ("; balances the others" if name == balance else "")}
        if abs(q.sum() - self.formal_charge) > 1e-6:
            raise ForceFieldError(f"the overridden charges sum to {q.sum():+.4f} e, not the formal charge "
                                  f"{self.formal_charge:+d}: name a 'balance' type, or change a neutral group")
        return q, rec, notes

    def _dihedral_overrides(self, spec: dict, src: str) -> dict[str, tuple[list[str], TermType]]:
        """label -> (the dihedral types it replaces, the new term)."""
        out, used = {}, {}
        style = self.styles.get("dihedral", "opls")
        refit = any(k.startswith("pfe-refit ") for k in self.dihedral_types)
        for label, value in spec.items():
            keys = [k for k in self.dihedral_types if _same_dihedral(label, k)]
            if not keys:
                raise ForceFieldError(f"override for unknown dihedral {label!r} (this molecule's: "
                                      + ", ".join(dict.fromkeys(k.split(":")[0] for k in self.dihedral_types)) + ")"
                                      + (REFIT_HINT if refit else ""))
            if refit and style == "opls" and len(list(value)) and isinstance(list(value)[0], (list, tuple)):
                raise ForceFieldError(f"dihedral override {label!r}: opls wants [V1, V2, V3, V4], not [[K, n, phase], ...]{REFIT_HINT}")
            for k in keys:
                if k in used:
                    raise ForceFieldError(f"dihedral overrides {used[k]!r} and {label!r} are the same torsion")
                used[k] = label
            out[label] = (keys, TermType(style, _dihedral_coeffs(label, value, style),
                                         f"{src} (was " + "; ".join(f"{k.split(':')[0]} " + " ".join(
                                             f"{c:.5g}" for c in self.dihedral_types[k].coeffs) for k in keys)
                                         + f": {self.dihedral_types[keys[0]].source})"))
        return out

    def _replace_dihedral(self, label: str, old_keys: list[str], term: TermType) -> None:
        """Every dihedral of ``old_keys`` gets ``term``, once per four atoms (GAFF2 lists one entry per Fourier term);
        the type keeps its place, so an unchanged torsion keeps its LAMMPS type number."""
        new_key = old_keys[0].split(":")[0]
        self.dihedral_types = {(new_key if k == old_keys[0] else k): (term if k == old_keys[0] else v)
                               for k, v in self.dihedral_types.items() if k == old_keys[0] or k not in old_keys}
        out, seen = [], set()
        for d in self.dihedrals:
            if d[4] in old_keys:
                if d[:4] in seen:
                    continue
                seen.add(d[:4])
                d = (*d[:4], new_key)
            out.append(d)
        self.dihedrals = out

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
#: STEREO-1 (2026-12-24): how the isomer is chosen when the SMILES leaves stereo open. The choice must not depend on
#: the run's seed (two builds of perfluoro-4-isopropyl-1-methylcyclohexane with different seeds were cis and trans).
STEREO_PROP = "_QB_stereo"
STEREO_SEED = 42                      # the conformer searches that compare the isomers: fixed, never the run's seed
STEREO_MAX_SEARCHED = 8               # distinct isomers (mirror images counted once) compared by energy; more: the
                                      # first in SMILES order
STEREO_TIE_KCAL = 0.05                # isomers this close in MMFF94s energy count as equal: SMILES order decides


def open_stereo(mol: Chem.Mol) -> list[dict]:
    """The stereo the molecule's SMILES leaves open: stereocentres, double bonds, and the ring atoms whose
    substituents can be cis or trans to each other (1,4-disubstituted cyclohexanes: RDKit's para-stereocentres).
    Each: {"kind": "atom" | "bond", "atoms": [index, ...], "label": "C5", "ring": bool}. Hydrogens may be implicit."""
    work = Chem.Mol(mol)
    out = []
    for si in Chem.FindPotentialStereo(work, cleanIt=True, flagPossible=True):
        if si.specified != Chem.StereoSpecified.Unspecified:
            continue
        if si.type == Chem.StereoType.Atom_Tetrahedral:
            a = work.GetAtomWithIdx(int(si.centeredOn))
            out.append({"kind": "atom", "atoms": [a.GetIdx()], "label": f"{a.GetSymbol()}{a.GetIdx() + 1}",
                        "ring": bool(a.IsInRing())})
        elif si.type == Chem.StereoType.Bond_Double:
            b = work.GetBondWithIdx(int(si.centeredOn))
            i, j = b.GetBeginAtom(), b.GetEndAtom()
            out.append({"kind": "bond", "atoms": [i.GetIdx(), j.GetIdx()], "ring": bool(b.IsInRing()),
                        "label": f"{i.GetSymbol()}{i.GetIdx() + 1}={j.GetSymbol()}{j.GetIdx() + 1}"})
    return out


def _stereoisomers(mol: Chem.Mol, limit: int = 64) -> list[Chem.Mol]:
    """The stereoisomers of ``mol`` (its open centres filled every way, the written ones kept), atoms in ``mol``'s
    order, sorted by their isomeric SMILES."""
    try:
        from rdkit.Chem import rdEnumerateStereoisomers as ES

        opts = ES.StereoEnumerationOptions()
        opts.unique, opts.onlyUnassigned, opts.maxIsomers = True, True, int(limit)
        en, out = ES.StereoisomerEnumerator(mol, opts), []
        while len(out) < limit:
            iso = en.next()
            if iso is None:
                break
            out.append(iso)
    except ImportError:                       # RDKit before 2025.03
        from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions

        out = list(EnumerateStereoisomers(mol, options=StereoEnumerationOptions(unique=True, onlyUnassigned=True,
                                                                                maxIsomers=int(limit))))
    return sorted(out, key=lambda m: Chem.MolToSmiles(m))


def _mirror_smiles(mol: Chem.Mol) -> str:
    c = Chem.Mol(mol)
    for a in c.GetAtoms():
        a.InvertChirality()
    return Chem.MolToSmiles(c)


def smiles_from_3d(mol: Chem.Mol, conf_id: int = -1) -> str:
    """The isomeric SMILES of the structure as its coordinates have it (hydrogens removed)."""
    m3 = Chem.Mol(mol)
    Chem.AssignStereochemistryFrom3D(m3, confId=conf_id, replaceExistingTags=True)
    return Chem.MolToSmiles(Chem.RemoveHs(m3))


def choose_stereoisomer(mol: Chem.Mol) -> tuple[Chem.Mol, dict]:
    """(``mol`` with every stereocentre set, the record) for a molecule without hydrogens added (STEREO-1).

    Nothing open: ``mol`` itself and ``{"open": []}``. Otherwise one isomer, by a rule that does not use the run's
    seed: mirror images count as one (they are the same liquid in these force fields, and the first of a pair in
    SMILES order is built); of the distinct ones the lowest MMFF94s energy from QuantaBench's conformer search at a
    fixed seed wins (``STEREO_SEED``; ties within ``STEREO_TIE_KCAL`` and more than ``STEREO_MAX_SEARCHED`` isomers go
    by SMILES order). The energies are MMFF94s': they say which isomer is built, not which one is in the bottle."""
    found = open_stereo(mol)
    if not found:
        return mol, {"open": []}
    isomers = _stereoisomers(mol)
    classes: dict[str, Chem.Mol] = {}
    for iso in isomers:
        smi = Chem.MolToSmiles(iso)
        key = min(smi, _mirror_smiles(iso))
        classes.setdefault(key, iso)
    reps = sorted(classes.values(), key=lambda m: Chem.MolToSmiles(m))
    rec: dict = {"open": found, "isomers": len(isomers), "distinct": len(reps)}
    if len(reps) == 1:
        rec["rule"] = "only mirror images are open: the first in SMILES order"
        return reps[0], rec
    if len(reps) > STEREO_MAX_SEARCHED:
        rec["rule"] = (f"{len(reps)} isomers, too many to compare ({STEREO_MAX_SEARCHED} at most): the first in "
                       "SMILES order")
        rec["candidates"] = [{"smiles": Chem.MolToSmiles(m)} for m in reps[:STEREO_MAX_SEARCHED]]
        return reps[0], rec
    from ..chem import conformers

    rows = []
    for iso in reps:
        cs = conformers.generate(Chem.AddHs(iso), max_conformers=30, seed=STEREO_SEED, timeout_s=0)
        rows.append((float(cs.energies_kcal[0]), Chem.MolToSmiles(iso), iso))
    low = min(r[0] for r in rows)
    best = min((r for r in rows if r[0] - low <= STEREO_TIE_KCAL), key=lambda r: r[1])
    rec["rule"] = (f"the lowest MMFF94s energy of the {len(reps)} isomers (QuantaBench's conformer search, seed "
                   f"{STEREO_SEED}, the same for every build)")
    rec["candidates"] = [{"smiles": smi, "mmff94s_kcal": round(e - low, 3)} for e, smi, _m in rows]
    return best[2], rec


def stereo_record(smiles: str, mol: Chem.Mol) -> dict:
    """What ``TypedMolecule.stereo`` holds for ``mol`` (explicit H, one conformer) built from ``smiles``:
    ``prepare_molecule``'s record when the molecule came from it, else what the SMILES leaves open; and always
    ``built_smiles``, the isomeric SMILES of the coordinates that were built."""
    import json

    rec: dict = {}
    if mol.HasProp(STEREO_PROP):
        rec = json.loads(mol.GetProp(STEREO_PROP))
    else:
        ref = Chem.MolFromSmiles(smiles) if smiles else None
        rec = {"open": open_stereo(ref) if ref is not None else []}
        if rec["open"]:
            rec["rule"] = "the coordinates that were given"
    try:
        rec["built_smiles"] = smiles_from_3d(mol)
    except Exception:  # noqa: BLE001 - a record, never a reason to refuse the molecule
        rec["built_smiles"] = ""
    return rec


def stereo_text(stereo: dict) -> str:
    """One sentence on the open stereo and the isomer built; "" when the SMILES leaves nothing open."""
    found = (stereo or {}).get("open") or []
    if not found:
        return ""
    labels = ", ".join(f["label"] for f in found)
    ring = any(f.get("ring") for f in found)
    what = "stereocentre" + ("s" if len(found) != 1 else "")
    s = (f"the SMILES leaves {len(found)} {what} open ({labels}{'; in a ring: cis or trans' if ring else ''}). "
         f"Built: {stereo.get('built_smiles') or 'one isomer'}")
    if stereo.get("rule"):
        s += f", chosen by {stereo['rule']}"
    cands = [c for c in stereo.get("candidates") or [] if "mmff94s_kcal" in c]
    if cands:
        s += " (" + "; ".join(f"{c['smiles']} +{c['mmff94s_kcal']:.2f} kcal/mol" for c in cands) + ")"
    if int(stereo.get("distinct") or 1) > 1:
        s += (". The isomers are different liquids: write the stereo in the SMILES (@, @@, / and \\) to build the "
              "one you mean; a mixture of isomers is not built")
    else:
        s += ". Only mirror images are open, which are the same liquid here"
    return s


def prepare_molecule(smiles: str, seed: int = 42) -> Chem.Mol:
    """The molecule of ``smiles`` with explicit hydrogens and its lowest MMFF94s conformer (QuantaBench's own
    conformer search, ``chem.conformers``: ETKDGv3 + MMFF94s, up to 30 conformers). No protonation step: a
    pure liquid is the neutral molecule as written.

    Stereo the SMILES leaves open is set first (``choose_stereoisomer``, STEREO-1), by a rule without the seed, so
    every build of one SMILES is the same isomer; the record travels in the molecule's ``_QB_stereo`` property
    (``stereo_record`` reads it into ``TypedMolecule.stereo``)."""
    import json

    from ..chem import conformers

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ForceFieldError(f"cannot parse SMILES {smiles!r}")
    if len(Chem.GetMolFrags(mol)) != 1:
        raise ForceFieldError("one molecule per liquid: the SMILES has several fragments")
    mol, stereo = choose_stereoisomer(mol)
    mol = Chem.AddHs(mol)
    cs = conformers.generate(mol, max_conformers=30, seed=seed, timeout_s=0)
    best = cs.mol.GetConformer(cs.conf_ids[0])
    out = Chem.Mol(cs.mol)
    out.RemoveAllConformers()
    out.AddConformer(Chem.Conformer(best), assignId=True)
    out.SetProp(STEREO_PROP, json.dumps(stereo))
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
def _ether_record(tm: TypedMolecule, ether: str, chosen: bool = False) -> None:
    """Record the perfluoroether torsion set where the molecule has such torsions, and say what it means (FF-1g). ``chosen``: named by
    the command, an overrides file or a campaign, not the molecule's default."""
    n = sum(1 for d in tm.dihedrals if _refittable(d[4]))
    if not n:
        return
    tm.options["ether_torsions"] = ether
    tm.options["ether_dihedrals"] = n
    how = ("given by name" if chosen else "the default for a perfluoroether" if ether == PF.PFE_TORSIONS_DEFAULT else
           "the default for this molecule: the refit is the default only where OPLS-AA/PF types a molecule of carbon, fluorine and ether O alone")
    if ether == "refit2026":
        tm.label += "; perfluoroether torsions refitted to quantum chemistry (FF-1g, refit2026)"
        tm.notes.append(f"perfluoroether torsions: refit2026 ({how}), {PF.PFE_TORSION_SETS[ether]}; {n} dihedrals per molecule "
                        "(--ether-torsions black2017 for the published ones)")
        left = sorted({d[4] for d in tm.dihedrals if d[4].startswith("pfe ") and "OS" in d[4].removeprefix("pfe ").split("-")})
        if left:
            tm.notes.append(f"perfluoroether torsions not refitted, still Black et al. 2017's: {', '.join(x.removeprefix('pfe ') for x in left)}; no scan "
                            "tested them together with the refitted ones, so check this molecule's conformers first")
    else:
        tm.notes.append(f"perfluoroether torsions: black2017 ({how}), {PF.PFE_TORSION_SETS[ether]}; {n} dihedrals per molecule "
                        "(--ether-torsions refit2026 for the refit; docs/FORCEFIELDS.md)")


PFE_REFIT_LABELS = {"-".join(k) for k in PF.PFE_REFIT}
REFIT_HINT = (". This molecule has the refitted perfluoroether torsions, the default since 2026-12-28; values made for the published ones need "
              "--ether-torsions black2017")


def _refittable(label: str) -> bool:
    """Whether a dihedral label is one of the refitted torsions, in either set ("pfe ...", "pfe-refit ..."; " ~": by analogy, oplsaa-any)."""
    head, _, classes = str(label).removesuffix(" ~").partition(" ")
    return head in ("pfe", "pfe-refit") and classes in PFE_REFIT_LABELS


def recorded_ether_torsions(molecule: Mapping | TypedMolecule) -> str:
    """The perfluoroether torsion set of a typed or stored molecule (``liquid_setup.json``'s ``molecule``): the one it records, the
    published one for a molecule typed before the refit existed, "" for one without such torsions. What a run was built with does
    not follow the default."""
    d = molecule if isinstance(molecule, Mapping) else vars(molecule)
    if got := str((d.get("options") or {}).get("ether_torsions") or ""):
        return got
    return PF.PFE_TORSIONS_PUBLISHED if any(_refittable(k) for k in d.get("dihedral_types") or {}) else ""


def ether_suffix(molecule: Mapping) -> str:
    """" with refit2026 ether torsions": the set of a stored molecule, to put behind the name of its force field. A perfluoroether's
    is always said, because the same command has given either set; "" for a molecule that has its usual, published ones or none."""
    ether = recorded_ether_torsions(molecule)
    usual = PF.PFE_TORSIONS_PUBLISHED == PF.default_pfe_torsions(molecule.get("atom_types") or ())
    return "" if not ether or (usual and ether == PF.PFE_TORSIONS_PUBLISHED) else f" with {ether} ether torsions"


def ligpargen_suffix(molecule: Mapping) -> str:
    """What sets one LigParGen model of a stored molecule apart from another (``md compare`` takes runs with the same short label
    for repeats): " with W&J's Lennard-Jones", " with averaged charges" or both; "" for LigParGen's values as they are and for every
    other force field."""
    o = molecule.get("options") or {}
    lpg = o.get("ligpargen") or {}
    own = [x for x, there in (("W&J's Lennard-Jones", lpg and o.get("wj_lj")), ("averaged charges", lpg.get("charges_averaged"))) if there]
    return " with " + " and ".join(own) if own else ""


def short_label(molecule: Mapping) -> str:
    """The force field of a stored molecule in a few words, for a list of runs: "OPLS-AA/PF", or for a perfluoroether "OPLS-AA/PF
    with refit2026 ether torsions" (``ether_suffix``, ``ligpargen_suffix``)."""
    lpg = (molecule.get("options") or {}).get("ligpargen")
    if lpg:                                                 # its label names BOSS and the charges too
        return f"OPLS-AA from LigParGen {lpg.get('version', '')}".strip() + ligpargen_suffix(molecule)
    return str(molecule.get("label") or "").split(" (")[0].split(":")[0].strip() + ether_suffix(molecule)


def ether_beside(overrides: Mapping | None, smiles: str, other: str) -> str | None:
    """The torsion set for a second liquid in the box of ``smiles`` (a solvent, an oil): the one ``overrides`` names, when ``other`` is
    the same molecule, so that one box never has it with both sets. None (its own default) for any other molecule."""
    from .own_runs import _key

    ether = (overrides or {}).get("ether_torsions") or None
    return ether if ether and _key(smiles) and _key(smiles) == _key(other) else None


def type_oplsaa_pf(mol: Chem.Mol, name: str = "", smiles: str = "", fccf: str = O.FCCF_DEFAULT,
                   ether_torsions: str | None = None) -> TypedMolecule:
    """OPLS-AA/PF typing of ``mol`` (explicit H, one conformer; an ion is allowed here, a liquid slab refuses it).
    ``fccf``: the F-C-C-F torsion option (``md.oplsaa.FCCF_TORSIONS``). ``ether_torsions``: the torsions beside a
    perfluoroether O, ``md.oplsaa_pf.PFE_TORSION_SETS`` (None: the molecule's default, ``PF.default_pfe_torsions``)."""
    O.check_fccf(fccf)
    try:
        PF.check_pfe_torsions(ether_torsions)
    except ValueError as exc:
        raise ForceFieldError(str(exc)) from exc
    try:
        asg = PF.assign(mol)
        tier, recipe = PF.recipe_of(asg)
    except PF.PFTypingError as exc:
        raise ForceFieldError(f"OPLS-AA/PF: {exc}") from exc
    ether = PF.check_pfe_torsions(ether_torsions, asg.types)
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
            t = PF.dihedral_parameters(types[i], types[j], types[k], types[m], fccf=fccf, ether=ether)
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
    _ether_record(tm, ether, chosen=ether_torsions is not None)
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
    "oplsaa-any": Backend("oplsaa-any", "OPLS-AA/any: oplsaa-pf where it types, else published OPLS-AA types with labelled "
                                        "fallbacks and computed charges; graded (FF-PIPE), in process", False),
    "openff": Backend("openff", f"OpenFF Sage ({DEFAULT_OPENFF}) + AM1-BCC, through OpenFF Interchange (conda env)", True),
    "gaff2": Backend("gaff2", "GAFF2 + AM1-BCC through AmberTools antechamber/parmchk2/tleap and ParmEd (conda env)", True),
    LIGPARGEN_FF: Backend(LIGPARGEN_FF, "LigParGen's values, for comparison: OPLS-AA + 1.14*CM1A-LBCC charges from your own "
                                        "LigParGen 3 (BOSS); not validated for fluorinated liquids (FF-2)", True),
    LIGPARGEN_WJ_FF: Backend(LIGPARGEN_WJ_FF, "the same with Watkins-Jorgensen 2001's Lennard-Jones on the perfluoroalkyl C "
                                              "and F (as oplsaa-pf types them), for comparison; not validated for "
                                              "fluorinated liquids", True),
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
    return (py is not None), (py or "AmberTools not found (docs/ENGINES.md says how to add it)")


def _refusal_reason(exc: Exception) -> str:
    """``oplsaa``'s refusal without its "Try --ff ..." advice (the switch is the advice taken)."""
    return str(exc).split(" Try --ff", 1)[0].rstrip(".") + "."


def type_molecule(smiles: str, name: str = "", ff: str | None = None, *, mol: Chem.Mol | None = None, seed: int = 42,
                  offxml: str = DEFAULT_OPENFF, overrides: dict | None = None,
                  fccf_torsion: str = O.FCCF_DEFAULT, ions: bool = False, charges: str = "auto",
                  ether_torsions: str | None = None, ligpargen_charges: str = "raw") -> TypedMolecule:
    """Type ``smiles`` (or ``mol``: explicit H and one conformer, atom order kept) with force field ``ff``.

    ``ff=None`` is the default, ``oplsaa``, and switches to ``oplsaa-pf`` when ``oplsaa`` refuses a molecule
    ``oplsaa-pf`` types (with a note; ``TypedMolecule.ff_choice`` records it). An explicit ``ff="oplsaa"`` refuses.
    ``fccf_torsion``: the F-C-C-F torsion of the OPLS backends, ``gromacs`` (default) or ``wj2001``. ``ions``: a charged
    molecule may pass (``md.water_slab``, which adds the counter-ions); a pure liquid of ions is refused.
    ``ether_torsions``: the torsions beside a perfluoroether O (``oplsaa-pf``, ``oplsaa-any``), ``black2017`` or ``refit2026``
    (None: the set ``overrides`` names, else the refit for a perfluoroether and the published set for any other molecule:
    ``md.oplsaa_pf.default_pfe_torsions``).
    ``charges``: for ``oplsaa-any`` only, where its charges come from
    (``md.ff_any.CHARGE_CHOICES``). ``ligpargen_charges``: for the LigParGen force fields only: ``raw`` (default, LigParGen's
    charges as it gives them) or ``symmetric`` (averaged over symmetry-equivalent atoms)."""
    if ligpargen_charges not in ("raw", "symmetric"):
        raise ForceFieldError(f"LigParGen charges {ligpargen_charges!r}: choose raw or symmetric")
    if ligpargen_charges != "raw" and ff not in LIGPARGEN_FFS:
        raise ForceFieldError(f"the LigParGen charge option is for --ff {' or '.join(LIGPARGEN_FFS)}, not "
                              f"{ff or 'the default'}")
    if charges != "auto" and ff != "oplsaa-any":
        raise ForceFieldError("the charges option is for --ff oplsaa-any (the other force fields have their own charges)")
    if ether_torsions is None and overrides:
        ether_torsions = overrides.get("ether_torsions") or None            # the next run of a fit: the set the fit began with
    if ether_torsions is not None and ether_torsions not in PF.PFE_TORSION_SETS:
        raise ForceFieldError(f"perfluoroether torsions {ether_torsions!r}: choose {' or '.join(PF.PFE_TORSION_SETS)}")
    if ff is not None and ff not in ETHER_BACKENDS and ether_torsions is not None:
        raise ForceFieldError(f"the perfluoroether torsion option is for {' and '.join(ETHER_BACKENDS)}, not {ff}")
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
    if Chem.GetFormalCharge(mol) != 0 and not ions:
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
                tm = type_oplsaa_pf(mol, name, smiles, fccf_torsion, ether_torsions)
            except ForceFieldError as exc2:
                raise ForceFieldError(f"the default force field refuses this molecule. {DEFAULT_FF}: {why} "
                                      f"{FALLBACK_FF}, tried next: {str(exc2).removeprefix('OPLS-AA/PF: ')}. Try --ff "
                                      "oplsaa-any (any organic molecule; stand-ins are marked and graded), or to compare --ff "
                                      f"openff, --ff gaff2 or --ff {LIGPARGEN_FF}") from exc2
            choice = {"requested": "default", "default": DEFAULT_FF, "used": FALLBACK_FF, "automatic": True,
                      "reason": f"{DEFAULT_FF} refused it: {why}", "strict": STRICT_NOTE}
            tm.notes.insert(0, f"force field: {FALLBACK_FF} chosen automatically because the default {DEFAULT_FF} "
                               f"refused this molecule ({why}); {STRICT_NOTE}")
    elif ff == "oplsaa":
        tm = _type_oplsaa(mol, name, smiles, fccf_torsion)
        choice = {"requested": ff, "used": ff, "automatic": False, "reason": "chosen explicitly"}
    elif ff == "oplsaa-pf":
        tm = type_oplsaa_pf(mol, name, smiles, fccf_torsion, ether_torsions)
        choice = {"requested": ff, "used": ff, "automatic": False, "reason": "chosen explicitly"}
    elif ff == "oplsaa-any":
        from . import ff_any, ff_table

        try:
            tm = ff_any.type_any(mol, name, smiles, fccf=fccf_torsion, charges=charges, ether=ether_torsions)
        except ff_table.TableError as exc:
            raise ForceFieldError(str(exc)) from exc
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
    tm.stereo = stereo_record(smiles, mol)          # STEREO-1: what the SMILES left open, and the isomer built
    if overrides:
        tm.apply_overrides(overrides)
    tm.check()
    return tm


def ether_lines(tm: TypedMolecule) -> list[str]:
    """Which torsions a molecule with a perfluoroether O has; empty for any other."""
    e = tm.options.get("ether_torsions")
    return [f"Perfluoroether torsions: {e}, {PF.PFE_TORSION_SETS.get(e, '')}; {tm.options.get('ether_dihedrals', 0)} dihedrals per molecule "
            "(--ether-torsions black2017|refit2026)."] if e else []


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
    out += ether_lines(tm) + RT.lines(tm)
    if tm.forcefield == "oplsaa-any":            # FF-PIPE: the grade goes wherever the force field is named
        from . import ff_any

        out += ff_any.grade_lines(tm)
    if (tm.options or {}).get("ligpargen"):       # where the parameters came from, and what they are for
        from . import ligpargen as LPG

        out += LPG.comparison_lines(tm)
    return out


def run_label(meta: dict) -> str:
    """The force field of a run folder in words, for the reports of its results (``meta``: its ``liquid_setup.json``): its molecule's
    label and, in a mixture, that of every other component with graded parameters (``oplsaa-any``), so that no grade is left out."""
    main = meta.get("molecule") or {}
    out = [str(main.get("label") or "")]
    for c in meta.get("components") or []:
        m = c.get("molecule") or {}
        if m.get("forcefield") == "oplsaa-any" and m.get("smiles") != main.get("smiles"):
            out.append(f"{m.get('name') or c.get('name')}: {m.get('label', '')}")
    return "; ".join(x for x in out if x)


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
          f"fields: --fccf-torsion gromacs (default) | wj2001. Option of {' and '.join(ETHER_BACKENDS)}: --ether-torsions "
          f"{PF.PFE_TORSIONS_DEFAULT} (default for a perfluoroether) | {PF.PFE_TORSIONS_PUBLISHED} (default for any other molecule). "
          "oplsaa-any is never chosen automatically: it may use fallback parameters, and says so in a grade. "
          f"{LIGPARGEN_FF} (LigParGen's values) and {LIGPARGEN_WJ_FF} (a mix made here from them) are used only when asked for: "
          "they are for comparison, not validated for fluorinated liquids.", file=file)
