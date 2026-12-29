"""Partial charges computed by QuantaBench itself, for the ``oplsaa-any`` force field (FF-PIPE, ``md.ff_any``).

Schemes (``METHODS``; ``parse_scheme`` reads ``cm5``, ``cm5x1.2``, ``gfn2``, ``mmff``):

``cm5``
    CM5 charges as xtb prints them for GFN1-xTB (its "Mulliken/CM5 charges" table), at the GFN1-xTB optimized geometry
    of one conformer, times a scale: ``CM5_XTB_SCALE`` for a neutral molecule, 1 for an ion. ``cm5x<number>`` sets
    another scale.

    Why not 1.2: CM5 (Marenich, Jerome, Cramer, Truhlar, J. Chem. Theory Comput. 2012, 8, 527, doi:10.1021/ct200866d)
    is a correction on top of a Hirshfeld population analysis, and the factor 1.2 for neutral molecules with OPLS-AA's
    Lennard-Jones parameters (Vilseck, Tirado-Rives, Jorgensen, J. Chem. Theory Comput. 2014, 10, 2802,
    doi:10.1021/ct500016d; Dodda, Vilseck, Cutrona, Jorgensen, J. Chem. Theory Comput. 2015, 11, 4273,
    doi:10.1021/acs.jctc.5b00414) belongs to CM5 from a density-functional Hirshfeld analysis. No program QuantaBench
    runs gives Hirshfeld charges. xtb's GFN1 "CM5" adds the same correction to GFN1's Mulliken populations, and
    comes out much larger: against OPLS-AA's own published charges on twelve liquids the best single scale is 0.65,
    not 1.2 (``scripts/check_charge_scale.py``; docs/FORCEFIELDS.md has the table). ``CM5_XTB_SCALE`` is that fitted
    0.65. It is a calibration to OPLS-AA's charge level, not a published scheme, and no liquid has been run with it.
``gfn2``
    GFN2-xTB's Mulliken charges, unscaled, at the GFN2-xTB geometry. In the same comparison they sit at OPLS-AA's level
    without a scale, but give some molecules' dipoles badly. Offered for comparison.
``mmff``
    MMFF94's bond-increment charges from RDKit, unscaled. No quantum chemistry: the scheme used when xtb is not
    installed (and in tests). A stand-in, never a recommendation.

Every scheme is followed by the same two steps: atoms that are equivalent by the molecule's connections (RDKit's
canonical ranks without tie breaking, on elements and bonds only, so resonance forms do not matter) get the mean of
their charges, and what the sum then misses of the formal charge (rounding) is spread evenly.
"""

from __future__ import annotations

import re
import tempfile
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from rdkit import Chem


class ChargeError(ValueError):
    """The charges could not be computed."""


#: the scale of xtb's GFN1 CM5 charges for a neutral molecule: the least-squares fit to OPLS-AA's published charges on the
#: twelve liquids of scripts/check_charge_scale.py (2026-12-25: 0.65, rms 0.045 e over 194 atoms)
CM5_XTB_SCALE = 0.65
#: the scale the papers give for CM5 from a DFT Hirshfeld analysis (not what xtb prints)
CM5_PAPER_SCALE = 1.2
METHODS = {"cm5": f"{CM5_XTB_SCALE:g} x CM5 from GFN1-xTB (xtb); cm5x<number> for another scale",
           "gfn2": "GFN2-xTB Mulliken charges (xtb), unscaled", "mmff": "MMFF94 bond-increment charges (RDKit)"}
_SCHEME = re.compile(r"^cm5x(\d+(?:\.\d+)?)$")


def parse_scheme(text: str) -> tuple[str, float | None]:
    """(method, scale or None) of a scheme as the command line writes it: ``cm5``, ``cm5x1.2``, ``gfn2``, ``mmff``."""
    m = _SCHEME.match(text or "")
    if m:
        scale = float(m.group(1))
        if not 0.1 <= scale <= 2.0:
            raise ChargeError(f"charge scheme {text!r}: a scale between 0.1 and 2")
        return "cm5", scale
    if text in METHODS:
        return text, None
    raise ChargeError(f"unknown charge scheme {text!r} (choose from {', '.join(METHODS)}, or cm5x<number>)")
REFERENCES = {
    "marenich2012": "Marenich, Jerome, Cramer, Truhlar. Charge Model 5: an extension of Hirshfeld population analysis for the "
                    "accurate description of molecular interactions in gaseous and condensed phases. J. Chem. Theory Comput. "
                    "2012, 8, 527-541. doi:10.1021/ct200866d",
    "vilseck2014": "Vilseck, Tirado-Rives, Jorgensen. Evaluation of CM5 charges for condensed-phase modeling. J. Chem. Theory "
                   "Comput. 2014, 10, 2802-2812. doi:10.1021/ct500016d",
    "dodda2015": "Dodda, Vilseck, Cutrona, Jorgensen. Evaluation of CM5 charges for nonaqueous condensed-phase modeling. "
                 "J. Chem. Theory Comput. 2015, 11, 4273-4282. doi:10.1021/acs.jctc.5b00414",
}
_CM5_HEAD = re.compile(r"Mulliken/CM5 charges")
_CM5_ROW = re.compile(r"^\s*(\d+)([A-Za-z]{1,2})\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)")


@dataclass
class Charges:
    charges: np.ndarray                 # e, per atom, symmetrized, summing to the formal charge
    method: str                         # key of METHODS
    label: str                          # the scheme in words, with what was run
    positions: np.ndarray | None = None  # Å: the geometry the charges belong to (cm5, gfn2: xtb's optimized one)
    geometry: str = ""                   # the level of ``positions``
    notes: list[str] = field(default_factory=list)
    references: list[str] = field(default_factory=list)


def symmetry_classes(mol: Chem.Mol) -> list[int]:
    """One number per atom, equal for atoms that the pattern of connections cannot tell apart (the three H of a methyl group,
    the two CF3 of a symmetric chain, the O atoms of a sulfonate)."""
    g = Chem.RWMol()
    for a in mol.GetAtoms():                 # elements and connections only: the two O of a carboxylate or a nitro group, and the
        x = Chem.Atom(a.GetAtomicNum())      # three of a sulfonate, are equivalent however the SMILES writes their bonds and charges
        x.SetNoImplicit(True)
        g.AddAtom(x)
    for b in mol.GetBonds():
        g.AddBond(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), Chem.BondType.SINGLE)
    return [int(r) for r in Chem.CanonicalRankAtoms(g.GetMol(), breakTies=False)]


def symmetrize(q, classes, formal_charge: int = 0) -> np.ndarray:
    """``q`` averaged over each symmetry class, then shifted evenly so that it sums to ``formal_charge`` exactly."""
    q = np.array(q, dtype=float)
    cls = np.asarray(classes)
    out = q.copy()
    for c in np.unique(cls):
        hit = cls == c
        out[hit] = q[hit].mean()
    out += (formal_charge - out.sum()) / len(out)
    return out


def xtb_available() -> tuple[bool, str]:
    from ..chem import eng_xtb

    return eng_xtb.available()


def parse_cm5(text: str, n_atoms: int) -> np.ndarray:
    """The CM5 column of the last "Mulliken/CM5 charges" table of an xtb GFN1 log."""
    lines = text.splitlines()
    starts = [i for i, ln in enumerate(lines) if _CM5_HEAD.search(ln)]
    if not starts:
        raise ChargeError("xtb printed no CM5 charges (they come with GFN1-xTB only)")
    q = []
    for ln in lines[starts[-1] + 1:]:
        m = _CM5_ROW.match(ln)
        if not m:
            if q:
                break
            continue
        q.append(float(m.group(4)))
    if len(q) != n_atoms:
        raise ChargeError(f"xtb's CM5 table has {len(q)} rows for {n_atoms} atoms")
    return np.array(q)


def xtb_charges(mol: Chem.Mol, gfn: int = 1, optimize: bool = True, timeout: float = 3600.0
                ) -> tuple[np.ndarray, np.ndarray | None, np.ndarray, str]:
    """(Mulliken charges, CM5 charges or None, geometry Å, xtb version) from one GFNn-xTB run of ``mol``'s conformer. CM5 comes
    with GFN1 only."""
    from ..chem import eng_xtb, external

    ok, why = eng_xtb.available()
    if not ok:
        raise ChargeError(f"these charges need xtb: {why}")
    program = external.require_program("xtb")
    numbers = [a.GetAtomicNum() for a in mol.GetAtoms()]
    pos = np.asarray(mol.GetConformer().GetPositions(), dtype=float)
    with tempfile.TemporaryDirectory(prefix="qb_q_", dir=str(external.scratch_root())) as tmp:
        folder = Path(tmp)
        eng_xtb.write_xyz(folder / "in.xyz", numbers, pos, "QuantaBench charges")
        cmd = [*program.command(), "in.xyz", "--gfn", str(int(gfn)), "--chrg", str(Chem.GetFormalCharge(mol)), "--uhf", "0"]
        if optimize:
            cmd += ["--opt", "normal"]
        try:
            run = external.run_program(cmd, folder, threads=1, env=external.program_env(1, via_wsl=program.via_wsl),
                                       timeout=timeout, log_name="xtb.log", check=False)
        except external.ExternalProgramError as exc:
            raise ChargeError(f"xtb failed: {exc}") from exc
        text = run.text()
        if run.returncode != 0:
            raise ChargeError(f"xtb failed (GFN{gfn}-xTB): " + " | ".join(text.strip().splitlines()[-5:]))
        cm5 = parse_cm5(text, len(numbers)) if gfn == 1 else None
        try:
            mull = np.array([float(x) for x in (folder / "charges").read_text(encoding="utf-8").split()])
        except (OSError, ValueError) as exc:
            raise ChargeError(f"xtb wrote no charges file: {exc}") from exc
        if len(mull) != len(numbers):
            raise ChargeError(f"xtb's charges file has {len(mull)} values for {len(numbers)} atoms")
        opt = folder / "xtbopt.xyz"
        if optimize and opt.is_file():
            frames = eng_xtb.read_xyz_frames(opt.read_text(encoding="utf-8", errors="replace"))
            pos = np.asarray(frames[-1][1], dtype=float)
    return mull, cm5, pos, str(program.version or "")


def compute(mol: Chem.Mol, method: str = "cm5", *, scale: float | None = None, optimize: bool = True,
            timeout: float = 3600.0) -> Charges:
    """Charges of ``mol`` (explicit hydrogens, one conformer) by ``method`` (``parse_scheme``'s forms), symmetrized and summing to
    its formal charge. ``scale``: for ``cm5``, instead of ``CM5_XTB_SCALE`` (an ion is never scaled)."""
    method, parsed = parse_scheme(method)
    scale = parsed if parsed is not None else scale
    formal = Chem.GetFormalCharge(mol)
    classes = symmetry_classes(mol)
    notes, pos, refs = [], None, []
    how = f"one conformer{', optimized at the same level' if optimize else ''}"
    if method == "cm5":
        _mull, raw, pos, version = xtb_charges(mol, 1, optimize, timeout)
        used = 1.0 if formal != 0 else (CM5_XTB_SCALE if scale is None else float(scale))
        q = raw * used
        label = f"{used:g} x CM5 (GFN1-xTB, xtb {version}".rstrip() + f"; {how})"
        if formal != 0:
            notes.append("an ion: CM5 charges are not scaled")
        elif scale is None:
            notes.append(f"the scale {CM5_XTB_SCALE:g} matches xtb's GFN1 CM5 charges to OPLS-AA's published charges "
                         "(scripts/check_charge_scale.py); it is not the published 1.2, which belongs to CM5 from a DFT Hirshfeld analysis")
        notes.append("CM5 on GFN1-xTB's Mulliken populations: not validated on liquids")
        refs = [REFERENCES["marenich2012"], REFERENCES["vilseck2014"], REFERENCES["dodda2015"]]
    elif method == "gfn2":
        q, _none, pos, version = xtb_charges(mol, 2, optimize, timeout)
        label = f"GFN2-xTB Mulliken charges, unscaled (xtb {version}".rstrip() + f"; {how})"
        notes.append("GFN2-xTB Mulliken charges: not validated on liquids")
    else:
        from rdkit.Chem import rdForceFieldHelpers as FFH

        props = FFH.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94")
        if props is None:
            raise ChargeError("MMFF94 has no parameters for this molecule, so no MMFF charges")
        q = np.array([props.GetMMFFPartialCharge(i) for i in range(mol.GetNumAtoms())])
        label = "MMFF94 bond-increment charges (RDKit), unscaled"
        notes.append("MMFF94 charges are a stand-in (no quantum chemistry): install xtb for CM5 charges")
    sym = symmetrize(q, classes, formal)
    shift = float(np.max(np.abs(sym - q))) if len(q) else 0.0
    notes.append(f"charges averaged over {len(set(classes))} classes of equivalent atoms (largest change {shift:.3f} e) and "
                 f"summed to {formal:+d} exactly")
    level = {"cm5": "GFN1-xTB", "gfn2": "GFN2-xTB"}.get(method, "")
    return Charges(sym, method, label, pos if optimize else None, level if optimize else "", notes, refs)
