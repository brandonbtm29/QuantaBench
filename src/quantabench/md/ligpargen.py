"""FF-2: OPLS-AA from LigParGen (BOSS) with 1.14*CM1A-LBCC charges, as the ``ligpargen-cm1a-lbcc`` force field.

A comparison set: LigParGen's values beside QuantaBench's own force fields, used only when somebody asks for them and
never chosen automatically. They are LigParGen's output, not values validated for fluorinated liquids: check a density
or a heat of vaporization against a measured value before relying on them (``comparison_note``; every run says so).

LigParGen 3 is the Jorgensen group's OPLS-AA parameter generator as a desktop app (Windows, macOS, a Linux AppImage)
with BOSS inside and a command-line engine, ``ligpargen``. QuantaBench runs that program as the user's own (BOSS is
closed source and the Jorgensen group sets LigParGen's terms, so it is never bundled), once per molecule:

1. ``ligpargen batch in.csv -o out -j 1 -f lammps,openmm,gromacs`` with one row (name, the molecule's canonical
   SMILES, its charge, the charge model). A file, not ``-s SMILES`` on the command line: on Windows the command is
   a ``.cmd`` file, and cmd.exe would read ``%``, ``^`` or ``&`` in a SMILES.
2. ``out/MOL/MOL.lammps.lmp`` holds every parameter in LAMMPS ``real`` units and the styles QuantaBench writes
   (harmonic bonds and angles, ``opls`` dihedrals, ``cvff`` impropers; LigParGen checked its LAMMPS files against
   GROMACS and OpenMM); ``MOL.openmm.pdb`` the elements, atom names and bonds; ``MOL.gmx.itp`` the OPLS-AA atom
   type names (CT, CF, F, HC, ...) used for labels; ``MOL.log`` and ``MOL.z`` the charge model and its scale.
3. LigParGen numbers the atoms its own way, so its atoms are mapped onto QuantaBench's molecule by graph
   isomorphism (elements and bonds, hydrogens explicit; ``map_atoms``), never by index.
4. Atoms with the same element, type name and Lennard-Jones parameters share one LAMMPS atom type (LigParGen gives
   every atom its own: opls_800, opls_801, ...); the charges stay per atom, as LigParGen gives them. Atoms that are
   equivalent by symmetry can have slightly different ones, for example in the two halves of a chain (0.007 e at most
   in the test molecules); ``charges="symmetric"`` (``--ligpargen-charges symmetric``) averages them, off by default.

Charges: ``CM1A-LBCC`` (LigParGen's default, 1.14*CM1A-LBCC: AM1 CM1A charges scaled by 1.14 with localized
bond-charge corrections, fitted for neutral molecules); LigParGen refuses it for ions and offers ``CM1A`` instead,
which its output labels "CM1Ax1.00" (no 1.14 scale). The liquid builder takes neutral molecules only, so the
``ligpargen-cm1a-lbcc`` force field refuses ions; ``typed_molecule(..., cgen="CM1A")`` types one for later work.

Cache: one folder per result, ``<cache>/<InChIKey>/lpg<version>-boss<version>_<cgen>_q<charge>`` (QuantaBench's
per-machine cache folder, ``QUANTABENCH_CACHE_DIR``; ``QUANTABENCH_LIGPARGEN_CACHE`` points elsewhere, e.g. a folder
two computers share). It keeps LigParGen's files and ``record.json``. Without LigParGen on this computer, a cached
result is used (the newest version), with a note. A cached result whose graph does not match the molecule (a
tautomer under the same standard InChIKey) is skipped, and a new run is kept beside it.

Provenance (LigParGen's and BOSS's versions, the charge model, when LigParGen made the parameters, the cache entry)
goes into ``TypedMolecule.options["ligpargen"]``, so into liquid_setup.json, run.json, ff.params and README.txt.
LigParGen's own header line ("... generated with LigParGen 3.0.1 - Jorgensen Lab") goes with it: the cached files are
LigParGen's, unedited, and what QuantaBench writes from them repeats the line (``comparison_lines``).

``ligpargen-cm1a-lbcc-wjlj`` (``lj="wj2001"``): the same model, except that the perfluoroalkyl carbons and their
fluorines take the Lennard-Jones parameters OPLS-AA/PF (FF-1) gives them, Watkins & Jorgensen 2001's.
A comparison set too: it separates the effect of the Lennard-Jones from that of the charges and bonded terms. It is
QuantaBench's mix, no longer LigParGen's output as it stands, and every run says so (``comparison_note``).
LigParGen's atom types, masses, charges and bonded terms stay. ``wj_lj_atoms`` picks the atoms with FF-1's own
rules, atom by atom, so it also works on molecules FF-1 refuses as a whole:

* a carbon counts when it is sp3, neutral, has no H and at least one F, and each of its other neighbours is an sp3
  carbon or an O of one of these two kinds. It takes FF-1's type for it: opls_961-964 (CF3, CF2, CF, CF4) or, bonded to
  such an O, Black et al. 2017's pfpe_181/189/139/141, whose LJ are W&J's numbers. The two kinds, both in an open chain:

  - a perfluoroether's O, between two neutral sp3 carbons that have F and no H;
  - a hydrofluoroether's O. On one side it has a CH3, or a CH2 whose next carbon is sp3 and carries only C, H and O bonded to
    two carbons. On the other side it has a fluorinated carbon with no other O, whose remaining neighbours are F or
    perfluorinated carbons without an O;
* not counted, as FF-1 does not give them W&J's LJ either: a CF or CF2 with neither a perfluorinated carbon nor such an
  O beside it (an alkyl fluoride or a gem-difluoride in a hydrocarbon), a fluorinated carbon bonded to an aromatic, carbonyl or
  other sp2 carbon, or to N, S, Cl, Br or any other O (such as an ether O with CHF2, CH2CF3, isopropyl, allyl or benzyl on
  its other side, and the ether O of CH3OCF2CF2OCH3), a CF between two ether O, and a CF2 or CF3 bonded to a carbon that carries
  H and a heteroatom (the -CF2CH2OH and CF3CH2OH ends, where FF-1 uses the TFE / Silva et al. types; a CF there
  counts, as in FF-1);
* mixed carbons (CHF2, CH2F) never count, and their F keep LigParGen's LJ. A CF2 between a CHF2 and a perfluorinated
  carbon counts; one with neither a perfluorinated carbon nor such an O beside it (HCF2CF2CH2OH) does not;
* each F on a counted carbon takes W&J's F (opls_965, or Black et al.'s pfpe_965 with the same numbers).

BOSS gives perfluoroalkyl carbons W&J's LJ already (σ 3.50 Å, ε 0.066 kcal/mol), so in practice this changes the
fluorines (σ 2.90 -> 2.95 Å, ε 0.060 -> 0.053 kcal/mol) and a CF4 carbon (ε 0.066 -> 0.097). The ether O keeps
LigParGen's LJ. A molecule with none of these atoms gets LigParGen's values as they are, and is described so (``options["wj_lj"]``
is 0): the same model as ``ligpargen-cm1a-lbcc``.
"""

from __future__ import annotations

import csv
import datetime as _dt
import hashlib
import json
import os
import re
import shutil
import tempfile
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np
from rdkit import Chem

from .. import proctree
from .forcefield import ForceFieldError, LJType, TermType, TypedMolecule, _topology

FF_KEY = "ligpargen-cm1a-lbcc"
#: LigParGen's -cgen values -> what the charges are (CM1A for ions: its output says "CM1Ax1.00")
CHARGE_MODELS = {"CM1A-LBCC": "1.14*CM1A-LBCC", "CM1A": "CM1A (x1.00)"}
DEFAULT_CGEN = "CM1A-LBCC"
#: ``--ligpargen-charges``: LigParGen's charges as it gives them, or averaged over symmetry-equivalent atoms
CHARGE_OPTIONS = ("raw", "symmetric")
#: FF-2 with OPLS-AA/PF's Watkins & Jorgensen 2001 perfluoroalkyl Lennard-Jones (``typed_molecule(..., lj="wj2001")``)
WJ_FF_KEY = "ligpargen-cm1a-lbcc-wjlj"
#: the Lennard-Jones of the perfluoroalkyl C and F: LigParGen's (BOSS) or W&J's as OPLS-AA/PF types them
LJ_OPTIONS = {"boss": "LigParGen's (BOSS) for every atom",
              "wj2001": "Watkins & Jorgensen 2001's for the perfluoroalkyl C and F, as OPLS-AA/PF types them"}
#: the files kept from a run (the cache and the test fixtures); the LAMMPS data file and the PDB are required
FILES = ("lammps.lmp", "openmm.pdb", "gmx.itp", "log", "z")
STEM = "MOL"
TIMEOUT_S = 600.0
SITE = "https://jorgensenresearch.com/ligpargen/"
#: what these parameters are for, said wherever they are used (README.txt, ff.params, the CLI, the pre-flight check)
COMPARISON = ("LigParGen's values, for comparison. They are LigParGen's output and not validated for fluorinated "
              "liquids: check a density or a heat of vaporization against a measured value before relying on them.")
#: the same where QuantaBench changed some of them (``changes_here``)
CHANGED_COMPARISON = ("LigParGen's values with changes made in QuantaBench ({what}), for comparison. They are no longer "
                      "LigParGen's output as it stands, and they are not validated for fluorinated liquids: check a density "
                      "or a heat of vaporization against a measured value before relying on them.")
#: the four papers to cite with LigParGen's parameters: the server, the charges, BOSS, OPLS-AA
REFERENCES = [
    "Dodda, Cabeza de Vaca, Tirado-Rives, Jorgensen. LigParGen web server: an automatic OPLS-AA parameter generator "
    "for organic ligands. Nucleic Acids Res. 2017, 45, W331-W336. doi:10.1093/nar/gkx312",
    "Dodda, Vilseck, Tirado-Rives, Jorgensen. 1.14*CM1A-LBCC: localized bond-charge corrected CM1A charges for "
    "condensed-phase simulations. J. Phys. Chem. B 2017, 121, 3864-3870. doi:10.1021/acs.jpcb.7b00272",
    "Jorgensen, Tirado-Rives. Molecular modeling of organic and biomolecular systems using BOSS and MCPRO. "
    "J. Comput. Chem. 2005, 26, 1689-1700. doi:10.1002/jcc.20297",
    "Jorgensen, Maxwell, Tirado-Rives. Development and testing of the OPLS all-atom force field on conformational "
    "energetics and properties of organic liquids. J. Am. Chem. Soc. 1996, 118, 11225-11236. doi:10.1021/ja9621760",
]
#: atomic weights LigParGen writes (its Masses section) -> element, a cross-check of the PDB's element column
_MASS_ELEMENT = {1.008: "H", 12.011: "C", 14.007: "N", 15.999: "O", 18.998: "F", 28.086: "Si", 30.974: "P",
                 32.06: "S", 32.065: "S", 35.453: "Cl", 79.904: "Br", 126.904: "I"}


class LigParGenError(ForceFieldError):
    """LigParGen is missing, refused the molecule, or wrote something QuantaBench cannot read or map."""


def not_found_message() -> str:
    return ("LigParGen not found. Install LigParGen 3 from " + SITE + " (the Jorgensen group's terms apply). It looks "
            "in Settings > Engines (quantabench-cli settings --engine-path ligpargen=PATH), QUANTABENCH_LIGPARGEN, "
            "PATH, and inside the app: Windows ...\\LigParGen\\resources\\bin\\ligpargen.cmd (Program Files or "
            "AppData\\Local\\Programs), macOS /Applications/LigParGen.app/Contents/Resources/bin/ligpargen. On a Mac "
            "or Linux you can also put the command on PATH with the app's About -> Set up the ligpargen command "
            "(Linux: the AppImage needs it, or a two-line script that runs 'LigParGen-3.0.1.AppImage ligpargen \"$@\"')")


# ----------------------------------------------------------------------------------------------- the program
@dataclass(frozen=True)
class Program:
    path: str
    version: str          # LigParGen's, e.g. "3.0.1"
    boss: str             # BOSS's, e.g. "5.1"
    source: str           # where it was found (chem.external)

    def command(self) -> list[str]:
        return [self.path]


def find_program(refresh: bool = False) -> Program | None:
    """The local ``ligpargen`` command (``chem.external``: settings, ``QUANTABENCH_LIGPARGEN``, PATH, the app's own
    folder), with LigParGen's and BOSS's versions from ``ligpargen --version``; None if it is not installed."""
    from ..chem import external

    info = external.find_program("ligpargen", refresh=refresh)
    if info is None or info.via_wsl:
        return None
    lpg, boss = split_version(info.version)
    return Program(info.path, lpg, boss, info.source)


def split_version(text: str) -> tuple[str, str]:
    """'3.0.1 (BOSS 5.1)' (``chem.external``'s version string) or ``--version``'s whole line -> ('3.0.1', '5.1')."""
    m = re.search(r"(\d+\.\d+(?:\.\d+)?)", text or "")
    b = re.search(r"BOSS\s+(\d+(?:\.\d+)*)", text or "")
    return (m.group(1) if m else ""), (b.group(1) if b else "")


def run(smiles: str, charge: int, cgen: str, workdir: Path, program: Program, *,
        timeout: float = TIMEOUT_S) -> Path:
    """Run LigParGen on one molecule in ``workdir``; returns the folder with its files (``MOL.*``). Raises
    ``LigParGenError`` with LigParGen's own reason when it refuses the molecule."""
    workdir.mkdir(parents=True, exist_ok=True)
    with (workdir / "in.csv").open("w", newline="", encoding="ascii") as f:
        w = csv.writer(f)
        w.writerow(["name", "smiles", "charge", "cgen"])
        w.writerow([STEM, smiles, int(charge), cgen])
    cmd = [*program.command(), "batch", "in.csv", "-o", "out", "-j", "1", "-f", "lammps,openmm,gromacs"]
    cp = proctree.run_probe(cmd, timeout, cwd=workdir)         # ends BOSS too when the time is up, not only the command
    if cp.error:
        raise LigParGenError(f"LigParGen could not be started ({program.path}): {cp.error}")
    if cp.timed_out:
        raise LigParGenError(f"LigParGen did not finish within {timeout:g} s")
    (workdir / "ligpargen.out").write_text(cp.text, encoding="utf-8")
    why, done = "", False
    summary = workdir / "out" / "summary.json"
    if summary.is_file():
        try:
            rows = json.loads(summary.read_text(encoding="utf-8"))
            row = next((r for r in rows if r.get("name") == STEM), {})
            done = bool(row.get("ok"))
            if not done:
                why = str(row.get("why") or "no reason given")
        except (ValueError, AttributeError) as exc:
            why = f"unreadable summary.json ({exc})"
    folder = workdir / "out" / STEM
    wrote = (folder / f"{STEM}.lammps.lmp").is_file()
    if why or not wrote or (cp.returncode and not done):        # a file of a run that broke off may be incomplete
        tail = "\n".join((cp.stdout + "\n" + cp.stderr).strip().splitlines()[-8:])
        raise LigParGenError(f"LigParGen refused the molecule: {why}" if why else
                             f"LigParGen {'broke off' if wrote else 'wrote no LAMMPS file'} (exit {cp.returncode}):\n{tail}")
    return folder


# ---------------------------------------------------------------------------------------------- its files
@dataclass
class Output:
    """LigParGen's parameters for one molecule, in its own atom order (0-based indices, LAMMPS real units)."""

    elements: list[str]
    names: list[str]                       # LigParGen's atom names (C00, F0A, ...)
    symbols: list[str]                     # OPLS-AA type names from the .itp (CT, CF, F, ...); else the elements
    lpg_types: list[str]                   # LigParGen's per-atom types (opls_800, ...); else "1", "2", ...
    masses: list[float]
    charges: list[float]
    lj: list[tuple[float, float]]          # (epsilon kcal/mol, sigma Å) per atom
    coords: list[list[float]]              # Å, LigParGen's geometry
    bonds: list[tuple[int, int, list[float]]]                      # i, j, [K, r0]
    angles: list[tuple[int, int, int, list[float]]]                # i, j, k, [K, theta0]
    dihedrals: list[tuple[int, int, int, int, list[float]]]        # i, j, k, l, [K1, K2, K3, K4]
    impropers: list[tuple[int, int, int, int, list[float]]]        # i, j, k, l, [K, d, n] (cvff)
    version: str = ""                      # from the data file's first line
    cgen: str = ""                         # the log's CHARGE ALGORITHM USED
    charge_scale: str = ""                 # the .z's "AM1 CM1Lx1.14" -> "CM1L x1.14"
    net_charge: int = 0                    # the log's MOLECULE CHARGE USED
    optimizations: int = 0
    generated: str = ""                    # the log's first time stamp (LigParGen's local time)
    header: str = ""                       # the data file's first line, as LigParGen wrote it
    notes: list[str] = field(default_factory=list)

    @property
    def n_atoms(self) -> int:
        return len(self.elements)

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: dict) -> Output:
        d = dict(d)
        for key, k in (("bonds", 2), ("angles", 3), ("dihedrals", 4), ("impropers", 4)):
            d[key] = [(*map(int, t[:k]), [float(x) for x in t[k]]) for t in d.get(key, [])]
        d["lj"] = [tuple(map(float, x)) for x in d["lj"]]
        return cls(**d)


_SECTIONS = ("Masses", "Pair Coeffs", "Bond Coeffs", "Angle Coeffs", "Dihedral Coeffs", "Improper Coeffs", "Atoms",
             "Velocities", "Bonds", "Angles", "Dihedrals", "Impropers")
_COUNTS = re.compile(r"^\s*(\d+)\s+(atoms|bonds|angles|dihedrals|impropers|atom types|bond types|angle types|"
                     r"dihedral types|improper types)\s*$")


def parse_lammps_data(text: str) -> dict:
    """LigParGen's LAMMPS data file (atom_style full): header counts and every section as rows of numbers."""
    counts: dict[str, int] = {}
    sections: dict[str, list[list[float]]] = {}
    current = None
    lines = text.splitlines()
    version = ""
    m = re.search(r"LigParGen\s+(\d+(?:\.\d+)+)", lines[0] if lines else "")
    if m:
        version = m.group(1)
    for line in lines[1:]:
        s = line.split("#", 1)[0].strip()
        if not s:
            continue
        if s in _SECTIONS:                       # "Atoms # full": the comment is already cut
            current = s
            sections[current] = []
            continue
        if current is None:
            c = _COUNTS.match(s)
            if c:
                counts[c.group(2)] = int(c.group(1))
            continue
        try:
            sections[current].append([float(x) for x in s.split()])
        except ValueError as exc:
            raise LigParGenError(f"LAMMPS data file: cannot read {line!r} in {current}") from exc
    for key, sec in (("atoms", "Atoms"), ("bonds", "Bonds"), ("angles", "Angles"), ("dihedrals", "Dihedrals"),
                     ("impropers", "Impropers")):
        if len(sections.get(sec, [])) != counts.get(key, 0):
            raise LigParGenError(f"LAMMPS data file: {counts.get(key, 0)} {key} in the header, "
                                 f"{len(sections.get(sec, []))} listed")
    return {"version": version, "counts": counts, "sections": sections}


def parse_pdb(text: str) -> tuple[list[str], list[str], list[list[float]], set[tuple[int, int]]]:
    """(elements, atom names, coordinates, bonds) of LigParGen's PDB (0-based bonds from CONECT)."""
    elements, names, xyz, serial = [], [], [], {}
    bonds: set[tuple[int, int]] = set()
    for line in text.splitlines():
        if line.startswith(("ATOM", "HETATM")):
            serial[int(line[6:11])] = len(names)
            name = line[12:16].strip()
            el = line[76:78].strip() if len(line) >= 78 else ""
            if not el:
                el = re.sub(r"[^A-Za-z]", "", name)[:2]
            el = el[0].upper() + el[1:].lower()
            names.append(name)
            elements.append(el)
            xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
        elif line.startswith("CONECT"):
            ids = [int(x) for x in line[6:].split()]
            for j in ids[1:]:
                a, b = serial[ids[0]], serial[j]
                bonds.add((min(a, b), max(a, b)))
    return elements, names, xyz, bonds


def parse_itp_types(text: str) -> tuple[list[str], list[str]]:
    """(per-atom LigParGen type, per-atom OPLS-AA type name) from the GROMACS .itp's [atomtypes] and [atoms]."""
    section, symbol, per_atom = "", {}, []
    for line in text.splitlines():
        s = line.split(";", 1)[0].strip()
        if not s:
            continue
        m = re.match(r"^\[\s*(\w+)\s*\]$", s)
        if m:
            section = m.group(1)
            continue
        w = s.split()
        if section == "atomtypes" and len(w) >= 2:
            symbol[w[0]] = w[1]
        elif section == "atoms" and len(w) >= 5:
            per_atom.append(w[1])
    return per_atom, [symbol.get(t, "") for t in per_atom]


def parse_log(text: str) -> dict:
    out: dict = {}
    for key, pat, conv in (("cgen", r"CHARGE ALGORITHM USED:\s*(\S+)", str),
                           ("net_charge", r"MOLECULE CHARGE USED:\s*(-?\d+)", int),
                           ("optimizations", r"NUMBER OF OPTIMIZATIONS:\s*(\d+)", int),
                           ("generated", r"^(\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2})", str)):
        m = re.search(pat, text, re.M)
        if m:
            out[key] = conv(m.group(1))
    return out


def parse_z_scale(text: str) -> str:
    """The charge model BOSS used, from the .z's 'Final Non-Bonded Parameters for QM (AM1 CM1Lx1.14) Atoms': 'CM1L
    x1.14' (CM1L = CM1A-LBCC); '' when absent."""
    m = re.search(r"QM \(AM1\s+(CM1\w*)x([\d.]+)\)", text)
    return f"{m.group(1)} x{m.group(2)}" if m else ""


def header_line(text: str) -> str:
    """LigParGen's header, the first line of its LAMMPS data file ("LAMMPS data file generated with LigParGen 3.0.1 -
    Jorgensen Lab"); '' when the file does not name LigParGen there."""
    first = text.split("\n", 1)[0].strip()
    return first if "LigParGen" in first else ""


def _read(folder: Path, ext: str) -> str:
    p = folder / f"{STEM}.{ext}"
    return p.read_text(encoding="utf-8", errors="replace") if p.is_file() else ""


def read_output(folder: str | Path) -> Output:
    """Read LigParGen's files for ``MOL`` in ``folder`` (``FILES``; the LAMMPS data file and the PDB required)."""
    folder = Path(folder)
    lmp_text, pdb_text = _read(folder, "lammps.lmp"), _read(folder, "openmm.pdb")
    if not lmp_text or not pdb_text:
        raise LigParGenError(f"{folder}: {STEM}.lammps.lmp and {STEM}.openmm.pdb are needed")
    data = parse_lammps_data(lmp_text)
    sec = data["sections"]
    elements, names, xyz, pdb_bonds = parse_pdb(pdb_text)
    atoms = sorted(sec["Atoms"], key=lambda r: r[0])
    n = len(atoms)
    if n != len(elements) or [int(r[0]) for r in atoms] != list(range(1, n + 1)):
        raise LigParGenError(f"{folder}: the LAMMPS data file has {n} atoms, the PDB {len(elements)}")
    tmass = {int(r[0]): r[1] for r in sec.get("Masses", [])}
    pair = {int(r[0]): (r[1], r[2]) for r in sec.get("Pair Coeffs", [])}
    types = [int(r[2]) for r in atoms]
    masses = [float(tmass[t]) for t in types]
    for i, (m, el) in enumerate(zip(masses, elements)):
        guess = min(_MASS_ELEMENT, key=lambda k: abs(k - m))
        if abs(guess - m) < 0.05 and _MASS_ELEMENT[guess] != el:
            raise LigParGenError(f"atom {i + 1}: the PDB says {el}, its mass {m} says {_MASS_ELEMENT[guess]}")
    lmp_xyz = np.array([r[4:7] for r in atoms])
    if np.max(np.abs(lmp_xyz - np.array(xyz))) > 0.01:
        raise LigParGenError(f"{folder}: the LAMMPS data file and the PDB list the atoms in different orders")

    def coeffs(name: str) -> dict[int, list[float]]:
        return {int(r[0]): list(r[1:]) for r in sec.get(name, [])}

    bc, ac, dc, ic = (coeffs(x) for x in ("Bond Coeffs", "Angle Coeffs", "Dihedral Coeffs", "Improper Coeffs"))

    def terms(name: str, k: int, table: dict[int, list[float]]) -> list:
        out = []
        for r in sec.get(name, []):
            idx = [int(x) - 1 for x in r[2:2 + k]]
            out.append((*idx, list(table[int(r[1])])))
        return out

    bonds = terms("Bonds", 2, bc)
    lmp_bonds = {(min(i, j), max(i, j)) for i, j, _c in bonds}
    if lmp_bonds != pdb_bonds:
        raise LigParGenError(f"{folder}: the LAMMPS data file's bonds and the PDB's CONECT records differ")
    itp = _read(folder, "gmx.itp")
    lpg_types, symbols = parse_itp_types(itp) if itp else ([], [])
    if len(symbols) != n or not all(symbols):
        lpg_types, symbols = [str(t) for t in types], list(elements)
    log = parse_log(_read(folder, "log"))
    return Output(elements=elements, names=names, symbols=symbols, lpg_types=lpg_types, masses=masses,
                  charges=[float(r[3]) for r in atoms], lj=[tuple(map(float, pair[t])) for t in types],
                  coords=[list(map(float, r[4:7])) for r in atoms], bonds=bonds,
                  angles=terms("Angles", 3, ac), dihedrals=terms("Dihedrals", 4, dc),
                  impropers=terms("Impropers", 4, ic), version=data["version"], cgen=log.get("cgen", ""),
                  charge_scale=parse_z_scale(_read(folder, "z")), net_charge=int(log.get("net_charge", 0)),
                  optimizations=int(log.get("optimizations", 0)), generated=log.get("generated", ""),
                  header=header_line(lmp_text))


# ------------------------------------------------------------------------------------------ the atom mapping
def _graph(elements: list[str], bonds) -> Chem.Mol:
    """A molecule of only elements and single bonds: the graph both sides are matched on."""
    rw = Chem.RWMol()
    for el in elements:
        a = Chem.Atom(el)
        a.SetNoImplicit(True)
        rw.AddAtom(a)
    for i, j in bonds:
        rw.AddBond(int(i), int(j), Chem.BondType.SINGLE)
    m = rw.GetMol()
    m.UpdatePropertyCache(strict=False)
    return m


def map_atoms(mol: Chem.Mol, out: Output) -> list[int]:
    """``perm[i]`` = LigParGen's index of the molecule's atom ``i``: a graph isomorphism of the two molecules'
    elements and bonds (hydrogens explicit), so symmetry-equivalent atoms may swap but never two different ones."""
    n = mol.GetNumAtoms()
    if n != out.n_atoms:
        raise LigParGenError(f"LigParGen's molecule has {out.n_atoms} atoms, this one {n} (explicit hydrogens)")
    q = _graph([a.GetSymbol() for a in mol.GetAtoms()], [(b.GetBeginAtomIdx(), b.GetEndAtomIdx())
                                                          for b in mol.GetBonds()])
    t = _graph(out.elements, [(i, j) for i, j, _c in out.bonds])
    if q.GetNumBonds() != t.GetNumBonds():
        raise LigParGenError(f"LigParGen's molecule has {t.GetNumBonds()} bonds, this one {q.GetNumBonds()}")
    match = t.GetSubstructMatch(q)
    if len(match) != n or len(set(match)) != n:
        raise LigParGenError("LigParGen's molecule is not this one: no atom-to-atom match of elements and bonds")
    return [int(x) for x in match]


# --------------------------------------------------------------------------------------------------- cache
def cache_root() -> Path:
    """``QUANTABENCH_LIGPARGEN_CACHE``, else ``ligpargen/`` in QuantaBench's per-machine cache folder."""
    env = os.environ.get("QUANTABENCH_LIGPARGEN_CACHE", "").strip()
    if env:
        return Path(env).expanduser()
    from platformdirs import user_cache_dir

    root = os.environ.get("QUANTABENCH_CACHE_DIR", "").strip() or user_cache_dir("QuantaBench", appauthor=False)
    return Path(root) / "ligpargen"


def molecule_key(mol: Chem.Mol) -> tuple[str, str]:
    """(InChIKey, the canonical isomeric SMILES LigParGen gets); a molecule without an InChI gets a hash instead."""
    smiles = Chem.MolToSmiles(Chem.RemoveHs(mol))
    try:
        ik = Chem.MolToInchiKey(mol)
    except Exception:          # RDKit built without InChI
        ik = ""
    return (ik or "NOINCHI-" + hashlib.sha256(smiles.encode()).hexdigest()[:16]), smiles


def entry_name(version: str, boss: str, cgen: str, charge: int) -> str:
    return f"lpg{version or 'unknown'}-boss{boss or 'unknown'}_{cgen}_q{int(charge):+d}"


def _version_key(name: str) -> tuple:
    m = re.match(r"lpg([\d.]+)", name)
    return tuple(int(x) for x in m.group(1).split(".") if x.isdigit()) if m else ()


def _cached(mol: Chem.Mol, root: Path, pattern: str) -> tuple[Output, list[int], dict, Path] | None:
    """The first cache entry matching ``pattern`` whose molecule maps onto ``mol`` (newest LigParGen first)."""
    if not root.is_dir():
        return None
    for d in sorted(root.glob(pattern), key=lambda p: (_version_key(p.name), p.name), reverse=True):
        rec = d / "record.json"
        if not rec.is_file():
            continue
        try:
            r = json.loads(rec.read_text(encoding="utf-8"))
            out = Output.from_dict(r["output"])
            out.header = out.header or header_line(_read(d, "lammps.lmp"))      # a record from before it was kept
            return out, map_atoms(mol, out), dict(r.get("provenance") or {}), d
        except (LigParGenError, KeyError, TypeError, ValueError):
            continue                  # a tautomer under the same InChIKey, or an unreadable entry: look further
    return None


def _store(root: Path, name: str, folder: Path, out: Output, prov: dict, replace: Path | None = None) -> Path:
    """Keep LigParGen's files and record.json as a new entry (``name``, or ``name_2``... if a tautomer has it), or in
    place of ``replace`` (a refresh)."""
    root.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp(prefix=".tmp_", dir=root))
    for ext in FILES:
        src = folder / f"{STEM}.{ext}"
        if src.is_file():
            shutil.copy2(src, tmp / src.name)
    (tmp / "record.json").write_text(json.dumps({"provenance": prov, "output": out.to_dict()}, indent=1),
                                     encoding="utf-8")
    if replace is not None and replace.is_dir():
        shutil.rmtree(replace)
        tmp.rename(replace)
        return replace
    k = 1
    while True:
        dest = root / (name if k == 1 else f"{name}_{k}")
        if not dest.exists():
            try:
                tmp.rename(dest)
                return dest
            except OSError:           # another process stored it a moment ago
                pass
        k += 1
        if k > 50:
            shutil.rmtree(tmp, ignore_errors=True)
            raise LigParGenError(f"cannot store LigParGen's result in {root}")


_AUTO = object()


def parameters(mol: Chem.Mol, cgen: str = DEFAULT_CGEN, *, refresh: bool = False, program=_AUTO,
               timeout: float = TIMEOUT_S) -> tuple[Output, list[int], dict]:
    """LigParGen's parameters for ``mol`` (explicit H): (its output, the atom map, provenance). From the cache when
    an entry for this InChIKey, LigParGen version, charge model and charge maps onto ``mol``; else LigParGen runs
    and the result is cached. Without LigParGen here, any cached version is used (the newest)."""
    if cgen not in CHARGE_MODELS:
        raise LigParGenError(f"charge model {cgen!r}: LigParGen's are {', '.join(CHARGE_MODELS)}")
    charge = Chem.GetFormalCharge(mol)
    ik, smiles = molecule_key(mol)
    root = cache_root() / ik
    prog = find_program() if program is _AUTO else program
    replace = None
    if prog is not None:
        name = entry_name(prog.version, prog.boss, cgen, charge)
        hit = _cached(mol, root, f"{name}*")
        how = "cached"
        if refresh and hit is not None:
            replace, hit = hit[3], None
    else:
        name = ""
        hit = _cached(mol, root, f"lpg*_{cgen}_q{charge:+d}*")
        how = "cached (LigParGen is not installed on this computer)"
        if hit is None:
            raise LigParGenError(not_found_message() + f". No cached parameters for {ik} ({cgen}) either.")
    if hit is not None:
        out, perm, prov, d = hit
        prov.update(cache=how, cache_entry=f"{ik}/{d.name}")
        return out, perm, prov
    with tempfile.TemporaryDirectory(prefix="qb_lpg_") as tmp:
        folder = run(smiles, charge, cgen, Path(tmp), prog, timeout=timeout)
        out = read_output(folder)
        perm = map_atoms(mol, out)
        if out.net_charge != charge:
            raise LigParGenError(f"LigParGen used charge {out.net_charge}, the molecule has {charge}")
        if out.cgen and out.cgen != cgen:
            raise LigParGenError(f"LigParGen used charge model {out.cgen}, not {cgen}")
        from .. import __version__

        prov = {"program": "LigParGen", "version": prog.version or out.version, "boss": prog.boss, "cgen": cgen,
                "charges": CHARGE_MODELS[cgen], "boss_charge_model": out.charge_scale, "net_charge": charge,
                "optimizations": out.optimizations, "generated": out.generated, "inchikey": ik, "smiles_sent": smiles,
                "stored_by": f"QuantaBench {__version__}",
                "stored": _dt.datetime.now().isoformat(timespec="seconds")}
        if out.version and prog.version and out.version != prog.version:
            out.notes.append(f"the data file says LigParGen {out.version}, the program {prog.version}")
        d = _store(root, name, folder, out, prov, replace=replace)
    prov.update(cache="new" if replace is None else "new (refreshed)", cache_entry=f"{ik}/{d.name}")
    return out, perm, prov


# ---------------------------------------------------------------------------------------- the typed molecule
def _term(types: dict[str, TermType], label: str, style: str, coeffs, source: str) -> str:
    """The type key of these coefficients under ``label`` (``label#2`` ... when the same atom types carry other
    coefficients)."""
    c = [float(x) for x in coeffs]
    key, k = label, 1
    while key in types and types[key].coeffs != c:
        k += 1
        key = f"{label}#{k}"
    types.setdefault(key, TermType(style, c, source))
    return key


def _ends(syms: list[str]) -> list[str]:
    """A bond, angle or dihedral's type names read from the end that sorts first (so A-B and B-A get one label)."""
    return syms if syms <= syms[::-1] else syms[::-1]


# ------------------------------------------------------------------- W&J's perfluoroalkyl LJ (the -wjlj option)
def _pf_carbon(a: Chem.Atom) -> bool:
    """sp3, neutral carbon with no H and at least one F (OPLS-AA/PF's test for a perfluorinated carbon)."""
    from . import oplsaa_pf as PF

    return a.GetSymbol() == "C" and PF._is_sp3_c(a) and PF._n(a, "H") == 0 and PF._n(a, "F") >= 1


def _fluoroether_oxygen(a: Chem.Atom) -> bool:
    """OPLS-AA/PF's fluorinated ether O: open-chain and neutral, between two perfluorinated sp3 carbons (a perfluoroether,
    Black et al. 2017's pfpe_180) or between one and an alkyl carbon (a hydrofluoroether, hfe_180)."""
    from . import oplsaa_pf as PF

    if a.GetSymbol() != "O" or a.GetDegree() != 2 or a.GetFormalCharge() or a.IsInRing():
        return False
    fluoro = [x for x in a.GetNeighbors() if _pf_carbon(x)]
    if len(fluoro) == 2:
        return True
    alkyl = [x for x in a.GetNeighbors() if PF._is_sp3_c(x) and PF._ether_alkyl(x)]
    return (len(fluoro) == len(alkyl) == 1 and PF._n(fluoro[0], "O") == 1
            and all(y.GetSymbol() in ("F", "O") or PF._perfluoro_c(y) for y in fluoro[0].GetNeighbors()))


def wj_lj_atoms(mol: Chem.Mol) -> dict[int, str]:
    """The atoms that take Watkins & Jorgensen 2001's Lennard-Jones under ``lj="wj2001"``: {atom index: the OPLS-AA/PF
    (FF-1) type whose LJ it takes}. Atom by atom with FF-1's own rules (module docstring), so it works on molecules
    FF-1 refuses as a whole; on a molecule FF-1 types, these are exactly its atoms of types opls_961-965 and
    pfpe_181/189/139/141/965 (tests/test_md_ligpargen_wjlj.py)."""
    from . import oplsaa_pf as PF

    out: dict[int, str] = {}
    for a in mol.GetAtoms():
        if not _pf_carbon(a):
            continue
        nf = PF._n(a, "F")
        others = [x for x in a.GetNeighbors() if x.GetSymbol() != "F"]
        ethers = [x for x in others if _fluoroether_oxygen(x)]
        carbons = [x for x in others if x.GetSymbol() == "C"]
        if len(ethers) + len(carbons) != len(others):
            continue                    # bonded to N, S, Cl, Br, another kind of O, ...
        if any(not PF._is_sp3_c(x) for x in carbons):
            continue                    # next to an aromatic ring, a carbonyl or another sp2 carbon
        if nf >= 2 and any(PF._n(x, "H") and any(y.GetSymbol() not in ("C", "H", "F") for y in x.GetNeighbors())
                           for x in carbons):
            continue                    # CF2/CF3 next to CH2OH, CH2-O-, ... (FF-1: TFE / Silva et al. for -CF2CH2OH)
        if ethers:
            t = {(3, 1): "pfpe_181", (2, 2): "pfpe_189", (2, 1): "pfpe_139", (1, 1): "pfpe_141"}.get(
                (nf, len(ethers)))
            if t is None:
                continue                # not one of Black et al.'s perfluoroether carbons
            f_type = "pfpe_965"
        else:
            if nf in (1, 2) and not any(_pf_carbon(x) for x in carbons):
                continue                # an alkyl fluoride or a gem-difluoride in a hydrocarbon
            t = {3: "opls_961", 2: "opls_962", 1: "opls_963", 4: "opls_964"}[nf]
            f_type = "opls_965"
        out[a.GetIdx()] = t
        for f in a.GetNeighbors():
            if f.GetSymbol() == "F":
                out[f.GetIdx()] = f_type
    return out


def _use_wj_lj(tm: TypedMolecule, mol: Chem.Mol) -> int:
    """Give the atoms of ``wj_lj_atoms`` W&J's Lennard-Jones (new LAMMPS atom types ``wj_<FF-1 type>``, LigParGen's
    masses kept) and drop the LigParGen types no atom uses any more. Returns how many atoms changed."""
    from . import oplsaa_pf as PF

    picks = wj_lj_atoms(mol)
    was: dict[str, dict[str, LJType]] = {}
    for i, t in picks.items():
        pt = PF.TYPES[t]
        old = tm.lj_types[tm.atom_types[i]]
        if pt.element != old.element:
            raise LigParGenError(f"atom {i}: FF-1 type {t} is {pt.element}, LigParGen's atom is {old.element}")
        key = f"wj_{t}"
        was.setdefault(key, {})[old.name] = old
        via = "Black et al. 2017's PFE.xml repeats W&J's numbers for it" if pt.pfe else "Watkins & Jorgensen 2001"
        before = "; ".join(f"{o.name}: ε {o.epsilon:.5g}, σ {o.sigma:.5g}" for o in was[key].values())
        tm.lj_types[key] = LJType(
            key, pt.element, old.mass, pt.epsilon_kcal, pt.sigma_A,
            f"Lennard-Jones of OPLS-AA/PF (FF-1) type {pt.cite()} ({via}); mass, charge and bonded terms "
            f"from LigParGen (was {before})")
        tm.atom_types[i] = key
    used = set(tm.atom_types)
    tm.lj_types = {k: v for k, v in tm.lj_types.items() if k in used}
    return len(picks)


def _name_members(tm: TypedMolecule, own: list[str], who: str) -> None:
    """Say in each atom type's source which of LigParGen's per-atom types (``own``, by atom) are in it, after ``_use_wj_lj`` has
    moved some of the atoms."""
    for key, t in tm.lj_types.items():
        m = [o for o, k in zip(own, tm.atom_types, strict=True) if k == key]
        listed = ", ".join(m[:6]) + (f" and {len(m) - 6} more" if len(m) > 6 else "")
        source = f"{who} OPLS-AA type {key[4:].split('_')[0]}" if key.startswith("lpg_") else t.source
        t.source = f"{source}; LigParGen's per-atom types {listed}"


def typed_molecule(mol: Chem.Mol, name: str = "", smiles: str = "", *, cgen: str = DEFAULT_CGEN,
                   refresh: bool = False, program=_AUTO, charges: str = "raw", lj: str = "boss") -> TypedMolecule:
    """The ``ligpargen-cm1a-lbcc`` model of ``mol`` (explicit H, one conformer; atom order kept). ``cgen="CM1A"``
    types an ion with LigParGen's charges for ions (not used by the liquid builder). ``charges``: ``raw`` keeps
    LigParGen's charges (the default), ``symmetric`` averages them over symmetry-equivalent atoms (RDKit canonical
    ranks without tie-breaking; the net charge is kept). ``lj``: ``boss`` (LigParGen's Lennard-Jones for every
    atom) or ``wj2001`` (the ``ligpargen-cm1a-lbcc-wjlj`` force field: W&J's for the perfluoroalkyl C and F,
    ``wj_lj_atoms``)."""
    if charges not in CHARGE_OPTIONS:
        raise LigParGenError(f"charges {charges!r}: choose {' or '.join(CHARGE_OPTIONS)}")
    if lj not in LJ_OPTIONS:
        raise LigParGenError(f"Lennard-Jones {lj!r}: choose {' or '.join(LJ_OPTIONS)}")
    lj_mode = lj
    charges_mode = charges
    formal = Chem.GetFormalCharge(mol)
    if cgen == "CM1A-LBCC" and formal != 0:
        raise LigParGenError(f"1.14*CM1A-LBCC is for neutral molecules only (LigParGen's rule); this one has charge "
                             f"{formal:+d}. For an ion use --ff oplsaa-pf or --ff oplsaa-any. (LigParGen offers CM1A charges for ions; "
                             "only Python reaches them here: md.ligpargen.typed_molecule(..., cgen='CM1A'))")
    out, perm, prov = parameters(mol, cgen, refresh=refresh, program=program)
    smiles = smiles or Chem.MolToSmiles(Chem.RemoveHs(mol))
    name = name or smiles
    n = mol.GetNumAtoms()
    inv = {p: i for i, p in enumerate(perm)}
    elements = [a.GetSymbol() for a in mol.GetAtoms()]
    ver, boss = prov.get("version", out.version), prov.get("boss", "")
    who = f"LigParGen {ver}" + (f" (BOSS {boss})" if boss else "")
    groups: dict[tuple, str] = {}
    own: list[str] = []
    lj: dict[str, LJType] = {}
    atom_types = []
    for i in range(n):
        p = perm[i]
        sym = out.symbols[p] or elements[i]
        eps, sig = out.lj[p]
        sig_key = (sym, elements[i], round(eps, 6), round(sig, 6), round(out.masses[p], 4))
        if sig_key not in groups:
            key, k = f"lpg_{sym}", 1
            while key in lj:
                k += 1
                key = f"lpg_{sym}_{k}"
            groups[sig_key] = key
            lj[key] = LJType(key, elements[i], float(out.masses[p]), float(eps), float(sig), "")
        atom_types.append(groups[sig_key])
        own.append(out.lpg_types[p] if out.lpg_types[p].startswith("opls") else out.names[p])
    charges = np.array([out.charges[perm[i]] for i in range(n)], dtype=float)
    n_wj = len(wj_lj_atoms(mol)) if lj_mode == "wj2001" else 0          # 0: LigParGen's model as it is
    notes = [f"OPLS-AA atom types, Lennard-Jones and bonded parameters and {CHARGE_MODELS[cgen]} charges from {who}"
             + (" (except the Lennard-Jones named below)" if n_wj else "")
             + (f" (BOSS: {prov['boss_charge_model']})" if prov.get("boss_charge_model") else "")
             + f", computed by LigParGen from the SMILES {prov.get('smiles_sent', smiles)}",
             "LigParGen's atoms are mapped onto this molecule by graph isomorphism (elements and bonds, hydrogens "
             "explicit), not by index",
             f"{n} LigParGen atom types merged into {len(lj)} LAMMPS atom types (same element, OPLS-AA type and "
             "Lennard-Jones parameters); the charges stay per atom"]
    resid = formal - float(charges.sum())
    if abs(resid) > 1e-9:
        charges = charges + resid / n
        if abs(resid) > 1e-5:
            notes.append(f"LigParGen's charges summed to {formal - resid:+.6f} e (6 decimals); {resid / n:+.2e} e added "
                         "to every atom")
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    classes = {r: [i for i in range(n) if ranks[i] == r] for r in dict.fromkeys(ranks)}
    spread = max((float(np.ptp(charges[idx])) for idx in classes.values()), default=0.0)
    prov = dict(prov, header=out.header)
    if charges_mode == "symmetric":
        averaged = [idx for idx in classes.values() if len(idx) > 1]
        for idx in averaged:
            charges[idx] = charges[idx].mean()
        resid = formal - float(charges.sum())            # averaging keeps the sum; this is float rounding only
        if abs(resid) > 1e-12:
            charges = charges + resid / n
        prov.update(charges_averaged=True, averaged_classes=len(averaged), raw_spread_e=round(spread, 6))
        notes.append(f"charges averaged over symmetry-equivalent atoms ({len(averaged)} classes, RDKit canonical ranks "
                     f"without tie-breaking; LigParGen's raw charges differed by up to {spread:.4f} e within a class; "
                     "net charge unchanged; --ligpargen-charges symmetric)")
    else:
        prov.update(charges_averaged=False, raw_spread_e=round(spread, 6))
        if spread > 1e-4:
            notes.append(f"LigParGen's charges of symmetry-equivalent atoms differ by up to {spread:.4f} e and are kept as they "
                         "are (md liquid-slab, bulk-liquid and transport: --ligpargen-charges symmetric averages them)")
    tm = TypedMolecule(
        name=name, smiles=smiles, forcefield=FF_KEY if lj_mode == "boss" else WJ_FF_KEY,
        label=f"OPLS-AA from {who} with {CHARGE_MODELS[cgen]} charges"
              + (", averaged over symmetry-equivalent atoms" if charges_mode == "symmetric" else "")
              + (", Watkins & Jorgensen 2001's Lennard-Jones on the perfluoroalkyl C and F" if n_wj else "")
              + (": LigParGen's values changed by QuantaBench, for comparison" if n_wj else ": LigParGen's values, for comparison"),
        elements=elements,
        positions=(mol.GetConformer().GetPositions() if mol.GetNumConformers() else np.zeros((n, 3))),
        atom_types=atom_types, charges=charges, lj_types=lj,
        styles={"bond": "harmonic", "angle": "harmonic", "dihedral": "opls", "improper": "cvff"},
        mixing="geometric", special_lj=(0.0, 0.0, 0.5), special_coul=(0.0, 0.0, 0.5), formal_charge=formal,
        references=list(REFERENCES), versions={"ligpargen": str(ver), "boss": str(boss)},
        options={"ligpargen": dict(prov)})
    syms = [tm.atom_types[i][4:] for i in range(n)]
    src = f"{who}, {CHARGE_MODELS[cgen]} run"
    for i, j, c in out.bonds:
        a, b = inv[i], inv[j]
        key = _term(tm.bond_types, "-".join(_ends([syms[a], syms[b]])), "harmonic", c, src)
        tm.bonds.append((min(a, b), max(a, b), key))
    for i, j, k, c in out.angles:
        a, b, d = inv[i], inv[j], inv[k]
        key = _term(tm.angle_types, "-".join(_ends([syms[a], syms[b], syms[d]])), "harmonic", c, src)
        tm.angles.append((a, b, d, key))
    for i, j, k, m, c in out.dihedrals:
        a, b, d, e = inv[i], inv[j], inv[k], inv[m]
        key = _term(tm.dihedral_types, "-".join(_ends([syms[a], syms[b], syms[d], syms[e]])), "opls", c, src)
        tm.dihedrals.append((a, b, d, e, key))
    for i, j, k, m, c in out.impropers:
        a, b, d, e = inv[i], inv[j], inv[k], inv[m]
        key = _term(tm.improper_types, "improper " + "-".join([syms[a], syms[b], syms[d], syms[e]]), "cvff", c, src)
        tm.impropers.append((a, b, d, e, key))
    _bonds, angles, dihedrals = _topology(mol)
    have_a = {(min(a, d), b, max(a, d)) for a, b, d, _k in tm.angles}
    want_a = {(min(a, d), b, max(a, d)) for a, b, d in angles}
    if have_a != want_a:
        notes.append(f"LigParGen lists {len(have_a)} angles, the molecule has {len(want_a)}: "
                     f"{len(want_a - have_a)} without an angle term")
    have_d = {min((a, b, d, e), (e, d, b, a)) for a, b, d, e, _k in tm.dihedrals}
    want_d = {min(t, t[::-1]) for t in dihedrals}
    if have_d != want_d:
        notes.append(f"LigParGen lists {len(have_d)} proper dihedrals, the molecule has {len(want_d)}: "
                     f"{len(want_d - have_d)} without a torsion term in LigParGen's model")
    zero = sum(1 for t in tm.dihedral_types.values() if not any(t.coeffs))
    if zero:
        notes.append(f"{zero} of LigParGen's dihedral types have all four coefficients 0 (kept as LigParGen lists them)")
    if lj_mode == "wj2001":
        from . import oplsaa_pf as PF

        tm.options["wj_lj"] = n_wj
        if n_wj:
            _use_wj_lj(tm, mol)
            tm.references.append(PF.REFERENCES["watkins2001"])
            if any(k.startswith("wj_pfpe") for k in tm.lj_types):
                tm.references.append(PF.REFERENCES["black2017"])
            notes.append(f"Lennard-Jones: {n_wj} perfluoroalkyl C and F atoms take Watkins & Jorgensen 2001's, as "
                         "OPLS-AA/PF types them, put in by QuantaBench (ligpargen-cm1a-lbcc-wjlj); every other atom keeps "
                         f"LigParGen's, and this changes no charge and no bonded term. That leaves {len(tm.lj_types)} LAMMPS atom types")
        else:
            notes.append("no perfluoroalkyl C or F takes Watkins & Jorgensen 2001's Lennard-Jones here: every atom keeps "
                         "LigParGen's, the same model as --ff ligpargen-cm1a-lbcc gives")
    _name_members(tm, own, who)
    c = prov.get("cache", "")
    notes.append(f"LigParGen's result: {c}, cache entry {prov.get('cache_entry', '')}"
                 + (f"; LigParGen made it {prov['generated']}" if prov.get("generated") else ""))
    tm.notes = notes + list(out.notes)
    return tm


def provenance_line(tm: TypedMolecule) -> str:
    """One line on where a LigParGen model came from (README.txt, ff.params, the CLI); '' for other models."""
    p = (tm.options or {}).get("ligpargen")
    if not p:
        return ""
    avg = (", averaged over symmetry-equivalent atoms (--ligpargen-charges symmetric)" if p.get("charges_averaged")
           else "")
    n_wj = (tm.options or {}).get("wj_lj")
    wj = (f" QuantaBench then put Watkins & Jorgensen 2001's Lennard-Jones on {n_wj} perfluoroalkyl C and F atoms." if n_wj else "")
    return (f"LigParGen {p.get('version', '?')} (BOSS {p.get('boss', '?')}), charges {p.get('charges', '?')}{avg}, "
            f"made {p.get('generated') or 'at an unknown time'}; {p.get('cache', '')} "
            f"({p.get('cache_entry', '')}).{wj}")


def changes_here(molecule) -> list[str]:
    """What QuantaBench changed in the LigParGen values of a molecule (a ``TypedMolecule`` or its dict), in words; [] when they
    are as LigParGen gave them, and for other force fields."""
    d = molecule if isinstance(molecule, dict) else vars(molecule)
    o = d.get("options") or {}
    p = o.get("ligpargen")
    if not p:
        return []
    return [text for text, there in (("Watkins & Jorgensen's Lennard-Jones on the perfluoroalkyl C and F", o.get("wj_lj")),
                                     ("charges averaged over symmetry-equivalent atoms", p.get("charges_averaged")),
                                     ("parameters replaced with --overrides", d.get("overrides"))) if there]


def comparison_note(molecule) -> str:
    """What the LigParGen values of a molecule (a ``TypedMolecule`` or its dict) are for: ``COMPARISON``, or
    ``CHANGED_COMPARISON`` when some of them are no longer LigParGen's; '' for other force fields."""
    d = molecule if isinstance(molecule, dict) else vars(molecule)
    if not (d.get("options") or {}).get("ligpargen"):
        return ""
    what = changes_here(d)
    return CHANGED_COMPARISON.format(what=", ".join(what)) if what else COMPARISON


def comparison_lines(tm: TypedMolecule) -> list[str]:
    """What goes with a LigParGen model wherever its parameters are written or shown: where they came from,
    LigParGen's own header line, and that they are there for comparison; [] for other models."""
    p = (tm.options or {}).get("ligpargen")
    if not p:
        return []
    header = str(p.get("header") or "")
    return ["Parameters: " + provenance_line(tm), *([f"LigParGen's header: {header}"] if header else []), comparison_note(tm)]
