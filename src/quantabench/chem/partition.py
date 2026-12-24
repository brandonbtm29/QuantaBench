"""Partition coefficients of a neutral molecule between air, water, octanol and other solvents (PART-1), from its free
energies of solvation.

    dG_solv(phase)   1 mol/L ideal gas -> 1 mol/L ideal solution, 298.15 K
    log Kaw  =  dG(water) / RT ln 10                      air/water (Henry's law constant, H = Kaw RT)
    log Kow  = (dG(water) - dG(octanol)) / RT ln 10       octanol/water
    log Koa  = -dG(octanol) / RT ln 10                    octanol/air

The method: conformers from RDKit, optimized with GFN2-xTB in the gas phase, then CPCM-X (Stahn, Ehlert, Grimme, J. Phys.
Chem. A 2023, 127, 7036) at each geometry, all by the xtb program (``--cpcmx``, xtb 6.6 and later). In every phase the
conformers are weighed anew, so a molecule may fold in one phase and stretch in another:

    G(phase) = -RT ln sum_i exp(-(E_i + dG_i(phase)) / RT)          dG(phase) = G(phase) - G(gas)

CPCM-X was chosen over the ALPB model of the builds after both were compared with experiment (docs/PARTITION.md):
ALPB makes a perfluoroalkyl chain far too soluble in water.

``CORRECTIONS``: against 642 measured hydration free energies two groups stand out, the aliphatic OH and iodine, whose
solvation comes out too weak by the same amount wherever they are. Each such group adds a constant to dG(water) and
dG(octanol), fitted to those molecules (FreeSolv; octanol through measured log Kow). With them log Kaw of 21 neutral PFAS
that were not in the fit has an RMSE of 0.4 log units instead of 1.2. ``corrected=False`` leaves them out. Coefficients
with any other solvent are never corrected: there the errors of the two phases partly cancel.

``like``: the same calculation for a relative whose coefficient has been measured. The error of the method is much the
same for close relatives, so measured(relative) + computed(molecule) - computed(relative) is far better than the computed
value alone (docs/PARTITION.md has the numbers).

Ions are refused: a coefficient belongs to one species, and these are for the neutral one. For an acid or a base the
apparent coefficient at a pH (log D) follows from its pKa (``ionized``).

macOS and Windows: conda-forge's xtb writes everything after the CPCM-X step to a file ``fort.6`` of its folder, not to
its output (two Fortran runtimes); both are read.
"""

from __future__ import annotations

import csv
import json
import math
import re
from collections.abc import Callable, Iterable, Sequence
from dataclasses import dataclass, field, replace
from pathlib import Path

T_K = 298.15                         # the temperature CPCM-X's parameters are for
R_KCAL = 1.987204259e-3              # kcal/(mol K)
RT_LN10 = R_KCAL * T_K * math.log(10)               # 1.3643 kcal/mol per log unit
RT_J = 8.314462618 * T_K             # J/mol: H (Pa m3/mol) = Kaw * RT
KCAL_PER_HARTREE = 627.509474
MIN_XTB = (6, 6)
DEFAULT_CONFORMERS = 8
LEVEL = "GFN2-xTB geometries and energies, CPCM-X solvation (xtb)"

#: the phases: QuantaBench's name -> (label, xtb's CPCM-X name)
SOLVENTS: dict[str, tuple[str, str]] = {
    "water": ("water", "water"), "octanol": ("1-octanol", "octanol"), "hexadecane": ("n-hexadecane", "hexadecane"),
    "hexane": ("n-hexane", "hexane"), "heptane": ("n-heptane", "heptane"), "decane": ("n-decane", "decane"),
    "cyclohexane": ("cyclohexane", "cyclohexane"), "isooctane": ("isooctane", "isooctane"),
    "toluene": ("toluene", "toluene"), "benzene": ("benzene", "benzene"),
    "chloroform": ("chloroform", "chloroform"), "dichloromethane": ("dichloromethane", "methylenechloride"),
    "carbontetrachloride": ("carbon tetrachloride", "carbontet"), "diethylether": ("diethyl ether", "diethylether"),
    "dibutylether": ("dibutyl ether", "dibutylether"), "ethylacetate": ("ethyl acetate", "ethylacetate"),
    "acetonitrile": ("acetonitrile", "acetonitrile"), "ethanol": ("ethanol", "ethanol"),
    "thf": ("THF", "tetrahydrofuran"), "dmso": ("DMSO", "dimethylsulfoxide"),
    "hexafluorobenzene": ("hexafluorobenzene", "perfluorobenzene"), "fluorobenzene": ("fluorobenzene", "fluorobenzene"),
}
ALIASES = {"1-octanol": "octanol", "n-octanol": "octanol", "n-hexadecane": "hexadecane", "n-hexane": "hexane",
           "tetrahydrofuran": "thf", "dcm": "dichloromethane", "ch2cl2": "dichloromethane", "chcl3": "chloroform",
           "ccl4": "carbontetrachloride", "ether": "diethylether", "etoac": "ethylacetate", "c6f6": "hexafluorobenzene",
           "h2o": "water"}
#: always computed: the three named coefficients need them
BASE = ("water", "octanol")
#: group -> (SMARTS, kcal/mol per group added to dG in water, in octanol). A robust (Huber) fit to FreeSolv's 642 hydration
#: free energies and, for octanol, the measured log Kow of 464 of them (docs/PARTITION.md; bootstrap standard errors 0.14
#: and 0.32 in water, 0.08 and 0.21 in octanol)
CORRECTIONS: dict[str, tuple[str, float, float]] = {
    "aliphatic OH": ("[CX4][OX2H]", -2.05, -1.01),
    "iodine": ("[I]", -1.88, -3.09),
}


class PartitionError(ValueError):
    """A molecule, solvent or program these coefficients cannot be computed with."""


class NoCpcmx(PartitionError):
    """This xtb program has no CPCM-X."""


def solvent_key(name: str) -> str:
    key = re.sub(r"\s+", "", str(name).strip().lower())
    key = ALIASES.get(key, key)
    if key not in SOLVENTS:
        raise PartitionError(f"no CPCM-X parameters for {name!r}; choose from {', '.join(SOLVENTS)}")
    return key


# ================================================================================================== the coefficients
@dataclass
class Partition:
    """One molecule's free energies of solvation (kcal/mol, 1 mol/L gas -> 1 mol/L solution, 298.15 K) and what follows."""

    name: str
    smiles: str
    dG: dict[str, float]
    n_conformers: int = 0
    formula: str = ""
    notes: list[str] = field(default_factory=list)
    groups: dict[str, int] = field(default_factory=dict)      # how many of each of ``CORRECTIONS``
    corrected: bool = True

    def correction(self, solvent: str) -> float:
        """kcal/mol that ``CORRECTIONS`` adds to dG in water or octanol for this molecule's groups."""
        if not self.corrected or solvent not in BASE:
            return 0.0
        return sum(n * CORRECTIONS[g][1 + BASE.index(solvent)] for g, n in self.groups.items())

    def log_k(self, to: str, frm: str) -> float | None:
        """log10 of the concentration in ``to`` over that in ``frm`` at equilibrium; "air" is a phase too. Corrected
        where only air, water and octanol are involved."""
        g = {"air": 0.0, **self.dG}
        if to not in g or frm not in g:
            return None
        if {to, frm} <= {"air", *BASE}:
            g = {s: v + self.correction(s) for s, v in g.items()}
        return (g[frm] - g[to]) / RT_LN10

    def uncorrected(self) -> Partition:
        return replace(self, corrected=False)

    def correction_text(self) -> str:
        """"1 aliphatic OH", or "" without a correction."""
        return ", ".join(f"{n} {g}" for g, n in self.groups.items() if n) if self.corrected else ""

    @property
    def log_kaw(self) -> float | None:
        return self.log_k("air", "water")

    @property
    def log_kow(self) -> float | None:
        return self.log_k("octanol", "water")

    @property
    def log_koa(self) -> float | None:
        return self.log_k("octanol", "air")

    def coefficients(self) -> dict[str, float]:
        """``log_kaw``, ``log_kow``, ``log_koa`` and, for every other solvent S, ``log_k_S_water`` and ``log_k_S_air``."""
        out = {"log_kaw": self.log_kaw, "log_kow": self.log_kow, "log_koa": self.log_koa}
        for s in self.dG:
            if s not in BASE:
                out[f"log_k_{s}_water"] = self.log_k(s, "water")
                out[f"log_k_{s}_air"] = self.log_k(s, "air")
        return {k: v for k, v in out.items() if v is not None}


def henry(log_kaw: float) -> float:
    """Henry's law constant, Pa m3/mol, from log Kaw (dimensionless, concentration ratio)."""
    return 10 ** log_kaw * RT_J


def henry_text(log_kaw: float) -> str:
    """Henry's constant as a person writes it: 20,300, 2.70, 3.1e-05 (three figures)."""
    h = henry(log_kaw)
    if 100 <= h < 1e6:
        return f"{float(f'{h:.3g}'):,.0f}"
    return f"{h:#.3g}" if 0.01 <= h < 100 else f"{h:.2e}"


def ionized(log_k: float, ph: float, pka: float, base: bool = False) -> float:
    """The apparent log K at ``ph`` when only the neutral species crosses: log K - log10(1 + 10^(pH - pKa)) for an acid,
    with pKa - pH for a base (``pka`` = that of its conjugate acid)."""
    x = (pka - ph) if base else (ph - pka)
    return log_k - (x + math.log10(1 + 10 ** -x) if x > 0 else math.log10(1 + 10 ** x))


# ================================================================================================== from relatives
@dataclass(frozen=True)
class Like:
    """A relative with a measured coefficient: the molecule's value from it (``value``)."""

    name: str
    key: str                 # "log_kaw", "log_kow", ...
    measured: float
    computed: float
    value: float

    @property
    def correction(self) -> float:
        return self.measured - self.computed


def from_relatives(p: Partition, relatives: Iterable[tuple[Partition, float]], key: str = "log_kaw") -> tuple[
        float, float | None, list[Like]] | None:
    """``(value, half the range, one Like per relative)`` of ``p``'s coefficient ``key`` from relatives measured and
    computed the same way: computed(p) plus the mean of their measured - computed. None without a relative."""
    mine = p.coefficients().get(key)
    if mine is None:
        return None
    likes = []
    for r, measured in relatives:
        theirs = r.coefficients().get(key)
        if theirs is not None:
            likes.append(Like(r.name, key, float(measured), theirs, mine + float(measured) - theirs))
    if not likes:
        return None
    values = [k.value for k in likes]
    return sum(values) / len(values), (max(values) - min(values)) / 2 if len(values) > 1 else None, likes


# ================================================================================================== xtb
_DG = re.compile(r"solvation free energy \(dG_solv\):\s+(-?\d+\.\d+E[+-]\d+)\s+(-?\d+\.\d+)")
_BAD_SOLVENT = re.compile(r"xtb_solv_cpx:\s*(.+)")


def parse_dg(text: str) -> float | None:
    """dG_solv (kcal/mol) from xtb's CPCM-X block; the Eh column has 5 digits, the kcal/mol one more."""
    hits = _DG.findall(text)
    return float(hits[-1][1]) if hits else None


def cpcmx(folder: Path, numbers: Sequence[int], positions_A, solvent: str, *, threads: int = 1, program=None,
          multiplicity: int = 1, charge: int = 0, should_stop: Callable[[], bool] | None = None) -> float:
    """dG_solv (kcal/mol) of one geometry in ``solvent`` (a key of ``SOLVENTS``). Raises ``NoCpcmx`` for an xtb without CPCM-X."""
    from . import eng_xtb, external

    program = program or external.require_program("xtb")
    folder.mkdir(parents=True, exist_ok=True)
    side = folder / "fort.6"
    side.unlink(missing_ok=True)
    eng_xtb.write_xyz(folder / "calc.xyz", numbers, positions_A, "QuantaBench")
    cmd = [*program.command(), "calc.xyz", "--gfn", "2", "--chrg", str(int(charge)), "--uhf", str(max(0, multiplicity - 1)),
           "--cpcmx", SOLVENTS[solvent][1]]
    run = external.run_program(cmd, folder, threads=threads, env=external.program_env(threads, via_wsl=program.via_wsl),
                               timeout=eng_xtb._timeout(), log_name="xtb.log", should_stop=should_stop, check=False)
    text = run.text()
    if side.is_file():
        text += "\n" + side.read_text(encoding="utf-8", errors="replace")
    dg = parse_dg(text)
    if dg is None and "CPCM-X library was not included" in text:
        raise NoCpcmx(f"the xtb at {program.path} was built without CPCM-X, as conda-forge's is; the program from "
                      "github.com/grimme-lab/xtb/releases has it")
    if dg is None:
        m = _BAD_SOLVENT.search(text)
        why = m.group(1).strip() if m else f"exit code {run.returncode}"
        raise external.ExternalProgramError(f"xtb's CPCM-X step gave no solvation free energy ({why})\n{run.tail(20)}")
    return dg


def available() -> tuple[bool, str]:
    """Whether this computer can compute these: the xtb program, 6.6 or later."""
    from . import eng_xtb, external

    ok, why = eng_xtb.available()
    if not ok:
        return ok, why
    info = external.find_program("xtb")
    if info.version and external.version_tuple(info.version) < MIN_XTB:
        return False, f"xtb {info.version} at {info.path} has no CPCM-X: 6.6 or later needed"
    return True, ""


def ensemble(energies_eh: Sequence[float], dg_kcal: Sequence[float]) -> float:
    """dG_solv (kcal/mol) of a molecule from its conformers' gas-phase energies and solvation free energies: each phase
    has its own Boltzmann ensemble of the same conformers."""
    rt = R_KCAL * T_K
    e = [(x - min(energies_eh)) * KCAL_PER_HARTREE for x in energies_eh]

    def g(values: Sequence[float]) -> float:
        low = min(values)
        return low - rt * math.log(sum(math.exp(-(v - low) / rt) for v in values))

    return g([a + b for a, b in zip(e, dg_kcal)]) - g(e)


def _molecule(smiles: str):
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise PartitionError(f"cannot read SMILES {smiles!r}")
    if len(Chem.GetMolFrags(mol)) > 1:
        raise PartitionError(f"{smiles}: more than one molecule (a salt or a mixture); give one neutral molecule")
    if Chem.GetFormalCharge(mol):
        raise PartitionError(f"{smiles}: an ion; give the neutral form, with --pka for the value at a pH")
    return Chem.AddHs(mol)


def count_groups(mol) -> dict[str, int]:
    """How many of each group of ``CORRECTIONS`` a molecule has (only those it has)."""
    from rdkit import Chem

    n = {g: len(mol.GetSubstructMatches(Chem.MolFromSmarts(c[0]))) for g, c in CORRECTIONS.items()}
    return {g: k for g, k in n.items() if k}


def compute(smiles: str, solvents: Sequence[str] = (), *, name: str = "", conformers: int = DEFAULT_CONFORMERS,
            corrected: bool = True, threads: int = 1, seed: int = 42, should_stop: Callable[[], bool] | None = None,
            progress: Callable[[int, int], None] | None = None) -> Partition:
    """The solvation free energies of ``smiles`` in water, octanol and ``solvents`` (``SOLVENTS``), and the partition
    coefficients that follow. ``conformers``: how many of the force field's lowest are optimized with GFN2-xTB."""
    from rdkit.Chem import rdMolDescriptors

    from . import conformers as confs
    from . import eng_xtb, external

    ok, why = available()
    if not ok:
        raise PartitionError(why)
    phases = list(dict.fromkeys([*BASE, *(solvent_key(s) for s in solvents)]))
    mol = _molecule(smiles)
    cs = confs.generate(mol, max_conformers=max(1, min(100, 5 * conformers)), seed=seed, threads=threads, timeout_s=0,
                        window_kcal=10.0)
    ids = cs.conf_ids[:max(1, int(conformers))]
    numbers = [a.GetAtomicNum() for a in cs.mol.GetAtoms()]
    radicals = sum(a.GetNumRadicalElectrons() for a in cs.mol.GetAtoms())
    mult = radicals + 1
    program = external.require_program("xtb")
    notes = list(cs.notes)
    total, done = len(ids) * (1 + len(phases)), 0
    energies: list[float] = []
    dgs: dict[str, list[float]] = {s: [] for s in phases}

    def step() -> None:
        nonlocal done
        done += 1
        if progress:
            progress(done, total)

    with external.work_dir("partition") as d:
        from ase import Atoms

        for i in ids:
            atoms = Atoms(numbers=numbers, positions=cs.mol.GetConformer(int(i)).GetPositions())
            opt = eng_xtb.native_optimize(atoms, 0.1, 500, should_stop, method="xtb-gfn2", multiplicity=mult,
                                          threads=threads)
            step()
            energy = opt.energy_ev / eng_xtb.HARTREE_EV
            if any(abs(energy - e) < 1.6e-7 for e in energies):         # the same minimum again (0.1 cal/mol)
                for _s in phases:
                    step()
                continue
            energies.append(energy)
            for s in phases:
                dgs[s].append(cpcmx(d, numbers, atoms.positions, s, threads=threads, program=program, multiplicity=mult,
                                    should_stop=should_stop))
                step()
    return Partition(name or smiles, smiles, {s: ensemble(energies, v) for s, v in dgs.items()}, len(energies),
                     rdMolDescriptors.CalcMolFormula(cs.mol), notes, count_groups(cs.mol), corrected)


# ================================================================================================== output
COLUMNS = ("name", "smiles", "formula", "n_conformers")


def row(p: Partition) -> dict:
    """One flat row: CPCM-X's free energies (``dG_<solvent>_kcal``, never corrected), the coefficients, Henry's constant,
    log Kaw and log Kow without the correction and what was corrected."""
    out: dict = {"name": p.name, "smiles": p.smiles, "formula": p.formula, "n_conformers": p.n_conformers}
    out.update({f"dG_{s}_kcal": round(v, 3) for s, v in p.dG.items()})
    out.update({k: round(v, 3) for k, v in p.coefficients().items()})
    if p.log_kaw is not None:
        out["henry_Pa_m3_mol"] = float(f"{henry(p.log_kaw):.4g}")
    raw = p.uncorrected()
    out.update(log_kaw_uncorrected=round(raw.log_kaw, 3), log_kow_uncorrected=round(raw.log_kow, 3),
               corrected_for=p.correction_text())
    return out


def write_csv(path: str | Path, rows: Sequence[dict]) -> None:
    columns = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, columns)
        w.writeheader()
        w.writerows(rows)


def to_json(rows: Sequence[dict]) -> str:
    return json.dumps(list(rows), indent=1, ensure_ascii=False)
