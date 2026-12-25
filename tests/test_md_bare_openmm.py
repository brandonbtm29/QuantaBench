"""FIX-17: OpenMM's own Python (envs/openmm.yml) has openmm and numpy and nothing else, no RDKit above all. Everything an OpenMM segment
imports has to load there. The other tests run the engine in an environment that has all of QuantaBench's packages, which hid this."""

import ast
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from quantabench.md import openmm_engine as OE

MD = Path(OE.__file__).resolve().parent
#: the programs that are started in OpenMM's Python
STARTED_THERE = ("openmm_run", "openmm_engine", "openmm_sigma", "test_area")
#: refuses every import that OpenMM's environment could not serve
BARE = """
import sys
ALLOWED = set(sys.stdlib_module_names) | {"numpy", "openmm", "simtk", "quantabench"}
class Bare:
    def find_spec(self, name, path=None, target=None):
        if name.partition(".")[0] not in ALLOWED and not name.startswith("_"):
            raise ModuleNotFoundError(f"No module named {name!r}", name=name)
sys.meta_path.insert(0, Bare())
"""


def imported_by(program: str) -> list[str]:
    """The QuantaBench modules that ``program`` imports anywhere, also inside a function."""
    out = [f"quantabench.md.{program}"]
    for node in ast.walk(ast.parse((MD / f"{program}.py").read_text(encoding="utf-8"))):
        if isinstance(node, ast.ImportFrom) and node.level:
            base = "quantabench.md" if node.level == 1 else "quantabench"
            if node.module:
                out.append(f"{base}.{node.module}")
            elif node.level == 1:
                out += [f"{base}.{a.name}" for a in node.names]
    return list(dict.fromkeys(out))


@pytest.mark.parametrize("program", STARTED_THERE)
def test_what_it_imports_loads_with_numpy_and_openmm_alone(program):
    names = imported_by(program)
    code = BARE + "\n".join(f"import {n}" for n in names)
    p = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=120, env=OE.openmm_env(sys.executable))
    assert p.returncode == 0, f"{names}\n{p.stderr[-1500:]}"


def test_the_viscosity_run_goes_through(tmp_path):
    """The flow part of a very short run in such a Python: it failed at its first line on a computer whose OpenMM has a Python of its own. It
    starts from the packed lattice here, which is as thin as a gas."""
    pytest.importorskip("openmm")
    from quantabench.md import forcefield as F
    from quantabench.md import transport as TR

    tm = F.type_molecule("CCCCCC", "hexane", "oplsaa")
    cfg = TR.TransportConfig(engine="openmm", packing="lattice", width=26.0, length=26.0, accelerations=(0.02,), settle_ps=0.1, flow_ns=0.0002,
                             com_every_ps=0.1)
    folder = Path(TR.write_transport(tm, tmp_path / "flow", cfg, density_estimate=0.6, force=True).out_dir)
    masses = np.asarray(OE.load_model(folder / "system.data", folder / "ff.params").masses)
    v = np.random.default_rng(1).normal(size=(len(masses), 3)) * 0.01 * np.sqrt(0.00831446 * 298.15 / masses)[:, None]          # A/fs
    rows = "".join(f"{i} {x:.8f} {y:.8f} {z:.8f}\n" for i, (x, y, z) in enumerate(v, 1))
    (folder / TR.START_DATA).write_text((folder / "system.data").read_text(encoding="utf-8").rstrip() + f"\n\nVelocities\n\n{rows}", encoding="utf-8")
    args = [str(folder), "--part", "flow", "--log", "log.flow", "--platform", "CPU", "--precision", "mixed", "--threads", "2"]
    code = BARE + f"from quantabench.md import openmm_run\nsys.exit(openmm_run.main({args!r}))"
    p = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=600, env=OE.openmm_env(sys.executable, 2))
    log = (folder / "log.flow").read_text(encoding="utf-8")
    assert p.returncode == 0 and "QB_FLOW done" in log, log[-1500:] + p.stderr[-1500:]
    assert len((folder / TR.FLOW_FILE).read_text(encoding="utf-8").splitlines()) > 3
