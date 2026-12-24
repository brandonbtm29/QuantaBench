"""MD-2: liquid-slab surface tension. OPLS-AA typing (md.oplsaa, md.forcefield), the LAMMPS writers (md.liquid),
the σ analysis (md.surface_tension) on synthetic data, the CLI, and a LAMMPS smoke test (skipped without the
``lammps`` module). The openff/gaff2 backends run only where AmberTools is found (marked ``external``)."""

import json
import math
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from quantabench import cli
from quantabench.md import forcefield as F
from quantabench.md import liquid as L
from quantabench.md import oplsaa as O
from quantabench.md import surface_tension as S

C6F14 = "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"
HEXANE = "CCCCCC"
C6F6 = "Fc1c(F)c(F)c(F)c(F)c1F"


@pytest.fixture(scope="module")
def c6f14():
    return F.type_molecule(C6F14, "C6F14", "oplsaa")


@pytest.fixture(scope="module")
def hexane():
    return F.type_molecule(HEXANE, "hexane", "oplsaa")


# ------------------------------------------------------------------------------------------------- typing
def test_perfluorohexane_types_charges_and_terms(c6f14):
    tm = c6f14
    by_el = {}
    for el, t in zip(tm.elements, tm.atom_types):
        by_el.setdefault(el, set()).add(t)
    assert by_el == {"F": {"opls_965"}, "C": {"opls_961", "opls_962"}}
    assert tm.atom_types.count("opls_961") == 2 and tm.atom_types.count("opls_962") == 4     # CF3 ends, CF2 middle
    q = dict(zip(tm.atom_types, tm.charges))
    assert q == {"opls_961": 0.36, "opls_962": 0.24, "opls_965": -0.12}
    assert abs(tm.net_charge) < 1e-12 and tm.formal_charge == 0
    assert (len(tm.bonds), len(tm.angles), len(tm.dihedrals), len(tm.impropers)) == (19, 36, 45, 0)
    assert tm.mixing == "geometric" and tm.special_lj == (0.0, 0.0, 0.5) and tm.special_coul == (0.0, 0.0, 0.5)
    f, c = tm.lj_types["opls_965"], tm.lj_types["opls_962"]
    assert math.isclose(f.sigma, 2.95) and math.isclose(f.epsilon, 0.221752 / 4.184)
    assert math.isclose(c.sigma, 3.50) and math.isclose(c.epsilon, 0.276144 / 4.184)
    assert "ffnonbonded.itp line 819" in f.source and "watkins2001" in f.source
    assert abs(tm.mass - 338.04) < 0.05


def test_perfluoro_backbone_torsion_is_watkins_jorgensen(c6f14):
    """C-C-C-C of perfluoroalkyl carbons gets GROMACS' dih_perfluoroalkane_CT_CT_CT_CT, not the alkane torsion."""
    tm = c6f14
    cccc = [d for d in tm.dihedrals if all(tm.elements[i] == "C" for i in d[:4])]
    assert len(cccc) == 3 and {d[4] for d in cccc} == {"perfluoro CT-CT-CT-CT"}
    v = tm.dihedral_types["perfluoro CT-CT-CT-CT"].coeffs
    assert np.allclose(v, [6.622, 0.948, -1.388, -2.118], atol=1e-3)      # kcal/mol, OPLS V1..V4
    assert "2485" in tm.dihedral_types["perfluoro CT-CT-CT-CT"].source
    assert np.allclose(tm.dihedral_types["F-CT-CT-F"].coeffs, [-2.5, 0, 0, 0], atol=1e-9)
    assert np.allclose(tm.dihedral_types["CT-CT-CT-F"].coeffs, [0.3, 0, 0.4, 0], atol=1e-9)


def test_rb_to_opls_inverts_the_gromacs_relations():
    for rb, _line, _c in O.DIHEDRALS_RB.values():
        v1, v2, v3, v4 = (x * O.KJ_PER_KCAL for x in O.rb_to_opls(rb))
        back = (v2 + 0.5 * (v1 + v3), 0.5 * (-v1 + 3 * v3), -v2 + 4 * v4, -2 * v3, -4 * v4, 0.0)
        assert np.allclose(back, rb, atol=1e-9)
    with pytest.raises(ValueError):
        O.rb_to_opls((0, 0, 0, 0, 0, 1.0))


def test_hexane_and_hexafluorobenzene(hexane):
    tm = hexane
    assert sorted(set(tm.atom_types)) == ["opls_135", "opls_136", "opls_140"]
    assert abs(tm.net_charge) < 1e-12
    assert np.allclose(tm.dihedral_types["CT-CT-CT-CT"].coeffs, [1.3, -0.05, 0.2, 0.0], atol=1e-9)
    k, r0 = tm.bond_types["CT-CT"].coeffs
    assert math.isclose(k, 268.0, rel_tol=1e-9) and math.isclose(r0, 1.529)
    tm6 = F.type_molecule(C6F6, "C6F6", "oplsaa")
    assert sorted(set(tm6.atom_types)) == ["opls_720", "opls_721"] and abs(tm6.net_charge) < 1e-12     # FF-1b
    assert len(tm6.impropers) == 6 and tm6.improper_types["Z-CA-X-Y"].coeffs == [pytest.approx(1.1), -1, 2]
    assert np.allclose(tm6.dihedral_types["X-CA-CA-X"].coeffs, [0, 30.334 / 4.184, 0, 0])
    nbrs = {}
    for a, b, _lab in tm6.bonds:
        nbrs.setdefault(a, set()).add(b)
        nbrs.setdefault(b, set()).add(a)
    for i, j, c, k, _lab in tm6.impropers:      # the aromatic carbon is the third atom, bonded to the other three
        assert tm6.elements[c] == "C" and nbrs[c] == {i, j, k}


@pytest.mark.parametrize("smiles, why", [
    ("FC(F)(F)C(F)(F)CCC", "junction"),          # semifluorinated
    ("CCO", "other than C, H or F"),
    ("Cc1ccccc1", "aromatic"),                    # toluene: alkyl on a ring
    ("FC(F)C(F)(F)F", "both H and F"),            # HFC-125
])
def test_oplsaa_refuses_what_it_cannot_type(smiles, why):
    with pytest.raises(F.ForceFieldError, match=why):
        F.type_molecule(smiles, "x", "oplsaa")


def test_more_perfluoro_and_alkane_types():
    assert set(F.type_molecule("FC(F)(F)F", "CF4").atom_types) == {"opls_964", "opls_965"}
    branched = F.type_molecule("FC(F)(F)C(F)(C(F)(F)F)C(F)(F)F", "i-C4F10")
    assert branched.atom_types.count("opls_963") == 1
    assert set(F.type_molecule("C", "methane").atom_types) == {"opls_138", "opls_140"}
    assert F.type_molecule("CC(C)(C)C", "neopentane").atom_types.count("opls_139") == 1


def test_lj_overrides_hook(hexane):
    tm = F.TypedMolecule.from_dict(json.loads(json.dumps(hexane.to_dict())))
    tm.apply_overrides({"lj": {"opls_140": {"epsilon": 0.02}}, "source": "test"})
    assert tm.lj_types["opls_140"].epsilon == 0.02 and tm.lj_types["opls_140"].sigma == 2.5
    assert tm.overrides["opls_140"]["source"] == "test" and "was" in tm.lj_types["opls_140"].source
    with pytest.raises(F.ForceFieldError, match="unknown atom type"):
        tm.apply_overrides({"lj": {"nope": {"epsilon": 1}}})


@pytest.fixture(scope="module")
def fluorobutane():
    return F.type_molecule("FCCCC", "1-fluorobutane")


def _copy(tm):
    return F.TypedMolecule.from_dict(json.loads(json.dumps(tm.to_dict())))


def test_charge_overrides_by_type_with_a_balance(fluorobutane):
    tm = _copy(fluorobutane)
    tm.apply_overrides({"charges": {"types": {"opls_956": -0.264}, "balance": "opls_957"}, "source": "scan"})
    q = dict(zip(tm.atom_types, tm.charges))
    assert q["opls_956"] == pytest.approx(-0.264) and q["opls_957"] == pytest.approx(0.064)
    assert q["opls_958"] == pytest.approx(0.1) and tm.net_charge == pytest.approx(0, abs=1e-9)
    assert tm.overrides["charge opls_957"]["was"] == pytest.approx(0.02)
    assert "balances" in tm.overrides["charge opls_957"]["source"] and "charges overridden (scan)" in tm.label
    tm.check()
    # a type with several atoms takes up its share on each of them
    tm = _copy(fluorobutane)
    tm.apply_overrides({"charges": {"types": {"opls_956": -0.24}, "balance": "opls_958"}})
    assert [round(float(x), 6) for x, t in zip(tm.charges, tm.atom_types) if t == "opls_958"] == [0.11, 0.11]


def test_charge_overrides_must_keep_the_net_charge(fluorobutane):
    for spec, why in (({"types": {"opls_956": -0.264}}, "not the formal charge"),
                      ({"types": {"opls_999": 0.1}}, "unknown atom type"),
                      ({"types": {"opls_956": -0.2}, "balance": "opls_956"}, "both set and the balance"),
                      ({"balance": "opls_956"}, "is empty"),
                      ({"typos": {}}, "unknown key"),
                      ({"atoms": [0.0]}, "1 charges for 14 atoms"),
                      ({"atoms": [0.0] * 14, "balance": "opls_956"}, "not both")):
        tm = _copy(fluorobutane)
        with pytest.raises(F.ForceFieldError, match=why):
            tm.apply_overrides({"charges": spec})
        assert np.allclose(tm.charges, fluorobutane.charges) and not tm.overrides    # nothing changed


def test_charge_overrides_for_every_atom(fluorobutane):
    q = [round(float(x), 3) for x in fluorobutane.charges]
    q[0] -= 0.004                                         # charges rounded for printing miss zero by a little
    tm = _copy(fluorobutane)
    tm.apply_overrides({"charges": {"atoms": q}, "source": "CM5"})
    assert tm.net_charge == pytest.approx(0, abs=1e-9) and "spread evenly" in tm.notes[-1]
    q[0] -= 0.2
    with pytest.raises(F.ForceFieldError, match="not the formal charge"):
        _copy(fluorobutane).apply_overrides({"charges": {"atoms": q}})


def test_dihedral_overrides_opls(c6f14):
    tm = _copy(c6f14)
    n = len(tm.dihedrals)
    order = list(tm.dihedral_types)
    tm.apply_overrides({"dihedrals": {"F-CT-CT-F": [-2.5, 0, 0.25, 0]}, "source": "W&J 2001"})
    assert tm.dihedral_types["F-CT-CT-F"].coeffs == [-2.5, 0.0, 0.25, 0.0]
    assert "was F-CT-CT-F -2.5 0 0 0" in tm.dihedral_types["F-CT-CT-F"].source
    assert len(tm.dihedrals) == n and list(tm.dihedral_types) == order
    # read the other way round it is the same torsion
    tm = _copy(c6f14)
    tm.apply_overrides({"dihedrals": {"F-CT-CT-CT": [0.1, 0, 0, 0]}})
    assert tm.dihedral_types["CT-CT-CT-F"].coeffs == [0.1, 0, 0, 0]
    for spec, why in (({"X-CT-CT-X": [0, 0, 0, 0]}, "unknown dihedral"), ({"F-CT-CT-F": [1, 2]}, "four numbers"),
                      ({"F-CT-CT-F": "abc"}, "opls wants"),
                      ({"CT-CT-CT-F": [0, 0, 0, 0], "F-CT-CT-CT": [1, 0, 0, 0]}, "same torsion")):
        with pytest.raises(F.ForceFieldError, match=why):
            _copy(c6f14).apply_overrides({"dihedrals": spec})


def test_dihedral_overrides_replace_every_fourier_term():
    """GAFF2 lists one entry per Fourier term (``ff_driver.gaff2``): an override replaces them all, once per torsion."""
    tm = _copy(F.type_molecule("CC", "ethane"))
    base = [d[:4] for d in tm.dihedrals]
    term = tm.dihedral_types["HC-CT-CT-HC"]
    keys = ["hc-c3-c3-hc:0.15:3:0.0", "hc-c3-c3-hc:0.02:1:180.0"]
    tm.styles["dihedral"] = "fourier"
    tm.dihedral_types = {k: F.TermType("fourier", [float(x) for x in k.split(":")[1:]], term.source) for k in keys}
    tm.dihedrals = [(*d, k) for d in base for k in keys]
    tm.apply_overrides({"dihedrals": {"hc-c3-c3-hc": [[0.12, 3, 0], [0.01, 2, 180]]}, "source": "refit"})
    assert list(tm.dihedral_types) == ["hc-c3-c3-hc"] and [d[:4] for d in tm.dihedrals] == base
    assert tm.dihedral_types["hc-c3-c3-hc"].coeffs == [0.12, 3.0, 0.0, 0.01, 2.0, 180.0]
    with pytest.raises(F.ForceFieldError, match="whole number"):
        tm.apply_overrides({"dihedrals": {"hc-c3-c3-hc": [[0.12, 1.5, 0]]}})


def test_overrides_reject_unknown_sections_and_change_nothing_on_error(fluorobutane):
    tm = _copy(fluorobutane)
    with pytest.raises(F.ForceFieldError, match="unknown section.*'charge'"):
        tm.apply_overrides({"charge": {}})
    with pytest.raises(F.ForceFieldError, match="unknown key.*'eps'"):
        tm.apply_overrides({"lj": {"opls_956": {"eps": 0.1}}})
    with pytest.raises(F.ForceFieldError):               # the LJ part is fine, the charges are not
        tm.apply_overrides({"lj": {"opls_956": {"epsilon": 0.1}}, "charges": {"types": {"opls_956": -0.3}}})
    assert tm.lj_types["opls_956"].epsilon == fluorobutane.lj_types["opls_956"].epsilon and not tm.overrides


def test_overrides_reach_the_folder_and_its_records(tmp_path, capsys):
    f = tmp_path / "arm.json"
    f.write_text(json.dumps({"source": "charge arm", "lj": {"opls_956": {"epsilon": 0.0915}},
                             "charges": {"types": {"opls_956": -0.264}, "balance": "opls_957"},
                             "dihedrals": {"F-CT-CT-HC": [0, 0, 0.35, 0]}}))
    out = tmp_path / "run"
    base = ["md", "liquid-slab", "--smiles", "FCCCC", "--packing", "lattice", "--molecules", "160", "--lateral", "30",
            "--engine", "lammps"]
    assert cli.main([*base, "-o", str(out), "--overrides", str(f)]) == 0
    params = (out / "ff.params").read_text(encoding="utf-8")
    assert "# Override: charge opls_956: -0.264 e (was -0.22); charge arm." in params
    assert re.search(r"pair_coeff 1 1 0.0915 ", params) and re.search(r"dihedral_coeff \d+ 0 0 0.35 0 ", params)
    atoms = (out / "system.data").read_text().split("Atoms # full")[1].split("Bonds")[0].split("\n")
    q = [float(line.split()[3]) for line in atoms if line.strip()]
    assert q[0] == -0.264 and q[1] == 0.064 and abs(sum(q)) < 1e-6
    assert "Overridden parameters" in (out / "README.txt").read_text(encoding="utf-8")
    comp = json.loads((out / "run.json").read_text(encoding="utf-8"))["parameterization"]["components"][0]
    assert comp["charges"] == "oplsaa-pf + overrides" and "dihedral F-CT-CT-HC" in comp["overrides"]
    tm, _cfg, _meta = L.load_folder(out)                  # a resumed segment types nothing again
    assert tm.charges[0] == pytest.approx(-0.264)
    f.write_text("[1]")
    assert cli.main([*base, "-o", str(tmp_path / "x"), "--overrides", str(f)]) == 2
    assert "not a JSON object" in capsys.readouterr().err


def test_typed_molecule_round_trips_through_json(c6f14):
    tm = F.TypedMolecule.from_dict(json.loads(json.dumps(c6f14.to_dict())))
    tm.check()
    assert tm.atom_types == c6f14.atom_types and tm.dihedrals == c6f14.dihedrals
    assert np.allclose(tm.positions, c6f14.positions, atol=1e-5)


# ------------------------------------------------------------------------------------------------ writers
LAMMPS_COMMANDS = {
    "units", "atom_style", "boundary", "bond_style", "angle_style", "dihedral_style", "improper_style",
    "special_bonds", "pair_style", "pair_modify", "read_data", "include", "kspace_style", "kspace_modify",
    "neighbor", "neigh_modify", "variable", "thermo_style", "thermo", "thermo_modify", "min_style", "minimize",
    "reset_timestep", "velocity", "timestep", "fix", "unfix", "run", "write_data", "print", "log", "compute",
    "uncompute", "change_box", "set", "restart", "if", "clear", "dump", "dump_modify",
}


def _check_input_syntax(text: str) -> None:
    lines = text.splitlines()
    cont = False
    for line in lines:
        s = line.split("#")[0].strip() if '"' not in line else line.strip()
        if not s:
            cont = False
            continue
        if not cont:
            assert s.split()[0] in LAMMPS_COMMANDS, line
        assert line.count('"') % 2 == 0, line
        assert "{" not in s.replace("${", "") and "}" in s or "{" not in s, line   # no unformatted Python braces
        cont = s.endswith("&")
    for v in set(re.findall(r"\$\{(\w+)\}", text)):
        assert re.search(rf"variable\s+{v}\s", text), f"${{{v}}} is used but never defined"


def _counts(data: str) -> dict:
    head = {}
    for kind in ("atoms", "bonds", "angles", "dihedrals", "impropers", "atom types", "bond types", "angle types",
                 "dihedral types", "improper types"):
        m = re.search(rf"^(\d+) {kind}$", data, re.M)
        head[kind] = int(m.group(1)) if m else 0
    return head


def _section_rows(data: str, name: str) -> int:
    m = re.search(rf"^{name}( #[^\n]*)?\n\n(.*?)(\n\n|\Z)", data, re.S | re.M)
    return len(m.group(2).strip().splitlines()) if m else 0


def test_write_liquid_slab_lattice(hexane, tmp_path):
    cfg = L.LiquidSlabConfig(lateral=26.0, slab_thickness=24.0, packing="lattice", dispersion="ewald")
    s = L.write_liquid_slab(hexane, tmp_path, cfg, density_estimate=0.66)
    data = (tmp_path / "system.data").read_text(encoding="utf-8")
    c = _counts(data)
    n = s.n_molecules
    assert n == round(26 * 26 * 24 / (hexane.mass / 0.66 / 6.02214076e23 * 1e24))
    assert c["atoms"] == 20 * n and c["bonds"] == 19 * n and c["angles"] == 36 * n and c["dihedrals"] == 45 * n
    assert c["atom types"] == 3 and c["bond types"] == 2 and c["angle types"] == 3 and c["dihedral types"] == 3
    assert c["impropers"] == 0 and "improper types" not in data
    for sec, k in (("Atoms", "atoms"), ("Bonds", "bonds"), ("Angles", "angles"), ("Dihedrals", "dihedrals")):
        assert _section_rows(data, sec) == c[k], sec
    mols = {int(line.split()[1]) for line in data.split("Atoms # full\n\n")[1].split("\n\n")[0].splitlines()}
    assert mols == set(range(1, n + 1))
    ff = (tmp_path / "ff.params").read_text(encoding="utf-8")
    assert len(re.findall(r"^pair_coeff (\d) \1 ", ff, re.M)) == 3
    assert "dihedral_coeff 3 1.3 -0.05 0.2 0" in ff
    for name in ("in.bulk", "in.slab", "in.run"):
        _check_input_syntax((tmp_path / name).read_text(encoding="utf-8"))
    bulk, slab = (tmp_path / "in.bulk").read_text(encoding="utf-8"), (tmp_path / "in.slab").read_text(encoding="utf-8")
    assert "pair_style      lj/long/coul/long long long ${rc}" in bulk and "pppm/disp" in slab
    # MD-LR: the slab-safe dispersion k-space (G from the cutoff, the mesh from the box), Coulomb 1e-6
    mesh = "kspace_modify   mesh/disp $(ceil(lx/v_disp_h):%.0f) $(ceil(ly/v_disp_h):%.0f) $(ceil(lz/v_disp_h):%.0f)"
    for text in (bulk, slab):
        assert "kspace_modify   gewald/disp ${disp_g} order/disp 5" in text and "force/disp" not in text
        assert "variable disp_g         index 0.230833" in text and "variable disp_h         index 2.25271" in text
        assert "mesh spacing <= 2.25 A" in text.splitlines()[2]                    # the header, in ASCII
        assert "variable kacc           index 1e-06" in text
    assert bulk.count(mesh) == 1 and slab.count(mesh) == 2            # the slab's mesh again once its box is open
    assert slab.index(mesh, slab.index(mesh) + 1) > slab.index("change_box      all z final")
    assert "tail yes" not in bulk + slab and "mix/disp" not in slab        # geometric mixing: no mix/disp geom
    assert "fix             squeeze all deform" in bulk                    # lattice start: compression stage
    assert "npt temp ${T} ${T} ${tdamp} iso ${P} ${P} ${pdamp}" in bulk
    assert "c_thermo_press[1] c_thermo_press[2] c_thermo_press[3] file pressure_tensor.txt" in slab
    assert "fix             ptens all ave/time ${p_every} 1 ${p_every}" in slab and "variable p_every        index 10" in slab
    assert "bin/1d z lower ${bin} units box" in slab and "change_box      all z final" in slab
    assert "special_bonds   lj 0 0 0.5 coul 0 0 0.5" in bulk
    meta = json.loads((tmp_path / "liquid_setup.json").read_text(encoding="utf-8"))
    assert meta["n_molecules"] == n and meta["packing"] == "lattice" and meta["molecule"]["forcefield"] == "oplsaa"
    assert all(t["source"] for t in meta["molecule"]["lj_types"].values())
    assert all(t["source"] for t in meta["molecule"]["dihedral_types"].values())
    readme = (tmp_path / "README.txt").read_text(encoding="utf-8")
    assert "lmp.exe -sf omp -pk omp 12 -in in.bulk" in readme and "no GPU version" in readme
    assert s.min_contact > 1.0


def test_cutoff_variant_has_tail_in_bulk_only(c6f14, tmp_path):
    cfg = L.LiquidSlabConfig(lateral=34.0, slab_thickness=20.0, packing="lattice", dispersion="cutoff16")
    L.write_liquid_slab(c6f14, tmp_path, cfg, density_estimate=1.67, force=True)
    bulk, slab = (tmp_path / "in.bulk").read_text(encoding="utf-8"), (tmp_path / "in.slab").read_text(encoding="utf-8")
    assert "lj/cut/coul/long ${rc}" in bulk and "variable rc             index 16" in bulk
    assert "pair_modify     mix geometric tail yes" in bulk
    assert "tail yes" not in slab and "kspace_style    pppm ${kacc}" in slab and "pppm/disp" not in slab
    assert "variable kacc           index 1e-06" in slab and "disp_h" not in slab     # 1e-5 (B's) until OPENMM-1
    readme = (tmp_path / "README.txt").read_text(encoding="utf-8")
    assert "-sf hybrid gpu omp -pk gpu 1 device_type generic pair/only on -pk omp 4 -in in.slab" in readme
    for text in (bulk, slab):                     # the guard against a GPU run without nonbonded forces
        assert "variable        qb_epair equal abs(ecoul)+abs(evdwl-etail)" in text and '"quit 3"' in text
    # MD-LR-2: an isotropic Coulomb mesh, G from the accuracy, again once the slab's box is open
    mesh = ("kspace_modify   gewald $(v_coul_g:%.8f) mesh $(ceil(lx/v_coul_h):%.0f) $(ceil(ly/v_coul_h):%.0f) "
            "$(ceil(lz/v_coul_h):%.0f)")
    for text in (bulk, slab):
        assert "variable coul_q2        index 0.03456 " in text and "variable coul_hg        index 0.47 " in text
        assert "variable coul_g         equal sqrt(-ln(${kacc}*sqrt(${rc}*vol/atoms)/(2.0*v_coul_q2)))/${rc}" in text
    assert bulk.count(mesh) == 1 and slab.count(mesh) == 2
    assert slab.index(mesh, slab.index(mesh) + 1) > slab.index("change_box      all z final")
    assert "isotropic mesh h·G ≤ 0.47 (G from the accuracy: " in readme
    meta = json.loads((tmp_path / "liquid_setup.json").read_text(encoding="utf-8"))
    assert meta["config"]["coul_grid"] == "spacing"


def test_coulomb_mesh_lines_and_old_folders(c6f14, tmp_path):
    """MD-LR-2: the rule's lines only for plain pppm with charges; coul_grid="accuracy" keeps LAMMPS' mesh; a folder
    written before MD-LR-2 (no coul_grid in its config) resumes with LAMMPS' mesh, as its in.slab ran."""
    cut = L.LiquidSlabConfig(dispersion="cutoff12").resolved()
    lines = L._kspace(c6f14, cut)
    assert lines[0] == "kspace_style    pppm ${kacc}" and lines[-1] == L.coul_mesh_lines()[0]
    assert L.mean_q2(c6f14) == pytest.approx((14 * 0.12 ** 2 + 2 * 0.36 ** 2 + 4 * 0.24 ** 2) / 20)
    acc = L.LiquidSlabConfig(dispersion="cutoff12", coul_grid="accuracy").resolved()
    assert L._kspace(c6f14, acc) == ["kspace_style    pppm ${kacc}"]
    assert acc.long_range["coul_grid"] == "accuracy" and "coul_grid" not in cut.long_range
    assert not any("coul" in x for x in L._kspace(c6f14, L.LiquidSlabConfig().resolved()))      # pppm/disp: none
    loose = L.LiquidSlabConfig(dispersion="cutoff12", kspace_accuracy=2e-3).resolved()
    assert L._kspace(c6f14, loose) == ["kspace_style    pppm ${kacc}"]                         # outside the rule
    with pytest.raises(ValueError, match="coul_grid"):
        L.LiquidSlabConfig(dispersion="cutoff12", coul_grid="iso").resolved()
    L.write_liquid_slab(c6f14, tmp_path, L.LiquidSlabConfig(lateral=34.0, slab_thickness=20.0, packing="lattice",
                                                            dispersion="cutoff16"), density_estimate=1.67, force=True)
    assert L.load_folder(tmp_path)[1].coul_grid == "spacing"
    p = tmp_path / "liquid_setup.json"
    meta = json.loads(p.read_text(encoding="utf-8"))
    del meta["config"]["coul_grid"]                                  # as written before MD-LR-2
    p.write_text(json.dumps(meta), encoding="utf-8")
    _tm, cfg, _meta = L.load_folder(tmp_path)
    assert cfg.coul_grid == "accuracy" and L._kspace(c6f14, cfg) == ["kspace_style    pppm ${kacc}"]


def test_long_range_config_resolution():
    """MD-LR: the config's long-range fields resolve per method; a cutoff that contradicts the label is refused."""
    from types import SimpleNamespace

    from quantabench.md import long_range as LR

    e = L.LiquidSlabConfig().resolved()
    assert (e.dispersion, e.cutoff, e.kspace_accuracy, e.disp_grid) == ("ewald", 12.0, 1e-6, "spacing")
    assert e.disp_gewald == pytest.approx(2.77 / 12) and e.disp_spacing == pytest.approx(0.52 / (2.77 / 12))
    e10 = L.LiquidSlabConfig(cutoff=10.0).resolved()
    assert e10.disp_gewald == pytest.approx(0.277) and e10.disp_spacing == pytest.approx(0.52 / 0.277)
    c = L.LiquidSlabConfig(dispersion="cutoff16").resolved()
    assert (c.cutoff, c.kspace_accuracy, c.disp_gewald, c.disp_spacing) == (16.0, 1e-6, None, None)
    assert L.LiquidSlabConfig(dispersion="cutoff16", cutoff=16.0).resolved().cutoff == 16.0
    with pytest.raises(ValueError, match="disagree"):
        L.LiquidSlabConfig(dispersion="cutoff16", cutoff=14.0).resolved()
    with pytest.raises(ValueError, match="disp_grid"):
        L.LiquidSlabConfig(disp_grid="auto").resolved()
    assert L.LiquidSlabConfig(kspace_accuracy=1e-5).resolved().kspace_accuracy == 1e-5     # an explicit value stays
    assert e.long_range == LR.settings("ewald")
    # accuracy mode: LAMMPS picks G and the mesh (A-fine's accuracies by default), no mesh/disp lines
    a = L.LiquidSlabConfig(disp_grid="accuracy").resolved()
    lines = L._kspace(SimpleNamespace(mixing="geometric"), a)
    assert "kspace_modify   force/disp/real 1e-05 force/disp/kspace 2e-05" in lines
    assert not any("mesh/disp" in x or "gewald/disp" in x for x in lines)
    old = L._kspace(SimpleNamespace(mixing="arithmetic"),
                    L.LiquidSlabConfig(disp_grid="accuracy", disp_real_accuracy=1e-4, disp_kspace_accuracy=2e-3,
                                       kspace_accuracy=1e-5).resolved())
    assert "kspace_modify   force/disp/real 0.0001 force/disp/kspace 0.002" in old       # the pre-MD-LR settings
    assert any(x.startswith("kspace_modify   mix/disp geom") for x in old)
    spacing = L._kspace(SimpleNamespace(mixing="arithmetic"), e)
    assert any(x.startswith("kspace_modify   mix/disp geom") for x in spacing)
    assert L._kspace(SimpleNamespace(mixing="geometric"), c) == ["kspace_style    pppm ${kacc}"]


def test_gpu_switches():
    assert L.gpu_switches(True, 4) == ["-sf", "hybrid", "gpu", "omp", "-pk", "gpu", "1", "device_type", "generic",
                                       "pair/only", "on", "-pk", "omp", "4"]
    assert L.gpu_switches(False, None) == ["-sf", "gpu", "-pk", "gpu", "1"]


def test_parse_dispersion_and_box_plan(hexane):
    assert L.parse_dispersion("ewald") == ("ewald", 12.0)
    assert L.parse_dispersion("cutoff18") == ("cutoff", 18.0)
    for bad in ("cutoff", "pme", "cutoff5"):
        with pytest.raises(ValueError):
            L.parse_dispersion(bad)
    cfg = L.LiquidSlabConfig(n_molecules=100).resolved()
    n, box = L.plan_box(hexane, 0.655, cfg)
    assert n == 100 and box[:2] == (40.0, 40.0)
    assert math.isclose(box[2] * 40 * 40 * 0.655, 100 * hexane.mass / 6.02214076e23 * 1e24)
    with pytest.raises(ValueError, match="cutoff"):
        L.plan_box(hexane, 0.655, L.LiquidSlabConfig(lateral=20.0).resolved())


def test_lattice_packing_keeps_molecules_apart(c6f14):
    pos, box = L.pack_lattice(c6f14, 50, (30.0, 30.0, 40.0), 2.0, seed=1)
    assert pos.shape == (50 * 20, 3)
    assert all(b >= t for b, t in zip(box, (30.0, 30.0, 40.0)))
    assert np.all(pos > -1e-6) and np.all(pos < np.array(box) + 1e-6)
    assert L.min_contact(pos, 20, box) >= 2.0 - 1e-6


# ----------------------------------------------------------------------------------------------- analysis
def test_unit_conversion_and_sigma_series():
    assert math.isclose(S.ATM_A_TO_MN_M, 101325.0 * 1e-10 * 1e3)
    p = np.array([[0, 5.0, -5.0, 10.0], [10, 1.0, 3.0, 12.0]])      # Pzz - (Pxx+Pyy)/2 = 10 atm both rows
    assert np.allclose(S.sigma_series(p, 200.0), 100.0 * 10.0 * 0.0101325)


def _ar1(n, phi, seed=3):
    rng = np.random.default_rng(seed)
    e = rng.normal(size=n)
    x = np.empty(n)
    x[0] = e[0]
    for i in range(1, n):
        x[i] = phi * x[i - 1] + e[i]
    return x


def test_block_average_and_statistical_inefficiency_on_ar1():
    phi, n = 0.9, 200_000
    x = _ar1(n, phi)
    g = S.statistical_inefficiency(x)
    assert abs(g - (1 + phi) / (1 - phi)) / 19.0 < 0.15                  # exact g = 19 for AR(1), φ = 0.9
    true_sem = math.sqrt(1 / (1 - phi ** 2) * 19.0 / n)
    ba = S.block_average(x, 5000)
    assert ba.n_blocks == 40 and 0.6 < ba.sem / true_sem < 1.5
    curve = S.blocking_curve(x)
    assert curve[0][1] < 0.4 * true_sem and 0.6 < curve[-6][1] / true_sem < 1.6   # rises to the plateau
    assert S.statistical_inefficiency(np.random.default_rng(1).normal(size=10_000)) < 1.3


def _tanh_profile(z, rl, rv, centre, z0, d, lz):
    dz = (z - centre + lz / 2) % lz - lz / 2
    return 0.5 * (rl + rv) - 0.5 * (rl - rv) * np.tanh(2 * (np.abs(dz) - z0) / d)


def test_profile_centring_and_tanh_fit():
    lz, zlo = 200.0, -50.0
    z = zlo + (np.arange(400) + 0.5) * 0.5
    rho = np.array([_tanh_profile(z, 1.6, 0.004, c, 45.0, 6.0, lz) for c in (140.0, 145.0, 148.0)])   # crosses zhi
    dist, rolled, centres = S.centred_profiles(z, rho, zlo, lz)
    assert np.allclose(centres, [140.0, 145.0, 148.0], atol=0.3)
    fit = S.fit_tanh(dist, rolled.mean(axis=0))
    assert abs(fit["rho_liquid"] - 1.6) < 1e-3 and abs(fit["z0"] - 45.0) < 0.3 and abs(fit["d"] - 6.0) < 0.3
    assert abs(S.unwrap_centres(np.array([190.0, 5.0]), 200.0)[1] - 205.0) < 1e-9


def _synthetic_run(folder: Path, sigma=12.0, lz=200.0, ns=6.0, settle_ns=1.0, seed=0):
    rng = np.random.default_rng(seed)
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "slab_box.txt").write_text(f"QB_SLAB lx 40 ly 40 lz {lz} zlo -50 zhi {lz - 50} dt 1 p_every 10 "
                                         f"settle_steps {int(settle_ns * 1e6)} production_steps {int(ns * 1e6)} T 298.15 rc 12 bulk_lz 100\n")
    steps = np.arange(0, int((ns + settle_ns) * 1e6), 10)
    excess = sigma / (0.5 * lz * S.ATM_A_TO_MN_M)                       # atm
    noise = _ar1(len(steps), 0.95, seed) * 30.0
    pxx = rng.normal(0, 50, len(steps))
    pyy = -pxx - 2.0 * excess                                            # (Pxx + Pyy) / 2 = -excess
    pzz = noise
    np.savetxt(folder / "pressure_tensor.txt", np.column_stack([steps, pxx, pyy, pzz]), header="TimeStep Pxx Pyy Pzz")
    z = -50 + (np.arange(400) + 0.5) * 0.5
    with open(folder / "density_profile.txt", "w") as fh:
        fh.write("# Chunk-averaged data\n# Timestep Number-of-chunks Total-count\n# Chunk Coord1 Ncount density/mass\n")
        for k, st in enumerate(range(10_000, int((ns + settle_ns) * 1e6) + 1, 10_000)):
            r = _tanh_profile(z, 1.66, 0.003, 50.0 + 0.001 * k, 48.0, 5.0, lz) + rng.normal(0, 0.005, len(z))
            fh.write(f"{st} {len(z)} 9520\n" + "".join(f"  {i + 1} {zz:.2f} 1 {rr:.6f}\n" for i, (zz, rr) in enumerate(zip(z, r))))
    b = np.column_stack([np.arange(1000, 1_000_001, 1000), rng.normal(1.66, 0.003, 1000), np.full(1000, 1.5e5),
                         np.full(1000, 40.0), np.full(1000, 40.0), np.full(1000, 95.0), np.full(1000, -1e4)])
    np.savetxt(folder / "bulk_density.txt", b)
    (folder / "liquid_setup.json").write_text(json.dumps({"config": {"dispersion": "ewald", "settle_ns": settle_ns,
                                                                     "reference_sigma": 12.23, "reference_density": 1.67},
                                                          "n_molecules": 476, "molecule": {"name": "syn"}}))


def test_analyze_synthetic_slab(tmp_path):
    _synthetic_run(tmp_path, sigma=12.0)
    r = S.analyze(tmp_path)
    s = r["sigma"]
    assert s["n_blocks"] == 6 and math.isclose(s["block_ns"], 1.0) and s["production_ns"] == pytest.approx(6.0)
    assert abs(s["mean_mN_m"] - 12.0) < 4 * s["sem_mN_m"] and 0 < s["sem_mN_m"] < 1.0
    assert s["statistical_inefficiency"] > 5
    d = r["density"]
    assert abs(d["plateau_g_cm3"] - 1.66) < 0.002 and abs(d["tanh_fit"]["z0"] - 48.0) < 0.3
    assert d["vapour_g_cm3"] < 0.01 and abs(d["centre_drift_A"]) < 1.0
    assert abs(r["bulk"]["density_g_cm3"] - 1.66) < 0.002
    assert {c["check"] for c in r["checks"]} >= {"production length", "slab centre at the bulk density", "slab drift"}
    assert r["reference"]["sigma_mN_m"] == 12.23
    js, md = S.write_report(tmp_path, r)
    assert json.loads(js.read_text(encoding="utf-8"))["sigma"]["mean_mN_m"] == s["mean_mN_m"]
    assert "**σ (mN/m)**" in md.read_text(encoding="utf-8")
    r2 = S.analyze(tmp_path, skip_ns=4.0)                                    # 3 ns left: 4 shorter blocks
    assert r2["sigma"]["n_blocks"] == 4 and any("rough error bar" in n for n in r2["notes"])


def test_the_report_carries_md_test_areas_sigma(tmp_path):
    """SIGMA-TA: once md test-area has written test_area.json, md surface-tension reports its σ beside the headline."""
    _synthetic_run(tmp_path, sigma=12.0)
    assert "sigma_test_area_frames" not in S.analyze(tmp_path)
    ta = {"sigma": {"mean_mN_m": 12.4, "sem_mN_m": 0.9, "n_frames": 6001}, "epsilon": 2e-4, "engine": "lammps",
          "checks": [{"check": "the +dA and -dA estimates agree", "ok": True}]}
    (tmp_path / "test_area.json").write_text(json.dumps(ta), encoding="utf-8")
    r = S.analyze(tmp_path)
    t = r["sigma_test_area_frames"]
    assert (t["mean_mN_m"], t["n_frames"], t["epsilon"], t["plus_minus_ok"]) == (12.4, 6001, 2e-4, True)
    assert t["vs_sigma"]["diff_mN_m"] == pytest.approx(12.4 - r["sigma"]["mean_mN_m"])
    md = S.format_report(r)
    assert "σ by test-area on the saved frames (md test-area, ε 0.0002, lammps) | 12.40 ± 0.90 (6001 frames; ± agree)" in md
    assert json.loads(S.write_report(tmp_path, r)[0].read_text(encoding="utf-8"))["sigma_test_area_frames"]["n_frames"] == 6001
    (tmp_path / "test_area.json").write_text("not json", encoding="utf-8")
    assert "sigma_test_area_frames" not in S.analyze(tmp_path)              # an unreadable file is left out


def test_tail_integral_limits_and_quadrature():
    rc = 12.0
    assert S.tail_integral(rc, 0.0) == pytest.approx(1.0 / (8.0 * rc * rc))
    assert S.tail_integral(rc, 1e-3) == pytest.approx(1.0 / (8.0 * rc * rc), rel=1e-3)   # thin interface -> sharp
    # a diffuse interface lowers the tail; checked against an adaptive double integral of the same expression
    from scipy import integrate

    w = 5.14
    ref, _ = integrate.dblquad(lambda r, s: (3 * s**3 - s) / np.tanh(r * s / w) / r**3, 1e-9, 1.0,
                               lambda s: rc, lambda s: 4000.0)
    assert S.tail_integral(rc, w) == pytest.approx(ref, rel=2e-4)
    assert 0.78 < S.tail_integral(rc, w) * 8 * rc * rc < 0.80


def test_lj_tail_sigma_sharp_limit_and_mixing():
    # one LJ type, sharp interface: (3π/2) ε σ⁶ ρ² / rc² (Fowler's formula with g = 1 beyond rc)
    t = [S.LJType(1, 0.2, 3.5, 16.0, 100)]
    rho_g, rc = 0.5, 10.0
    n = rho_g * S.AVOGADRO * 1e-24 / 16.0
    expect = 1.5 * math.pi * 0.2 * 3.5**6 * n * n / rc**2 * S.KCAL_MOL_A2_TO_MN_M
    assert S.lj_tail_sigma(t, rho_g, 0.0, rc, 0.0) == pytest.approx(expect)
    assert S.lj_tail_sigma(t, rho_g, rho_g, rc, 0.0) == 0.0
    # only the composition matters, not the system size; the vapour lowers Δρ
    t2 = [S.LJType(1, 0.2, 3.5, 16.0, 7)]
    assert S.lj_tail_sigma(t2, rho_g, 0.1, rc, 4.0) == pytest.approx(S.lj_tail_sigma(t, 0.6, 0.2, rc, 4.0))
    two = [S.LJType(1, 0.05, 2.9, 19.0, 14), S.LJType(2, 0.07, 3.5, 12.0, 6)]
    geo = S.lj_tail_sigma(two, 1.6, 0.0, 12.0, 5.0)
    ari = S.lj_tail_sigma(two, 1.6, 0.0, 12.0, 5.0, mixing="arithmetic")
    assert ari > geo                                       # (a+b)/2 >= √(ab), and σ enters as σ⁶
    same = S.lj_tail_sigma(two, 1.6, 0.0, 12.0, 5.0, pairs={(1, 2): (math.sqrt(0.05 * 0.07), math.sqrt(2.9 * 3.5))})
    assert same == pytest.approx(geo)


def _cutoff_files(folder: Path, mix: str = "geometric") -> None:
    setup = json.loads((folder / "liquid_setup.json").read_text(encoding="utf-8"))
    setup["config"]["dispersion"] = "cutoff12"
    (folder / "liquid_setup.json").write_text(json.dumps(setup), encoding="utf-8")
    (folder / "ff.params").write_text("# test\npair_coeff 1 1 0.053 2.95  # F\npair_coeff 2 2 0.066 3.5  # C\n"
                                      "bond_coeff 1 367 1.332\n", encoding="utf-8")
    (folder / "in.slab").write_text(f"pair_style      lj/cut/coul/long ${{rc}}\npair_modify     mix {mix}  # no tail\n",
                                    encoding="utf-8")
    atoms = "".join(f"{i + 1} 1 {2 if i % 10 < 3 else 1} 0.0 0 0 0\n" for i in range(200))     # 3 C : 7 F
    (folder / "system.data").write_text("LAMMPS data file\n\n200 atoms\n2 atom types\n\nMasses\n\n1 18.998  # F\n"
                                        f"2 12.011  # C\n\nAtoms # full\n\n{atoms}\nBonds\n\n1 1 1 2\n", encoding="utf-8")


def test_analyze_cutoff_slab_adds_the_lj_tail(tmp_path):
    _synthetic_run(tmp_path, sigma=8.0)
    r0 = S.analyze(tmp_path)                                               # ewald: no tail
    assert "tail" not in r0["sigma"]
    _cutoff_files(tmp_path)
    types, mixing, pairs = S.read_lj_types(tmp_path)
    assert [(t.index, t.count) for t in types] == [(1, 140), (2, 60)] and mixing == "geometric" and not pairs
    r = S.analyze(tmp_path)
    s, fit = r["sigma"], r["density"]["tanh_fit"]
    assert s["tail"]["w_A"] == pytest.approx(0.5 * fit["d"]) and s["tail"]["rc_A"] == 12.0
    assert 0 < s["tail"]["mN_m"] < s["tail"]["sharp_interface_mN_m"]
    assert s["corrected_mN_m"] == pytest.approx(s["mean_mN_m"] + s["tail"]["mN_m"])
    assert r["reference"]["sigma_corrected_rel"] == pytest.approx((s["corrected_mN_m"] - 12.23) / 12.23)
    md = S.format_report(r)
    assert "σ + LJ tail beyond 12 Å" in md and "with the tail" in md
    assert any("the LJ beyond rc adds" in n for n in r["notes"])
    (tmp_path / "ff.params").unlink()                                      # no force field: the old note
    r2 = S.analyze(tmp_path)
    assert "tail" not in r2["sigma"] and any("Ismail" in n for n in r2["notes"])


def test_read_lj_types_refuses_what_it_cannot_correct(tmp_path):
    _synthetic_run(tmp_path)
    _cutoff_files(tmp_path, mix="sixthpower")
    assert S.read_lj_types(tmp_path) is None
    _cutoff_files(tmp_path)
    (tmp_path / "in.slab").write_text("pair_style      buck/coul/long 12\n", encoding="utf-8")
    assert S.read_lj_types(tmp_path) is None


def test_cli_liquid_slab_and_surface_tension(tmp_path):
    out = tmp_path / "hex"
    assert cli.main(["md", "liquid-slab", "--smiles", HEXANE, "--name", "hexane", "-o", str(out), "--lateral", "26",
                     "--thickness", "20", "--packing", "lattice", "--dispersion", "cutoff12", "--sigma-ref", "17.9",
                     "--engine", "lammps", "--force"]) == 0
    meta = json.loads((out / "liquid_setup.json").read_text(encoding="utf-8"))
    assert (out / "in.slab").is_file() and meta["config"]["reference_sigma"] == 17.9
    lr = meta["long_range"]          # an explicit choice wins; the recommendation (whatever this machine) differs
    assert meta["config"]["dispersion"] == "cutoff12" and lr["chosen_by"] == "user" and lr["differences"]
    assert any("4.7 %" in w for w in lr["warnings"]) and lr["recommendation"]["summary"].startswith("Recommended")
    assert cli.main(["md", "liquid-slab", "--smiles", "CCO", "--ff", "oplsaa", "-o", str(tmp_path / "x")]) == 2  # OPLS rules
    assert cli.main(["md", "liquid-slab", "--smiles", "ClCCl", "-o", str(tmp_path / "y")]) == 2   # oplsaa-pf too (FF-1b)
    assert cli.main(["md", "liquid-slab", "--list-ff"]) == 0
    _synthetic_run(tmp_path / "syn")
    assert cli.main(["md", "surface-tension", str(tmp_path / "syn")]) == 0
    assert (tmp_path / "syn" / "surface_tension.md").is_file()
    assert cli.main(["md", "surface-tension", str(tmp_path)]) == 2           # no slab_box.txt


def test_cli_long_range_options(tmp_path, capsys):
    """MD-LR: without a choice the recommendation for the stated machine is used and printed; explicit options win
    and both are shown; contradictory options are refused."""
    # LAMMPS' recommendations: the default engine depends on this computer's GPU since 2026-11-24 (OpenMM where
    # OpenMM has one)
    base = ["md", "liquid-slab", "--smiles", HEXANE, "--name", "hexane", "--lateral", "34", "--thickness", "16",
            "--packing", "lattice", "--engine", "lammps"]
    base.append("--force")          # toy boxes: the cutoff reaches half the bulk box (SIM-3)

    def setup(name):
        return json.loads((tmp_path / name / "liquid_setup.json").read_text(encoding="utf-8"))

    assert cli.main([*base, "-o", str(tmp_path / "gpu"), "--gpu", "yes"]) == 0
    out = capsys.readouterr().out
    assert "Recommended for this setup: 16 Å LJ cutoff + tail correction on the GPU because" in out
    assert "Using it:" in out
    m = setup("gpu")
    assert m["config"]["dispersion"] == "cutoff16" and m["config"]["kspace_accuracy"] == 1e-6
    assert m["long_range"]["chosen_by"] == "recommendation" and not m["long_range"]["differences"]
    readme = (tmp_path / "gpu" / "README.txt").read_text(encoding="utf-8")
    assert "LONG-RANGE SETTINGS" in readme and "Chosen (recommendation)" in readme and "provisional" not in readme

    assert cli.main([*base, "-o", str(tmp_path / "cpu"), "--gpu", "no"]) == 0
    out = capsys.readouterr().out
    assert "full long-range dispersion (pppm/disp, 12 Å real space) on the CPU because" in out
    assert setup("cpu")["config"]["dispersion"] == "ewald"

    assert cli.main([*base, "-o", str(tmp_path / "mine"), "--gpu", "yes", "--long-range", "ewald", "--cutoff", "14",
                     "--disp-accuracy", "1e-4", "2e-3", "--coulomb-accuracy", "1e-5"]) == 0
    out = capsys.readouterr().out
    assert "Your choice: full long-range dispersion: lj/long/coul/long 14 Å" in out
    assert "It differs from the recommendation in: method: ewald (recommended: cutoff)" in out
    assert "2 x 2 x 8" in out                                     # the loose-accuracy warning
    c = setup("mine")["config"]
    assert (c["dispersion"], c["cutoff"], c["disp_grid"], c["disp_kspace_accuracy"]) == ("ewald", 14.0, "accuracy", 2e-3)
    assert "force/disp/real 0.0001 force/disp/kspace 0.002" in (tmp_path / "mine" / "in.slab").read_text(encoding="utf-8")

    assert cli.main([*base, "-o", str(tmp_path / "ref"), "--gpu", "yes", "--purpose", "reference"]) == 0
    assert setup("ref")["config"]["dispersion"] == "ewald" and "the GPU stays idle" in capsys.readouterr().out

    for bad in (["--dispersion", "cutoff16", "--cutoff", "14"], ["--long-range", "cutoff", "--disp-spacing", "2"],
                ["--long-range", "pme"], ["--cutoff", "40"], ["--dispersion", "cutoff16", "--long-range", "ewald"],
                ["--disp-grid", "spacing", "--disp-accuracy", "1e-5", "2e-5"],
                ["--long-range", "ewald", "--coulomb-mesh", "accuracy"], ["--disp-spacing", "2", "--coulomb-mesh", "spacing"]):
        assert cli.main([*base, "-o", str(tmp_path / "bad"), "--gpu", "no", *bad]) == 2, bad
    # MD-LR-2: LAMMPS' own Coulomb mesh on request (it implies the cutoff method), with the warning
    assert cli.main([*base, "-o", str(tmp_path / "lmesh"), "--gpu", "yes", "--coulomb-mesh", "accuracy"]) == 0
    out = capsys.readouterr().out
    assert "It differs from the recommendation in: Coulomb mesh: accuracy (recommended: spacing)" in out
    assert "1.5 times coarser along z" in (tmp_path / "lmesh" / "README.txt").read_text(encoding="utf-8")
    c = setup("lmesh")["config"]
    assert (c["dispersion"], c["coul_grid"]) == ("cutoff16", "accuracy")
    assert "coul_g" not in (tmp_path / "lmesh" / "in.slab").read_text(encoding="utf-8")


def test_md_modules_import_without_heavy_dependencies():
    code = ("import sys; import quantabench.md.long_range; "
            "assert 'numpy' not in sys.modules, 'md.long_range must stay pure Python'; "
            "import quantabench.md.liquid, quantabench.md.forcefield, quantabench.md.surface_tension, "
            "quantabench.md.bench, quantabench.cli_md; "
            "print(any(m in sys.modules for m in ('lammps', 'torch', 'openff', 'parmed')))")
    src = str(Path(L.__file__).resolve().parents[2])
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=60,
                         env={**os.environ, "PYTHONPATH": src})
    assert out.returncode == 0, out.stderr
    assert out.stdout.strip() == "False"


# --------------------------------------------------------------------------------------- LAMMPS and AmberTools
@pytest.mark.parametrize("dispersion", ["ewald", "cutoff12"])
def test_lammps_smoke_run(hexane, tmp_path, dispersion):
    """A few hundred steps of every stage on a tiny box: the inputs parse and run, the slab opens with whole
    molecules, and the analysis gives a finite σ (not a result: far too short)."""
    pytest.importorskip("lammps")
    # aligned (SLAB-START-1): a random-orientation lattice starts at about a fifth of the density, and the 0.2 ps
    # compression below is too violent for it (the blow-up guard stops it; with the LAMMPS Python module its
    # "quit 3" ends this process)
    cfg = L.LiquidSlabConfig(lateral=25.5, slab_thickness=18.0, packing="lattice", dispersion=dispersion,
                             thermo_every=100, dump_every=0, orientation="aligned")
    s = L.write_liquid_slab(hexane, tmp_path, cfg, density_estimate=0.66, force=True)    # a toy box (SIM-3)
    L.run_liquid_slab(tmp_path, variables=dict(warmup_ps=0.1, compress_ps=0.2, bulk_ns=0.0003, settle_ns=0.0001,
                                               production_ns=0.0003, prof_every=10, prof_repeat=10, prof_freq=100))
    for name in ("bulk_final.data", "slab_final.data", "pressure_tensor.txt", "density_profile.txt", "slab_box.txt"):
        assert (tmp_path / name).is_file(), name
    box = S.read_slab_box(tmp_path / "slab_box.txt")
    assert math.isclose(box["lz"], box["bulk_lz"] + 2 * 50.0, rel_tol=1e-6)
    from quantabench.md.lammps import read_data_atoms

    d = read_data_atoms(tmp_path / "slab_final.data")
    lens = np.array([box["lx"], box["ly"], box["lz"]])
    unwrapped = d["x"] + d["image"] * lens
    for m in range(1, s.n_molecules + 1):          # every molecule whole: its atoms within a few Å of each other
        xyz = unwrapped[d["mol"] == m]
        assert np.ptp(xyz, axis=0).max() < 12.0
    r = S.analyze(tmp_path, skip_ns=0.0)
    assert math.isfinite(r["sigma"]["mean_mN_m"]) and r["performance_ns_day"]["slab"] > 0
    if dispersion == "ewald":         # MD-LR: G from the cutoff, the slab's mesh from its opened box
        from quantabench.md import long_range as LR

        log = (tmp_path / "log.slab").read_text(encoding="utf-8")
        g = [float(x) for x in re.findall(r"Dispersion G vector \(1/distance\)\s*=\s*(\S+)", log)]
        grids = [tuple(int(v) for v in m) for m in re.findall(r"Dispersion grid = (\d+) (\d+) (\d+)", log)]
        assert g and all(x == pytest.approx(2.77 / 12, rel=1e-5) for x in g)
        assert grids[-1] == LR.disp_mesh((box["lx"], box["ly"], box["lz"]), s.config.disp_spacing)
        assert grids[-1][2] > 4 * grids[0][2]                      # the bulk box's mesh before the box opened
    else:                             # MD-LR-2: G from the accuracy, pinned; an isotropic Coulomb mesh for the slab box
        from quantabench.md import long_range as LR

        log = (tmp_path / "log.slab").read_text(encoding="utf-8")
        g = [float(x) for x in re.findall(r"G vector \(1/distance\)\s*=\s*(\S+)", log)]
        grids = [tuple(int(v) for v in m) for m in re.findall(r"grid = (\d+) (\d+) (\d+)", log)]
        lbox = (box["lx"], box["ly"], box["lz"])
        want = LR.coulomb_gewald(s.config.kspace_accuracy, s.config.cutoff, s.n_atoms, math.prod(lbox),
                                 L.mean_q2(hexane) * s.n_atoms)
        assert g[-1] == pytest.approx(want, rel=1e-6) and grids[-1] == LR.coulomb_mesh(lbox, want)
        hg = [x / n * g[-1] for x, n in zip(lbox, grids[-1])]
        assert max(hg) <= LR.COUL_H_G and grids[-1][2] > 4 * grids[0][2]


@pytest.mark.external
@pytest.mark.parametrize("ff", ["openff", "gaff2"])
def test_crosscheck_backends(ff):
    ok, why = F.backend_available(ff)
    if not ok:
        pytest.skip(why)
    if ff == "openff" and subprocess.run([F.driver_python(), "-c", "import openff.interchange"],
                                         capture_output=True).returncode != 0:
        pytest.skip("no OpenFF in the AmberTools environment")
    tm = F.type_molecule(C6F14, "C6F14", ff)
    assert abs(tm.net_charge) < 1e-9 and tm.mixing == "arithmetic"
    assert tm.special_lj[2] == pytest.approx(0.5) and tm.special_coul[2] == pytest.approx(1 / 1.2)
    assert len(tm.bonds) == 19 and len(tm.angles) == 36 and len(tm.dihedrals) >= 45
    assert all(t.source for t in tm.lj_types.values()) and tm.versions.get("ambertools")
    q = tm.charges[[i for i, e in enumerate(tm.elements) if e == "F"]]
    assert np.all(q < 0)
