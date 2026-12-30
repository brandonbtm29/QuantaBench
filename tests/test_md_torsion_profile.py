"""A force field's torsion profiles against relaxed scans (``md.torsion_profile``, ``ff torsion``): the energy model against OpenMM and
against its own slopes, the angles and their signs, the full circle, and the scan files of a user with mistakes in them.

The scans made here have plainly made-up energies. The shipped ones are the public perfluoroether scans."""

import argparse
import copy
import dataclasses
import importlib.util
import itertools
import json
import math
from pathlib import Path

import numpy as np
import pytest
from rdkit.Chem import rdMolTransforms

from quantabench import cli_ff_fit
from quantabench.md import forcefield as F
from quantabench.md import torsion_profile as T

ROOT = Path(__file__).resolve().parents[1]
PROPYL = "FC(F)(F)C(F)(F)C(F)(F)OC(F)(F)F"            # CF3CF2CF2OCF3, scan A
ETHYL = "FC(F)(F)C(F)(F)OC(F)(F)F"                    # CF3CF2OCF3, scans E and G


def ff(*argv) -> int:
    """``quantabench-cli ff ...`` with these two commands only."""
    p = argparse.ArgumentParser(prog="quantabench-cli ff")
    cli_ff_fit.register(p.add_subparsers(dest="ff_command", required=True))
    args = p.parse_args([str(a) for a in argv])
    return args.func(args)


def made(smiles: str, torsion, phis, energy=lambda p: 1.0 - math.cos(math.radians(p)), start=()) -> dict:
    """An entry of a scan file: the molecule's own conformer with the torsion turned, and made-up energies. ``start``: other torsions, (atoms, angle)."""
    mol = F.prepare_molecule(smiles)
    xyz = []
    for p in phis:
        conf = copy.deepcopy(mol).GetConformer()
        for quad, angle in [*start, (torsion, p)]:
            rdMolTransforms.SetDihedralDeg(conf, *quad, float(angle))
        xyz.append(np.round(conf.GetPositions(), 5).tolist())
    return {"smiles": smiles, "torsion": list(torsion), "phi": list(phis), "energy_kcal": [energy(p) for p in phis],
            "elements": [a.GetSymbol() for a in mol.GetAtoms()], "xyz": xyz}


def written(tmp_path, **scans) -> Path:
    p = tmp_path / "scans.json"
    p.write_text(json.dumps({"level": "made up", "scans": scans}), encoding="utf-8")
    return p


@pytest.fixture(scope="module")
def shipped():
    return T.shipped().scans


@pytest.fixture(scope="module")
def published():
    return F.type_molecule(PROPYL, ff="oplsaa-pf", ether_torsions="black2017")


def _fourier(tm):
    """``tm`` with every OPLS torsion written as a Fourier series."""
    types = {k: dataclasses.replace(t, style="fourier", coeffs=tuple(v for n, phase, kk in T.torsion_series(t.style, t.coeffs) for v in (kk, n, phase)))
             for k, t in tm.dihedral_types.items()}
    return dataclasses.replace(tm, dihedral_types=types)


# ------------------------------------------------------------------------------------------------ the energy
@pytest.mark.parametrize("case", ["phases", "ring, impropers and arithmetic mixing", "an ion"])
def test_the_slopes_are_those_of_the_energy_and_the_parts_add_up(case, published):
    if case == "phases":
        tm, torsion = published, (1, 4, 7, 10)
    elif case == "an ion":
        tm, torsion = F.type_molecule("[O-]C(=O)C(F)(F)F", ff="oplsaa-pf", ions=True), (0, 1, 3, 4)
    else:
        tm, torsion = dataclasses.replace(F.type_molecule("CCc1ccccc1", ff="oplsaa-pf"), mixing="arithmetic"), (0, 1, 2, 3)
        assert tm.impropers
    m = T.GasModel(tm, torsion)
    x = np.asarray(tm.positions) + np.random.default_rng(3).normal(scale=0.05, size=(tm.n_atoms, 3))
    g, h = m.gradient(x), 1e-5
    shifted = np.repeat(x[None], 6 * tm.n_atoms, axis=0)
    for k, (a, c) in enumerate(itertools.product(range(tm.n_atoms), range(3))):
        shifted[2 * k, a, c] += h
        shifted[2 * k + 1, a, c] -= h
    e = m.energies(shifted)
    assert np.abs((e[::2] - e[1::2]) / (2 * h) - g.ravel()).max() < 1e-5
    parts = m.parts(x)
    assert sum(parts.values()) == pytest.approx(m.energy(x), abs=1e-9)
    assert {"bonds", "angles", "impropers", "1-4 Lennard-Jones", "1-4 Coulomb", "Lennard-Jones beyond 1-4", "Coulomb beyond 1-4"} <= set(parts)
    assert {k.removeprefix("torsion ") for k in parts if k.startswith("torsion ")} == {k.split(":")[0] for k in tm.dihedral_types}
    assert (parts["impropers"] > 0) == bool(tm.impropers)


def test_torsions_with_phase_angles_have_the_sign_everyone_uses(published):
    """The published C-C-C-O term is K [1 + cos(nφ - phase)] with φ as RDKit, LAMMPS and OpenMM measure it: trans is 180, clockwise positive."""
    m = T.GasModel(published, (1, 4, 7, 10))
    mol = F.prepare_molecule(PROPYL)
    conf = mol.GetConformer()
    for angle in (-150.0, -37.0, 20.0, 95.0, 180.0):
        rdMolTransforms.SetDihedralDeg(conf, 1, 4, 7, 10, angle)
        x = conf.GetPositions()
        assert T.wrap(T.dihedral(x, (1, 4, 7, 10)) - angle) == pytest.approx(0.0, abs=1e-6)
        want: dict = {}
        for i, j, k, l_, label in published.dihedrals:
            phi = math.radians(rdMolTransforms.GetDihedralDeg(conf, i, j, k, l_))
            c = published.dihedral_types[label].coeffs
            want[label] = want.get(label, 0.0) + sum(c[q] * (1.0 + math.cos(c[q + 1] * phi - math.radians(c[q + 2]))) for q in range(0, len(c), 3))
        parts = m.parts(x)
        assert {k: parts["torsion " + k] for k in want} == pytest.approx(want, abs=1e-6)
    phases = published.dihedral_types["pfe OS-CF-CF-CF"].coeffs[2::3]
    assert any(p % 180 for p in phases)                                          # so the test above can tell a wrong sign


def test_the_ways_to_write_a_torsion_are_the_same_energy():
    tm = F.type_molecule("CCCCO", ff="oplsaa-pf")
    a, b = T.GasModel(tm, (1, 2, 3, 4)), T.GasModel(_fourier(tm), (1, 2, 3, 4))
    x = np.asarray(tm.positions) + np.random.default_rng(1).normal(scale=0.03, size=(tm.n_atoms, 3))
    assert a.energy(x) == pytest.approx(b.energy(x), abs=1e-9) and np.allclose(a.gradient(x), b.gradient(x), atol=1e-9)
    assert T.torsion_series("opls", (1.0, 2.0, 0.0, 4.0)) == [(1, 0.0, 0.5), (2, 180.0, 1.0), (4, 180.0, 2.0)]
    assert T.torsion_series("cvff", (1.1, -1, 2)) == [(2, 180.0, 1.1)] and T.torsion_series("harmonic", (0.2, 1, 3)) == [(3, 0.0, 0.2)]
    assert T.torsion_series("fourier", (0.5, 2, 30.0, 0.0, 3, 10.0)) == [(2, 30.0, 0.5)]
    for style, coeffs in (("class2", (1, 2, 3)), ("cvff", (1.0, 0.5, 2))):
        with pytest.raises(ValueError, match=style):
            T.torsion_series(style, coeffs)


def test_what_the_model_does_not_know_is_refused(published):
    bond = next(iter(published.bond_types))
    morse = {**published.bond_types, bond: dataclasses.replace(published.bond_types[bond], style="morse")}
    for change, why in (({"bond_types": morse}, "bond style 'morse'"), ({"mixing": "sixthpower"}, "mixing rule 'sixthpower'"),
                        ({"special_lj": (0.0, 1.0, 0.5)}, "one or two bonds apart")):
        with pytest.raises(ValueError, match=why):
            T.GasModel(dataclasses.replace(published, **change), (1, 4, 7, 10))
    for torsion, why in (((1, 4, 7, 99), "not four different atoms"), ((1, 4, 4, 7), "not four different atoms"), ((1, 4, 10, 7), "not a chain: atoms 4 and 10")):
        with pytest.raises(ValueError, match=why):
            T.GasModel(published, torsion)


def test_the_small_matrices_are_inverted_without_threads():
    rng = np.random.default_rng(0)
    for n in (4, 9, 10, 36):
        b, k = rng.normal(size=(3, 2 * n, n)), rng.uniform(1.0, 300.0, (2 * n, 1))
        a = T._squares(b, k) + 5.0 * np.eye(n)
        assert np.allclose(a, np.einsum("gti,tq,gtj->gij", b, k, b) + 5.0 * np.eye(n))
        assert np.allclose(T._inverse(a) @ a, np.eye(n), atol=1e-9)


# ------------------------------------------------------------------------------------------------ against OpenMM
def _script():
    spec = importlib.util.spec_from_file_location("ether_torsions", ROOT / "scripts" / "ether_torsions.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.mark.parametrize("name", ["A", "C"])
def test_openmm_gives_the_same_energies_and_ends_in_the_same_place(name, shipped):
    pytest.importorskip("openmm")
    s, script = shipped[name], _script()
    for which in ("black2017", "refit2026"):
        theirs = script.Model(s.smiles, s.torsion, which)
        ours = T.GasModel(theirs.tm, s.torsion)
        a, b = ours.parts(s.xyz[2]), theirs.energy(s.xyz[2], True)
        assert {k: v for k, v in a.items() if k != "impropers"} == pytest.approx(b, abs=1e-6)
        for k in (0, 3, len(s.phi) - 1):
            assert ours.relax(s.xyz[k], s.phi[k])[0] == pytest.approx(theirs.relax(s.xyz[k], s.phi[k])[0], abs=2e-3), (which, k)


def test_openmm_agrees_on_impropers_and_arithmetic_mixing():
    """OpenMM's own mixing rule is the arithmetic one, so its ``NonbondedForce`` does the pairs here."""
    mm = pytest.importorskip("openmm")
    tm = dataclasses.replace(F.type_molecule("CCc1ccccc1", ff="oplsaa-pf"), mixing="arithmetic", special_coul=(0.0, 0.0, 0.8333))
    kj = 4.184
    system, pairs, turns = mm.System(), mm.NonbondedForce(), mm.PeriodicTorsionForce()
    for t, q in zip(tm.atom_types, tm.charges):
        lj = tm.lj_types[t]
        system.addParticle(lj.mass)
        pairs.addParticle(q, lj.sigma / 10, lj.epsilon * kj)
    pairs.createExceptionsFromBonds([b[:2] for b in tm.bonds], tm.special_coul[2], tm.special_lj[2])
    for terms, types in ((tm.dihedrals, tm.dihedral_types), (tm.impropers, tm.improper_types)):
        for i, j, k, l_, label in terms:
            for n, phase, kk in T.torsion_series(types[label].style, types[label].coeffs):
                turns.addTorsion(i, j, k, l_, n, math.radians(phase), kk * kj)
    turns.setForceGroup(1)
    system.addForce(pairs)
    system.addForce(turns)
    ctx = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    x = np.asarray(tm.positions) + np.random.default_rng(2).normal(scale=0.04, size=(tm.n_atoms, 3))
    ctx.setPositions(x / 10)
    by = [ctx.getState(getEnergy=True, groups={g}).getPotentialEnergy()._value / kj for g in (0, 1)]
    p = T.GasModel(tm, (0, 1, 2, 3)).parts(x)
    assert sum(v for k, v in p.items() if "Lennard" in k or "Coulomb" in k) == pytest.approx(by[0], abs=1e-5)
    assert sum(v for k, v in p.items() if k.startswith("torsion ") or k == "impropers") == pytest.approx(by[1], abs=1e-6)


# ------------------------------------------------------------------------------------------------ relaxing
def test_the_held_angle_wraps_round():
    tm = F.type_molecule("CCCCO", ff="oplsaa-pf")
    m = T.GasModel(tm, (1, 2, 3, 4))
    x = np.asarray(tm.positions)
    e, y = zip(*(m.relax(x, p) for p in (180.0, -180.0, 540.0)))
    assert e[1] == pytest.approx(e[0], abs=1e-4) and e[2] == pytest.approx(e[0], abs=1e-4)
    _e, a = m.relax(x, 177.0)
    _e, b = m.relax(a, -177.0)                                                    # six degrees on, not 354 back
    assert T.dihedral(b, m.torsion) == pytest.approx(-177.0, abs=0.3) and np.abs(b - a).max() < 0.5
    g = m.gradient(y[0])
    assert np.abs(g).max() < 3.0                                                  # what is left is the hold's own pull on the torsion
    assert m.energy(y[0]) == pytest.approx(e[0], abs=1e-12)                       # and its energy is not in the result
    many, _x = m.relax_many([x] * 3, (180.0, 60.0, 0.0))
    assert many == pytest.approx([m.relax(x, p)[0] for p in (180.0, 60.0, 0.0)], abs=1e-4)


#: docs/FORCEFIELDS.md, kcal/mol: the highest barrier with the published set and the refit, and the rms from quantum chemistry
DOCS = {"A": ((10.5, 3.4), (2.00, 0.15)), "E": ((8.8, 4.1), (2.03, 0.05)), "C": ((53.0, 5.4), (17.68, 0.33)), "G": ((4.5, 0.5), (1.05, 0.14))}


@pytest.mark.parametrize("name", list(DOCS))
def test_the_numbers_are_those_of_the_documentation(name, shipped):
    s = shipped[name]
    sets = T.default_sets(s)
    assert [p.ether_torsions for p in sets] == ["black2017", "refit2026"]
    old, new = (T.profile(s, p) for p in sets)
    highest, rms = DOCS[name]
    assert (max(old.energy), max(new.energy)) == pytest.approx(highest, abs=0.06)
    assert (old.circle_rms, new.circle_rms) == pytest.approx(rms, abs=0.02)
    assert old.phi[0] == -180.0 and old.phi[-1] == 180.0 and old.energy[0] == old.energy[-1] and len(old.phi) == 25 and min(old.energy) == 0.0
    assert old.uneven > 0.4 and new.uneven < 0.05                                  # phase angles: +φ and -φ differ
    assert not any(old.moved) and not any(new.moved) and new.rms < 0.35 and new.label == "OPLS-AA/PF with refit2026 ether torsions"
    assert new.highest == max(new.at_reference) and new.reference_highest == max(s.energy) and min(new.at_reference) == 0.0
    assert {t[0].split(" ")[-1] for t in new.terms} == {t[0].split(" ")[-1] for t in old.terms} and all(t[2] for t in new.terms)


def test_a_longer_molecule_has_a_conformer_of_its_own(shipped):
    s = shipped["D"]
    p = T.profile(s, T.default_sets(s)[1])
    assert p.own_conformer.startswith("C-C-C-C (1-4-7-10) at ") and p.own_lower == pytest.approx(0.64, abs=0.05)
    assert max(p.at_reference) == pytest.approx(4.2, abs=0.05)                    # "the barrier is 4.2" in the conformer of the scan
    text = " ".join(T.remarks(s, p))
    assert "own lowest conformer is not the scan's" in text and "2.7 kJ/mol lower" in text


def test_a_relaxation_that_ends_in_another_conformer_is_named(tmp_path):
    """Pentane with its other C-C-C-C cis: nothing holds it in the relaxation, so it leaves."""
    s = T.read_scans(written(tmp_path, a=made("CCCCC", (0, 1, 2, 3), (60, 120), start=[((1, 2, 3, 4), 0.0)]))).scans["a"]
    p = T.profile(s, T.ParameterSet("x"), full=False)
    assert all(m.startswith("C-C-C-C (1-2-3-4) at ") and m.endswith("° instead of 0°") for m in p.moved) and p.phi == () and p.circle_rms is None
    text = T.table_text(s, [p])
    assert "these points do not test the torsion alone" in text and "* marks a point that left the scan's conformer" in text and "*\n" in text
    good = T.read_scans(written(tmp_path, a=made("CCCCC", (0, 1, 2, 3), (60, 120, 180)))).scans["a"]
    assert not any(T.profile(good, T.ParameterSet("x"), full=False).moved)


def test_a_methyl_that_turns_is_no_other_conformer(tmp_path):
    s = T.read_scans(written(tmp_path, a=made("CCCC", (0, 1, 2, 3), (60, 180), start=[((4, 0, 1, 2), 0.0)]))).scans["a"]
    assert not any(T.profile(s, T.ParameterSet("x"), full=False).moved)            # it moves by 60 degrees at most, and looks the same


def test_a_linear_group_has_no_conformers(tmp_path):
    """C-C-C#N is a line of atoms: the angle C-C-C-N is rounding, and is not to be told as another conformer."""
    s = T.read_scans(written(tmp_path, a=made("CCCC#N", (0, 1, 2, 3), (0, 60, 120, 180)))).scans["a"]
    p = T.profile(s, T.ParameterSet("x", "oplsaa-any"))
    assert not any(p.moved) and p.own_conformer == "" and T.remarks(s, p) == []


def test_the_other_isomer_at_a_double_bond_is_no_conformer(tmp_path):
    """Z-2-pentene, the bond beside the double one scanned. A SMILES that leaves E and Z open gives the program's own conformer as E."""
    d = made("C/C=C\\CC", (1, 2, 3, 4), (0, 60, 120, 180))
    known, open_ = (T.read_scans(written(tmp_path, a={**d, "smiles": smi})).scans["a"] for smi in ("C/C=C\\CC", "CC=CCC"))
    a, b = (T.profile(s, T.ParameterSet("x", "oplsaa-any"), step=30.0) for s in (known, open_))
    assert b.own_conformer == "" and b.circle_rms == pytest.approx(a.circle_rms, abs=1e-3)
    with pytest.raises(ValueError, match="scan a: the double bond C1=C2 is E in the SMILES and Z in the geometry of point 1"):
        T.read_scans(written(tmp_path, a={**d, "smiles": "C/C=C/CC"}))
    T.read_scans(written(tmp_path, a=made("C/C=C/C", (0, 1, 2, 3), (0, 180))))    # the scan turns this one itself


def test_a_molecule_without_any_torsion_term(tmp_path):
    """All torsions set to zero shows what is left for them to do."""
    s = T.read_scans(written(tmp_path, a=made("CCCC", (0, 1, 2, 3), (60, 120, 180)))).scans["a"]
    zero = {"dihedrals": {k: [0.0, 0.0, 0.0, 0.0] for k in T.typed(s, T.ParameterSet("x")).dihedral_types}}
    p = T.profile(s, T.ParameterSet("x", overrides=zero), full=False)
    assert p.at_reference[1] > 0.1 and not any(v for k, v in T.GasModel(p.tm, s.torsion).parts(s.xyz[1]).items() if k.startswith("torsion "))


def test_a_bond_in_a_ring_has_no_full_circle(tmp_path):
    entry = made("Cc1ccccc1", (7, 0, 1, 2), (0,))                                 # any geometry of toluene
    entry = {**entry, "torsion": [1, 2, 3, 4], "phi": [0, 0], "energy_kcal": [0.0, 0.2], "xyz": entry["xyz"] * 2}
    s = T.read_scans(written(tmp_path, ring=entry)).scans["ring"]
    p = T.profile(s, T.ParameterSet("x", "oplsaa-pf"))
    assert p.in_ring and p.phi == () and p.energy == () and p.uneven is None
    text = T.table_text(s, [p])
    assert "The bond is in a ring, so there is no full circle." in text and "The full circle, the lowest" not in text


def test_mirror_images_have_mirrored_profiles(tmp_path):
    """2-Fluorobutane has a handed centre, so +φ and -φ are different and the search must not mix them up."""
    grid = (-120, -60, 0, 60, 120, 180)
    right, left = (T.read_scans(written(tmp_path, a=made(smi, (0, 1, 3, 4), grid))).scans["a"] for smi in ("C[C@H](F)CC", "C[C@@H](F)CC"))
    a, b = (T.profile(s, T.ParameterSet("x", "oplsaa-pf"), step=30.0) for s in (right, left))
    assert a.uneven is None and a.energy == pytest.approx(b.energy[::-1], abs=5e-3)
    assert max(abs(p - q) for p, q in zip(a.energy, a.energy[::-1])) > 0.3


def test_stopping_and_steps(shipped):
    s, pset = shipped["A"], T.default_sets(shipped["A"])[1]
    with pytest.raises(T.ProfileStopped):
        T.profile(s, pset, stop=lambda: True)
    asked = itertools.count()
    with pytest.raises(T.ProfileStopped):
        T.profile(s, pset, stop=lambda: next(asked) > 60)
    assert next(asked) < 70                                                       # soon after, not at the end
    for step in (0.0, 0.5, 90.0):
        with pytest.raises(ValueError, match="1 to 60"):
            T.profile(s, pset, step=step)


# ------------------------------------------------------------------------------------------------ choosing the parameters
def test_what_is_drawn_when_nobody_chose(shipped, tmp_path):
    other = T.read_scans(written(tmp_path, a=made("CCCC", (0, 1, 2, 3), (60, 180)))).scans["a"]
    p, = T.default_sets(other)
    assert (p.ff, p.ether_torsions) == ("", "") and T.profile(other, p, full=False).tm.forcefield == "oplsaa"
    fallback = T.read_scans(written(tmp_path, a=made("CCCCO", (1, 2, 3, 4), (60, 180)))).scans["a"]
    assert T.profile(fallback, T.default_sets(fallback)[0], full=False).label == "OPLS-AA/PF"
    with pytest.raises(F.ForceFieldError):
        T.profile(fallback, T.ParameterSet("x", "oplsaa"))
    with pytest.raises(F.ForceFieldError, match="black2017 or refit2026"):
        T.profile(shipped["A"], T.ParameterSet("x", "oplsaa-pf", "mine"))


def test_fitted_torsions_go_in_as_overrides(shipped, tmp_path):
    s = shipped["A"]
    o = {"source": "made up", "ether_torsions": "refit2026", "dihedrals": {"pfe-refit OS-CF-CF-CF": [0.0, 0.0, 0.0, 0.0]}}
    file = tmp_path / "flat.json"
    file.write_text(json.dumps(o), encoding="utf-8")
    a = T.profile(s, T.ParameterSet("flat", overrides=o), full=False)
    b = T.profile(s, T.ParameterSet("flat", overrides_file=str(file)), full=False)
    assert a.at_reference == b.at_reference and b.label.endswith(", overrides flat") and a.label.endswith(", overrides given")
    assert a.rms > 0.5 and next(c for k, c, _s in a.terms if k == "pfe-refit OS-CF-CF-CF") == (0.0, 0.0, 0.0, 0.0)
    with pytest.raises(F.ForceFieldError):
        T.profile(s, T.ParameterSet("x", overrides_file=str(tmp_path / "missing.json")))
    with pytest.raises(F.ForceFieldError):
        T.profile(s, T.ParameterSet("x", overrides={"dihedrals": {"no such torsion": [1, 0, 0, 0]}}))


# ------------------------------------------------------------------------------------------------ scan files
def test_a_file_of_ones_own(tmp_path):
    d = made("CCCCO", (1, 2, 3, 4), (270, 60, 180), energy=lambda p: 100.0 + p / 100.0)
    file = T.read_scans(written(tmp_path, mine=d))
    s = file.scans["mine"]
    assert (file.title, file.level, file.path) == ("scans", "made up", str(tmp_path / "scans.json"))
    assert s.phi == (-90.0, 60.0, 180.0) and s.energy == pytest.approx((2.1, 0.0, 1.2))               # sorted, wrapped, from its own lowest
    assert (s.what, s.formula, s.use, s.in_fit) == ("C-C-C-O", "C4H10O", "", (False, False, False))
    assert [round(T.dihedral(x, s.torsion)) for x in s.xyz] in ([-90, 60, 180], [-90, 60, -180])
    assert T.shipped().path == "" and T.shipped().scans.keys() == T.read_scans(T.SHIPPED).scans.keys()


def _change(**kw):
    def f(d):
        for k, v in kw.items():
            if v is None:
                del d[k]
            else:
                d[k] = v(d[k]) if callable(v) else v
    return f


MISTAKES = {
    "no torsion": (_change(torsion=None), "torsion is missing"),
    "energies in kJ": (_change(energy_kcal=None, energy_kj=[1, 2, 3]), "kJ/mol divided by 4.184"),
    "another molecule": (_change(smiles="CCCO"), "has 12 atoms with its hydrogens"),
    "a SMILES that is none": (_change(smiles="CCC(C"), "cannot read the SMILES"),
    "two molecules": (_change(smiles="CCCC.O"), "more than one molecule"),
    "atoms in another order": (_change(elements=lambda e: e[::-1]), "in another order. The atoms go in the order of the SMILES"),
    "a point too few": (_change(energy_kcal=[0.0, 1.0]), "3 angles, 2 energies and 3 geometries"),
    "one point": (_change(phi=[60], energy_kcal=[0.0], xyz=lambda x: x[:1]), "two points or more"),
    "an atom too few": (_change(xyz=lambda x: [g[:-1] for g in x]), "3 points of 15 atoms are 3 x 15 x 3"),
    "a ragged geometry": (_change(xyz=lambda x: [x[0][:-1], *x[1:]]), "xyz is not a list of numbers"),
    "nan": (_change(energy_kcal=[0.0, float("nan"), 1.0]), "energy_kcal has an entry that is not a number"),
    "hartree": (_change(energy_kcal=[-233.101, -233.102, -233.1]), "total energies in hartree"),
    "counted from 1": (_change(torsion=[2, 3, 4, 5]), "Atoms are counted from 0, and 1-2-3-4 is one"),
    "no chain": (_change(torsion=[0, 1, 3, 4]), "C1 and C3 are not bonded"),
    "no such atom": (_change(torsion=[1, 2, 3, 40]), "there is no atom 40"),
    "an atom twice": (_change(torsion=[1, 2, 3, 2]), "names an atom twice"),
    "text for atoms": (_change(torsion=["1", "2", "3", "4"]), "four atoms by their places, counted from 0"),
    "the other sign": (_change(phi=[-60, -120, 180]), "The sign is the other way round"),
    "angles of another torsion": (_change(phi=[30, 90, 150]), "in its geometry the torsion 1-2-3-4 is 60.0 degrees"),
    "coordinates times ten": (_change(xyz=lambda x: (np.array(x) * 10).tolist()), "are bonded in the SMILES and .* Å apart in point 1"),
    "nanometres": (_change(xyz=lambda x: (np.array(x) / 10).tolist()), "C0 and C1 are only 0.15 Å apart in point 1 of xyz. Coordinates are in Å: nanometres times 10"),
    "in_fit too short": (_change(in_fit=[True]), "true or false for each of the 3 points"),
}


@pytest.mark.parametrize("what", list(MISTAKES))
def test_a_mistake_in_a_scan_file_is_named(what, tmp_path):
    change, why = MISTAKES[what]
    d = made("CCCCO", (1, 2, 3, 4), (60, 120, 180))
    change(d)
    with pytest.raises(ValueError, match="scans.json, scan mine: .*" + why):
        T.read_scans(written(tmp_path, mine=d))


def test_what_is_not_a_scan_file_says_so(tmp_path):
    for text, why in (("no json", "not a JSON file"), ("[1, 2]", "no scans. The file is"), ('{"scans": {}}', "no scans. The file is"),
                      ('{"scans": {"a": 3}}', "scan a: not an object")):
        (tmp_path / "x.json").write_text(text, encoding="utf-8")
        with pytest.raises(ValueError, match=why):
            T.read_scans(tmp_path / "x.json")
    with pytest.raises(ValueError, match="missing.json"):
        T.read_scans(tmp_path / "missing.json")
    file = written(tmp_path, a=made("CCCC", (0, 1, 2, 3), (60, 180)))
    file.write_text(file.read_text(encoding="utf-8"), encoding="utf-8-sig")       # as Windows PowerShell writes UTF-8
    assert list(T.read_scans(file).scans) == ["a"]
    chiral = made("C[C@H](F)CC", (0, 1, 3, 4), (60, 180))
    with pytest.raises(ValueError, match="another stereoisomer than the SMILES"):
        T.read_scans(written(tmp_path, a={**chiral, "smiles": "C[C@@H](F)CC"}))
    mirrored = [(np.array(x) * T.MIRROR).tolist() for x in chiral["xyz"][:1]]
    with pytest.raises(ValueError, match="a handed centre changes between them"):
        T.read_scans(written(tmp_path, a={**chiral, "smiles": "CC(F)CC", "phi": [-60, 180], "xyz": mirrored + chiral["xyz"][1:]}))


# ------------------------------------------------------------------------------------------------ text, figure, command
def test_the_table_in_both_units(shipped):
    s = shipped["A"]
    profiles = [T.profile(s, p, full=False) for p in T.default_sets(s)]
    kj, kcal = (T.table_text(s, profiles, u) for u in ("kJ/mol", "kcal/mol"))
    assert kj.startswith("A: C-C-C-O in CF3CF2CF2OCF3, the torsion of atoms 1-4-7-10 (counted from 0), 9 points, 7 used in the fit\n")
    row = next(x for x in kj.splitlines() if x.startswith("  120°"))
    assert [float(v) for v in row.split()[1:]] == pytest.approx([4.184 * v for v in (s.energy[5], profiles[0].at_reference[5], profiles[1].at_reference[5])], abs=0.05)
    assert "after the column is shifted to fit the scan best, the low energies counting most in that shift" in kj
    assert f"{profiles[0].rms:.2f}" in kcal and f"{4.184 * profiles[0].rms:.2f}" in kj
    assert "V1 6.98, V2 0.30, V3 -3.81, V4 0 kJ/mol" in kj and "K -3.62 (n 2, -13°), K 3.62 (n 3, 33°) kJ/mol" in kj and "V1 1.668" in kcal
    twice = T.table_text(s, [profiles[1], dataclasses.replace(profiles[1], set=T.ParameterSet("again"))])
    assert "  again: OPLS-AA/PF with refit2026 ether torsions, the same as refit (refit2026)\n" in twice
    with pytest.raises(ValueError, match="energies in 'eV'"):
        T.table_text(s, profiles, "eV")
    json.dumps(T.to_json(s, profiles))


def test_the_figure(shipped, tmp_path, monkeypatch):
    s = shipped["G"]
    profiles = [T.profile(s, p, full=False) for p in T.default_sets(s)]
    with monkeypatch.context() as m:
        m.setitem(__import__("sys").modules, "matplotlib.figure", None)
        with pytest.raises(RuntimeError, match="a figure needs matplotlib, which is not installed: pip install matplotlib"):
            T.figure(s, profiles, tmp_path / "x.png")
    pytest.importorskip("matplotlib")
    T.figure(s, profiles, tmp_path / "x.png")
    T.figures([(s, profiles)] * 4, tmp_path / "x.svg", "kcal/mol")
    assert (tmp_path / "x.png").read_bytes().startswith(b"\x89PNG") and "<svg" in (tmp_path / "x.svg").read_text(encoding="utf-8")


def test_the_command(tmp_path, capsys):
    assert ff("torsion", "--scan", "g", "--no-full") == 0
    out = capsys.readouterr().out
    assert out.startswith("Small perfluoroethers: wB97X-D3(BJ)/def2-TZVPP") and "G: F-C-O-C in CF3CF2OCF3" in out and "full circle" not in out
    file = written(tmp_path, one=made("CCCC", (0, 1, 2, 3), (60, 180)), two=made("CCCCO", (1, 2, 3, 4), (60, 180)))
    assert ff("torsion", file, "--ff", "oplsaa", "oplsaa-pf", "--no-full", "--units", "kcal/mol") == 0
    got = capsys.readouterr()
    assert "Refused: scan two, oplsaa: " in got.err and "The highest energy at the angles of each scan, kcal/mol" in got.out
    assert ff("torsion", file, "--scan", "two", "--ff", "oplsaa", "--no-full") == 2
    capsys.readouterr()
    over = tmp_path / "fit.json"
    over.write_text(json.dumps({"dihedrals": {"CT-CT-CT-OH": [1.0, 0.0, 1.0, 0.0]}}), encoding="utf-8")
    assert ff("torsion", file, "--scan", "two", "--overrides", over, "--no-full", "--json") == 0
    d = json.loads(capsys.readouterr().out)
    a, b = d["scans"][0]["profiles"]
    assert d["energy_unit"] == "kcal/mol" and a["overrides"] == [] and b["overrides"] and a["label"] == "default" and b["label"] == "default, overrides fit.json"
    for argv, why in ((["torsion", file, "--scan", "three"], "no scan three in the file (it has one, two)"), (["torsion", "--scan", "A", file], "The file goes before --scan"),
                      (["torsion", tmp_path / "no.json"], "no.json"),
                      (["torsion", "--overrides", tmp_path / "no.json"], "no.json"), (["torsion", "--figure", "x.bmp"], "has to end in .png, .svg or .pdf")):
        assert ff(*argv) == 2
        err = capsys.readouterr().err
        assert err.startswith("Refused: ") and why in err
    with pytest.raises(SystemExit):
        ff("torsion", "--step", "90")
    assert "degrees between 1 and 60" in capsys.readouterr().err


def test_the_command_combines_what_it_is_given(tmp_path):
    over = tmp_path / "fit.json"
    over.write_text(json.dumps({"ether_torsions": "refit2026", "dihedrals": {}}), encoding="utf-8")

    def sets(**kw):
        args = argparse.Namespace(**{"ff": None, "ether_torsions": None, "overrides": None, **kw})
        return [(p.ff, p.ether_torsions, bool(p.overrides_file)) for p in cli_ff_fit._sets(args)]

    assert sets() == []                                                            # then every scan gets its own defaults
    both = sets(ff=["oplsaa-pf", "gaff2"], ether_torsions=["black2017", "refit2026"])
    assert both == [("oplsaa-pf", "black2017", False), ("oplsaa-pf", "refit2026", False), ("gaff2", "", False)]
    assert sets(overrides=[str(over)]) == [("", "refit2026", False), ("", "", True)]      # beside it, the set the file starts from


def test_files_of_the_same_name_stay_apart(tmp_path, capsys):
    """md ff-step names its file after the run, so the files of two rounds have one name."""
    files = [tmp_path / d / "298K.overrides.json" for d in ("first_round/run", "second_round/run", "a_fit_of_the_first_kind", "a_fit_of_the_other_kind")]
    for k, f in enumerate(files):
        f.parent.mkdir(parents=True)
        f.write_text(json.dumps({"dihedrals": {"CT-CT-CT-OH": [float(k), 0.0, 1.0, 0.0]}}), encoding="utf-8")
    args = argparse.Namespace(ff=None, ether_torsions=None, overrides=[*map(str, files), str(files[0])])
    want = ["run/298K.overrides.json (1)", "run/298K.overrides.json (2)", *(f"{f.parent.name}/298K.overrides.json" for f in files[2:])]
    assert [p.label for p in cli_ff_fit._sets(args)] == ["default", *(f"default, overrides {w}" for w in want)]
    scans = written(tmp_path, one=made("CCCCO", (1, 2, 3, 4), (60, 180)), two=made("CCCCO", (1, 2, 3, 4), (60, 120)))
    assert ff("torsion", scans, "--overrides", *files, "--no-full") == 0
    out = capsys.readouterr().out
    heads = [x for x in out.splitlines() if x.startswith(("  angle ", "  scan "))]
    assert len(heads) == 3 and all(h.count(f"default, overrides {w}") == 1 for h in heads for w in want)      # in both tables and in the summary


def test_what_the_model_refuses_is_one_line_of_the_command(tmp_path, capsys, monkeypatch):
    file, typed = written(tmp_path, a=made("CCCC", (0, 1, 2, 3), (60, 180))), T.typed
    monkeypatch.setattr(T, "typed", lambda *a: dataclasses.replace(typed(*a), mixing="sixthpower"))
    assert ff("torsion", file, "--no-full") == 2
    assert capsys.readouterr().err.startswith("Refused: scan a, default force field: mixing rule 'sixthpower'")
