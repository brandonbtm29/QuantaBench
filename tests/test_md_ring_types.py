"""Atom types of their own for perfluorinated rings (FF-1h, ``md.ring_types``): which atoms get them, that nothing else moves, and
that no molecule has them unless it is asked."""

import copy
import importlib.util
import json
from types import SimpleNamespace

import numpy as np
import pytest

from quantabench.md import basis_sums as B
from quantabench.md import bulk as BK
from quantabench.md import forcefield as F
from quantabench.md import liquid as L
from quantabench.md import openmm_engine as OE
from quantabench.md import oplsaa_pf as PF
from quantabench.md import reweight as R
from quantabench.md import ring_types as RT
from quantabench.md import write_up as W

OPENMM = importlib.util.find_spec("openmm") is not None
MCH = "FC(F)(F)C1(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C1(F)F"                       # perfluoromethylcyclohexane
DECALIN = "FC1(F)C(F)(F)C(F)(F)C2(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C2(F)C1(F)F"
HYDRINDANE = "FC1(F)C(F)(F)C(F)(F)C2(F)C(F)(F)C(F)(F)C(F)(F)C2(F)C1(F)F"      # a ring of six on a ring of five
BUTYL = "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C1(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C1(F)F"
HEXANE = "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"
WEAKER = {"source": "a trial", "lj": {"ring6_C": {"epsilon": 0.060}, "ring6_F": {"sigma": 2.97}}}


def count(tm):
    return {t: tm.atom_types.count(t) for t in tm.lj_types}


@pytest.fixture(scope="module")
def mch():
    return F.type_molecule(MCH, "mch")


# ------------------------------------------------------------------------------------------------- which atoms
@pytest.mark.parametrize("smiles, types", [
    (MCH, {"opls_961": 1, "opls_965": 3, "ring6_C": 6, "ring6_F": 11}),                       # the CF3 stays a chain's
    (BUTYL, {"opls_961": 1, "opls_962": 3, "opls_965": 9, "ring6_C": 6, "ring6_F": 11}),
    (DECALIN, {"ring6_C": 10, "ring6_F": 18}),
    (HYDRINDANE, {"ring5_C": 5, "ring5_F": 8, "ring6_C": 4, "ring6_F": 8}),                   # the shared two: the smaller ring
    ("FC1(F)C(F)(F)C(F)(F)C1(F)F", {"ring4_C": 4, "ring4_F": 8}),
])
@pytest.mark.parametrize("ff", ["oplsaa", "oplsaa-pf", "oplsaa-any"])
def test_the_ring_and_its_fluorines_and_nothing_else(smiles, types, ff):
    tm = F.type_molecule(smiles, "x", ff)
    was = copy.deepcopy(tm)
    assert not RT.has(tm) and RT.split(tm) == sum(n for t, n in types.items() if RT.is_ring_type(t))
    assert count(tm) == types and tm.options["ring_types"] == {t: n for t, n in types.items() if RT.is_ring_type(t)}
    for a, b in zip(was.atom_types, tm.atom_types):
        old, new = was.lj_types[a], tm.lj_types[b]
        assert (old.epsilon, old.sigma, old.mass, old.element) == (new.epsilon, new.sigma, new.mass, new.element)
        assert a == b or (RT.is_ring_type(b) and a in new.source and PF.TYPES[RT.plain(b)].epsilon_kcal == pytest.approx(old.epsilon))
    for what in ("bonds", "angles", "dihedrals", "impropers", "bond_types", "angle_types", "dihedral_types", "formal_charge"):
        assert getattr(tm, what) == getattr(was, what)
    assert np.array_equal(tm.charges, was.charges)
    again = copy.deepcopy(tm)
    assert RT.split(again) == 0 and again.to_dict() == tm.to_dict()
    tm.check()


@pytest.mark.parametrize("smiles, ff", [
    (HEXANE, "oplsaa"), ("C1CCCCC1", "oplsaa"), ("Fc1c(F)c(F)c(F)c(F)c1F", "oplsaa"),
    ("FC(F)(F)C(F)(F)OC(F)(F)C(F)(F)F", "oplsaa-pf"),
    ("FC1(F)OC(F)(C(F)(F)F)C(F)(F)C1(F)F", "oplsaa-any"),                                     # an O in the ring
    ("FC1(F)CC(F)(F)C(F)(F)C(F)(F)C1(F)F", "oplsaa-any"),                                     # a CH2 in the ring
    ("FC(F)(F)C1(C(F)(F)F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C1(F)F", "oplsaa-pf"),                  # two CF3 on one of its carbons
    ("FC(F)(F)OC1(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C1(F)F", "oplsaa-pf"),                        # an ether O on it
])
def test_chains_and_other_rings_stay_as_they_are(smiles, ff):
    tm = F.type_molecule(smiles, "x", ff)
    was = tm.to_dict()
    assert RT.split(tm) == 0 and tm.to_dict() == was
    with pytest.raises(F.ForceFieldError, match="ring of 6 carbons .* has none"):
        tm.apply_overrides({"lj": {"ring6_C": {"epsilon": 0.06}}})
    assert tm.to_dict() == was


# ------------------------------------------------------------------------------------------------- asked for by an overrides file
def test_an_overrides_file_that_names_a_ring_type_gives_it(mch):
    tm = F.type_molecule(MCH, "mch", overrides=WEAKER)
    assert count(tm) == {"opls_961": 1, "opls_965": 3, "ring6_C": 6, "ring6_F": 11}
    lj = {t: (x.epsilon, x.sigma) for t, x in tm.lj_types.items()}
    plain = {t: (x.epsilon, x.sigma) for t, x in mch.lj_types.items()}
    assert lj["ring6_C"] == (0.060, plain["opls_962"][1]) and lj["ring6_F"] == (plain["opls_965"][0], 2.97)
    assert lj["opls_961"] == plain["opls_961"] and lj["opls_965"] == plain["opls_965"]                       # the CF3 is a chain's
    assert set(tm.overrides) == {"ring6_C", "ring6_F"} and np.array_equal(tm.charges, mch.charges)
    assert any("Ring types: " in x for x in F.choice_lines(tm)) and not any("Ring types" in x for x in F.choice_lines(mch))
    back = F.TypedMolecule.from_dict(json.loads(json.dumps(tm.to_dict())))
    assert back.to_dict() == tm.to_dict()
    # without such a name the file means every atom of the type, as before
    every = F.type_molecule(MCH, "mch", overrides={"lj": {"opls_965": {"sigma": 2.97}}})
    assert count(every) == count(mch) and every.lj_types["opls_965"].sigma == 2.97


def test_rings_of_five_and_six_are_told_apart():
    tm = F.type_molecule(HYDRINDANE, "x", overrides={"lj": {"ring6_C": {"epsilon": 0.060}}})
    assert tm.lj_types["ring6_C"].epsilon == 0.060 and tm.lj_types["ring5_C"].epsilon == pytest.approx(0.066)
    both = F.type_molecule(HYDRINDANE, "x", overrides={"lj": {t: {"epsilon": 0.060} for t in ("ring5_C", "ring6_C")}})
    assert both.lj_types["ring5_C"].epsilon == both.lj_types["ring6_C"].epsilon == 0.060


def test_a_file_with_a_mistake_changes_nothing(mch):
    tm = copy.deepcopy(mch)
    for bad in ({"lj": {"ring6_C": {"epsilon": 0.06}, "opls_962": {"epsilon": 0.05}}},                       # no such atom outside the ring
                {"lj": {"ring6_C": {"eps": 0.06}}}, {"lj": {"ring5_C": {"epsilon": 0.06}}},
                {"lj": {"ring6_C": {"epsilon": 0.06}}, "dihedrals": {"no-such-torsion": [0, 0, 0, 0]}}):
        with pytest.raises(F.ForceFieldError):
            tm.apply_overrides(bad)
        assert tm.to_dict() == mch.to_dict()


def test_a_value_overridden_before_goes_along(mch):
    tm = copy.deepcopy(mch)
    tm.apply_overrides({"source": "first", "lj": {"opls_965": {"sigma": 2.96}}})
    RT.split(tm)
    assert tm.lj_types["ring6_F"].sigma == 2.96 and tm.overrides["ring6_F"]["source"] == tm.overrides["opls_965"]["source"] == "first"
    one = copy.deepcopy(mch)
    one.apply_overrides({"lj": {"opls_963": {"epsilon": 0.05}}})                                             # its CF, not its CF2
    with pytest.raises(ValueError, match="different Lennard-Jones values"):
        RT.split(one)


@pytest.mark.parametrize("ff", ["oplsaa", "oplsaa-pf", "oplsaa-any"])
@pytest.mark.parametrize("smiles", [MCH, HYDRINDANE])
def test_the_next_runs_file_keeps_ring_and_chain_apart(smiles, ff):
    """A fit that moves the F of the CF3 alone: its file has to name the ring's types too, or opls_965 would be the F of the ring as well."""
    tm = F.type_molecule(smiles, "x", ff)
    RT.split(tm)
    chain = "opls_965" in tm.lj_types
    p = R.Parameter("sigma", "opls_965" if chain else "ring6_F")
    want = R.changed(tm, {p: 2.90})
    o = json.loads(json.dumps(R.next_overrides(R.RunData("x", tm, 10, 298.15, None, None, {}, {}), {p: 2.90}, "a step")))
    nxt = F.type_molecule(smiles, "x", ff, overrides=o)
    assert nxt.atom_types == want.atom_types
    for t, x in want.lj_types.items():
        assert (nxt.lj_types[t].epsilon, nxt.lj_types[t].sigma) == pytest.approx((x.epsilon, x.sigma))
    # also for a step that moves a torsion or a charge, so that the next run has the types this one was read with
    v3 = next(x for x in R.parameters(tm) if x.name.startswith("V3:"))
    o = R.next_overrides(R.RunData("x", tm, 10, 298.15, None, None, {}, {}), {v3: 0.5}, "a step")
    nxt = F.type_molecule(smiles, "x", ff, overrides=o)
    assert nxt.atom_types == tm.atom_types and set(nxt.overrides) == {f"dihedral {v3.target}"}              # the ring's numbers are as they were
    assert "torsions overridden" in nxt.label and "Lennard-Jones" not in nxt.label.split(";")[-1]


def test_a_charge_on_a_rings_carbons_is_recorded_for_cf_and_cf2(mch):
    """ring6_C is one type for carbons with two charges: the record and ff.params name both."""
    tm = F.type_molecule(MCH, "mch", overrides={"charges": {"types": {"ring6_F": -0.11}, "balance": "ring6_C"}})
    rec = tm.overrides["charge ring6_C"]
    q = {(round(float(a), 6), round(float(b), 6)) for a, b, t in zip(tm.charges, mch.charges, tm.atom_types) if t == "ring6_C"}
    assert set(zip(rec["charge"], rec["was"])) == q and len(q) == 2
    assert tm.overrides["charge ring6_F"]["charge"] == -0.11 and tm.overrides["charge ring6_F"]["was"] == -0.12
    text = L.override_text(rec)
    assert text.startswith("+0.101667 e (was +0.12), +0.221667 e (was +0.24); ") and "balances the others" in text
    said = W._overrides(SimpleNamespace(molecule={"overrides": tm.overrides}))
    assert said == "the charge of ring6_F (-0.12 to -0.11) and the charge of ring6_C (0.12 to 0.101667, 0.24 to 0.221667)"


def test_the_record_of_other_types_is_as_it_was():
    """Computed charges differ within a type without any ring: the record is the first atom's, one number."""
    tm = F.type_molecule("CCOC(C)=O", "x", "oplsaa-any", charges="mmff",
                         overrides={"charges": {"types": {"opls_135": 0.05}, "balance": "opls_490"}})
    assert tm.atom_types.count("opls_135") == 2 and tm.overrides["charge opls_135"] == {"charge": 0.05, "was": 0.0, "source": "user override"}


def test_oplsaa_any_grades_the_rings_own_values():
    from quantabench.md import ff_any

    tm = F.type_molecule(MCH, "mch", "oplsaa-any", overrides=WEAKER)
    rows = {r["name"]: r["status"] for r in ff_any.provenance(tm) if r["kind"] == "lj"}
    assert rows == {"opls_961": "published", "opls_965": "published", "ring6_C": "overridden", "ring6_F": "overridden"}


def test_a_ring_does_not_change_which_ether_torsions_are_usual():
    assert PF.default_pfe_torsions(["ring6_C", "ring6_F", "pfpe_139", "pfpe_180", "pfpe_965"]) == PF.PFE_TORSIONS_DEFAULT
    assert PF.default_pfe_torsions(["ring6_C", "ring6_F"]) == PF.PFE_TORSIONS_PUBLISHED


def test_names():
    assert [RT.is_ring_type(x) for x in ("ring6_C", "ring12_F", "ring6_H", "ring_C", "opls_962")] == [True, True, False, False, False]
    for name in ("epsilon:ring6_C", "sigma:ring*_F=2.96", "charge:opls_961/ring6_C", "*ring6_C", "epsilon:*ring6*", "charge:*/ring6_C"):
        assert RT.asked([name])
    assert not RT.asked(["epsilon:*", "sigma:opls_965", "V1:CT-CT-CT-CT"])


# ------------------------------------------------------------------------------------------------- the energies
def _box(tm, out):
    return BK.write_bulk_liquid(tm, out, BK.BulkLiquidConfig(
        packing="lattice", engine="openmm", molecules=90, cutoff=8.0, temperature=298.15, gas_copies=4, long_range="cutoff", equil_ns=0.02,
        production_ns=0.1, gas_ns=0.05, frames_ps=1.0, density=1.7), density_estimate=1.7).out_dir


def _energies(folder, part="bulk"):
    meta = json.loads((folder / "liquid_setup.json").read_text(encoding="utf-8"))
    return OE.energies(OE.load_model(folder / ("system.data" if part == "bulk" else "gas.data"), folder / "ff.params"),
                       OE.physics_from_setup(meta, part), "CPU")


@pytest.mark.skipif(not OPENMM, reason="needs OpenMM")
def test_the_engine_gives_the_same_energy_until_a_value_changes(mch, tmp_path):
    """The liquid and the gas with the ring's types and today's numbers have the energy they had, and with other numbers the energy
    changes by what the pairs with a ring atom change, which the sums give."""
    same = copy.deepcopy(mch)
    RT.split(same)
    new = F.type_molecule(MCH, "mch", overrides=WEAKER)
    folders = {k: _box(tm, tmp_path / k) for k, tm in (("was", mch), ("same", same), ("new", new))}
    for part, data in (("bulk", "system.data"), ("gas", "gas.data")):
        e = {k: _energies(f, part)["pe"] for k, f in folders.items()}
        assert e["same"] == pytest.approx(e["was"], abs=1e-3 if part == "bulk" else 1e-6)
        m = OE.load_model(folders["same"] / data, folders["same"] / "ff.params")
        x, n, lay = m.positions - m.box_lo, len(m.molecules()), B.layout(same)
        s = B.liquid_frame(x, m.box_len, same, lay, 8.0) if part == "bulk" else B.gas_frame(x.reshape(n, -1, 3), same, lay)
        by_sums = [float(np.sum(B.energy(s, tm, lay, n if part == "bulk" else 1))) for tm in (same, new)]
        assert e["new"] - e["same"] == pytest.approx(by_sums[1] - by_sums[0], abs=0.05 if part == "bulk" else 1e-3)
        assert abs(e["new"] - e["same"]) > 1.0


def test_ring_values_leave_the_pairs_of_the_side_group_alone(mch):
    """Σ r⁻¹², r⁻⁶ of the pairs of types without a ring atom keep their coefficients."""
    same, new = copy.deepcopy(mch), F.type_molecule(MCH, "mch", overrides=WEAKER)
    RT.split(same)
    types = B.layout(same).types
    assert types == B.layout(new).types
    a, b = (np.array(B.lj_coefficients(tm, types)) for tm in (same, new))
    idx = B._upper(len(types))[0]
    chain = [idx[i, j] for i, s in enumerate(types) for j, t in enumerate(types) if not RT.is_ring_type(s) and not RT.is_ring_type(t)]
    ring = [idx[i, i] for i, t in enumerate(types) if RT.is_ring_type(t)]
    assert np.array_equal(a[:, chain], b[:, chain]) and np.all(a[:, ring] != b[:, ring])
