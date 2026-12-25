"""chem.binding (BIND-1): start poses, what counts as the same complex, the free energy's parts, a screen, and the command line. The
engines are replaced by simple functions, except in the last test."""

import csv
import json
import math

import numpy as np
import pytest

from quantabench import cli
from quantabench.chem import binding as X
from quantabench.chem import bond_strength as B

AMMONIUM, TFA = "C[NH3+]", "[O-]C(=O)C(F)(F)F"


def mol(smiles, name=""):
    from rdkit import Chem
    from rdkit.Chem import AllChem

    m = X._structure(name, smiles)
    AllChem.EmbedMolecule(m, randomSeed=7)
    return X.Molecule(name or smiles, smiles, [a.GetAtomicNum() for a in m.GetAtoms()], m.GetConformer().GetPositions(),
                      Chem.GetFormalCharge(m), [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in m.GetBonds()])


@pytest.fixture
def engines(monkeypatch):
    """GFN and frequencies that leave a geometry as it is; the energy falls with the closest O...H contact between the two."""
    calls = {"relax": [], "energy": 0}

    def relax(numbers, starts, charge, method, fmax, s, stop):
        calls["relax"].append((method, len(starts), charge))
        return sorted(((_close(numbers, p), np.asarray(p, float)) for p in starts), key=lambda x: x[0])

    def _close(numbers, p):
        n = np.array(numbers)
        o, h = np.flatnonzero(n == 8), np.flatnonzero(n == 1)
        if not len(o) or not len(h):
            return -1.0 * len(numbers)
        d = np.linalg.norm(p[o][:, None] - p[h][None], axis=-1)
        return -1.0 * len(numbers) - math.exp(-d[d > 1.3].min(initial=9.0))

    def energy(numbers, positions, charge, s, stop, ghosts=()):
        calls["energy"] += 1
        real = [i for i in range(len(numbers)) if i not in set(ghosts)]
        return _close([numbers[i] for i in real], np.asarray(positions)[real]) - 0.001 * len(ghosts)

    monkeypatch.setattr(X, "_relax_all", relax)
    monkeypatch.setattr(X, "_thermal", lambda m, p, s, stop: (p, 2.0 + 0.1 * len(m.numbers), []))
    monkeypatch.setattr(X, "_energy", energy)
    monkeypatch.setattr(X, "_solvation", lambda n, p, charge, s, stop: -70.0 * charge**2)
    monkeypatch.setattr(X, "available", lambda level="": (True, ""))
    return calls


def test_poses_touch_and_surround():
    a, b = mol(AMMONIUM), mol(TFA)
    poses = X.place(a, b, 40)
    n = len(a.numbers)
    reach = 0.95 * (X._radii(a.numbers)[:, None] + X._radii(b.numbers)[None, :])
    where = []
    for p in poses:
        gap = np.linalg.norm(p[:n, None] - p[None, n:], axis=-1) - reach
        assert gap.min() == pytest.approx(0.0, abs=1e-6)                          # touching, and nothing overlaps
        inside = np.linalg.norm(p[n:, None] - p[None, n:], axis=-1)
        assert inside == pytest.approx(np.linalg.norm(b.positions[:, None] - b.positions[None], axis=-1), abs=1e-9)
        where.append((p[n:].mean(0) - p[:n].mean(0)) / np.linalg.norm(p[n:].mean(0) - p[:n].mean(0)))
    assert np.linalg.norm(np.mean(where, axis=0)) < 0.25                          # from every side
    assert all(np.array_equal(x, y) for x, y in zip(poses, X.place(a, b, 40), strict=True))


def test_repeats_and_reactions():
    a, b = mol(AMMONIUM), mol(TFA)
    p, q = X.place(a, b, 2)
    n = len(a.numbers)
    turned = p @ np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1.0]]) + 3.0
    assert len(X.distinct([(-1.0, p), (-1.0, turned), (-0.9, q)], n)) == 2 and X.distinct([(-0.9, q), (-1.0, p)], n)[0][0] == -1.0
    numbers, bonds = a.numbers + b.numbers, a.bonds + [(i + n, j + n) for i, j in b.bonds]
    assert X.changed(numbers, p, bonds) == ""
    h = next(j if numbers[j] == 1 else i for i, j in a.bonds if {numbers[i], numbers[j]} == {1, 7})
    o = n + b.numbers.index(8)
    moved = p.copy()
    moved[h] = p[o] + 0.97 * (p[h] - p[o]) / np.linalg.norm(p[h] - p[o])
    assert X.changed(numbers, moved, bonds) == "a proton moved from N to O"
    apart = p.copy()
    apart[0] += 5.0
    assert "broke" in X.changed(numbers, apart, bonds) or "moved" in X.changed(numbers, apart, bonds)


def test_contacts():
    numbers, pos = [8, 1, 1, 8, 1, 1], np.array([[0, 0, 0], [0.96, 0, 0], [-0.24, 0.93, 0], [2.8, 0, 0], [3.2, 0.8, 0], [3.2, -0.8, 0]], float)
    text, pairs = X.contacts(numbers, pos, 3)
    assert text[0] == "H...O 1.84 Å" and pairs[0] == (1, 3) and len(text) == len(pairs) <= 3
    assert X.contacts(numbers, pos + np.where(np.arange(6)[:, None] > 2, 9.0, 0.0), 3) == ([], [])


def test_the_parts_add_up(engines):
    seen = []
    b = X.compute("primary-ammonium", f"TFA={TFA}", "gfn2", poses=20, keep=4, refine=2, progress=lambda i, n, t: seen.append((i, n)))
    assert (b.host, b.guest, b.charges, b.solvent) == ("primary ammonium (protonated amine)", "TFA", (1, -1), "water")
    assert b.tried == 20 and 1 <= len(b.poses) <= 2 and seen[0] == (0, 6) and seen[-1] == (6, 6)
    p = b.best
    assert p.solvation_kcal == pytest.approx(140.0)                                # two ions become a neutral pair
    assert p.thermal_kcal == pytest.approx(-2.0 + X.STANDARD_STATE_KCAL) and pytest.approx(-1.894, abs=2e-3) == X.STANDARD_STATE_KCAL
    assert p.free_kcal == pytest.approx(p.energy_kcal + p.thermal_kcal + p.solvation_kcal)
    assert b.free_kcal <= p.free_kcal and b.log_k == pytest.approx(-b.free_kcal / 1.3643, rel=1e-3)
    assert [m for m, _n, _q in engines["relax"]] == ["xtb-gfn2", "xtb-gfn2", "gfnff", "xtb-gfn2"]
    lines = b.xyz().splitlines()
    assert lines[0] == str(len(b.numbers)) and "charge 0" in lines[1] and len(lines) == len(b.numbers) + 2


def test_a_molecule_that_is_lower_in_the_pair_than_alone_gets_a_note(engines):
    """The β-cyclodextrin benchmark (2026-12-25): the ring cut out of the best poses was up to 15 kcal/mol below the ring alone."""
    s = X._checked(X.Setup(level="gfn2", poses=12, keep=3, refine=2))
    host, guest = (X._alone(*X.group(x), s, None) for x in ("primary-ammonium", f"TFA={TFA}"))
    b = X._bind(host, guest, s, lambda *a: None, None)
    assert b.best.strain_kcal == pytest.approx((0.0, 0.0), abs=1e-9) and not b.notes       # the fake engines leave every shape as it is
    assert b.to_dict()["poses"][0]["strain_kcal"] == pytest.approx([0.0, 0.0], abs=1e-9)
    host.energy_ev += 5.0 / X.KCAL_PER_EV                                                   # a host whose search alone missed 5 kcal/mol
    worse = X._bind(host, guest, s, lambda *a: None, None)
    assert worse.best.strain_kcal == pytest.approx((-5.0, 0.0), abs=1e-6)
    assert worse.best.energy_kcal == pytest.approx(b.best.energy_kcal - 5.0, abs=1e-6)      # and that much is counted as binding
    assert len(worse.notes) == 1 and worse.notes[0].startswith("primary ammonium (protonated amine) alone is not in its lowest shape")
    assert "5.0 kcal/mol lower" in worse.notes[0] and "notes" in X.row(worse) and "lowest shape" in X.row(worse)["notes"]
    host.energy_ev -= 3.5 / X.KCAL_PER_EV                                                   # 1.5 kcal/mol is within what the levels differ by
    assert not X._bind(host, guest, s, lambda *a: None, None).notes
    assert X.lower_alone(("a", "b"), None) == [] and len(X.lower_alone(("a", "b"), (-2.1, -9.0))) == 2


def test_counterpoise_only_for_a_basis_set(engines, monkeypatch):
    monkeypatch.setattr(X, "choose_level", lambda level="": level)
    plain = X.compute("CO", "O", "m06-2x/def2-svp", solvent="gas", poses=6)
    cp = X.compute("CO", "O", "m06-2x/def2-svp", solvent="gas", poses=6, counterpoise=True)
    assert plain.best.counterpoise_kcal is None and cp.best.counterpoise_kcal == pytest.approx(0.009 * X.KCAL_PER_EV, rel=1e-6)
    assert cp.best.energy_kcal == pytest.approx(plain.best.energy_kcal + cp.best.counterpoise_kcal)
    assert X.compute("CO", "O", "gfn2", solvent="gas", poses=6, counterpoise=True).best.counterpoise_kcal is None


def test_a_screen_computes_each_molecule_once_and_goes_on(engines):
    failed = []
    got = list(X.screen(["amide", "C[Q]", "ether"], [f"A={TFA}", "O"], X.Setup(level="gfn2", solvent="gas", poses=6),
                        on_error=lambda h, g, e: failed.append((h, g, str(e)))))
    assert [(b.guest, b.host) for b in got] == [("A", "amide"), ("A", "ether (one PEG unit, capped)"), ("O", "amide"),
                                                ("O", "ether (one PEG unit, capped)")]
    assert [(h, g) for h, g, _e in failed] == [("C[Q]", "A"), ("C[Q]", "O")] and "not a SMILES" in failed[0][2]
    assert sum(1 for m, n, _q in engines["relax"] if m == "xtb-gfn2" and n <= 8) >= 4
    text = "\n".join(X.report(got))
    assert text.index("  A\n") < text.index("  O\n") and "Compare the rows" in text
    with pytest.raises(X.BindingError, match="counter-ion"):
        X.compute("[Na+].[Cl-]", "O", "gfn2")
    with pytest.raises(X.BindingError, match="radical"):
        X.compute("[CH3]", "O", "gfn2")
    with pytest.raises(ValueError, match="lava"):
        X.compute("O", "O", "gfn2", solvent="lava")


def test_levels_and_groups(monkeypatch):
    monkeypatch.setattr(B, "_level_available", lambda level: (level == B.GXTB, "not here"))
    assert X.choose_level() == B.GXTB and X.choose_level("GFN2-xTB") == X.GFN2 and X.choose_level("m06-2x/def2-tzvp") == "m06-2x/def2-tzvp"
    monkeypatch.setattr(B, "_level_available", lambda level: (False, "not here"))
    assert X.choose_level() == X.GFN2
    with pytest.raises(X.BindingError):
        X.choose_level("magic")
    from rdkit import Chem

    for g in X.GROUPS.values():
        m = Chem.MolFromSmiles(g.smiles)
        assert m is not None and X.group(g.key) == X.group(g.label) == (g.label, g.smiles)
        assert (Chem.GetFormalCharge(m) > 0) == (g.key in ("quaternary-ammonium", "primary-ammonium", "tertiary-ammonium", "guanidinium",
                                                           "imidazolium"))
    assert X.group("EDA=CCN") == ("EDA", "CCN") and X.group("C=C") == ("", "C=C") and "water" == X.solvent_names()[0]


def test_command_line(engines, tmp_path, capsys):
    out = tmp_path / "b.csv"
    assert cli.main(["binding", f"TFA={TFA}", "--to", "amide", "--to", "primary-ammonium", "--level", "gfn2", "--poses", "6", "-q", "--out", str(out),
                     "--structures", str(tmp_path / "xyz")]) == 0
    text = capsys.readouterr().out
    assert "Binding in water at 298 K" in text and "primary ammonium" in text
    with open(out, encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 2 and tuple(rows[0]) == X.COLUMNS and (rows[1]["guest_charge"], rows[1]["host_charge"]) == ("-1", "1")
    assert sorted(p.name for p in (tmp_path / "xyz").iterdir()) == ["TFA_amide.xyz", "TFA_primary-ammonium-protonated-amine.xyz"]
    assert cli.main(["binding", TFA, "--to", "amide", "--level", "gfn2", "--poses", "6", "--json", "-q"]) == 0
    d = json.loads(capsys.readouterr().out)
    assert d["results"][0]["poses"][0]["contacts"] is not None and not d["failed"]
    assert cli.main(["binding", TFA]) == 2 and cli.main(["binding", "--groups"]) == 2
    assert cli.main(["binding", TFA, "--to", "C[Q]", "--level", "gfn2", "-q"]) == 2


def test_a_cyclodextrin_is_an_open_ring_with_the_guest_threaded_through_it():
    from rdkit import Chem

    for key, n in (("alpha-cyclodextrin", 6), ("beta-cyclodextrin", 7), ("gamma-cyclodextrin", 8)):
        name, smiles = X.group(key)
        m = X._structure(name, smiles)
        x = X.stored_structure(m)
        host = X.Molecule(name, smiles, [a.GetAtomicNum() for a in m.GetAtoms()], x, 0, [])
        assert Chem.rdMolDescriptors.CalcMolFormula(m) == f"C{6 * n}H{10 * n}O{5 * n}"
        for b in m.GetBonds():                                                    # the stored atoms are in the molecule's order
            a, c = b.GetBeginAtom(), b.GetEndAtom()
            limit = 1.15 if 1 in (a.GetAtomicNum(), c.GetAtomicNum()) else 1.60
            assert np.linalg.norm(x[a.GetIdx()] - x[c.GetIdx()]) < limit
        conf = Chem.Conformer(len(x))
        for i, p in enumerate(x):
            conf.SetAtomPosition(i, p.tolist())
        m.AddConformer(conf, assignId=True)
        Chem.AssignStereochemistryFrom3D(m)
        assert Chem.MolToSmiles(Chem.RemoveHs(m)) == Chem.CanonSmiles(smiles)     # and have its handedness
        axis = X.hollow(host)
        assert axis is not None
    assert X.group("β-cyclodextrin")[1] == X.group("beta-cyclodextrin")[1]

    guest = mol(TFA)
    poses = X.place(host, guest, 9)
    k = len(host.numbers)
    away = [np.linalg.norm(p[k:].mean(0) - p[:k].mean(0)) for p in poses]
    assert len(poses) == 9 and max(away[:5]) < 4.1 < min(away[5:])                # five through the ring, four from outside
    ends = [float((p[k + 3] - p[k]) @ axis) for p in poses[:5]]
    assert min(ends) < 0 < max(ends)                                              # both ways round


def test_a_small_or_filled_molecule_has_no_hollow():
    assert X.hollow(mol(TFA)) is None
    assert X.hollow(mol("CCCCCCCCCCCCCCCCCC")) is None
    assert X.stored_structure(X._structure("", "CCO")) is None


def test_the_benchmark_compares_differences(tmp_path, capsys):
    import importlib.util
    import sys
    from pathlib import Path

    spec = importlib.util.spec_from_file_location("binding_benchmark", Path(__file__).resolve().parents[1] / "scripts" / "binding_benchmark.py")
    bench = sys.modules[spec.name] = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(bench)

    s = bench.SETS["resin"]
    measured = {name: m for name, _h, _g, m in s.pairs}
    assert measured["PFOS"] - measured["PFBA"] == pytest.approx(-5.79, abs=0.02)      # log K from 2.1 to 6.4
    r = bench.compare(s, {n: m - 4.0 for n, m in measured.items()})                 # a common shift is no error
    assert r["mean_absolute_error"] == pytest.approx(0.0, abs=1e-9) and r["offset"] == pytest.approx(-4.0)
    assert r["rank_correlation"] == pytest.approx(1.0) and r["per_CF2"][0] == pytest.approx(r["per_CF2"][1])
    q = bench.SETS["quaternary"]
    r = bench.compare(q, {name: rank for name, _h, _g, rank in q.pairs[:4]})
    assert r["n"] == 4 and "offset" not in r
    for x in bench.SETS.values():                                                   # every molecule can be read
        for _name, host, guest, _m in x.pairs:
            X._structure("", X.group(host)[1])
            X._structure("", X.group(guest)[1])
    file = tmp_path / "r.json"
    file.write_text(json.dumps({f"gfn2/resin/{n}": {"dG_kcal": 1.2 * m} for n, m in measured.items()}))
    assert bench.main([str(file), "--report", "--set", "resin"]) == 0
    assert "per CF2 -0.71 measured, -0.85 computed" in capsys.readouterr().out


def test_ghost_atoms_of_the_psi4_driver():
    from quantabench.chem import psi4_driver as D

    t = {"symbols": ["He", "He"], "positions_A": [[0, 0, 0], [0, 0, 3]], "method": "hf", "basis": "sto-3g"}
    assert D.validate_task(t)["ghosts"] == [] and D.validate_task({**t, "ghosts": [1, 1]})["ghosts"] == [1]
    for bad in ([2], [-1], [0, 1]):
        with pytest.raises(D.TaskError, match="ghosts"):
            D.validate_task({**t, "ghosts": bad})


@pytest.mark.skipif(not __import__("quantabench.chem.eng_xtb", fromlist=["x"]).available()[0] or not B.geometry_engine(),
                    reason="needs the xtb program")
def test_the_water_dimer_with_the_real_xtb():
    b = X.compute("O", "O", "gfn2", solvent="gas", poses=8)
    assert b.best.energy_kcal == pytest.approx(-5.0, abs=0.3)                       # CCSD(T): -5.0
    assert b.best.contacts[0].startswith(("H...O", "O...H")) and 0 < b.free_kcal < 3


def test_the_engines_keep_their_order_whichever_was_imported_first():
    """This module imports the xtb program's engine by itself, before the menus ask for all of them."""
    import os
    import subprocess
    import sys

    code = "{}from quantabench.chem import engines; print(engines.method_keys())"
    env = dict(os.environ, PYTHONPATH=os.pathsep.join(sys.path))
    a, b = (subprocess.run([sys.executable, "-c", code.format(first)], capture_output=True, text=True, env=env, timeout=120).stdout
            for first in ("", "from quantabench.chem import eng_mopac, eng_xtb; "))
    assert a == b and "'tblite-gfn2', 'tblite-gfn1', 'xtb-gfn2'" in a
