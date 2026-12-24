"""Partition coefficients (chem.partition, cli_partition, gui.partition_dialog; PART-1): the arithmetic, xtb's CPCM-X output
(also in fort.6, as conda-forge's builds write it), the ensemble, relatives, the pH, the list and the dialog. A real xtb runs
only where there is one."""

import csv
import json
import math

import pytest
from conftest import HAS_DISPLAY

from quantabench.chem import eng_xtb, external
from quantabench.chem import partition as P

OUT = """
     Free Energy contributions:                       [Eh]        [kcal/mol]
    -------------------------------------------------------------------------
     solvation free energy (dG_solv):             -0.45090E-02    -2.82946
     gas phase energy (E)                         -0.11388E+02
"""
FTOH = "OCCC(F)(F)C(F)(F)F"


def _p(name="x", water=-2.0, octanol=-5.0, **other):
    return P.Partition(name, name, {"water": water, "octanol": octanol, **other}, 1)


# ============================================================================================ the numbers
def test_coefficients_follow_from_the_free_energies():
    p = _p(hexadecane=-3.0)
    assert P.RT_LN10 == pytest.approx(1.3643, abs=1e-4)
    assert p.log_kaw == pytest.approx(-2.0 / P.RT_LN10)
    assert p.log_kow == pytest.approx(3.0 / P.RT_LN10)
    assert p.log_koa == pytest.approx(5.0 / P.RT_LN10)
    assert p.log_kow == pytest.approx(p.log_koa + p.log_kaw)                       # the thermodynamic cycle
    c = p.coefficients()
    assert c["log_k_hexadecane_water"] == pytest.approx(1.0 / P.RT_LN10)
    assert c["log_k_hexadecane_air"] == pytest.approx(3.0 / P.RT_LN10)
    assert P.henry(0.0) == pytest.approx(8.314462618 * 298.15)                     # Kaw = 1: H = RT
    assert [P.henry_text(x) for x in (0.0, 0.91, -1.5, -3.0, -6.0, 4.0)] == [
        "2,480", "20,100", "78.4", "2.48", "2.48e-03", "2.48e+07"]
    r = P.row(p)
    assert r["dG_water_kcal"] == -2.0 and r["log_kaw"] == round(p.log_kaw, 3) and r["henry_Pa_m3_mol"] > 0


def test_the_correction_for_oh_and_iodine():
    p = P.Partition("x", "OCCI", {"water": -2.0, "octanol": -5.0, "hexadecane": -3.0}, 1, groups={"aliphatic OH": 1, "iodine": 1})
    w, o = -2.05 - 1.88, -1.01 - 3.09
    assert p.log_kaw == pytest.approx((-2.0 + w) / P.RT_LN10) and p.log_koa == pytest.approx((5.0 - o) / P.RT_LN10)
    assert p.log_kow == pytest.approx(p.log_koa + p.log_kaw)                       # the cycle still closes
    raw = p.uncorrected()
    assert raw.log_kaw == pytest.approx(-2.0 / P.RT_LN10) and raw.correction_text() == ""
    assert p.log_k("hexadecane", "water") == raw.log_k("hexadecane", "water")      # other solvents: as computed
    assert p.correction_text() == "1 aliphatic OH, 1 iodine" and P.row(p)["corrected_for"] == "1 aliphatic OH, 1 iodine"
    assert P.row(p)["log_kaw_uncorrected"] == round(raw.log_kaw, 3) and P.row(p)["dG_water_kcal"] == -2.0
    from rdkit import Chem

    n = {s: P.count_groups(Chem.MolFromSmiles(s)) for s in ("OCCO", "Oc1ccccc1", "CC(=O)O", "ICCO", "CCC")}
    assert n == {"OCCO": {"aliphatic OH": 2}, "Oc1ccccc1": {}, "CC(=O)O": {}, "ICCO": {"aliphatic OH": 1, "iodine": 1}, "CCC": {}}


def test_ph():
    assert P.ionized(2.0, ph=2.0, pka=7.0) == pytest.approx(2.0, abs=1e-4)
    assert P.ionized(2.0, ph=7.0, pka=7.0) == pytest.approx(2.0 - math.log10(2))
    assert P.ionized(2.0, ph=10.0, pka=7.0) == pytest.approx(-1.0, abs=1e-3)
    assert P.ionized(2.0, ph=7.0, pka=10.0, base=True) == pytest.approx(-1.0, abs=1e-3)
    assert P.ionized(2.0, ph=400.0, pka=0.0) == pytest.approx(-398.0)               # no overflow


def test_from_relatives():
    p, r1, r2 = _p("p", water=0.0), _p("a", water=P.RT_LN10), _p("b", water=0.0)    # computed log Kaw 0, 1, 0
    value, spread, likes = P.from_relatives(p, [(r1, 0.5), (r2, 0.1)])
    assert value == pytest.approx((-0.5 + 0.1) / 2) and spread == pytest.approx(0.3)
    assert [k.name for k in likes] == ["a", "b"] and likes[0].correction == pytest.approx(-0.5)
    assert P.from_relatives(p, [(r1, 0.5)])[1] is None and P.from_relatives(p, []) is None
    assert P.from_relatives(p, [(r1, 0.5)], "log_k_hexadecane_water") is None


def test_ensemble_weighs_the_conformers_in_each_phase():
    kt = P.R_KCAL * P.T_K
    assert P.ensemble([-1.0], [-3.0]) == pytest.approx(-3.0)
    assert P.ensemble([-1.0, -1.0], [-3.0, -3.0]) == pytest.approx(-3.0)            # degenerate: the same in both phases
    # the second conformer is 5 kcal/mol up in the gas phase and 10 better in the solvent: it is the one there
    e2 = -1.0 + 5.0 / P.KCAL_PER_HARTREE
    g = P.ensemble([-1.0, e2], [0.0, -10.0])
    assert g == pytest.approx(-5.0 - kt * math.log(1 + math.exp(-5 / kt)) + kt * math.log(1 + math.exp(-5 / kt)), abs=1e-6)


# ============================================================================================ xtb
def test_parse():
    assert P.parse_dg(OUT) == -2.82946 and P.parse_dg("nothing") is None
    assert P.solvent_key(" 1-Octanol ") == "octanol" and P.solvent_key("n-Hexadecane") == "hexadecane"
    with pytest.raises(P.PartitionError, match="no CPCM-X parameters"):
        P.solvent_key("honey")


class _Run:
    def __init__(self, text, code=0):
        self._t, self.returncode = text, code

    def text(self):
        return self._t

    def tail(self, _n):
        return self._t[-200:]


class _Program:
    via_wsl = False

    def command(self):
        return ["xtb"]


def test_cpcmx_reads_fort6_too_and_never_an_old_one(monkeypatch, tmp_path):
    calls = []

    def run(cmd, folder, **_kw):
        calls.append(cmd)
        if len(calls) == 1:                                       # conda-forge's build: the rest goes to fort.6
            (folder / "fort.6").write_text(OUT)
            return _Run("CPCM-X post-SCF solvation evaluation")
        return _Run("[ERROR] xtb_solv_cpx: honey is not a valid solvent.", 1)

    monkeypatch.setattr(external, "run_program", run)
    monkeypatch.setattr(external, "program_env", lambda *_a, **_k: {})
    assert P.cpcmx(tmp_path, [6], [[0, 0, 0]], "dichloromethane", program=_Program()) == -2.82946
    assert calls[0][-2:] == ["--cpcmx", "methylenechloride"]
    with pytest.raises(external.ExternalProgramError, match="honey is not a valid solvent"):
        P.cpcmx(tmp_path, [6], [[0, 0, 0]], "water", program=_Program())


@pytest.fixture
def fake_xtb(monkeypatch):
    """Geometries as they are, energies by the z of the last atom, and solvation by the solvent's name."""
    from quantabench.chem.optimize import OptResult

    seen = []

    def optimize(atoms, *_a, **_k):
        seen.append(len(atoms))
        return OptResult((-1.0 - 1e-5 * len(seen)) * eng_xtb.HARTREE_EV, True, 1, 0.0)

    monkeypatch.setattr(P, "available", lambda: (True, ""))
    monkeypatch.setattr(external, "require_program", lambda *_a: _Program())
    monkeypatch.setattr(eng_xtb, "native_optimize", optimize)
    monkeypatch.setattr(P, "cpcmx", lambda _d, numbers, _x, s, **_k: {"water": -1.0, "octanol": -4.0}.get(s, -2.0)
                        - 0.01 * len(numbers))
    return seen


def test_compute(fake_xtb):
    ticks = []
    p = P.compute(FTOH, ["Hexadecane"], name="2:2 FTOH", conformers=3, progress=lambda i, n: ticks.append((i, n)))
    assert p.formula == "C4H5F5O" and set(p.dG) == {"water", "octanol", "hexadecane"} and 1 <= p.n_conformers <= 3
    assert p.groups == {"aliphatic OH": 1} and not P.compute(FTOH, corrected=False).correction_text()
    assert p.dG["water"] == pytest.approx(-1.15) and p.dG["hexadecane"] == pytest.approx(-2.15)
    assert ticks[-1][0] == ticks[-1][1] == p.n_conformers * 4
    for bad, why in (("CC(=O)[O-]", "an ion"), ("CCO.O", "more than one molecule"), ("C(", "cannot read")):
        with pytest.raises(P.PartitionError, match=why):
            P.compute(bad)


def test_available_needs_xtb_6_6(monkeypatch):
    info = external.ProgramInfo(name="xtb", path="/x/xtb", source="PATH", version="6.5.1")
    monkeypatch.setattr(external, "find_program", lambda *_a, **_k: info)
    ok, why = P.available()
    assert not ok and "6.6 or later" in why


@pytest.mark.skipif(not P.available()[0], reason="needs the xtb program, 6.6 or later")
def test_ethanol_with_the_real_xtb():
    try:
        p = P.compute("CCO", conformers=2)
    except P.NoCpcmx as exc:                                     # conda-forge's program
        pytest.skip(str(exc))
    assert p.dG["water"] == pytest.approx(-2.81, abs=0.15) and p.uncorrected().log_kow == pytest.approx(0.74, abs=0.15)
    assert p.log_kaw == pytest.approx(-3.6, abs=0.15)              # measured: -3.7 (-5.01 kcal/mol)


# ============================================================================================ the command line
def _cli(*args):
    from quantabench.cli import main

    return main(["partition", "-q", *args])


def test_cli_arguments():
    from quantabench.cli_partition import _key, split_like, split_name

    assert split_name("C=CC") == ("", "C=CC") and split_name("propene=C=CC") == ("propene", "C=CC")
    assert split_like("C=CC=-1.2") == ("", "C=CC", -1.2) and split_like("my own=CC=0.4") == ("my own", "CC", 0.4)
    assert split_like("CCO") == ("", "CCO", None)                                   # its measured value is looked up (test_henry)
    with pytest.raises(ValueError, match="SMILES=VALUE"):
        split_like("not a molecule")
    assert _key("Kow") == "log_kow" and _key("log_k_n-hexadecane_water") == "log_k_hexadecane_water"
    with pytest.raises(ValueError, match="one of log_kaw"):
        _key("solubility")


def test_cli_report_json_and_errors(fake_xtb, capsys, tmp_path):
    assert _cli("ethanol=CCO", "--like", "methanol=CO=-3.7", "--pka", "15.9", "--conformers", "1") == 0
    text = capsys.readouterr().out
    assert text.startswith("ethanol  C2H6O") and "Henry's constant" in text and "methanol: measured -3.70" in text
    assert "log Kaw from a measured relative" in text and "at pH 7.4" in text
    assert "before the correction" in text and "corrected for 1 aliphatic OH" in text
    assert _cli("ethanol=CCO", "--uncorrected", "--conformers", "1") == 0
    assert "correct" not in capsys.readouterr().out
    out = tmp_path / "p.csv"
    assert _cli("CCO", "--json", "--solvent", "hexadecane", "--conformers", "1", "--out", str(out)) == 0
    r = json.loads(capsys.readouterr().out)[0]
    assert r["log_k_hexadecane_water"] and list(csv.DictReader(out.open()))[0]["smiles"] == "CCO"
    assert _cli("CC(=O)[O-]") == 2 and "an ion" in capsys.readouterr().err
    assert _cli() == 2 and _cli("CCO", "--list", "x.csv") == 2 and _cli("--list", "x.csv") == 2


def test_cli_list_goes_on_where_it_stopped(fake_xtb, capsys, tmp_path):
    src, out = tmp_path / "in.csv", tmp_path / "out.csv"
    src.write_text("id,name,smiles\na,ethanol,CCO\nb,acetate,CC(=O)[O-]\nc,propanol,CCCO\n")
    args = ("--list", str(src), "--out", str(out), "--conformers", "1", "--jobs", "2")
    assert _cli(*args) == 0 and "Wrote 2 molecules" in capsys.readouterr().out
    rows = list(csv.DictReader(out.open()))
    assert [r["id"] for r in rows] == ["a", "b", "c"] and "an ion" in rows[1]["error"] and rows[2]["log_kow"]
    n = len(fake_xtb)
    assert _cli(*args) == 0 and len(fake_xtb) == n                                  # nothing left to do
    assert _cli(*args, "--solvent", "hexadecane") == 2 and "other columns" in capsys.readouterr().err


# ============================================================================================ the dialog
@pytest.mark.skipif(not HAS_DISPLAY, reason="needs a display (run under xvfb-run on Linux)")
def test_dialog(fake_xtb, monkeypatch):
    pytest.importorskip("PySide6")
    import time

    from PySide6.QtWidgets import QApplication

    from quantabench.gui.partition_dialog import PartitionDialog

    app = QApplication.instance() or QApplication([])
    dlg = PartitionDialog()
    dlg.smiles.setText("CCO")
    dlg.rel_smiles.setText("CO")
    dlg.rel_value.setValue(-3.74)
    dlg.solvent.setCurrentIndex(dlg.solvent.findData("hexadecane"))
    dlg.conformers.setValue(1)
    dlg.compute()
    end = time.time() + 20
    while dlg._stop is not None and time.time() < end:
        app.processEvents()
        time.sleep(0.01)
    assert dlg.result_ is not None and dlg.relative_ is not None and dlg.go.text() == "Compute"
    cells = {dlg.table.item(r, 0).text() + "|" + dlg.table.item(r, 6).text(): [dlg.table.item(r, c).text() for c in range(6)]
             for r in range(dlg.table.rowCount())}
    kaw = cells["log Kaw|air/water"]
    assert float(kaw[3]) == pytest.approx(-3.74 + dlg.result_.log_kaw - dlg.relative_.log_kaw, abs=0.006) and kaw[4] == ""
    assert float(kaw[1]) == pytest.approx(float(kaw[2]) - 2.05 / P.RT_LN10, abs=0.011) and "1 aliphatic OH" in dlg.status.text()
    assert "log K|n-hexadecane/water" in cells and "ΔG water|free energy of solvation, kcal/mol" in cells
    dlg.ionizes.setChecked(True)                                                    # arithmetic: no new run
    dlg.pka.setValue(4.4)
    n = len(fake_xtb)
    row = [dlg.table.item(0, c).text() for c in range(5)]
    assert float(row[4]) == pytest.approx(float(row[3]) - 3.0, abs=0.02) and len(fake_xtb) == n
    assert dlg.table_text().splitlines()[0].startswith("\tComputed")
    dlg.close()
    dlg.deleteLater()
    app.processEvents()
