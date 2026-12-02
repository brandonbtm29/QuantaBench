"""GUARD-2 / OPENMM-2: the blow-up guard's checks that the run supervisor makes from the engine's files (md.guard): the
potential energy's jump between a LAMMPS log's thermo rows, the bulk NPT's end against its own density plateau, and
"start over, don't resume" after a blow-up. Without LAMMPS or OpenMM: the engine is a stand-in that writes a log.

The thermo rows below are excerpts of real logs (2026-11-27 to 2026-11-29, numbers only): an FF-1 LAMMPS hexane bulk
of 2,100 atoms (its run 0, minimization and warm-up), and the OpenMM C8F18 bulk of 40,352 atoms that blew up with
finite energies at step 248,000 (l4x)."""

import json
import math
from pathlib import Path
from types import SimpleNamespace

import pytest

from quantabench.md import guard as G
from quantabench.md import liquid as L
from quantabench.md import sim
from quantabench.md import supervisor as SV
from quantabench.md import telemetry as T

# LAMMPS (fix-width columns): the run 0 before the thermo style (no PotEng), the minimization (T 0; its first row's
# energy made large here, as a packing with close contacts has), the warm-up's first rows (1.3 kT per atom in the
# first 1000 steps, the largest jump of the healthy runs)
HEXANE_LOG = """\
   Step          Temp          E_pair         E_mol          TotEng         Press     
         0   0             -309.07887      65.970788     -243.10808      1830.9808    
Loop time of 1.127e-06 on 1 procs for 0 steps with 2100 atoms

   Step          Time           Temp          Press          PotEng         KinEng         TotEng        Density           Lx             Ly             Lz      
         0   0              0              1830.9808      5.0e7         0             5.0e7         0.62224995     28.903913      28.903913      28.903913    
       703   703            0             -1246.1077     -655.49851      0             -655.49851      0.62224995     28.903913      28.903913      28.903913    
Loop time of 25.6963 on 1 procs for 703 steps with 2100 atoms

   Step          Time           Temp          Press          PotEng         KinEng         TotEng        Density           Lx             Ly             Lz      
         0   0              298.15         2285.2727     -655.49851      1865.4412      1209.9426      0.62224995     28.903913      28.903913      28.903913    
      1000   500            318.65857     -1488.4861      1002.6965      1993.7576      2996.454       0.62224995     28.903913      28.903913      28.903913    
      2000   1000           304.14129      566.03759      1278.6076      1902.927       3181.5346      0.62224995     28.903913      28.903913      28.903913    
      3000   1500           292.56591      606.52801      1244.5282      1830.5031      3075.0313      0.62224995     28.903913      28.903913      28.903913    
Loop time of 207.546 on 1 procs for 3000 steps with 2100 atoms
"""
# OpenMM's runner writes the same shape: l4x's NPT around its blow-up
L4X_LOG = """\
Step Time Temp PotEng KinEng TotEng Density Lx Ly Lz
246000 236000.0 298.0712 6488.4437 35851.5610 42340.0047 1.780110 79.38054 79.38054 100.64647
247000 237000.0 297.9078 6394.4172 35831.9118 42226.3291 1.772086 79.50019 79.50019 100.79817
248000 238000.0 278030123940447.6562 476495712712620179456.0000 33441052118783760.0000 476529153764738990080.0000 1.739765 79.98948 79.98948 101.41855
249000 239000.0 328519794454309.5625 5862971361150191534080.0000 39513875017197192.0000 5863010875025209163776.0000 1.721991 80.26375 80.26375 101.76629
"""


def _guard(n, kt=G.PE_JUMP_KT, T=298.15):
    return G.ThermoGuard(n, kt, lambda _step: T)


def _feed(tmp_path, text, guard, name="log"):
    p = tmp_path / name
    p.write_text(text, encoding="utf-8")
    T.LogTail(p, on_row=guard.row).poll()
    return guard


# ------------------------------------------------------------------------------------------- the thermo rows
def test_the_jump_check_passes_healthy_rows_and_stops_a_blow_up(tmp_path):
    g = _feed(tmp_path, HEXANE_LOG, _guard(2100))
    assert g.problem is None and g.rows == 6               # the run 0 block has no PotEng; the minimization: T 0
    # the warm-up's first ps moves 1.3 kT per atom: a bound of 1 kT per atom would stop it, 100 does not
    g = _feed(tmp_path, HEXANE_LOG, _guard(2100, kt=1.0))
    assert g.problem.startswith("potential energy -655.499 -> 1002.7 kcal/mol between steps 0 and 1000")
    g = _feed(tmp_path, L4X_LOG, _guard(40352))
    assert g.problem.startswith("potential energy 6394.42 -> 4.76496e+20 kcal/mol between steps 247000 and 248000")
    assert "(more than 100 kT per atom)" in g.problem
    assert g.row(["Step", "Temp", "PotEng"], [250000, 300.0, 0.0]) is None     # the first trip stays the answer
    # a value that is not finite (LAMMPS prints nan), and the thermostat's temperature sets the bound
    g = _feed(tmp_path, "Step Temp PotEng\n0 298 -100\n100 nan -100\n", _guard(100))
    assert "not finite at step 100" in g.problem
    limit = 100.0 * 1000 * G.KB_KCAL
    g = _guard(1000, T=None)                                   # no thermostat temperature: the row's own
    assert g.row(["Step", "Temp", "PotEng"], [0, 400.0, 0.0]) is None
    assert g.row(["Step", "Temp", "PotEng"], [100, 400.0, 0.99 * limit * 400.0]) is None
    assert g.row(["Step", "Temp", "PotEng"], [200, 400.0, -0.1 * limit * 400.0]) is not None


def test_the_jump_check_starts_again_with_the_step_counter(tmp_path):
    """The slab's input reads the bulk's end (a row at the bulk's last step), opens the box and starts its step
    counter at 0 again: no comparison across that; nor across rows without dynamics."""
    text = ("Step Temp PotEng\n5000 298 -100\n"
            "Step Temp PotEng\n0 298 1e9\n100 299 1e9\n"         # reset_timestep 0: a new stretch of dynamics
            "Step Temp PotEng\n100 0 5e12\n100 0 -10\n"            # a run 0 / minimization: T 0
            "Step Temp PotEng\n100 300 -12\n")
    g = _feed(tmp_path, text, _guard(10))
    assert g.problem is None
    assert G.ThermoGuard(0, 100.0, lambda s: 298.0).row(["Step", "Temp", "PotEng"], [0, 1.0, 1e30]) is None


def test_the_thermostat_temperature_follows_the_melt_and_cool():
    cfg = {"temperature": 298.15, "anneal_temperature": 400.0}
    anneal, cool, npt = sim.Stage("anneal", "nvt", 100, 200), sim.Stage("cool", "nvt", 200, 300), \
        sim.Stage("npt", "npt", 300, 400)
    assert G.thermostat_T(anneal, 150, cfg) == 400.0
    assert G.thermostat_T(cool, 250, cfg) == pytest.approx((400.0 + 298.15) / 2)
    assert G.thermostat_T(cool, 200, cfg) == 400.0 and G.thermostat_T(npt, 350, cfg) == 298.15
    assert G.thermostat_T(anneal, 150, {"temperature": 298.15}) == 298.15        # no melt-and-cool
    assert G.thermostat_T(None, 0, {}) is None


def test_the_guard_settings_come_from_the_record():
    rec = {"on": True, "energy_kt_per_atom": 50.0, "bulk_end_plateau_tolerance": 0.1}
    assert G.settings(rec, "lammps") == {"pe_kt": 50.0, "plateau": 0.1}
    # SLAB-START-1's record (no plateau tolerance yet): the default
    assert G.settings({"on": True, "energy_kt_per_atom": 100.0}, "lammps") == {"pe_kt": 100.0, "plateau": 0.05}
    assert G.settings({"on": False}, "openmm") is None
    # folders written before the guard recorded itself: OpenMM's runner applies its defaults, LAMMPS' inputs have none
    assert G.settings({}, "openmm", {}) == {"pe_kt": G.PE_JUMP_KT, "plateau": G.PLATEAU_TOL}
    assert G.settings({}, "openmm", {"guard": False}) is None
    assert G.settings({}, "lammps", {"guard": True}) is None


# ------------------------------------------------------------------------------------------- the plateau
def _series(k=1000, rho=1.755, rel=0.007, tail=None):
    """1-ps density blocks with a deterministic wiggle of ``rel``; ``tail`` (factor) moves the last tenth."""
    out = []
    for i in range(k):
        v = rho * (1.0 + rel * math.sin(1.7 * i) * math.cos(0.31 * i))
        if tail is not None and i >= k - k // 10:
            v *= tail
        out.append((1000 * (i + 1), v))
    return out


def test_the_bulk_end_against_its_own_plateau():
    why, nums = G.plateau_problem(_series())
    assert why is None and nums["ratio"] == pytest.approx(1.0, abs=0.003) and nums["tail_blocks"] == 100
    assert nums["window_blocks"] == 400
    why, nums = G.plateau_problem(_series(rel=0.018, tail=1.03))       # a 2,000-atom box's noise and a 3 % step
    assert why is None
    why, nums = G.plateau_problem(_series(tail=0.865))                  # l4x: its last tenth 0.865 x its plateau
    assert why.startswith("its density over the NPT's last 100 density blocks averaged 1.5")
    assert "x the NPT's own plateau 1.7" in why and "(more than 5% off)" in why
    assert nums["ratio"] == pytest.approx(0.865, abs=0.003)
    assert G.plateau_problem(_series(tail=1.06))[0] and G.plateau_problem(_series(tail=1.06), tol=0.1)[0] is None
    # a box that boils off through the NPT's second half
    drift = [(s, v * (1.0 - 0.4 * max(0.0, i / 1000 - 0.5))) for i, (s, v) in enumerate(_series())]
    assert G.plateau_problem(drift)[0]
    assert G.plateau_problem(_series(k=40)) == (None, {})                # a test protocol's NPT: not checked
    bad = _series()
    bad[-1] = (bad[-1][0], float("nan"))
    assert G.plateau_problem(bad)[0] == "its density is not finite"


def test_density_blocks_from_bulk_density_txt(tmp_path):
    p = tmp_path / "bulk_density.txt"
    p.write_text("# Time-averaged data for fix rhoavg\n# TimeStep v_rho v_vol v_lxv v_lyv v_lzv v_pev\n"
                 "2000 1.70 1 1 1 1 0\n1000 1.60 1 1 1 1 0\n2000 1.75 1 1 1 1 0\n3000 1.76 1 1 1 1 0\nbroken\n",
                 encoding="utf-8")
    assert G.read_density_blocks(p) == [(1000, 1.60), (2000, 1.75), (3000, 1.76)]      # a resume's rewrite wins
    assert G.read_density_blocks(tmp_path / "none.txt") == []


def test_blow_ups_are_started_over_not_resumed():
    assert G.is_blowup("QB_ERROR: RunFailed: temperature 2.78e+14 K, outside 0.5-2 x the thermostat's 298.15 K at "
                       "step 248000: the run blew up (blow-up guard)")
    assert G.is_blowup("QB_ERROR: RunFailed: the energy is not finite at step 499000 (the run blew up)")
    assert G.is_blowup("QB_ERROR: blow-up guard: T 900 K against a thermostat target of 298.15 K, pe 1 kcal/mol")
    assert not G.is_blowup("ERROR: Lost atoms: original 540 current 539") and not G.is_blowup(None)
    assert "md resume" in G.START_OVER and "new folder" in G.START_OVER


# ------------------------------------------------------------------------------------------- the supervisor
@pytest.fixture(scope="module")
def hexane():
    from quantabench.md import forcefield as F

    return F.type_molecule("CCCCCC", "hexane", "oplsaa")


def _config(**kw):
    base = dict(lateral=18.0, slab_thickness=18.0, packing="lattice", dispersion="cutoff8", thermo_every=100,
                warmup_ps=0.5, compress_ps=1.0, bulk_ns=0.003, settle_ns=0.001, production_ns=0.008,
                pressure_every=10, profile_every=10, profile_repeat=10, profile_freq=100, restart_every=1000,
                dump_every=500, vacuum=20.0, orientation="aligned")
    base.update(kw)
    return L.LiquidSlabConfig(**base)


def _rows(first, last, every, pe, bad_at=None):
    out = []
    for s in range(first, last + 1, every):
        e = 1e20 if bad_at is not None and s >= bad_at else pe + 3.0 * math.sin(s / 300.0)
        out.append(f"{s:10d} {s * 0.5:12.1f} {298.15 + 2.0 * math.cos(s / 500.0):14.6f} 12.5 {e:16.6f} 500 1000 "
                   "0.66 18 18 18")
    return out


HEAD = "   Step          Time           Temp          Press          PotEng         KinEng         TotEng        " \
       "Density           Lx             Ly             Lz"


def _bulk_chunks(last, bad_at=None):
    """A LAMMPS bulk log in chunks as it grows: the minimization, then the dynamics, every 100 steps."""
    chunks = [f"{HEAD}\n         0   0  0  1830  5.0e7  0  5.0e7  0.62  18 18 18\n"
              f"       703   703  0  -1246  -655  0  -655  0.62  18 18 18\nLoop time of 25 on 1 procs for 703 steps\n"]
    rows = _rows(0, last, 100, 500.0, bad_at)
    for k in range(0, len(rows), 20):
        chunks.append(("" if k else HEAD + "\n") + "\n".join(rows[k:k + 20]) + "\n")
    return chunks


class FakeLammps:
    """``external.run_program`` for a LAMMPS that writes ``script[part]``'s chunks into the log one by one, asking
    ``should_stop`` after each (as the real one is polled), then the part's files and done tag."""

    def __init__(self, script, density=None, ask_after_last=True, returncode=0, wall_time=False):
        self.script, self.density, self.ask_after_last = script, density, ask_after_last
        self.returncode, self.wall_time = returncode, wall_time
        self.calls = []

    def __call__(self, cmd, cwd, *, should_stop=None, **_kw):
        from quantabench.chem.optimize import Cancelled

        cwd = Path(cwd)
        part = "bulk" if "in.bulk" in cmd[cmd.index("-in") + 1] else "slab"
        self.calls.append(part)
        log = cwd / f"log.{part}"
        log.write_text("LAMMPS (stand-in)\n", encoding="utf-8")
        chunks = self.script[part]
        for i, text in enumerate(chunks):
            with open(log, "a", encoding="utf-8") as fh:
                fh.write(text)
            if should_stop is not None and (self.ask_after_last or i < len(chunks) - 1) and should_stop():
                raise Cancelled()
        if part == "bulk":
            (cwd / "bulk_density.txt").write_text(
                "# TimeStep v_rho\n" + "".join(f"{s} {v:.6f}\n" for s, v in self.density), encoding="utf-8")
            (cwd / "bulk_final.data").write_text("stand-in\n", encoding="utf-8")
        with open(log, "a", encoding="utf-8") as fh:
            fh.write("QB_BULK done: bulk_final.data written\n" if part == "bulk" else "QB_SLAB done\n")
            if self.wall_time:
                fh.write("Total wall time: 0:00:42\n")
        return SimpleNamespace(returncode=self.returncode)


def _run(folder, monkeypatch, fake):
    from quantabench.chem import external
    from quantabench.md import bench

    info = bench.LammpsInfo("/opt/lmp", "test", "4 Jul 2026", ["KSPACE", "MOLECULE", "OPENMP"], {}, None)
    monkeypatch.setattr(SV, "find_engine", lambda path=None: (info, ""))
    monkeypatch.setattr(external, "run_program", fake)
    return SV.Supervisor(folder, variant="cpu", threads=1, priority="low", echo=None, progress_every_s=0.0).run()


def _slab_script():
    return ["Step Temp PotEng\n" + "\n".join(f"{s} 298.0 {700 + (s % 7)}" for s in range(0, 9001, 1000)) + "\n"]


def test_the_supervisor_stops_a_lammps_run_whose_energy_jumps(hexane, tmp_path, monkeypatch, capsys):
    folder = tmp_path / "jump"
    L.write_liquid_slab(hexane, folder, _config(), density_estimate=0.66)
    last = sim.Run.load(folder).protocol.part("bulk").last_step
    fake = FakeLammps({"bulk": _bulk_chunks(last, bad_at=2500), "slab": _slab_script()}, _series(100))
    run = _run(folder, monkeypatch, fake)
    seg = run.segments[-1]
    assert run.state == "failed" and fake.calls == ["bulk"] and (seg.part, seg.status) == ("bulk", "failed")
    assert seg.error.startswith("QB_ERROR: blow-up guard: potential energy ") and "between steps 2400 and 2500" in \
        seg.error and seg.error.endswith("(the run supervisor, from the log)")
    assert seg.last_step < last and not (folder / "bulk_final.data").exists()       # stopped there, not at the end
    log = (folder / "log.bulk").read_text(encoding="utf-8").splitlines()
    assert log[-1] == seg.error and T.summarize_log(folder / "log.bulk").errors[-1] == seg.error
    sup = (folder / sim.SUPERVISOR_LOG).read_text(encoding="utf-8")
    assert G.START_OVER in sup and "continue with" not in sup
    assert G.START_OVER in SV.format_status(SV.read_status(folder))
    from quantabench import cli

    assert cli.main(["md", "status", str(folder)]) == 0
    assert "the run blew up: start it over" in capsys.readouterr().out


def test_md_resume_refuses_a_run_that_blew_up_without_after_blowup(hexane, tmp_path, monkeypatch, capsys):
    """Brandon (2026-12-02, #97 question 11): md resume refuses a run whose last segment blew up; --after-blowup
    continues anyway and says so in supervisor.log; md status names the override."""
    folder = tmp_path / "jump"
    L.write_liquid_slab(hexane, folder, _config(), density_estimate=0.66)
    last = sim.Run.load(folder).protocol.part("bulk").last_step
    fake = FakeLammps({"bulk": _bulk_chunks(last, bad_at=2500), "slab": _slab_script()}, _series(100))
    assert _run(folder, monkeypatch, fake).state == "failed"
    st = SV.read_status(folder)
    assert SV.blowup_error(st).startswith("QB_ERROR: blow-up guard: potential energy ")
    assert "md resume --after-blowup continues anyway" in SV.format_status(st)
    with pytest.raises(sim.RunError, match="md resume --after-blowup continues anyway"):
        SV.Supervisor(folder, variant="cpu", threads=1, echo=None, resume=True).run()
    from quantabench import cli

    capsys.readouterr()
    assert cli.main(["md", "resume", str(folder)]) == 2
    assert "the run blew up: start it over" in capsys.readouterr().err

    class Past(Exception):
        pass

    def past(_folder):                                # the step right after the check: it was passed
        raise Past

    monkeypatch.setattr(SV, "clear_stop", past)
    with pytest.raises(Past):
        SV.Supervisor(folder, variant="cpu", threads=1, echo=None, resume=True, after_blowup=True).run()
    assert "Resuming a run that blew up (--after-blowup)" in (folder / sim.SUPERVISOR_LOG).read_text(encoding="utf-8")
    cmd = SV.supervisor_command(folder, resume=True, after_blowup=True)
    assert cmd[3:5] == ["md", "resume"] and "--after-blowup" in cmd
    assert "--after-blowup" not in SV.supervisor_command(folder, resume=False, after_blowup=True)
    assert SV.blowup_error({**st, "state": "paused"}) == ""
    assert SV.blowup_error({"state": "failed", "segments": [{"status": "failed", "error": "ERROR: Lost atoms"}]}) == ""


def test_an_error_after_the_bulk_stops_the_run_before_the_slab(hexane, tmp_path, monkeypatch):
    """Brandon (2026-12-02, #98 question 20): an error in the checks after the bulk stops the run before the slab;
    md resume continues with the slab; --ignore-preflight does not stop."""
    from quantabench.md import preflight as PF

    bad = [PF.Finding("equilibration", "error", "the bulk never settled", "a longer NPT", when="bulk")]
    monkeypatch.setattr(PF, "after_part", lambda folder, run, part: bad if part.name == "bulk" else [])
    from quantabench.chem import external
    from quantabench.md import bench

    info = bench.LammpsInfo("/opt/lmp", "test", "4 Jul 2026", ["KSPACE", "MOLECULE", "OPENMP"], {}, None)
    monkeypatch.setattr(SV, "find_engine", lambda path=None: (info, ""))
    for name, ignore in (("stop", False), ("ignore", True)):
        folder = tmp_path / name
        L.write_liquid_slab(hexane, folder, _config(), density_estimate=0.66)
        last = sim.Run.load(folder).protocol.part("bulk").last_step
        fake = FakeLammps({"bulk": _bulk_chunks(last), "slab": _slab_script()}, _series(100))
        monkeypatch.setattr(external, "run_program", fake)
        run = SV.Supervisor(folder, variant="cpu", threads=1, priority="low", echo=None, progress_every_s=0.0,
                            ignore_preflight=ignore).run()
        log = (folder / sim.SUPERVISOR_LOG).read_text(encoding="utf-8")
        if not ignore:
            assert run.state == "stopped" and fake.calls == ["bulk"] and run.part_done("bulk")
            assert "Stopped before the slab: the checks after the bulk found 1 error(s)" in log
            assert "the bulk never settled" in sim.read_json(folder / sim.PROGRESS_FILE)["message"]
            run = SV.Supervisor(folder, variant="cpu", threads=1, priority="low", echo=None,
                                progress_every_s=0.0, resume=True).run()
            assert run.state == "done" and fake.calls == ["bulk", "slab"]
        else:
            assert run.state == "done" and fake.calls == ["bulk", "slab"]
            assert "1 error(s) overridden (--ignore-preflight)" in log


def test_the_supervisor_reads_the_last_rows_after_lammps_ended(hexane, tmp_path, monkeypatch):
    """A jump in the rows LAMMPS wrote just before it ended normally fails the segment too."""
    folder = tmp_path / "late"
    L.write_liquid_slab(hexane, folder, _config(), density_estimate=0.66)
    last = sim.Run.load(folder).protocol.part("bulk").last_step
    fake = FakeLammps({"bulk": _bulk_chunks(last, bad_at=last), "slab": _slab_script()}, _series(100),
                      ask_after_last=False)
    run = _run(folder, monkeypatch, fake)
    assert run.state == "failed" and "blow-up guard: potential energy" in run.segments[-1].error
    assert fake.calls == ["bulk"]


def test_the_supervisor_refuses_a_bulk_off_its_plateau(hexane, tmp_path, monkeypatch):
    folder = tmp_path / "plateau"
    L.write_liquid_slab(hexane, folder, _config(), density_estimate=0.66)
    last = sim.Run.load(folder).protocol.part("bulk").last_step
    fake = FakeLammps({"bulk": _bulk_chunks(last), "slab": _slab_script()}, _series(100, tail=0.8))
    run = _run(folder, monkeypatch, fake)
    seg = run.segments[-1]
    assert run.state == "failed" and fake.calls == ["bulk"] and seg.status == "failed"
    assert seg.error.startswith("QB_ERROR: blow-up guard: the bulk's end: its density over the NPT's last 10 density "
                                "blocks") and seg.error.endswith("(bulk_final.data renamed bulk_final.rejected.data)")
    assert not (folder / "bulk_final.data").exists() and (folder / "bulk_final.rejected.data").is_file()
    assert not run.part_done("bulk")                                    # md resume would run the bulk again
    assert G.START_OVER in (folder / sim.SUPERVISOR_LOG).read_text(encoding="utf-8")
    assert json.loads((folder / "run.json").read_text(encoding="utf-8"))["segments"][-1]["status"] == "failed"


def test_a_healthy_run_goes_through_and_the_guard_off_checks_nothing(hexane, tmp_path, monkeypatch):
    folder = tmp_path / "ok"
    L.write_liquid_slab(hexane, folder, _config(), density_estimate=0.66)
    last = sim.Run.load(folder).protocol.part("bulk").last_step
    run = _run(folder, monkeypatch, FakeLammps({"bulk": _bulk_chunks(last), "slab": _slab_script()}, _series(100)))
    assert run.state == "done" and [s.status for s in run.segments] == ["done", "done"]
    sup = (folder / sim.SUPERVISOR_LOG).read_text(encoding="utf-8")
    assert "Bulk end: the NPT's last 10 density blocks at " in sup and "(within 5%): ok" in sup
    off = tmp_path / "off"
    L.write_liquid_slab(hexane, off, _config(guard=False), density_estimate=0.66)
    run = _run(off, monkeypatch, FakeLammps({"bulk": _bulk_chunks(last, bad_at=2500), "slab": _slab_script()},
                                            _series(100, tail=0.8)))
    assert run.state == "done" and "blow-up" not in (off / sim.SUPERVISOR_LOG).read_text(encoding="utf-8")


def test_a_lammps_signalled_after_its_input_ran_to_the_end_is_done(hexane, tmp_path, monkeypatch):
    """OPENMM-2: an MPI build of LAMMPS can end with a signal in MPI_Finalize (exit -15 on macOS with the PyPI wheel's
    MPICH) after it has written everything: the done tag and "Total wall time" decide; without them it failed."""
    for name, wall, state in (("wall", True, "done"), ("cut", False, "failed")):
        folder = tmp_path / name
        L.write_liquid_slab(hexane, folder, _config(), density_estimate=0.66)
        last = sim.Run.load(folder).protocol.part("bulk").last_step
        run = _run(folder, monkeypatch, FakeLammps({"bulk": _bulk_chunks(last), "slab": _slab_script()},
                                                   _series(100), returncode=-15, wall_time=wall))
        assert run.state == state, [(s.status, s.error) for s in run.segments]
        assert all(s.returncode == -15 for s in run.segments)
    assert "LAMMPS ended with signal 15 after its input had run to the end" in (
        tmp_path / "wall" / sim.SUPERVISOR_LOG).read_text(encoding="utf-8")
    assert sim.Run.load(tmp_path / "cut").segments[0].error == "LAMMPS exited with code -15"
    st = T.LogState()
    assert not SV._finished_then_signalled(0, st, tmp_path / "none.txt")          # a normal exit decides itself
    st.wall_time = "Total wall time: 0:00:42"
    assert SV._finished_then_signalled(-15, st, tmp_path / "none.txt")
    assert not SV._finished_then_signalled(3, st, tmp_path / "none.txt")          # QB_ERROR's quit 3: failed


def test_the_plateau_check_of_an_openmm_bulk(hexane, tmp_path):
    """Both engines: the supervisor checks an OpenMM bulk's end against its plateau too, also in a folder written
    before the guard recorded itself (OpenMM's runner applies the defaults there); a LAMMPS folder from before has
    no guard."""
    folder = tmp_path / "omm"
    L.write_liquid_slab(hexane, folder, _config(engine="openmm"), density_estimate=0.66)
    (folder / "bulk_density.txt").write_text("".join(f"{s} {v}\n" for s, v in _series(200, tail=1.2)),
                                             encoding="utf-8")
    for legacy in (False, True):
        (folder / "bulk_final.data").write_text("stand-in\n", encoding="utf-8")
        run = sim.Run.load(folder)
        if legacy:
            run.protocol.guard = {}
        seg = sim.Segment(1, "bulk", status="done")
        SV.Supervisor(folder, echo=None)._bulk_end_check(run, run.protocol.part("bulk"), seg)
        assert seg.status == "failed" and "x the NPT's own plateau" in seg.error and "more than 5% off" in seg.error
        assert (folder / "bulk_final.rejected.data").is_file() and not (folder / "bulk_final.data").exists()
    lam = tmp_path / "lam"
    L.write_liquid_slab(hexane, lam, _config(), density_estimate=0.66)
    (lam / "bulk_density.txt").write_text("".join(f"{s} {v}\n" for s, v in _series(200, tail=1.2)), encoding="utf-8")
    run = sim.Run.load(lam)
    run.protocol.guard = {}
    seg = sim.Segment(1, "bulk", status="done")
    SV.Supervisor(lam, echo=None)._bulk_end_check(run, run.protocol.part("bulk"), seg)
    assert seg.status == "done"
