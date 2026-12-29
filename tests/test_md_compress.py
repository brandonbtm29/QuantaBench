"""A lattice start's NVT compression in several LAMMPS runs (md.liquid.compress_chunks). PPPM sets the margins of its
grid when a run starts, and one 50 ps run from 49.5 to 32.2 Å (100 C6F14) stopped with "Out of range atoms - cannot
compute PPPM" at 34.7 Å (FF-2 gate, 2026-12-06). in.bulk, a resumed bulk segment and the MD benchmark's in.prep now
split the compression into runs along the same straight path, to the same box, in the same total time; a tiny LAMMPS
run (skipped without lmp) ends each run at its box."""

import math
import os
import re
import subprocess

import pytest
from test_md_liquid import _check_input_syntax
from test_md_sim import _check_syntax as _check_segment_syntax

from quantabench.md import bench, sim
from quantabench.md import forcefield as F
from quantabench.md import liquid as L
from quantabench.md import telemetry as T

C6F14 = "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"
DEFORM = re.compile(r"^fix\s+squeeze all deform 1 x final 0\.0 (\S+) y final 0\.0 (\S+) z final 0\.0 (\S+) remap x$",
                    re.M)
END_VAR = re.compile(r"^variable (compress_end_\d+)\s+equal v_warmup_end\+round\((\d+)\*v_compress_steps/(\d+)\)$", re.M)


@pytest.fixture(scope="module")
def c6f14():
    return F.type_molecule(C6F14, "C6F14", "oplsaa")


def _round(x: float) -> int:
    """LAMMPS' round() of a positive number (half up)."""
    return math.floor(x + 0.5)


def _boxes(text: str) -> list[tuple[float, float, float]]:
    return [tuple(float(v) for v in m) for m in DEFORM.findall(text)]


def _block(text: str) -> list[str]:
    """The compression stage's commands (comments and blank lines dropped), first word(s) only."""
    s = text.index("# --- 3. lattice start")
    e = text.index("unfix           nvt", s)
    out = []
    for line in text[s:e].splitlines() + ["unfix           nvt"]:
        w = line.split()
        if w and not w[0].startswith("#"):
            out.append(" ".join(w[:2]) if w[0] in ("fix", "unfix") else w[0])
    return out


# ------------------------------------------------------------------------------------------- the rule
def test_runs_of_the_gate_box():
    """The FF-2 gate's C6F14 box (100 molecules, 49.46 -> 32.24 Å): 11 runs, evenly spaced on the line from the packed
    box to the target, each shrinking every edge by at most 5 %, the last exactly at the target. The gate patch's 5
    runs (the last one 9.6 %) went through; the one run stopped at 34.7 Å, the box 30 % smaller."""
    start, target = (49.456276, 49.456276, 49.456276), (32.240542, 32.240542, 32.240542)
    boxes = L.compress_chunks(start, target)
    assert len(boxes) == 11 and boxes[-1] == target
    prev = start
    for k, box in enumerate(boxes, start=1):
        for p, x, l0, l1 in zip(prev, box, start, target):
            assert x < p                                                    # monotonic
            assert x == pytest.approx(l0 + (l1 - l0) * k / 11, abs=1e-12)   # the same straight path, evenly spaced
            assert (p - x) / p <= L.COMPRESS_MAX_SHRINK
        prev = box
    assert (boxes[-2][0] - target[0]) / boxes[-2][0] == pytest.approx(0.0463, abs=1e-4)   # the last run shrinks most
    assert len(L.compress_chunks(start, target, max_shrink=0.10)) == 5                    # the gate patch's count
    assert L.compress_chunks(start, target, max_shrink=0.36) == [target]                  # one run, as before


def test_runs_of_other_boxes():
    assert L.compress_chunks((30.0, 30.0, 30.0), (30.0, 30.0, 30.0)) == [(30.0, 30.0, 30.0)]
    assert L.compress_chunks((30.0, 30.0, 30.0), (32.0, 32.0, 32.0)) == [(32.0, 32.0, 32.0)]   # growing: one run
    assert L.compress_chunks((31.0, 31.0, 20.5), (30.0, 30.0, 20.0)) == [(30.0, 30.0, 20.0)]   # within 5 %: one
    # every edge counts: the one that shrinks most sets the number of runs
    boxes = L.compress_chunks((40.0, 40.0, 30.0), (34.0, 34.0, 20.0))
    assert len(boxes) == 10 and boxes[-1] == (34.0, 34.0, 20.0)
    for a, b in zip([(40.0, 40.0, 30.0), *boxes], boxes):
        assert all(y < x and (x - y) / x <= L.COMPRESS_MAX_SHRINK for x, y in zip(a, b))
    for bad in (((30.0, 30.0), (20.0, 20.0)), ((30.0, 30.0, 0.0), (20.0, 20.0, 20.0))):
        with pytest.raises(ValueError, match="box edges"):
            L.compress_chunks(*bad)
    for s in (0.0, 1.0):
        with pytest.raises(ValueError, match="max_shrink"):
            L.compress_chunks((30.0, 30.0, 30.0), (20.0, 20.0, 20.0), max_shrink=s)


# ------------------------------------------------------------------------------------------- the inputs
def test_lattice_bulk_input_compresses_in_runs(c6f14, tmp_path):
    """in.bulk of a lattice start: one fix deform run per box of compress_chunks, monotonic, ending at the target box;
    the runs' end steps split the stage's steps evenly and the last is compress_end, so the stage (and its time) is
    the one the single run had; every run has the guard and pause checks with its own end step."""
    s = L.write_liquid_slab(c6f14, tmp_path, L.LiquidSlabConfig(lateral=34.0, slab_thickness=20.0, packing="lattice", conformers=1),
                            density_estimate=1.67, force=True)
    cfg = s.config
    bulk = (tmp_path / "in.bulk").read_text(encoding="utf-8")
    _check_input_syntax(bulk)
    want = L.compress_chunks(s.box, s.target_box)
    n = len(want)
    assert n == 10                                       # random orientations: a 1.49x larger lattice box
    got = _boxes(bulk)
    assert len(got) == n and all(g == pytest.approx(w, abs=1e-6) for g, w in zip(got, want))
    assert bulk.count(L.deform_line(s.target_box)) == 1 and got[-1] == tuple(float(f"{x:.6f}") for x in s.target_box)
    for a, b in zip([tuple(s.box), *got], got):
        assert all(y < x for x, y in zip(a, b))
    # the steps: the stage is unchanged (compress_ps, compress_steps, compress_end); its runs split it evenly
    for line in ("variable compress_ps    index 50", "variable compress_steps equal round(v_compress_ps*1000/v_dt)",
                 "variable compress_end   equal v_warmup_end+v_compress_steps",
                 "variable npt_end        equal v_compress_end+v_bulk_steps"):
        assert line in bulk, line
    ends = END_VAR.findall(bulk)
    assert [(v, int(k), int(m)) for v, k, m in ends] == [(f"compress_end_{k}", k, n) for k in range(1, n)]
    dt = float(cfg.timestep)
    w, c = _round(cfg.warmup_ps * 1000.0 / (0.5 * dt)), _round(cfg.compress_ps * 1000.0 / dt)
    steps = [w + _round(k * c / n) for k in range(1, n)] + [w + c]
    assert steps == sorted(set(steps)) and steps[-1] - w == c == 50_000
    stage = {x.name: x for x in sim.Run.load(tmp_path).protocol.part("bulk").stages}["compress"]
    assert (stage.start, stage.end) == (w, w + c) == (20_000, 70_000)
    for (k, box), step in zip(enumerate(want), steps):     # each run ends where the single run would have been
        on_line = [l0 + (l1 - l0) * (step - w) / c for l0, l1 in zip(s.box, s.target_box)]
        assert box == pytest.approx(on_line, abs=0.5 * (s.box[0] - s.target_box[0]) / c + 1e-9), k
    runs = re.findall(r"^run\s+\$\{(compress_end\w*)\} upto$", bulk, re.M)
    assert runs == [f"compress_end_{k}" for k in range(1, n)] + ["compress_end"]
    assert _block(bulk) == ["fix nvt", *["fix squeeze", "run", "if", "if", "unfix squeeze"] * n, "unfix nvt"]
    for end in runs:
        assert f'if "$(step) < ${{{end}}}" then "write_restart bulk.pause.restart"' in bulk
    assert bulk.count("QB_ERROR: blow-up guard: T") == n + 2                 # + the warm-up's and the NPT's
    assert "# in 10 runs along one straight path" in bulk
    readme = (tmp_path / "README.txt").read_text(encoding="utf-8")
    assert "50 ps NVT compression to that box (10 runs along one path)" in readme


def test_a_resumed_bulk_continues_the_runs(c6f14, tmp_path):
    """A segment resumed inside the compression: the same boxes (from liquid_setup.json's packed box), each run
    skipped once the checkpoint's step is past its end; the run it resumes in goes to its own box."""
    cfg = L.LiquidSlabConfig(lateral=34.0, slab_thickness=20.0, packing="lattice", conformers=1)
    L.write_liquid_slab(c6f14, tmp_path, cfg, density_estimate=1.67, force=True)
    bulk = (tmp_path / "in.bulk").read_text(encoding="utf-8")
    for kind in ("restart", "data"):
        name = L.write_segment_input(tmp_path, "bulk", sim.Checkpoint(kind, f"bulk.pause.{kind}", 45_000), 2)
        seg = (tmp_path / name).read_text(encoding="utf-8")
        _check_segment_syntax(seg)                       # every jump has its label
        assert _boxes(seg) == _boxes(bulk) and len(_boxes(seg)) == 10
        assert 'if "$(step) >= ${compress_end}" then "jump SELF qb_after_compress"' in seg
        assert END_VAR.findall(seg) == END_VAR.findall(bulk)
        deforms = [m.start() for m in DEFORM.finditer(seg)]
        for k in range(1, 10):
            skip = seg.index(f'if "$(step) >= ${{compress_end_{k}}}" then "jump SELF qb_after_compress_{k}"')
            label = seg.index(f"label           qb_after_compress_{k}")
            assert skip < deforms[k - 1] < seg.index("unfix           squeeze", deforms[k - 1]) < label < deforms[k]
        assert seg.index("label           qb_after_compress\n") > deforms[-1]
    meta = L.read_setup(tmp_path)
    with pytest.raises(ValueError, match="packed box"):
        L.resume_input(c6f14, cfg.resolved(), "bulk", "bulk.pause.restart", compress_to=meta["box_target_A"])


def test_small_compressions_and_packmol_starts_are_unchanged(c6f14):
    """A compression within 5 % is the one run it always was, line for line; a Packmol start has none."""
    cfg = L.LiquidSlabConfig(lateral=34.0, slab_thickness=20.0, packing="lattice", conformers=1).resolved()
    one = L.bulk_input(c6f14, cfg, (34.0, 34.0, 20.0), compress_from=(35.0, 35.0, 20.5))
    old = ["# --- 3. lattice start: NVT compression to the estimated liquid density (fix deform) ---",
           "fix             nvt all nvt temp ${T} ${T} ${tdamp}",
           "fix             squeeze all deform 1 x final 0.0 34.000000 y final 0.0 34.000000 z final 0.0 20.000000 "
           "remap x",
           "run             ${compress_end} upto"]
    assert "\n".join(old) in one and "compress_end_" not in one and "runs along one" not in one
    assert one.count("fix             squeeze") == 1
    none = L.bulk_input(c6f14, cfg, None)
    assert "squeeze" not in none and "compress_end" not in none
    with pytest.raises(ValueError, match="packed box"):
        L.bulk_input(c6f14, cfg, (34.0, 34.0, 20.0))


def test_benchmark_prep_compresses_in_runs(c6f14):
    """The MD benchmark's in.prep: the same runs (compress_chunks) over its 2,000 steps, then the 1,000-step relax."""
    target, start = (37.0, 37.0, 37.0), (52.0, 52.0, 52.0)
    want = L.compress_chunks(start, target)
    n = len(want)
    prep = bench._prep_input(c6f14, target, start_box=start)
    assert n == 8 and _boxes(prep) == [tuple(float(f"{x:.6f}") for x in b) for b in want]
    runs = [int(x) for x in re.findall(r"^run\s+(\d+) upto$", prep, re.M)]
    assert runs == [k * bench.COMPRESS_STEPS // n for k in range(1, n + 1)] and runs[-1] == bench.COMPRESS_STEPS
    assert prep.count("unfix           squeeze") == n
    assert "run             2000 upto\nunfix           squeeze\nrun             1000\nunfix           nvt" in prep
    one = bench._prep_input(c6f14, target, start_box=(37.5, 37.5, 37.5))
    assert one.count("fix             squeeze") == 1 and "run             2000\nunfix           squeeze" in one
    assert "upto" not in one


# ------------------------------------------------------------------------------------------- LAMMPS
W, C = 400, 1000                    # the tiny bulk's warm-up (0.2 ps at 0.5 fs) and compression (1 ps at 1 fs) steps
ENDS = [W + _round(k * C / 4) for k in range(1, 5)]     # its 4 compression runs' end steps: 650, 900, 1150, 1400


def _tiny_bulk(folder):
    """A tiny hexane lattice whose compression is 4 runs, and the lmp QuantaBench finds (skipped without one)."""
    info, why = bench.find_lammps()
    if info is None:
        pytest.skip(why)
    tm = F.type_molecule("CCCCCC", "hexane", "oplsaa")
    cfg = L.LiquidSlabConfig(lateral=26.0, slab_thickness=16.0, packing="lattice", conformers=1, dispersion="cutoff12",
                             thermo_every=100, warmup_ps=0.2, compress_ps=1.0, bulk_ns=0.001, pressure_every=10,
                             profile_every=10, profile_repeat=10, profile_freq=100, restart_every=1000, dump_every=0,
                             vacuum=20.0, orientation="aligned")
    s = L.write_liquid_slab(tm, folder, cfg, density_estimate=0.66,
                            force=True)    # a toy box: its cutoff is over half the bulk box (SIM-3)
    boxes = L.compress_chunks(s.box, s.target_box)
    assert len(boxes) == 4 and "variable pause_every    index 1000" in (folder / "in.bulk").read_text(encoding="utf-8")
    return info, s, boxes


def _lmp(info, folder, name: str, log: str) -> list[str]:
    """Run ``lmp -in name`` in folder (1 thread); the lines of its log (LAMMPS echoes the input there: the tags it
    prints start their lines)."""
    cp = subprocess.run([info.path, "-nocite", "-in", name], cwd=folder, capture_output=True, text=True, timeout=900,
                        env={**os.environ, "OMP_NUM_THREADS": "1"})
    lines = (folder / log).read_text(encoding="utf-8", errors="replace").splitlines()
    assert cp.returncode == 0 and not any(x.startswith(("ERROR", "QB_ERROR")) for x in lines), lines[-30:]
    return lines


def _run_ends(folder, log: str) -> dict[int, tuple[float, float, float]]:
    """The box at the last thermo row of every run (with a box) in a log, by its step."""
    out = {}
    for head, rows in T.read_thermo(folder / log):
        if "Lx" in head:
            out[int(rows[-1][0])] = tuple(rows[-1][head.index(k)] for k in ("Lx", "Ly", "Lz"))
    return out


def test_lammps_ends_each_compression_run_at_its_box(tmp_path):
    """The bulk's compression goes through its 4 runs, each ending at its step and box, the box on the single run's
    straight line in between, and the bulk ends."""
    info, s, boxes = _tiny_bulk(tmp_path)
    lines = _lmp(info, tmp_path, "in.bulk", "log.bulk")
    assert any(x.startswith("QB_BULK done") for x in lines)
    ends = _run_ends(tmp_path, "log.bulk")
    for end, box in zip(ENDS, boxes):
        assert ends[end] == pytest.approx(box, rel=1e-6), end
    tol = (s.box[0] - s.target_box[0]) / C               # within a step's worth of the single run's straight line
    for head, rows in [(h, r) for h, r in T.read_thermo(tmp_path / "log.bulk") if "Lx" in h][1:]:   # after minimizing
        for r in rows:
            step = int(r[0])
            if W <= step <= W + C:
                line = [l0 + (l1 - l0) * (step - W) / C for l0, l1 in zip(s.box, s.target_box)]
                assert [r[head.index(k)] for k in ("Lx", "Ly", "Lz")] == pytest.approx(line, abs=tol), step


def test_lammps_resumes_inside_the_compression(tmp_path):
    """A STOP file pauses the bulk at step 1000, inside the third compression run; the resumed segment
    (write_segment_input) skips the first two runs, finishes the third and the fourth at their boxes, and the bulk
    ends."""
    info, s, boxes = _tiny_bulk(tmp_path)
    (tmp_path / "STOP").write_text("pause", encoding="utf-8")
    lines = _lmp(info, tmp_path, "in.bulk", "log.bulk")
    assert "QB_PAUSED bulk step 1000" in lines and not any(x.startswith("QB_BULK done") for x in lines)
    assert ENDS[1] < 1000 < ENDS[2] and _run_ends(tmp_path, "log.bulk")[1000] != pytest.approx(boxes[2], rel=1e-6)
    (tmp_path / "STOP").unlink()
    name = L.write_segment_input(tmp_path, "bulk", sim.Checkpoint("restart", "bulk.pause.restart", 1000), 2)
    lines = _lmp(info, tmp_path, name, "log.bulk.seg2")
    assert any(x.startswith("QB_BULK done") for x in lines)
    ends = _run_ends(tmp_path, "log.bulk.seg2")
    assert ENDS[0] not in ends and ENDS[1] not in ends                       # skipped
    assert ends[ENDS[2]] == pytest.approx(boxes[2], rel=1e-6) and ends[ENDS[3]] == pytest.approx(boxes[3], rel=1e-6)
