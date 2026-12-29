"""MD campaigns (CAMPAIGN-1): the spec, the plan worked out from run folders and claims, machine rules, claim
conflicts, thirds, retries, the summary math, and the agent with a fake build and run."""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import pytest

from quantabench.dist import campaign as C

NOW = 1_800_000_000.0
PF6 = "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"
FB = "Fc1ccccc1"


def spec_dict(**over) -> dict:
    d = {
        "name": "test-camp",
        "seed": 1000,
        "replicas": {"1x": 2},
        "box_correction": {"b": 0.95, "b_se": 0.33},
        "claim_wait_s": 0,
        "liquids": [
            {"key": "pfa", "smiles": PF6, "name": "A", "class": "perfluorinated", "sigma_ref": 12.0,
             "density_ref": 1.68, "timestep": 2},
            {"key": "pfb", "smiles": PF6, "name": "B", "sigma_ref": 13.0, "timestep": 2,
             "sizes": {"1x": 2, "2x": 1}},
            {"key": "fc", "smiles": FB, "name": "C", "sigma_ref": 26.0, "timestep": 1},
        ],
        "machines": {
            "tower": {"max_area": 1.5, "variant": "opencl-mixed", "priority": "normal", "writes_status": True},
            "mac": {"variant": "opencl-single", "priority": "background", "order": "reverse"},
        },
    }
    d.update(over)
    return d


def make_spec(**over) -> C.Spec:
    return C.Spec.from_dict(spec_dict(**over))


def run(name: str, state: str, sigma: float | None = None, se: float = 0.3, changed: float = NOW, finished: float = NOW,
        density: float | None = None, error: str = "") -> C.RunObs:
    info = C.parse_run_name(name)
    assert info is not None, name
    return C.RunObs(name=name, **info, state=state, sigma=sigma, se=se if sigma is not None else None,
                    changed=changed, finished=finished, density=density, error=error)


def claim(name: str, t: float, state: str = "claimed") -> C.Claim:
    info = C.parse_run_name(name)
    when = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(t))
    return C.Claim(name=name, slot=info["slot"], attempt=info["attempt"], machine=info["machine"], time=when,
                   state=state)


def by_slot(plans) -> dict:
    return {p.slot: p for p in plans}


# ---------------------------------------------------------------------------------------------------- the spec
def test_spec_reads_and_checks():
    s = make_spec()
    assert [x.key for x in s.liquids] == ["pfa", "pfb", "fc"]
    assert s.liquids[0].cls == "perfluorinated"
    assert s.sizes_of(s.liquids[0]) == {"1x": 2} and s.sizes_of(s.liquids[1]) == {"1x": 2, "2x": 1}
    assert s.area("1x") == pytest.approx(1.0) and s.area("2x") == pytest.approx(2.0, rel=1e-4)
    assert s.allowed("tower", "1x") and not s.allowed("tower", "2x") and s.allowed("mac", "2x")
    assert not s.allowed("elsewhere", "1x")
    back = C.Spec.from_dict(json.loads(json.dumps(s.to_dict())))
    assert back.to_dict() == s.to_dict()


@pytest.mark.parametrize("change, match", [
    ({"liquids": [{"key": "Bad Key", "smiles": PF6}]}, "lower-case"),
    ({"liquids": [{"key": "a", "smiles": PF6}, {"key": "a", "smiles": PF6}]}, "twice"),
    ({"liquids": [{"key": "a", "smiles": PF6, "sizes": {"9x": 1}}]}, "not in the spec"),
    ({"liquids": [{"key": "a", "smiles": PF6, "colour": "red"}]}, "unknown field"),
    ({"machines": {}}, "no machines"),
    ({"machines": {"m": {"order": "sideways"}}}, "order"),
    ({"box_correction": {"b": 1.0}}, "b_se"),
    ({"surprise": 1}, "unknown field"),
])
def test_spec_refuses(change, match):
    with pytest.raises(C.CampaignError, match=match):
        make_spec(**change)


def test_seeds_differ_for_every_slot_and_attempt():
    s = make_spec()
    seeds = [s.seed_for(liq.key, size, rep, att) for liq in s.liquids for size in s.sizes
             for rep in (1, 2, 3) for att in (1, 2, 3)]
    assert len(seeds) == len(set(seeds))
    assert s.seed_for("pfa", "1x", 1, 1) == 1000


def test_run_names():
    assert C.run_name("pfa_1x_r2", 1, "tower") == "pfa_1x_r2__tower"
    assert C.run_name("pfa_1x_r2", 3, "bench-mac") == "pfa_1x_r2_t3__bench-mac"
    info = C.parse_run_name("pf-14dmch_2x_r1_t2__bench-mac")
    assert info == {"slot": "pf-14dmch_2x_r1", "liquid": "pf-14dmch", "size": "2x", "rep": 1, "attempt": 2,
                    "machine": "bench-mac"}
    assert C.parse_run_name("not a run") is None


def test_timestep_auto():
    pytest.importorskip("rdkit")
    assert C.timestep_for(C.Liquid("a", PF6)) == 2.0
    assert C.timestep_for(C.Liquid("b", FB)) == 1.0
    assert C.timestep_for(C.Liquid("c", FB, timestep=2)) == 2.0


def test_choices_for_uses_template_box_seed_and_references():
    pytest.importorskip("rdkit")
    s = make_spec()
    liq = s.liquid("pfb")
    liq.vacuum = 75.0
    ch = C.choices_for(s, liq, "2x", 1, 2)
    assert ch.template == "liquid-slab-2fs" and ch.timestep == 2.0
    assert ch.lateral == pytest.approx(56.5685) and ch.seed == s.seed_for("pfb", "2x", 1, 2)
    assert ch.sigma_ref == 13.0 and ch.vacuum == 75.0 and ch.ff == "oplsaa-pf"
    ch1 = C.choices_for(s, s.liquid("fc"), "1x", 2, 1)
    assert ch1.template == "liquid-slab-validated" and ch1.timestep == 1.0 and ch1.lateral == 40.0


# ---------------------------------------------------------------------------------------------------- the plan
def test_base_order_is_replica_major():
    s = make_spec()
    assert C.base_slots(s) == [("pfa", "1x", 1), ("pfb", "1x", 1), ("pfb", "2x", 1), ("fc", "1x", 1),
                               ("pfa", "1x", 2), ("pfb", "1x", 2), ("fc", "1x", 2)]


def test_machine_rules_and_order():
    s = make_spec()
    plans = C.plan(s, [], [], NOW)
    assert [p.state for p in plans] == ["open"] * 7
    j = C.next_job(s, plans, "tower", NOW)
    assert j.kind == "claim" and j.name == "pfa_1x_r1__tower"
    j = C.next_job(s, plans, "mac", NOW)
    assert j.name == "fc_1x_r2__mac"
    # the tower never gets a 2x slot, even when it is the only one open
    runs = [run(f"{p.slot}__mac", "done", 12.0) for p in plans if p.slot != "pfb_2x_r1"]
    plans = C.plan(s, runs, [], NOW)
    assert C.next_job(s, plans, "tower", NOW) is None
    assert C.next_job(s, plans, "mac", NOW).name == "pfb_2x_r1__mac"
    assert C.next_job(s, plans, "stranger", NOW) is None


def test_own_runs_come_first():
    s = make_spec()
    runs = [run("fc_1x_r1__tower", "stopped"), run("pfa_1x_r1__tower", "written")]
    j = C.next_job(s, C.plan(s, runs, [], NOW), "tower", NOW)
    assert j.kind == "resume" and j.name == "fc_1x_r1__tower"
    runs = [run("pfa_1x_r1__tower", "written")]
    assert C.next_job(s, C.plan(s, runs, [], NOW), "tower", NOW).kind == "start"
    runs = [run("pfa_1x_r1__tower", "running")]
    assert C.next_job(s, C.plan(s, runs, [], NOW), "tower", NOW) is None       # its GPU is busy
    # a run still being analysed does not hold the GPU
    runs = [run("pfa_1x_r1__tower", "needs-rerun")]
    assert C.next_job(s, C.plan(s, runs, [], NOW), "tower", NOW).name == "pfb_1x_r1__tower"
    # its own claim with no folder yet: build it
    cl = [claim("pfb_1x_r1__tower", NOW - 30)]
    j = C.next_job(s, C.plan(s, [], cl, NOW), "tower", NOW)
    assert j.kind == "build" and j.name == "pfb_1x_r1__tower"


def test_other_machines_claims_and_runs_hold_slots():
    s = make_spec()
    cl = [claim("pfa_1x_r1__mac", NOW - 60)]
    p = by_slot(C.plan(s, [], cl, NOW))["pfa_1x_r1"]
    assert p.state == "claimed" and p.machine == "mac"
    assert C.next_job(s, C.plan(s, [], cl, NOW), "tower", NOW).name == "pfb_1x_r1__tower"
    # a claim older than stale_claim_h no longer holds it
    old = [claim("pfa_1x_r1__mac", NOW - 49 * 3600)]
    assert by_slot(C.plan(s, [], old, NOW))["pfa_1x_r1"].state == "open"


def test_abandoned_run_frees_its_slot():
    s = make_spec()
    runs = [run("pfa_1x_r1__mac", "stopped", changed=NOW - 50 * 3600)]
    p = by_slot(C.plan(s, runs, [], NOW))["pfa_1x_r1"]
    assert p.state == "open" and p.next_attempt == 2 and "abandoned" in p.note
    assert C.next_job(s, C.plan(s, runs, [], NOW), "tower", NOW).name == "pfa_1x_r1_t2__tower"


def test_blowups_retry_then_give_up():
    s = make_spec(max_attempts=2)
    runs = [run("pfa_1x_r1__tower", "blowup", error="NaN")]
    p = by_slot(C.plan(s, runs, [], NOW))["pfa_1x_r1"]
    assert p.state == "open" and p.next_attempt == 2 and p.failures == 1
    runs.append(run("pfa_1x_r1_t2__mac", "failed"))
    p = by_slot(C.plan(s, runs, [], NOW))["pfa_1x_r1"]
    assert p.state == "exhausted"
    cl = [claim("pfb_1x_r1__tower", NOW - 10, state="build-failed")]
    p = by_slot(C.plan(s, [], cl, NOW))["pfb_1x_r1"]
    assert p.state == "open" and p.failures == 1 and p.next_attempt == 2


def test_first_finished_fills_and_duplicates_are_noted():
    s = make_spec()
    runs = [run("pfa_1x_r1__tower", "done", 12.5, finished=NOW - 10), run("pfa_1x_r1__mac", "done", 11.0, finished=NOW)]
    p = by_slot(C.plan(s, runs, [], NOW))["pfa_1x_r1"]
    assert p.state == "filled" and p.filled_by.name == "pfa_1x_r1__tower" and "duplicates" in p.note


def test_third_replica_when_two_disagree():
    s = make_spec()
    agree = [run("pfa_1x_r1__tower", "done", 12.0, 0.4), run("pfa_1x_r2__mac", "done", 12.6, 0.4)]
    assert "pfa_1x_r3" not in by_slot(C.plan(s, agree, [], NOW))
    apart = [run("pfa_1x_r1__tower", "done", 12.0, 0.3), run("pfa_1x_r2__mac", "done", 13.2, 0.3)]
    plans = C.plan(s, apart, [], NOW)
    third = by_slot(plans)["pfa_1x_r3"]
    assert third.state == "open" and third.third
    assert C.next_job(s, plans, "mac", NOW).name == "pfa_1x_r3__mac"   # thirds sit at the end: the Mac takes them
    # no fourth: max_replicas is 3
    apart.append(run("pfa_1x_r3__mac", "done", 14.5, 0.3))
    assert "pfa_1x_r4" not in by_slot(C.plan(s, apart, [], NOW))
    assert C.disagree([(1.0, 0.1), (1.2, 0.1)], 1.645) is False
    assert C.disagree([(1.0, 0.1), (1.3, 0.1)], 1.645) is True


def test_claim_conflicts():
    s = make_spec()
    cl = [claim("pfa_1x_r1__tower", NOW - 100), claim("pfa_1x_r1__mac", NOW - 50)]
    assert C.claim_lost(s, cl, [], "pfa_1x_r1__tower", NOW) == ""
    assert "tower claimed it first" in C.claim_lost(s, cl, [], "pfa_1x_r1__mac", NOW)
    # a claim whose run has a folder counts as that run: a failed run does not hold the slot
    cl2 = [claim("pfa_1x_r1__tower", NOW - 100), claim("pfa_1x_r1_t2__mac", NOW - 50)]
    runs = [run("pfa_1x_r1__tower", "blowup")]
    assert C.claim_lost(s, cl2, runs, "pfa_1x_r1_t2__mac", NOW) == ""
    runs = [run("pfa_1x_r1__tower", "running")]
    assert "running" in C.claim_lost(s, cl2, runs, "pfa_1x_r1_t2__mac", NOW)
    assert C.claim_lost(s, [], [], "pfa_1x_r1__mac", NOW) == "my claim is gone"


def test_claims_round_trip(tmp_path):
    C.write_claim(tmp_path, "pfa_1x_r1__tower", when="2027-01-01T00:00:00Z")
    C.write_claim(tmp_path, "pfa_1x_r2__mac", state="withdrawn", note="lost")
    got = {c.name: c for c in C.read_claims(tmp_path)}
    assert got["pfa_1x_r1__tower"].state == "claimed" and got["pfa_1x_r1__tower"].t == pytest.approx(1798761600.0)
    assert got["pfa_1x_r2__mac"].state == "withdrawn"
    with pytest.raises(C.CampaignError):
        C.write_claim(tmp_path, "bad name")


# ---------------------------------------------------------------------------------------------------- the summary
def test_pool():
    p = C.pool([(10.0, 1.0), (12.0, 1.0)])
    assert p["mean"] == pytest.approx(11.0) and p["n"] == 2
    assert p["birge"] == pytest.approx(math.sqrt(2.0)) and p["se"] == pytest.approx(math.sqrt(0.5) * math.sqrt(2.0))
    p = C.pool([(10.0, 1.0), (10.1, 1.0)])
    assert p["se"] == pytest.approx(math.sqrt(0.5))          # scatter below the SEs never shrinks the SE
    assert C.pool([(None, None)]) is None


def test_summary_box_correction_and_errors():
    s = make_spec()
    runs = [run("pfa_1x_r1__tower", "done", 13.0, 0.4, density=1.70), run("pfa_1x_r2__mac", "done", 13.2, 0.4,
                                                                        density=1.66),
            run("pfb_1x_r1__tower", "done", 14.0, 0.5), run("pfb_1x_r2__tower", "done", 14.0, 0.5),
            run("pfb_2x_r1__mac", "done", 13.5, 0.5)]
    sm = C.summarize(s, C.plan(s, runs, [], NOW))
    a, b = sm["liquids"][0], sm["liquids"][1]
    assert a["sizes"]["1x"]["mean"] == pytest.approx(13.1) and a["diff_raw"] == pytest.approx(1.1)
    assert a["corrected"]["mean"] == pytest.approx(13.1 - 0.95)
    assert a["corrected"]["se_box"] == pytest.approx(0.33)
    assert a["density"]["mean"] == pytest.approx(1.68) and a["density"]["rel"] == pytest.approx(0.0)
    assert a["complete"]
    # B: 1x pool (14.0 +- 0.354) and 2x (13.5 +- 0.5) each corrected by b/area, then pooled
    w1, w2 = 1 / (0.5 ** 2 / 2), 1 / 0.5 ** 2
    want = (w1 * (14.0 - 0.95) + w2 * (13.5 - 0.95 / s.area("2x"))) / (w1 + w2)
    assert b["corrected"]["mean"] == pytest.approx(want)
    assert b["corrected"]["se_box"] == pytest.approx(0.33 * (w1 + w2 / s.area("2x")) / (w1 + w2))
    assert sm["raw"]["n"] == 2 and sm["raw"]["mae"] == pytest.approx((1.1 + 1.0) / 2)
    assert sm["liquids"][2]["slots"] == 2 and not sm["liquids"][2]["complete"]
    assert sm["density_within_2pct"] == (1, 1)


def test_status_files(tmp_path):
    s = make_spec()
    (tmp_path / "STOP_mac").write_text("")
    runs = [run("pfa_1x_r1__tower", "done", 13.0), run("pfa_1x_r2__mac", "blowup", error="NaN in positions")]
    lines = C.status_lines(s, runs, [], folder=tmp_path)
    text = "\n".join(lines)
    assert "Campaign test-camp" in text and "| A |" in text and "STOP_mac" in text and "NaN in positions" in text
    written = C.write_status(tmp_path, s, runs, [])
    assert {p.name for p in written} == {"status.md", "summary.csv", "runs.csv"}
    head = (tmp_path / "summary.csv").read_text(encoding="utf-8").splitlines()[0]
    assert head.startswith("key,name,class,timestep_fs,sigma_ref,sigma_1x,se_1x,n_1x,sigma_2x")
    assert len((tmp_path / "runs.csv").read_text(encoding="utf-8").splitlines()) == 3


def test_sigma_of_uses_the_mac_rule_for_single_precision():
    single = {"sigma": {"mean_mN_m": 14.3, "sem_mN_m": 0.7, "sigma_precision": "single"},
              "sigma_corrected": {"mean_mN_m": 14.2, "sem_mN_m": 0.71}}
    assert C.sigma_of(single) == (14.2, 0.71, "single")
    assert C.sigma_of({"sigma": {"mean_mN_m": 14.3, "sem_mN_m": 0.7, "sigma_precision": "single"}})[0] is None
    assert C.sigma_of({"sigma": {"mean_mN_m": 15.0, "sem_mN_m": 0.5, "sigma_precision": "double"}}) == \
        (15.0, 0.5, "double")


def test_last_temperature(tmp_path):
    (tmp_path / "log.slab").write_text("OpenMM header\nStep Time Temp PotEng\n0 0.0 300.1 1.0\n500 1000.0 298.2 2.0\n",
                                       encoding="utf-8")
    assert C.last_temperature(tmp_path) == pytest.approx(298.2)
    assert C.last_temperature(tmp_path / "missing") is None


def test_md_command():
    rule = C.MachineRule(variant="opencl-single", priority="background")
    cmd = C.md_command("py", Path("/x/r"), rule, resume=True)
    assert cmd[:5] == ["py", "-m", "quantabench", "md", "resume"]
    assert cmd[-4:] == ["--variant", "opencl-single", "--priority", "background"]


# ---------------------------------------------------------------------------------------------------- the agent
def fake_inspect(folder: Path) -> dict:
    """A run folder in tests: campaign_run.json's outcome wins, then fake.json's state and sigma."""
    note = C._read_json(folder / C.RUN_NOTE)
    out = {"folder": str(folder), "changed": time.time()}
    if note.get("outcome") in C.FAILED_STATES:
        return {**out, "state": note["outcome"], "error": note.get("error", "")}
    d = C._read_json(folder / "fake.json")
    return {**out, **d} if d else {**out, "state": "building"}


class Fake:
    """Builds write fake.json (written); runs finish with the next sigma from ``values`` per slot, or blow up."""

    def __init__(self, values: dict[str, list]):
        self.values = values
        self.built, self.ran = [], []

    def build(self, spec, liq, size, rep, attempt, folder):
        folder.mkdir(parents=True)
        (folder / "fake.json").write_text(json.dumps({"state": "written"}))
        self.built.append(folder.name)

    def run(self, cmd, folder):
        self.ran.append(folder.name)
        slot = C.parse_run_name(folder.name)["slot"]
        v = self.values.get(slot, [12.0]).pop(0) if self.values.get(slot) else 12.0
        if v == "blowup":
            return 0, "watchdog: T = 900 K"
        (folder / "fake.json").write_text(json.dumps({"state": "done", "sigma": v, "se": 0.3, "finished": time.time()}))
        return 0, ""


def make_campaign(tmp_path, **over) -> Path:
    d = spec_dict(**over)
    d["liquids"] = d["liquids"][:2]
    d["liquids"][1].pop("sizes")
    tmp_path.mkdir(parents=True, exist_ok=True)
    (tmp_path / "campaign.json").write_text(json.dumps(d), encoding="utf-8")
    return tmp_path


def agent(folder, machine, fake, **kw):
    return C.Agent(folder, machine, builder=fake.build, runner=fake.run, busy=lambda: False, sleep=lambda s: None,
                   claim_wait_s=0, echo=None, **kw)


def test_agent_fills_every_slot_retries_a_blowup_and_adds_a_third(tmp_path, monkeypatch):
    monkeypatch.setattr(C, "inspect_folder", fake_inspect)
    folder = make_campaign(tmp_path)
    fake = Fake({"pfa_1x_r1": ["blowup", 12.0], "pfb_1x_r1": [13.0], "pfb_1x_r2": [14.5]})
    assert agent(folder, "tower", fake).work() == 0
    names = sorted(p.name for p in (folder / "runs").iterdir())
    assert names == ["pfa_1x_r1__tower", "pfa_1x_r1_t2__tower", "pfa_1x_r2__tower", "pfb_1x_r1__tower",
                     "pfb_1x_r2__tower", "pfb_1x_r3__tower"]
    assert fake.ran[0] == "pfa_1x_r1__tower"
    note = json.loads((folder / "runs" / "pfa_1x_r1__tower" / C.RUN_NOTE).read_text())
    assert note["outcome"] == "blowup" and "watchdog" in note["error"]
    assert (folder / "status.md").is_file() and (folder / "summary.csv").is_file()   # tower writes the status
    log = (folder / "log" / "tower.log").read_text(encoding="utf-8")
    assert "agent started" in log and "agent done" in log
    lock = json.loads((folder / "log" / "tower.agent.json").read_text())
    assert lock["pid"] is None


def test_agent_backs_off_from_an_earlier_claim(tmp_path, monkeypatch):
    monkeypatch.setattr(C, "inspect_folder", fake_inspect)
    folder = make_campaign(tmp_path)
    C.write_claim(folder, "pfa_1x_r1__mac", when=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(time.time() - 60)))
    fake = Fake({})
    agent(folder, "tower", fake, once=True).work()
    assert fake.built == ["pfb_1x_r1__tower"]          # pfa_1x_r1 is the Mac's: the tower took the next slot
    # a late claim of another machine that is older than mine makes mine withdraw
    folder2 = make_campaign(tmp_path / "b")
    real_sleep_claims = []

    def sleep(_s):
        if not real_sleep_claims:
            real_sleep_claims.append(1)
            C.write_claim(folder2, "pfa_1x_r1__mac",
                          when=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime(time.time() - 30)))

    a = C.Agent(folder2, "tower", builder=fake.build, runner=fake.run, busy=lambda: False, sleep=sleep, claim_wait_s=5,
                echo=None, once=True)
    a.work()
    got = {c.name: c.state for c in C.read_claims(folder2)}
    assert got["pfa_1x_r1__tower"] == "withdrawn"


def test_agent_stops_on_a_stop_file_and_refuses_a_second_agent(tmp_path, monkeypatch):
    monkeypatch.setattr(C, "inspect_folder", fake_inspect)
    folder = make_campaign(tmp_path)
    (folder / "STOP_tower").write_text("")
    fake = Fake({})
    assert agent(folder, "tower", fake).work() == 0 and fake.built == []
    (folder / "STOP_tower").unlink()
    C.write_json(folder / "log" / "tower.agent.json", {"pid": __import__("os").getppid(), "create_time": None})
    assert agent(folder, "tower", fake).work() == 3
    assert agent(folder, "nowhere", fake).work() == 2


def test_agent_gives_up_on_a_run_that_keeps_failing_fast(tmp_path, monkeypatch):
    monkeypatch.setattr(C, "inspect_folder", fake_inspect)
    folder = make_campaign(tmp_path, max_attempts=1)
    fake = Fake({})

    def bad_run(cmd, folder):
        return 1, ""                     # exits at once; the folder stays "written"

    a = C.Agent(folder, "tower", builder=fake.build, runner=bad_run, busy=lambda: False, sleep=lambda s: None,
                claim_wait_s=0, echo=None)
    assert a.work() == 0
    notes = [json.loads((p / C.RUN_NOTE).read_text()) for p in sorted((folder / "runs").iterdir())]
    assert all(n["outcome"] == "failed" and n["quick_fails"] == 2 for n in notes)
    assert len(notes) == 4                # each slot once (max_attempts 1), each started twice


def test_cli_check_and_status(tmp_path, capsys, monkeypatch):
    pytest.importorskip("rdkit")
    import argparse

    monkeypatch.setattr(C, "inspect_folder", fake_inspect)
    folder = make_campaign(tmp_path)
    parser = argparse.ArgumentParser()
    C.register_cli(parser.add_subparsers(dest="cmd"))
    args = parser.parse_args(["campaign", "check", str(folder)])
    assert args.func(args) == 0
    out = capsys.readouterr().out
    assert "test-camp: 2 liquids" in out and "next on tower: claim, build and run pfa_1x_r1__tower" in out
    args = parser.parse_args(["campaign", "status", str(folder), "--write"])
    assert args.func(args) == 0 and (folder / "status.md").is_file()
    args = parser.parse_args(["campaign", "work", str(folder), "--dry-run", "--machine", "mac"])
    assert args.func(args) == 0 and "mac: claim, build and run pfb_1x_r2__mac" in capsys.readouterr().out


def test_agent_writes_the_status_while_it_waits(tmp_path, monkeypatch):
    monkeypatch.setattr(C, "inspect_folder", fake_inspect)
    folder = make_campaign(tmp_path)
    clock = [1000.0]
    a = C.Agent(folder, "tower", busy=lambda: False, sleep=lambda s: None, echo=None, clock=lambda: clock[0])
    a._spec = C.Spec.load(folder)
    a.tick()
    assert (folder / "status.md").is_file()
    (folder / "status.md").unlink()
    clock[0] += 60
    a.tick()                                  # written 1 min ago: not again
    assert not (folder / "status.md").exists()
    clock[0] += 600
    a.tick()
    assert (folder / "status.md").is_file()


# ---------------------------------------------------------------------------------------------------- control (CAMPAIGN-2)
def test_find_campaigns_and_stop_files(tmp_path):
    import os

    runs = tmp_path / "Runs"
    a = make_campaign(runs / "a")
    b = make_campaign(runs / "group" / "b")
    make_campaign(runs / ".hidden" / "c")                     # hidden: not searched
    make_campaign(a / "runs" / "inner")                       # inside a campaign: not searched
    make_campaign(runs / "1" / "2" / "3")                     # three levels down: deeper than the default 2
    os.utime(a / "campaign.json", (NOW, NOW))
    os.utime(b / "campaign.json", (NOW + 100, NOW + 100))
    assert C.find_campaigns(runs) == [b, a]                    # the most recently changed first
    assert C.find_campaigns(runs / "a") == [a] and C.find_campaigns(tmp_path / "nowhere") == []
    assert C.stop_files(a) == [] and C.stop_reason(a, "mac") == ""
    (a / "STOP_mac").write_text("")
    assert C.stop_files(a) == ["STOP_mac"] and C.stop_reason(a, "mac") == "STOP_mac"
    assert C.stop_reason(a, "tower") == ""
    (a / "STOP").write_text("")
    assert C.stop_reason(a, "tower") == "STOP" and C.stop_files(a) == ["STOP", "STOP_mac"]


def test_machine_views_say_what_each_machine_does(tmp_path, monkeypatch):
    import dataclasses
    import os

    import psutil

    from quantabench.md import supervisor as SV

    monkeypatch.setattr(SV, "machine_name", lambda: "tower")
    folder = make_campaign(tmp_path)
    spec = C.Spec.load(folder)
    rdir = folder / "runs" / "pfa_1x_r1__tower"
    rdir.mkdir(parents=True)
    (rdir / "progress.json").write_text(json.dumps({"ns_done": 3.1, "ns_total": 13.06, "eta_text": "2 h"}))
    runs = [dataclasses.replace(run("pfa_1x_r1__tower", "running"), folder=str(rdir)), run("pfb_1x_r1__mac", "paused"),
            run("pfa_1x_r2__mac", "done", 12.1), run("pfb_1x_r2__mac", "blowup", error="T = 900 K")]

    def views(rs):
        return {v.machine: v for v in C.machine_views(folder, spec, rs)}

    v = views(runs)
    assert v["tower"].state == "working" and "3.1 / 13.1 ns" in v["tower"].now and "ETA 2 h" in v["tower"].now
    assert v["tower"].this_computer and v["tower"].agent["alive"] is False
    assert v["mac"].state == "paused" and v["mac"].done == 1 and v["mac"].failed == 1 and not v["mac"].this_computer
    (folder / "STOP_tower").write_text("")
    (folder / "STOP_mac").write_text("")
    v = views(runs)
    assert v["tower"].state == "stopping" and v["mac"].state == "paused" and v["mac"].stop == "STOP_mac"
    assert views([run("pfa_1x_r2__mac", "done", 12.1)])["mac"].state == "stopped"
    (folder / "STOP_tower").unlink()
    v = views([])
    assert v["tower"].state == "idle" and "not running" in v["tower"].detail
    C.write_json(folder / "log" / "tower.agent.json", {"pid": os.getpid(), "create_time": psutil.Process().create_time()})
    v = views([])
    assert v["tower"].agent["alive"] is True and "waits" in v["tower"].detail


def test_overview_has_counts_summary_and_machines(tmp_path, monkeypatch):
    monkeypatch.setattr(C, "inspect_folder", fake_inspect)
    folder = make_campaign(tmp_path)
    fake = Fake({})
    agent(folder, "tower", fake, once=True).work()
    ov = C.overview(folder)
    assert ov["name"] == "test-camp" and ov["slots"] == 4 and ov["counts"]["filled"] == 1
    assert [m.machine for m in ov["machines"]] == ["tower", "mac"] and ov["stops"] == []
    assert ov["summary"]["liquids"][0]["sizes"]["1x"]["n"] == 1


def test_pause_stop_and_resume_write_only_stop_files_and_pause_requests(tmp_path, monkeypatch):
    import dataclasses

    from quantabench.md import supervisor as SV

    monkeypatch.setattr(SV, "machine_name", lambda: "tower")
    folder = make_campaign(tmp_path)
    asked = []
    monkeypatch.setattr(SV, "request_pause", lambda f, now=False: asked.append(str(f)) or "Pausing at the next point")
    monkeypatch.setattr(C, "observe", lambda f, inspect=None: [
        dataclasses.replace(run("pfb_1x_r1__mac", "running"), folder="R1"), run("pfa_1x_r1__tower", "running"),
        run("pfa_1x_r2__mac", "done", 12.0)])
    msgs = C.pause_machine(folder, "mac")
    assert (folder / "STOP_mac").is_file() and asked == ["R1"] and "Pausing" in msgs[1]
    assert "from tower" in (folder / "STOP_mac").read_text()
    with pytest.raises(C.CampaignError, match="no rule"):
        C.pause_machine(folder, "elsewhere")
    started = []

    class Proc:
        pid = 4242

    monkeypatch.setattr(C, "start_agent", lambda f, m: started.append(m) or Proc())
    msgs = C.resume_machine(folder, "mac")                      # another computer: its file goes, nothing starts
    assert not (folder / "STOP_mac").exists() and started == []
    assert "another computer" in msgs[-1] and "campaign work" in msgs[-1]
    assert C.stop_after_run(folder, "tower").startswith("STOP_tower written")
    assert C.stop_reason(folder, "tower") == "STOP_tower"
    msgs = C.resume_machine(folder, "tower")                     # this computer: its agent starts
    assert started == ["tower"] and "pid 4242" in msgs[-1] and C.stop_reason(folder, "tower") == ""
    (folder / "STOP").write_text("")
    msgs = C.resume_machine(folder, "tower", start=False)
    assert "no stop file for tower" in msgs[0] and "still stops every machine" in msgs[1] and started == ["tower"]


def test_agent_command_runs_the_campaigns_frozen_code(tmp_path):
    folder = make_campaign(tmp_path)
    cmd, env = C.agent_command(folder, "mac", python="py")
    assert cmd == ["py", "-m", "quantabench", "campaign", "work", str(folder.resolve()), "--keep-going", "--machine",
                   "mac"] and env == {}
    (folder / "code" / "quantabench").mkdir(parents=True)
    (folder / "code" / "quantabench" / "__init__.py").write_text("")
    _cmd, env = C.agent_command(folder, "mac", python="py")
    assert env["PYTHONPATH"] == str((folder / "code").resolve())


def test_log_tail(tmp_path):
    folder = make_campaign(tmp_path)
    assert C.log_tail(folder, "tower") == []
    (folder / "log").mkdir()
    (folder / "log" / "tower.log").write_text("".join(f"line {i}\n" for i in range(100)), encoding="utf-8")
    assert C.log_tail(folder, "tower", 3) == ["line 97", "line 98", "line 99"]


def test_agent_waits_before_resuming_a_paused_run_and_honours_a_late_stop(tmp_path, monkeypatch):
    monkeypatch.setattr(C, "inspect_folder", fake_inspect)
    folder = make_campaign(tmp_path)
    rdir = folder / "runs" / "pfa_1x_r1__tower"
    rdir.mkdir(parents=True)
    (rdir / "fake.json").write_text(json.dumps({"state": "paused"}))
    fake = Fake({})
    slept = []

    def sleep(s):
        slept.append(s)
        (folder / "STOP_tower").write_text("")             # the stop file arrives after the run's pause

    a = C.Agent(folder, "tower", builder=fake.build, runner=fake.run, busy=lambda: False, sleep=sleep,
                claim_wait_s=0, echo=None, once=True, pause_grace_s=60)
    a.work()
    assert slept[0] == 60 and fake.ran == []                # the grace, then the GPU check's own wait
    assert "STOP_tower present: not resumed" in (folder / "log" / "tower.log").read_text(encoding="utf-8")


def test_cli_pause_stop_resume(tmp_path, capsys, monkeypatch):
    import argparse

    from quantabench.md import supervisor as SV

    monkeypatch.setattr(SV, "machine_name", lambda: "tower")
    monkeypatch.setattr(C, "inspect_folder", fake_inspect)
    folder = make_campaign(tmp_path)
    parser = argparse.ArgumentParser()
    C.register_cli(parser.add_subparsers(dest="cmd"))
    args = parser.parse_args(["campaign", "stop", str(folder), "--machine", "mac"])
    assert args.func(args) == 0 and (folder / "STOP_mac").is_file()
    args = parser.parse_args(["campaign", "pause", str(folder)])
    assert args.func(args) == 0 and (folder / "STOP_tower").is_file()
    assert "no run of tower is running" in capsys.readouterr().out
    args = parser.parse_args(["campaign", "resume", str(folder), "--no-start"])
    assert args.func(args) == 0 and not (folder / "STOP_tower").exists()
    args = parser.parse_args(["campaign", "resume", str(folder), "--machine", "nowhere"])
    assert args.func(args) == 2
