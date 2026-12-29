"""MCP-1: the Model Context Protocol server (``mcp_server``), its tools (``mcp_tools``) and ``quantabench-cli mcp``."""

import io
import json
import subprocess
import sys
import threading
import time

import pytest

from quantabench import cli, mcp_server
from quantabench import mcp_tools as MT
from quantabench.mcp_server import META, Call, Server, Tool, ToolCancelled, ToolError, ToolResult, check

PFBS = "[O-]S(=O)(=O)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"


def _meta(version="2026-07-28"):
    return {"_meta": {META + "protocolVersion": version, META + "clientInfo": {"name": "t", "version": "1"},
                      META + "clientCapabilities": {}}}


def _wait(call):
    call.cancelled.wait(20)
    raise ToolCancelled


def _boom(a, call):
    raise ToolError("no such thing")


@pytest.fixture
def server():
    return Server([Tool("echo", "Echo", "Says it back", lambda a, c: ToolResult(data={"said": a["what"]}),
                        {"what": {"type": "string"}}, ("what",)),
                   Tool("slow", "Slow", "Waits", lambda a, c: _wait(c), writes=True), Tool("bad", "Bad", "Fails", _boom)],
                  instructions="Read me.")


def _talk(server, *messages):
    out = io.BytesIO()
    lines = b"".join((m if isinstance(m, bytes) else json.dumps(m).encode()) + b"\n" for m in messages)
    server.serve(io.BytesIO(lines), out)
    return [json.loads(x) for x in out.getvalue().splitlines()]


def _req(i, method, **params):
    return {"jsonrpc": "2.0", "id": i, "method": method, "params": params}


# ------------------------------------------------------------------------------------------------- the protocol
@pytest.mark.parametrize("asked, got", [("2025-11-25", "2025-11-25"), ("2024-11-05", "2024-11-05"), ("1999-01-01", "2025-11-25")])
def test_the_older_handshake(server, asked, got):
    r = _talk(server, _req(1, "initialize", protocolVersion=asked, capabilities={}, clientInfo={"name": "t", "version": "1"}),
              {"jsonrpc": "2.0", "method": "notifications/initialized"}, _req(2, "ping"), _req(3, "tools/list"),
              _req("four", "tools/call", name="echo", arguments={"what": "Π"}))
    by = {m["id"]: m for m in r}
    assert len(r) == 4 and by[1]["result"]["protocolVersion"] == got and by[1]["result"]["instructions"] == "Read me."
    assert by[2]["result"] == {} and [t["name"] for t in by[3]["result"]["tools"]] == ["echo", "slow", "bad"]
    assert "resultType" not in by[3]["result"]
    tool = by[3]["result"]["tools"][1]
    assert tool["annotations"]["readOnlyHint"] is False and by[3]["result"]["tools"][0]["annotations"]["readOnlyHint"] is True
    res = by["four"]["result"]
    assert res["structuredContent"] == {"said": "Π"} and json.loads(res["content"][0]["text"]) == {"said": "Π"} and not res["isError"]


def test_the_version_in_every_request(server):
    r = _talk(server, _req(1, "server/discover", **_meta()), _req(2, "tools/list", **_meta()),
              _req(3, "tools/call", name="echo", arguments={"what": "a"}, **_meta()), _req(4, "tools/list", **_meta("1900-01-01")),
              _req(5, "tools/list"), _req(6, "resources/list", **_meta()))
    by = {m["id"]: m for m in r}
    d = by[1]["result"]
    assert d["resultType"] == "complete" and "2026-07-28" in d["supportedVersions"] and d["capabilities"] == {"tools": {}}
    assert d["_meta"][META + "serverInfo"]["name"] == "quantabench" and d["cacheScope"] == "private" and d["ttlMs"] > 0
    assert by[2]["result"]["resultType"] == "complete" and len(by[2]["result"]["tools"]) == 3
    assert by[3]["result"]["resultType"] == "complete"
    assert by[4]["error"]["code"] == -32022 and by[4]["error"]["data"]["requested"] == "1900-01-01"
    assert by[5]["error"]["code"] == -32602 and "initialize" in by[5]["error"]["message"] and by[6]["error"]["code"] == -32601


def test_wrong_input_gets_an_answer_and_the_server_goes_on(server):
    r = _talk(server, b"{not json", b"[1]", _req(1, "tools/call", name="gone", arguments={}, **_meta()),
              _req(2, "tools/call", name="echo", arguments={"wat": 1}, **_meta()), _req(3, "tools/call", name="bad", **_meta()))
    assert [m["error"]["code"] for m in r[:2]] == [-32700, -32600] and r[0]["id"] is None
    by = {m["id"]: m for m in r[2:]}
    assert by[1]["error"]["code"] == -32602 and "Unknown tool" in by[1]["error"]["message"]
    assert by[2]["result"]["isError"] and "what is missing; wat is not an argument" in by[2]["result"]["content"][0]["text"]
    assert by[3]["result"] == {"resultType": "complete", "isError": True, "content": [{"type": "text", "text": "no such thing"}],
                               "_meta": {META + "serverInfo": server.info}}


def test_a_cancelled_call_stops_and_stays_silent(server):
    sent, done = [], threading.Event()
    server.send = sent.append
    server.receive(json.dumps(_req(7, "tools/call", name="slow", **_meta())).encode())
    server.receive(json.dumps(_req(8, "tools/list", **_meta())).encode())                 # answered while the other works
    assert [m["id"] for m in sent] == [8]
    server.receive(b'{"jsonrpc":"2.0","method":"notifications/cancelled","params":{"requestId":7}}')
    t0 = time.time()
    while server._calls and time.time() - t0 < 10:
        done.wait(0.02)
    assert not server._calls and [m["id"] for m in sent] == [8]


def test_arguments_are_checked():
    s = {"type": "object", "additionalProperties": False, "required": ["n"],
         "properties": {"n": {"type": "integer", "minimum": 1, "maximum": 3}, "m": {"enum": ["a", "b"], "type": "string"},
                        "l": {"type": "array", "maxItems": 2, "items": {"type": "number"}}, "b": {"type": "boolean"}}}
    assert check({"n": 2, "m": "a", "l": [1, 2.5], "b": True}, s) == []
    assert check({"n": 9}, s) == ["n must be from 1 to 3"] and check({"n": 1.5}, s) == ["n must be a whole number"]
    assert check({"n": True}, s) == ["n must be a number"] and check({"n": 1, "m": "c"}, s) == ["m must be one of a, b"]
    assert check({"n": 1, "l": [1, "x"]}, s) == ["l[1] must be a number"] and "2 entries" in check({"n": 1, "l": [1, 2, 3]}, s)[0]
    assert check([], s) == ["the arguments must be an object"] and check({"n": 1, "b": 1}, s) == ["b must be a boolean"]
    assert "control character" in check("a\nb", {"type": "string"}, "x")[0]


# ------------------------------------------------------------------------------------------------- the tools
@pytest.fixture
def desk(tmp_path):
    (tmp_path / "out" / "run1").mkdir(parents=True)
    (tmp_path / "other").mkdir()
    return MT.Desk(tmp_path / "out")


def test_tools_stay_in_their_folders(desk, tmp_path):
    assert desk.inside("run1") == tmp_path / "out" / "run1" == desk.inside(str(tmp_path / "out" / "run1"))
    for bad in ("../other", str(tmp_path / "other"), "run1/../../other", "gone", "/"):
        with pytest.raises(ToolError, match="There is no folder"):
            desk.inside(bad)
    if sys.platform != "win32":
        (tmp_path / "out" / "link").symlink_to(tmp_path / "other")
        with pytest.raises(ToolError):
            desk.inside("link")
    assert MT.Desk(tmp_path / "out", [tmp_path / "other"]).inside(str(tmp_path / "other")) == tmp_path / "other"
    a = desk.new("../../a b/c")
    assert a.parent == tmp_path / "out" and a.name.startswith("a-b-c-")
    a.mkdir()
    assert desk.new("../../a b/c") != a


EVIL = "--out=/tmp/evil"


def _calls(monkeypatch, desk, ts, **arguments):
    """The command line a tool would run, read by the real parser."""
    seen = []

    def cli_(argv, call, timeout=0, ok=(0,)):
        seen.append(list(argv))
        return "{}"
    monkeypatch.setattr(desk, "cli", cli_)
    name = arguments.pop("tool")
    assert check(arguments, ts[name].listing()["inputSchema"]) == []
    ts[name].run(arguments, Call())
    return seen, [cli.build_parser().parse_args(a) for a in seen]


def test_every_tool_makes_a_command_line_that_exists(monkeypatch, desk):
    ts = {t.name: t for t in MT.tools(desk)}
    run = desk.output / "run1"
    from quantabench.md import liquid as L
    from quantabench.md import water_slab as WS

    WS.write_water_slab(None, run, WS.WaterSlabConfig(lateral=26, thickness=20), force=True)
    assert L.read_setup(run)["kind"] == "water-slab"
    one = {"id": "a", "smiles": EVIL}
    for a in ({"tool": "find_property", "property": EVIL, "smiles": EVIL}, {"tool": "methods_guide", "name": EVIL}, {"tool": "methods_guide", "search": EVIL}, {"tool": "methods_guide"},
              {"tool": "user_guide", "chapter": EVIL}, {"tool": "user_guide", "search": EVIL}, {"tool": "doctor"},
              {"tool": "measured_properties", "compound": EVIL, "properties": ["density", EVIL], "temperature_K": 300},
              {"tool": "pubchem_lookup", "identifier": EVIL, "experimental": True},
              {"tool": "review_molecules", "molecules": [one], "method": "gfn2-xtb", "phase": "water", "conformers": "rdkit",
               "max_conformers": 5, "ph": 7},
              {"tool": "partition_coefficients", "smiles": EVIL, "solvents": ["hexane"], "coefficient": "log_kow",
               "relatives": [{"smiles": EVIL, "value": 3.3}]},
              {"tool": "bond_strengths", "smiles": EVIL, "level": "gxtb"},
              {"tool": "molecule_sheet", "compound": EVIL, "ph": 5, "include": ["pka", "bonds"]},
              {"tool": "monolayer", "smiles": EVIL, "orientation": "flat"}, {"tool": "md_templates", "name": "bulk-liquid"},
              {"tool": "check_md_setup", "template": "bulk-liquid", "smiles": EVIL, "name": EVIL, "molecules": 300, "seed": 3},
              {"tool": "set_up_md", "template": "water-slab", "smiles": EVIL, "area_A2": 60, "water": "spce", "cation": "K",
               "temperature_K": 300, "production_ns": 4, "lateral_A": 40},
              {"tool": "run_status", "run": "run1"}, {"tool": "analyze_md_run", "run": "run1", "with_runs": ["run1"]},
              {"tool": "start_md_run", "run": "run1"}, {"tool": "pause_md_run", "run": "run1"}):
        seen, parsed = _calls(monkeypatch, desk, ts, **a)
        assert len(parsed) == 1, a
        assert getattr(parsed[0], "out", None) in (None, "") or str(desk.output) in str(parsed[0].out), a     # never the caller's
    with pytest.raises(ToolError, match="not an MD run folder"):
        (desk.output / "empty").mkdir()
        ts["start_md_run"].run({"run": "empty"}, Call())
    for bad, why in (({"template": "bulk-liquid"}, "smiles is missing"), ({"template": "bulk-liquid", "smiles": "CC", "water": "opc"}, "are for"),
                     ({"template": "water-slab", "area_A2": 50}, "needs a molecule"),
                     ({"template": "water-slab", "molecules": 50}, "takes area_A2")):
        with pytest.raises(ToolError, match=why):
            ts["set_up_md"].run(bad, Call())


def test_read_only_leaves_out_what_starts_something(desk):
    every, some = MT.tools(desk), MT.tools(desk, read_only=True)
    assert {t.name for t in every} - {t.name for t in some} == {"analyze_md_run", "build_molecules", "set_up_md", "start_md_run",
                                                              "pause_md_run"}
    assert not any(t.writes for t in some) and len({t.name for t in every}) == len(every)
    for t in every:
        d = t.listing()
        assert d["inputSchema"]["additionalProperties"] is False and set(t.required) <= set(t.properties) and len(d["description"]) < 400


def test_a_picture_a_guide_page_and_an_md_folder(desk):
    pytest.importorskip("rdkit.Chem.Draw.rdMolDraw2D")
    ts = {t.name: t for t in MT.tools(desk)}
    r = ts["draw_molecule"].run({"smiles": PFBS}, Call())
    assert r.png[:4] == b"\x89PNG" and "charge -1" in r.text and "C4F9O3S-" in r.text
    with pytest.raises(ToolError, match="cannot read"):
        ts["draw_molecule"].run({"smiles": "C(("}, Call())
    assert "Good for:" in ts["methods_guide"].run({"name": "md-water-film"}, Call())
    with pytest.raises(ToolError, match="No entry"):
        ts["methods_guide"].run({"name": "--nonsense"}, Call())
    r = ts["set_up_md"].run({"template": "water-slab", "smiles": PFBS, "name": "PFBS", "area_A2": 60}, Call())
    folder = desk.inside(r.data["run"])
    assert (folder / "run.json").is_file() and "27 PFBS on each surface" in r.text
    runs = ts["list_runs"].run({}, Call()).data["runs"]
    assert runs[0]["run"] == r.data["run"] and runs[0]["what"] == "MD, water-slab" and runs[0]["state"] == "written"
    with pytest.raises(ToolError, match="no report yet: analyze_md_run"):
        ts["read_report"].run({"run": r.data["run"]}, Call())


def test_a_build_runs_on_its_own_and_its_tables_are_read(desk):
    ts = {t.name: t for t in MT.tools(desk)}
    two = [{"id": "ethanol", "smiles": "CCO"}, {"id": "ftoh", "smiles": "OCCC(F)(F)C(F)(F)F"}]
    with pytest.raises(ToolError, match="id of its own"):
        ts["build_molecules"].run({"molecules": [two[0], two[0]]}, Call())
    r = ts["build_molecules"].run({"molecules": two, "name": "try", "method": "mmff", "max_conformers": 3}, Call())
    folder, t0 = desk.inside(r.data["run"]), time.time()
    while "2/2 succeeded" not in (folder / "build.log").read_text(encoding="utf-8") and time.time() - t0 < 120:
        time.sleep(0.3)
    assert "2 ok, 0 failed" in ts["run_status"].run({"run": r.data["run"]}, Call())
    cols = ts["read_table"].run({"run": r.data["run"]}, Call())
    assert cols.data["rows"] == 2 and "mol_weight" in cols.data["columns"]
    t = ts["read_table"].run({"run": r.data["run"], "columns": ["n_fluorine"], "molecules": ["ftoh"]}, Call())
    assert t.data["rows"] == [{"id": "ftoh", "n_fluorine": "5"}] and "| ftoh | 5 |" in t.text
    with pytest.raises(ToolError, match="There are: n_fluorine"):
        ts["read_table"].run({"run": r.data["run"], "columns": ["fluorine"]}, Call())
    assert "| ethanol | ok |" in ts["read_report"].run({"run": r.data["run"]}, Call())


def test_cancelling_ends_the_command(desk):
    call = Call()
    threading.Timer(0.5, call.cancel).start()
    t0 = time.time()
    with pytest.raises(ToolCancelled):
        desk.cli(["monitor", "--interval", "1"], call, 100)
    assert time.time() - t0 < 30
    with pytest.raises(ToolError, match="Stopped after"):
        desk.cli(["monitor", "--interval", "1"], Call(), 0.5)


# ------------------------------------------------------------------------------------------------- the command
def test_only_messages_reach_stdout(tmp_path):
    (tmp_path / "runs").mkdir()
    lines = [_req(1, "initialize", protocolVersion="2025-06-18", capabilities={}), _req(2, "tools/list"),
             _req(3, "tools/call", name="list_runs", arguments={})]
    r = subprocess.run([sys.executable, "-m", "quantabench.cli", "mcp", "--read-only", f"--folder={tmp_path / 'runs'}"],
                       input=b"".join(json.dumps(x).encode() + b"\n" for x in lines), capture_output=True, timeout=120)
    out = [json.loads(x) for x in r.stdout.splitlines()]
    assert r.returncode == 0 and {m["id"] for m in out} == {1, 2, 3} and all("result" in m for m in out)
    assert next(m for m in out if m["id"] == 1)["result"]["serverInfo"]["version"]


def test_config_and_list(capsys):
    assert cli.main(["mcp", "--config", "--read-only", "--folder", "my runs"]) == 0
    text = capsys.readouterr().out
    cfg = json.loads(text[text.index("{"):text.rindex("}") + 1])["mcpServers"]["quantabench"]
    assert cfg["command"] == sys.executable and cfg["args"] == ["-m", "quantabench.cli", "mcp", "--read-only", "--folder=my runs"]
    assert "claude mcp add quantabench -- " in text
    assert cli.main(["mcp", "--list"]) == 0
    assert "start_md_run" in capsys.readouterr().out and mcp_server.LEGACY[0] == "2025-11-25"
