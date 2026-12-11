"""The agent interface (plan H5): API index, digest, MCP server; an agent finds, calls and recovers with the index alone."""

import io
import json
import subprocess
import sys

import pytest

from wolfsymb import agent, reference
from wolfsymb.agent import describe_api, digest, serve


def rpc(*requests):
    """Drives the server in-process; returns the responses by id."""
    lines = "\n".join(json.dumps(r) for r in requests) + "\n"
    out = io.StringIO()
    serve(io.StringIO(lines), out)
    return {m.get("id"): m for m in map(json.loads, out.getvalue().splitlines())}


def call(tool, rid=None, **arguments):
    return {"jsonrpc": "2.0", "id": rid or tool, "method": "tools/call", "params": {"name": tool, "arguments": arguments}}


def test_describe_api_covers_every_function():
    api = describe_api()
    assert api["schema"] == "wolfsymb-api/1" and api["version"]
    json.dumps(api)                                    # serializable
    assert set(api["functions"]) == set(reference.help_index()["functions"])
    for name, f in api["functions"].items():
        assert f["parameters"]["type"] == "object" and f["surfaces"], name
    props = api["functions"]["integrate"]["parameters"]["properties"]
    assert {"f", "x", "assume", "backend", "digits"} <= set(props)
    assert "assume" in props and props["assume"]["description"]
    assert api["functions"]["integrate"]["parameters"]["required"] == ["f", "x"]
    assert "E_ARITY" in api["errors"] and api["errors"]["E_ARITY"]["class"] == "ArityError"
    assert "W_SPELL" in api["messages"] and api["introspection"]
    assert api["script"]["integrate"] == "integrate"


def test_digest_is_compact():
    text = digest()
    assert len(text.encode()) < 40_000
    assert "integrate" in text and "wolfsymb help NAME --json" in text and "mcp" in text


def test_mcp_handshake_and_tools():
    r = rpc({"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {"protocolVersion": "2025-06-18"}},
            {"jsonrpc": "2.0", "method": "notifications/initialized"},
            {"jsonrpc": "2.0", "id": 2, "method": "ping"},
            {"jsonrpc": "2.0", "id": 3, "method": "tools/list"},
            {"jsonrpc": "2.0", "id": 4, "method": "nope"})
    assert r[1]["result"]["protocolVersion"] == "2025-06-18" and "tools" in r[1]["result"]["capabilities"]
    assert r[2]["result"] == {} and len(r) == 4          # the notification gets no reply
    tools = {t["name"]: t for t in r[3]["result"]["tools"]}
    assert set(tools) == {"search", "spec", "run", "check", "explain", "session", "job", "handle", "check_steps", "lint"}
    assert all(t["inputSchema"]["type"] == "object" and t["description"] for t in tools.values())
    assert r[4]["error"]["code"] == -32601
    old = rpc({"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {"protocolVersion": "2024-11-05"}})
    assert old[1]["result"]["protocolVersion"] == "2024-11-05"


def test_agent_finds_calls_and_recovers():
    r = rpc(call("search", query="elliptic integral"), call("spec", name="ellipticK"),
            call("run", "ok", script="ellipticK(1/2)"), call("run", "bad", script='integrat("x")\n1 + 1'),
            call("explain", "arity", code="E_ARITY"), call("spec", "unknown", name="integrat"),
            call("check", "script", script='integrat("x")'), call("check", "expr", expression="x^2 + y"),
            call("explain", "tag", code="General::spell1"))
    res = {k: v["result"] for k, v in r.items()}
    names = [x["name"] for x in res["search"]["structuredContent"]["results"]]
    assert "ellipticK" in names and not res["search"]["isError"]
    spec = res["spec"]["structuredContent"]
    assert spec["name"] == "ellipticK" and spec["record"]["usage"] and spec["parameters"]["type"] == "object"
    ok = res["ok"]["structuredContent"]
    assert not res["ok"]["isError"] and ok["records"][0]["ok"] and ok["records"][0]["output"]
    assert res["bad"]["isError"]                          # the failing run: structured error with the repair
    recs = res["bad"]["structuredContent"]["records"]
    assert recs[0]["error"]["code"] == "E_UNKNOWN_FUNCTION" and "integrate" in recs[0]["error"]["did_you_mean"]
    assert recs[1]["ok"]                                  # the run went on
    assert res["arity"]["structuredContent"]["entry"]["code"] == "E_ARITY" and "Fixes" in res["arity"]["content"][0]["text"]
    assert res["unknown"]["isError"] and "integrate" in res["unknown"]["structuredContent"]["error"]["did_you_mean"]
    diags = res["script"]["structuredContent"]["diagnostics"]
    assert diags[0]["code"] == "W_SPELL" and diags[0]["did_you_mean"] == ["integrate"]
    assert res["expr"]["structuredContent"]["describe"]["kind"] == "add"
    assert res["tag"]["structuredContent"]["entry"]["code"] == "W_SPELL"


def test_run_time_limit_is_a_structured_error():
    res = rpc(call("run", script="factor(x^4 - y^4)\n1 + 1", seconds=1e-9))["run"]["result"]
    assert res["isError"]
    recs = res["structuredContent"]["records"]
    assert recs[0]["error"]["code"] == "E_BUDGET_TIME" and recs[1]["output"] == "2"


def test_tools_never_raise():
    r = rpc(call("run"), call("run", "r2", script=3), call("search", query=""), call("check"), call("explain", code="E_NOPE"),
            call("nope"), {"jsonrpc": "2.0", "id": 9, "method": "tools/call", "params": {"name": "run", "arguments": None}})
    for m in r.values():
        assert m["result"]["isError"]
    assert r["explain"]["result"]["structuredContent"]["error"]["code"] == "E_UNKNOWN_CODE"
    out = io.StringIO()
    serve(io.StringIO("not json\n\n[1]\n"), out)
    assert json.loads(out.getvalue().splitlines()[0])["error"]["code"] == -32700


def test_mcp_subprocess():
    lines = "\n".join(json.dumps(m) for m in (
        {"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {"protocolVersion": "2025-06-18"}},
        {"jsonrpc": "2.0", "method": "notifications/initialized"},
        call("run", script="ellipticK(1/2)"))) + "\n"
    p = subprocess.run([sys.executable, "-m", "wolfsymb", "mcp"], input=lines, capture_output=True, text=True, timeout=120)
    got = [json.loads(x) for x in p.stdout.splitlines()]
    assert len(got) == 2 and got[1]["result"]["structuredContent"]["records"][0]["ok"]


def test_cli_describe_and_digest(tmp_path):
    for cmd, target in (("describe-api", "api.json"), ("digest", "llms.txt")):
        path = tmp_path / target
        p = subprocess.run([sys.executable, "-m", "wolfsymb", cmd, "-o", str(path)], capture_output=True, text=True, timeout=120)
        assert p.returncode == 0 and path.stat().st_size > 1000
    assert json.loads((tmp_path / "api.json").read_text())["schema"] == "wolfsymb-api/1"
