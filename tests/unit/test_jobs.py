"""Track C (PLAN-V4 §9.5-9.8): jobs in detached workers, budgets and alerts, checkpoint and resume, estimate and
peek, handles, check_steps, lint, handoff, and the MCP tools around them."""

import json
import os
import signal
import time

import pytest

from wolfsymb import agent, api, jobs
from wolfsymb.errors import ConfirmationRequiredError
from wolfsymb.guardrails import check_steps, handoff, lint

# 15 s when it runs to the end; every test that uses it stops it (budget, cancel) within a second
BIG = "big := expand((" + " + ".join(f"b{i}" for i in range(130)) + ")^4)"
SMALL = "r := expand((a + b + c)^6)\ns := factor(r)\nt := r - 1\nu := expand(t*(a - b))"


@pytest.fixture(autouse=True)
def home(tmp_path, monkeypatch):
    monkeypatch.setenv("WOLFSYMB_HOME", str(tmp_path / "home"))
    yield tmp_path / "home"
    for j in jobs.list_jobs():               # no worker outlives its test
        st = jobs.status(j["job"])
        if st.get("state") in jobs.ACTIVE and st.get("pid"):
            try:
                os.kill(st["pid"], signal.SIGKILL)
            except ProcessLookupError:
                pass


def _wait_for(job, pred, timeout=30):
    end = time.monotonic() + timeout
    while time.monotonic() < end:
        st = jobs.status(job)
        if pred(st):
            return st
        time.sleep(0.05)
    raise AssertionError(f"timed out: {jobs.status(job)}")


def test_submit_runs_detached_and_reports():
    j = jobs.submit(SMALL)
    assert j["job"].startswith("job:") and j["state"] == "queued"
    st = jobs.wait(j["job"], 60)
    assert st["state"] == "succeeded" and st["done"] == 4
    res = jobs.result(j["job"])
    names = [v.get("name") for v in res["values"]]
    assert names == ["r", "s", "t", "u"]
    assert res["values"][1]["output"] == "(a + b + c)^6"
    ev = jobs.events(j["job"], mode="stream")["events"]
    seqs = [e["seq"] for e in ev]
    assert seqs == sorted(set(seqs)) and ev[0]["type"] == "plan" and ev[-1]["type"] == "done"
    fr = [e["fraction"] for e in ev if e["type"] == "progress"]
    assert fr == sorted(fr) and fr[-1] == 1.0
    assert [e["type"] for e in jobs.events(j["job"])["events"]].count("progress") == 0     # milestones
    assert jobs.events(j["job"], mode="digest")["digest"]["state"] == "succeeded"


def test_handles_are_content_addressed():
    j = jobs.submit(SMALL)
    jobs.wait(j["job"], 60)
    v = jobs.result(j["job"])["values"]
    r = jobs.value_of(v[0]["handle"])
    assert api.digest(r) == v[0]["handle"][3:]
    assert jobs.value_of(v[0]["handle"][:12]) == r                     # unique prefix
    assert jobs.describe_handle(v[0]["handle"])["terms"] == 28
    page = jobs.terms_handle(v[0]["handle"], 0, 3)
    assert page["total"] == 28 and len(page["items"]) == 3
    cmp = jobs.compare_handles(v[0]["handle"], v[1]["handle"])
    assert cmp["equal"] is True and cmp["trust"] == "certified"
    cmp = jobs.compare_handles(v[0]["handle"], v[2]["handle"])
    assert cmp["equal"] is False and cmp["only_in_a"] + cmp["only_in_b"] >= 1
    # the check tool describes a handle without re-evaluating text
    out = agent.call_tool("check", {"expression": v[0]["handle"]})
    assert not out.get("isError") and out["structuredContent"]["describe"]


def test_idempotency_and_confirmation():
    a = jobs.submit("x := 1 + 1", idempotency_key="k1")
    b = jobs.submit("x := 1 + 1", idempotency_key="k1")
    assert b["job"] == a["job"] and b["existing"]
    with pytest.raises(ConfirmationRequiredError) as ex:
        jobs.submit(BIG, budget={"seconds": 10 ** 6})
    assert ex.value.code == "E_CONFIRMATION_REQUIRED" and "estimate" in ex.value.data
    assert len(jobs.list_jobs()) == 1


def test_time_budget_pauses_then_extend_and_cancel():
    j = jobs.submit("a := 1 + 1\n" + BIG + "\nc := 3", budget={"seconds": 1.0}, on_budget="pause")
    st = _wait_for(j["job"], lambda s: s.get("state") == "paused" and s.get("reason") == "budget")
    assert st["done"] == 1 and st["resource"] == "time"
    alerts = [e["alert"] for e in jobs.events(j["job"])["events"] if e["type"] == "alert"]
    assert "budget_80" in alerts and "budget_exhausted" in alerts
    pk = jobs.peek(j["job"])
    assert pk["values_total"] == 1 and pk["values"][0]["name"] == "a"
    jobs.extend_budget(j["job"], seconds=60)
    jobs.resume(j["job"])
    st = _wait_for(j["job"], lambda s: s.get("state") == "running" and (s.get("statement") or {}).get("index") == 1)
    # while it runs: kernel progress of the term stream (products done of total, terms merged so far)
    st = _wait_for(j["job"], lambda s: (s.get("kernel") or {}).get("done", 0) > 0)
    k = st["kernel"]
    assert k["op"] == "stream_expand" and k["unit"] == "products" and 0 < k["done"] <= k["total"]
    jobs.cancel(j["job"])
    st = jobs.wait(j["job"], 20)
    assert st["state"] == "cancelled" and st["resumable"]
    assert jobs.result(j["job"])["values"][0]["name"] == "a"


def test_budget_fail_gives_partial_result():
    j = jobs.submit("a := 2\n" + BIG, budget={"seconds": 0.5}, on_budget="fail")
    st = jobs.wait(j["job"], 30)
    assert st["state"] == "budget_exhausted"
    res = jobs.result(j["job"])
    assert res["partial"] and [v["name"] for v in res["values"]] == ["a"]


def test_crash_and_resume_from_checkpoint_gives_the_same_values():
    ref = jobs.submit(SMALL)
    jobs.wait(ref["job"], 60)
    want = [v["handle"] for v in jobs.result(ref["job"])["values"]]
    j = jobs.submit(SMALL)
    jobs.pause(j["job"])                          # sent before the worker starts: it pauses at once
    st = _wait_for(j["job"], lambda s: s.get("state") == "paused" and s.get("pid"))
    os.kill(st["pid"], signal.SIGKILL)            # a crash
    st = _wait_for(j["job"], lambda s: s.get("state") == "failed")
    assert st["reason"] == "worker_exited" and st["resumable"]
    jobs.resume(j["job"])
    st = jobs.wait(j["job"], 60)
    assert st["state"] == "succeeded"
    got = [v["handle"] for v in jobs.result(j["job"])["values"]]
    assert got == want
    kinds = [e["type"] for e in jobs.events(j["job"], mode="stream")["events"]]
    assert "resumed" in kinds


def test_resume_after_a_statement_completed_continues_after_it():
    j = jobs.submit("a := expand((x + y)^3)\n" + BIG + "\nc := a + 1")
    _wait_for(j["job"], lambda s: (s.get("statement") or {}).get("index") == 1)
    st = jobs.status(j["job"])
    os.kill(st["pid"], signal.SIGKILL)
    _wait_for(j["job"], lambda s: s.get("state") == "failed")
    assert jobs.peek(j["job"])["values"][0]["name"] == "a"
    assert jobs.status(j["job"])["checkpoint"]["next"] == 1


def test_estimate_calibrates_from_past_runs():
    e = jobs.estimate("expand((x + y + z)^30)\nfoo(1)")
    assert e["statements"][0]["quality"] == "rough" and e["statements"][0]["terms"] == 496
    assert e["statements"][1]["quality"] == "unknown"
    j = jobs.submit("q := expand((x + y + z)^30)")
    jobs.wait(j["job"], 60)
    e = jobs.estimate("q := expand((x + y + z)^30)")
    assert e["quality"] == "calibrated" and e["statements"][0]["runs"] == 1


def test_statement_errors_are_reported():
    j = jobs.submit("a := 1\nb := 1/0\nc := 2")
    st = jobs.wait(j["job"], 60)
    assert st["state"] == "failed"
    vals = jobs.result(j["job"])["values"]
    assert [v["ok"] for v in vals] == [True, False, True] and vals[-1]["name"] == "c"
    assert vals[1]["error"]["code"] == "E_DIVISION_BY_ZERO" and vals[1]["error"]["where"]["line"] == 2


def test_check_steps():
    r = check_steps(["(x + 1)^2", "x^2 + 2*x + 1", "x*(x + 2) + 1"])
    assert r["ok"] and all(s["trust"] == "certified" for s in r["steps"])
    r = check_steps(["g*D*(D - 2)", "g*D^2 - 2*g*D", "2*g*D - 4*g", "-2*g"])
    f = r["first_failure"]
    assert not r["ok"] and (f["from"], f["to"]) == (1, 2) and f["equal"] is False
    d, g = api.number(int(f["witness"]["D"])), api.number(int(f["witness"]["g"]))
    lhs = api.substitute(api.parse("g*D^2 - 2*g*D"), {api.symbol("D"): d, api.symbol("g"): g})
    rhs = api.substitute(api.parse("2*g*D - 4*g"), {api.symbol("D"): d, api.symbol("g"): g})
    assert lhs != rhs                                            # the witness is real
    assert f["hint"] == "the step holds only when D = 2"
    assert check_steps(["sin(x)^2 + cos(x)^2", "1"])["ok"]


def test_lint():
    r = lint('r := expand((a+b)^2)\ntmp := 3\ntmp := 4\nalpha := 1\nalhpa := 2\n'
             'gammaTrace(list("a","b","c","d","5"))\n'
             'x := gammaTrace(list("mu","mu"), "Dimension" -> 4)\ny := gammaTrace(list("mu","mu"), "Dimension" -> D)\n'
             'print(r, x, y, tmp, alpha, alhpa, intgrate(x))\n')
    codes = {d["code"] for d in r["diagnostics"]}
    assert {"W_REDEFINED", "W_NEAR_DUPLICATE", "W_CONVENTION_UNSET", "W_MIXED_DIMENSIONS", "W_SPELL"} <= codes
    assert "W_UNUSED" in {d["code"] for d in lint("a := 1\nb := 2\nprint(a)")["diagnostics"]}
    assert lint("a := 1\nprint(a)")["diagnostics"] == []


def test_handoff_formats():
    j = jobs.submit("a := expand((x + 1)^3)\nb := 1/0\nc := a - 1")
    jobs.wait(j["job"], 60)
    h = handoff(j["job"])
    assert h["state"] == "failed" and set(h["named"]) == {"a", "c"} and h["failures"]
    assert any("failed" in q for q in h["open_questions"])
    ws = handoff(j["job"], format="ws")
    assert ws.splitlines()[2] == "a := expand((x + 1)^3)" and "# = " in ws and "# ! " in ws
    assert "| Line |" in handoff(j["job"], format="md")


def test_mcp_tools():
    names = {t["name"] for t in agent._tool_list()}
    assert {"job", "handle", "check_steps", "lint"} <= names
    out = agent.call_tool("job", {"action": "submit", "op": "factor", "args": ["x^2 - 1"]})
    job = out["structuredContent"]["job"]
    out = agent.call_tool("job", {"action": "wait", "job": job, "seconds": 60})
    assert out["structuredContent"]["state"] == "succeeded"
    res = agent.call_tool("job", {"action": "result", "job": job})["structuredContent"]
    assert res["values"][0]["output"].replace(" ", "") == "(x-1)*(x+1)"
    h = res["values"][0]["handle"]
    text = agent.call_tool("handle", {"action": "value", "handle": h})["structuredContent"]["text"]
    assert text.replace(" ", "") == "(x-1)*(x+1)"
    r = agent.call_tool("check_steps", {"steps": ["2*g*D - 4*g", "-2*g"]})
    assert r["structuredContent"]["first_failure"]["hint"] == "the step holds only when D = 1"
    assert agent.call_tool("lint", {"script": "a := 1"})["structuredContent"]["warnings"] == 1
    assert agent.call_tool("job", {"action": "status"})["isError"]


def test_cli(capsys, tmp_path):
    from wolfsymb.jobs import main
    f = tmp_path / "s.ws"
    f.write_text("z := expand((u + v)^2)\n")
    assert main(["submit", str(f)]) == 0
    job = json.loads(capsys.readouterr().out)["job"]
    assert main(["wait", job, "--seconds", "60"]) == 0
    assert json.loads(capsys.readouterr().out)["state"] == "succeeded"
    assert main(["handoff", job, "--format", "ws"]) == 0
    assert "z := expand((u + v)^2)" in capsys.readouterr().out


@pytest.mark.parametrize("seed", [1, 2, 3])
def test_killed_at_random_points_and_resumed_gives_identical_values(seed):
    """PLAN-V4 §10.11 item 5: a job killed at a random moment and resumed gives the same values (digests)."""
    import random
    atoms = " + ".join(f"a{i}" for i in range(40))
    script = "\n".join(f"p{k} := expand(({atoms} + {k})^4)" for k in range(12)) + "\nq := factor(p0)"   # ~0.06 s each
    ref = jobs.submit(script)
    assert jobs.wait(ref["job"], 120)["state"] == "succeeded"
    want = [v["handle"] for v in jobs.result(ref["job"])["values"]]
    j = jobs.submit(script)
    _wait_for(j["job"], lambda s: (s.get("state") == "running" and s.get("pid")) or s.get("state") in jobs.TERMINAL)
    time.sleep(random.Random(seed).uniform(0.0, 0.6))
    st = jobs.status(j["job"])
    if st.get("state") in jobs.ACTIVE:
        os.kill(st["pid"], signal.SIGKILL)
        _wait_for(j["job"], lambda s: s.get("state") in ("failed", "succeeded"))
        jobs.resume(j["job"])
    assert jobs.wait(j["job"], 120)["state"] == "succeeded"
    assert [v["handle"] for v in jobs.result(j["job"])["values"]] == want
