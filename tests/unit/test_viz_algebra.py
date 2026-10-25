"""Algebra diagrams retain mathematics and display only real recorded checks."""

import copy
import hashlib
import json
import runpy
from pathlib import Path

import pytest
import wolfsymb as w
from wolfsymb import viz
from wolfsymb.tensor import (
    TensorExpr,
    antisymmetric,
    covariant_derivative,
    index_space,
    riemann_tensor,
    tensor_head,
    tensor_reduce,
)

x, y = w.symbols("x y")


def test_expression_dag_shares_nodes_and_preserves_exact_argument_paths():
    expression = (w.sin(x + y) + w.cos(x + y)) ** 2
    figure = viz.expression_graph(expression)
    graph = figure.spec.to_dict()["algebra"]["graphs"][0]
    assert len(graph["nodes"]) == w.stats(expression)["unique_nodes"] == 8
    shared = next(
        n for n in graph["nodes"] if n["metadata"]["expression_hash"] == w.digest(x + y)
    )
    assert sum(e["target"] == shared["id"] for e in graph["edges"]) == 2
    for n in graph["nodes"]:
        assert (
            w.digest(w.subexpr(expression, n["metadata"]["path"]))
            == n["metadata"]["expression_hash"]
        )
    assert w.digest(
        viz.diagram_source(viz.Figure.from_json(figure.to_json()))
    ) == w.digest(expression)
    assert "data-algebra-node" in figure.to_svg()
    assert figure.spec.digest == viz.Figure.from_json(figure.to_json()).spec.digest


def test_native_assumptions_and_distinct_contexts_survive_source():
    positive = w.symbol("q", positive=True)
    source = viz.expression_graph(w.log(positive)).spec.to_dict()["algebra"]["graphs"][
        0
    ]["source"]
    restored = viz.diagram_source(viz.expression_graph(w.log(positive)))
    assert w.digest(restored) == source["expression_hash"]
    assert restored.context.id == source["context_hash"]


def test_tensor_slot_order_variance_binding_and_free_leg_survive():
    L = index_space("L", dim=4)
    a, b = L.indices("a b")
    T = tensor_head("T", [L, L])
    V = tensor_head("V", [L])
    expression = T(a, -b) * V(b)
    figure = viz.tensor_network(expression)
    g = figure.spec.to_dict()["algebra"]["graphs"][0]
    first = next(n for n in g["nodes"] if n["kind"] == "tensor")
    assert [(p["slot"], p["index"], p["variance"]) for p in first["ports"]] == [
        (0, "a", "up"),
        (1, "b", "down"),
    ]
    edge = next(e for e in g["edges"] if e["kind"] == "contraction")
    assert edge["source_port"] == "1" and edge["target_port"] == "0" and edge["binding"]
    assert len([e for e in g["edges"] if e["kind"] == "free"]) == 1
    restored = viz.diagram_source(figure, spaces={"s:0": L}, heads={"h:0": T, "h:1": V})
    assert restored == expression
    assert (
        viz.tensor_network(viz.diagram_source(figure)).spec.to_dict()["algebra"][
            "graphs"
        ][0]["source"]["payload"]
        == g["source"]["payload"]
    )


def test_distinct_spaces_with_same_name_remain_distinct():
    L = index_space("L", dim=3)
    M = index_space("L", dim=5)
    a = L.indices("a")
    b = M.indices("b")
    expression = tensor_head("V", [L])(a) * tensor_head("V", [M])(b)
    restored = viz.diagram_source(viz.tensor_network(expression))
    factors = restored.terms[0][1]
    assert factors[0][0] is not factors[1][0]
    assert factors[0][0].slots[0] is not factors[1][0].slots[0]
    assert [str(f[0].slots[0].dim) for f in factors] == ["3", "5"]


def test_symmetry_frames_preserve_the_declared_sign():
    L = index_space("L", dim=4)
    a, b = L.indices("a b")
    A = tensor_head("A", [L, L], antisymmetric(2))
    V = tensor_head("V", [L])
    W = tensor_head("W", [L])
    expression = A(a, b) * V(-a) * W(-b)
    figure = viz.tensor_network(expression, symmetry=(0, 0))
    c = figure.spec.to_dict()["algebra"]
    assert len(c["frames"]) == 2 and "sign -1" in c["frames"][1]["label"]
    restored = viz.diagram_source(
        figure, 1, spaces={"s:0": L}, heads={"h:0": A, "h:1": V, "h:2": W}
    )
    assert restored == expression


def test_typed_zero_keeps_free_ports_and_source_signature():
    L = index_space("L", dim=4)
    a = L.indices("a")
    zero = TensorExpr._make([], free=(a,))
    f = viz.tensor_network(zero)
    g = f.spec.to_dict()["algebra"]["graphs"][0]
    assert g["nodes"][0]["metadata"]["role"] == "typed-zero"
    assert g["nodes"][0]["ports"][0]["index"] == "a"
    assert viz.diagram_source(f, spaces={"s:0": L}).free == (a,)


def _certificate():
    L = index_space("L", dim=4)
    a, b, c, d = L.indices("a b c d")
    R = riemann_tensor(L)
    source = R(a, b, c, d) * R(-a, -c, -b, -d)
    return source, tensor_reduce(source, certify=True)


def test_tensor_certificate_is_rechecked_and_rejected_tampering_is_visible():
    source, result = _certificate()
    step = viz.rewrite_step(source, result["value"], certificate=result["certificate"])
    f = viz.proof_history([step])
    assert f.spec.to_dict()["algebra"]["steps"][0]["check"]["status"] == "checked"
    assert viz.recheck_diagram(viz.Figure.from_json(f.to_json())) == [True]
    changed = list(result["certificate"])
    c, fs, desc = changed[0]
    changed[0] = (2 * c, fs, desc)
    bad = viz.proof_history(
        [viz.rewrite_step(source, result["value"], certificate=changed)]
    )
    assert bad.spec.to_dict()["algebra"]["steps"][0]["check"]["status"] == "rejected"
    assert viz.recheck_diagram(bad) == [False]


def test_recheck_binds_the_certificate_to_the_displayed_endpoints():
    source, result = _certificate()
    f = viz.proof_history(
        [viz.rewrite_step(source, result["value"], certificate=result["certificate"])]
    )
    s = f.spec.to_dict()
    # Replace the displayed RHS with the LHS while leaving the witness unchanged.
    s["algebra"]["graphs"][1] = copy.deepcopy(s["algebra"]["graphs"][0])
    s["algebra"]["graphs"][1]["id"] = "g:1"
    restored = viz.Figure.from_json(json.dumps(s))
    assert viz.recheck_diagram(restored) == [False]


def test_derivative_tensor_declarations_and_curvature_roundtrip():
    L = index_space("L", dim=4)
    a, b, c, d, e = L.indices("a b c d e")
    R = riemann_tensor(L)
    f = viz.tensor_network(covariant_derivative(R(a, b, c, d), e))
    restored = viz.diagram_source(f)
    head = restored.terms[0][1][0][0]
    assert (
        head.order == 1
        and head.parent is head.base
        and head.dspace.curvature is head.base
    )
    assert len(head.slots) == 5 and head.identities


def test_native_replay_and_strategy_conditions_are_not_tensor_certificates():
    initial = (x + 1) * (x + 2)
    after = w.expand(initial)
    f = viz.proof_history(
        [viz.rewrite_step(initial, after, action={"op": "expand", "path": []})]
    )
    assert viz.recheck_diagram(f) == [True]
    assert f.spec.to_dict()["algebra"]["steps"][0]["check"]["status"] == "replayed"
    f = viz.strategy_trace((x**2 - 1) / (x - 1))
    c = f.spec.to_dict()["algebra"]
    assert c["initial"]["view"] == "timeline"
    assert (
        c["steps"][0]["conditions"]
        and c["steps"][0]["elapsed_ms"] is None
        and c["steps"][0]["cost_before"] > c["steps"][0]["cost_after"]
    )
    assert all(v is True for v in viz.recheck_diagram(f))


def test_unchecked_rewrite_remains_unverified_and_bad_replay_rejects():
    f = viz.rewrite_diff(w.log(x * y), w.log(x) + w.log(y))
    assert f.spec.to_dict()["algebra"]["steps"][0]["check"]["status"] == "unverified"
    assert viz.recheck_diagram(f) == [None]
    f = viz.proof_history(
        [viz.rewrite_step(x, x + 1, action={"op": "expand", "path": []})]
    )
    assert f.spec.to_dict()["algebra"]["steps"][0]["check"]["status"] == "rejected"
    assert viz.recheck_diagram(f) == [False]


@pytest.mark.parametrize(
    "mutation", ["cycle", "port", "source", "state", "frame", "checker", "metadata"]
)
def test_malformed_graphs_and_states_fail_closed(mutation):
    f = viz.expression_graph(w.sin(x) + w.cos(x))
    s = f.spec.to_dict()
    c = s["algebra"]
    g = c["graphs"][0]
    if mutation == "cycle":
        g["edges"][0]["target"] = g["edges"][0]["source"]
    elif mutation == "port":
        g["edges"][0]["source_port"] = "missing"
    elif mutation == "source":
        g["source"]["payload"] += "bad"
    elif mutation == "state":
        c["initial"]["collapsed"] = {"missing": ["bad"]}
    elif mutation == "frame":
        c["initial"]["frame"] = 65
    elif mutation == "metadata":
        g["nodes"][0]["metadata"] = None
    else:
        s = viz.proof_history([viz.rewrite_step(x, x)]).spec.to_dict()
        s["algebra"]["steps"][0]["check"].update(status="checked", checker="invented")
    with pytest.raises((ValueError, TypeError)):
        viz.Figure.from_json(json.dumps(s))


def test_diagrams_compose_but_do_not_overlay_semantic_identities():
    f = viz.expression_graph(w.sin(x))
    document = viz.grid([f, f], columns=1, width=1132, height=1350)
    assert "data-algebra" in document.to_svg()
    assert all(
        p["algebra"]["kind"] == "expression" for p in document.diagnostics()["panels"]
    )
    with pytest.raises(ValueError, match="grid"):
        viz.overlay(f, f)
    with pytest.raises(ValueError, match="640"):
        viz.grid([f, f], columns=2, width=1000, height=700)


def test_all_reference_figures_follow_leaf_and_document_schemas():
    jsonschema = pytest.importorskip("jsonschema")
    repo = Path(__file__).parents[2]
    scenes = runpy.run_path(str(repo / "examples/graphics_algebra.py"))["figures"]()
    for figure in scenes.values():
        s = figure.spec.to_dict()
        name = (
            "visualspec-v3.schema.json"
            if s["schema"].endswith("/3")
            else "visualspec-v2.schema.json"
        )
        jsonschema.validate(s, json.loads((repo / "graphics" / name).read_text()))
        if "algebra" in s:
            for g in s["algebra"]["graphs"]:
                assert (
                    hashlib.sha256(g["source"]["payload"].encode()).hexdigest()
                    == g["source"]["payload_hash"]
                )


def test_dimension_certificate_restores_nested_descriptor_tuples():
    L = index_space("E", dim=2)
    a, b, c = L.indices("a b c")
    A = tensor_head("A", [L] * 3, antisymmetric(3))
    e = A(a, b, c)
    r = tensor_reduce(e, certify=True)
    f = viz.proof_history(
        [viz.rewrite_step(e, r["value"], certificate=iter(r["certificate"]))]
    )
    assert viz.recheck_diagram(f) == [True]


def test_proof_history_rejects_disconnected_source_pairs():
    with pytest.raises(ValueError, match="continuous"):
        viz.proof_history([viz.rewrite_step(x, x + 1), viz.rewrite_step(y, y + 1)])


def test_structural_tensor_diff_distinguishes_space_dimensions():
    L = index_space("L", dim=3)
    M = index_space("L", dim=5)
    a = L.indices("a")
    b = M.indices("a")
    T = tensor_head("T", [L])
    U = tensor_head("T", [M])
    f = viz.rewrite_diff(T(a), U(b))
    graphs = f.spec.to_dict()["algebra"]["graphs"]
    assert graphs[0]["summary"]["alpha_hash"] != graphs[1]["summary"]["alpha_hash"]
