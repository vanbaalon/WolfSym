"""Portable expression/tensor graphs and recorded, explicitly checked derivations.

The browser displays immutable mathematics and recorded checks; it does not run
symbolic transformations or claim that a visually plausible diagram is a proof.
"""

from __future__ import annotations

import base64
import hashlib
import json
from dataclasses import dataclass
from fractions import Fraction

from .. import api
from .._core import Expr
from ..tensor import TensorExpr
from .spec import VisualSpec, _finite, _text, canonical


def _digest(value):
    return hashlib.sha256(canonical(value).encode()).hexdigest()


def _expr(e):
    if not isinstance(e, Expr):
        raise TypeError("expected a native WolfSymb expression")
    return base64.b64encode(api.serialize(e)).decode()


def _unexpr(data):
    return api.deserialize(base64.b64decode(data, validate=True), max_bytes=262144)


def _tensor_pack(e, max_terms=16):
    from ..tensor import _free_and_check

    spaces, heads = [], []

    def sid(s):
        if s not in spaces:
            spaces.append(s)
            if s.parent is not None:
                sid(s.parent)
        return f"s:{spaces.index(s)}"

    def hid(h):
        if h not in heads:
            heads.append(h)
            for s in h.slots:
                sid(s)
            if hasattr(h, "parent"):
                hid(h.parent)
                hid(h.base)
                sid(h.dspace)
        return f"h:{heads.index(h)}"

    def index(i):
        return {"name": i.name, "space": sid(i.space), "up": i.up}

    if len(e.terms) > max_terms:
        raise ValueError("tensor diagrams support at most 16 explicit terms")
    for _, factors in e.terms:
        if _free_and_check(factors) != e.free or len(factors) > 64:
            raise ValueError("invalid tensor factors or free signature")
        for h, idx in factors:
            hid(h)
            for i in idx:
                sid(i.space)
    for i in e.free:
        sid(i.space)
    for s in spaces:
        for h in (s.metric, s.delta, s.curvature):
            if h is not None:
                hid(h)
    if len(spaces) > 32 or len(heads) > 64:
        raise ValueError("tensor source exceeds space/head budget")
    ss = [
        {
            "id": sid(s),
            "name": s.name,
            "dimension": _expr(s.dim) if s.dim is not None else None,
            "parent": sid(s.parent) if s.parent else None,
            "metric": hid(s.metric) if s.metric else None,
            "delta": hid(s.delta),
            "curvature": hid(s.curvature) if s.curvature else None,
        }
        for s in spaces
    ]
    hs = []
    for h in heads:
        if len(h.slots) > 16 or len(h.group) > 128:
            raise ValueError("tensor head exceeds 16 slots or 128 explicit symmetries")
        record = {
            "id": hid(h),
            "name": h.name,
            "slots": [sid(s) for s in h.slots],
            "role": h.role,
            "symmetries": [[list(p), sign] for p, sign in h.group],
            "identities": [
                [
                    [
                        [str(Fraction(c).numerator), str(Fraction(c).denominator)],
                        list(p),
                    ]
                    for c, p in identity
                ]
                for identity in h.identities
            ],
        }
        if hasattr(h, "parent"):
            record["derivative"] = {
                "parent": hid(h.parent),
                "base": hid(h.base),
                "space": sid(h.dspace),
                "order": h.order,
            }
        hs.append(record)
    return {
        "version": 1,
        "spaces": ss,
        "heads": hs,
        "free": [index(i) for i in e.free],
        "terms": [
            {
                "coefficient": _expr(c),
                "factors": [
                    {"head": hid(h), "indices": [index(i) for i in idx]}
                    for h, idx in factors
                ],
            }
            for c, factors in e.terms
        ],
    }


def _tensor_unpack(data, *, spaces=None, heads=None):
    """Reconstruct typed source. Optional registries retain original Python identities."""
    from ..tensor import Index, IndexSpace, TensorHead

    ss = dict(spaces or {})
    hs = dict(heads or {})
    records = {s["id"]: s for s in data["spaces"]}

    def space(key):
        if key in ss:
            return ss[key]
        s = records[key]
        ss[key] = IndexSpace(
            s["name"],
            _unexpr(s["dimension"]) if s["dimension"] else None,
            metric=None,
            parent=space(s["parent"]) if s["parent"] else None,
        )
        return ss[key]

    for key in records:
        space(key)
    for h in data["heads"]:
        if h["id"] not in hs:
            hs[h["id"]] = TensorHead(
                h["name"],
                [ss[s] for s in h["slots"]],
                (
                    "generators",
                    len(h["slots"]),
                    [(tuple(p), sign) for p, sign in h["symmetries"]],
                ),
                role=h["role"],
                identities=[
                    [(Fraction(int(c[0]), int(c[1])), tuple(p)) for c, p in identity]
                    for identity in h["identities"]
                ],
            )
    for h in data["heads"]:
        if "derivative" in h:
            d = h["derivative"]
            head = hs[h["id"]]
            head.parent = hs[d["parent"]]
            head.base = hs[d["base"]]
            head.dspace = ss[d["space"]]
            head.order = d["order"]
    for s in data["spaces"]:
        target = ss[s["id"]]
        # Caller-supplied identities retain their existing declarations.
        if s["id"] not in (spaces or {}):
            target.metric = hs[s["metric"]] if s["metric"] else None
            target.delta = hs[s["delta"]]
            target.curvature = hs[s["curvature"]] if s["curvature"] else None

    def index(i):
        return Index(i["name"], ss[i["space"]], i["up"])

    terms = [
        (
            _unexpr(t["coefficient"]),
            tuple(
                (hs[f["head"]], tuple(index(i) for i in f["indices"]))
                for f in t["factors"]
            ),
        )
        for t in data["terms"]
    ]
    return TensorExpr._make(terms, tuple(index(i) for i in data["free"]))


def _name_tex(name):
    escapes = {
        "\\": r"\backslash ",
        "{": r"\{",
        "}": r"\}",
        "_": r"\_",
        "%": r"\%",
        "#": r"\#",
        "&": r"\&",
        "$": r"\$",
        "^": r"\hat{}",
        "~": r"\sim ",
    }
    return r"\mathrm{" + "".join(escapes.get(c, c) for c in str(name)) + "}"


def _tensor_latex(e):
    def tex(s):
        return _name_tex(s)

    parts = []
    for coefficient, factors in e.terms:
        body = []
        for h, idx in factors:
            word = tex(h.name)
            for i in idx:
                word += ("^{" if i.up else "_{") + tex(i.name) + "}"
            body.append(word)
        parts.append(
            (api.latex(coefficient) + r"\," if coefficient != 1 or not body else "")
            + r"\,".join(body)
        )
    return "+".join(parts) or "0"


def _source(e):
    if isinstance(e, Expr):
        if api.stats(e)["tree_size"] > 4096:
            raise ValueError("expression source exceeds 4096 tree occurrences")
        payload = _expr(e)
        fmt = "wolfsymb-cbor/1"
        formula = api.latex(e)
        identity = api.digest(e)
        context = e.context.id
    elif isinstance(e, TensorExpr):
        payload = canonical(_tensor_pack(e))
        fmt = "wolfsymb-tensor/1"
        formula = _tensor_latex(e)
        identity = _digest(json.loads(payload))
        context = "tensor-spaces-in-source"
    else:
        raise TypeError("diagram source must be a native Expr or TensorExpr")
    if len(payload) > 262144:
        raise ValueError("diagram source exceeds 256 KB")
    return {
        "format": fmt,
        "payload": payload,
        "payload_hash": hashlib.sha256(payload.encode()).hexdigest(),
        "expression_hash": identity,
        "context_hash": context,
        "latex": formula,
    }


def _graph(e, key, max_nodes=256):
    source = _source(e)
    nodes = []
    edges = []
    if isinstance(e, Expr):
        seen = {}

        def visit(expr, path):
            identity = api.digest(expr)
            if identity in seen:
                return seen[identity]
            if len(path) > 48 or len(nodes) >= max_nodes:
                raise ValueError(
                    "expression diagram exceeds node/depth budget; select a smaller subexpression"
                )
            node_id = "n:" + identity
            seen[identity] = node_id
            kind = expr.kind
            label = (
                expr.head.name
                if kind == "call"
                else {"add": "+", "mul": r"\times", "pow": "^"}.get(
                    kind, api.latex(expr)
                )
            )
            node = {
                "id": node_id,
                "kind": kind,
                "label": label,
                "latex": api.latex(expr)
                if not expr.args
                else (
                    r"\operatorname{" + label + "}"
                    if kind == "call"
                    else (r"\mathrm{Power}" if kind == "pow" else label)
                ),
                "ports": [],
                "metadata": {
                    "expression_hash": identity,
                    "context_hash": expr.context.id,
                    "path": path,
                    "formula": api.latex(expr),
                    "compare_key": identity,
                },
            }
            nodes.append(node)
            for slot, child in enumerate(expr.args):
                target = visit(child, path + [slot])
                edges.append(
                    {
                        "id": f"e:{len(edges)}",
                        "source": node_id,
                        "target": target,
                        "source_port": None,
                        "target_port": None,
                        "kind": "argument",
                        "slot": slot,
                        "binding": None,
                        "label": str(slot),
                        "metadata": {},
                    }
                )
            return node_id

        root = visit(e, [])
        summary = api.stats(e)
        roots = [root]
        kind = "expression"
    else:
        data = json.loads(source["payload"])
        head_map = {h["id"]: h for h in data["heads"]}
        space_map = {s["id"]: s for s in data["spaces"]}
        space_keys = {}

        def space_key(sid):
            if sid not in space_keys:
                space = space_map[sid]

                def head_info(key):
                    h = head_map.get(key)
                    return (
                        {k: h[k] for k in ("name", "role", "symmetries", "identities")}
                        if h
                        else None
                    )

                space_keys[sid] = _digest(
                    [
                        sid,
                        space["name"],
                        space["dimension"],
                        space_key(space["parent"]) if space["parent"] else None,
                        head_info(space["metric"]),
                        head_info(space["curvature"]),
                    ]
                )
            return space_keys[sid]

        roots = []
        alpha = []
        for term, t in enumerate(
            data["terms"] or [{"coefficient": _expr(api.number(0)), "factors": []}]
        ):
            coeff = _unexpr(t["coefficient"])
            cid = f"t:{term}:coefficient"
            roots.append(cid)
            nodes.append(
                {
                    "id": cid,
                    "kind": "coefficient",
                    "label": str(coeff),
                    "latex": api.latex(coeff),
                    "ports": [],
                    "metadata": {
                        "term": term,
                        "factor": -1,
                        "coefficient": t["coefficient"],
                        "compare_key": "coefficient:" + api.digest(coeff),
                    },
                }
            )
            occurrences = {}
            for factor, f in enumerate(t["factors"]):
                for slot, i in enumerate(f["indices"]):
                    occurrences.setdefault(i["name"], []).append((factor, slot, i))
            bindings = {
                name: f"t:{term}:bound:{j}"
                for j, (name, occ) in enumerate(occurrences.items())
                if len(occ) == 2
            }
            term_alpha = []
            for factor, f in enumerate(t["factors"]):
                h = head_map[f["head"]]
                nid = f"t:{term}:factor:{factor}"
                ports = []
                key_slots = []
                for slot, i in enumerate(f["indices"]):
                    binding = bindings.get(i["name"])
                    ports.append(
                        {
                            "id": str(slot),
                            "slot": slot,
                            "index": i["name"],
                            "space": i["space"],
                            "space_label": space_map[i["space"]]["name"],
                            "variance": "up" if i["up"] else "down",
                            "binding": binding,
                        }
                    )
                    key_slots.append(
                        [
                            binding or ("free:" + i["name"]),
                            space_key(i["space"]),
                            i["up"],
                        ]
                    )
                comparison = _digest(
                    [
                        h["name"],
                        [space_key(sid) for sid in h["slots"]],
                        h["role"],
                        h["symmetries"],
                        h["identities"],
                        h.get("derivative"),
                        key_slots,
                    ]
                )
                term_alpha.append(comparison)
                nodes.append(
                    {
                        "id": nid,
                        "kind": "tensor",
                        "label": h["name"],
                        "latex": _name_tex(h["name"]),
                        "ports": ports,
                        "metadata": {
                            "term": term,
                            "factor": factor,
                            "head": f["head"],
                            "slot_symmetries": h["symmetries"],
                            "identities": h["identities"],
                            "role": h["role"],
                            "derivative": h.get("derivative"),
                            "compare_key": comparison,
                        },
                    }
                )
            for name, occ in occurrences.items():
                factor, slot, index = occ[0]
                start = f"t:{term}:factor:{factor}"
                binding = bindings.get(name)
                if binding:
                    f2, s2, _ = occ[1]
                    end = f"t:{term}:factor:{f2}"
                    target_port = str(s2)
                else:
                    end = f"t:{term}:free:{len(nodes)}"
                    target_port = None
                    nodes.append(
                        {
                            "id": end,
                            "kind": "index",
                            "label": name,
                            "latex": name.replace("_", r"\_"),
                            "ports": [],
                            "metadata": {
                                "term": term,
                                "factor": factor,
                                "slot": slot,
                                "space": index["space"],
                                "variance": "up" if index["up"] else "down",
                                "compare_key": "free:"
                                + name
                                + ":"
                                + index["space"]
                                + ":"
                                + str(index["up"]),
                            },
                        }
                    )
                edges.append(
                    {
                        "id": f"e:{len(edges)}",
                        "source": start,
                        "target": end,
                        "source_port": str(slot),
                        "target_port": target_port,
                        "kind": "contraction" if binding else "free",
                        "slot": slot,
                        "binding": binding,
                        "label": name,
                        "metadata": {"term": term},
                    }
                )
            alpha.append([api.digest(coeff), term_alpha])
        kind = "tensor"
        summary = {
            "terms": len(data["terms"]),
            "factors": sum(len(t["factors"]) for t in data["terms"]),
            "free_indices": data["free"],
            "alpha_hash": _digest(alpha),
            "factor_order": "source term/factor order; core TensorExpr factors commute",
        }
        if not data["terms"]:
            zero = nodes[0]
            zero["kind"] = "tensor"
            zero["metadata"].update(
                factor=0, role="typed-zero", typed_zero_free=data["free"]
            )
            for slot, i in enumerate(data["free"]):
                zero["ports"].append(
                    {
                        "id": str(slot),
                        "slot": slot,
                        "index": i["name"],
                        "space": i["space"],
                        "space_label": space_map[i["space"]]["name"],
                        "variance": "up" if i["up"] else "down",
                        "binding": None,
                    }
                )
                nid = f"t:0:zero-free:{slot}"
                nodes.append(
                    {
                        "id": nid,
                        "kind": "index",
                        "label": i["name"],
                        "latex": i["name"].replace("_", r"\_"),
                        "ports": [],
                        "metadata": {
                            "term": 0,
                            "factor": 0,
                            "slot": slot,
                            "space": i["space"],
                            "variance": "up" if i["up"] else "down",
                            "compare_key": "free:" + i["name"],
                        },
                    }
                )
                edges.append(
                    {
                        "id": f"e:{len(edges)}",
                        "source": zero["id"],
                        "target": nid,
                        "source_port": str(slot),
                        "target_port": None,
                        "kind": "free",
                        "slot": slot,
                        "binding": None,
                        "label": i["name"],
                        "metadata": {"term": 0},
                    }
                )
    if len(nodes) > max_nodes or len(edges) > 1024:
        raise ValueError("diagram exceeds node/edge budget")
    return {
        "id": key,
        "kind": kind,
        "source": source,
        "nodes": nodes,
        "edges": edges,
        "roots": roots,
        "summary": summary,
    }


@dataclass(frozen=True)
class DiagramStep:
    _json: str

    def to_dict(self):
        return json.loads(self._json)


def rewrite_step(
    before,
    after,
    *,
    rule="Recorded transformation",
    certificate=None,
    action=None,
    elapsed_ms=None,
    conditions=(),
    cost_before=None,
    cost_after=None,
):
    """Record a pair and check only through a supported real core operation.

    Tensor certificates are independently checked. Native actions are replayed;
    absent either, the pair is explicitly unverified. No trust flag is accepted.
    """
    check = {
        "status": "unverified",
        "checker": None,
        "message": "Recorded pair; no check requested",
    }
    evidence = None
    if certificate is not None:
        from ..tensor import check_certificate

        if not isinstance(before, TensorExpr) or not isinstance(after, TensorExpr):
            raise TypeError("tensor certificates require TensorExpr endpoints")
        entries = list(certificate)
        if len(entries) > 64:
            raise ValueError("at most 64 tensor certificate entries")
        try:
            accepted = bool(check_certificate(before, after, entries))
            message = (
                "Exact tensor identity-instance certificate"
                if accepted
                else "Certificate rejected by core checker"
            )
        except (ValueError, TypeError, IndexError, KeyError, AttributeError) as exc:
            accepted = False
            message = type(exc).__name__ + ": " + str(exc)[:256]
        # One shared declaration registry preserves distinct spaces/heads even
        # when names collide or the output changes factor encounter order.
        combined = TensorExpr._make(
            [
                *before.terms,
                *after.terms,
                *[(api.number(1), tuple(fs)) for _, fs, _ in entries],
            ],
            before.free,
        )
        evidence = {
            "format": "tensor-identity-instances/1",
            "package": _tensor_pack(combined, max_terms=128),
            "before_count": len(before.terms),
            "after_count": len(after.terms),
            "entries": [
                {"coefficient": _expr(api._as_expr(c)), "descriptor": list(desc)}
                for c, _, desc in entries
            ],
        }
        check = {
            "status": "checked" if accepted else "rejected",
            "checker": "wolfsymb.tensor.check_certificate",
            "message": message,
        }
    elif action is not None:
        if not isinstance(before, Expr) or not isinstance(after, Expr):
            raise TypeError("native actions require Expr endpoints")
        try:
            result = api.apply_action(before, action)
            accepted = api.digest(result) == api.digest(after)
            check = {
                "status": "replayed" if accepted else "rejected",
                "checker": "wolfsymb.apply_action",
                "message": "Native action replay matched exact output"
                if accepted
                else "Native action output differs from recorded output",
            }
        except (ValueError, TypeError, KeyError, IndexError, RuntimeError) as exc:
            check = {
                "status": "rejected",
                "checker": "wolfsymb.apply_action",
                "message": type(exc).__name__ + ": " + str(exc)[:256],
            }
        evidence = {"format": "native-action/1", "action": _json_value(action)}
    if elapsed_ms is not None:
        _finite(elapsed_ms)
        if elapsed_ms < 0:
            raise ValueError("elapsed time must be nonnegative")
    for cost in (cost_before, cost_after):
        if cost is not None:
            _finite(cost)
    data = {
        "cost_before": cost_before,
        "cost_after": cost_after,
        "rule": rule,
        "before": _source(before),
        "after": _source(after),
        "check": check,
        "evidence": evidence,
        "elapsed_ms": elapsed_ms,
        "conditions": [api.latex(c) for c in conditions],
    }
    _text(rule, 256)
    return DiagramStep(canonical(data))


def _json_value(value):
    if isinstance(value, Expr):
        return {"native_expression": _expr(value)}
    if isinstance(value, dict):
        return {k: _json_value(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_value(v) for v in value]
    if value is None or isinstance(value, (str, bool, int, float)):
        return value
    raise TypeError("unsupported recorded action value")


def _restore_source(s, **kwargs):
    return (
        _unexpr(s["payload"])
        if s["format"] == "wolfsymb-cbor/1"
        else _tensor_unpack(json.loads(s["payload"]), **kwargs)
    )


def _figure(
    kind,
    graphs,
    frames,
    steps=(),
    *,
    title="",
    width=1100,
    height=650,
    theme="paper",
    view="graph",
):
    from . import Figure, graphics, point

    base = graphics(
        point((0, 0), opacity=0),
        axes=False,
        width=width,
        height=height,
        title=title,
        theme=theme,
    ).spec.to_dict()
    base.update(
        domain=[0, 1000],
        yrange=[0, 600],
        aspect="equal",
        title=title
        or r"\text{"
        + {
            "expression": "Expression DAG",
            "tensor": "Tensor network",
            "rewrite": "Rewrite comparison",
            "proof": "Proof history",
            "strategy": "Strategy trace",
        }[kind]
        + "}",
    )
    config = {
        "version": 1,
        "kind": kind,
        "graphs": graphs,
        "frames": frames,
        "steps": list(steps),
        "initial": {"frame": 0, "selected": None, "collapsed": {}, "view": view},
        "trust": "Recorded source and exported checker results; the offline browser is a viewer, not a symbolic checker.",
    }
    base["algebra"] = config
    return Figure(VisualSpec.from_dict(base))


def expression_graph(expression, *, max_nodes=256, **options):
    """Hash-consed native DAG with exact argument slots and source paths."""
    if type(max_nodes) is not int or not 1 <= max_nodes <= 256:
        raise ValueError("max_nodes must be an integer in [1,256]")
    g = _graph(expression, "g:0", max_nodes)
    if g["kind"] != "expression":
        raise TypeError("expression_graph needs a native Expr; use tensor_network")
    return _figure(
        "expression",
        [g],
        [{"id": "frame:0", "label": "Expression", "graphs": [g["id"]], "step": None}],
        **options,
    )


def tensor_network(expression, *, canonical=False, symmetry=None, **options):
    """Typed port graph; optional precomputed canonical form or slot permutations."""
    if not isinstance(expression, TensorExpr):
        raise TypeError("tensor_network needs TensorExpr")
    graphs = [_graph(expression, "g:0")]
    frames = [{"id": "frame:0", "label": "Original", "graphs": ["g:0"], "step": None}]
    if canonical:
        from ..tensor import canonicalize_indices

        graphs.append(_graph(canonicalize_indices(expression), "g:1"))
        frames.append(
            {
                "id": "frame:1",
                "label": "Core canonical indices",
                "graphs": ["g:1"],
                "step": None,
            }
        )
    if symmetry is not None:
        term, factor = symmetry
        c, fs = expression.terms[term]
        h, idx = fs[factor]
        if len(h.group) > 16:
            raise ValueError(
                "interactive symmetry gallery supports at most 16 permutations"
            )
        for perm, sign in h.group:
            if tuple(perm) == tuple(range(len(idx))) and sign == 1:
                continue
            terms = list(expression.terms)
            terms[term] = (
                c * sign,
                fs[:factor] + ((h, tuple(idx[i] for i in perm)),) + fs[factor + 1 :],
            )
            permuted = TensorExpr._make(terms, expression.free)
            key = f"g:{len(graphs)}"
            graphs.append(_graph(permuted, key))
            frames.append(
                {
                    "id": f"frame:{len(frames)}",
                    "label": f"Slots {list(perm)} · sign {sign:+d}",
                    "graphs": [key],
                    "step": None,
                }
            )
    return _figure("tensor", graphs, frames, **options)


def _sequence(steps, kind, **options):
    if isinstance(steps, DiagramStep):
        steps = [steps]
    steps = list(steps)
    if not 1 <= len(steps) <= 64 or not all(isinstance(s, DiagramStep) for s in steps):
        raise ValueError("supply 1–64 DiagramStep records")
    graphs = []
    seen = {}
    records = []
    frames = []

    def graph(s):
        key = (s["format"], s["payload_hash"])
        if key not in seen:
            gid = f"g:{len(graphs)}"
            graphs.append(_graph(_restore_source(s), gid))
            seen[key] = gid
        return seen[key]

    for i, s in enumerate(steps):
        step = s.to_dict()
        before = graph(step.pop("before"))
        after = graph(step.pop("after"))
        if kind == "proof" and records and records[-1]["after"] != before:
            raise ValueError("proof history steps must form a continuous source chain")
        step.update(id=f"step:{i}", before=before, after=after)
        records.append(step)
        frames.append(
            {
                "id": f"frame:{i}",
                "label": step["rule"],
                "graphs": [before, after],
                "step": i,
            }
        )
    return _figure(kind, graphs, frames, records, **options)


def rewrite_diff(
    before,
    after,
    *,
    rule="Rewrite comparison",
    action=None,
    certificate=None,
    **options,
):
    return _sequence(
        [
            rewrite_step(
                before, after, rule=rule, action=action, certificate=certificate
            )
        ],
        "rewrite",
        **options,
    )


def proof_history(steps, **options):
    return _sequence(steps, "proof", **options)


def strategy_trace(expression, report=None, **options):
    """Adapt an existing simplify(report=True) trace; never invent elapsed times."""
    if report is None:
        report = api.simplify(expression, report=True)
    if (
        not isinstance(expression, Expr)
        or not isinstance(report, dict)
        or not isinstance(report.get("trace"), list)
    ):
        raise TypeError(
            "strategy_trace needs an Expr and a native simplification report"
        )
    previous = expression
    steps = []
    cost = report.get("cost_before")
    for record in report["trace"]:
        action = record["action"]
        op = (
            action.get("op", "Native action")
            if isinstance(action, dict)
            else str(action)
        )
        steps.append(
            rewrite_step(
                previous,
                record["result"],
                rule=op,
                action=action if isinstance(action, dict) else None,
                conditions=report.get("conditions", ()),
                cost_before=cost,
                cost_after=record.get("cost"),
            )
        )
        cost = record.get("cost")
        previous = record["result"]
    if not steps:
        steps = [
            rewrite_step(
                expression,
                report["value"],
                rule="Search finished without a recorded move",
                conditions=report.get("conditions", ()),
            )
        ]
    return _sequence(steps, "strategy", view=options.pop("view", "timeline"), **options)


def diagram_source(figure, graph=0, *, spaces=None, heads=None):
    """Restore exact source from a portable diagram, preserving typed slots/binders."""
    config = figure.spec.to_dict()["algebra"]
    return _restore_source(
        config["graphs"][graph]["source"], spaces=spaces, heads=heads
    )


def recheck_diagram(figure):
    """Re-run recorded checks in Python. This is never performed by the browser."""
    from ..tensor import check_certificate

    c = figure.spec.to_dict()["algebra"]
    sources = {g["id"]: _restore_source(g["source"]) for g in c["graphs"]}
    out = []
    for step in c["steps"]:
        evidence = step["evidence"]
        if not evidence:
            out.append(None)
            continue
        if evidence["format"] == "native-action/1":

            def decode(v):
                if isinstance(v, dict) and set(v) == {"native_expression"}:
                    return _unexpr(v["native_expression"])
                if isinstance(v, dict):
                    return {k: decode(x) for k, x in v.items()}
                if isinstance(v, list):
                    return [decode(x) for x in v]
                return v

            out.append(
                api.digest(
                    api.apply_action(
                        sources[step["before"]], decode(evidence["action"])
                    )
                )
                == api.digest(sources[step["after"]])
            )
        else:
            combined = _tensor_unpack(evidence["package"])
            n = evidence["before_count"]
            m = evidence["after_count"]
            before = TensorExpr._make(combined.terms[:n], combined.free)
            after = TensorExpr._make(combined.terms[n : n + m], combined.free)

            def tuples(value):
                return (
                    tuple(tuples(x) for x in value)
                    if isinstance(value, list)
                    else value
                )

            cert = [
                (
                    _unexpr(entry["coefficient"]),
                    combined.terms[n + m + i][1],
                    tuples(entry["descriptor"]),
                )
                for i, entry in enumerate(evidence["entries"])
            ]
            endpoints = (
                next(g["source"] for g in c["graphs"] if g["id"] == step["before"]),
                next(g["source"] for g in c["graphs"] if g["id"] == step["after"]),
            )
            same = all(
                _source(e)["payload_hash"] == source["payload_hash"]
                for e, source in zip((before, after), endpoints)
            )
            out.append(same and bool(check_certificate(before, after, cert)))
    return out


def validate_algebra_state(config, state):
    graphs = {g["id"]: g for g in config["graphs"]}
    if (
        not isinstance(state, dict)
        or set(state) != {"frame", "selected", "collapsed", "view"}
        or type(state["frame"]) is not int
        or not 0 <= state["frame"] < len(config["frames"])
        or state["view"] not in ("graph", "timeline")
    ):
        raise ValueError("invalid algebra view state")
    if not isinstance(state["collapsed"], dict) or len(state["collapsed"]) > 65:
        raise ValueError("invalid collapsed graph state")
    for gid, ids in state["collapsed"].items():
        if (
            gid not in graphs
            or not isinstance(ids, list)
            or len(ids) > 256
            or len(set(ids)) != len(ids)
            or set(ids) - {n["id"] for n in graphs[gid]["nodes"]}
        ):
            raise ValueError("invalid collapsed node identities")
    selected = state["selected"]
    if selected is not None and (
        not isinstance(selected, dict)
        or set(selected) != {"graph", "node"}
        or selected["graph"] not in graphs
        or selected["node"] not in {n["id"] for n in graphs[selected["graph"]]["nodes"]}
    ):
        raise ValueError("invalid selected graph node")
    if state["view"] == "timeline" and not config["steps"]:
        raise ValueError("timeline requires recorded steps")


def _bounded(value, depth=0):
    if depth > 16:
        raise ValueError("diagram metadata nesting exceeds 16")
    if value is None or isinstance(value, bool):
        return
    if isinstance(value, str):
        _text(value, 262144)
        return
    if type(value) in (int, float):
        _finite(value)
        return
    if isinstance(value, list):
        if len(value) > 8192:
            raise ValueError("diagram array too long")
        for item in value:
            _bounded(item, depth + 1)
        return
    if isinstance(value, dict):
        if len(value) > 512:
            raise ValueError("diagram object too large")
        for k, v in value.items():
            _text(k, 128)
            _bounded(v, depth + 1)
        return
    raise ValueError("unsupported diagram metadata")


def _check_source(source):
    s = source
    if (
        not isinstance(s, dict)
        or set(s)
        != {
            "format",
            "payload",
            "payload_hash",
            "expression_hash",
            "context_hash",
            "latex",
        }
        or s["format"] not in ("wolfsymb-cbor/1", "wolfsymb-tensor/1")
    ):
        raise ValueError("invalid diagram source")
    for k in ("payload_hash", "expression_hash", "context_hash"):
        _text(s[k], 128)
    _text(s["latex"], 16384)
    _text(s["payload"], 262144)
    if hashlib.sha256(s["payload"].encode()).hexdigest() != s["payload_hash"]:
        raise ValueError("diagram source checksum mismatch")
    if s["format"] == "wolfsymb-cbor/1":
        base64.b64decode(s["payload"], validate=True)
    else:
        data = json.loads(s["payload"])
        _bounded(data)
        if (
            data.get("version") != 1
            or not 0 <= len(data["spaces"]) <= 32
            or not 0 <= len(data["heads"]) <= 64
            or len(data["terms"]) > 128
        ):
            raise ValueError("invalid tensor source")
        spaces = {s["id"]: s for s in data["spaces"]}
        heads = {h["id"]: h for h in data["heads"]}
        if len(spaces) != len(data["spaces"]) or len(heads) != len(data["heads"]):
            raise ValueError("duplicate tensor declarations")
        for key, space_record in spaces.items():
            _text(key, 128)
            _text(space_record["name"], 256)
            if (
                space_record["parent"] is not None
                and space_record["parent"] not in spaces
            ):
                raise ValueError("invalid parent space")
            seen = {key}
            parent = space_record["parent"]
            while parent is not None:
                if parent in seen:
                    raise ValueError("cyclic tensor spaces")
                seen.add(parent)
                parent = spaces[parent]["parent"]
            if any(
                space_record[k] is not None and space_record[k] not in heads
                for k in ("metric", "delta", "curvature")
            ):
                raise ValueError("invalid space head")
        for h in heads.values():
            n = len(h["slots"])
            if (
                n > 16
                or any(s not in spaces for s in h["slots"])
                or len(h["symmetries"]) > 128
                or len(h["identities"]) > 64
            ):
                raise ValueError("invalid tensor slots/symmetries")
            for p, sign in h["symmetries"]:
                if sorted(p) != list(range(n)) or sign not in (-1, 0, 1):
                    raise ValueError("invalid slot permutation")
            for identity in h["identities"]:
                if len(identity) > 64:
                    raise ValueError("identity too large")
                for coefficient, p in identity:
                    if (
                        sorted(p) != list(range(n))
                        or len(coefficient) != 2
                        or any(len(v) > 1024 for v in coefficient)
                        or int(coefficient[1]) == 0
                    ):
                        raise ValueError("invalid tensor identity")
                    int(coefficient[0])
                    int(coefficient[1])
            if "derivative" in h:
                d = h["derivative"]
                if (
                    d["parent"] not in heads
                    or d["base"] not in heads
                    or d["space"] not in spaces
                    or type(d["order"]) is not int
                    or not 1 <= d["order"] <= 16
                ):
                    raise ValueError("invalid derivative source")

        def index(i):
            _text(i["name"], 256)
            if i["space"] not in spaces or type(i["up"]) is not bool:
                raise ValueError("invalid typed index")

        for i in data["free"]:
            index(i)
        for t in data["terms"]:
            _text(t["coefficient"], 262144)
            if len(t["factors"]) > 64:
                raise ValueError("too many tensor factors")
            for f in t["factors"]:
                if f["head"] not in heads or len(f["indices"]) != len(
                    heads[f["head"]]["slots"]
                ):
                    raise ValueError("factor slot mismatch")
                for i in f["indices"]:
                    index(i)


def validate_algebra(spec):
    c = spec["algebra"]
    if (
        spec["schema"] != "wolfsymb.visual/2"
        or spec.get("complex_analysis")
        or spec.get("three")
        or spec["layers"]
        or spec["width"] < 640
        or spec["height"] < 420
    ):
        raise ValueError(
            "algebra diagrams require an independent v2 figure of at least 640×420"
        )
    if (
        not isinstance(c, dict)
        or set(c)
        != {"version", "kind", "graphs", "frames", "steps", "initial", "trust"}
        or type(c["version"]) is not int
        or c["version"] != 1
        or c["kind"] not in ("expression", "tensor", "rewrite", "proof", "strategy")
        or not 1 <= len(c["graphs"]) <= 65
        or not 1 <= len(c["frames"]) <= 65
        or len(c["steps"]) > 64
    ):
        raise ValueError("invalid algebra diagram config")
    _bounded(c)
    _text(c["trust"], 4096)
    graphs = {g["id"]: g for g in c["graphs"]}
    if (
        len(graphs) != len(c["graphs"])
        or sum(len(g["nodes"]) for g in graphs.values()) > 2048
        or sum(len(g["edges"]) for g in graphs.values()) > 8192
    ):
        raise ValueError("diagram identity/node/edge budget exceeded")
    for gid, g in graphs.items():
        if gid in ("__proto__", "constructor", "prototype"):
            raise ValueError("reserved graph identity")
        _text(gid, 128)
        _check_source(g["source"])
        if (
            g["kind"] not in ("expression", "tensor")
            or not 1 <= len(g["nodes"]) <= 256
            or len(g["edges"]) > 1024
        ):
            raise ValueError("invalid graph")
        if not isinstance(g["summary"], dict):
            raise TypeError("invalid graph summary")
        nodes = {n["id"]: n for n in g["nodes"]}
        if (
            len(nodes) != len(g["nodes"])
            or not g["roots"]
            or set(g["roots"]) - nodes.keys()
        ):
            raise ValueError("invalid root/node identities")
        ports = {}
        for nid, n in nodes.items():
            if not isinstance(n["metadata"], dict):
                raise TypeError("invalid node metadata")
            if "formula" in n["metadata"]:
                _text(n["metadata"]["formula"], 16384)
            if g["kind"] == "tensor" and (
                type(n["metadata"].get("term")) is not int
                or not 0 <= n["metadata"]["term"] <= 15
                or type(n["metadata"].get("factor")) is not int
                or not -1 <= n["metadata"]["factor"] <= 63
            ):
                raise ValueError("invalid tensor layout identity")
            _text(nid, 128)
            _text(n["kind"], 128)
            _text(n["label"], 4096)
            _text(n["latex"], 16384)
            if len(n["ports"]) > 16 or [p["slot"] for p in n["ports"]] != list(
                range(len(n["ports"]))
            ):
                raise ValueError("ports must preserve source slot order")
            ports[nid] = {p["id"]: p for p in n["ports"]}
            if len(ports[nid]) != len(n["ports"]):
                raise ValueError("duplicate port identity")
            for p in n["ports"]:
                for field in ("id", "index", "space", "space_label"):
                    _text(p[field], 256)
                if (
                    p["variance"] not in ("up", "down")
                    or p["binding"] is not None
                    and not isinstance(p["binding"], str)
                ):
                    raise ValueError("invalid typed port")
        seen = set()
        adj = {nid: [] for nid in nodes}
        for e in g["edges"]:
            if (
                e["id"] in seen
                or e["source"] not in nodes
                or e["target"] not in nodes
                or e["kind"] not in ("argument", "contraction", "free")
            ):
                raise ValueError("invalid graph edge")
            seen.add(e["id"])
            for end in ("source", "target"):
                if (
                    e[end + "_port"] is not None
                    and e[end + "_port"] not in ports[e[end]]
                ):
                    raise ValueError("edge port missing")
            if e["kind"] == "argument":
                if type(e["slot"]) is not int or not 0 <= e["slot"] <= 255:
                    raise ValueError("invalid argument slot")
                adj[e["source"]].append(e["target"])
            elif e["kind"] == "contraction":
                a = ports[e["source"]][e["source_port"]]
                b = ports[e["target"]][e["target_port"]]
                if (
                    not e["binding"]
                    or a["binding"] != e["binding"]
                    or b["binding"] != e["binding"]
                    or a["variance"] == b["variance"]
                ):
                    raise ValueError("contraction binder/variance mismatch")
        active = set()
        done = set()

        def visit(n, depth=0, active=active, done=done, adj=adj):
            if n in active or depth > 48:
                raise ValueError("cyclic or excessively deep argument graph")
            if n in done:
                return
            active.add(n)
            for child in adj[n]:
                visit(child, depth + 1)
            active.remove(n)
            done.add(n)

        for n in nodes:
            visit(n)
    for i, step in enumerate(c["steps"]):
        if (
            step["id"] != f"step:{i}"
            or step["before"] not in graphs
            or step["after"] not in graphs
            or step["check"]["status"]
            not in ("checked", "replayed", "rejected", "unverified")
        ):
            raise ValueError("invalid proof step")
        if (
            step["check"]["status"] == "checked"
            and step["check"]["checker"] != "wolfsymb.tensor.check_certificate"
        ):
            raise ValueError("unsupported certificate checker claim")
        evidence = step["evidence"]
        if evidence is not None:
            if not isinstance(evidence, dict) or evidence.get("format") not in (
                "native-action/1",
                "tensor-identity-instances/1",
            ):
                raise ValueError("unsupported proof evidence")
            if evidence["format"] == "tensor-identity-instances/1":
                payload = canonical(evidence["package"])
                _check_source(
                    {
                        "format": "wolfsymb-tensor/1",
                        "payload": payload,
                        "payload_hash": hashlib.sha256(payload.encode()).hexdigest(),
                        "expression_hash": "witness",
                        "context_hash": "tensor",
                        "latex": "",
                    }
                )
                count = evidence["before_count"]
                after = evidence["after_count"]
                if (
                    type(count) is not int
                    or type(after) is not int
                    or not 0 <= count <= 16
                    or not 0 <= after <= 16
                    or len(evidence["entries"]) > 64
                    or count + after + len(evidence["entries"])
                    != len(evidence["package"]["terms"])
                ):
                    raise ValueError("invalid certificate term ranges")
            elif not isinstance(evidence.get("action"), dict):
                raise ValueError("invalid native action evidence")
        for cost in (step["cost_before"], step["cost_after"]):
            if cost is not None:
                _finite(cost)
        _text(step["rule"], 256)
        if step["elapsed_ms"] is not None:
            _finite(step["elapsed_ms"])
            if step["elapsed_ms"] < 0:
                raise ValueError("invalid elapsed time")
    ids = set()
    for f in c["frames"]:
        if (
            f["id"] in ids
            or not 1 <= len(f["graphs"]) <= 2
            or any(g not in graphs for g in f["graphs"])
            or f["step"] is not None
            and (type(f["step"]) is not int or not 0 <= f["step"] < len(c["steps"]))
        ):
            raise ValueError("invalid diagram frame")
        ids.add(f["id"])
        _text(f["label"], 256)
    validate_algebra_state(c, c["initial"])
