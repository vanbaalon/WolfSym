"""Prepared numeric services from the core, with scoped trust and cancellation."""

from __future__ import annotations

import base64
import math
import time
from collections import Counter

from .. import api


def _source(expression, variable):
    if (
        not isinstance(expression, api.Expr)
        or not isinstance(variable, api.Expr)
        or not variable.is_symbol()
        or expression.context != variable.context
    ):
        raise ValueError("expected a native expression and variable in one context")
    if set(api.free_symbols(expression)) - {variable}:
        raise ValueError("substitute fixed parameters before preparing core samples")
    return {
        "format": "wolfsymb-cbor/1",
        "expression": base64.b64encode(api.serialize(expression)).decode(),
        "expression_hash": api.digest(expression),
        "context_hash": expression.context.id,
        "variable_hash": api.digest(variable),
        "variable": base64.b64encode(api.serialize(variable)).decode(),
        "latex": api.latex(expression),
    }


def _setup(expression, axis, count, maximum, time_limit):
    from . import _coordinate

    if not isinstance(axis, (tuple, list)) or len(axis) != 3:
        raise ValueError("supply (native_variable, lower, upper)")
    x, lo, hi = axis
    source = _source(expression, x)
    lo, hi = _coordinate(lo), _coordinate(hi)
    if hi <= lo or hi - lo < max(1, abs(lo), abs(hi)) * 1e-14:
        raise ValueError("invalid numeric service range")
    if type(count) is not int or not 2 <= count <= maximum:
        raise ValueError(f"count must be an integer in [2,{maximum}]")
    if time_limit is not None and (
        not isinstance(time_limit, (float, int))
        or not math.isfinite(time_limit)
        or not 0 < time_limit <= 300
    ):
        raise ValueError("time_limit must be in (0,300] seconds")
    return (
        x,
        lo,
        hi,
        source,
        time.monotonic() + (time_limit if time_limit is not None else 300),
    )


def sample_plot(
    expression,
    axis,
    *,
    samples=257,
    backend="arb",
    digits=30,
    component="re",
    time_limit=None,
    cancel=None,
    **options,
):
    """Sample a native core expression (including special functions) into an offline plot.

    arb records certified point balls where supplied by core. compiled uses the
    existing C backend and records float64 estimates. Neither certifies between
    points. cancel is a local callable checked between bounded chunks, never saved.
    """
    from .scientific import list_line

    x, lo, hi, source, deadline = _setup(expression, axis, samples, 2048, time_limit)
    if (
        backend not in ("arb", "compiled")
        or component not in ("re", "im", "abs")
        or type(digits) is not int
        or not 10 <= digits <= 200
    ):
        raise ValueError("unsupported backend, component or digits")
    points = [[lo + (hi - lo) * i / (samples - 1)] for i in range(samples)]
    records = [
        {"status": "cancelled", "certified": False, "radius": None} for _ in points
    ]
    data = [None] * samples
    fn = None
    if backend == "compiled":
        from ..codegen import compile

        fn = compile([expression], [x], complex=True)
    for start in range(0, samples, 32):
        remaining = deadline - time.monotonic()
        if remaining <= 0 or cancel is not None and cancel():
            break
        block = points[start : start + 32]
        batch = (
            api.evaluate_batch(
                [expression], [x], block, digits=digits, time_limit=remaining
            )
            if backend == "arb"
            else None
        )
        values, statuses = fn(block, status=True) if fn else (None, None)
        for i, point in enumerate(block):
            index = start + i
            if batch:
                status = batch.status_name(i, 0)
                ball = batch.ball(i, 0)
                z = complex(ball)
                record = {
                    "status": status,
                    "certified": bool(ball.certified) if status == "finite" else False,
                    "radius": ball.radius if math.isfinite(ball.radius) else None,
                    "real": ball.real,
                    "imag": ball.imag,
                    "message": batch.message(i, 0),
                }
            else:
                z = complex(values[i, 0])
                status = api.BATCH_STATUS[int(statuses[i, 0])]
                record = {"status": status, "certified": False, "radius": None}
            records[index] = record
            value = {"re": z.real, "im": z.imag, "abs": abs(z)}[component]
            if status == "finite" and math.isfinite(value) and abs(value) <= 1e100:
                data[index] = [point[0], value]
    metadata = options.pop("metadata", {})
    if "numeric_service" in metadata:
        raise ValueError("numeric_service metadata is reserved")
    metadata = {
        **metadata,
        "numeric_service": {
            "version": 1,
            "kind": "point-samples",
            "backend": backend,
            "scope": "individual fixed input points; no between-point enclosure",
            "source": source,
            "component": component,
            "digits": digits if backend == "arb" else None,
            "points": [p[0] for p in points],
            "records": records,
            "counts": dict(Counter(r["status"] for r in records)),
        },
    }
    return list_line(
        data,
        xrange=(lo, hi),
        label=options.pop("label", api.latex(expression)),
        metadata=metadata,
        **options,
    )


def enclosure_plot(
    expression, axis, *, cells=32, prec=80, time_limit=None, cancel=None, **options
):
    """Certified real enclosures on fixed boxes using core evaluate_box.

    Only certified, finite, real boxes are drawn. Unknown/unsupported/unresolved
    boxes remain explicit records. Bounds concern function values, not topology.
    """
    from . import graphics, rectangle, text

    x, lo, hi, source, deadline = _setup(expression, axis, cells, 128, time_limit)
    if type(prec) is not int or not 32 <= prec <= 512:
        raise ValueError("prec must be in [32,512] bits")
    edges = [lo + (hi - lo) * i / cells for i in range(cells + 1)]
    records = [
        {
            "input": [edges[i], edges[i + 1]],
            "status": "unresolved",
            "bounds": None,
            "message": "not evaluated",
        }
        for i in range(cells)
    ]
    for start in range(0, cells, 16):
        remaining = deadline - time.monotonic()
        if remaining <= 0 or cancel is not None and cancel():
            break
        result = api.evaluate_box(
            [expression],
            [x],
            [[[edges[i], edges[i + 1]]] for i in range(start, min(cells, start + 16))],
            prec=prec,
            time_limit=remaining,
        )
        for k in range(result.shape[0]):
            status = result.status_name(k, 0)
            bounds = result.bounds(k, 0)
            real = len(bounds) == 2 and all(
                isinstance(v, (int, float)) and math.isfinite(v) and abs(v) <= 1e100
                for v in bounds
            )
            records[start + k].update(
                status=status,
                bounds=list(bounds) if real and status == "certified" else None,
                message=result.message(k, 0),
                dependency=bool(result.dependency[0]),
            )
            if status == "certified" and not real:
                records[start + k]["message"] = (
                    "certified complex enclosure is not drawn in a real plot"
                )
    nodes, limits = [], []
    for i, r in enumerate(records):
        if r["bounds"] is not None:
            a, b = r["bounds"]
            if a == b:
                from . import line

                nodes.append(
                    line([(edges[i], a), (edges[i + 1], b)], stroke="#168574", width=2)
                )
            else:
                nodes.append(
                    rectangle(
                        (edges[i], a),
                        (edges[i + 1], b),
                        stroke="#168574",
                        fill="#c1e8de",
                        opacity=0.65,
                    )
                )
            limits.extend([a, b])
    if not nodes:
        nodes.append(
            text(
                r"\text{No drawable certified real boxes}",
                ((lo + hi) / 2, 0),
                fill="#b94d31",
            )
        )
    low, high = min(limits, default=-1), max(limits, default=1)
    pad = max((high - low) * 0.07, 1e-8)
    figure = graphics(
        nodes,
        x=(lo, hi),
        y=options.pop("yrange", (low - pad, high + pad)),
        xlabel=api.latex(x),
        **options,
    )
    s = figure.spec.to_dict()
    s["data_context"] = {
        "numeric_service": {
            "version": 1,
            "kind": "box-enclosures",
            "backend": "arb",
            "source": source,
            "precision_bits": prec,
            "scope": "retained fixed input boxes; real function-value bounds, not topology",
            "records": records,
            "counts": dict(Counter(r["status"] for r in records)),
        }
    }
    from . import Figure, VisualSpec

    return Figure(VisualSpec.from_dict(s))


def recheck_enclosures(figure, *, prec=128):
    """Re-evaluate retained boxes; return statuses and containment of new bounds."""
    record = figure.spec.to_dict()["data_context"]["numeric_service"]
    if record["kind"] != "box-enclosures":
        raise ValueError("expected a prepared enclosure figure")
    if type(prec) is not int or not 32 <= prec <= 512:
        raise ValueError("prec must be in [32,512] bits")
    if (
        not isinstance(record.get("records"), list)
        or not 1 <= len(record["records"]) <= 128
    ):
        raise ValueError("at most 128 retained boxes may be rechecked")
    for box in record["records"]:
        axis = box.get("input")
        if (
            not isinstance(axis, list)
            or len(axis) != 2
            or any(
                type(v) not in (int, float) or not math.isfinite(v) or abs(v) > 1e100
                for v in axis
            )
            or axis[0] >= axis[1]
        ):
            raise ValueError("invalid retained box")
    source = record["source"]
    expression = api.deserialize(base64.b64decode(source["expression"]))
    x = api.deserialize(base64.b64decode(source["variable"]))
    if (
        api.digest(expression) != source["expression_hash"]
        or expression.context.id != source["context_hash"]
        or api.digest(x) != source["variable_hash"]
    ):
        raise ValueError("native source hash mismatch")
    result = api.evaluate_box(
        [expression],
        [x],
        [[r["input"]] for r in record["records"]],
        prec=prec,
        time_limit=30,
    )
    out = []
    for i, r in enumerate(record["records"]):
        new = result.bounds(i, 0)
        contained = (
            r["bounds"] is not None
            and result.status_name(i, 0) == "certified"
            and all(isinstance(v, (int, float)) for v in new)
            and r["bounds"][0] <= new[0] <= new[1] <= r["bounds"][1]
        )
        out.append({"status": result.status_name(i, 0), "contained": contained})
    return out
