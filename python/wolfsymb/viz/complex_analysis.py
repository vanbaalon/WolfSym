"""Portable complex path laboratories and core-seeded iterated integrals."""

from __future__ import annotations

import json
import math
from dataclasses import dataclass

from .. import api
from .._core import Expr
from .program import compile_program, validate_program
from .scientific import _figure
from .spec import VisualSpec, _finite, _text, canonical

_OPS = {
    "number",
    "input",
    "add",
    "mul",
    "pow",
    "log",
    "exp",
    "sin",
    "cos",
    "tan",
    "sinh",
    "cosh",
    "tanh",
}


def _z(value):
    if isinstance(value, bool):
        raise TypeError("a complex coordinate cannot be Boolean")
    if isinstance(value, (list, tuple)) and len(value) == 2:
        result = list(value)
    else:
        value = complex(value)
        result = [value.real, value.imag]
    _pair(result)
    return result


def _pair(v):
    if not isinstance(v, list) or len(v) != 2:
        raise ValueError("expected [real, imaginary]")
    for n in v:
        _finite(n)
        if abs(n) > 1e6:
            raise ValueError("complex coordinates exceed 1e6")


def branch_nodes(program):
    return [
        i
        for i, n in enumerate(program["instructions"])
        if n["op"] == "log"
        or n["op"] == "pow"
        and not (
            (e := program["instructions"][n["args"][1]])["op"] == "number"
            and e["value"][1] == 0
            and float(e["value"][0]).is_integer()
        )
    ]


@dataclass(frozen=True)
class ContinuationAdapter:
    """A bounded declarative differential system, never a Python callback."""

    _json: str

    def to_dict(self):
        return json.loads(self._json)


def gpl_continuation(letters, *, base=0.25 + 0.1j, digits=30):
    """Seed G(a1,...,an; z) and every suffix with the existing core ball evaluator.

    The exported browser integrates dG(a,w;z)/dz = G(w;z)/(z-a).
    Seeds are rounded to float64; continued values are numerical estimates.
    """
    from .. import polylog

    letters = [_z(a) for a in letters]
    base = _z(base)
    if not 1 <= len(letters) <= 6 or type(digits) is not int or not 16 <= digits <= 100:
        raise ValueError("GPL needs 1–6 letters and 16–100 seed digits")
    if any(math.dist(base, a) < 1e-5 for a in letters):
        raise ValueError("the seed must avoid every GPL letter")
    word = [complex(*a) for a in letters]
    seeds = polylog.G_batch(
        [word[i:] for i in range(len(word))],
        complex(*base),
        digits=digits,
        output="complex",
    )
    z = api.symbol("z")
    expression = api.mpl(
        z,
        *[
            api.rational(*float(a[0]).as_integer_ratio())
            + api.I * api.rational(*float(a[1]).as_integer_ratio())
            for a in letters
        ],
    )
    adapter = {
        "kind": "gpl",
        "letters": letters,
        "base": base,
        "initial": [_z(v) for v in seeds],
        "factor": 1,
        "label": api.latex(expression),
        "source": {
            "expression": api.to_text(expression, "core"),
            "expression_hash": api.digest(expression),
            "context_hash": expression.context.id,
        },
        "seed": {
            "backend": "wolfsymb.polylog.G_batch/arb",
            "digits": digits,
            "branch": "core straight-segment convention, upper side on cuts",
            "rounding": "core balls rounded to complex float64; no enclosure retained",
        },
    }
    return ContinuationAdapter(canonical(adapter))


def hpl_continuation(word, *, base=0.25 + 0.1j, digits=30):
    """HPL a-notation (-1,0,1), using H(w)=(-1)^count(1) G(w)."""
    word = list(word)
    if not word or any(type(a) is not int or a not in (-1, 0, 1) for a in word):
        raise ValueError("HPL adapters require a-notation letters -1, 0, 1")
    data = gpl_continuation(word, base=base, digits=digits).to_dict()
    data["factor"] = (-1) ** word.count(1)
    expression = api.hpl(api.symbol("z"), *word)
    data["label"] = api.latex(expression)
    data["source"] = {
        "expression": api.to_text(expression, "core"),
        "expression_hash": api.digest(expression),
        "context_hash": expression.context.id,
    }
    return ContinuationAdapter(canonical(data))


def complex_lab(
    expression,
    *,
    variable=None,
    path=None,
    closed=True,
    sheet=0,
    cut_angle=-math.pi,
    cursor=1,
    parameters=None,
    scan=None,
    xrange=(-2.4, 2.4),
    yrange=(-2.4, 2.4),
    width=1100,
    height=650,
    title="",
    theme="paper",
    resolution=80,
    scan_resolution=12,
    riemann=False,
    height_component="im",
    sheet_count=3,
):
    """An offline laboratory with draggable paths, linked values and sheet state.

    Native log/power DAGs are lifted along the path. Inverse trig, nonholomorphic
    heads and arbitrary callbacks are rejected. GPL/HPL adapters have a fixed
    seed anchor and integrate the existing differential identities locally.
    ``riemann=True`` opens an optional orbitable sheet view. ``height_component``
    is "im", "re" or "abs"; ``sheet_count`` bounds the visible native sheets
    to 1–5. GPL/HPL views are explicitly local quadratic continuation ribbons.
    """
    from . import Figure

    parameters = parameters or {}
    if isinstance(expression, ContinuationAdapter):
        function = expression.to_dict()
        if parameters:
            raise ValueError(
                "GPL letters and core seeds are fixed; regenerate the adapter to change them"
            )
        variable = api.symbol("z")
        branches = []
    else:
        if not isinstance(expression, Expr):
            raise TypeError("supply a native expression or ContinuationAdapter")
        candidates = [v for v in api.free_symbols(expression) if v not in parameters]
        if variable is None:
            variable = candidates[0] if len(candidates) == 1 else None
        if variable is None:
            raise ValueError("declare one native complex variable")
        nodes = {}
        program = compile_program(
            [expression], [variable], parameters, complex=True, _node_map=nodes
        )
        function = {
            "kind": "native",
            "program": program,
            "label": api.latex(expression),
        }
        branches = branch_nodes(program)
        inverse = {index: expr for expr, index in nodes.items()}
        function["branches"] = [
            {
                "node": index,
                "latex": api.latex(inverse[index]),
                "expression_hash": api.digest(inverse[index]),
            }
            for index in branches
        ]
    if type(sheet) is not int or abs(sheet) > 16 or (not branches and sheet != 0):
        raise ValueError("invalid starting sheet for this function")
    if function["kind"] == "gpl" and cut_angle != -math.pi:
        raise ValueError(
            "GPL continuation uses the core seed convention and explicit path, not a rotatable principal cut"
        )
    if path is None:
        path = [
            complex(math.cos(2 * math.pi * i / 16), math.sin(2 * math.pi * i / 16))
            for i in range(16)
        ]
        if function["kind"] == "gpl":
            raise ValueError(
                "provide a GPL/HPL path beginning at the adapter's seed base"
            )
    state = {
        "path": [_z(p) for p in path],
        "closed": closed,
        "sheets": [sheet] * len(branches),
        "cut_angle": cut_angle,
        "cursor": cursor,
        "scan": (not branches and function["kind"] == "native")
        if scan is None
        else scan,
    }
    if (
        type(riemann) is not bool
        or height_component not in ("re", "im", "abs")
        or type(sheet_count) is not int
        or not 1 <= sheet_count <= 5
    ):
        raise ValueError("invalid Riemann view options")
    if riemann or height_component != "im" or sheet_count != 3:
        from .three import camera3d

        state["riemann"] = {
            "enabled": riemann,
            "component": height_component,
            "sheets": sheet_count,
            "camera": camera3d(zoom=1.35),
        }
    placeholder = {
        "kind": "series",
        "mode": "line",
        "label": "",
        "color": "#3067c9",
        "width": 2,
        "data": [],
        "ids": [],
        "marker_size": 4,
        "baseline": 0,
        "fill": "#ffffff",
        "errors": {},
    }
    spec = _figure(
        [placeholder],
        xrange,
        yrange,
        variables=[variable],
        parameters=parameters,
        width=width,
        height=height,
        title=title or function["label"],
        xlabel=r"\Re z",
        ylabel=r"\Im z",
        theme=theme,
    ).spec.to_dict()
    spec["complex_analysis"] = {
        "version": 1,
        "function": function,
        "initial": state,
        "resolution": resolution,
        "scan_resolution": scan_resolution,
        "clearance": 1e-5,
        "tolerance": 1e-7,
        "max_steps": 4096,
    }
    spec["provenance"].update(
        compiler="wolfsymb-complex/0.7",
        trust="numerical-path-continuation; not certified",
    )
    return Figure(VisualSpec.from_dict(spec))


def validate_complex_state(config, state):
    if not isinstance(state, dict) or set(state) - {"riemann"} != {
        "path",
        "closed",
        "sheets",
        "cut_angle",
        "cursor",
        "scan",
    }:
        raise ValueError("invalid complex laboratory state")
    if "riemann" in state:
        r = state["riemann"]
        if (
            not isinstance(r, dict)
            or set(r) != {"enabled", "component", "sheets", "camera"}
            or type(r["enabled"]) is not bool
            or r["component"] not in ("re", "im", "abs")
            or type(r["sheets"]) is not int
            or not 1 <= r["sheets"] <= 5
        ):
            raise ValueError("invalid Riemann view state")
        from .three import _camera

        if not isinstance(r["camera"], dict) or set(r["camera"]) != {
            "projection",
            "position",
            "target",
            "up",
            "zoom",
            "fov",
        }:
            raise ValueError("invalid Riemann camera")
        _camera(r["camera"])
    if not isinstance(state["path"], list) or not 2 <= len(state["path"]) <= 32:
        raise ValueError("complex paths need 2–32 control points")
    for p in state["path"]:
        _pair(p)
    f = config["function"]
    n = len(branch_nodes(f["program"])) if f["kind"] == "native" else 0
    if (
        not isinstance(state["sheets"], list)
        or len(state["sheets"]) != n
        or any(type(k) is not int or abs(k) > 16 for k in state["sheets"])
    ):
        raise ValueError("invalid starting sheets")
    for k in ["cut_angle", "cursor"]:
        _finite(state[k])
    if not -math.pi <= state["cut_angle"] <= math.pi or not 0 <= state["cursor"] <= 1:
        raise ValueError("invalid cut angle or path position")
    if type(state["closed"]) is not bool or type(state["scan"]) is not bool:
        raise ValueError("invalid path flags")
    if f["kind"] == "gpl" and (
        state["path"][0] != f["base"]
        or state["sheets"]
        or state["scan"]
        or state["cut_angle"] != -math.pi
    ):
        raise ValueError(
            "GPL paths must retain their fixed core seed; scanning is native-only"
        )


def validate_complex(spec):
    c = spec["complex_analysis"]
    if (
        spec["schema"] != "wolfsymb.visual/4"
        or not isinstance(c, dict)
        or type(c.get("version")) is not int
        or c.get("version") != 1
    ):
        raise ValueError(
            "complex laboratories require VisualSpec v4 and extension version 1"
        )
    if len(canonical(spec).encode()) > 1_000_000:
        raise ValueError("complex laboratory exceeds 1 MB")
    for key, lo, hi in [
        ("resolution", 32, 128),
        ("scan_resolution", 6, 24),
        ("max_steps", 128, 4096),
    ]:
        if type(c[key]) is not int or not lo <= c[key] <= hi:
            raise ValueError("invalid complex laboratory budget")
    for key, lo, hi in [("clearance", 1e-8, 1e-2), ("tolerance", 1e-10, 1e-3)]:
        _finite(c[key])
        if not lo <= c[key] <= hi:
            raise ValueError("invalid continuation tolerance")
    if (
        spec["width"] < 760
        or spec["height"] < 600
        or any(spec["scales"][axis]["type"] != "linear" for axis in ["x", "y"])
    ):
        raise ValueError(
            "complex laboratories need linear axes and at least 760×600 pixels"
        )
    f = c["function"]
    _text(f["label"])
    if f["kind"] == "native":
        p = f["program"]
        validate_program(p, [v["id"] for v in spec["inputs"][1:]])
        records = f.get("branches")
        if (
            not isinstance(records, list)
            or any(not isinstance(b, dict) for b in records)
            or [b.get("node") for b in records] != branch_nodes(p)
        ):
            raise ValueError("branch identities must match the compiled DAG")
        for record in records:
            _text(record["latex"])
            _text(record["expression_hash"])
        if (
            p["dtype"] != "complex"
            or len(p["variables"]) != 1
            or len(p["outputs"]) != 1
            or len(p["instructions"]) > 128
            or any(n["op"] not in _OPS for n in p["instructions"])
            or len(branch_nodes(p)) > 16
        ):
            raise ValueError(
                "continuation supports bounded holomorphic arithmetic, log and powers; inverse/nonholomorphic heads are unsupported"
            )
    elif f["kind"] == "gpl":
        if (
            not isinstance(f["letters"], list)
            or not 1 <= len(f["letters"]) <= 6
            or not isinstance(f["initial"], list)
            or len(f["letters"]) != len(f["initial"])
            or type(f["factor"]) is not int
            or f["factor"] not in (-1, 1)
        ):
            raise ValueError("invalid GPL differential system")
        for z in [f["base"], *f["letters"], *f["initial"]]:
            _pair(z)
        if any(math.dist(f["base"], a) < c["clearance"] for a in f["letters"]):
            raise ValueError("GPL seed is at a singularity")
        for key in ["expression", "expression_hash", "context_hash"]:
            _text(f["source"][key])
        for key in ["backend", "branch", "rounding"]:
            _text(f["seed"][key])
        if type(f["seed"]["digits"]) is not int or not 16 <= f["seed"]["digits"] <= 100:
            raise ValueError("invalid seed precision")
    else:
        raise ValueError("unsupported continuation adapter")
    validate_complex_state(c, c["initial"])
    for entry in spec.get("interaction_history", {}).get("entries", []):
        validate_complex_state(c, entry["state"].get("complex"))
