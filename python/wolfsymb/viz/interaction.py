"""Portable local interaction declarations, without callbacks or kernel handles."""

from dataclasses import dataclass
from .. import api
from . import Slider, _coordinate
from .spec import _finite, _text, canonical


@dataclass(frozen=True)
class Selector(Slider):
    choices: tuple

    def __post_init__(self):
        super().__post_init__()
        _choices(self.choices, self.minimum, self.maximum, self.value)


def _choices(choices, minimum, maximum, value):
    if not isinstance(choices, (list, tuple)) or not 2 <= len(choices) <= 64:
        raise ValueError("selector requires 2–64 choices")
    seen = set()
    for c in choices:
        _finite(c["value"])
        _text(c["label"], 256)
        if c["value"] in seen or not minimum <= c["value"] <= maximum:
            raise ValueError("invalid or duplicate selector choice")
        seen.add(c["value"])
    if value not in seen:
        raise ValueError("selector value must be a declared choice")


def selector(values, *, labels=None, value=None):
    """A finite numeric selector, with optional human-readable choice labels."""
    values = [_coordinate(v) for v in values]
    if not 2 <= len(values) <= 64 or labels is not None and len(labels) != len(values):
        raise ValueError("selector requires 2–64 values and matching labels")
    choices = tuple(
        {"value": n, "label": str(n) if labels is None else str(labels[i])}
        for i, n in enumerate(values)
    )
    return Selector(
        min(values),
        max(values),
        values[0] if value is None else _coordinate(value),
        None,
        choices,
    )


@dataclass(frozen=True)
class Locator:
    x: object
    y: object
    name: str


def locator(x, y, *, name="Locator"):
    """Bind a draggable handle to two existing bounded native parameters."""
    return Locator(x, y, name)


def probe(x, y, *, name="Probe"):
    """Pin a data coordinate; recompute its values from the current local program."""
    return {"id": name, "x": _coordinate(x), "y": _coordinate(y)}


@dataclass(frozen=True)
class Animation:
    parameter: object
    seconds: float
    loop: bool


def animate(parameter, *, seconds=4, loop=True):
    """Declare a local parameter sweep. Playback starts on user request."""
    return Animation(parameter, _coordinate(seconds), loop)


def interact(figure, *, locators=(), probes=(), selection_group=None, animation=None):
    from . import Figure
    from .spec import VisualSpec

    s = figure.spec.to_dict()
    if s.get('three') and (locators or probes or selection_group is not None):raise ValueError('3D uses ray picking and 3D labels; 2D probes/locators need a 2D panel')
    if s["schema"] == "wolfsymb.visual/3":
        raise ValueError("configure interactions on leaf figures before composing them")
    c = dict(s.get("interaction", {}))
    if locators:
        c["locators"] = [
            {
                "id": f"locator:{i}",
                "label": l.name,
                "x": api.digest(l.x),
                "y": api.digest(l.y),
            }
            for i, l in enumerate(locators)
        ]
    if probes:
        c["probes"] = list(probes)
    if selection_group is not None:
        c["selection_group"] = selection_group
    if animation is not None:
        c["animation"] = {
            "input": api.digest(animation.parameter),
            "seconds": animation.seconds,
            "loop": animation.loop,
        }
    s["interaction"] = c
    return Figure(VisualSpec.from_dict(s))


def _state(v):
    if len(canonical(v)) > 4096:
        raise ValueError("interaction state exceeds 4 KB")
    if (
        not isinstance(v, dict)
        or "selection" not in v
        or not isinstance(v.get("probes"), list)
        or len(v["probes"]) > 16
    ):
        raise ValueError("invalid probe state")
    seen = set()
    for p in v["probes"]:
        _text(p["id"], 128)
        if not p["id"] or p["id"] in seen:
            raise ValueError("invalid probe identity")
        seen.add(p["id"])
        _finite(p["x"])
        _finite(p["y"])
    sel = v.get("selection")
    if sel is not None:
        _text(sel["group"], 128)
        if (
            not sel["group"]
            or not isinstance(sel["ids"], list)
            or len(sel["ids"]) > 256
            or len(set(sel["ids"])) != len(sel["ids"])
        ):
            raise ValueError("invalid selection")
        for id in sel["ids"]:
            _text(id, 256)
            if not id:
                raise ValueError("empty selection identity")


def _view(s, v):
    if s.get("algebra"):
        from .algebra import validate_algebra_state
        validate_algebra_state(s["algebra"],v.get("algebra"))
    if s.get('complex_analysis'):
        from .complex_analysis import validate_complex_state
        validate_complex_state(s['complex_analysis'], v.get('complex'))
    if (
        not isinstance(v, dict)
        or type(v.get("revision")) is not int
        or v["revision"] < 0
    ):
        raise ValueError("invalid history revision")
    from .composition import _range

    if (
        not isinstance(v, dict)
        or not _range(v["domain"])
        or v["yrange"] is not None
        and not _range(v["yrange"])
    ):
        raise ValueError("invalid history camera")
    for axis, r in [("x", v["domain"]), ("y", v["yrange"])]:
        if r and s.get("scales", {}).get(axis, {}).get("type") == "log" and r[0] <= 0:
            raise ValueError("invalid history log camera")
    if v.get("aspect", "auto") not in ("auto", "equal") or set(v["parameters"]) != {
        p["id"] for p in s["inputs"][1:]
    }:
        raise ValueError("invalid history parameters")
    for p in s["inputs"][1:]:
        n = v["parameters"][p["id"]]
        _finite(n)
        if (
            not p["min"] <= n <= p["max"]
            or p.get("fixed")
            and n != p["value"]
            or p.get("step") is not None
            and abs((n - p["min"]) / p["step"] - round((n - p["min"]) / p["step"]))
            > 1e-8
            or p.get("choices")
            and n not in [c["value"] for c in p["choices"]]
        ):
            raise ValueError("invalid history parameter")
    ids = {p["id"] for p in s["layers"] + s.get("plots", [])}
    if s.get('three'):
        from .three import _flatten,validate_three_view
        ids.update(p['id'] for p in _flatten(s['three']['nodes']))
        validate_three_view(s,v)
    if (
        not isinstance(v["hidden"], list)
        or len(set(v["hidden"])) != len(v["hidden"])
        or set(v["hidden"]) - ids
    ):
        raise ValueError("invalid history layers")
    if "interaction" in v:
        _state(v["interaction"])


def validate_interactions(s):
    for p in s["inputs"][1:]:
        if "choices" in p:
            _choices(p["choices"], p["min"], p["max"], p["value"])
    c = s.get("interaction", {})
    inputs = {p["id"]: p for p in s["inputs"][1:] if not p.get("fixed")}
    if "selection_group" in c:
        _text(c["selection_group"], 128)
        if not c["selection_group"]:
            raise ValueError("empty selection group")
    locators = c.get("locators", [])
    if (
        not isinstance(locators, list)
        or len(locators) > 8
        or len({l["id"] for l in locators}) != len(locators)
    ):
        raise ValueError("invalid locators")
    for l in locators:
        _text(l["id"], 128)
        _text(l["label"])
        if (
            not l["id"]
            or l["x"] not in inputs
            or l["y"] not in inputs
            or l["x"] == l["y"]
        ):
            raise ValueError("locator requires two distinct bounded parameters")
    if "probes" in c:
        _state({"selection": None, "probes": c["probes"]})
    if "animation" in c:
        a = c["animation"]
        _finite(a["seconds"])
        if (
            a["input"] not in inputs
            or not 0.1 <= a["seconds"] <= 3600
            or type(a["loop"]) is not bool
        ):
            raise ValueError("invalid animation")
    if "interaction_state" in s:
        _state(s["interaction_state"])
    if "interaction_history" in s:
        validate_history(s, s["interaction_history"])


def validate_history(s, j):
    if (
        not isinstance(j, dict)
        or j.get("version") != 1
        or not isinstance(j.get("entries"), list)
        or not 1 <= len(j["entries"]) <= 64
        or type(j.get("cursor")) is not int
        or not 0 <= j["cursor"] < len(j["entries"])
        or len(canonical(j)) > 131072
    ):
        raise ValueError("invalid or oversized interaction history")
    for e in j["entries"]:
        _text(e["label"], 128)
        if not e["label"]:
            raise ValueError("empty history label")
        v = e["state"]
        if s["schema"] == "wolfsymb.visual/3":
            if (
                not isinstance(v, dict)
                or type(v.get("revision")) is not int
                or v["revision"] < 0
                or set(v["panels"]) != {p["id"] for p in s["panels"]}
                or v["active"] not in v["panels"]
            ):
                raise ValueError("invalid document history")
            for p in s["panels"]:
                _view(p["figure"], v["panels"][p["id"]])
        else:
            _view(s, v)
