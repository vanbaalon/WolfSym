"""Interaction declarations and portable state survive offline export and composition."""

import copy
import json
import pytest
from wolfsymb import viz, symbols, sin

x, a, b = symbols("x a b")


def figure():
    return viz.explore(
        sin(a * x) + b,
        x=(-3, 3),
        parameters={
            a: viz.selector([0.5, 1, 2], labels=["Half", "One", "Two"], value=1),
            b: viz.slider(-2, 2, value=0),
        },
    ).interact(
        locators=[viz.locator(a, b)],
        probes=[viz.probe(1, 0)],
        animation=viz.animate(a),
        selection_group="rows",
    )


def test_controls_are_native_bounded_and_portable():
    f = figure()
    s = f.spec.to_dict()
    assert s["inputs"][1]["choices"][1] == {"value": 1, "label": "One"}
    assert s["interaction"]["locators"][0]["x"] == s["inputs"][1]["id"]
    assert viz.Figure.from_json(f.to_json()).to_json() == f.to_json()
    assert "worker-src blob:" in f.to_html()
    assert "<script src=" not in f.to_html()
    assert "data-probe-id" in f.to_svg()
    assert "data-locator-id" in f.to_svg()


@pytest.mark.parametrize(
    "kwargs",
    [
        {"values": [1]},
        {"values": [1, 1]},
        {"values": [1, 2], "value": 3},
        {"values": [1, float("nan")]},
        {"values": [1, 2], "labels": ["One"]},
    ],
)
def test_selector_rejects_invalid_choices(kwargs):
    with pytest.raises(ValueError):
        viz.selector(**kwargs)


@pytest.mark.parametrize(
    "edit",
    [
        lambda s: s["interaction"]["locators"][0].update(x="missing"),
        lambda s: s["interaction"]["animation"].update(input="missing"),
        lambda s: s["interaction"]["animation"].update(seconds=0),
        lambda s: s["interaction"]["probes"][0].update(x=float("inf")),
        lambda s: s["inputs"][1]["choices"].append({"value": 1, "label": "duplicate"}),
    ],
)
def test_import_validation_rejects_invalid_interactions(edit):
    s = figure().spec.to_dict()
    edit(s)
    with pytest.raises(ValueError):
        viz.VisualSpec.from_dict(s)


def test_shared_selectors_keep_choice_contract_in_grid():
    s = viz.grid([figure(), figure()]).spec.to_dict()
    assert len(s["bindings"]) == 2
    assert s["bindings"][0]["choices"][2]["value"] == 2
    bad = copy.deepcopy(s)
    bad["bindings"][0]["choices"][0]["label"] = "Different"
    with pytest.raises(ValueError):
        viz.VisualSpec.from_dict(bad)


def test_history_is_bounded_typed_and_exported():
    f = figure()
    s = f.spec.to_dict()
    state = {
        "domain": s["domain"],
        "yrange": None,
        "aspect": "auto",
        "parameters": {p["id"]: p["value"] for p in s["inputs"][1:]},
        "hidden": [],
        "revision": 0,
        "interaction": {"selection": {"group": "rows", "ids": ["a"]}, "probes": []},
    }
    s["interaction_state"] = state["interaction"]
    s["interaction_history"] = {
        "version": 1,
        "cursor": 0,
        "entries": [{"label": "Initial", "state": state}],
    }
    saved = viz.Figure(viz.VisualSpec.from_dict(s))
    assert "data-interaction-overlay" in saved.to_svg()
    for mutate in [
        lambda j: j.update(cursor=9),
        lambda j: j.update(entries=j["entries"] * 65),
        lambda j: j["entries"][0]["state"]["parameters"].update(
            {s["inputs"][1]["id"]: 1.7}
        ),
        lambda j: j["entries"][0]["state"].update(domain=[1, 0]),
    ]:
        bad = copy.deepcopy(s)
        mutate(bad["interaction_history"])
        with pytest.raises(ValueError):
            viz.VisualSpec.from_dict(bad)


def test_locator_requires_two_declared_editable_parameters():
    with pytest.raises(ValueError):
        viz.plot(sin(x), x=(-1, 1)).interact(locators=[viz.locator(a, b)])
    with pytest.raises(ValueError):
        figure().interact(locators=[viz.locator(a, a)])


def test_overlay_remaps_locator_and_animation_parameter_identities():
    f = viz.overlay(figure(), figure())
    s = f.spec.to_dict()
    assert len(s["interaction"]["locators"]) == 2
    assert all(l["x"].startswith("overlay:p") for l in s["interaction"]["locators"])
    assert s["interaction"]["animation"]["input"].startswith("overlay:p")
    assert len(s["interaction"]["probes"]) == 2
    assert "data-locator-id" in f.to_svg()


def test_interaction_gallery_conforms_to_published_schemas():
    from pathlib import Path
    import runpy

    jsonschema = pytest.importorskip("jsonschema")
    root = Path(__file__).resolve().parents[2]
    figures = runpy.run_path(str(root / "examples/graphics_interaction.py"))[
        "figures"
    ]()
    for f in figures.values():
        s = f.spec.to_dict()
        version = s["schema"].split("/")[-1]
        schema = json.loads(
            (
                root
                / "graphics"
                / (
                    "visualspec.schema.json"
                    if version == "1"
                    else f"visualspec-v{version}.schema.json"
                )
            ).read_text()
        )
        jsonschema.Draft202012Validator.check_schema(schema)
        jsonschema.Draft202012Validator(schema).validate(s)
