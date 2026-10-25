"""Lazy bridge from FacetIR .ws scripts to the shared Figure API."""

from __future__ import annotations


def _options(values):
    from ..script import Rule, ScriptError, _int

    names = {
        "title": "title",
        "xlabel": "xlabel",
        "ylabel": "ylabel",
        "width": "width",
        "height": "height",
        "theme": "theme",
        "resolution": "resolution",
        "samples": "samples",
        "cells": "cells",
        "digits": "digits",
        "prec": "prec",
        "backend": "backend",
        "component": "component",
        "label": "label",
        "quality": "quality",
        "xrange": "xrange",
        "yrange": "yrange",
        "color": "color",
        "mode": "mode",
        "labels": "labels",
        "parameters": "parameters",
    }
    options = {}
    for value in values:
        rows = value if isinstance(value, list) else [value]
        for rule in rows:
            if (
                not isinstance(rule, Rule)
                or not isinstance(rule[0], str)
                or rule[0] not in names
                or rule[0] in options
            ):
                raise ScriptError(
                    'plot options must be distinct supported string rules, e.g. "title" -> "sine"'
                )
            key = names[rule[0]]
            v = rule[1]
            if key in (
                "width",
                "height",
                "resolution",
                "samples",
                "cells",
                "digits",
                "prec",
            ):
                v = _int(v)
            if key == "parameters":
                v = {r[0]: r[1] for r in v}
            options[key] = v
    return options


def remember(it, figure):
    if len(it.figures) >= 64:
        from ..script import ScriptError

        raise ScriptError("a script may retain at most 64 generated figures")
    it.figures.append(figure)
    return figure


def plotting(kind):
    def call(it, args, env, attrs):
        from .. import api
        from ..script import Scope, ScriptError, _binder, _range
        from . import (
            contour,
            density,
            enclosure_plot,
            parametric,
            plot,
            sample_plot,
            surface,
        )

        needed = 2 if kind in ("plot3d", "densityPlot", "contourPlot") else 1
        binders = []
        while len(binders) < len(args) and args[len(binders)].get("head") == "binder":
            binders.append(args[len(binders)])
        if binders:
            if len(binders) != needed or len(args) <= needed:
                raise ScriptError(
                    f"{kind} requires {needed} range binder(s) and an expression"
                )
            bindings = {}
            axes = []
            for tree in binders:
                name, dom = _binder(tree)
                if name in bindings:
                    raise ScriptError("plot variables must be distinct")
                x = api.symbol(name)
                a, b = _range(it, dom, env)
                bindings[name] = x
                axes.append((x, a, b))
            scoped = Scope(env, bindings)
            expression = it.eval(args[needed], scoped)
            opts = _options([it.eval(a, env) for a in args[needed + 1 :]])
        else:
            vals = [it.eval(a, env) for a in args]
            if len(vals) < needed + 1:
                raise ScriptError(
                    f"{kind} needs an expression and {needed} native variable ranges"
                )
            expression = vals[0]
            axes = vals[1 : needed + 1]
            if any(not isinstance(a, (list, tuple)) or len(a) != 3 for a in axes):
                raise ScriptError("plot range must be list(variable, lower, upper)")
            opts = _options(vals[needed + 1 :])
        if kind == "plot":
            x, a, b = axes[0]
            figure = plot(expression, variable=x, domain=(a, b), **opts)
        elif kind == "plot3d":
            figure = surface(expression, x=axes[0], y=axes[1], **opts)
        elif kind in ("densityPlot", "contourPlot"):
            figure = (density if kind == "densityPlot" else contour)(
                expression, x=axes[0], y=axes[1], **opts
            )
        elif kind == "parametricPlot":
            x, a, b = axes[0]
            figure = parametric(expression, variable=x, t=(a, b), **opts)
        else:
            figure = (sample_plot if kind == "samplePlot" else enclosure_plot)(
                expression, axes[0], **opts
            )
        return remember(it, figure)

    return call


def list_plot(points, *options):
    from ..script import _CURRENT
    from . import list_plot as make

    return remember(_CURRENT, make(points, **_options(options)))


def save_plot(figure, path):
    from . import Figure

    if not isinstance(figure, Figure) or not isinstance(path, str):
        raise TypeError("savePlot requires a Figure and a path string")
    return str(figure.save(path))


def publish_plot(figure, path):
    return str(figure.publish(path))


def slider(lower, upper, value=None, step=None):
    from . import slider as make

    return make(lower, upper, value=value, step=step)


def compose(kind):
    def call(figures, *options):
        from ..script import _CURRENT
        from . import grid, overlay

        opts = _options(options)
        result = grid(figures, **opts) if kind == "grid" else overlay(*figures, **opts)
        return remember(_CURRENT, result)

    return call


def diagram(kind):
    def call(expression, *options):
        from ..script import _CURRENT
        from . import expression_graph, tensor_network

        make = expression_graph if kind == "expression" else tensor_network
        return remember(_CURRENT, make(expression, **_options(options)))

    return call


def write_figures(interpreter, directory):
    import html
    from pathlib import Path

    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    links = []
    for i, figure in enumerate(interpreter.figures):
        folder = f"figure-{i + 1}"
        figure.publish(directory / folder)
        title = figure.spec.to_dict()["title"] or f"Figure {i + 1}"
        links.append(
            f'<li><a href="{folder}/figure.html">{html.escape(title)}</a> · <a href="{folder}/figure.svg">SVG</a> · <a href="{folder}/manifest.json">Manifest</a></li>'
        )
    (directory / "index.html").write_text(
        '<!doctype html><html lang="en"><meta charset="utf-8"><title>WolfSymb script figures</title><h1>Script figures</h1><ul>'
        + "".join(links)
        + "</ul>",
        encoding="utf8",
    )
    return directory / "index.html"
