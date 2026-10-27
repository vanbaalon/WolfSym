"""Camel-case script facade; coordinate conversion is explicitly for display."""
from pathlib import Path
from . import LiveCanvas, SnapshotFileSink, _number


def display_number(value):
    from .. import api
    if isinstance(value, api.Expr):
        if value.kind != 'number':
            raise ValueError('live coordinates require real numeric values')
        value = value.to_python()
    if type(value) is int:
        return _number(value)
    from fractions import Fraction
    if isinstance(value, Fraction):
        return _number(float(value))
    return _number(value)


def new_canvas(title='Calculation', path=None):
    return LiveCanvas(title=title, sink=None if path is None else SnapshotFileSink(path))


def progress(canvas, value):
    return canvas.progress(display_number(value))


def series(canvas, key, points, max_points=5000):
    from ..script import _int
    if not isinstance(points, list) or len(points) > 10000:
        raise ValueError('expected at most 10000 display points')
    converted=[]
    for p in points:
        if not isinstance(p, list) or len(p)!=2:
            raise ValueError('expected display coordinate pairs')
        converted.append([display_number(v) for v in p])
    canvas.series(key, max_points=_int(max_points)).extend(converted)
    return canvas


def metric(canvas, key, value):
    from .. import api
    # Exact script expressions are displayed exactly, never silently rounded.
    return canvas.metric(key, str(value) if isinstance(value, api.Expr) else value)


def save(canvas, path):
    Path(path).write_text(canvas.to_html(), encoding='utf-8')
    return str(path)


SCRIPT_FUNCTIONS = {
    'liveCanvas': new_canvas,
    'canvasText': lambda c,k,v:c.text(k,v),
    'canvasMetric': metric,
    'canvasProgress': progress,
    'canvasSeries': series,
    'canvasFigure': lambda c,k,v:c.figure(k,v),
    'canvasFlush': lambda c:c.flush(),
    'canvasFinish': lambda c:(c.finish(),c)[1],
    'saveCanvas': save,
}

from .run_script import SCRIPT_FUNCTIONS as _RUN_FUNCTIONS
SCRIPT_FUNCTIONS.update(_RUN_FUNCTIONS)
