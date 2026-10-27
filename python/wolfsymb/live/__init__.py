"""Bounded live output and explicit owned runs for ordinary functions.

Use ``from wolfsymb import live``. Sinks are explicit: construction never starts a
server, browser, worker or kernel. Explicit start() creates an owned worker;
LiveSession.serve() adds a local browser bridge. See docs_external/live-widgets.md.
"""
from __future__ import annotations

from collections import OrderedDict
from pathlib import Path
import html
import json
import math
import os
import tempfile
import threading
import time
import uuid

SCHEMA = 'wolfsymb.live/1'


def _json(value):
    return json.dumps(value, ensure_ascii=True, allow_nan=False, separators=(',', ':'))


def _label(value):
    if not isinstance(value, str) or not value or len(value) > 256:
        raise ValueError('expected a nonempty label of at most 256 characters')
    return value


def _integer(value, minimum, maximum):
    if type(value) is not int or not minimum <= value <= maximum:
        raise ValueError(f'expected an integer in [{minimum}, {maximum}]')
    return value


def _number(value):
    if type(value) not in (int, float) or (type(value) is int and abs(value) > 2**53-1) or not math.isfinite(value):
        raise ValueError('plot/progress data must be finite machine numbers')
    return value


class NullSink:
    """Discard flushed output; the canvas still retains its bounded snapshot."""
    def write(self, snapshot):
        pass


class TextSink:
    """Explicit synchronous stream sink; writes one compact line per flush."""
    def __init__(self, stream):
        self.stream = stream

    def write(self, snapshot):
        parts = [snapshot['title'], snapshot['status']]
        for key, slot in snapshot['slots'].items():
            if slot['kind'] in ('text', 'metric', 'progress'):
                parts.append(f"{key}={slot.get('value', slot.get('text'))}")
        self.stream.write(' | '.join(parts) + '\n')
        self.stream.flush()


class SnapshotFileSink:
    """Atomically replace a bounded JSON snapshot for readers such as Wolfbook.

    This is synchronous filesystem I/O, not an asynchronous worker or event log.
    The caller owns the file; close does not delete the final snapshot.
    """
    def __init__(self, path):
        self.path = Path(path).expanduser().absolute()

    def write(self, snapshot):
        content = _json(snapshot)
        fd, temp = tempfile.mkstemp(prefix='.' + self.path.name + '-', dir=self.path.parent)
        try:
            with os.fdopen(fd, 'w', encoding='utf-8') as f:
                f.write(content)
            os.replace(temp, self.path)
        finally:
            if os.path.exists(temp):
                os.unlink(temp)


class LiveCanvas:
    """A bounded collection of named output slots with coalesced delivery.

    Updates replace a slot; series retain only their last max_points points.
    Call flush() at reporting boundaries (rate limited), or flush(force=True).
    Publication failure propagates and keeps pending output for retry. No hidden
    thread performs I/O. Functions continue to return their ordinary results.
    """
    def __init__(self, *, title='Calculation', sink=None, max_bytes=16*1024*1024,
                 max_slots=64, interval=0.1, clock=time.monotonic):
        self.title = _label(title)
        self.max_bytes = _integer(max_bytes, 4096, 64*1024*1024)
        self.max_slots = _integer(max_slots, 1, 256)
        if not math.isfinite(interval) or interval < 0:
            raise ValueError('interval must be finite and nonnegative')
        self.interval = interval
        self.sink = NullSink() if sink is None else sink
        if not callable(getattr(self.sink, 'write', None)):
            raise TypeError('sink must provide write(snapshot)')
        self.run_id = uuid.uuid4().hex
        self._clock = clock
        self._last_flush = -math.inf
        self._seq = 0
        self._flushed = -1
        self._status = 'running'
        self._slots = OrderedDict()
        self._sizes = {}
        self._bytes = 0
        self._envelope_bytes = 512 + len(_json(self.title))
        self._lock = threading.RLock()
        self._flush_lock = threading.Lock()

    def _store(self, key, slot):
        _label(key)
        # Serialize before committing; own the data and reject NaN/non-JSON values.
        encoded = _json(slot)
        size = len(encoded) + len(_json(key)) + 2
        with self._lock:
            if self._status != 'running':
                raise RuntimeError('canvas has finished; create a new canvas for a new run')
            if key in self._slots and self._slots[key]['kind'] != slot['kind']:
                raise ValueError('a slot cannot change kind')
            if key not in self._slots and len(self._slots) >= self.max_slots:
                raise ValueError('canvas slot budget exceeded')
            total = self._bytes - self._sizes.get(key, 0) + size
            # Envelope reserve exceeds maximum title/id/status metadata size.
            if total + self._envelope_bytes > self.max_bytes:
                raise ValueError('canvas byte budget exceeded; reduce display data')
            self._slots[key] = json.loads(encoded)
            self._sizes[key] = size
            self._bytes = total
            self._seq += 1
        return self

    def text(self, key, text):
        if not isinstance(text, str):
            raise TypeError('text must be a string')
        return self._store(key, {'kind': 'text', 'text': text})

    def metric(self, key, value):
        from ..numerics.values import NumericValue
        if isinstance(value, NumericValue):
            from dataclasses import asdict
            value = {'numeric_value': asdict(value)}
        elif not isinstance(value, str):
            _number(value)
        return self._store(key, {'kind': 'metric', 'value': value})

    def progress(self, value, *, key='progress', label=''):
        if value is not None and not 0 <= _number(value) <= 1:
            raise ValueError('progress must be in [0,1] or None for indeterminate')
        if not isinstance(label, str) or len(label) > 256:
            raise ValueError('invalid progress label')
        return self._store(key, {'kind': 'progress', 'value': value, 'label': label})

    def table(self, key, columns, rows):
        if not isinstance(columns, (tuple, list)) or not 1 <= len(columns) <= 32:
            raise ValueError('table needs 1..32 columns')
        columns = [_label(v) for v in columns]
        if not isinstance(rows, (tuple, list)) or len(rows) > 256:
            raise ValueError('table needs at most 256 rows')
        data = []
        for row in rows:
            if not isinstance(row, (tuple, list)) or len(row) != len(columns):
                raise ValueError('table row shape mismatch')
            for value in row:
                if not isinstance(value, str):
                    _number(value)
            data.append(list(row))
        return self._store(key, {'kind': 'table', 'columns': columns, 'rows': data})

    def figure(self, key, figure):
        from ..viz import Figure
        if not isinstance(figure, Figure):
            raise TypeError('expected a WolfSymb Figure')
        return self._store(key, {'kind': 'figure', 'spec': figure.spec.to_dict()})

    def series(self, key, *, max_points=5000):
        max_points = _integer(max_points, 2, 10000)
        with self._lock:
            existing = self._slots.get(key)
            if existing is not None:
                if existing['kind'] != 'series' or existing['max_points'] != max_points:
                    raise ValueError('series declaration conflicts with existing slot')
            else:
                self._store(key, {'kind': 'series', 'points': [], 'max_points': max_points, 'total': 0})
        return Series(self, key)

    def __repr__(self):
        return f"LiveCanvas({self.title!r}, status={self._status!r})"

    @property
    def ready(self):
        """Reporting hint: build optional display data only when delivery is due.

        Check at existing step/iteration boundaries, not in the arithmetic loop.
        Always publish the final diagnostics before finish().
        """
        with self._lock:
            return self._status == 'running' and self._clock() - self._last_flush >= self.interval

    @property
    def pending(self):
        with self._lock:
            return self._seq != self._flushed

    @property
    def retained_bytes(self):
        with self._lock:
            return self._bytes + self._envelope_bytes

    def snapshot(self):
        with self._lock:
            # Copies prevent readers/sinks from altering the authoritative state.
            return json.loads(_json(dict(schema=SCHEMA, run_id=self.run_id,
                sequence=self._seq, title=self.title, status=self._status, slots=self._slots)))

    def flush(self, *, force=False):
        with self._flush_lock:
            now = self._clock()
            with self._lock:
                if not self.pending or not force and now - self._last_flush < self.interval:
                    return False
                state = self.snapshot()
            self.sink.write(state)
            with self._lock:
                self._flushed = state['sequence']
                self._last_flush = now
            return True

    def finish(self, *, status='completed'):
        if status not in ('completed', 'failed', 'cancelled'):
            raise ValueError('invalid terminal status')
        with self._lock:
            if self._status == 'running':
                self._status = status
                self._seq += 1
            elif self._status != status:
                raise RuntimeError('terminal status cannot be changed')
        self.flush(force=True)
        return self.snapshot()

    def __enter__(self):
        return self

    def __exit__(self, kind, value, traceback):
        if kind is None:
            if self._status == 'running':
                self.finish()
            else:
                self.flush(force=True)
        else:
            # Do not replace the scientific exception if final publication fails.
            try:
                self.finish(status='cancelled' if issubclass(kind, KeyboardInterrupt) else 'failed')
            except Exception:
                pass
        return False

    def to_html(self):
        return snapshot_html(self.snapshot())

    def _repr_mimebundle_(self, **kwargs):
        return {'application/vnd.wolfsymb.live+json': self.snapshot(),
                'text/plain': f'LiveCanvas({self.title!r}, {self._status}; frozen snapshot)',
                'text/html': '<iframe title="WolfSymb calculation snapshot" sandbox="allow-scripts" '
                             'style="width:100%;height:520px;border:0" srcdoc="' + html.escape(self.to_html(), quote=True) + '"></iframe>'}


class Series:
    def __init__(self, canvas, key):
        self.canvas = canvas
        self.key = key

    def append(self, x, y):
        return self.extend([(x, y)])

    def extend(self, points):
        """Append one bounded reporting batch, serializing the retained window once.

        The input must be a list/tuple of at most 10000 pairs. Rejected batches
        leave the series unchanged. Batch at reporting boundaries for long runs.
        """
        if not isinstance(points, (list, tuple)) or len(points) > 10000:
            raise ValueError('expected a batch of at most 10000 coordinate pairs')
        data = []
        for point in points:
            if not isinstance(point, (list, tuple)) or len(point) != 2:
                raise ValueError('expected coordinate pairs')
            data.append([_number(point[0]), _number(point[1])])
        with self.canvas._lock:
            if self.canvas._status != 'running':
                raise RuntimeError('canvas has finished')
            if not data:
                return self
            slot = self.canvas._slots[self.key]
            retained = (slot['points'] + data)[-slot['max_points']:]
            self.canvas._store(self.key, {**slot, 'points': retained,
                                          'total': slot['total'] + len(data)})
        return self


def canvas(**kwargs):
    return LiveCanvas(**kwargs)


def wolfbook_adapter():
    """Path to the read-only WolfLiveWatch WL bridge; no kernel is started."""
    return Path(__file__).with_name('WolfLive.wl')


def snapshot_html(snapshot):
    """Offline frozen view. The renderer can receive newer snapshots from a host."""
    payload = _json(snapshot).replace('<', '\\u003c').replace('>', '\\u003e').replace('&', '\\u0026')
    renderer = Path(__file__).with_name('viewer.js').read_text()
    runtime = ''
    if any(s['kind'] == 'figure' for s in snapshot['slots'].values()):
        runtime = (Path(__file__).parent.parent / 'viz/_assets/wolfviz.js').read_text().replace('</script', '<\\/script')
    return ('<!doctype html><html lang="en"><meta charset="utf-8"><title>WolfSymb calculation</title>'
            '<main id="canvas"></main><script type="application/json" id="snapshot">' + payload +
            '</script><script>' + runtime + '</script><script>' + renderer +
            '\nwindow.liveView=WolfLive.mount(document.getElementById("canvas"));'
            'liveView.update(JSON.parse(document.getElementById("snapshot").textContent));</script></html>')


__all__ = ['LiveCanvas', 'Series', 'canvas', 'NullSink', 'TextSink', 'SnapshotFileSink',
           'wolfbook_adapter', 'snapshot_html']

# Import after the canvas definitions: runtime reuses the N1 snapshot contract.
from .runtime import LiveRun, LiveSession, start
__all__ += ["LiveRun", "LiveSession", "start"]
