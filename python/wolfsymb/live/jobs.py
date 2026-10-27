"""Opt-in numerical jobs for an owned WorkerCanvas; ordinary solvers are unchanged."""
from .controls import Stopped
from . import _number
from ..numerics.steppers import ODEStepper, _limit


def run_ode(stepper, *, canvas, observer=None):
    """Run a static IVP with checkpoints before each accepted-step attempt.

    Only observation controls are permitted: changing an RHS behind an adaptive
    solver can invalidate its cached derivatives. Use a new run for a new IVP.
    Cooperative stop carries the last accepted endpoint; hard kills cannot do so.
    """
    if not isinstance(stepper, ODEStepper):
        raise TypeError('expected ODEStepper')
    if any(spec['policy'] != 'observation' for spec in canvas.controls.values()):
        raise ValueError('a static ODE permits observation controls only')
    trace = canvas.series('trajectory', max_points=256)
    trace.append(stepper.state.t, stepper.state.y[0])
    def report(force=False, status=None):
        state = stepper.state
        if force or canvas.ready:
            trace.append(state.t, state.y[0])
            canvas.text('solver_status', status or stepper.status)
            canvas.metric('time', state.t)
            canvas.metric('accepted_steps', state.steps)
            canvas.metric('rhs_evaluations', stepper.evaluations)
            canvas.metric('last_step_size', state.step_size)
            a, b = stepper.interval
            canvas.progress(min(1., max(0., (state.t-a)/(b-a))))
            canvas.flush(force=force)
    try:
        canvas.checkpoint(at=stepper.state.t)
        while stepper.status == 'running':
            stepper.step(observer)
            report()
            # Also check after the final step: a late stop remains an explicit partial.
            canvas.checkpoint(at=stepper.state.t)
    except Stopped as error:
        report(force=True, status='cancelled')
        error.partial = {**stepper.result(), 'status': 'cancelled'}
        raise
    report(force=True)
    return stepper.result()


def parameter_scan(function, points, *, canvas, max_points=1000):
    """Evaluate a scalar observable at finite points, with next-point controls.

    function(point, ControlState) gets immutable values fixed for that entire
    point. Revisions and values are retained with each result. A point in progress
    cannot be interrupted cooperatively; stop/pause applies at its next boundary.
    """
    _limit(max_points, 10000, 'max_points')
    if not isinstance(points, (list, tuple)) or not 1 <= len(points) <= max_points:
        raise ValueError('supply a finite point list within max_points')
    points = tuple(_number(p) for p in points)
    rows = []
    # Cap result storage independently of the live canvas and worker transfer cap.
    from . import _json
    retained = 0
    trace = canvas.series('scan', max_points=256)
    def result(status):
        return dict(kind='parameter-scan', status=status, requested_points=len(points),
                    completed_points=len(rows), points=rows)
    try:
        for index, point in enumerate(points):
            state = canvas.checkpoint(at=index)
            value = _number(function(point, state))
            row = dict(index=index, point=point, value=value, revision=state.revision,
                       parameters=dict(state.values))
            retained += len(_json(row))
            if retained > 512*1024:
                raise ValueError('scan result exceeds 512 KiB; split the scan')
            rows.append(row)
            trace.append(point, value)
            canvas.metric('completed_points', len(rows))
            canvas.progress(len(rows)/len(points))
            canvas.flush()
        canvas.checkpoint(at=len(points))
    except Stopped as error:
        error.partial = result('cancelled')
        canvas.flush(force=True)
        raise
    canvas.flush(force=True)
    return result('completed')


class IterationObserver:
    """Bridge immutable numerical events to coalesced live output/checkpoints.

    Stop retains a diagnostic event and bounded trace, not a converged numerical
    result. Only observation controls are allowed for the active static problem.
    Use a new instance for each solver invocation. No history goes into solvers.
    """
    def __init__(self, canvas, *, trace_points=64, max_bytes=128*1024):
        from collections import deque
        _limit(trace_points, 1000, 'trace_points')
        if type(max_bytes) is not int or not 4096 <= max_bytes <= 1024*1024:
            raise ValueError('observer max_bytes must be 4096..1048576')
        if any(spec['policy'] != 'observation' for spec in canvas.controls.values()):
            raise ValueError('static numerical jobs permit observation controls only')
        self.canvas = canvas
        self._trace = deque()
        self._sizes = deque()
        self._bytes = 0
        self._points = trace_points
        self._budget = max_bytes
        self._solver = None
        self._last = None
        self._total = 0

    def __call__(self, event):
        from ..numerics.observers import IterationEvent
        from . import _json
        if not isinstance(event, IterationEvent):
            raise TypeError('expected IterationEvent')
        if self._last is not None and (event.solver != self._solver or event.phase == 'initial' or self._last['phase'] == 'finished'):
            raise ValueError('use a fresh IterationObserver for each solver invocation')
        # The numerical payload is immutable scalar text. Copy its containers
        # directly instead of recursively deepcopying every scalar on every event.
        fields=(event.point,event.estimate,event.computed_interval)
        if any(not isinstance(values,tuple) or not all(isinstance(v,str) for v in values) for values in fields):
            raise TypeError('event numerical fields must be tuples of text')
        row = dict(solver=event.solver,phase=event.phase,iteration=event.iteration,
                   evaluations=event.evaluations,working_digits=event.working_digits,
                   point=event.point,estimate=event.estimate,error_estimate=event.error_estimate,
                   computed_interval=event.computed_interval,reason=event.reason)
        size = len(_json(row))
        if size > min(self._budget, 64*1024):
            raise ValueError('iteration event exceeds display budget')
        while self._trace and (len(self._trace) >= self._points or self._bytes+size > self._budget):
            self._trace.popleft();self._bytes -= self._sizes.popleft()
        self._trace.append(row);self._sizes.append(size);self._bytes += size
        self._last = row;self._solver = event.solver;self._total += 1
        if self.canvas.ready or event.phase in ('initial','finished'):
            self._report()
        try:
            self.canvas.checkpoint(at=f'{event.solver}:{event.phase}:{event.iteration}')
        except Stopped as error:
            self._report(force=True)
            error.partial = self.snapshot(status='cancelled')
            raise

    def _report(self, force=False):
        row = self._last
        self.canvas.text('solver', row['solver']+' / '+row['phase'].replace('_',' '))
        self.canvas.metric('iteration', row['iteration'])
        self.canvas.metric('evaluations', row['evaluations'])
        # Text preserves MP/complex values, including legitimate unknown/inf diagnostics.
        self.canvas.text('point', ', '.join(row['point']) or 'Not applicable')
        label = 'Residual norm' if row['solver']=='root' else 'Cumulative integral' if row['solver']=='quadrature' else 'Objective'
        self.canvas.text('estimate', label+': '+(', '.join(row['estimate']) or 'Not evaluated for this notification'))
        if row['error_estimate'] is not None:
            self.canvas.text('quadrature_error', 'Estimated quadrature error: '+row['error_estimate'])
        if row['computed_interval']:
            self.canvas.text('computed_interval', 'Computed interval: '+', '.join(row['computed_interval']))
        self.canvas.flush(force=force or row['phase'] == 'finished')

    def snapshot(self, *, status='observed'):
        import copy
        return copy.deepcopy(dict(kind='iteration-diagnostics',status=status,
                                  last=self._last,trace=list(self._trace),
                                  events=self._total,trace_truncated=self._total>len(self._trace)))
