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
