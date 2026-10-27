"""Bounded, in-memory machine ODE stepping through SciPy's public solver API.

No UI, threads or processes are started here. This first packet supports real
nonstiff IVPs, not events, dense output, MP, or serialized solver restarts.
"""
from collections import deque
from dataclasses import dataclass
import math


@dataclass(frozen=True)
class ODEStep:
    t: float
    y: tuple
    steps: int
    nfev: int
    step_size: float


class _EvaluationLimit(Exception):
    pass


def _limit(value, maximum, name):
    if type(value) is not int or not 1 <= value <= maximum:
        raise ValueError(f'{name} must be an integer in [1, {maximum}]')
    return value


class ODEStepper:
    """Advance one accepted RK45/DOP853 step, retaining the adaptive solver state.

    ``rhs`` is f(t, y) or a prepared ODESystem. Observers receive frozen ODEStep
    values, never the solver's mutable arrays. ``result()`` contains the endpoint
    and a bounded tail of accepted nodes, not an interpolating ODESolution.
    Tolerances control local error; no global error estimate is advertised.
    """
    def __init__(self, rhs, interval, initial, *, method='DOP853', rtol=1e-9,
                 atol=1e-12, max_step=math.inf, max_steps=100000,
                 max_evaluations=1000000, trace_points=256):
        import numpy as np
        from scipy.integrate import DOP853, RK45
        from .ode import ODESystem
        from .values import context
        if method not in ('DOP853', 'RK45'):
            raise ValueError('stepper supports DOP853 and RK45 only')
        if len(interval) != 2:
            raise ValueError('two endpoints required')
        a, b = map(float, interval)
        y = np.asarray(initial)
        if y.ndim != 1 or not 1 <= y.size <= 4096 or y.dtype.kind not in 'fiu':
            raise ValueError('initial state must be a real machine vector of length 1..4096')
        y = y.astype(float, copy=True)
        if not np.isfinite(y).all() or not all(map(math.isfinite, (a, b))) or a == b:
            raise ValueError('finite state and distinct finite endpoints required')
        if not all(math.isfinite(x) and x > 0 for x in (rtol, atol)) or rtol < 100*np.finfo(float).eps:
            raise ValueError('positive finite tolerances required; rtol must be >= 100 machine eps')
        if not max_step > 0 or math.isnan(max_step):
            raise ValueError('max_step must be positive')
        self.max_steps = _limit(max_steps, 10000000, 'max_steps')
        self.max_evaluations = _limit(max_evaluations, 100000000, 'max_evaluations')
        _limit(trace_points, 10000, 'trace_points')
        if trace_points*y.size > 65536:
            raise ValueError('trace state budget exceeded; reduce trace_points')
        if isinstance(rhs, ODESystem):
            if rhs.dimension != y.size:
                raise ValueError('ODE dimension mismatch')
            system, ctx = rhs, context(15)
            rhs = lambda t, ys: system.values(t, ys, ctx, 15)
        if not callable(rhs):
            raise TypeError('rhs must be callable or an ODESystem')
        self.method, self.rtol, self.atol = method, float(rtol), float(atol)
        self.interval = (a, b)
        self.initial = tuple(map(float, y))
        self.status, self.message = 'running', ''
        self._evaluations = 0
        self._advancing = False
        self._state = ODEStep(a, self.initial, 0, 0, 0.)
        self._trace = deque([self._state], maxlen=trace_points)
        def checked(t, ys):
            if self._evaluations >= self.max_evaluations:
                raise _EvaluationLimit('RHS evaluation budget exhausted')
            self._evaluations += 1
            # The callback may retain or mutate its argument without corrupting stages.
            value = np.asarray(rhs(float(t), ys.copy()))
            if value.shape != y.shape or value.dtype.kind not in 'fiu' or not np.isfinite(value).all():
                raise ValueError('RHS must return a finite real vector of the initial shape')
            return value.astype(float, copy=True)
        self._solver = None
        try:
            self._solver = {'DOP853': DOP853, 'RK45': RK45}[method](
                checked, a, y, b, rtol=rtol, atol=atol, max_step=max_step)
        except _EvaluationLimit as error:
            self.status, self.message = 'limited', str(error)

    @property
    def evaluations(self):
        return self._evaluations

    @property
    def state(self):
        return self._state

    def step(self, observer=None):
        """Advance once; an optional observer runs only after acceptance.

        Observer exceptions propagate after committing the accepted step. A caller
        may continue the same stepper. Recursive stepping from observers is refused.
        """
        if self._advancing:
            raise RuntimeError('recursive stepping is not supported')
        if self.status != 'running':
            raise RuntimeError('stepper is terminal')
        if self.state.steps >= self.max_steps:
            self.status, self.message = 'limited', 'accepted-step budget exhausted'
            return self.state
        self._advancing = True
        try:
            try:
                message = self._solver.step()
            except _EvaluationLimit as error:
                self.status, self.message = 'limited', str(error)
                return self.state
            except Exception:
                self.status, self.message = 'failed', 'RHS or solver raised an exception'
                raise
            if self._solver.status == 'failed':
                self.status, self.message = 'failed', message or 'solver failed'
                return self.state
            self._state = ODEStep(float(self._solver.t), tuple(map(float, self._solver.y)),
                                  self.state.steps+1, self._evaluations,
                                  float(self._solver.step_size))
            self._trace.append(self.state)
            if self._solver.status == 'finished':
                self.status = 'completed'
            if observer is not None:
                observer(self.state)
            return self.state
        finally:
            self._advancing = False

    def result(self):
        """Detached JSON-compatible record, with the actual computed interval."""
        def record(s):
            return dict(t=s.t, y=list(s.y), steps=s.steps, nfev=s.nfev, step_size=s.step_size)
        return dict(kind='ode-endpoint', status=self.status, message=self.message,
                    method=self.method, rtol=self.rtol, atol=self.atol,
                    requested_interval=list(self.interval),
                    computed_interval=[self.interval[0], self.state.t],
                    initial=list(self.initial), endpoint=record(self.state),
                    evaluations=self._evaluations,
                    trace=[record(s) for s in self._trace],
                    trace_truncated=self.state.steps+1 > len(self._trace))
