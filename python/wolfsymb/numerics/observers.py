"""Immutable, precision-preserving diagnostics at explicit numerical boundaries."""
from dataclasses import dataclass


@dataclass(frozen=True)
class IterationEvent:
    solver: str
    phase: str
    iteration: int
    evaluations: int
    working_digits: int
    point: tuple = ()
    estimate: tuple = ()
    error_estimate: str | None = None
    computed_interval: tuple = ()
    reason: str = ''


def validate_observer(observer):
    if observer is not None and not callable(observer):
        raise TypeError('observer must be callable or None')


def emit(observer, ctx, digits, solver, phase, iteration, evaluations, *,
         point=(), estimate=(), error=None, interval=(), reason=''):
    # Call sites also guard this function: the ordinary fast path builds no data.
    if observer is None:
        return
    if len(point)+len(estimate) > 4096:
        raise ValueError('observer vector budget exceeded')
    # Decimal/complex text retains declared precision; never turn MP diagnostics
    # into machine floats or hand mutable solver arrays/context to user code.
    text = lambda value: ctx.nstr(value, max(17, digits))
    observer(IterationEvent(solver, phase, iteration, evaluations, digits,
                            tuple(map(text, point)), tuple(map(text, estimate)),
                            None if error is None else text(error),
                            tuple(map(text, interval)), reason))
