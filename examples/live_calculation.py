"""A normal function with optional live output; reporting is caller-owned.

python examples/live_calculation.py --snapshot /tmp/oscillator.json --html /tmp/oscillator.html --delay .1
Then watch that JSON from an existing Wolfbook kernel (see live-calculations.md).
The optional delay makes updates easy to see; it is not benchmark time.
"""
import argparse
import math
from pathlib import Path
import time

from wolfsymb import live


def oscillator(steps=2000, *, canvas=None, delay=0):
    """Fixed-step velocity Verlet for x''=-x. Return (t,x,v), with or without UI."""
    dt = 20 / steps
    x, v = 1.0, 0.0
    trace = canvas.series('position', max_points=1000) if canvas else None
    batch = []
    if canvas:
        canvas.text('method', 'Velocity Verlet; sampled machine-precision diagnostics')
    for i in range(1, steps + 1):
        v -= .5 * dt * x
        x += dt * v
        v -= .5 * dt * x
        t = i * dt
        if trace:
            batch.append((t, x))
        if i % 20 == 0 or i == steps:
            if canvas:
                trace.extend(batch); batch.clear()
                canvas.progress(i / steps)
                canvas.metric('position error', abs(x - math.cos(t)))
                canvas.metric('energy drift', abs(.5 * (x*x + v*v) - .5))
                canvas.flush()
            if delay:
                time.sleep(delay)
    return t, x, v


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--snapshot', type=Path)
    p.add_argument('--html', type=Path)
    p.add_argument('--delay', type=float, default=0)
    args = p.parse_args()
    if not 0 <= args.delay <= 1:
        p.error('delay must be in [0,1] seconds')
    sink = live.SnapshotFileSink(args.snapshot) if args.snapshot else live.NullSink()
    with live.canvas(title='Harmonic oscillator', sink=sink) as canvas:
        result = oscillator(canvas=canvas, delay=args.delay)
        canvas.table('final state', ['t', 'x', 'v'], [result])
    if args.html:
        args.html.write_text(canvas.to_html())
    print(result)


if __name__ == '__main__':
    main()
