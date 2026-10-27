"""Explicit, initially paused N3 numerical job. No browser or kernel is launched.

Run: python examples/live_numerical_job.py [ode|scan|root|minimum|quadrature]
Paste the printed URL in a local browser or the private adapter, then Resume.
"""
import sys
from wolfsymb import live


def main():
    kind = sys.argv[1] if len(sys.argv) > 1 else 'ode'
    if kind not in ('ode', 'scan', 'root', 'minimum', 'quadrature'):
        raise SystemExit('usage: live_numerical_job.py [ode|scan|root|minimum|quadrature]')
    with live.LiveSession(stop_grace=2) as session:
        if kind == 'ode':
            run = session.start('wolfsymb.live.examples:adaptive_oscillator',
                                end=1000., max_step=.02, wall_seconds=120,
                                title='Adaptive harmonic trajectory')
        elif kind == 'scan':
            run = session.start('wolfsymb.live.examples:oscillator_scan',
                                points=[i/20 for i in range(1, 1001)], wall_seconds=120,
                                title='Frequency scan: next-point duration control')
        else:
            run = session.start('wolfsymb.live.examples:observed_calculation',
                                kind=kind, wall_seconds=120, title='Observed '+kind)
        run.pause()
        print('Attach and press Resume within 120 seconds:', session.serve(run), flush=True)
        state = run.wait()
        if state['result_available']:
            result = run.result()
            print('Numerical result:', result['status'])
        elif state['partial_result_available']:
            result = run.partial_result()
            print('Stopped with partial result:', result.get('computed_interval', result.get('completed_points')))
        else:
            print('No numerical result:', state['state'], state['error'])
        # Keep the owner alive briefly for the terminal frame to reach attached views.
        import time
        time.sleep(.5)


if __name__ == '__main__':
    main()
