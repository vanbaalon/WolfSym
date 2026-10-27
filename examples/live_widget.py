"""Run `python examples/live_widget.py`, then open the printed loopback URL.

The function stays in one owned worker while controls change at checkpoints.
Close the last browser view to stop after a five-second reconnect grace.
Ctrl-C or normal exit disposes the session. No browser/kernel is auto-started.
"""
from wolfsymb import live


def main():
    with live.LiveSession() as session:
        run=session.start('wolfsymb.live.examples:driven_oscillator',steps=4000,delay=.01,
                          title='Driven harmonic oscillator',wall_seconds=60)
        print(session.serve(run),flush=True)
        try:
            snapshot=run.wait()
            print('Final status:',snapshot['state'])
            if snapshot['result_available']:print(run.result())
            import time
            time.sleep(1)  # Briefly retain the bridge for the last browser poll.
        except KeyboardInterrupt:
            if run.snapshot()['state'] not in ('completed','cancelled','failed','disposed'):run.stop()


if __name__=='__main__':main()
