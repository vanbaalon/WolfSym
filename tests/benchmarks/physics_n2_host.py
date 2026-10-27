"""Finite browser fixture. URL file is local-only; receipts exclude its token."""
import sys
from pathlib import Path
from wolfsymb import live

with live.LiveSession() as session:
    run=session.start('wolfsymb.live.examples:driven_oscillator',steps=5000,delay=.01,wall_seconds=45,title='Driven oscillator · live controls')
    Path(sys.argv[1]).write_text(session.serve(run))
    run.wait(50)
    import time
    time.sleep(2)  # Let the attached view receive the final snapshot before transport teardown.
    print(run.snapshot()['state'])
