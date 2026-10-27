"""Finite real N2 fixture. Only the native-test runner invokes this explicitly."""
import json
from pathlib import Path
import sys
import time
from wolfsymb import live

folder=Path(sys.argv[1])
with live.LiveSession(max_runs=2,view_grace=1,stop_grace=.2) as session:
    runs=[session.start('wolfsymb.live.examples:driven_oscillator',steps=100000,delay=.01,
                        wall_seconds=90,title='Native adapter test '+str(i)) for i in range(2)]
    urls=[session.serve(run) for run in runs]
    (folder/'urls.json').write_text(json.dumps(urls))
    deadline=time.monotonic()+90
    while time.monotonic()<deadline and not (folder/'finish').exists():
        live.SnapshotFileSink(folder/'states.json').write([r.snapshot() for r in runs])
        time.sleep(.03)
    for run in runs:run.close()
    live.SnapshotFileSink(folder/'cleanup.json').write({'workers_reaped':all(r._process.poll() is not None for r in runs)})
live.SnapshotFileSink(folder/'host-cleanup.json').write({'host_closed':not session._host.thread.is_alive()})
