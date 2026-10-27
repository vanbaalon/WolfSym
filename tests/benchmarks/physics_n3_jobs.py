"""Bounded N3 overhead/correctness probe; run with the selected built native module."""
import gc
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import statistics
import tempfile
import time
import tracemalloc

import numpy as np
import scipy
from scipy.integrate import DOP853
from wolfsymb.live import SnapshotFileSink
from wolfsymb.live.worker import WorkerCanvas
from wolfsymb.live.jobs import run_ode
from wolfsymb.numerics.steppers import ODEStepper


def timed(function):
    function()  # warm imports and backend
    times = []
    for _ in range(5):
        begin = time.perf_counter();result = function();times.append(time.perf_counter()-begin)
    return dict(seconds=times, median_seconds=statistics.median(times), endpoint=result)


def experiment(end):
    rhs = lambda t, y: np.array([y[1], -y[0]])
    def direct():
        s = DOP853(rhs, 0., [1., 0.], end, rtol=1e-9, atol=1e-12, max_step=.02)
        while s.status == 'running':s.step()
        return s.y.tolist()
    def stepped():
        s = ODEStepper(rhs, (0., end), [1., 0.], max_step=.02)
        while s.status == 'running':s.step()
        return s.result()['endpoint']['y']
    with tempfile.TemporaryDirectory(prefix='n3-bench-') as folder:
        folder = Path(folder)
        config = dict(title='N3 benchmark', max_bytes=65536, run_id='a'*32, parent_pid=os.getppid())
        SnapshotFileSink(folder/'commands.json').write(dict(run_id=config['run_id'], stop=False, commands=[]))
        def live_job():
            c = WorkerCanvas(folder, config)
            s = ODEStepper(rhs, (0., end), [1., 0.], max_step=.02)
            return run_ode(s, canvas=c)['endpoint']['y']
        runs = dict(scipy_public_step=timed(direct), stepper=timed(stepped), live_checkpoint_file=timed(live_job))
    oracle = [math.cos(end), -math.sin(end)]
    for result in runs.values():
        result['max_absolute_error'] = max(abs(a-b) for a, b in zip(result['endpoint'], oracle))
        assert result['max_absolute_error'] < 1e-8
    assert runs['stepper']['endpoint'] == runs['scipy_public_step']['endpoint'] == runs['live_checkpoint_file']['endpoint']
    return dict(end=end, max_step=.02, rtol=1e-9, atol=1e-12, results=runs)


def storage(steps):
    gc.collect();tracemalloc.start()
    s = ODEStepper(lambda t, y: -y, (0., steps*.01), [1.], max_step=.01, trace_points=64)
    while s.status == 'running':s.step()
    current, peak = tracemalloc.get_traced_memory();tracemalloc.stop()
    return dict(accepted_steps=s.state.steps, retained_points=len(s.result()['trace']),
                traced_current_bytes=current, traced_peak_bytes=peak)


if __name__ == '__main__':
    import sys
    result = dict(python=platform.python_version(), scipy=scipy.__version__, numpy=np.__version__,
                  platform=platform.platform(), timing_scope='warm in-process endpoint; live includes actual command-file reads and coalesced snapshot writes, excludes process launch and browser',
                  cases=[experiment(10.), experiment(100.)], storage=[storage(1000), storage(10000)])
    root = Path(__file__).resolve().parents[2]
    result['sha256'] = {str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest()
                        for p in [Path(__file__),root/'python/wolfsymb/numerics/steppers.py',root/'python/wolfsymb/live/jobs.py',root/'python/wolfsymb/live/worker.py',root/'python/wolfsymb/live/controls.py',root/'python/wolfsymb/live/runtime.py']}
    Path(sys.argv[1]).write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(result, indent=2))
