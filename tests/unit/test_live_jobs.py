import dataclasses
import math
import time

import numpy as np
import pytest
from scipy.integrate import solve_ivp
from wolfsymb import live
from wolfsymb.live.controls import ControlState, Stopped
from wolfsymb.live.jobs import run_ode, parameter_scan
from wolfsymb.numerics.steppers import ODEStepper


def finish(s):
    while s.status == 'running':s.step()
    return s.result()


@pytest.mark.parametrize('method', ['DOP853', 'RK45'])
@pytest.mark.parametrize('interval', [(0., 10.), (10., 0.)])
def test_matches_scipy_accepted_mesh_and_endpoint(method, interval):
    rhs = lambda t, y: [y[1], -y[0]]
    s = ODEStepper(rhs, interval, [1., 0.], method=method, trace_points=1000)
    result = finish(s)
    reference = solve_ivp(rhs, interval, [1., 0.], method=method, rtol=1e-9, atol=1e-12)
    assert np.array_equal([r['t'] for r in result['trace']], reference.t)
    assert np.array_equal(s.state.y, reference.y[:, -1])
    assert np.max(np.abs(np.asarray(s.state.y)-[math.cos(10), -math.sin(interval[1]-interval[0])])) < 3e-9
    assert result['computed_interval'] == list(interval)


def test_observer_cannot_mutate_or_reenter_and_pause_preserves_state():
    def rhs(t, y):
        answer = -y.copy();y[:] = 1000  # mutation cannot change solver state
        return answer
    s = ODEStepper(rhs, (0, 10), [1.], max_step=.1)
    def observer(state):
        with pytest.raises(dataclasses.FrozenInstanceError):state.t = 0
        with pytest.raises(TypeError):state.y[0] = 0
        with pytest.raises(RuntimeError):s.step()
    s.step(observer)
    before = s.state
    time.sleep(.01)
    assert s.state is before
    final = finish(s)
    assert final == finish(ODEStepper(lambda t, y: -y, (0, 10), [1.], max_step=.1))


def test_observer_error_commits_one_step_and_can_continue():
    s = ODEStepper(lambda t, y: -y, (0, 1), [1.])
    with pytest.raises(ZeroDivisionError):s.step(lambda state: 1/0)
    assert s.state.steps == 1 and s.status == 'running'
    assert finish(s)['status'] == 'completed'


def test_work_and_storage_budgets_keep_last_accepted_domain():
    s = ODEStepper(lambda t, y: -y, (0, 10), [1.], max_step=.1, max_steps=10, trace_points=3)
    r = finish(s)
    assert r['status'] == 'limited' and len(r['trace']) == 3 and r['trace_truncated']
    assert r['computed_interval'] == [0, s.state.t] and s.state.t < 10
    for budget in (1, 15):
        s = ODEStepper(lambda t, y: -y, (0, 10), [1.], max_evaluations=budget)
        r = finish(s)
        assert r['status'] == 'limited' and r['evaluations'] == budget
        assert r['computed_interval'][1] == r['endpoint']['t'] < 10
    with pytest.raises(ValueError):ODEStepper(lambda t, y: y, (0, 1), [1.]*1000, trace_points=1000)
    for kwargs in ({'rtol': 1e-30}, {'max_step': float('nan')}, {'max_steps': True}, {'method': 'BDF'}):
        with pytest.raises(ValueError):ODEStepper(lambda t, y: y, (0, 1), [1.], **kwargs)


def test_prepared_system_and_rhs_failure():
    from wolfsymb.numerics.ode import ODESystem
    s = ODEStepper(ODESystem(lambda t, y: [-y[0]], dimension=1), (0, 1), [1.])
    assert abs(finish(s)['endpoint']['y'][0]-math.exp(-1)) < 1e-10
    def bad(t, y):return [-1.] if t == 0 else [float('nan')]
    with pytest.raises(ValueError):ODEStepper(bad, (0, 1), [1.])
    s = ODEStepper(lambda t, y: [-1.] if t < .2 else [float('nan')], (0, 1), [1.], max_step=.05)
    with pytest.raises(ValueError):finish(s)
    assert s.status == 'failed' and s.result()['computed_interval'][1] < .2


class CheckpointCanvas(live.LiveCanvas):
    def __init__(self, stop=None):
        super().__init__(interval=1000)
        self.controls = {}
        self.stop = stop
        self.at = []
    def checkpoint(self, *, at=None):
        self.at.append(at)
        if self.stop is not None and len(self.at) > self.stop:raise Stopped()
        return ControlState({'scale': len(self.at)}, len(self.at), (), {})


def test_stop_keeps_endpoint_and_scan_revisions():
    c = CheckpointCanvas(stop=5)
    s = ODEStepper(lambda t, y: -y, (0, 100), [1.], max_step=.1)
    with pytest.raises(Stopped) as stopped:run_ode(s, canvas=c)
    r = stopped.value.partial
    assert r['status'] == 'cancelled' and 0 < r['computed_interval'][1] < 100
    assert r['endpoint']['steps'] == 5
    assert c.snapshot()['slots']['time']['value'] == r['endpoint']['t']
    c = CheckpointCanvas(stop=2)
    with pytest.raises(Stopped) as stopped:
        parameter_scan(lambda p, controls: p*controls['scale'], [1., 2., 3.], canvas=c)
    r = stopped.value.partial
    assert r['completed_points'] == 2
    assert [p['value'] for p in r['points']] == [1., 4.]
    assert [p['revision'] for p in r['points']] == [1, 2]
    c = CheckpointCanvas();c.controls = {'drive': {'policy': 'driven'}}
    with pytest.raises(ValueError):run_ode(s, canvas=c)


def until(run, predicate, timeout=8):
    deadline = time.monotonic()+timeout
    while time.monotonic() < deadline:
        state = run.snapshot()
        if predicate(state):return state
        if state['state'] in ('completed', 'cancelled', 'failed'):raise AssertionError(state)
        time.sleep(.005)
    raise AssertionError(run.snapshot())


def test_real_worker_pause_resume_and_partial_disposal():
    with live.LiveSession(stop_grace=2) as session:
        r = session.start('wolfsymb.live.examples:adaptive_oscillator', end=5., max_step=.001)
        r.pause()
        paused = until(r, lambda s: s['state'] == 'paused')
        time.sleep(.04)
        assert r.snapshot()['canvas'] == paused['canvas']
        r.resume()
        result = r.result(10)
        expected = finish(ODEStepper(lambda t, y: [y[1], -y[0]], (0., 5.), [1., 0.], max_step=.001))
        assert result == expected
        session.release(r)
        r = session.start('wolfsymb.live.examples:adaptive_oscillator', end=100., max_step=.001)
        until(r, lambda s: s['canvas']['slots'].get('accepted_steps', {}).get('value', 0) > 5)
        r.pause();until(r, lambda s: s['state'] == 'paused')
        r.stop();assert r.wait(5)['state'] == 'cancelled'
        partial = r.partial_result()
        assert 0 < partial['computed_interval'][1] < 100.
        assert r.snapshot()['partial_result_available']
        with pytest.raises(RuntimeError):r.result()
        partial['endpoint']['y'][0] = 123
        assert r.partial_result()['endpoint']['y'][0] != 123
        r.close()
        assert r._process.poll() is not None and r.partial_result()['status'] == 'cancelled'


def test_real_scan_edits_apply_at_next_point():
    with live.LiveSession() as session:
        r = session.start('tests.unit.live_worker_fixtures:slow_scan')
        r.pause();until(r, lambda s: s['state'] == 'paused')
        r.set_parameters({'scale': 2.}, expected_revision=0)
        until(r, lambda s: s['applied_revision'] == 1)
        r.resume()
        until(r, lambda s: s['canvas']['slots'].get('completed_points', {}).get('value', 0) >= 2)
        r.pause();paused = until(r, lambda s: s['state'] == 'paused')
        boundary = paused['history'][-1]['at']
        r.set_parameters({'scale': 3.}, expected_revision=1)
        until(r, lambda s: s['applied_revision'] == 2)
        r.resume()
        result = r.result(8)
        assert [p['value'] for p in result['points']] == [p['point']*(2 if p['index'] < boundary else 3) for p in result['points']]
        assert [p['revision'] for p in result['points']] == [1 if p['index'] < boundary else 2 for p in result['points']]


def test_cached_checkpoint_does_not_replay_changes_or_buttons(tmp_path):
    import os
    from wolfsymb.live.worker import WorkerCanvas
    c = WorkerCanvas(tmp_path, dict(title='checkpoint', max_bytes=65536,
                                    run_id='a'*32, parent_pid=os.getppid()))
    c.number('scale', value=1., minimum=0., maximum=10.)
    c.button('mark')
    def mailbox(commands):
        live.SnapshotFileSink(tmp_path/'commands.json').write(dict(run_id=c.run_id, stop=False, commands=commands))
    mailbox([])
    first = c.checkpoint(at=0)
    for field, value in [('revision', 3), ('values', {})]:
        with pytest.raises(dataclasses.FrozenInstanceError):setattr(first, field, value)
    commands = [dict(sequence=1, id='set', kind='set', payload={'scale': 2.}, revision=1),
                dict(sequence=2, id='press', kind='press', payload={'key': 'mark'})]
    mailbox(commands)
    changed = c.checkpoint(at=1)
    assert changed.changed('scale') and changed.pressed('mark') == 1
    quiet = c.checkpoint(at=2)
    assert not quiet.changed('scale') and quiet.pressed('mark') == 0
    assert quiet['scale'] == 2. and quiet.revision == 1 and len(c.history) == 2
    # Atomic replacement is detected even when size and mtime are preserved.
    old = (tmp_path/'commands.json').stat()
    commands[0]['payload']['scale'] = 3.
    commands[0]['sequence'] = 3
    commands[0]['id'] = 'new'
    commands[0]['revision'] = 2
    mailbox(commands)
    os.utime(tmp_path/'commands.json', ns=(old.st_atime_ns, old.st_mtime_ns))
    assert c.checkpoint(at=3)['scale'] == 3.


def test_hard_kill_never_claims_partial_result():
    with live.LiveSession(stop_grace=.1) as session:
        r = session.start('tests.unit.live_worker_fixtures:blocked', wall_seconds=.3)
        assert r.wait(4)['state'] == 'cancelled'
        assert not r.snapshot()['partial_result_available']
        with pytest.raises(RuntimeError):r.partial_result()
        assert r._process.poll() is not None


def test_numerical_scan_example_and_partial_budget():
    with live.LiveSession() as session:
        r = session.start('wolfsymb.live.examples:oscillator_scan', points=[.5, 1., 2.])
        answer = r.result(5)
        assert answer['status'] == 'completed'
        for point in answer['points']:
            assert abs(point['value']-math.cos(10*point['point'])) < 3e-9
        session.release(r)
        r = session.start('tests.unit.live_worker_fixtures:oversized_partial', max_result_bytes=1024)
        assert r.wait(5)['state'] == 'cancelled'
        assert not r.snapshot()['partial_result_available']
        with pytest.raises(RuntimeError, match='budget'):r.partial_result()
