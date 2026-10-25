"""A cancelled operation must unwind without destroying its symbolic context."""
import io
import threading
import time
import pytest
import wolfsymb as w
from wolfsymb.script import Interpreter


def test_abort_command_is_scoped_and_next_expression_works():
    x = w.symbol('abortX', context=w.context(abort_test='retained'))
    original = w.sin(x) + x**2
    saved = w.serialize(original)
    assert w.abort() is False
    with pytest.raises(w.errors.OperationAborted):
        with w.abort_scope() as control:
            w.abort()
    assert control.requested
    assert w.serialize(original) == saved
    assert w.diff(original, x) == w.cos(x) + 2*x
    assert w.diff(original, x).context == x.context
    with w.abort_scope():
        assert w.expand((x+1)**2) == 1+2*x+x**2


def test_aborted_token_cannot_be_reused_and_nested_scope_restores():
    outer, inner = w.AbortController(), w.AbortController()
    with w.abort_scope(outer):
        with pytest.raises(w.errors.OperationAborted):
            with w.abort_scope(inner):
                assert w.abort(inner)
                w.check_abort()
        assert not outer.requested
        w.check_abort()
    with pytest.raises(w.errors.OperationAborted):
        with w.abort_scope(inner):
            pass
    w.check_abort()
    assert not issubclass(w.errors.OperationAborted, Exception)


def test_script_abort_keeps_completed_bindings_and_stops_keep_going():
    interpreter = Interpreter(out=io.StringIO(), echo=False, keep_going=True)
    interpreter.run('kept := 7\nf(x) := x^2 + kept')
    with pytest.raises(w.errors.OperationAborted):
        with w.abort_scope():
            interpreter.run('before := 11\nabort()\nafter := 19')
    assert 'after' not in interpreter.env
    assert interpreter.env['before'] == 11
    interpreter.run('answer := f(3)')
    assert interpreter.env['kept'] == 7 and interpreter.env['answer'] == 16
    with pytest.raises(w.errors.OperationAborted):
        interpreter.run('abort()\nkept := 999')
    interpreter.run('answer := kept+1')
    assert interpreter.env['answer'] == 8


def test_external_abort_native_calculation_and_continue_same_context():
    x,y,z = w.symbols('abortAX abortAY abortAZ')
    control = w.AbortController()
    entered = threading.Event()
    outcome = []
    def work():
        try:
            with w.abort_scope(control):
                entered.set()
                w.expand((1+x+y+z)**80 * (1+x-y)**50)
            outcome.append('finished')
        except w.errors.OperationAborted:
            outcome.append('aborted')
    thread = threading.Thread(target=work)
    thread.start()
    assert entered.wait(2)
    time.sleep(.03)
    control.abort()
    thread.join(10)
    assert not thread.is_alive() and outcome == ['aborted']
    assert w.diff(x**3,x) == 3*x**2


def test_script_loop_responds_to_external_abort_without_losing_interpreter():
    interpreter = Interpreter(out=io.StringIO(), echo=False)
    interpreter.run('kept := 13')
    control = w.AbortController()
    entered = threading.Event(); stopped = []
    def work():
        try:
            with w.abort_scope(control):
                entered.set()
                interpreter.run('i := 0\nwhile(i < 1000000000, i := i+1)')
        except w.errors.OperationAborted:
            stopped.append(True)
    thread = threading.Thread(target=work); thread.start()
    assert entered.wait(2)
    time.sleep(.03); control.abort(); thread.join(5)
    assert not thread.is_alive() and stopped == [True]
    interpreter.run('answer := kept + 1')
    assert interpreter.env['answer'] == 14
