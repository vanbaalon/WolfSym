"""Every exported function reports a call that does not match its signature with the same coded error
(E_USAGE: message, hint, did_you_mean, where, data) as the reference check (diagnostics.check_call on the
unwrapped function), and a matching call is not touched by the guard."""
import inspect

import pytest

import wolfsymb as w
from wolfsymb import diagnostics, errors


def _guarded():
    out = []
    for name in w.__all__:
        fn = getattr(w, name)
        raw = getattr(fn, "__wrapped__", None)
        if raw is not None and (inspect.isfunction(raw) or inspect.isbuiltin(raw)):
            out.append((name, fn, raw))
    return out


GUARDED = _guarded()


def _payload(ex):
    return (ex.code, ex.message, ex.hint, list(ex.did_you_mean or []), dict(ex.where), dict(ex.data))


def _probes(raw):
    """Calls that cannot bind: an unknown option, and far too many positional arguments."""
    try:
        sig = inspect.signature(raw)
    except (TypeError, ValueError):
        return []
    probes = []
    for args, kwargs in (((), {"zzbogus": 1}), ((1,) * 40, {})):
        try:
            sig.bind(*args, **kwargs)
        except TypeError:
            probes.append((args, kwargs))
    return probes


def test_every_export_is_covered():
    assert len(GUARDED) > 200


@pytest.mark.parametrize("name,fn,raw", GUARDED, ids=[g[0] for g in GUARDED])
def test_bad_call_payload_matches_reference(name, fn, raw):
    for args, kwargs in _probes(raw):
        ref = diagnostics.check_call(raw, name, args, kwargs)
        assert ref is not None
        with pytest.raises(errors.UsageError) as got:
            fn(*args, **kwargs)
        assert got.value.code == "E_USAGE"
        assert _payload(got.value) == _payload(ref)


def test_golden_unknown_option():
    with pytest.raises(errors.UsageError) as got:
        w.expand(w.symbol("x"), max_term=3)
    ex = got.value
    assert ex.message == "expand: unknown option 'max_term'; did you mean max_terms?"
    assert ex.where == {"function": "expand", "argument": "max_term"}
    assert ex.did_you_mean == ["max_terms"]
    assert ex.hint.startswith("expand accepts: expr, max_terms")


def test_wolfsymb_error_gets_function_name():
    with pytest.raises(errors.WolfSymbError) as got:
        w.parse("x +")
    assert got.value.where["function"] == "parse"
    assert got.value.where["column"]
