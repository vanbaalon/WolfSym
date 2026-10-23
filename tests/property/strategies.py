"""Hypothesis strategies for well-typed random expressions."""

from hypothesis import assume
from hypothesis import strategies as st

import wolfsymb as ws
from wolfsymb.errors import DivisionByZeroError

X, Y, Z = ws.symbols("x y z")
F = ws.function("pf", 1)

leaves = st.one_of(
    st.sampled_from([X, Y, Z]),
    st.integers(-6, 6).map(ws.number),
    st.tuples(st.integers(-5, 5), st.integers(1, 5)).map(lambda t: ws.rational(*t)),
    st.just(ws.I),
)


def _node(children):
    return st.one_of(
        st.tuples(st.just("add"), children, children),
        st.tuples(st.just("sub"), children, children),
        st.tuples(st.just("mul"), children, children),
        st.tuples(st.just("pow"), children, st.integers(-2, 4)),
        st.tuples(st.just("sin"), children),
        st.tuples(st.just("exp"), children),
        st.tuples(st.just("sqrt"), children),
        st.tuples(st.just("f"), children),
    )


trees = st.recursive(leaves, _node, max_leaves=8)


def build(t):
    if not isinstance(t, tuple):
        return t
    op = t[0]
    if op == "add":
        return build(t[1]) + build(t[2])
    if op == "sub":
        return build(t[1]) - build(t[2])
    if op == "mul":
        return build(t[1]) * build(t[2])
    if op == "pow":
        return build(t[1]) ** t[2]
    if op == "sin":
        return ws.sin(build(t[1]))
    if op == "exp":
        return ws.exp(build(t[1]))
    if op == "sqrt":
        return ws.sqrt(build(t[1]))
    if op == "f":
        return F(build(t[1]))
    raise ValueError(op)


@st.composite
def expressions(draw, polynomial=False):
    t = draw(trees)
    try:
        e = build(t)
    except DivisionByZeroError:
        assume(False)
    return e


rational_leaves = st.one_of(
    st.sampled_from([X, Y, Z]),
    st.integers(-6, 6).map(ws.number),
    st.tuples(st.integers(-5, 5), st.integers(1, 5)).map(lambda t: ws.rational(*t)),
    st.just(ws.I),
)


def _rational_node(children):
    return st.one_of(
        st.tuples(st.just("add"), children, children),
        st.tuples(st.just("sub"), children, children),
        st.tuples(st.just("mul"), children, children),
        st.tuples(st.just("pow"), children, st.integers(-2, 3)),
    )


rational_trees = st.recursive(rational_leaves, _rational_node, max_leaves=8)


@st.composite
def rational_expressions(draw):
    t = draw(rational_trees)
    try:
        e = build(t)
    except DivisionByZeroError:
        assume(False)
    return e
