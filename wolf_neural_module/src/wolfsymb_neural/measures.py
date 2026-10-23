"""Versioned structural measures on the supported rational fragment.

LeafCount counts heads as leaves and decomposes Rational, following
https://reference.wolfram.com/language/ref/LeafCount.html . It measures the
exported structure before any additional Mathematica evaluation.
"""

from . import kernel
from .contracts import Budget, Goal


def leaf_count(expr, budget=None, deadline=None):
    budget = budget or Budget()
    sizes = {}
    for node in kernel.validate(expr, budget, deadline):
        if node.kind == "number":
            sizes[node] = 1 if kernel.rational_value(node).denominator == 1 else 3
        elif node.kind == "symbol":
            sizes[node] = 1
        else:
            sizes[node] = 1 + sum(sizes[arg] for arg in node.args)
    return sizes[expr]


def measure(expr, goal=None, budget=None, deadline=None):
    goal, budget = goal or Goal(), budget or Budget()
    if goal.measure == "leaf_count":
        return leaf_count(expr, budget, deadline)
    kernel.validate(expr, budget, deadline)
    if goal.measure == "term_count":
        return kernel.term_count(expr)
    nodes, _, depth = kernel.node_stats(expr)
    return int(nodes if goal.measure == "dag_size" else depth)
