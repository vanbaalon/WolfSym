"""D1-v1 candidate construction and conservative template/renaming isolation.

This registry is deliberately separate from the historical garden fixture. A
successful small registry audit is not a frozen-corpus or generalization gate.
"""
import hashlib
import itertools
import math
import random
import time
from collections import Counter
from pathlib import Path

from .. import kernel
from ..contracts import Budget
from ..measures import leaf_count
from ..serialization import digest_json
from .templates import TEMPLATES, expression

VERSION = 'scalar-benchmark/1'
STRATA = ((100, 299), (300, 999), (1000, 10000))
# Declare relationships before generating any coefficient rows. In particular,
# several cancellation constructions collapse to the same reciprocal family.
RELATED = (
    ('cancellation_identities', 'train', (
        'cross_cancel', 'disguised_zero', 'separated_pair_cancel', 'determinant_zero',
        'nested_disguised_one', 'fraction_product_identity', 'resolvent_identity', 'reciprocal_relation')),
    ('propagator_channels', 'train', (
        'shared_mass', 'mixed_mass', 'weighted_numerators', 'repeated_propagator', 'coupled_channels')),
    ('derivative_entries', 'train', ('derivative_rational', 'mixed_derivative', 'jacobian_entry', 'hessian_entry')),
    ('nested_rational', 'train', ('nested_fraction',)),
    ('polynomial_representations', 'validation', (
        'nested_horner', 'block_collected', 'content_monomial', 'sparse_variable_order', 'product_sum_switch', 'series_parameter')),
    ('telescoping', 'test', ('telescoping_chain', 'barycentric_sum')),
    ('finite_difference', 'test', ('finite_difference',)),
    ('symmetric_channels', 'test', ('symmetric_pair',)),
    ('repeated_quadratic', 'test', ('repeated_irreducible',)),
    ('coprime_quadratics', 'test', ('coprime_denominator_mix',)),
)
REGISTRY = {name: {'id': name, 'relationship_group': group, 'split': split}
            for group, split, names in RELATED for name in names}
LIMITS = Budget(max_nodes=10000, max_power=256)


def registry_manifest():
    if set(REGISTRY) != set(TEMPLATES):
        raise ValueError('benchmark registry must cover each template exactly once')
    return {'schema': VERSION, 'status': 'candidate_unfrozen',
            'templates': list(REGISTRY.values()), 'size_strata': STRATA,
            'split_counts': dict(Counter(row['split'] for row in REGISTRY.values())),
            'relationship_policy': 'declared construction kinships kept together before parameter sampling',
            'coverage_gate': 'pending: held-out cancellation and natural-swell coverage needs review',
            'scaling': 'shared polynomial coordinate substitution; not independent natural-swell evidence'}


def renaming_fingerprint(expr, *, seconds=5., max_symbols=4):
    """Exact Q-rational equivalence up to *all* scalar-symbol permutations.

    Domain restrictions are intentionally ignored for leakage detection: a
    removable-pole variant must not escape its equivalence family. Conditions
    still belong to the actual task state. Inconclusive work raises; it never
    produces a unique fallback key. This bounded algorithm refuses >4 symbols.
    """
    if not math.isfinite(seconds) or seconds <= 0:
        raise ValueError('positive finite fingerprint budget required')
    if type(max_symbols) is not int or not 0 <= max_symbols <= 4:
        raise ValueError('fingerprint supports at most four symbols')
    started = time.monotonic()
    with kernel.ws.time_limit(seconds):
        kernel.validate(expr, LIMITS)
        canonical = kernel.canonical_rational(expr)
        symbols = sorted(kernel.ws.free_symbols(canonical), key=lambda s: s.name)
        if len(symbols) > max_symbols or any(s.assumptions for s in symbols):
            raise ValueError('renaming audit supports at most four unassumed symbols')
        targets = kernel.ws.symbols(' '.join(f'wsnIso{i}' for i in range(len(symbols))), context=expr.context)
        keys = []
        for permutation in itertools.permutations(targets):
            if time.monotonic()-started >= seconds:
                raise TimeoutError('renaming audit budget exhausted')
            renamed = kernel.ws.substitute(canonical, dict(zip(symbols, permutation)))
            # Monomial ordering and rational sign normalization can change on
            # renaming. Re-canonicalize rather than hashing a renamed quotient.
            keys.append(kernel.digest(kernel.canonical_rational(renamed)))
        if time.monotonic()-started >= seconds:
            raise TimeoutError('renaming audit budget exhausted')
        return digest_json({'schema': 'rational-renaming/1', 'orbit_min': min(keys)})


def scaled_expression(template, seed, width):
    """Increase representation size via one shared, nonconstant coordinate map.

    This is disclosed synthetic scaling, not zero padding or a change to the
    original small-template/garden contract. Width=1 is the unmodified input.
    """
    if template not in REGISTRY or type(width) is not int or not 1 <= width <= 192:
        raise ValueError('unknown template or width outside 1..192')
    base = expression(template, seed)
    if template == 'determinant_zero':
        # The old engineering constructor expanded both sides, so L0 erased
        # the cancellation before search. Preserve one factored side here.
        rng = random.Random(seed)
        a, b = (rng.randint(1, 19) for _ in range(2))
        x, y, z, t = kernel.ws.symbols('x y z t')
        base = (x+a*y)*(z+b*t)-x*(z+b*t)-a*y*(z+b*t)+1/(x+y+t+a)
    if width == 1:
        return base
    symbols = sorted(kernel.ws.free_symbols(base), key=lambda s: s.name)
    if not symbols:
        raise ValueError('constant seed cannot be scaled')
    # Size depends on tree occurrences, not unique DAG nodes. Choosing a
    # one-off parameter (often t) can make the largest stratum unreachable.
    counts = {}
    for node in kernel.validate(base, LIMITS):
        counts[node] = [int(node == symbol) if node.kind == 'symbol'
                        else sum(counts[child][i] for child in node.args)
                        for i, symbol in enumerate(symbols)]
    variable = symbols[max(range(len(symbols)), key=lambda i: counts[base][i])]
    rng = random.Random(seed ^ 0x5343414C45)
    polynomial = sum(rng.randint(1, 7)*variable**i for i in range(1, width+1))
    return kernel.ws.substitute(base, {variable: polynomial})


def sized_expression(template, seed, stratum):
    """Deterministic bounded width search; shortages are explicit exceptions."""
    if type(stratum) is not int or not 0 <= stratum < len(STRATA):
        raise ValueError('unknown size stratum')
    lower, upper = STRATA[stratum]
    width, previous = 1, 0
    for _ in range(20):
        expr = scaled_expression(template, seed, width)
        cost = leaf_count(expr, LIMITS)
        if lower <= cost <= upper:
            return expr, {'width': width, 'leaf_count': cost, 'stratum': stratum,
                          'construction': 'polynomial_coordinate_map/1'}
        if cost > upper:
            raise ValueError('size stratum overshot; seed remains unadmitted')
        next_width = min(192, max(width+1, math.ceil(width*(lower+upper)/2/max(1, cost))))
        if next_width == previous or next_width == width:
            break
        previous, width = width, next_width
    raise ValueError('size stratum unreachable within supported width/power limits')


def audit_registry(*, samples=8, master_seed=20261023, assignments=None, seconds=120):
    """Regenerate small seeds and detect exact and renaming cross-split leaks."""
    if type(samples) is not int or not 1 <= samples <= 100:
        raise ValueError('samples must be from 1 to 100')
    if not math.isfinite(seconds) or not 0 < seconds <= 3600:
        raise ValueError('audit job must last at most one hour')
    registry = REGISTRY if assignments is None else assignments
    if set(registry) != set(TEMPLATES):
        raise ValueError('incomplete template assignment')
    groups, violations, owners, unresolved = {}, [], {}, []
    for name, info in registry.items():
        expected = groups.setdefault(REGISTRY[name]['relationship_group'], info['split'])
        if info['split'] != expected:
            violations.append({'kind': 'related_templates_cross_partitions', 'template': name})
    started = time.monotonic()
    checked = 0
    for name, info in registry.items():
        for index in range(samples):
            seed = int(digest_json({'version': VERSION, 'seed': master_seed, 'template': name, 'index': index})[:16], 16)
            left = seconds-(time.monotonic()-started)
            if left <= 0:
                unresolved.append({'template': name, 'index': index, 'reason': 'job_time_limit'})
                continue
            try:
                expr = scaled_expression(name, seed, 1)
                key = renaming_fingerprint(expr, seconds=min(5., left))
            except (ValueError, TimeoutError, kernel.ws.errors.TimeBudgetExceeded) as error:
                unresolved.append({'template': name, 'index': index, 'reason': type(error).__name__})
                continue
            checked += 1
            owner = owners.setdefault(key, (name, info['split']))
            if owner[1] != info['split']:
                violations.append({'kind': 'equivalence_family_cross_partitions', 'templates': [owner[0], name], 'fingerprint': key})
    return {'schema': 'template-isolation-audit/1', 'registry': registry_manifest(),
            'samples_per_template': samples, 'master_seed': master_seed, 'checked': checked,
            'violations': violations, 'unresolved': unresolved, 'passed': not violations and not unresolved,
            'elapsed_seconds': time.monotonic()-started,
            'scope': 'declared kinships plus exact Q-rational equivalence under all symbol renamings on sampled small seeds',
            'corpus_gate_met': False, 'source_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            'kernel': kernel.provenance()}
