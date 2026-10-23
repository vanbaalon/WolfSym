"""Small G1/G2/G3 families with split assignment before descendants exist."""

import random
from dataclasses import asdict, dataclass

from .. import kernel
from ..check import domain_conditions, verify
from ..contracts import Budget
from ..errors import ResourceLimit
from ..measures import leaf_count
from ..serialization import digest_json

VERSION = "scalar-generators/1"
GENERATORS = ("g1", "g2", "g3")
LIMITS = Budget(max_nodes=2000, max_terms=2000, max_coefficient_bits=8192)


@dataclass(frozen=True)
class GeneratorConfig:
    count: int = 2000
    seed: int = 20261023
    max_leaves: int = 200

    def __post_init__(self):
        for key, minimum, maximum in (("count", 1, 100_000), ("seed", 0, 2**63-1), ("max_leaves", 10, 1000)):
            value = getattr(self, key)
            if type(value) is not int or not minimum <= value <= maximum:
                raise ValueError(f"{key} must be an integer between {minimum} and {maximum}")

    def to_dict(self):
        return asdict(self)


def family_descriptor(seed, index):
    generator = GENERATORS[index % len(GENERATORS)]
    descriptor = {"version": VERSION, "master_seed": seed, "index": index, "generator": generator}
    family_id = digest_json(descriptor)
    bucket = int(family_id[:16], 16) % 100
    return {**descriptor, "family_id": family_id,
            "split": "train" if bucket < 80 else "validation" if bucket < 90 else "test"}


def _seed_expression(generator, rng, index):
    a, b, c, d, e, f = (rng.randint(1, 19) for _ in range(6))
    if generator == "g1":
        source = f"(x + {a}*y + {b})*(x - {c}*y + {d})*(x + {e}*z + {f})"
        compact = kernel.parse(source)
        return compact, [("compact", compact), ("expand", kernel.apply_operation(compact, "expand", max_terms=2000))], {
            "operation": "compact_product_then_expand", "source_core": kernel.core_text(compact)}
    if generator == "g2":
        source = (f"{a}/(m^2 - s) + {b}/(m^2 - t) + {c}/((m^2 - s)*(m^2 - t))"
                  f" + {d}/(s + {e}*t + {f}*m^2)")
        expression = kernel.parse(source)
        return None, [("propagators", expression), ("together", kernel.canonical_rational(expression))], {
            "operation": "propagator_sum", "source_core": kernel.core_text(expression)}
    kind = (index // 3) % 3
    if kind == 2:
        source = kernel.parse(f"1/({a} + x*({b} + y) + x^2*({c} + z))")
        expression = kernel.series_coefficient(source, kernel.parse("x"), 2)
        operation = "series_coefficient_x2_at_0"
    else:
        source = kernel.parse(f"(x + {a}*y + {b})^{2 + (c % 3)}/(x + {d}*y + {e})")
        expression = (kernel.differentiate(source, kernel.parse("x")) if kind == 0 else
                      kernel.jacobian_entry(source, kernel.parse("y")))
        operation = "diff_x" if kind == 0 else "jacobian_y"
    return None, [(operation, expression), ("together", kernel.canonical_rational(expression))], {
        "operation": operation, "source_core": kernel.core_text(source)}


def generate_family(arguments):
    config, index = arguments
    family = family_descriptor(config.seed, index)
    rng = random.Random(int(family["family_id"], 16))
    reference, variants, provenance = _seed_expression(family["generator"], rng, index)
    family["provenance"] = provenance
    rows, seen = [], set()
    original = variants[0][1]
    for variant, expr in variants:
        kernel.validate(expr, LIMITS)
        size = leaf_count(expr, LIMITS)
        if size > config.max_leaves:
            continue
        expression_digest = kernel.digest(expr)
        if expression_digest in seen:
            continue
        seen.add(expression_digest)
        check = verify(original, expr, budget=LIMITS)
        if not check.accepted:
            raise ValueError(f"generator equivalence check failed: {family['family_id']}")
        canonical_digest = kernel.digest(kernel.canonical_rational(expr))
        payload = {
            "schema": "synthetic-task/1", "purpose": "synthetic_research",
            "family_id": family["family_id"], "split": family["split"],
            "generator": family["generator"], "variant": variant,
            "expression_cbor": kernel.encode(expr), "digest": expression_digest,
            "canonical_digest": canonical_digest, "leaf_count": size,
            "conditions": list(domain_conditions(original, expr, LIMITS)),
            "reference_cbor": kernel.encode(reference) if reference is not None else None,
            "reference_complexity": leaf_count(reference, LIMITS) if reference is not None else None,
        }
        rows.append({"id": digest_json(payload), **payload})
    if not rows:
        raise ResourceLimit("family has no variant within max_leaves")
    return family, rows
