"""Generate evaluation-only structural fixtures, never training labels."""

import json
import random
from pathlib import Path

from wolfsymb_neural import kernel
from wolfsymb_neural.measures import leaf_count

ROOT = Path(__file__).resolve().parents[1]


def generate(count=240, seed=20261022):
    rng = random.Random(seed)
    seen, fixtures = set(), []
    while len(fixtures) < count:
        a, b, c = (rng.randint(1, 11) for _ in range(3))
        power = rng.randint(2, 6)
        source = rng.choice([
            f"(x + {a}*y + {b})^{power}",
            f"(x^{power} - {a})/(x + {b})",
            f"{a}/{b}*x + {c}*y^2 + z",
            f"1/(x + {a}) + 1/(y + {b})",
            f"(x + y)^{power}*(x - {a}*z)",
            f"(x^2 + {a}*x + {b})/(y^{power} + {c})",
            f"{a}*x^{power}*y^{c} + {b}*x*z + 1/{a}",
            f"(x + y + {a})/((x + {b})*(y + {c}))",
        ])
        expr = kernel.parse(source)
        key = kernel.digest(expr)
        if key in seen:
            continue
        seen.add(key)
        fixtures.append({"id": len(fixtures), "input_core": kernel.core_text(expr),
                         "full_form": kernel.fullform(expr), "leaf_count": leaf_count(expr)})
    return {"schema": "leaf-count-fixtures/1", "purpose": "evaluation_only",
            "seed": seed, "fixtures": fixtures}


if __name__ == "__main__":
    destination = ROOT / "tests/fixtures/leaf_counts.json"
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(json.dumps(generate(), indent=2) + "\n", encoding="utf-8")
    print(destination)
