# Kernel tools for search and learning

These functions serve simplifier search, training-data generation and learned policies (the neural simplifier module, `wolf_neural_module/`). They are exact and deterministic, use only the L0 builders, and never change kernel semantics. Every function is available from Python (`wolfsymb.*`) and from C++ (`cpp/tools/tools.hpp`), so a C++ runtime built into `wolfsymb._core` can call them directly.

## Addressing subexpressions

| Function | Contract |
|---|---|
| `Expr.args` | The argument view. A sum lists its constant (if nonzero) and then its terms with their coefficients, in canonical order. A product lists its coefficient (if not 1) and then its factors. Powers and calls list their operands. |
| `subexpr(e, path)` | The node reached by following indices into `args`; an empty path gives `e` itself. |
| `replace_at(e, path, v)` | Replaces **only that occurrence**; the spine above it is rebuilt through L0. In contrast, `replace(e, old, new)` replaces every occurrence of a subtree. |
| `rebuild(like, args)` | Builds a node of the same kind as `like` from a new argument list. |

## Measures and identity

| Function | Contract |
|---|---|
| `leaf_count(e)` | Mathematica's `LeafCount` of the expression's own structure, which is its held FullForm (`to_mathematica(e, full_form=True)`). Heads count as leaves; `Rational[p, q]` and `Complex[a, b]` are decomposed; `exp(x)` is `Power[E, x]`. Verified on 40 random cases against `LeafCount[ToExpression[ff, InputForm, Hold]] - 1`. On real rational expressions it equals the `args`-based count used by `wolfsymb_neural.measures`. Where Mathematica's evaluation would restructure (for example by distributing `-(a + b)`), Mathematica's count differs. |
| `digest(e)` | SHA-256 (hex) of `"wolfsymb-digest-v1"` followed by the schema-1 CBOR encoding. It covers structure, exact numbers, symbol names and assumptions, function heads and context settings. Equal L0 forms in equal contexts give equal digests in every process and on every platform. |
| `stats(e)` | One traversal, no rendering. Returns `unique_nodes`, `tree_size`, `depth`, `term_count`, `leaf_count`, `rational_in_symbols`, `polynomial`, `gaussian`, `max_coefficient_bits`, `symbols`, `calls`. |
| `poly_info(e, variables=None)` | Degree per variable, total degree, term count, coefficient height in bits, rational content, and whether all coefficients are numeric. The input is expanded first (an already-expanded input is returned unchanged). |

## Operations (macro-actions)

| Function | Contract |
|---|---|
| `expand`, `together`, `cancel`, `factor` | As in `semantics.md` §5. |
| `factor_terms(e)` | Pulls out the rational content and common monomial: `6x^2 + 4x → 2x(3x + 2)`. The leading term's coefficient becomes positive. |
| `collect(e, vars, coeff_transform=None)` | Like Mathematica's `Collect`, nested in the order of `vars`. `coeff_transform` is one of `"together"`, `"cancel"`, `"factor"`, `"expand"`, `"factor_terms"`. |
| `apart(e, v)` | Partial fractions in `v` over ℚ, like Mathematica's `Apart`; other symbols are coefficients. Factors have a positive leading coefficient in `v`, and numerators have their rational content pulled out. |
| `numerator(e)`, `denominator(e)` | Of the canonical rational form, both with integer coefficients. |
| `merge_terms(e, indices, op, variable=None)` | Applies `op` to the sum of the selected `args` of a sum and rebuilds the sum. `op` is one of `together`, `cancel`, `factor`, `expand`, `factor_terms`, `apart`, `collect`; the last two need `variable`. At least two distinct indices are required. |
| `apply_op(e, op, variable=None)` | Any of the operations above, by name. |

**L0 caveat:** a numeric multiple of a sum is flattened into an enclosing sum (ADR-003). So `merge_terms` with `factor_terms` on a subset of a larger sum gives back the original terms; it is a neutral move.

## Form predicates (goal conditions)

`is_expanded`, `is_together`, `is_factored`, `is_collected(e, vars)`, `is_apart(e, v)`. Each compares the expression with the canonical result of its operation.

## Simplification search

`simplify(e, propose=None, estimate=None, measure="leaf_count", budget=None, max_states=200, max_candidates=64, patience=50, report=False)` runs a deterministic best-first search over exact moves and returns the simplest form it found, as an `Expr`. `report=True` returns the full search report instead. The search is also available in C++ (`cpp/tools/simplify.hpp`).

- **Moves** are dicts `{"path", "op", "indices", "inner_op", "var", "prior"}`. The search applies `op` at `subexpr(e, path)`. For `op == "merge_terms"` it applies `inner_op` to the chosen `indices` of that sum.
  - **Accepted operations.** Only value-preserving operations are accepted: `expand`, `together`, `cancel`, `factor`, `factor_terms`, `apart`, `collect`, `merge_terms`, `assumptions` and `trig_sin`/`trig_cos`/`trig_sinh`/`trig_cosh`. Anything else raises `UnsupportedDomainError`.
  - **`assumptions`** applies the rules justified by the symbols' declarations: √ and log of quantities known positive or negative, exp(log z) = z, and log(exp z) = z for real z.
  - **The `trig_*` moves** apply sin² + cos² = 1 and cosh² − sinh² = 1, rewriting powers of one function by the other, then expanding.
- **`default_actions(e, max_candidates)`** lists the kernel's own candidates, starting with the whole-expression moves.
  - `assumptions` is offered when a symbol has declarations or exp/log occur; the Pythagorean moves when squares of trigonometric or hyperbolic functions occur.
  - Then, breadth-first from the root, it lists the five global operations at each sum, product and power. At sums it adds `apart` and `collect` in up to three symbols, plus pairwise `merge_terms` of terms that are fractions or share a symbol.
  - **`apply_action(e, a)`** applies one move with exactly the search's semantics.
- **Strategy hook.**
  - `propose(state)` returns the moves to try from a state. An empty list or `None` falls back to the defaults.
  - `estimate(state)` is added to the cost when ordering the frontier.
  - Ties are broken by `prior`, higher first, then by insertion order.
  - The strategy only ranks moves; the kernel executes and records every step.
  - Exceptions raised in a strategy propagate to the caller.
- **Measures:** `leaf_count`, `tree_size`, `dag_size`, `term_count`, `depth` (see also `measure(e, name)`).
- **Report** (`report=True`): `{"value", "cost_before", "cost_after", "trace", "states", "status", "trust", "conditions"}`.
  - `trace` lists `{"action", "result", "cost"}` steps from the input to `value`. Replaying it with `apply_action` reproduces each `result`.
  - `status` is `"complete"` when the frontier was exhausted, `"stalled"` after `patience` expansions without improvement, `"budget"` when `max_states` ran out, or `"time"` after the hard wall-clock abort.
  - `trust` is `"certified"`: every step is an exact kernel operation.
  - `conditions` lists the factors whose nonvanishing the result assumes: denominators cancelled along the way, such as x − 1 for (x² − 1)/(x − 1) → x + 1.
- **Determinism.** The search is bounded by states, not by time, so equal inputs give equal results and traces on every machine (with deterministic strategies). `budget=Budget(seconds=s)` is only a hard abort, 60 s by default, and it shows up as status `"time"`.

## Verification

`evaluate_mod(e, vars, points, p)` evaluates a rational expression at many points modulo a prime `p < 2^62`. The result is `None` where a denominator vanishes mod p. `I` needs `p ≡ 1 (mod 4)`. Calls, constants and non-integer powers raise `UnsupportedDomainError`. Use it for fast per-step checks; `equivalent` remains the exact decision.

## Budgets and interruption

- `with time_limit(seconds):` sets a per-thread deadline for kernel calls; a nested limit can only shorten an outer one. Kernel loops check it and raise `TimeBudgetExceeded` (code `E_BUDGET_TIME`).
- `budget=Budget(seconds=...)` does the same for one call of `simplify`, `together`, `cancel`, `factor`, `gcd_poly`, `expand`, `equivalent`, `collect`, `apart`, `merge_terms`, `apply_op`, `numerator`, `denominator` and `factor_terms`.
- `interrupt_all()` makes every running operation, in any thread, stop at its next check.
- `with abort_scope(controller):` stops only one calculation when `controller.abort()` is called (from any thread) and keeps the session; see [abort and continuation](abort-and-continue.md).
- The checks are cooperative: a single large FLINT call (one big product or factorisation) runs to completion.

## Self-description

`capabilities()` reports the installed version, the digest scheme, the serialisation schema, which functions exist, whether the neural runtime is built in (`wolfsymb._core.neural`), the properties of the abort API, and the known limits. Help on any of these functions: `help(name)` ([help and errors](help-and-errors.md)); their reference pages are in the [core guide](reference/guide-core.md) and the [polynomials guide](reference/guide-polynomials.md).

## Building the neural runtime into the kernel

```sh
uv pip install -e . -C cmake.define.WOLFSYMB_WITH_NEURAL=ON
```

- This compiles `wolf_neural_module/cpp` (target `wolfsymb_neural_rt`, a static library that links `wolfsymb_core`) into `wolfsymb._core` as the submodule `neural`.
- There is one kernel instance, so `Expr` values passed in and out keep their nodes (`==` is pointer equality).
- Python wraps each returned value in a new object, so test with `==`, not `is`.
- The option is off by default, and the kernel builds unchanged without it.
