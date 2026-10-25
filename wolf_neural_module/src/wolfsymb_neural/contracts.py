"""Experimental contracts; IDs bind exact structure, context and action version."""

from dataclasses import asdict, dataclass, field
from math import isfinite
from typing import Any

from .serialization import SCHEMA, digest_json

ACTION_VERSION = "rational-macros/1"
CHECKER_VERSION = "fraction-sampling/1"
OPERATIONS = ("factor", "cancel", "together", "expand")
ACTION_V2 = "rational-macros/2.1"
OPERATIONS_V2 = OPERATIONS + ("factor_content", "merge_terms", "num", "den", "collect", "apart")
ACTION_V3 = "rational-macros/3"
OPERATIONS_V3 = OPERATIONS_V2 + ("horner",)
MEASURES = ("leaf_count", "dag_size", "term_count", "depth")


def _integer(name, value, minimum):
    if type(value) is not int or value < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}")


@dataclass(frozen=True)
class Budget:
    seconds: float = 1.0
    max_states: int = 64
    max_actions: int = 256
    max_depth: int = 6
    max_candidates: int = 64
    max_nodes: int = 10_000
    max_terms: int = 10_000
    max_coefficient_bits: int = 16_384
    max_power: int = 256
    growth_factor: float = 4.0
    catalogue: str = "v1"
    max_subsets: int = 64

    def __post_init__(self):
        for name in ("seconds", "growth_factor"):
            value = getattr(self, name)
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not isfinite(value):
                raise ValueError(f"{name} must be finite")
        if self.seconds < 0 or self.growth_factor < 1:
            raise ValueError("seconds must be >= 0 and growth_factor >= 1")
        for name in ("max_states", "max_actions", "max_depth", "max_candidates"):
            _integer(name, getattr(self, name), 0)
        for name in ("max_nodes", "max_terms", "max_coefficient_bits", "max_power"):
            _integer(name, getattr(self, name), 1)
        _integer("max_subsets", self.max_subsets, 0)
        if self.max_subsets>64: raise ValueError('max_subsets must be <= 64')
        if self.catalogue not in {"v1", "v2", "v3"}:
            raise ValueError("catalogue must be v1, v2 or v3")


@dataclass(frozen=True)
class Goal:
    measure: str = "leaf_count"
    required_form: str | None = None

    def __post_init__(self):
        if self.measure not in MEASURES:
            raise ValueError(f"unknown measure {self.measure!r}; choose from {MEASURES}")
        if self.required_form not in {None, "common_denominator_factored"}:
            raise ValueError("unsupported required form")

    @property
    def digest(self):
        fields = {"measure": self.measure}
        if self.required_form is not None:
            fields["required_form"] = self.required_form
        return digest_json({"schema": SCHEMA, "measure_version": "complexity/1", **fields})


@dataclass(frozen=True)
class ActionArguments:
    subset: tuple[int, ...] = ()
    variable: str = ""
    inner_op: str = ""
    coeff_op: str = ""

    def __post_init__(self):
        if not isinstance(self.subset, tuple) or any(type(i) is not int or i < 0 for i in self.subset) or tuple(sorted(set(self.subset))) != self.subset:
            raise ValueError("subset must contain sorted distinct nonnegative term indices")
        if self.variable and (len(self.variable) != 64 or any(c not in "0123456789abcdef" for c in self.variable)):
            raise ValueError("invalid variable digest")
        if self.inner_op not in {"", *OPERATIONS, "factor_content"} or self.coeff_op not in {"", "factor", "together"}:
            raise ValueError("unsupported inner/coefficient operation")

    def to_dict(self):
        return {**asdict(self), "subset": list(self.subset)}


@dataclass(frozen=True)
class Action:
    source: str
    target: str
    operation: str
    version: str = ACTION_VERSION
    arguments: ActionArguments = field(default_factory=ActionArguments)
    domain_digest: str = ""

    def __post_init__(self):
        operations = {ACTION_VERSION: OPERATIONS, ACTION_V2: OPERATIONS_V2, ACTION_V3: OPERATIONS_V3}
        if self.version not in operations or self.operation not in operations[self.version]:
            raise ValueError("unsupported action version or operation")
        if not isinstance(self.arguments, ActionArguments):
            raise ValueError("expected typed action arguments")
        if self.version == ACTION_VERSION and (self.arguments != ActionArguments() or self.domain_digest):
            raise ValueError("legacy actions cannot carry v2 arguments")
        if self.version in {ACTION_V2, ACTION_V3}:
            if len(self.domain_digest) != 64 or any(c not in "0123456789abcdef" for c in self.domain_digest):
                raise ValueError("invalid domain digest")
            a = self.arguments
            if self.operation == "merge_terms":
                if len(a.subset) < 2 or a.inner_op != "together" or a.variable or a.coeff_op:
                    raise ValueError("merge_terms requires a subset and together")
            elif a.subset:
                raise ValueError("subset only applies to merge_terms")
            if self.operation in {"collect", "apart", "horner"} and not a.variable:
                raise ValueError("operation requires a variable")
            if self.operation not in {"collect", "apart", "horner"} and a.variable:
                raise ValueError("unexpected variable")
            if self.operation != "collect" and a.coeff_op:
                raise ValueError("unexpected coefficient operation")
            if self.operation in {"num", "den"} and a.inner_op not in OPERATIONS + ("factor_content",):
                raise ValueError("numerator/denominator action requires an inner operation")
            if self.operation not in {"merge_terms", "num", "den"} and a.inner_op:
                raise ValueError("unexpected inner operation")
        for value in (self.source, self.target):
            if not isinstance(value, str) or len(value) != 64 or any(c not in "0123456789abcdef" for c in value):
                raise ValueError("action digests must be lowercase SHA-256 hex")

    @property
    def id(self):
        return digest_json({"schema": SCHEMA, **self._payload()})

    def _payload(self):
        result = {key: getattr(self, key) for key in ("source", "target", "operation", "version")}
        if self.version in {ACTION_V2, ACTION_V3}:
            result.update(arguments=self.arguments.to_dict(), domain_digest=self.domain_digest)
        return result

    def to_dict(self):
        return {**self._payload(), "id": self.id}

    @classmethod
    def from_dict(cls, data):
        if not isinstance(data, dict):
            raise ValueError("invalid action")
        expected = {"source", "target", "operation", "version", "id"}
        if data.get("version") in {ACTION_V2, ACTION_V3}:
            expected |= {"arguments", "domain_digest"}
        if set(data) != expected:
            raise ValueError("invalid action fields")
        payload = {key: value for key, value in data.items() if key != "id"}
        if "arguments" in payload:
            args = dict(payload["arguments"])
            args["subset"] = tuple(args["subset"])
            payload["arguments"] = ActionArguments(**args)
        action = cls(**payload)
        if action.id != data["id"]:
            raise ValueError("action ID mismatch")
        return action


@dataclass(frozen=True)
class Check:
    accepted: bool
    kernel_verdict: str
    trust: str
    independent: str
    samples: int
    reason: str | None = None
    checker_version: str = CHECKER_VERSION


@dataclass(frozen=True)
class Step:
    action: Action
    after: str

    def to_dict(self):
        return {"action": self.action.to_dict(), "after": self.after}


@dataclass
class Statistics:
    states_expanded: int = 0
    max_depth_expanded: int = 0
    max_depth_reached: int = 0
    cached_noops_skipped: int = 0
    identity_results: int = 0
    distinct_children: int = 0
    pending_queued: int = 0
    pending_peak: int = 0
    pending_discarded: int = 0
    baseline_reserved_actions: int = 0
    controller_calls: int = 0
    controller_skips: int = 0
    controller_abstentions: int = 0
    oracle_hits: int = 0
    handoff_status: str = "disabled"
    handoff_actions: int = 0
    handoff_seconds: float = 0.0
    handoff_scored: int = 0
    handoff_repriced: int = 0
    handoff_reason: str = ""
    attempt_timeouts: int = 0
    prepare_timeouts: int = 0
    check_timeouts: int = 0
    retry_deferred: int = 0
    retry_discarded: int = 0
    retry_pending_peak: int = 0
    attempt_retries: int = 0
    retry_successes: int = 0
    retry_improvements: int = 0
    denominator_calls: int = 0
    denominator_cache_hits: int = 0
    attempt_overrun_seconds: float = 0.0
    actions_attempted: int = 0
    states_checked: int = 0
    duplicate_states: int = 0
    operation_failures: int = 0
    enumeration_complete: bool = True
    pruning: bool = False
    elapsed_seconds: float = 0.0
    kernel_seconds: float = 0.0
    apply_call_seconds: float = 0.0
    kernel_timing: str = "operation_call"
    checker_seconds: float = 0.0
    orchestration_seconds: float = 0.0
    network_seconds: float = 0.0
    failures: list[dict] = field(default_factory=list)
    improvements: list[dict] = field(default_factory=list)
    verified_improvements: list[dict] = field(default_factory=list)
    budget_limit: str | None = None
    native_call_overrun_seconds: float = 0.0
    budget_overrun_seconds: float = 0.0
    native_search_allowance_seconds: float = 0.0
    decision_trace: dict | None = None
    independent_check_calls: int = 0
    independent_check_seconds: float = 0.0
    callback_check_calls: int = 0
    callback_check_seconds: float = 0.0
    admission_handoff_calls: int = 0
    admission_handoff_seconds: float = 0.0


@dataclass(frozen=True)
class SimplifyResult:
    value: Any
    trace: tuple[Step, ...]
    complexity_before: int
    complexity_after: int
    check: Check
    conditions: tuple[dict, ...]
    stats: Statistics
    stop_reason: str
    goal: Goal
    strategy: str
    search_complete: bool
    source_cbor: str
    source_digest: str
    budget: Budget
    goal_satisfied: bool = True
    optimality: str = "not_claimed"
    best_checked_cbor: str | None = None

    def to_dict(self):
        from . import kernel

        return {
            "schema": SCHEMA,
            "value": kernel.text(self.value),
            "output_cbor": kernel.encode(self.value),
            "output_digest": kernel.digest(self.value),
            "source_cbor": self.source_cbor,
            "source_digest": self.source_digest,
            "trace": [step.to_dict() for step in self.trace],
            "complexity_before": self.complexity_before,
            "complexity_after": self.complexity_after,
            "check": asdict(self.check),
            "conditions": list(self.conditions),
            "stats": asdict(self.stats),
            "stop_reason": self.stop_reason,
            "goal": asdict(self.goal),
            "goal_digest": self.goal.digest,
            "budget": asdict(self.budget),
            "strategy": self.strategy,
            "search_complete": self.search_complete,
            "goal_satisfied": self.goal_satisfied,
            "optimality": self.optimality,
            "best_checked_cbor": self.best_checked_cbor or kernel.encode(self.value),
            "search_trust": "heuristic",
            "domain_semantics": "rational_functions_on_recorded_input_domain",
            "model_digest": None,
            "fallback_reason": "no_model_requested",
        }
