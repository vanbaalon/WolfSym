"""Source-bound macro-actions; all equal occurrences of the target are rebuilt."""
from .. import kernel
from ..contracts import Action, ActionArguments, ACTION_V2, ACTION_V3, Budget, OPERATIONS
from ..errors import InvalidTrace, ResourceLimit, UnsupportedFragment
from ..serialization import digest_json

class StateCache:
    """Run-local owning memo. Failures and budget-limit results are never cached."""
    def __init__(self, budget, max_entries=8192, proposal_profile='legacy'):
        if proposal_profile not in ('legacy','audit'):raise ValueError('unknown proposal profile')
        self.budget, self.max_entries = budget, max_entries
        self.proposal_profile=proposal_profile
        self.recent=()
        self.snapshots, self.digests, self.operations, self.domains = {}, {}, {}, {}
        self.proposals = {}

    def subsets(self, node):
        if node not in self.proposals:
            result = subset_proposals(node, self.budget.max_subsets, syntactic=self.proposal_profile=='audit')
            if len(self.proposals) >= self.max_entries:
                self.proposals.clear()
            self.proposals[node] = result
        return self.proposals[node]

    def domain(self, expr, conditions):
        key=(expr,digest_json(conditions))
        if key not in self.domains:
            if len(self.domains)>=self.max_entries: self.domains.clear()
            self.domains[key]=domain_digest(expr,conditions,self.budget)
        return self.domains[key]

    def nodes(self, expr):
        if expr not in self.snapshots:
            nodes = kernel.validate(expr, self.budget)
            if len(self.snapshots) >= self.max_entries:
                self.snapshots.clear()
            self.snapshots[expr] = nodes
        return self.snapshots[expr]

    def digest(self, expr):
        if expr not in self.digests:
            if len(self.digests) >= self.max_entries:
                self.digests.clear()
            self.digests[expr] = kernel.digest(expr)
        return self.digests[expr]

    def transform(self, target, action, deadline=None):
        key = (target, action.version, action.operation, action.arguments)
        if key not in self.operations:
            options = {'max_degree': self.budget.max_power, 'budget': self.budget, 'deadline': deadline} if action.operation == 'horner' else {}
            value = kernel.transform(target, action.operation, action.arguments, self.budget.max_terms, **options)
            # Congruence: replacing every occurrence of an equal rational
            # subtree preserves the surrounding expression. Cache only a
            # successful, exactly checked transformation, never a failure.
            if target != value:
                verdict=kernel.equivalent(target,value)['value']
                if verdict is None:
                    from ..errors import UnsupportedFragment, ResourceLimit
                    raise ResourceLimit('undecided_exact_equality')
                if verdict is not True:
                    from ..errors import UnsupportedFragment, VerificationError
                    raise VerificationError('local transformation failed exact equality')
            if len(self.operations) >= self.max_entries:
                self.operations.clear()
            self.operations[key] = value
        return self.operations[key]

def domain_digest(expr, conditions=(), budget=None):
    items = {item['digest']: item for item in (*conditions, *kernel.conditions(expr, budget or Budget()))}
    return digest_json([items[key] for key in sorted(items)])

def subset_proposals(node, maximum, *, syntactic=False):
    terms, groups = list(node.args), {}
    for index, term in enumerate(terms):
        denominator = kernel.ws.denominator(term)
        if not syntactic:denominator=kernel.ws.factor(denominator)
        factors = denominator.args if denominator.kind == 'mul' else [denominator]
        for factor in factors:
            if syntactic and factor.kind=='pow':factor=factor.args[0]
            if factor != 1:
                groups.setdefault((0, kernel.digest(factor)), []).append(index)
        for symbol in kernel.symbols(term):
            groups.setdefault((1, kernel.digest(symbol)), []).append(index)
    subsets, seen = [], set()
    def append(indices):
        subset = tuple(sorted(set(indices)))
        if len(subset) < 2 or subset in seen:
            return True
        seen.add(subset)
        if len(subsets) >= maximum:
            return False
        subsets.append(subset)
        return True
    for priority in (0, 1):
        for indices in sorted({tuple(value) for key, value in groups.items() if key[0] == priority}):
            if not append(indices):
                return subsets, False
    for i in range(len(terms)):
        for j in range(i + 1, len(terms)):
            if not append((i, j)):
                return subsets, False
    return subsets, True

def enumerate_actions(expr, *, budget=None, root_only=False, deadline=None, memo=None, conditions=()):
    budget = budget or Budget()
    memo = memo or StateCache(budget)
    candidates = [node for node in reversed(memo.nodes(expr)) if node.kind in {'add', 'mul', 'pow'}]
    if memo.proposal_profile=='audit':
        sizes={}
        for node in memo.nodes(expr):sizes[node]=min(1000000000,1+sum(sizes[c] for c in node.args))
        candidates.sort(key=lambda n:(0 if n==expr else 1 if n in memo.recent else 2,-sizes[n],memo.digest(n)))
    if root_only:
        candidates = candidates[:1] if candidates and candidates[0] == expr else []
    complete = len(candidates) <= budget.max_candidates
    source, actions = memo.digest(expr), []
    domain = memo.domain(expr, conditions) if budget.catalogue != 'v1' else ''
    version = ACTION_V3 if budget.catalogue == 'v3' else ACTION_V2
    for node in candidates[:budget.max_candidates]:
        if deadline:
            deadline()
        target = memo.digest(node)
        def action(operation, arguments=ActionArguments()):
            if budget.catalogue == 'v1':
                actions.append(Action(source, target, operation))
            else:
                actions.append(Action(source, target, operation, version, arguments, domain))
        for operation in OPERATIONS:
            action(operation)
        if budget.catalogue == 'v1':
            continue
        action('factor_content')
        if budget.catalogue == 'v3':
            # Keep the new primitive reachable before the bounded subset list.
            for symbol in kernel.symbols(node):
                try:
                    kernel.polynomial_degree(node, symbol, budget.max_power, nodes=memo.nodes(node), deadline=deadline)
                except UnsupportedFragment:
                    continue
                except ResourceLimit:
                    complete = False
                    continue
                action('horner', ActionArguments(variable=memo.digest(symbol)))
        if node.kind == 'add':
            subsets, all_subsets = memo.subsets(node)
            complete &= all_subsets
            for subset in subsets:
                action('merge_terms', ActionArguments(subset=subset, inner_op='together'))
        for part in ('num', 'den'):
            for inner in ('factor', 'expand', 'factor_content', 'together'):
                action(part, ActionArguments(inner_op=inner))
        denominator_symbols = set(kernel.symbols(kernel.ws.denominator(node)))
        for symbol in kernel.symbols(node):
            variable = memo.digest(symbol)
            if symbol in denominator_symbols:
                action('apart', ActionArguments(variable=variable))
            else:
                for coefficient in ('', 'factor', 'together'):
                    action('collect', ActionArguments(variable=variable, coeff_op=coefficient))
    return tuple(actions), complete

def execute(expr, action, *, budget=None, deadline=None, memo=None, conditions=()):
    budget = budget or Budget()
    memo = memo or StateCache(budget)
    if deadline:
        deadline()
    if memo.digest(expr) != action.source:
        raise InvalidTrace('stale action source')
    if action.version == ACTION_V3 and budget.catalogue != 'v3':
        raise InvalidTrace('v3 action requires catalogue v3')
    if action.version in {ACTION_V2, ACTION_V3} and action.domain_digest != memo.domain(expr, conditions):
        raise InvalidTrace('action domain conditions mismatch')
    target = next((node for node in memo.nodes(expr) if memo.digest(node) == action.target), None)
    if target is None:
        raise InvalidTrace('action target is absent from source')
    if target.kind not in {'add', 'mul', 'pow'}:
        raise InvalidTrace('target is not an actionable node')
    result=kernel.replace(expr,target,memo.transform(target,action,deadline))
    if action.version==ACTION_V3 and not kernel.domain_implied(expr,result,budget,conditions,deadline):
        raise UnsupportedFragment('operation introduces an unproved denominator condition')
    return result
