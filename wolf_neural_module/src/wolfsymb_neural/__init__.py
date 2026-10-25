"""Exact-kernel simplification research; no ML runtime is required."""

from .contracts import Budget, Goal

__version__ = "0.1.0.dev0"
__all__ = ["Budget", "Goal", "simplify", "__version__"]


def simplify(expr, *, goal=None, budget=None, strategy="b2", model=None, backend="auto", handoff=None, attempt_limit=None):
    """Return the best checked form found by an explicitly selected search.

    ``b0`` preserves the input, ``b1`` sweeps root operations, and ``b2``
    explores subexpressions with best-first search. B3 uses PUCT and B4
    enumerates the configured finite depth. Neural checkpoints are explicitly
    selected engineering models; algebra and endpoint checks remain exact.
    """
    if handoff is not None and (strategy != 'neural' or backend == 'python'):
        raise ValueError('handoff requires native neural search and a compatible checkpoint')
    if attempt_limit is not None and (strategy not in ('b2','neural') or backend=='python'):
        raise ValueError('attempt limits require native B2 or neural search')
    if strategy == "neural":
        from time import monotonic
        started = monotonic()
        if model is None: raise ValueError("strategy='neural' requires a compatible checkpoint")
        if backend not in {"auto", "python", "native"}:
            raise ValueError("backend must be auto, python or native")
        from .learning.controller import ControllerPolicy
        from .serialization import load_json
        from pathlib import Path
        controller = isinstance(model, ControllerPolicy)
        if not controller and isinstance(model,(str,Path)):
            try:
                manifest=load_json(Path(model)/'checkpoint.json')
                controller=isinstance(manifest,dict) and manifest.get('schema') in ('arithmetic-controller/2','arithmetic-controller/3','arithmetic-controller/4')
            except (OSError,ValueError): pass
        if controller:
            from .learning.controller import search
            return search(expr,model=model,goal=goal,budget=budget,backend=backend,_started=started,handoff=handoff,attempt_limit=attempt_limit)
        if handoff is not None:raise ValueError('handoff requires a compatible arithmetic-controller checkpoint')
        if attempt_limit is not None:raise ValueError('attempt limits require a native arithmetic-controller checkpoint')
        if backend == "native":
            raise ValueError("native neural inference is not implemented; select auto or python")
        from .learning.search import search
        return search(expr, goal=goal or Goal(), budget=budget or Budget(), model=model, _started=started)
    if model is not None:
        raise ValueError("a checkpoint requires strategy='neural'")
    if backend not in {"auto", "python", "native"}:
        raise ValueError("backend must be auto, python or native")
    from .search.native import available
    if attempt_limit is not None and not available((budget or Budget()).catalogue):raise ValueError('attempt limits require the optional native runtime')
    if strategy == "b3":
        if backend == "native" or (backend == "auto" and available((budget or Budget()).catalogue)):
            from .search.native import search
        else:
            from .search.mcts import search
    elif backend == "native" or (backend == "auto" and available((budget or Budget()).catalogue)):
        from .search.native import search
    else:
        from .search.baselines import search

    options={'attempt_limit':attempt_limit} if attempt_limit is not None else {}
    return search(expr, goal=goal or Goal(), budget=budget or Budget(), strategy=strategy,**options)
