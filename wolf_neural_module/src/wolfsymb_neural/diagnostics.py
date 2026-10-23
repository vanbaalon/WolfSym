"""Read-only system checks; optional accelerators are never imported."""

import importlib.metadata
import importlib.util
import platform
import sys

from . import __version__
from .serialization import SCHEMA


def system_report(*, mlx=False):
    dependencies = {}
    for name in ("wolfsymb", "wolfsymb-neural", "numpy", "mlx", "pytest", "setuptools"):
        try:
            dependencies[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            dependencies[name] = None
    try:
        from . import kernel

        parent = kernel.capability_report()
    except (ImportError, OSError, AttributeError) as error:
        parent = {"available": False, "reason": f"{type(error).__name__}: {error}"}
    report = {
        "schema": SCHEMA,
        "package_version": __version__,
        "python": platform.python_version(),
        "python_executable": sys.executable,
        "environment_scope": "current_python_environment",
        "python_supported": sys.version_info >= (3, 12),
        "platform": platform.platform(),
        "machine": platform.machine(),
        "apple_silicon": sys.platform == "darwin" and platform.machine() == "arm64",
        "dependencies": dependencies,
        "mlx_installed": importlib.util.find_spec("mlx") is not None,
        "kernel": parent,
        "ready": sys.version_info >= (3, 12) and parent["available"],
        "implemented": ["b0", "b1", "b2", "b3", "b4", "actions_v2", "trace_replay", "fraction_checker", "garden"],
        "native_search_available":False,
        "neural_policy_available": False,
        "neural_ranking_implemented": True,
        "neural_checkpoint_required": True,
        "numpy_inference_available": importlib.util.find_spec("numpy") is not None,
        "deadline_enforcement": "cooperative_between_native_calls",
    }
    if parent['available']:
        from .search.native import available
        report['native_search_available']=available()
    if mlx:
        from .backends.mlx_smoke import check_mlx

        report["mlx_smoke"] = check_mlx()
        report["ready"] = report["ready"] and report["mlx_smoke"]["passed"]
    return report
