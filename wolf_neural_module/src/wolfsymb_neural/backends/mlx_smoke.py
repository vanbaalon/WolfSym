"""Explicit opt-in GPU/gradient/portable-weight checks, independent of search."""

import importlib.metadata
import tempfile
import time
from pathlib import Path


def check_mlx():
    started = time.monotonic()
    try:
        import mlx.core as mx
        import numpy as np
    except (ImportError, OSError) as error:
        return {"available": False, "passed": False, "reason": str(error)}
    try:
        source = np.arange(16, dtype=np.float32).reshape(4, 4)
        with mx.stream(mx.gpu):
            array = mx.array(source)
            product = array @ array.T
            gradient = mx.grad(lambda values: mx.sum(values * values))(mx.array([1., 2.]))
            mx.eval(product, gradient)
        matrix_passed = bool(np.allclose(np.asarray(product), source @ source.T, rtol=1e-6, atol=1e-6))
        gradient_passed = gradient.tolist() == [2.0, 4.0]
        with tempfile.TemporaryDirectory(prefix="wsn-mlx-") as directory:
            path = Path(directory) / "smoke.safetensors"
            mx.save_safetensors(str(path), {"weight": array})
            weights = mx.load(str(path))
            reload_passed = bool(mx.array_equal(weights["weight"], array).item())
        return {
            "available": True, "passed": matrix_passed and gradient_passed and reload_passed,
            "mlx_version": importlib.metadata.version("mlx"),
            "numpy_version": importlib.metadata.version("numpy"),
            "device": mx.device_info(), "execution_device": "gpu",
            "matrix_parity": matrix_passed, "gradient": gradient_passed,
            "safetensors_reload": reload_passed,
            "active_memory_bytes": mx.get_active_memory(), "peak_memory_bytes": mx.get_peak_memory(),
            "elapsed_seconds": time.monotonic() - started,
        }
    except Exception as error:
        return {"available": True, "passed": False, "reason": f"{type(error).__name__}: {error}"}
