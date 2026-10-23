import importlib.util
import platform

import pytest


@pytest.mark.skipif(platform.system() != "Darwin" or platform.machine() != "arm64" or
                    importlib.util.find_spec("mlx") is None, reason="optional Apple Silicon MLX backend")
def test_gpu_gradient_and_safe_weight_round_trip():
    from wolfsymb_neural.backends.mlx_smoke import check_mlx

    report = check_mlx()
    assert report["passed"], report
    assert report["execution_device"] == "gpu"
    assert report["matrix_parity"] and report["gradient"] and report["safetensors_reload"]
