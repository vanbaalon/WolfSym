"""The examples in examples/ run without errors."""

import pathlib
import runpy
import sys

import pytest

EXAMPLES = sorted((pathlib.Path(__file__).parents[2] / "examples").glob("*.py"))


@pytest.mark.parametrize("path", EXAMPLES, ids=[p.stem for p in EXAMPLES])
def test_example_runs(path, capsys, monkeypatch, tmp_path):
    if path.stem in ("visual_system", "graphics_primitives", "graphics_composition", "graphics_2d", "graphics_interaction", "graphics_3d", "graphics_advanced3d", "graphics_complex", "graphics_algebra", "graphics_release"):
        # The gallery CLI writes artifacts; keep those in the test's temp directory.
        argv = [str(path), "--output", str(tmp_path)]
        if path.stem in ("graphics_complex", "graphics_algebra", "graphics_release"):
            argv.append("--vector-previews")
        monkeypatch.setattr(sys, "argv", argv)
    runpy.run_path(str(path), run_name="__main__")
    assert capsys.readouterr().out
