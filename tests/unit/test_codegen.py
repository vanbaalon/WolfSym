"""Code generation and compiled batch evaluation (M4)."""

import os
import shutil
import subprocess

import pytest

import wolfsymb as ws
from wolfsymb.codegen import compile, generate_code

np = pytest.importorskip("numpy")
pytestmark = pytest.mark.skipif(shutil.which("cc") is None, reason="no C compiler")

x, y, z = ws.symbols("x y z")


def reference(exprs, point, syms):
    return [complex(ws.evaluate(ws.substitute(e, dict(zip(syms, map(ws.number, point)))), backend="arb", digits=20))
            for e in exprs]


def test_values_and_jacobian_match_exact_evaluation():
    exprs = [ws.sin(x * y) + x**3 / y, ws.exp(-x) * ws.sqrt(y) - ws.atan(x * z), (x + y + z) ** 7 / (1 + z**2)]
    f = compile(exprs, [x, y, z], jacobian=True)
    pts = [(1, 2, 3), (-2, 5, 1)]
    vals, jac = f(np.array(pts, dtype=float))
    for p, v in zip(pts, vals):
        ref = reference(exprs, p, [x, y, z])
        assert np.allclose(v, [r.real for r in ref], rtol=1e-13)
    J = ws.jacobian(exprs, [x, y, z])
    for p, jm in zip(pts, jac):
        for i in range(3):
            ref = reference(J[i], p, [x, y, z])
            assert np.allclose(jm[i], [r.real for r in ref], rtol=1e-12)


def test_shared_subexpressions_are_computed_once():
    big = (x + y) ** 2
    exprs = [ws.sin(big) + big, ws.cos(big) * big]
    assert ws._core.codegen_operation_count(exprs, [x, y]) <= 8


def test_complex_evaluation():
    f = compile([ws.sqrt(x) * ws.log(y) + ws.I * x], [x, y], complex=True)
    v = f([[-1 + 0j, 2j]])
    ref = reference([ws.sqrt(x) * ws.log(y) + ws.I * x], (-1, 2 * ws.I), [x, y])
    assert abs(v[0, 0] - ref[0]) < 1e-12


def test_batch_and_threads_agree():
    f = compile([ws.sin(x) * ws.exp(y) + x * y], [x, y])
    pts = np.random.default_rng(1).random((50000, 2))
    a = f(pts, threads=1)
    b = f(pts, threads=4)
    assert np.array_equal(a, b)


def test_errors():
    with pytest.raises(ws.errors.UnsupportedDomainError):
        generate_code([x + z], [x])  # z is not an input
    with pytest.raises(ws.errors.UnsupportedDomainError):
        generate_code([ws.I * x], [x])  # complex needs complex=True
    f = ws.function("f", 1)
    with pytest.raises(ws.errors.UnsupportedDomainError):
        generate_code([f(x)], [x])


@pytest.mark.skipif(shutil.which("c++") is None, reason="no C++ compiler")
def test_cuda_kernel_runs_on_cpu_through_a_shim(tmp_path):
    exprs = [ws.sin(x * y) + x**2, ws.exp(y) / (1 + x**2)]
    src = generate_code(exprs, [x, y], target="cuda")
    shim = tmp_path / "shim.cpp"
    shim.write_text(
        "#include <cmath>\n#include <cstdio>\nusing namespace std;\n"
        "#define __global__\n#define __restrict__\n"
        "struct Dim { long x; }; static Dim blockIdx{0}, blockDim{1}, threadIdx{0};\n"
        + src.replace('extern "C" ', "")
        + "int main() { double in[4] = {0.5, 2.0, -1.0, 3.0}, out[4];\n"
        "  for (long k = 0; k < 2; ++k) { threadIdx.x = k; ws_eval(in, out, 2); }\n"
        "  for (int i = 0; i < 4; ++i) printf(\"%.17g\\n\", out[i]); }\n")
    exe = tmp_path / "shim"
    subprocess.run(["c++", "-O1", "-o", str(exe), str(shim)], check=True)
    got = [float(v) for v in subprocess.run([str(exe)], capture_output=True, text=True, check=True).stdout.split()]
    ref = compile(exprs, [x, y])(np.array([[0.5, 2.0], [-1.0, 3.0]])).ravel()
    assert np.allclose(got, ref, rtol=1e-15)
