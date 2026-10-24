"""Compiled batch evaluation of expressions (V1 §5.8, milestone M4).

``compile(outputs, inputs)`` turns expressions into a straight-line C
program over their shared DAG (each common subexpression computed once,
integer powers as multiplication chains), compiles it with the system C
compiler and returns a callable that evaluates a batch of points:

    f = compile([r1, r2], [x, y], jacobian=True)
    values, jac = f(points)          # points: array of shape (n, 2)

``generate_code(..., target="cuda")`` emits the same program as a CUDA
kernel (one thread per point) for use with nvcc or NVRTC.

Per-point status (GFX-CORE-005): ``f(points, status=True)`` also returns an int8 array of shape
(n, outputs) with indices into ``BATCH_STATUS``: ``finite``; ``domainInvalid`` (NaN from finite inputs:
outside the real domain, 0/0, an undefined phase, an undecided condition, a non-real value where a real
one is needed); ``nonfinite`` (±inf, a pole or overflow, or NaN propagated from a non-finite input).
Unsupported functions are rejected when compiling. ``f.chunks(points, size)`` evaluates in chunks of
bounded memory; stopping the iteration stops the work (a chunk itself runs to its end).
"""

from __future__ import annotations

import ctypes
import hashlib
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

from . import _core
from ._core import Expr
from .api import BATCH_STATUS

__all__ = ["generate_code", "compile", "CompiledFunction", "BATCH_STATUS"]


def generate_code(outputs, inputs, target: str = "c", complex: bool = False, name: str = "ws_eval") -> str:
    """Source code of the batch evaluator: void name(const double* in, double* out, long n)."""
    outputs = [outputs] if isinstance(outputs, Expr) else list(outputs)
    return _core.generate_code(outputs, list(inputs), target, complex, name)


def _cache_dir() -> str:
    d = os.environ.get("WOLFSYMB_CACHE") or os.path.join(tempfile.gettempdir(), "wolfsymb-codegen")
    os.makedirs(d, exist_ok=True)
    return d


class CompiledFunction:
    """A compiled evaluator. Call with an array of shape (n, len(inputs))
    (or a single point); returns an array of shape (n, len(outputs)), and the
    Jacobian of shape (n, len(outputs), len(inputs)) when compiled with
    ``jacobian=True``."""

    def __init__(self, library: str, nin: int, nout: int, complex: bool, jacobian: bool, source: str, operations: int):
        self._lib = ctypes.CDLL(library)
        self._fn = self._lib.ws_eval
        self._fn.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_long]
        self._fn.restype = None
        self.nin, self.nout, self.complex, self.jacobian = nin, nout, complex, jacobian
        self.source, self.operations, self.library = source, operations, library

    def __call__(self, points, threads: int | None = None, status: bool = False):
        import numpy as np

        result = self._run(points, threads)
        if not status:
            return result
        values = result[0] if self.jacobian else result
        x = np.asarray(points)
        if x.ndim == 1:
            st = point_status(np.asarray(values).reshape(1, -1), x.reshape(1, -1))[0]
        else:
            st = point_status(values, x)
        return (*result, st) if self.jacobian else (values, st)

    def chunks(self, points, size: int = 1 << 16, threads: int | None = None):
        """Yields (start, values, status) for consecutive blocks of at most ``size`` points; ``points``
        is anything with len() and slicing (an array, a numpy memmap), so memory stays bounded by the
        chunk. With ``jacobian=True`` the values are (values, jacobian)."""
        n = len(points)
        for lo in range(0, n, size):
            block = points[lo:lo + size]
            out = self(block, threads=threads, status=True)
            yield (lo, out[:-1] if self.jacobian else out[0], out[-1])

    def _run(self, points, threads):
        import numpy as np

        dtype = np.complex128 if self.complex else np.float64
        x = np.ascontiguousarray(np.asarray(points, dtype=dtype))
        single = x.ndim == 1
        if single:
            x = x.reshape(1, -1)
        if x.shape[1] != self.nin:
            raise ValueError(f"expected {self.nin} inputs per point, got {x.shape[1]}")
        n = x.shape[0]
        width = self.nout * (1 + (self.nin if self.jacobian else 0))
        y = np.empty((n, width), dtype=dtype)
        threads = threads or min(_core.get_threads(), 8)
        if threads > 1 and n >= 20000:
            # ctypes releases the GIL, so chunks run in parallel.
            bounds = [n * i // threads for i in range(threads + 1)]

            def run(i):
                lo, hi = bounds[i], bounds[i + 1]
                self._fn(x[lo:hi].ctypes.data, y[lo:hi].ctypes.data, hi - lo)

            with ThreadPoolExecutor(threads) as pool:
                list(pool.map(run, range(threads)))
        else:
            self._fn(x.ctypes.data, y.ctypes.data, n)
        values = y[:, :self.nout]
        if self.jacobian:
            jac = y[:, self.nout:].reshape(n, self.nout, self.nin)
            return (values[0], jac[0]) if single else (values, jac)
        return values[0] if single else values

    def __repr__(self):
        return f"CompiledFunction({self.nin} inputs, {self.nout} outputs, {self.operations} operations)"


def point_status(values, points):
    """Status indices (BATCH_STATUS) of double-precision values of shape (n, outputs) computed at points
    of shape (n, inputs): finite; NaN from finite inputs is domainInvalid; inf, or NaN from a non-finite
    input, is nonfinite."""
    import numpy as np

    values = np.asarray(values)
    finite_in = np.isfinite(np.asarray(points)).all(axis=1)[:, None]
    nan = np.isnan(values.real) | np.isnan(values.imag) if np.iscomplexobj(values) else np.isnan(values)
    st = np.zeros(values.shape, dtype=np.int8)
    st[~np.isfinite(values)] = BATCH_STATUS.index("nonfinite")
    st[nan & finite_in] = BATCH_STATUS.index("domainInvalid")
    return st


def compile(outputs, inputs, complex: bool = False, jacobian: bool = False, flags=("-O3",)) -> CompiledFunction:
    """Compile expressions for fast batch evaluation in double (or double complex) precision."""
    outputs = [outputs] if isinstance(outputs, Expr) else list(outputs)
    inputs = list(inputs)
    allout = list(outputs)
    if jacobian:
        for row in _core.jacobian(outputs, inputs):
            allout.extend(row)
    source = _core.generate_code(allout, inputs, "c", complex, "ws_eval")
    ops = _core.codegen_operation_count(allout, inputs) if not complex else source.count("const double _Complex t")
    key = hashlib.sha256((source + " ".join(flags) + sys.platform).encode()).hexdigest()[:24]
    d = _cache_dir()
    lib = os.path.join(d, f"ws_{key}.so")
    if not os.path.exists(lib):
        src = os.path.join(d, f"ws_{key}.c")
        with open(src, "w") as f:
            f.write(source)
        cmd = [os.environ.get("CC", "cc"), *flags, "-shared", "-fPIC", "-o", lib + ".tmp", src]
        if sys.platform.startswith("linux"):
            cmd.append("-lm")
        subprocess.run(cmd, check=True, capture_output=True)
        os.replace(lib + ".tmp", lib)
    return CompiledFunction(lib, len(inputs), len(outputs), complex, jacobian, source, ops)
