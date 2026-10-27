"""Assembles cases.json / mathematica_in.wl of corpus 2 from corpus2.py by reusing ../simplify/make_cases.py
(conversion, numeric validation of every input at points satisfying its assumptions)."""
import pathlib
import sys

here = pathlib.Path(__file__).parent
sys.path.insert(0, str(here.parent / "simplify"))
sys.path.insert(0, str(here))
import importlib.util
_sp = importlib.util.spec_from_file_location('sim1_make_cases', here.parent / 'simplify' / 'make_cases.py')
M = importlib.util.module_from_spec(_sp)
_sp.loader.exec_module(M)
import corpus2 as C             # noqa: E402

TARGETS = [
    ("Nested radicals with parameters", C.RADICALS, 24),
    ("Rational functions of trig/hyperbolic", C.TRIGRAT, 24),
    ("Gamma, Beta, Pochhammer with symbolic shifts", C.GAMMA, 24),
    ("Polylog and zeta values", C.POLYZETA, 20),
    ("Log/exp branches under assumptions", C.LOGEXP, 24),
    ("Kinematics: Mandelstam and rapidities", C.KINEMATICS, 24),
    ("Propagator algebra", C.PROPAGATOR, 22),
    ("Bessel, elliptic, Lambert at special arguments", C.BESSELLIP, 20),
    ("Identity verification (0 or 1)", C.IDENT, 24),
    ("Simplification modulo on-shell equations", C.MODULO, 24),
]

if __name__ == "__main__":
    M.main(TARGETS, here)
