"""Exact linear systems and compiled residual/Jacobian evaluation."""
import numpy as np

from wolfsymb import exp, sin, solve_linear, symbols
from wolfsymb.codegen import compile

x, y, g = symbols("x y g")
print(solve_linear([g * x + y - 1, x - g * y - 2], [x, y]))
residuals = [sin(x * y) + x**3 / y - 1, exp(-x) * y - x]
f = compile(residuals, [x, y], jacobian=True)
values, jac = f(np.array([[0.5, 2.0], [1.0, 1.5]]))
print("residuals:", values)
print("Jacobian at the first point:", jac[0])
