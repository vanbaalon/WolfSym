"""Zhukovsky variables: exact reduction, branches at large u, certified series."""
from wolfsymb import I, quotient_ring, symbols

u, g, xp, xm = symbols("u g xp xm")
R = quotient_ring([xp, xm], [g * xp**2 - (u + I / 2) * xp + g, g * xm**2 - (u - I / 2) * xm + g])
print("x+ + 1/x+ =", R.reduce(xp + 1 / xp))
print("dimension over Q(i)(u, g):", R.dimension)
print("inverse of x+ - x-:", R.inverse(xp - xm))
print("large-u branch of x+:", R.branch(xp, u, leading=u / g, order=3))
energy = I * g * (1 / xp - 1 / xm)   # a one-magnon energy-like combination
print("series at large u:", R.series(energy, u, order=4, branches={xp: u / g, xm: u / g}))
