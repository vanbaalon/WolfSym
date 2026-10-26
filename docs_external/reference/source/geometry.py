"""Reference sources: metrics in components (wolfsymb.geometry)."""

from build_reference import entry

G = ["geometry"]

SETUP = """from wolfsymb import *
from wolfsymb.geometry import Metric, diag, matrix, inverse
t, r, th, ph, M, a = symbols("t r th ph M a")
f = 1 - 2*M/r
g = Metric(diag(-f, 1/f, r**2, r**2*sin(th)**2), [t, r, th, ph])
"""

GUIDE = dict(
    name="geometry",
    title="Metrics in components",
    summary="""
Riemannian and Lorentzian geometry from a metric given as a matrix of expressions in coordinates: inverse,
determinant and volume element, Christoffel symbols, the Riemann, Ricci and Einstein tensors, the Ricci and
Kretschmann scalars, the Laplace-Beltrami operator and geodesic equations. Conventions of Misner, Thorne and
Wheeler (a sphere has positive curvature). Components may contain unknown functions such as A(r), so field
equations for an ansatz come out as differential equations for dsolve. For abstract-index computations see the
tensor guide.
""",
    sections=[("Metrics", ["Metric", "geometry.diag"])],
    tutorial="""
```python
from wolfsymb import *
from wolfsymb.geometry import Metric, diag
t, r, th, ph, M = symbols("t r th ph M")
f = 1 - 2*M/r
g = Metric(diag(-f, 1/f, r**2, r**2*sin(th)**2), [t, r, th, ph])
g.ricci(), g.kretschmann()          # zero matrix, 48 M^2/r^6
```
""",
)

ENTRIES = [
    entry("Metric", [("Metric(g, coords)", "a metric with components g (list of rows) in the coordinates coords."),
                     ("m.christoffel(), m.riemann(), m.ricci(), m.ricci_scalar(), m.einstein()", "Γ^a_bc, R^a_bcd, R_ab, R and G_ab as nested lists."),
                     ("m.kretschmann(), m.riemann_lower()", "R_abcd R^abcd and R_abcd."),
                     ("m.inverse(), m.det(), m.sqrt_det()", "g^ab, det g and sqrt|det g| (positive root, factor by factor)."),
                     ("m.laplacian(f), m.geodesic_equations([x1(s), ...])", "the Laplace-Beltrami operator and the geodesic equations.")],
          module="wolfsymb.geometry",
          details=["Conventions: Γ^a_bc = ½ g^ad (∂_b g_dc + ∂_c g_db − ∂_d g_bc), R^a_bcd = ∂_c Γ^a_db − ∂_d Γ^a_cb + Γ^a_ce Γ^e_db − "
                   "Γ^a_de Γ^e_cb, R_bd = R^a_bad, G_ab = R_ab − R g_ab/2.",
                   "Results are cached; components are simplified with together and, when sin or cos occur, the "
                   "trigonometric simplifier.",
                   "sqrt_det takes squared factors out of the square root (sin(th)^2 gives sin(th)), assuming the factors "
                   "are positive.",
                   "The Laplacian is computed as g^ab (∂_a∂_b f − Γ^c_ab ∂_c f), without square roots."],
          setup=SETUP,
          examples={"Basic examples": ["g.ricci_scalar()", "g.kretschmann()", "g.christoffel()[1][0][0]"],
                    "Scope": ["# the general static spherically symmetric metric\nA, B = function('A', 1), function('B', 1)\n"
                              "Metric(diag(-A(r), B(r), r**2, r**2*sin(th)**2), [t, r, th, ph]).einstein()[0][0]",
                              "Metric(diag(a**2, a**2*sin(th)**2), [th, ph]).laplacian(cos(th))"],
                    "Applications": ["# vacuum Einstein equations for an ansatz, solved by dsolve\n"
                                     "B = function('B', 1)\nG = Metric(diag(-A(r), B(r), r**2, r**2*sin(th)**2), [t, r, th, ph]).einstein()\n"
                                     "dsolve(numerator(G[0][0]), B(r))"]},
          related=["geometry.diag", "dsolve", "euler_lagrange"], guides=G),
    entry("geometry.diag", [("diag(a, b, ...)", "a diagonal matrix (list of rows)."), ("matrix(row1, row2, ...)", "a matrix from rows."),
                            ("inverse(m)", "the inverse matrix (Gauss-Jordan, entries in canonical rational form).")],
          module="wolfsymb.geometry",
          details=["Matrices are plain lists of rows of expressions, the form `Metric` accepts.",
                   "`inverse` uses Gauss–Jordan elimination with every entry brought to canonical rational form; a "
                   "singular matrix raises."],
          setup=SETUP,
          examples={"Basic examples": ["diag(1, r**2)", "inverse(matrix([1, r], [r, 2]))"]},
          related=["Metric"], guides=G),
]


# Script (.ws) examples for the names that scripts share with the Python functions.
WS_SCRIPTS = {
    'Metric': 'g := metric({{1, 0}, {0, sin(th)^2}}, {th, ph})\nricciScalar(g)\nkretschmann(g)',
}
for _e in ENTRIES:
    if _e.name in WS_SCRIPTS:
        _e.examples.setdefault("Scripts", []).append("%ws\n" + WS_SCRIPTS[_e.name])
