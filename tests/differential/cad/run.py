"""CAD / real quantifier elimination against Mathematica (core plan C5b).

    .venv/bin/python tests/differential/cad/run.py          # WolfSymb side -> results.json and mathematica_in.wl
    .venv/bin/python tests/differential/cad/run.py merge    # fold mathematica_check/time.json into mathematica_raw.json
    .venv/bin/python tests/differential/cad/run.py compare  # table of checks, timings and leaf counts

The Mathematica side (check.wl, on the existing kernel through Wolfbook) reads mathematica_in.wl and writes
mathematica_check.json (its own result and the exact check Resolve[ForAll[vars, Equivalent[ws, mma]], Reals]; the
witnesses of findInstance are substituted instead) and, for new cases, mathematica_time.json (its timing)."""

import json
import pathlib
import statistics
import time

from wolfsymb import parse, symbol, to_mathematica
from wolfsymb import cad
from wolfsymb.cad import cylindrical_decomposition, find_instance_real, resolve_real

HERE = pathlib.Path(__file__).parent

# id, kind, formula (WolfSymb parse syntax), variables, quantifier prefix or None, Mathematica input
CASES = [
    ("cad01", "cd", "x^2 + y^2 < 1", "x y", None, "CylindricalDecomposition[x^2 + y^2 < 1, {x, y}]"),
    ("cad02", "cd", "x^2 + y^2 <= 1", "x y", None, "CylindricalDecomposition[x^2 + y^2 <= 1, {x, y}]"),
    ("cad03", "cd", "eq(x^2 + y^2, 1) && x > 0", "x y", None, "CylindricalDecomposition[x^2 + y^2 == 1 && x > 0, {x, y}]"),
    ("cad04", "cd", "y^3 - x*y + 1 > 0", "x y", None, "CylindricalDecomposition[y^3 - x y + 1 > 0, {x, y}]"),
    ("cad05", "cd", "x*y > 1 && x + y < 4", "x y", None, "CylindricalDecomposition[x y > 1 && x + y < 4, {x, y}]"),
    ("cad06", "cd", "eq(y^2, x^3 - x)", "x y", None, "CylindricalDecomposition[y^2 == x^3 - x, {x, y}]"),
    ("cad07", "cd", "x^4 + y^4 < 1", "x y", None, "CylindricalDecomposition[x^4 + y^4 < 1, {x, y}]"),
    ("cad08", "cd", "(x^2 + y^2 - 1)*(x - y) < 0", "x y", None, "CylindricalDecomposition[(x^2 + y^2 - 1) (x - y) < 0, {x, y}]"),
    ("cad09", "cd", "y^2 < x^3 && x < 2", "x y", None, "CylindricalDecomposition[y^2 < x^3 && x < 2, {x, y}]"),
    ("cad10", "cd", "x^2 + y^2 < 4 && (x - 1)^2 + y^2 > 1", "x y", None, "CylindricalDecomposition[x^2 + y^2 < 4 && (x - 1)^2 + y^2 > 1, {x, y}]"),
    ("cad11", "cd", "x^2 + y^2 + z^2 < 1", "x y z", None, "CylindricalDecomposition[x^2 + y^2 + z^2 < 1, {x, y, z}]"),
    ("cad12", "cd", "eq(x^2 + y^2 + z^2, 1) && x + y + z > 0", "x y z", None, "CylindricalDecomposition[x^2 + y^2 + z^2 == 1 && x + y + z > 0, {x, y, z}]"),
    ("cad13", "cd", "x*y*z > 1 && x^2 + y^2 + z^2 < 4", "x y z", None, "CylindricalDecomposition[x y z > 1 && x^2 + y^2 + z^2 < 4, {x, y, z}]"),
    ("cad14", "cd", "z^2 < x*y && x^2 + y^2 < 1", "x y z", None, "CylindricalDecomposition[z^2 < x y && x^2 + y^2 < 1, {x, y, z}]"),
    ("qe01", "qe", "a*x^2 + b*x + c > 0", "a b c", [("forAll", "x")], "Resolve[ForAll[x, a x^2 + b x + c > 0], Reals]"),
    ("qe02", "qe", "eq(x^2 + a*x + 1, 0)", "a", [("exists", "x")], "Resolve[Exists[x, x^2 + a x + 1 == 0], Reals]"),
    ("qe03", "qe", "x^2 + y^2 < 1 && y > x", "x", [("exists", "y")], "Resolve[Exists[y, x^2 + y^2 < 1 && y > x], Reals]"),
    ("qe04", "qe", "x^2 + a*x + b >= 0", "a b", [("forAll", "x")], "Resolve[ForAll[x, x^2 + a x + b >= 0], Reals]"),
    ("qe05", "qe", "eq(x^2 + y^2, 1) && eq(x + y, a)", "a", [("exists", "x y")], "Resolve[Exists[{x, y}, x^2 + y^2 == 1 && x + y == a], Reals]"),
    ("qe06", "qe", "eq(x^3 + a*x + b, 0) && x > 0", "a b", [("exists", "x")], "Resolve[Exists[x, x^3 + a x + b == 0 && x > 0], Reals]"),
    ("qe07", "qe", "x^2 + y^2 >= 2*a*x*y", "a", [("forAll", "x y")], "Resolve[ForAll[{x, y}, x^2 + y^2 >= 2 a x y], Reals]"),
    ("qe08", "qe", "x*y^2 >= 0", "", [("exists", "x"), ("forAll", "y")], "Resolve[Exists[x, ForAll[y, x y^2 >= 0]], Reals]"),
    ("qe09", "qe", "eq(y^2, x + a)", "a", [("forAll", "x"), ("exists", "y")], "Resolve[ForAll[x, Exists[y, y^2 == x + a]], Reals]"),
    ("qe10", "qe", "x^4 + a*x^2 + b > 0", "a b", [("forAll", "x")], "Resolve[ForAll[x, x^4 + a x^2 + b > 0], Reals]"),
    ("fi01", "fi", "eq(x^2 + y^2, 1) && x*y > 1/4", "x y", None, "FindInstance[x^2 + y^2 == 1 && x y > 1/4, {x, y}, Reals]"),
    ("fi02", "fi", "eq(x^3 + y^3, 1) && x > 1", "x y", None, "FindInstance[x^3 + y^3 == 1 && x > 1, {x, y}, Reals]"),
    ("fi03", "fi", "x^2 + y^2 + z^2 < 1 && x + y + z > 3/2", "x y z", None, "FindInstance[x^2 + y^2 + z^2 < 1 && x + y + z > 3/2, {x, y, z}, Reals]"),
    ("fi04", "fi", "x^2 + y^2 < 0", "x y", None, "FindInstance[x^2 + y^2 < 0, {x, y}, Reals]"),
    ("fi05", "fi", "eq(x^2 - 2, 0) && eq(y^2 - 3*x, 0) && y > 0", "x y", None, "FindInstance[x^2 == 2 && y^2 == 3 x && y > 0, {x, y}, Reals]"),
    # wave 6: more decompositions (curves with singular points, 3 and 4 variables)
    ("cad15", "cd", "eq(y^2, x^2*(x + 1))", "x y", None, "CylindricalDecomposition[y^2 == x^2 (x + 1), {x, y}]"),
    ("cad16", "cd", "(x^2 + y^2)^2 < 2*(x^2 - y^2)", "x y", None, "CylindricalDecomposition[(x^2 + y^2)^2 < 2 (x^2 - y^2), {x, y}]"),
    ("cad17", "cd", "eq(x^3 + y^3 - 3*x*y, 0)", "x y", None, "CylindricalDecomposition[x^3 + y^3 - 3 x y == 0, {x, y}]"),
    ("cad18", "cd", "eq(y^2, x^3)", "x y", None, "CylindricalDecomposition[y^2 == x^3, {x, y}]"),
    ("cad19", "cd", "x^2 + y^2 < 1 && y > x^2", "x y", None, "CylindricalDecomposition[x^2 + y^2 < 1 && y > x^2, {x, y}]"),
    ("cad20", "cd", "eq(x^2 + y^2, 1) && eq(y^2, x^3)", "x y", None, "CylindricalDecomposition[x^2 + y^2 == 1 && y^2 == x^3, {x, y}]"),
    ("cad21", "cd", "x^3 - 3*x*y^2 > 1/2", "x y", None, "CylindricalDecomposition[x^3 - 3 x y^2 > 1/2, {x, y}]"),
    ("cad22", "cd", "eq(z^2, x^2 + y^2) && z > 0 && x + y + z < 2", "x y z", None, "CylindricalDecomposition[z^2 == x^2 + y^2 && z > 0 && x + y + z < 2, {x, y, z}]"),
    ("cad23", "cd", "x^2 + y^2 <= z && z <= 1", "x y z", None, "CylindricalDecomposition[x^2 + y^2 <= z && z <= 1, {x, y, z}]"),
    ("cad24", "cd", "x*y > 1 && y*z > 1 && x*z < 2", "x y z", None, "CylindricalDecomposition[x y > 1 && y z > 1 && x z < 2, {x, y, z}]"),
    ("cad25", "cd", "x^2 + y^2 + z^2 + w^2 < 1", "x y z w", None, "CylindricalDecomposition[x^2 + y^2 + z^2 + w^2 < 1, {x, y, z, w}]"),
    ("cad26", "cd", "eq(x^2 + y^2 + z^2 + w^2, 1) && w > x", "x y z w", None, "CylindricalDecomposition[x^2 + y^2 + z^2 + w^2 == 1 && w > x, {x, y, z, w}]"),
    ("cad27", "cd", "x + y + z + w < 1 && x > 0 && y > 0 && z > 0 && w > 0", "x y z w", None, "CylindricalDecomposition[x + y + z + w < 1 && x > 0 && y > 0 && z > 0 && w > 0, {x, y, z, w}]"),
    ("cad28", "cd", "x*y*z*w > 1 && x^2 + y^2 + z^2 + w^2 < 5", "x y z w", None, "CylindricalDecomposition[x y z w > 1 && x^2 + y^2 + z^2 + w^2 < 5, {x, y, z, w}]"),
    # wave 6: quantifier elimination (alternating quantifiers, several free variables)
    ("qe11", "qe", "eq(x^2 + y^2, 1) && eq(x*y, a)", "a", [("exists", "x y")], "Resolve[Exists[{x, y}, x^2 + y^2 == 1 && x y == a], Reals]"),
    ("qe12", "qe", "y^2 + x*y + a > 0", "a", [("forAll", "x"), ("exists", "y")], "Resolve[ForAll[x, Exists[y, y^2 + x y + a > 0]], Reals]"),
    ("qe13", "qe", "x^2 + y^2 <= 1 && x + y >= c", "c", [("exists", "x y")], "Resolve[Exists[{x, y}, x^2 + y^2 <= 1 && x + y >= c], Reals]"),
    ("qe14", "qe", "eq(a*x^2 + b*x + c, 0)", "a b c", [("exists", "x")], "Resolve[Exists[x, a x^2 + b x + c == 0], Reals]"),
    ("qe15", "qe", "x^2 + a*x*y + y^2 >= 0", "a", [("forAll", "x y")], "Resolve[ForAll[{x, y}, x^2 + a x y + y^2 >= 0], Reals]"),
    ("qe16", "qe", "x^2 > 1 || eq(y^2, a - x^2)", "a", [("forAll", "x"), ("exists", "y")], "Resolve[ForAll[x, Exists[y, x^2 > 1 || y^2 == a - x^2]], Reals]"),
    ("qe17", "qe", "x^2 - a*x + y >= 0", "a", [("exists", "y"), ("forAll", "x")], "Resolve[Exists[y, ForAll[x, x^2 - a x + y >= 0]], Reals]"),
    ("qe18", "qe", "x^3 + a*x + b > 0", "a b", [("exists", "x")], "Resolve[Exists[x, x^3 + a x + b > 0], Reals]"),
    ("qe19", "qe", "x > 0 && y > 0 && x + y < a && x*y > 1", "a", [("exists", "x y")], "Resolve[Exists[{x, y}, x > 0 && y > 0 && x + y < a && x y > 1], Reals]"),
    ("qe20", "qe", "eq(x^2 + y^2 + z^2, 1) && x + y + z > a", "a", [("exists", "x y z")], "Resolve[Exists[{x, y, z}, x^2 + y^2 + z^2 == 1 && x + y + z > a], Reals]"),
    # wave 6: Stage-9-style physics constraints
    ("ph01", "qe", "a*x^2 + 2*b*x*y + c*y^2 > 0 || (eq(x, 0) && eq(y, 0))", "a b c", [("forAll", "x y")], "Resolve[ForAll[{x, y}, a x^2 + 2 b x y + c y^2 > 0 || (x == 0 && y == 0)], Reals]"),
    ("ph02", "cd", "a > 0 && c > 0 && a*b - c > 0", "a b c", None, "CylindricalDecomposition[a > 0 && c > 0 && a b - c > 0, {a, b, c}]"),
    ("ph03", "cd", "p - 1 < 0 && -p - q*r > 0", "p q r", None, "CylindricalDecomposition[p - 1 < 0 && -p - q r > 0, {p, q, r}]"),
    ("ph04", "qe", "x < y && eq(4*x^3 + 2*a*x + b, 0) && eq(4*y^3 + 2*a*y + b, 0) && 12*x^2 + 2*a > 0 && 12*y^2 + 2*a > 0", "a b", [("exists", "x y")], "Resolve[Exists[{x, y}, x < y && 4 x^3 + 2 a x + b == 0 && 4 y^3 + 2 a y + b == 0 && 12 x^2 + 2 a > 0 && 12 y^2 + 2 a > 0], Reals]"),
    ("ph05", "cd", "1 - a^2 > 0 && 1 + 2*a*b*c - a^2 - b^2 - c^2 > 0", "a b c", None, "CylindricalDecomposition[1 - a^2 > 0 && 1 + 2 a b c - a^2 - b^2 - c^2 > 0, {a, b, c}]"),
    ("ph06", "qe", "k*x^2 + 2*g*x*y + k*y^2 >= 0", "g k", [("forAll", "x y")], "Resolve[ForAll[{x, y}, k x^2 + 2 g x y + k y^2 >= 0], Reals]"),
    ("ph07", "qe", "eq(x^2 + y^2, e) && x*y > 1", "e", [("exists", "x y")], "Resolve[Exists[{x, y}, x^2 + y^2 == e && x y > 1], Reals]"),
    # wave 6: more findInstance
    ("fi06", "fi", "eq(x^2 + y^2 + z^2 + w^2, 1) && x + y + z + w > 19/10", "x y z w", None, "FindInstance[x^2 + y^2 + z^2 + w^2 == 1 && x + y + z + w > 19/10, {x, y, z, w}, Reals]"),
    ("fi07", "fi", "eq(x*y*z, 1) && x + y + z < 3 && x > 0 && y > 0", "x y z", None, "FindInstance[x y z == 1 && x + y + z < 3 && x > 0 && y > 0, {x, y, z}, Reals]"),
    ("fi08", "fi", "eq(x^3 - 2*y^2, 1) && y > 0 && x < 2", "x y", None, "FindInstance[x^3 - 2 y^2 == 1 && y > 0 && x < 2, {x, y}, Reals]"),
    ("fi09", "fi", "(x - 1)^2 + (y - 1)^2 < 1/100 && x*y < 1", "x y", None, "FindInstance[(x - 1)^2 + (y - 1)^2 < 1/100 && x y < 1, {x, y}, Reals]"),
    ("fi10", "fi", "eq(x^2 + y^2, 1) && eq(y^2, x^3)", "x y", None, "FindInstance[x^2 + y^2 == 1 && y^2 == x^3, {x, y}, Reals]"),
    # wave 7: inputs that are not well oriented for McCallum's projection (Lazard projection; covering for decisions)
    ("nw01", "cd", "x^3 + y^3 + z^3 + w^3 < 1 && x*y + z*w > 1", "x y z w", None, "CylindricalDecomposition[x^3 + y^3 + z^3 + w^3 < 1 && x y + z w > 1, {x, y, z, w}]"),
    ("nw02", "cd", "x*z - y < w && w < 1 && x^2 + y^2 + z^2 < 1", "x y z w", None, "CylindricalDecomposition[x z - y < w && w < 1 && x^2 + y^2 + z^2 < 1, {x, y, z, w}]"),
    ("nw03", "qe", "eq(a*x + b*y, 1) && x^2 + y^2 < 1", "a b", [("exists", "x y")], "Resolve[Exists[{x, y}, a x + b y == 1 && x^2 + y^2 < 1], Reals]"),
    ("nw04", "qe", "a*x^2 + b*x*y + c*y^2 >= 0", "a b c", [("forAll", "x y")], "Resolve[ForAll[{x, y}, a x^2 + b x y + c y^2 >= 0], Reals]"),
    ("nw05", "cd", "x*w + y*z > 1 && x^2 + y^2 + z^2 + w^2 < 4", "x y z w", None, "CylindricalDecomposition[x w + y z > 1 && x^2 + y^2 + z^2 + w^2 < 4, {x, y, z, w}]"),
    ("nw06", "qe", "eq(a*x + b*y + c, 0) && eq(x^2 + y^2, 1)", "a b c", [("exists", "x y")], "Resolve[Exists[{x, y}, a x + b y + c == 0 && x^2 + y^2 == 1], Reals]"),
    ("nw07", "fi", "x*y + z*w > 1 && x^3 + y^3 + z^3 + w^3 < 1 && x + y + z + w > 1", "x y z w", None, "FindInstance[x y + z w > 1 && x^3 + y^3 + z^3 + w^3 < 1 && x + y + z + w > 1, {x, y, z, w}, Reals]"),
    ("nw08", "qe", "a*x^2 + 2*b*x*y + c*y^2 + 2*d*x + 2*e*y + f > 0", "", [("exists", "a b c d e f"), ("forAll", "x y")], "Resolve[Exists[{a,b,c,d,e,f}, ForAll[{x, y}, a x^2 + 2 b x y + c y^2 + 2 d x + 2 e y + f > 0]], Reals]"),
    # wave 7: higher degrees
    ("hd01", "cd", "x^6 + y^6 - 3*x^2*y^2 < 1", "x y", None, "CylindricalDecomposition[x^6 + y^6 - 3 x^2 y^2 < 1, {x, y}]"),
    ("hd02", "cd", "y^4 - 2*x^2*y^2 + x^5 < 1/4 && x > -1", "x y", None, "CylindricalDecomposition[y^4 - 2 x^2 y^2 + x^5 < 1/4 && x > -1, {x, y}]"),
    ("hd03", "fi", "eq(x^5 + y^5 - 5*x*y, 1) && x > 2", "x y", None, "FindInstance[x^5 + y^5 - 5 x y == 1 && x > 2, {x, y}, Reals]"),
    ("hd04", "cd", "eq((x^2 + y^2)^3, 4*x^2*y^2)", "x y", None, "CylindricalDecomposition[(x^2 + y^2)^3 == 4 x^2 y^2, {x, y}]"),
    ("hd05", "qe", "x^6 + a*x^3 + b*x + 1 > 0", "a b", [("forAll", "x")], "Resolve[ForAll[x, x^6 + a x^3 + b x + 1 > 0], Reals]"),
    # wave 7: five variables
    ("v501", "cd", "x^2 + y^2 + z^2 + w^2 + v^2 < 1", "x y z w v", None, "CylindricalDecomposition[x^2 + y^2 + z^2 + w^2 + v^2 < 1, {x, y, z, w, v}]"),
    ("v502", "fi", "eq(x^2 + y^2 + z^2 + w^2 + v^2, 1) && x*y*z*w*v > 1/400", "x y z w v", None, "FindInstance[x^2 + y^2 + z^2 + w^2 + v^2 == 1 && x y z w v > 1/400, {x, y, z, w, v}, Reals]"),
    ("v503", "fi", "x^2 + y^2 + z^2 + w^2 + v^2 < 1 && x + y + z + w + v > 2", "x y z w v", None, "FindInstance[x^2 + y^2 + z^2 + w^2 + v^2 < 1 && x + y + z + w + v > 2, {x, y, z, w, v}, Reals]"),
    ("v504", "cd", "x + y + z + w + v < 1 && x > 0 && y > 0 && z > 0 && w > 0 && v > 0", "x y z w v", None, "CylindricalDecomposition[x + y + z + w + v < 1 && x > 0 && y > 0 && z > 0 && w > 0 && v > 0, {x, y, z, w, v}]"),
    # wave 7: decision problems (closed formulas: cylindrical algebraic covering)
    ("dc01", "qe", "x^4*y^2 + x^2*y^4 - 3*x^2*y^2 + 1 >= 0", "", [("forAll", "x y")], "Resolve[ForAll[{x, y}, x^4 y^2 + x^2 y^4 - 3 x^2 y^2 + 1 >= 0], Reals]"),
    ("dc02", "qe", "eq(x^2 + y^2 + z^2, 1) && x*y*z > 1/5", "", [("exists", "x y z")], "Resolve[Exists[{x, y, z}, x^2 + y^2 + z^2 == 1 && x y z > 1/5], Reals]"),
    ("dc03", "qe", "x^2 + y^2 + z^2 >= x*y + y*z + z*x", "", [("forAll", "x y z")], "Resolve[ForAll[{x, y, z}, x^2 + y^2 + z^2 >= x y + y z + z x], Reals]"),
    ("dc04", "qe", "x <= 0 || y <= 0 || z <= 0 || x^3 + y^3 + z^3 >= 3*x*y*z", "", [("forAll", "x y z")], "Resolve[ForAll[{x, y, z}, x <= 0 || y <= 0 || z <= 0 || x^3 + y^3 + z^3 >= 3 x y z], Reals]"),
    ("dc05", "qe", "x^2 + y^2 < 1 && x^3 + y^3 > 1", "", [("exists", "x y")], "Resolve[Exists[{x, y}, x^2 + y^2 < 1 && x^3 + y^3 > 1], Reals]"),
    ("dc06", "qe", "eq(x*y*z, 1) && x + y + z < 3", "", [("exists", "x y z")], "Resolve[Exists[{x, y, z}, x y z == 1 && x + y + z < 3], Reals]"),
    ("dc07", "qe", "x^2*y^2 + y^2*z^2 + z^2*x^2 + 1 > 2*x*y*z", "", [("forAll", "x y z")], "Resolve[ForAll[{x, y, z}, x^2 y^2 + y^2 z^2 + z^2 x^2 + 1 > 2 x y z], Reals]"),
    ("dc08", "qe", "eq(x^2 + y^2, 1) && eq(z^2 + w^2, 1) && x*z + y*w > 1", "", [("exists", "x y z w")], "Resolve[Exists[{x, y, z, w}, x^2 + y^2 == 1 && z^2 + w^2 == 1 && x z + y w > 1], Reals]"),
    # wave 7: findInstance without a solution
    ("fn01", "fi", "x*y > 1 && x + y < 2 && x > 0", "x y", None, "FindInstance[x y > 1 && x + y < 2 && x > 0, {x, y}, Reals]"),
    ("fn02", "fi", "x^2 + y^2 + z^2 + w^2 < 1 && x + y + z + w > 2", "x y z w", None, "FindInstance[x^2 + y^2 + z^2 + w^2 < 1 && x + y + z + w > 2, {x, y, z, w}, Reals]"),
    ("fn03", "fi", "eq(x^2 + y^2 + z^2, 1) && x*y*z > 1/5", "x y z", None, "FindInstance[x^2 + y^2 + z^2 == 1 && x y z > 1/5, {x, y, z}, Reals]"),
    ("fn04", "fi", "eq(x^4 + y^4, 1) && x^2 + y^2 > 3/2", "x y", None, "FindInstance[x^4 + y^4 == 1 && x^2 + y^2 > 3/2, {x, y}, Reals]"),
    ("fn05", "fi", "eq(x*y*z*w, 1) && x + y + z + w < 4 && x > 0 && y > 0 && z > 0", "x y z w", None, "FindInstance[x y z w == 1 && x + y + z + w < 4 && x > 0 && y > 0 && z > 0, {x, y, z, w}, Reals]"),
    # wave 7: Stage-9-style physics constraints
    ("ph08", "cd", "a3 > 0 && a2 > 0 && a1 > 0 && a2*a1 > a3", "a3 a2 a1", None, "CylindricalDecomposition[a3 > 0 && a2 > 0 && a1 > 0 && a2 a1 > a3, {a3, a2, a1}]"),
    ("ph09", "cd", "eq(e^2 - p^2, m^2) && e > 0 && m > 0", "m p e", None, "CylindricalDecomposition[e^2 - p^2 == m^2 && e > 0 && m > 0, {m, p, e}]"),
    ("ph10", "qe", "m*x^2 + 2*c*x*y + k*y^2 > 0 || (eq(x, 0) && eq(y, 0))", "m c k", [("forAll", "x y")], "Resolve[ForAll[{x, y}, m x^2 + 2 c x y + k y^2 > 0 || (x == 0 && y == 0)], Reals]"),
    ("ph11", "qe", "eq(x^2 + y^2, r^2) && x + y > 1 && r > 0", "r", [("exists", "x y")], "Resolve[Exists[{x, y}, x^2 + y^2 == r^2 && x + y > 1 && r > 0], Reals]"),
    ("ph12", "qe", "eq(s, x + y) && x > m && y > m && eq(x*y, 1)", "m s", [("exists", "x y")], "Resolve[Exists[{x, y}, s == x + y && x > m && y > m && x y == 1], Reals]"),
    ("ph13", "qe", "t <= 0 || t^3 + a*t^2 + b*t + 1 > 0", "a b", [("forAll", "t")], "Resolve[ForAll[t, t > 0 \\[Implies] t^3 + a t^2 + b t + 1 > 0], Reals]"),
    # wave 8: low-degree parametric quantifier elimination (virtual substitution for two existential variables)
    ("lp01", "qe", "x >= 0 && y >= 0 && x + y <= 1 && a*x + b*y >= c", "a b c", [("exists", "x y")], "Resolve[Exists[{x, y}, x >= 0 && y >= 0 && x + y <= 1 && a x + b y >= c], Reals]"),
    ("lp02", "qe", "a*x + y <= 1 && x - b*y >= 2 && x >= 0 && y >= 0", "a b", [("exists", "x y")], "Resolve[Exists[{x, y}, a x + y <= 1 && x - b y >= 2 && x >= 0 && y >= 0], Reals]"),
    ("lp03", "qe", "eq(x + y + z, 1) && x >= 0 && y >= 0 && z >= 0 && eq(a*x + b*y + c*z, 0)", "a b c", [("exists", "x y z")], "Resolve[Exists[{x, y, z}, x + y + z == 1 && x >= 0 && y >= 0 && z >= 0 && a x + b y + c z == 0], Reals]"),
    ("vs01", "qe", "x^2 + y^2 <= r && x + y >= s", "r s", [("exists", "x y")], "Resolve[Exists[{x, y}, x^2 + y^2 <= r && x + y >= s], Reals]"),
    ("vs02", "qe", "eq(x^2 + y^2, 1) && eq(y, a*x + b)", "a b", [("exists", "x y")], "Resolve[Exists[{x, y}, x^2 + y^2 == 1 && y == a x + b], Reals]"),
    ("vs03", "qe", "eq(x*y, 1) && eq(a*x + b*y, 1)", "a b", [("exists", "x y")], "Resolve[Exists[{x, y}, x y == 1 && a x + b y == 1], Reals]"),
    ("vs04", "qe", "eq(y, x^2 + a) && eq(x + y, b)", "a b", [("exists", "x y")], "Resolve[Exists[{x, y}, y == x^2 + a && x + y == b], Reals]"),
    ("vs05", "qe", "(x - a)^2 + (y - b)^2 < 1 && x > 0 && y > 0", "a b", [("exists", "x y")], "Resolve[Exists[{x, y}, (x - a)^2 + (y - b)^2 < 1 && x > 0 && y > 0], Reals]"),
    ("vs06", "qe", "eq(x^2 + a*y^2, 1) && eq(x + y, b)", "a b", [("exists", "x y")], "Resolve[Exists[{x, y}, x^2 + a y^2 == 1 && x + y == b], Reals]"),
    ("vs07", "qe", "a*x^2 + y^2 <= 1 && x >= 1 && y >= c", "a c", [("exists", "x y")], "Resolve[Exists[{x, y}, a x^2 + y^2 <= 1 && x >= 1 && y >= c], Reals]"),
    ("vs08", "qe", "eq(x + y, p) && eq(x*y, q) && x > 0 && y > 0", "p q", [("exists", "x y")], "Resolve[Exists[{x, y}, x + y == p && x y == q && x > 0 && y > 0], Reals]"),
    ("vs09", "qe", "eq(x^2 - y^2, a) && eq(x*y, b)", "a b", [("exists", "x y")], "Resolve[Exists[{x, y}, x^2 - y^2 == a && x y == b], Reals]"),
    ("vs10", "qe", "y >= x^2 && y <= a*x + b", "a b", [("exists", "x y")], "Resolve[Exists[{x, y}, y >= x^2 && y <= a x + b], Reals]"),
    ("vs11", "qe", "eq(t^2 + u^2, 1) && a*t + b*u > c", "a b c", [("exists", "t u")], "Resolve[Exists[{t, u}, t^2 + u^2 == 1 && a t + b u > c], Reals]"),
    ("vs12", "qe", "x^2 + y^2 <= 1 && (x - a)^2 + y^2 <= 1", "a", [("exists", "x y")], "Resolve[Exists[{x, y}, x^2 + y^2 <= 1 && (x - a)^2 + y^2 <= 1], Reals]"),
    ("vs13", "qe", "x >= 0 && y >= 0 && eq(x + y, 1) && a*x^2 + b*y^2 <= c", "a b c", [("exists", "x y")], "Resolve[Exists[{x, y}, x >= 0 && y >= 0 && x + y == 1 && a x^2 + b y^2 <= c], Reals]"),
    ("vs14", "qe", "eq(x^2 + y^2, r^2) && eq((x - d)^2 + y^2, s^2)", "d r s", [("exists", "x y")], "Resolve[Exists[{x, y}, x^2 + y^2 == r^2 && (x - d)^2 + y^2 == s^2], Reals]"),
    ("vs15", "qe", "eq(a*x + b*y, c) && eq(d*x - y, 0) && x > 0", "a b c d", [("exists", "x y")], "Resolve[Exists[{x, y}, a x + b y == c && d x - y == 0 && x > 0], Reals]"),
    ("vs16", "qe", "x^2 + y^2 < 1 && a*x + b*y > 1", "a b", [("exists", "x y")], "Resolve[Exists[{x, y}, x^2 + y^2 < 1 && a x + b y > 1], Reals]"),
]


def _syms(s):
    return [symbol(v) for v in s.split()]


def run_case(kind, f, vs, prefix):
    F = parse(f)
    if kind == "cd":
        return cylindrical_decomposition(F, _syms(vs))
    if kind == "qe":
        return resolve_real(F, [(q, _syms(v)) for q, v in prefix], free=_syms(vs))
    return find_instance_real(F, _syms(vs))


def main():
    rows = []
    for cid, kind, f, vs, prefix, mma in CASES:
        row = dict(id=cid, kind=kind, ws=f, vars=vs, mma=mma)
        try:
            ts = []
            for _ in range(5):                            # median of 5 runs (protocol: >= 3)
                cad._BOUND_CACHE.clear()                 # no warm bounds from the previous repetition
                t0 = time.perf_counter()
                r = run_case(kind, f, vs, prefix)
                ts.append(time.perf_counter() - t0)
            row["seconds"] = statistics.median(ts)
            if kind == "fi":
                row["result_mma"] = "{" + ", ".join("{" + ", ".join(f"{k} -> {to_mathematica(v)}" for k, v in d.items()) + "}"
                                                   for d in r) + "}"
            else:
                row["result_mma"] = to_mathematica(r)
        except Exception as ex:  # noqa: BLE001
            row["error"] = f"{type(ex).__name__}: {str(ex)[:200]}"
        rows.append(row)
        print(f"{cid:6s} {row.get('seconds', float('nan')):8.4f}s  {row.get('result_mma', row.get('error'))[:110]}")
    (HERE / "results.json").write_text(json.dumps(rows, indent=1) + "\n")
    q = lambda s: s.replace("\\", "\\\\").replace('"', '\\"')
    with open(HERE / "mathematica_in.wl", "w") as fh:
        fh.write("cadCases = {\n" + ",\n".join(
            f'  <|"id" -> "{r["id"]}", "kind" -> "{r["kind"]}", "vars" -> "{{{", ".join(r["vars"].split() or [])}}}", '
            f'"in" -> "{q(r["mma"])}", "ws" -> "{q(r.get("result_mma", "$Failed"))}"|>' for r in rows) + "\n};\n")


def compare():
    ws = {r["id"]: r for r in json.loads((HERE / "results.json").read_text())}
    mm = {r["id"]: r for r in json.loads((HERE / "mathematica_raw.json").read_text())["results"]}
    ratios, ok, small, slow = [], 0, 0, []
    print(f"{'id':6s} {'check':6s} {'WS s':>9s} {'Mma s':>9s} {'speedup':>8s} {'leaves WS/Mma':>14s}")
    for cid, w in ws.items():
        m = mm.get(cid)
        if m is None or "check" not in m:
            print(f"{cid:6s} (no Mathematica data)")
            continue
        check = m["check"] if m.get("ws") in (None, w.get("result_mma")) else "stale"
        sp = m["mma_seconds"] / w["seconds"] if w.get("seconds") and m.get("mma_seconds") else None
        ok += check.startswith("True")
        small += m["ws_leaves"] <= m["mma_leaves"] and check != "stale"
        if sp:
            ratios.append(sp)
            if sp < 1:
                slow.append(cid)
        print(f"{cid:6s} {check[:6]:6s} {w.get('seconds', 0):9.5f} {m.get('mma_seconds', 0):9.5f} "
              f"{sp or 0:8.2f} {m['ws_leaves']:>7d}/{m['mma_leaves']:<6d}")
    print(f"equivalent to Mathematica: {ok}/{len(ws)}; median speedup {statistics.median(ratios):.2f}x, "
          f"min {min(ratios):.2f}x; slower than Mathematica: {len(slow)} {slow}; leaves <= Mathematica: {small}")


def merge():
    raw_p = HERE / "mathematica_raw.json"
    raw = json.loads(raw_p.read_text()) if raw_p.exists() else {"results": []}
    rows = {r["id"]: r for r in raw["results"]}
    for name in ("mathematica_check.json", "mathematica_time.json"):
        p = HERE / name
        if not p.exists():
            continue
        data = json.loads(p.read_text())
        for r in data["results"]:
            rows.setdefault(r["id"], {"id": r["id"]}).update(r)
        raw["system"] = data.get("system", raw.get("system"))
        raw["date"] = data.get("date", raw.get("date"))
        p.unlink()
    order = [c[0] for c in CASES]
    raw["results"] = [rows[i] for i in order if i in rows]
    raw_p.write_text(json.dumps(raw, indent=1) + "\n")


if __name__ == "__main__":
    import sys
    arg = sys.argv[1:]
    compare() if arg == ["compare"] else merge() if arg == ["merge"] else main()
