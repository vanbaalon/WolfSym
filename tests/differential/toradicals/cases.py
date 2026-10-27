"""toRadicals corpus (core plan C1b, wave 6): Root objects of polynomials over Q, by category.

Each row is (id, polynomial in x, Root index k, category, Galois group). The polynomial is irreducible; the Root
index follows Mathematica's Root order (real roots increasing, then complex by real and imaginary part).
"""

CASES = [
    # cubics: one real root, three real roots (casus irreducibilis), cyclic
    ("cub01", "x^3 - 2", 1, "cubic, 1 real", "S3"),
    ("cub02", "x^3 + x + 1", 1, "cubic, 1 real", "S3"),
    ("cub03", "x^3 - x - 1", 1, "cubic, 1 real", "S3"),
    ("cub04", "2*x^3 - 3*x + 5", 2, "cubic, complex root", "S3"),
    ("cub05", "x^3 - 3*x + 1", 1, "cubic, 3 real", "C3"),
    ("cub06", "x^3 - 7*x + 7", 2, "cubic, 3 real", "C3"),
    ("cub07", "x^3 - 3*x - 1", 3, "cubic, 3 real", "C3"),
    ("cub08", "x^3 - 4*x + 1", 1, "cubic, 3 real", "S3"),
    # quartics of each Galois group
    # k = 4: for k = 1 WolfSymb's root and Mathematica's Root differ (Mathematica orders the conjugate pairs -1.18 I,
    # 1.18 I, -1.90 I, 1.90 I; WolfSymb's root() orders by imaginary part: -1.90 I, -1.18 I, ...)
    ("qua01", "x^4 + 5*x^2 + 5", 4, "quartic", "C4"),
    ("qua02", "x^4 - 4*x^2 + 2", 4, "quartic", "C4"),
    ("qua03", "x^4 - 10*x^2 + 1", 2, "quartic", "V4"),
    ("qua04", "x^4 + 1", 1, "quartic", "V4"),
    ("qua05", "x^4 - 2", 2, "quartic", "D4"),
    ("qua06", "x^4 - x^3 - x^2 + x + 1", 1, "quartic", "D4"),
    ("qua07", "x^4 + 8*x + 12", 1, "quartic", "A4"),
    ("qua08", "x^4 + x + 1", 1, "quartic", "S4"),
    ("qua09", "x^4 - x - 1", 2, "quartic", "S4"),
    ("qua10", "x^4 + 2*x + 2", 3, "quartic", "S4"),
    # roots of unity (cyclotomic polynomials)
    ("cyc07", "x^6 + x^5 + x^4 + x^3 + x^2 + x + 1", 6, "root of unity", "C6"),
    ("cyc11", "x^10 + x^9 + x^8 + x^7 + x^6 + x^5 + x^4 + x^3 + x^2 + x + 1", 10, "root of unity", "C10"),
    ("cyc13", "x^12 + x^11 + x^10 + x^9 + x^8 + x^7 + x^6 + x^5 + x^4 + x^3 + x^2 + x + 1", 12, "root of unity", "C12"),
    ("cyc17", "x^16 + x^15 + x^14 + x^13 + x^12 + x^11 + x^10 + x^9 + x^8 + x^7 + x^6 + x^5 + x^4 + x^3 + x^2 + x + 1",
     16, "root of unity", "C16"),
    # 2 cos(2 pi/p): the largest real root of the minimal polynomial
    ("cos07", "x^3 + x^2 - 2*x - 1", 3, "2cos(2pi/7)", "C3"),
    ("cos09", "x^3 - 3*x + 1", 3, "2cos(2pi/9)", "C3"),
    ("cos11", "x^5 + x^4 - 4*x^3 - 3*x^2 + 3*x + 1", 5, "2cos(2pi/11)", "C5"),
    ("cos13", "x^6 + x^5 - 5*x^4 - 4*x^3 + 6*x^2 + 3*x - 1", 6, "2cos(2pi/13)", "C6"),
    ("cos17", "MINPOLY2COS 17", 8, "2cos(2pi/17)", "C8"),
    ("cos19", "MINPOLY2COS 19", 9, "2cos(2pi/19)", "C9"),
    ("cos23", "MINPOLY2COS 23", 11, "2cos(2pi/23)", "C11"),
    ("cos29", "MINPOLY2COS 29", 14, "2cos(2pi/29)", "C14"),
    ("cos31", "MINPOLY2COS 31", 15, "2cos(2pi/31)", "C15"),
    # solvable quintics
    ("qui01", "x^5 + x^4 - 4*x^3 - 3*x^2 + 3*x + 1", 1, "solvable quintic", "C5"),
    ("qui02", "x^5 - 110*x^3 - 55*x^2 + 2310*x + 979", 2, "solvable quintic", "C5"),
    ("qui03", "x^5 - 5*x + 12", 1, "solvable quintic", "D5"),
    ("qui04", "x^5 + 20*x + 32", 1, "solvable quintic", "D5"),
    ("qui05", "x^5 + 11*x + 44", 1, "solvable quintic", "D5"),
    ("qui06", "x^5 + 15*x + 12", 1, "solvable quintic", "F20"),
    ("qui07", "x^5 - 2", 3, "solvable quintic", "F20"),
    ("qui08", "2*x^5 + 3", 1, "solvable quintic", "F20"),
    ("qui09", "x^5 + 10*x^3 + 20*x - 4", 1, "solvable quintic", "F20"),
    ("qui10", "x^5 + 330*x - 4170", 1, "solvable quintic", "F20"),
    ("qui11", "x^5 - 5*x^3 + 5*x + 3", 2, "solvable quintic", "F20"),
    # solvable sextics and higher
    ("sex01", "x^6 + 3*x^3 + 3", 1, "sextic", "S3xC3"),
    ("sex02", "x^6 - 2*x^3 - 1", 1, "sextic", "D6"),
    ("sex03", "x^6 - 3*x^2 - 1", 1, "sextic", "A4"),
    ("sex04", "x^6 + 6*x^4 + 9*x^2 + 1", 1, "sextic", "C6"),
    ("sex05", "x^6 - 6*x^4 + 9*x^2 - 3", 1, "sextic", "C6"),
    ("sex06", "x^6 + 3*x^5 + 6*x^4 + 3*x^3 + 9*x + 9", 1, "sextic", "S3"),
    ("bin01", "x^7 - 3", 1, "binomial", "F42"),
    ("bin02", "x^8 - 2", 3, "binomial", "D8-type"),
    # not solvable (controls)
    ("uns01", "x^5 - x + 1", 1, "not solvable", "S5"),
    ("uns02", "x^5 + 20*x + 16", 1, "not solvable", "A5"),
    ("uns03", "x^6 + x + 1", 1, "not solvable", "S6"),
    ("uns04", "x^7 - 7*x + 3", 1, "not solvable", "PSL(3,2)"),
]


def polynomial(spec: str) -> str:
    """The polynomial text (expands MINPOLY2COS p to the minimal polynomial of 2 cos(2 pi/p))."""
    if not spec.startswith("MINPOLY2COS"):
        return spec
    p = int(spec.split()[1])
    from wolfsymb.toradicals import _zeta_true
    z = _zeta_true(p)
    a = z.add(z.inv(), 4096)
    cs = [int(c) for c in a.minimal_polynomial()]
    terms = []
    for k in range(len(cs) - 1, -1, -1):
        if cs[k]:
            terms.append(f"{cs[k]}*x^{k}")
    return " + ".join(terms).replace("+ -", "- ")
