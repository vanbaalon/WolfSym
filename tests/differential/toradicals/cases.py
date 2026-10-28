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
    # solvable sextics and octics without a functional decomposition (wave 9: subfield towers), most with a
    # real root 1; built as beta + sqrt(beta), sqrt(d) + cubic, cubics over quadratic fields, ...
    ("sol01", "x^6 - 2*x^4 - 6*x^3 - 9*x^2 - 4*x + 1", 1, "solvable sextic", "6T7"),
    ("sol02", "x^6 - 8*x^4 - 2*x^3 + 13*x^2 - 10*x - 1", 1, "solvable sextic", "6T3"),
    ("sol03", "x^6 - 21*x^4 + 2*x^3 + 84*x^2 + 24*x - 19", 1, "solvable sextic", "6T1"),
    ("sol04", "x^6 - 5*x^4 - 8*x^3 - 15*x^2 - 16*x - 1", 1, "solvable sextic", "6T11"),
    ("sol05", "x^6 - 15*x^4 - 10*x^3 + 42*x^2 + 54*x + 17", 1, "solvable sextic", "6T6"),
    ("sol06", "x^6 + 3*x^4 - 2*x^3 + 36*x^2 + 24*x + 109", 1, "solvable sextic", "6T1"),
    ("sol07", "x^6 + 9*x^4 - 6*x^3 + 27*x^2 + 54*x + 36", 1, "solvable sextic", "6T2"),
    ("sol08", "x^6 - 12*x^5 + 42*x^4 - 38*x^3 + 3*x^2 + 6*x - 1", 1, "solvable sextic", "6T1"),
    ("sol09", "x^6 - 4*x^5 + 6*x^4 - 12*x^3 + 13*x^2 - 6*x + 1", 1, "solvable sextic", "6T7"),
    ("sol10", "x^6 - 14*x^4 - 26*x^3 - 21*x^2 - 18*x + 10", 1, "solvable sextic", "6T11"),
    ("sol11", "x^6 - 14*x^4 - 26*x^3 + 51*x^2 - 8*x - 5", 1, "solvable sextic", "6T11"),
    ("sol12", "x^6 - 2*x^3 - 2*x^2 + 1", 1, "solvable sextic", "6T13"),
    ("sol13", "x^6 - 2*x^4 - 2*x^3 - 2*x^2 + 2*x + 1", 1, "solvable sextic", "6T13"),
    ("sol14", "x^8 - 2*x^5 - 11*x^4 - 22*x^3 - 20*x^2 - 6*x + 1", 1, "solvable octic", "8T44"),
    ("sol15", "x^8 + 4*x^6 - 8*x^5 + 6*x^4 + 8*x^3 + 4*x^2 + 1", 1, "solvable octic", "8T39"),
    ("sol16", "x^8 - 16*x^6 + 68*x^4 - 128*x^2 + 4", 1, "solvable octic", "8T9"),
    ("sol17", "x^8 + 6*x^6 + 20*x^5 + 36*x^4 + 40*x^3 + 136*x^2 + 240*x + 176", 1, "solvable octic", "8T27"),
    ("sol18", "x^8 - 20*x^6 - 16*x^5 + 94*x^4 + 128*x^3 - 12*x^2 - 64*x - 17", 1, "solvable octic", "8T27"),
    ("sol19", "x^8 - 24*x^6 - 40*x^5 + 118*x^4 + 96*x^3 - 152*x^2 - 56*x + 49", 1, "solvable octic", "8T31"),
    ("sol20", "x^8 - 4*x^6 + 2*x^4 - 32*x^3 - 68*x^2 - 48*x - 9", 1, "solvable octic", "8T30"),
    ("sol21", "x^8 + 16*x^5 + 96*x^4 + 240*x^3 + 312*x^2 + 288*x + 252", 1, "solvable octic", "8T38"),
    ("sol22", "x^8 - 8*x^6 - 2*x^5 + 22*x^4 - 8*x^3 - 55*x^2 + 26*x + 7", 1, "solvable octic", "8T24"),
    ("sol23", "x^8 - 12*x^6 + 50*x^4 - 180*x^2 + 49", 1, "solvable octic", "8T9"),
    ("sol24", "x^8 + 2*x^7 - 8*x^6 - 20*x^5 + 6*x^4 + 50*x^3 + 67*x^2 + 52*x + 19", 1, "solvable octic", "8T35"),
    ("sol25", "x^8 - 40*x^6 + 352*x^4 - 960*x^2 + 576", 1, "solvable octic", "8T3"),
    ("sol26", "x^8 + 4*x^6 - 2*x^5 + 4*x^4 + 4*x^3 + 17*x^2 + 8*x + 1", 1, "solvable octic", "8T24"),
    ("sol27", "x^8 - 2*x^5 - 4*x^4 + x^2 + 2*x + 1", 1, "solvable octic", "8T47"),
    ("sol28", "x^8 + 4*x^6 - 2*x^4 + 3", 1, "solvable octic", "8T44"),
    ("sol29", "x^8 + 2*x^6 - 2*x^5 + 3*x^4 - 2*x^3 - 2*x^2 - 2*x + 1", 1, "solvable octic", "8T47"),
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
