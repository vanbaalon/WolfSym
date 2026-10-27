"""Galois groups of polynomials over Q (core plan C1b)."""
from build_reference import entry

G = ["algebraic-numbers"]
SETUP = "from wolfsymb import *\nfrom wolfsymb.galois import *\nx = symbol('x')"
CREDITS = """
- Frobenius cycle types modulo primes (Chebotarev density) as a filter on the candidate groups.
- Relative resolvents: R. P. Stauduhar, *The determination of Galois groups*, Math. Comp. 27 (1973); L. Soicher and
  J. McKay, *Computing Galois groups over the rationals*, J. Number Theory 20 (1985); K. Geissler and J. Klüners,
  *Galois group computation for rational polynomials*, J. Symbolic Comput. 30 (2000); Tschirnhaus transformations
  as in H. Cohen, *A Course in Computational Algebraic Number Theory*, GTM 138, §6.3.
- Transitive groups of degree <= 7 and their numbering: G. Butler and J. McKay, *The transitive groups of degree up to
  eleven*, Comm. Algebra 11 (1983); numbering as in GAP and the LMFDB. Reimplemented; no PARI or GAP code is used.
"""
KW = dict(module="wolfsymb.galois", guides=G, setup=SETUP, algorithms=CREDITS)

ENTRIES = [
    entry("galois_group", [("galois_group(poly, x=None)", "the Galois group of an irreducible polynomial over Q of "
                            "degree 2 to 7, as `TransitiveGroup(n, k)`.")],
          aliases=["galoisGroup", "GaloisGroup"], **KW,
          returns="GaloisGroup: degree, index, order, name, solvable, is_abelian(), generators() (permutations of the "
                  "roots in Mathematica's Root order), observed_cycle_types",
          trust="the resolvent test is numerical with a margin of more than 20 digits and is cross-checked against "
                "the Frobenius cycle types; a contradiction raises an error",
          details=["Mathematica 15 has the symbol `GaloisGroup` without an implementation for polynomials, so the "
                   "results are checked against the discriminant, the Frobenius cycle types and classical examples.",
                   "`to_radicals` uses it to skip the cyclotomic search for non-abelian fields (Kronecker–Weber), and "
                   "`is_solvable_quintic` when Dummit's resolvent has a repeated root."],
          examples={"Basic examples": ["galois_group(x**5 - 5*x + 12)", "g = galois_group(x**7 - 7*x + 3)\ng.name, g.order, g.solvable",
                                       "%ws\ngaloisGroup(x^5 - 2)"],
                    "Scope": ["galois_group(x**3 - 3*x + 1, x=x).order",
                              "[galois_group(p).name for p in [x**3 - 2, x**4 + 1, x**4 - 2, x**6 + x**5 + x**4 + x**3 + x**2 + x + 1]]",
                              "galois_group(x**3 - 3*x + 1).is_abelian(), galois_group(x**3 - 2).is_abelian()",
                              "galois_group(x**5 - 2).generators()"]},
          errors={"E_UNSUPPORTED_DOMAIN": "reducible polynomial, or degree above 7"},
          related=["transitive_group", "to_radicals", "splitting_field"]),

    entry("transitive_group", [("transitive_group(n, k)", "the transitive group TransitiveGroup(n, k) of degree n <= 7.")],
          aliases=["transitiveGroup", "TransitiveGroup"], **KW,
          examples={"Basic examples": ["g = transitive_group(5, 3)\ng.name, g.order, g.solvable",
                                       "%ws\ntransitiveGroup(4, 3)"]},
          related=["galois_group"]),
]
