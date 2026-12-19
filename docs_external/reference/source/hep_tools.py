"""Reference sources: tools for multiloop computations (IBP reduction; symbols, intersection numbers and
Feynman-integral differential equations follow)."""

from build_reference import entry

SETUP = "from wolfsymb import symbols\nfrom wolfsymb.ibp import Family\nk, p = symbols('k p')\n"

IBP_CREDITS = """
- Integration by parts: K. G. Chetyrkin, F. V. Tkachov, *Integration by parts: the algorithm to calculate
  β-functions in 4 loops*, Nucl. Phys. B 192 (1981) 159; F. V. Tkachov, Phys. Lett. B 100 (1981) 65.
- Laporta's algorithm: S. Laporta, *High-precision calculation of multiloop Feynman integrals by difference
  equations*, Int. J. Mod. Phys. A 15 (2000) 5087, [hep-ph/0102033](https://arxiv.org/abs/hep-ph/0102033).
- Finite fields and functional reconstruction: A. von Manteuffel, R. M. Schabinger,
  [arXiv:1406.4513](https://arxiv.org/abs/1406.4513); T. Peraro, [arXiv:1608.01902](https://arxiv.org/abs/1608.01902)
  and *FiniteFlow*, [arXiv:1905.08019](https://arxiv.org/abs/1905.08019); J. Klappert, F. Lange, *FireFly*,
  [arXiv:1904.00009](https://arxiv.org/abs/1904.00009), [arXiv:2004.01463](https://arxiv.org/abs/2004.01463).
- Equation selection by a numeric probe, as in *Kira*: P. Maierhöfer, J. Usovitsch, P. Uwer,
  [arXiv:1705.05610](https://arxiv.org/abs/1705.05610); J. Klappert, F. Lange, P. Maierhöfer, J. Usovitsch,
  [arXiv:2008.06494](https://arxiv.org/abs/2008.06494); F. Lange, J. Usovitsch, Z. Wu (Kira 3),
  [arXiv:2505.20197](https://arxiv.org/abs/2505.20197).
- Zero sectors: R. N. Lee, A. A. Pomeransky, *Critical points and number of master integrals*,
  [arXiv:1308.6676](https://arxiv.org/abs/1308.6676); R. N. Lee, *LiteRed*, [arXiv:1212.2685](https://arxiv.org/abs/1212.2685),
  [arXiv:1310.1145](https://arxiv.org/abs/1310.1145).
- Sector symmetries from the Symanzik polynomials: A. Pak, [arXiv:1111.0868](https://arxiv.org/abs/1111.0868); loop-momentum
  maps for integrals with numerators as in *LiteRed* (Lee, arXiv:1212.2685) and *Kira* (Maierhöfer, Usovitsch, Uwer,
  [arXiv:1705.05610](https://arxiv.org/abs/1705.05610)).
- IBP relations without doubled propagators from syzygies: J. Gluza, K. Kajda, D. A. Kosower,
  [arXiv:1009.0472](https://arxiv.org/abs/1009.0472); R. M. Schabinger, [arXiv:1111.4220](https://arxiv.org/abs/1111.4220)
  (linear-algebra ansatz); H. Ita, [arXiv:1510.05626](https://arxiv.org/abs/1510.05626); K. J. Larsen, Y. Zhang,
  [arXiv:1511.01071](https://arxiv.org/abs/1511.01071); *NeatIBP*, Z. Wu, J. Boehm, R. Ma, H. Xu, Y. Zhang,
  [arXiv:2305.08783](https://arxiv.org/abs/2305.08783); Baikov representation: P. A. Baikov,
  [hep-ph/9603267](https://arxiv.org/abs/hep-ph/9603267).
- Related public reducers: FIRE (A. V. Smirnov, F. S. Chuharev, M. Zeng, [arXiv:1901.07808](https://arxiv.org/abs/1901.07808),
  [arXiv:2311.02370](https://arxiv.org/abs/2311.02370)), Reduze 2 (A. von Manteuffel, C. Studerus,
  [arXiv:1201.4330](https://arxiv.org/abs/1201.4330)), NeatIBP ([arXiv:2305.08783](https://arxiv.org/abs/2305.08783)),
  Blade ([arXiv:2405.14621](https://arxiv.org/abs/2405.14621)).
"""

SYMSETUP = "from wolfsymb import symbols, polyLog, log, mpl\nfrom wolfsymb.symbol_calculus import *\nx, y, z = symbols('x y z')\n"

SYMBOL_CREDITS = """
- Symbols of polylogarithms: A. B. Goncharov, *Galois symmetries of fundamental groupoids and noncommutative
  geometry*, Duke Math. J. 128 (2005) 209, [math/0208144](https://arxiv.org/abs/math/0208144); A. B. Goncharov,
  M. Spradlin, C. Vergu, A. Volovich, *Classical polylogarithms for amplitudes and Wilson loops*,
  [arXiv:1006.5703](https://arxiv.org/abs/1006.5703); C. Duhr, H. Gangl, J. R. Rhodes, *From polygons and symbols to
  polylogarithmic functions*, [arXiv:1110.0458](https://arxiv.org/abs/1110.0458); conventions of C. Duhr,
  *Mathematical aspects of scattering amplitudes*, [arXiv:1411.7538](https://arxiv.org/abs/1411.7538).
- Total-differential recursion and the hexagon alphabet: L. J. Dixon, J. M. Drummond, J. M. Henn,
  [arXiv:1108.4461](https://arxiv.org/abs/1108.4461); dimensions of integrable spaces: S. Caron-Huot, L. J. Dixon,
  F. Dulat, M. von Hippel, A. J. McLeod, G. Papathanasiou, [arXiv:1906.07116](https://arxiv.org/abs/1906.07116).
- Integrable spaces modulo primes: V. Mitev, Y. Zhang, *SymBuild*, [arXiv:1809.05101](https://arxiv.org/abs/1809.05101)
  ([code](https://github.com/vladimirmitev/SymbolBuilding-development)).
- Coaction on multiple polylogarithms: A. B. Goncharov, [math/0208144](https://arxiv.org/abs/math/0208144) (the
  polygon formula); F. Brown, *On the decomposition of motivic multiple zeta values*,
  [arXiv:1102.1310](https://arxiv.org/abs/1102.1310); C. Duhr, *Hopf algebras, coproducts and symbols*,
  [arXiv:1203.0454](https://arxiv.org/abs/1203.0454); S. Abreu, R. Britto, C. Duhr, E. Gardi,
  [arXiv:1703.05064](https://arxiv.org/abs/1703.05064).
- Lifting symbols to functions in a fibration basis: the FiberSymbol algorithm of *PolyLogTools*
  (Duhr, Dulat, [arXiv:1904.07279](https://arxiv.org/abs/1904.07279), §8.5); linear reducibility and fibration bases:
  F. Brown, [arXiv:0804.1660](https://arxiv.org/abs/0804.1660); E. Panzer, *HyperInt*,
  [arXiv:1403.3385](https://arxiv.org/abs/1403.3385).
- Steinmann relations for symbols: S. Caron-Huot, L. J. Dixon, A. McLeod, M. von Hippel, *Bootstrapping a five-loop
  amplitude using Steinmann relations*, [arXiv:1609.00669](https://arxiv.org/abs/1609.00669); cluster adjacency:
  J. Drummond, J. Foster, Ö. Gürdoğan, [arXiv:1710.10953](https://arxiv.org/abs/1710.10953).
- Exact bases by modular reconstruction: P. S. Wang, M. J. T. Guy, J. H. Davenport (rational reconstruction, 1982);
  the FLINT library ([flintlib.org](https://flintlib.org)).
- Related public code: *PolyLogTools*, C. Duhr, F. Dulat, [arXiv:1904.07279](https://arxiv.org/abs/1904.07279);
  *HyperInt*, E. Panzer, [arXiv:1403.3385](https://arxiv.org/abs/1403.3385).
"""

INTSETUP = "from wolfsymb import symbols\nfrom wolfsymb.intersection import *\nz, a, b, c, x = symbols('z a b c x')\nw = twisted_dlog(z**a * (z - 1)**b, z)\n"

INTERSECTION_CREDITS = """
- Intersection numbers of twisted cocycles: K. Cho, K. Matsumoto, *Intersection theory for twisted cohomologies and
  twisted Riemann's period relations I*, Nagoya Math. J. 139 (1995) 67; K. Matsumoto, Osaka J. Math. 35 (1998) 873.
- Feynman integrals: P. Mastrolia, S. Mizera, *Feynman integrals and intersection theory*,
  [arXiv:1810.03818](https://arxiv.org/abs/1810.03818) (normalisation used here, without 2πi);
  H. Frellesvig, F. Gasparotto, S. Laporta, M. K. Mandal, P. Mastrolia, L. Mattiazzi, S. Mizera,
  [arXiv:1901.11510](https://arxiv.org/abs/1901.11510), [arXiv:1907.02000](https://arxiv.org/abs/1907.02000),
  [arXiv:2008.04823](https://arxiv.org/abs/2008.04823); recursive (fibration) intersection numbers: S. Mizera,
  [arXiv:1711.00469](https://arxiv.org/abs/1711.00469), Frellesvig et al.
  [arXiv:1910.11852](https://arxiv.org/abs/1910.11852); S. Weinzierl, [arXiv:2002.01930](https://arxiv.org/abs/2002.01930);
  G. Fontana, T. Peraro, [arXiv:2304.14336](https://arxiv.org/abs/2304.14336); G. Brunello, V. Chestnov, G. Crisanti,
  H. Frellesvig, M. K. Mandal, P. Mastrolia, [arXiv:2401.01897](https://arxiv.org/abs/2401.01897).
- Number of master integrals from critical points: R. N. Lee, A. A. Pomeransky,
  [arXiv:1308.6676](https://arxiv.org/abs/1308.6676).
"""

DESETUP = ("from wolfsymb import symbols, rational, I\nfrom wolfsymb.feynman_de import *\nx, eps = symbols('x eps')\n"
           "box = [[-eps/x, 0, 0], [0, 0, 0], [-2*eps/x + 2*eps/(1 + x), 2*eps/(1 + x), -eps/x + eps/(1 + x)]]\n")

DE_CREDITS = """
- Canonical (ε-form) differential equations: J. M. Henn, *Multiloop integrals in dimensional regularization made
  simple*, [arXiv:1304.1806](https://arxiv.org/abs/1304.1806); *Lectures on differential equations for Feynman
  integrals*, [arXiv:1412.2296](https://arxiv.org/abs/1412.2296) (the one-loop box example).
- Reduction to ε-form: R. N. Lee, *Reducing differential equations for multiloop master integrals*,
  [arXiv:1411.0911](https://arxiv.org/abs/1411.0911) (the constant ε-factorising gauge implemented here);
  *Libra*, [arXiv:2012.00279](https://arxiv.org/abs/2012.00279); R. N. Lee, A. A. Pomeransky,
  [arXiv:1707.07856](https://arxiv.org/abs/1707.07856); *Fuchsia*, O. Gituliar, V. Magerya,
  [arXiv:1701.04269](https://arxiv.org/abs/1701.04269) (the balances, Fuchsification and normalisation follow Fuchsia's
  algorithm); *epsilon*, M. Prausa, [arXiv:1701.00725](https://arxiv.org/abs/1701.00725);
  *CANONICA*, C. Meyer, [arXiv:1611.01087](https://arxiv.org/abs/1611.01087), [arXiv:1705.06252](https://arxiv.org/abs/1705.06252).
- Certified numerical transport (implemented here on the Pfaffian kernel of the hypergeometric engine): M. Mezzarobba,
  *Rigorous multiple-precision evaluation of D-finite functions*, [arXiv:1607.01967](https://arxiv.org/abs/1607.01967),
  and *NumGfun*, [arXiv:1002.3077](https://arxiv.org/abs/1002.3077); FLINT/Arb ball arithmetic (F. Johansson).
- Other numerical approaches to Feynman DEs: F. Moriello, [arXiv:1907.13234](https://arxiv.org/abs/1907.13234); *DiffExp*,
  M. Hidding, [arXiv:2006.05510](https://arxiv.org/abs/2006.05510); *AMFlow*, X. Liu, Y.-Q. Ma,
  [arXiv:2201.11669](https://arxiv.org/abs/2201.11669); M. Mezzarobba, [arXiv:1607.01967](https://arxiv.org/abs/1607.01967).
"""

HPLSETUP = "from wolfsymb import symbols, parse\nfrom wolfsymb.hpl_algebra import *\nx, z = symbols('x z')\n"

HPL_CREDITS = """
- Harmonic polylogarithms, shuffle algebra, values at 1 and argument transformations: E. Remiddi, J. A. M. Vermaseren,
  *Harmonic polylogarithms*, [arXiv:hep-ph/9905237](https://arxiv.org/abs/hep-ph/9905237); T. Gehrmann, E. Remiddi,
  [arXiv:hep-ph/0107173](https://arxiv.org/abs/hep-ph/0107173) (numerical evaluation and transformations);
  D. Maître, *HPL, a Mathematica implementation*, [arXiv:hep-ph/0507152](https://arxiv.org/abs/hep-ph/0507152),
  [arXiv:hep-ph/0703052](https://arxiv.org/abs/hep-ph/0703052); J. Vollinga, S. Weinzierl, *GiNaC*,
  [arXiv:hep-ph/0410259](https://arxiv.org/abs/hep-ph/0410259); J. Ablinger, *HarmonicSums*,
  [arXiv:1011.1176](https://arxiv.org/abs/1011.1176); C. Duhr, F. Dulat, *PolyLogTools*,
  [arXiv:1904.07279](https://arxiv.org/abs/1904.07279).
- Single-valued HPLs: F. Brown, *Single-valued multiple polylogarithms in one variable*, C. R. Acad. Sci. Paris
  338 (2004) 527; L. J. Dixon, C. Duhr, J. Pennington, *Single-valued harmonic polylogarithms and the multi-Regge
  limit*, [arXiv:1207.0186](https://arxiv.org/abs/1207.0186) (conventions and test values here); O. Schnetz,
  *Graphical functions and single-valued multiple polylogarithms*, [arXiv:1302.6445](https://arxiv.org/abs/1302.6445)
  (*HyperlogProcedures*).
"""

SSUMSETUP = "from wolfsymb import diff, evaluate, parse\nfrom wolfsymb.harmonic_sums import *\n"
SSUM_CREDITS = """- Mellin representation of S(n) in harmonic polylogarithms (at most k terms for k indices); its Taylor
  expansion at n = 0 in values at 1, the recurrence in n for the other integers, the expansion of the integrand at
  x = 1 for n → ∞: J. A. M. Vermaseren, [hep-ph/9806280](https://arxiv.org/abs/hep-ph/9806280); E. Remiddi,
  J. A. M. Vermaseren, [hep-ph/9905237](https://arxiv.org/abs/hep-ph/9905237); J. Blümlein,
  [arXiv:0901.3106](https://arxiv.org/abs/0901.3106).
- Continuations from even and odd arguments: A. V. Kotikov, V. N. Velizhanin,
  [hep-ph/0501274](https://arxiv.org/abs/hep-ph/0501274)."""
SV_CREDITS = HPL_CREDITS + """
- Symmetries of the sphere with three punctures and conjugation of single-valued HPLs: F. Brown (2004, above);
  O. Schnetz, [arXiv:1302.6445](https://arxiv.org/abs/1302.6445).
- Integration by parts with the Koba-Nielsen measure and the folded crossing maps: O. Schlotterer, S. Stieberger,
  [arXiv:1205.1516](https://arxiv.org/abs/1205.1516); F. Brown, C. Dupont,
  [arXiv:1810.07682](https://arxiv.org/abs/1810.07682); P. Vanhove, F. Zerbini,
  [arXiv:1812.03018](https://arxiv.org/abs/1812.03018).
- Nested sums Z_b(n): S. Moch, P. Uwer, S. Weinzierl, [arXiv:hep-ph/0110083](https://arxiv.org/abs/hep-ph/0110083).
- The analytic continuation of zeta(n + 2 eps, b): arXiv:2607.21139, App. D.
"""
GF_CREDITS = """
- Graphical functions: O. Schnetz, [arXiv:1302.6445](https://arxiv.org/abs/1302.6445) (implemented in his
  HyperlogProcedures); periods of φ⁴ theory and completion: O. Schnetz, [arXiv:0801.2856](https://arxiv.org/abs/0801.2856).
"""
SVG_CREDITS = """
- Single-valued polylogarithms: F. Brown, C. R. Acad. Sci. Paris 338 (2004) 527; V. Del Duca et al.,
  [arXiv:1606.08807](https://arxiv.org/abs/1606.08807); C. Duhr, F. Dulat, *PolyLogTools*,
  [arXiv:1904.07279](https://arxiv.org/abs/1904.07279).
- Primitives and the residue theorem: O. Schnetz, [arXiv:1302.6445](https://arxiv.org/abs/1302.6445).
"""
GRAPH_CREDITS = """
- Graph polynomials and parametric Feynman integrals: C. Bogner, S. Weinzierl, *Feynman graph polynomials*,
  [arXiv:1002.3458](https://arxiv.org/abs/1002.3458); spanning forest polynomials: F. Brown, K. Yeats,
  [arXiv:0910.5429](https://arxiv.org/abs/0910.5429).
- Functionality and conventions (Euclidean φ, edge lists) after *HyperInt*: E. Panzer, *Algorithms for the symbolic
  integration of hyperlogarithms with applications to Feynman integrals*, Comput. Phys. Commun. 188 (2015) 148,
  [arXiv:1403.3385](https://arxiv.org/abs/1403.3385).
- Polynomial reduction and linear reducibility: F. Brown, *The massless higher-loop two-point function*,
  [arXiv:0804.1660](https://arxiv.org/abs/0804.1660); *On the periods of some Feynman integrals*,
  [arXiv:0910.0114](https://arxiv.org/abs/0910.0114) (the Fubini reduction and compatibility graphs).
"""
PLT_CREDITS = """
- Functionality and conventions after *PolyLogTools*: C. Duhr, F. Dulat, *PolyLogTools — polylogs for the masses*,
  JHEP 08 (2019) 135, [arXiv:1904.07279](https://arxiv.org/abs/1904.07279).
- Lyndon words and the shuffle algebra: D. E. Radford, J. Algebra 58 (1979) 432; C. Reutenauer, *Free Lie algebras*.
- The Lie coalgebra of symbols and the classical-polylogarithm criterion: A. B. Goncharov,
  [math/0208144](https://arxiv.org/abs/math/0208144); A. B. Goncharov, M. Spradlin, C. Vergu, A. Volovich,
  [arXiv:1006.5703](https://arxiv.org/abs/1006.5703); C. Duhr, H. Gangl, J. R. Rhodes,
  [arXiv:1110.0458](https://arxiv.org/abs/1110.0458).
"""
GSETUP = "from wolfsymb import parse\nfrom wolfsymb.feynman_graph import *\nbox = [(1, 2), (2, 3), (3, 4), (4, 1)]\n"
PSETUP = "from wolfsymb import parse\nfrom wolfsymb.mpl_tools import *\nfrom wolfsymb.symbol_calculus import *\n"
SVSETUP = "from wolfsymb import symbols, parse\nfrom wolfsymb.hpl_algebra import *\nz, s, t, n, eps = symbols('z s t n eps')\n"


GUIDE = dict(
    name="multiloop",
    title="Multiloop Feynman integrals",
    summary="""
Tools for multiloop computations in quantum field theory: integration-by-parts reduction of Feynman integrals to
master integrals, Symanzik polynomials and scaleless sectors; symbol calculus for multiple polylogarithms and the
dimensions of integrable function spaces; intersection numbers of twisted cohomology (decomposition into masters,
differential equations); differential equations for Feynman integrals (gauge transformations, Fuchsian and ε-form
checks, the constant ε-factorising gauge, canonical solutions in multiple polylogarithms); harmonic polylogarithms
(shuffle algebra, values at 1, argument transformations, series) and Brown's single-valued HPLs.
""",
    sections=[
        ("IBP reduction", ["ibp.Family", "ibp.Family.reduce", "ibp.Family.sector_is_zero", "ibp.Family.symanzik"]),
        ("Symbol calculus", ["symbol_calculus.symbol_of", "symbol_calculus.SB", "symbol_calculus.alphabet",
                             "symbol_calculus.integrability_failures", "symbol_calculus.is_integrable",
                             "symbol_calculus.symbol_derivative", "symbol_calculus.last_entries",
                             "symbol_calculus.symbol_shuffle", "symbol_calculus.integrable_dimensions",
                             "symbol_calculus.integrable_basis", "symbol_calculus.lift_symbol", "symbol_calculus.coaction"]),
        ("Intersection numbers", ["intersection.twisted_dlog", "intersection.intersection_number",
                                  "intersection.intersection_matrix", "intersection.decompose",
                                  "intersection.connection_matrix", "intersection.count_masters",
                                  "intersection.intersection_number_2", "intersection.decompose_2"]),
        ("Differential equations", ["feynman_de.gauge_transform", "feynman_de.singular_points", "feynman_de.is_fuchsian",
                                    "feynman_de.is_epsilon_form", "feynman_de.epsilon_factor",
                                    "feynman_de.solve_canonical", "feynman_de.balance", "feynman_de.fuchsify",
                                    "feynman_de.normalize", "feynman_de.epsilon_form",
                                    "feynman_de.block_triangular", "feynman_de.transport"]),
        ("Harmonic polylogarithms", ["hpl_algebra.shuffle_expand", "hpl_algebra.at_one", "hpl_algebra.transform",
                                     "hpl_algebra.series", "hpl_algebra.svhpl"]),
        ("Feynman graphs and linear reducibility", ["feynman_graph.graph_polynomial", "feynman_graph.polynomial_reduction"]),
        ("Hyperlogarithm integration", ["hyperlog.hyperint", "hyperlog.fibration_basis", "hyperlog.hyperint_eps",
                                        "feynman_graph.feynman_integral"]),
        ("Words and the Lie coalgebra of symbols", ["mpl_tools.lyndon_decompose", "mpl_tools.g_to_li",
                                                    "symbol_calculus.is_classical", "symbol_calculus.coproduct_component"]),
        ("Single-valued polylogarithms", ["hpl_algebra.sv_reduce", "hpl_algebra.sv_transform", "hpl_algebra.sv_at_one",
                                          "hpl_algebra.sv_series", "hpl_algebra.sv_diagonal", "hpl_algebra.kn_shift",
                                          "hpl_algebra.zeta_reg",
                                          "sv_mpl.sv_expand", "sv_mpl.sv_integrate", "sv_mpl.sv_plane_integral",
                                          "sv_mpl.sv_plane_integral_sv", "sv_mpl.sv_fibration", "sv_mpl.sv_log"]),
        ("Nested harmonic sums", ["harmonic_sums.ssum_series", "harmonic_sums.ssum_mellin"]),
        ("Graphical functions", ["graphical.graphical_function", "graphical.phi4_period"]),
    ],
    tutorial="""
```python
from wolfsymb import symbols
from wolfsymb.ibp import Family
k, p1, p2 = symbols("k p1 p2")
tri = Family([k], [p1, p2], [k**2, (k + p1)**2, (k + p1 + p2)**2],
             {(p1, p1): 0, (p2, p2): 0, (p1, p2): 5/2})     # s = (p1 + p2)^2 = 5
r = tri.reduce([(1, 1, 1)])
r.masters                                    # [(1, 0, 1)]: the bubble in s
r.rule((1, 1, 1))                            # {(1, 0, 1): -2 (d - 3)/(5 (d - 4))}
```
""",
)

ENTRIES = [
    entry("ibp.Family", module="wolfsymb.ibp", setup=SETUP,
          usage=[("Family(loop, external, propagators, kinematics)", "an integral family I(a) = ∫ Π d^d k / Π D_b^(a_b): loop momenta, independent external momenta, the N = L(L+1)/2 + L E propagators (irreducible numerators included) and the values {(p_i, p_j): number} of all external scalar products.")],
          details=["Propagators are taken literally (D = q² − m² or q² + m²); the IBP identities do not depend on the signature, but the normalisation of the results does.",
                   "Kinematic invariants and masses are rational numbers or linear forms in symbols (s/2, −(s + t)/2, msq: use a symbol for m²); results are exact rational functions of d and the symbols.",
                   "With symbols, the coefficients are reconstructed along random lines v = t z + s (Thiele in t, dense interpolation of the homogeneous t-coefficients, CRT), as in FiniteFlow and FireFly."],
          examples={"Basic examples": ["bubble = Family([k], [p], [k**2, (k + p)**2], {(p, p): 3})\nbubble.reduce([(1, 2)]).rules()"],
                    "Scope": ["from wolfsymb import symbol\ns = symbol('s')\nFamily([k], [p], [k**2, (k + p)**2], {(p, p): s}).reduce([(2, 2)]).rules()"]},
          algorithms=IBP_CREDITS,
          related=["ibp.Family.reduce"], guides=["multiloop"]),

    entry("ibp.Family.reduce", module="wolfsymb.ibp", setup=SETUP + "bubble = Family([k], [p], [k**2, (k + p)**2], {(p, p): 3})\n",
          usage=[("family.reduce(targets)", "the reduction of each target index tuple to master integrals, exact in d."),
                 ("family.reduce(targets, d=symbol('D'), max_dots=r, max_numerator=s, threads=n)", "another symbol for the dimension, the seed limits, the parallel samples."),
                 ("family.reduce(targets, symmetries=k)", "sector symmetries: 0 none, 1 numerator-free integrals only, 2 (default) also integrals with numerators."),
                 ("family.reduce(targets, syzygy_degree=D, laporta=False)", "IBP relations without dots from Baikov syzygies of degree ≤ D (opt-in; numeric kinematics), alone or added to the standard seeds.")],
          details=["Laporta's algorithm: IBP identities on seeds in every non-zero subsector of the targets (extra powers ≤ max_dots, numerator powers ≤ max_numerator, by default those of the targets), integrals ordered by lines, sector, dots and numerators, elimination from the most complex integral down.",
                   "Over finite fields: a numeric probe selects the independent equations; samples in d over several 62-bit primes; Thiele interpolation in d, Chinese remaindering and rational reconstruction, confirmed on an extra prime.",
                   "Zero (scaleless) sectors by the Lee–Pomeransky criterion; sectors whose Symanzik polynomials agree up to relabelling are identified (Pak's algorithm).",
                   "With numerators, the loop-momentum map k → A k + B p (det A = ±1) realising the relabelling on the lines of the sector is solved for by matching line momenta up to sign, as in LiteRed and Kira. The remaining propagators and ISPs are rewritten in the target sector. Relations whose coefficients would be non-linear in symbolic kinematics are skipped.",
                   "Syzygy seeding: in the Baikov representation (z_b = D_b, P the Gram determinant, exponent γ = (d − L − E − 1)/2), the vectors with Σ a_i ∂_i P = b P and z_i | a_i on the lines of the sector give IBP relations Σ ∂_i a_i + γ b − Σ ν_i a_i / z_i without raised powers. The syzygies are found by a degree-D ansatz (b of degree ≤ D − 1), whose sparse kernel is computed modulo primes, sector by sector in parallel, and lifted to Q. On the one-loop box, degree 2 alone reproduces the Laporta reduction. On the planar double box, degree 2 leaves one numerator integral of the top sector; degree 3 gives the 8 masters and the same coefficients in about 20 s (the Laporta seeds take a fraction of a second): the ansatz in all N variables is still large. Solving on cuts or reducing the module, as NeatIBP does, would shrink it further.",
                   "Masters are reported as far as the targets need them. The result has `masters`, `rule(t)`, `rules()`, `zero_sectors` and `stats`."],
          examples={"Basic examples": ["r = bubble.reduce([(1, 2), (2, 2)])\n(r.masters, r.rules())"],
                    "Options": ["from wolfsymb import symbol\nbubble.reduce([(1, 2)], d=symbol('D'), max_dots=2, max_numerator=1, threads=2).rules()"],
                    "Scope": ["t = Family([k], [], [k**2 - 2])\nt.reduce([(2,), (3,)]).rules()",
                              "k1, k2 = symbols('k1 k2')\nsun = Family([k1, k2], [p], [k1**2 - 1, k2**2 - 1, (k1 + k2 + p)**2 - 1, (k1 + p)**2, (k2 + p)**2], {(p, p): 3})\nsun.reduce([(2, 1, 1, 0, 0)]).masters"]},
          algorithms=IBP_CREDITS,
          related=["ibp.Family", "ibp.Family.sector_is_zero"], guides=["multiloop"]),

    entry("ibp.Family.sector_is_zero", module="wolfsymb.ibp", setup=SETUP + "bubble = Family([k], [p], [k**2, (k + p)**2], {(p, p): 3})\n",
          usage=[("family.sector_is_zero(sector)", "whether a sector (an index tuple, or a bit mask with bit b set when a_b > 0) is scaleless.")],
          details=["Lee–Pomeransky: the sector is zero when Σ c_b x_b ∂_b(U + F) = U + F has a solution c on the sector's Feynman parameters."],
          examples={"Basic examples": ["(bubble.sector_is_zero((1, 1)), bubble.sector_is_zero((0, 1)))"]},
          related=["ibp.Family.symanzik"], guides=["multiloop"]),

    entry("ibp.Family.symanzik", module="wolfsymb.ibp", setup=SETUP + "bubble = Family([k], [p], [k**2, (k + p)**2], {(p, p): 3})\n",
          usage=[("family.symanzik()", "(U, F), the Symanzik polynomials in the Feynman parameters x1, …, xN."),
                 ("family.symanzik(x)", "in the given symbols.")],
          details=["Σ x_b D_b = k^T A k + 2 B·k + C: U = det A, F = Σ adj(A)_{ll'} B_l·B_l' − C U (the sign convention of the propagators as given)."],
          examples={"Basic examples": ["bubble.symanzik()"]},
          related=["ibp.Family.sector_is_zero"], guides=["multiloop"]),
]

ENTRIES += [
    entry("symbol_calculus.symbol_of", module="wolfsymb.symbol_calculus", setup=SYMSETUP,
          usage=[("symbol_of(e)", "the symbol of e as Σ c SB(l1, …, ln): log, polyLog(n, x), mpl(y, a1, …) = G(a1, …; y), hpl(x, a1, …), their products and sums."),
                 ("symbol_of(e, keep_constants=True)", "keeps rational constants as prime letters (as PolyLogTools does).")],
          details=["Conventions of Duhr: the first entry carries branch cuts, the last the derivative (dF = Σ F_a dlog a gives S(F) = Σ S(F_a) ⊗ a). Entries are factored into irreducible letters with a normalised sign; torsion (±1) and, by default, rational constants are dropped; the symbol of an MZV or π is 0.",
                   "Goncharov's G via dI(a0; a1…an; a_{n+1}) = Σ_i I(…â_i…)[dlog(a_{i+1} − a_i) − dlog(a_{i−1} − a_i)], dlog 0 dropped (shuffle regularisation)."],
          examples={"Basic examples": ["symbol_of(polyLog(2, 1 - x))", "symbol_of(log(x) * log(1 - x))", "symbol_of(mpl(z, 0, 1, x))"],
                    "Options": ["symbol_of(log(2) * log(x), keep_constants=True)"],
                    "Scope": ["# Abel's identity has zero symbol\nsymbol_of(polyLog(2, x/(1 - y)) + polyLog(2, y/(1 - x)) - polyLog(2, x*y/((1 - x)*(1 - y))) - polyLog(2, x) - polyLog(2, y) - log(1 - x)*log(1 - y))"]},
          algorithms=SYMBOL_CREDITS,
          related=["symbol_calculus.integrability_failures", "symbol_calculus.symbol_derivative"], guides=["multiloop"]),
    entry("symbol_calculus.SB", module="wolfsymb.symbol_calculus", setup=SYMSETUP,
          usage=[("SB(l1, ..., ln)", "the tensor l1 ⊗ … ⊗ ln as an expression (entries are re-factored into letters by the other functions).")],
          examples={"Basic examples": ["SB(x, 1 - x) - 2 * SB(y, x)"]},
          related=["symbol_calculus.symbol_of"], guides=["multiloop"]),
    entry("symbol_calculus.alphabet", module="wolfsymb.symbol_calculus", setup=SYMSETUP,
          usage=[("alphabet(s)", "the distinct letters of a symbol.")],
          examples={"Basic examples": ["alphabet(symbol_of(polyLog(3, x*y) + log(1 - x)**3))"]},
          related=["symbol_calculus.symbol_of"], guides=["multiloop"]),
    entry("symbol_calculus.integrability_failures", module="wolfsymb.symbol_calculus", setup=SYMSETUP,
          usage=[("integrability_failures(s)", "the positions p where Σ c dlog l_p ∧ dlog l_(p+1) ⊗ (rest) ≠ 0; empty when s is integrable.")],
          details=["The 2-forms are sampled at random points modulo a 62-bit prime (numeric coefficients)."],
          examples={"Basic examples": ["integrability_failures(SB(x, y))", "integrability_failures(SB(x, y) + SB(y, x))"]},
          algorithms=SYMBOL_CREDITS,
          related=["symbol_calculus.is_integrable", "symbol_calculus.integrable_dimensions"], guides=["multiloop"]),
    entry("symbol_calculus.is_integrable", module="wolfsymb.symbol_calculus", setup=SYMSETUP,
          usage=[("is_integrable(s)", "whether the symbol satisfies the integrability condition at every adjacent pair.")],
          examples={"Basic examples": ["is_integrable(symbol_of(polyLog(2, x*y) * log(1 - y)))"]},
          related=["symbol_calculus.integrability_failures"], guides=["multiloop"]),
    entry("symbol_calculus.symbol_derivative", module="wolfsymb.symbol_calculus", setup=SYMSETUP,
          usage=[("symbol_derivative(s, x)", "the symbol of ∂F/∂x: Σ c (∂_x log l_n) SB(l1, …, l_(n−1)).")],
          examples={"Basic examples": ["symbol_derivative(symbol_of(polyLog(2, 1 - x)), x)"]},
          related=["symbol_calculus.last_entries"], guides=["multiloop"]),
    entry("symbol_calculus.last_entries", module="wolfsymb.symbol_calculus", setup=SYMSETUP,
          usage=[("last_entries(s)", "the {n−1, 1} coproduct: [(last letter, symbol of weight n − 1)].")],
          examples={"Basic examples": ["last_entries(symbol_of(polyLog(3, x) * log(y)))"]},
          related=["symbol_calculus.symbol_derivative"], guides=["multiloop"]),
    entry("symbol_calculus.symbol_shuffle", module="wolfsymb.symbol_calculus", setup=SYMSETUP,
          usage=[("symbol_shuffle(a, b)", "the shuffle product of two symbols (the symbol of a product).")],
          examples={"Basic examples": ["symbol_shuffle(SB(x), SB(y, z))"]},
          related=["symbol_calculus.symbol_of"], guides=["multiloop"]),
    entry("symbol_calculus.integrable_dimensions", module="wolfsymb.symbol_calculus", setup=SYMSETUP,
          usage=[("integrable_dimensions(letters, w)", "dimensions of the spaces of integrable symbols of weights 1…w over the letters."),
                 ("integrable_dimensions(letters, w, first_entries)", "with the first entries restricted (e.g. physical thresholds)."),
                 ("integrable_dimensions(letters, w, ..., last_entries=L, steinmann=P, adjacency=Q)", "with final entries in L, no first two entries a ⊗ b for (a, b) in P, and no adjacent pair a ⊗ b anywhere for (a, b) in Q.")],
          details=["H_1 is spanned by the allowed first entries; H_k is the kernel of the integrability condition on the last two entries of H_(k−1) ⊗ A (as in SymBuild), computed modulo 62-bit primes with FLINT; two primes and point sets must agree.",
                   "Steinmann and adjacency pairs set coefficients to zero in the given letter basis, so they depend on that basis (for the hexagon, use a = u/(vw) rather than u). Because H_k ⊂ H_(k−1) ⊗ A, a Steinmann condition on the first two entries holds for every coproduct component. The final-entry condition applies at each reported weight and is not inherited by lower weights.",
                   "Letters may be any multiplicatively independent rational functions (e.g. the hexagon alphabet in y variables)."],
          examples={"Basic examples": ["integrable_dimensions([x, 1 - x, y, 1 - y, x + y, 1 - x - y], 3)"],
                    "Scope": ["yu, yv, yw = symbols('yu yv yw')\nu = yu*(1 - yv)*(1 - yw)/((1 - yu*yv)*(1 - yu*yw))\nv = yv*(1 - yw)*(1 - yu)/((1 - yv*yw)*(1 - yv*yu))\nw = yw*(1 - yu)*(1 - yv)/((1 - yw*yu)*(1 - yw*yv))\n# the hexagon alphabet: 3, 9, 26 (Dixon et al.)\nintegrable_dimensions([u, v, w, 1 - u, 1 - v, 1 - w, yu, yv, yw], 3, [u, v, w])",
                              "# Steinmann and extended Steinmann in the letters a = u/(vw), m_u = (1 - u)/u, y_u (cyclic)\na, b, c = u/(v*w), v/(w*u), w/(u*v)\nL = [a, b, c, (1 - u)/u, (1 - v)/v, (1 - w)/w, yu, yv, yw]\nP = [(p, q) for p in (a, b, c) for q in (a, b, c) if p is not q]\nintegrable_dimensions(L, 4, [a, b, c], steinmann=P), integrable_dimensions(L, 4, [a, b, c], adjacency=P)",
                              "# final-entry condition: one-variable words ending in x\nintegrable_dimensions([x, 1 - x], 3, last_entries=[x])"]},
          algorithms=SYMBOL_CREDITS,
          related=["symbol_calculus.integrability_failures", "symbol_calculus.integrable_basis"], guides=["multiloop"]),
]

ENTRIES += [
    entry("symbol_calculus.integrable_basis", module="wolfsymb.symbol_calculus", setup=SYMSETUP,
          usage=[("integrable_basis(letters, w)", "an exact basis of the integrable symbols of weight w, as sums c SB(...) with rational c."),
                 ("integrable_basis(letters, w, first_entries, last_entries=L, steinmann=P, adjacency=Q)", "with the same constraints as integrable_dimensions.")],
          details=["Each weight is built modulo 62-bit primes in the coproduct-tensor representation (H_k in RREF over H_(k−1) ⊗ A), then lifted to Q by Chinese remaindering and rational reconstruction until two successive lifts agree; the result is the canonical row-reduced basis, expanded to words.",
                   "The expansion is refused beyond max_terms words (default 2·10⁶); the dimensions alone come from integrable_dimensions at any weight."],
          examples={"Basic examples": ["integrable_basis([x, 1 - x], 2, last_entries=[x])",
                                       "B = integrable_basis([x, y, 1 - x - y], 2)\nlen(B), all(is_integrable(b) for b in B)"]},
          algorithms=SYMBOL_CREDITS,
          related=["symbol_calculus.integrable_dimensions", "symbol_calculus.is_integrable"], guides=["multiloop"]),
    entry("symbol_calculus.lift_symbol", module="wolfsymb.symbol_calculus", setup=SYMSETUP,
          usage=[("lift_symbol(s, [x1, x2, ...])", "a function whose symbol is s, as a polynomial in mpl(x, a1, …, an) = G(a1, …, an; x) in the fibration basis of the variable order.")],
          details=["The part of the symbol with last entry l = p·(x1 − a) lifts to ∫_0^x1 F_l dt/(t − a), which prepends a to the G word of F_l (lifted recursively); the remainder must be independent of x1 and is lifted in x2, and so on. This is the FiberSymbol algorithm of PolyLogTools.",
                   "Every letter must be linear in the current variable once the others are fixed (a linearly reducible alphabet); otherwise the call is refused, and another variable order may work.",
                   "The lift is unique only modulo functions with vanishing symbol: MZVs and π times lower-weight functions (for Li3(1 − x) the difference is ζ3 + ζ2 log(1 − x)). Fix these from the coproduct or from boundary values.",
                   "G words with letters 0, ±1 in a single variable come back as hpl."],
          examples={"Basic examples": ["lift_symbol(symbol_of(polyLog(2, x)), [x])",
                                       "lift_symbol(symbol_of(polyLog(2, x*y)), [x, y])"],
                    "Scope": ["s = symbol_of(polyLog(2, x/(1 - y)) * log(y) + polyLog(3, 1 - x - y))\nF = lift_symbol(s, [x, y])\nF, symbol_of(F) == s",
                              "# lift a bootstrap basis\nB = integrable_basis([x, 1 - x, y, 1 - y, x + y, 1 - x - y], 2)\nlift_symbol(B[0], [x, y])"]},
          algorithms=SYMBOL_CREDITS,
          related=["symbol_calculus.symbol_of", "symbol_calculus.integrable_basis"], guides=["multiloop"]),
    entry("symbol_calculus.coaction", module="wolfsymb.symbol_calculus", setup=SYMSETUP + "from wolfsymb import pi\na, b = symbols('a b')\n",
          usage=[("coaction(f)", "Goncharov's coaction Δ(f) = Σ c CT(f1, f2) of a polynomial in multiple polylogarithms."),
                 ("coaction(f, k)", "the component Δ_(n−k, k): second entries of weight k (k = 1 gives the last entries as functions, k = 0 gives f ⊗ 1).")],
          details=["Δ I(a0; a1…an; a(n+1)) = Σ over subsets {i1 < … < ik} of I(a0; a_i1…a_ik; a(n+1)) ⊗ Π_p I(a_ip; a_(ip+1)…; a_i(p+1)). The iterated integrals are rewritten as G functions by path composition through 0 and path reversal.",
                   "The second entry is taken modulo iπ: π and even zeta values there vanish. Δ(log z) = log z ⊗ 1 + 1 ⊗ log z, Δ(π) = π ⊗ 1, Δ(ζ(2k+1)) = ζ ⊗ 1 + 1 ⊗ ζ.",
                   "Endpoint divergences are shuffle-regularised (G(z; z) = 0, G(w; 0) = 0), consistent with the symbol: applying symbol_of to both entries of any component gives back the symbol of f."],
          examples={"Basic examples": ["coaction(polyLog(3, x), 1)", "coaction(polyLog(3, x), 2)", "coaction(mpl(x, a, b))"],
                    "Scope": ["# beyond the symbol: the π² term survives in the first entry\ncoaction(pi**2 * log(x) + polyLog(3, x), 1)"]},
          algorithms=SYMBOL_CREDITS,
          related=["symbol_calculus.symbol_of", "symbol_calculus.last_entries", "symbol_calculus.lift_symbol"], guides=["multiloop"]),
    entry("intersection.twisted_dlog", module="wolfsymb.intersection", setup=INTSETUP,
          usage=[("twisted_dlog(u, z)", "ω = ∂_z log u for a twist u = Π P_i^γ_i.")],
          examples={"Basic examples": ["twisted_dlog(z**a * (z - 1)**b * (z - x)**c, z)"]},
          related=["intersection.intersection_number"], guides=["multiloop"]),
    entry("intersection.intersection_number", module="wolfsymb.intersection", setup=INTSETUP,
          usage=[("intersection_number(omega, phi_L, phi_R, z)", "⟨φ_L|φ_R⟩ for the twist with d log u = ω dz; forms by their coefficient of dz.")],
          details=["Σ over the poles p of ω and ∞ of Res_p(ψ_p φ_R) with ∇_ω ψ_p = φ_L solved as a Laurent series ((k + Res ω) c_k = f_(k−1) − Σ_j w_j c_(k−1−j)); normalisation of Mastrolia–Mizera (no 2πi); the right form lives in the dual cohomology (twist 1/u).",
                   "Coefficients are rational functions of the parameters, and the exponents at poles must not be integers (regulate them).",
                   "Algebraic poles (the roots of an irreducible factor q(z) of degree > 1, e.g. z² − x) are summed without solving for the roots: the local computation runs once in the field K[α]/(q(α)) and the sum over the roots is the trace, from Newton's power sums. This is a global-residue treatment, as in Weinzierl and Fontana–Peraro."],
          examples={"Basic examples": ["intersection_number(w, 1/z, 1/z, z)", "intersection_number(w, 1/z, 1/(z - 1), z)",
                                       "intersection_number(w, 1/z**2, 1/z, z)"],
                    "Scope": ["# algebraic poles at ±sqrt(x): no square roots in the result\nwq = twisted_dlog(z**a * (z**2 - x)**b, z)\nintersection_number(wq, 1/(z**2 - x), 1/(z**2 - x), z), intersection_number(wq, 1/z, 1/z, z)"]},
          algorithms=INTERSECTION_CREDITS,
          related=["intersection.intersection_matrix", "intersection.decompose"], guides=["multiloop"]),
    entry("intersection.intersection_matrix", module="wolfsymb.intersection", setup=INTSETUP,
          usage=[("intersection_matrix(omega, left, right, z)", "the matrix C_ij = ⟨e_i|h_j⟩.")],
          examples={"Basic examples": ["D, s, r = symbols('D s r')\nW = (D - 5)*z*(2*z**2 - s**2 - r**2)/((z**2 - s**2)*(z**2 - r**2))\nphi = [1/(z + r) - 1/(z + s), 1/(z + s) - 1/(z - s), 1/(z - s) - 1/(z - r)]\n# Mastrolia–Mizera: 2/(D - 5) [[2,-1,0],[-1,2,-1],[0,-1,2]]\nintersection_matrix(W, phi, phi, z)"]},
          algorithms=INTERSECTION_CREDITS,
          related=["intersection.intersection_number"], guides=["multiloop"]),
    entry("intersection.decompose", module="wolfsymb.intersection", setup=INTSETUP,
          usage=[("decompose(omega, phi, left, right, z)", "the coefficients c with φ = Σ c_i e_i in twisted cohomology: c = ⟨φ|h⟩ C^(−1) (the master decomposition).")],
          examples={"Basic examples": ["decompose(w, 1/(z - 1), [1/z], [1/z], z)", "decompose(w, 1/z**2, [1/z], [1/z], z)"]},
          algorithms=INTERSECTION_CREDITS,
          related=["intersection.intersection_matrix"], guides=["multiloop"]),
    entry("intersection.connection_matrix", module="wolfsymb.intersection", setup=INTSETUP,
          usage=[("connection_matrix(u, left, right, z, x)", "Ω with ∂_x e_i = Σ_j Ω_ij e_j for the twist u(z, x): Ω = ⟨(∂_x + ω_x) e|h⟩ C^(−1), the differential equation of the integrals.")],
          examples={"Basic examples": ["connection_matrix(z**a * (z - 1)**b * (z - x)**c, [1/z, 1/(z - 1)], [1/z, 1/(z - 1)], z, x)"]},
          algorithms=INTERSECTION_CREDITS,
          related=["intersection.decompose"], guides=["multiloop"]),
    entry("intersection.intersection_number_2", module="wolfsymb.intersection", setup=INTSETUP + "z1, z2, d, e = symbols('z1 z2 d e')\n",
          usage=[("intersection_number_2(u, phi_L, phi_R, z1, z2, inner_left, inner_right)", "⟨φ_L|φ_R⟩ of two-variable forms (coefficients of dz1 ∧ dz2) for the twist u, by recursive fibration.")],
          details=["Inner layer: bases e_i (left) and h_j (right) of the z2-cohomology with z1 a parameter, C = ⟨e|h⟩ and the connection Ω in z1. Then φ_L = Σ φ_i e_i, v_j = ⟨e_j|φ_R⟩, and ⟨φ_L|φ_R⟩ = Σ_p Res_(z1 = p) ψ·v, where ∂ψ + ψ Ω = φ is solved as a Laurent series at every pole of Ω, φ and v, and at ∞.",
                   "Ω may have higher-order poles when the leading matrix is invertible. Outer poles must be rational in the parameters; algebraic poles are handled in the inner variable.",
                   "The result does not depend on the inner bases or on the order of fibration; the tests check both."],
          examples={"Basic examples": ["# a product twist: the numbers factorise\nintersection_number_2(z1**a*(1 - z1)**b*z2**c*(1 - z2)**d, 1/(z1*z2), 1/(z1*z2), z1, z2, [1/z2], [1/z2])"],
                    "Scope": ["v = z1**a*(1 - z1)**b*z2**c*(1 - z2)**d*(z2 - z1)**e\nintersection_number_2(v, 1/(z1*z2), 1/(z1*z2), z1, z2, [1/z2, 1/(z2 - 1)], [1/z2, 1/(z2 - 1)])"]},
          algorithms=INTERSECTION_CREDITS,
          related=["intersection.intersection_number", "intersection.decompose_2"], guides=["multiloop"]),
    entry("intersection.decompose_2", module="wolfsymb.intersection", setup=INTSETUP + "z1, z2, d, e = symbols('z1 z2 d e')\n",
          usage=[("decompose_2(u, phi, left, right, z1, z2, inner_left, inner_right)", "the coefficients c with φ = Σ c_i e_i for two-variable master forms e (left) and h (right).")],
          details=["c = ⟨φ|h⟩ C⁻¹, with every intersection number computed by intersection_number_2."],
          examples={"Basic examples": ["v = z1**a*(1 - z1)**b*z2**c*(1 - z2)**d*(z2 - z1)**e\ndecompose_2(v, 2/(z1*z2) - 3/(z1*(z2 - 1)), [1/(z1*z2), 1/(z1*(z2 - 1))], [1/(z1*z2), 1/((z1 - 1)*(z2 - z1))], z1, z2, [1/z2, 1/(z2 - 1)], [1/z2, 1/(z2 - 1)])"]},
          algorithms=INTERSECTION_CREDITS,
          related=["intersection.intersection_number_2", "intersection.decompose"], guides=["multiloop"]),
    entry("intersection.count_masters", module="wolfsymb.intersection", setup=INTSETUP,
          usage=[("count_masters(omega, z)", "the dimension of the twisted cohomology: the number of solutions of ω = 0 (Lee–Pomeransky).")],
          examples={"Basic examples": ["count_masters(w, z)", "count_masters(twisted_dlog(z**a * (z - 1)**b * (z - x)**c, z), z)"]},
          algorithms=INTERSECTION_CREDITS,
          related=["intersection.intersection_number"], guides=["multiloop"]),
]

ENTRIES += [
    entry("feynman_de.gauge_transform", module="wolfsymb.feynman_de", setup=DESETUP,
          usage=[("gauge_transform(A, T, x)", "A' = T^(−1) A T − T^(−1) ∂_x T, the matrix of the system for J = T^(−1) I.")],
          examples={"Basic examples": ["A = [[eps/x, 0], [-1/x**2, eps/(x + 1)]]\n# Henn's spurious-pole example\ngauge_transform(A, [[1, 0], [1/((1 - eps)*x), 1/(1 - eps)]], x)"]},
          algorithms=DE_CREDITS,
          related=["feynman_de.epsilon_factor"], guides=["multiloop"]),
    entry("feynman_de.singular_points", module="wolfsymb.feynman_de", setup=DESETUP,
          usage=[("singular_points(A, x)", "[(point or 'infinity', Poincaré rank, residue matrix)] for the finite poles (rational in the parameters) and infinity.")],
          examples={"Basic examples": ["singular_points(box, x)"]},
          related=["feynman_de.is_fuchsian"], guides=["multiloop"]),
    entry("feynman_de.is_fuchsian", module="wolfsymb.feynman_de", setup=DESETUP,
          usage=[("is_fuchsian(A, x)", "whether every singular point, infinity included, is a simple pole.")],
          examples={"Basic examples": ["is_fuchsian(box, x)", "is_fuchsian([[eps/x, 0], [-1/x**2, eps/(x + 1)]], x)"]},
          related=["feynman_de.singular_points"], guides=["multiloop"]),
    entry("feynman_de.is_epsilon_form", module="wolfsymb.feynman_de", setup=DESETUP,
          usage=[("is_epsilon_form(A, eps)", "whether A = ε S(x) with S free of ε.")],
          examples={"Basic examples": ["is_epsilon_form(box, eps)"]},
          related=["feynman_de.epsilon_factor"], guides=["multiloop"]),
    entry("feynman_de.epsilon_factor", module="wolfsymb.feynman_de", setup=DESETUP,
          usage=[("epsilon_factor(A, x, eps)", "a constant gauge T(ε) with T^(−1) A T = ε S(x), for a Fuchsian system with normalised eigenvalues; raises when none exists.")],
          details=["Lee's step: with residues A_k(ε), solve A_k(ε) T = (ε/μ) T A_k(μ) for all k as a linear system over Q(ε) and pick an invertible solution.",
                   "For a system that is not yet Fuchsian or normalised use epsilon_form, which runs the balances first."],
          examples={"Basic examples": ["A = gauge_transform(box, [[1, eps, 0], [0, 1 + eps, 0], [1, 0, 2]], x)\nT = epsilon_factor(A, x, eps)\nis_epsilon_form(gauge_transform(A, T, x), eps)"]},
          algorithms=DE_CREDITS,
          related=["feynman_de.gauge_transform", "feynman_de.solve_canonical"], guides=["multiloop"]),
    entry("feynman_de.solve_canonical", module="wolfsymb.feynman_de", setup=DESETUP,
          usage=[("solve_canonical(A, x, eps, boundary, n)", "the solution of a canonical system ∂_x I = ε Σ M_i/(x − x_i) I through ε^n as Goncharov polylogarithms; boundary[k] is the regularised value of the ε^k part at x = 0.")],
          details=["I^(k)(x) = Σ_{j≤k} Σ_{|w|=j} M_(w1)…M_(wj) G(x_(w1), …, x_(wj); x) c_(k−j) (the path-ordered exponential), with G(…; x) = mpl(x, …); words in the letters 0 and −1 become HPLs."],
          examples={"Basic examples": ["solve_canonical([[eps/(x - 1)]], x, eps, [[1], [0], [0]], 2)",
                                       "solve_canonical(box, x, eps, [[1, 1, 1], [0, 0, 0], [0, 0, 0]], 2)[2]"]},
          algorithms=DE_CREDITS,
          related=["feynman_de.epsilon_factor"], guides=["multiloop"]),

    entry("hpl_algebra.shuffle_expand", module="wolfsymb.hpl_algebra", setup=HPLSETUP,
          usage=[("shuffle_expand(expr)", "products of HPLs with the same argument written as sums of HPLs: H(u; x) H(v; x) = Σ_(w ∈ u ш v) H(w; x).")],
          details=["Weight-1 HPLs evaluate to logarithms on construction; log x, log(1 − x) and log(1 + x) are read as H(0), −H(1) and H(−1) when they multiply an HPL of the same argument."],
          examples={"Basic examples": ["shuffle_expand(parse('hpl(x, 0)*hpl(x, 0, 1)'))", "shuffle_expand(parse('hpl(x, 1, 0)^2'))"]},
          algorithms=HPL_CREDITS,
          related=["hpl_algebra.at_one"], guides=["multiloop"]),
    entry("hpl_algebra.at_one", module="wolfsymb.hpl_algebra", setup=HPLSETUP,
          usage=[("at_one(word)", "H(word; 1) in multiple zeta values and alternating Euler sums, shuffle-regularised with H(0; 1) = H(1; 1) = 0.")],
          examples={"Basic examples": ["at_one([0, 1, 0])", "at_one([1, 0])", "at_one([0, -1])"]},
          algorithms=HPL_CREDITS,
          related=["hpl_algebra.transform"], guides=["multiloop"]),
    entry("hpl_algebra.transform", module="wolfsymb.hpl_algebra", setup=HPLSETUP,
          usage=[("transform(word, x, kind)", "H(word; f(x)) as HPLs of x with MZV constants, for kind \"1-x\" (letters 0, 1), \"-x\" or \"(1-x)/(1+x)\".")],
          details=["Recursive on the first letter: d H(a w; f(x)) = f_a(f) f′ dx H(w; f(x)) is a combination of the kernels 1/x, 1/(1 ∓ x), and the constant is the regularised value at x = 0.",
                   "For (1 − x)/(1 + x) the base point is tangential with 1 − f ≈ 2x, so the constants use H(1; 1) = −log 2.",
                   "x → 1/x needs a branch prescription and is not provided."],
          examples={"Basic examples": ["transform([1, 0], x, '1-x')", "transform([0, 1], x, '-x')", "transform([0], x, '(1-x)/(1+x)')"]},
          algorithms=HPL_CREDITS,
          related=["hpl_algebra.at_one", "hpl_algebra.series"], guides=["multiloop"]),
    entry("hpl_algebra.series", module="wolfsymb.hpl_algebra", setup=HPLSETUP,
          usage=[("series(word, x, n)", "the expansion of H(word; x) at x = 0 through x^n, with powers of log x and exact rational coefficients.")],
          examples={"Basic examples": ["series([0, 1], x, 4)", "series([1, 0], x, 3)"]},
          algorithms=HPL_CREDITS,
          related=["hpl_algebra.transform"], guides=["multiloop"]),
    entry("hpl_algebra.svhpl", module="wolfsymb.hpl_algebra", setup=HPLSETUP,
          usage=[("svhpl(word, z)", "Brown's single-valued HPL L(word; z) (letters 0, 1) as Σ c hpl(z, u) hpl(conjugate(z), v) with MZV coefficients.")],
          details=["L(z) = L_X(z) L̃_Y(z̄), where y_0 = x_0 and y_1 solves Z̃(x_0, y_1)^(−1) y_1 Z̃(x_0, y_1) = Z^(−1) x_1 Z with Z the Drinfeld associator (regularised HPLs at 1); y_1 is computed once per weight and cached.",
                   "L is real analytic and single-valued on C ∖ {0, 1}, with ∂_z L(a w; z) = f_a(z) L(w; z); L01 − L10 = 4 i D(z), with D the Bloch–Wigner dilogarithm."],
          examples={"Basic examples": ["svhpl([0, 1], z)", "svhpl([0, 0, 1, 1], z)"], "Options": ["svhpl([0, 1], z, zbar=parse('zb'), convention='G')"]},
          algorithms=HPL_CREDITS,
          related=["hpl_algebra.at_one", "hpl_algebra.sv_reduce"], guides=["multiloop"]),
    entry("hpl_algebra.sv_reduce", module="wolfsymb.hpl_algebra", setup=SVSETUP,
          usage=[("sv_reduce(expr, z, convention='H', zbar=None)", 'a single-valued combination of HPLs of z and z̄ (and of svhpl/svmpl heads of z, 1 − z, 1/z, … and their conjugates) as Σ c svhpl(z, w), read off from its holomorphic part.')],
          details=['The holomorphic part (the H(u; z) H(; z̄) terms) of L_w is exactly H(w; z), so the coefficients are read from it; the rest must then match, otherwise E_NOT_SINGLE_VALUED.', "convention 'G' writes svmpl(z, w) = (−1)^#1(w) svhpl(z, w) (∂_z svmpl(z, 1, w) = svmpl(z, w)/(z − 1)); sv_coefficients gives the table, is_single_valued the test, sv_shuffle products."],
          examples={"Basic examples": ["sv_reduce(parse('svhpl(z, 0, 1)*svhpl(z, 1)'), z)", "sv_reduce(svhpl([0, 0, 1, 1], z), z, 'G')", "is_single_valued(parse('hpl(z, 0, 1)'), z)"], "Options": ["sv_reduce(parse('hpl(z, 1) + hpl(zb, 1)'), z, zbar=parse('zb'), convention='G')"]},
          algorithms=SV_CREDITS,
          related=['hpl_algebra.sv_transform'], guides=["multiloop"]),
    entry("hpl_algebra.sv_transform", module="wolfsymb.hpl_algebra", setup=SVSETUP,
          usage=[("sv_transform(word, z, kind, convention='H')", "L_word(φ(z)) as Σ c svhpl(z, v) for kind '1-z', '1/z', 'z/(z-1)', '1-1/z', '1/(1-z)' or 'conj' (z → z̄); sv_transform_table gives {v: c}, sv_rewrite rewrites heads of these arguments.")],
          details=['Recursive on the first letter (∂_z L_{aw}(φ) is a combination of 1/z, 1/(1 − z) times L_w(φ)); the constant is fixed by the regularised L_w(1) at z = 0 for 1 − z and at z = 1 for 1/z; z/(z − 1) needs none. Conjugation is read off from the antiholomorphic part; it is an involution at every weight and differs from word reversal from weight 4 (ζ terms).', 'The tables up to weight 9 (1022 words) take well under a second; they compose to the S3 group relations.'],
          examples={"Basic examples": ["sv_transform([0, 0, 1, 1], z, 'conj')", "sv_transform([0, 1], z, '1/z')", "sv_transform_table([1, 0, 1, 1], 'conj', 'G')"], "Options": ["sv_transform([0, 1], z, '1-z', convention='G')"]},
          algorithms=SV_CREDITS,
          related=['hpl_algebra.sv_reduce', 'hpl_algebra.sv_at_one'], guides=["multiloop"]),
    entry("hpl_algebra.sv_at_one", module="wolfsymb.hpl_algebra", setup=SVSETUP,
          usage=[("sv_at_one(word, convention='H', basis='mzv')", "the shuffle-regularised L_word(1) in single-valued MZVs (basis 'zetaSV' for zetaSV(...)).")],
          details=['L(1) = Z(x0, x1) Z̃(x0, y1) with Z the regularised Drinfeld associator; weights 1, 2 and 4 vanish.'],
          examples={"Basic examples": ['sv_at_one([0, 0, 1])', "sv_at_one([0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1], basis='zetaSV')"], "Options": ["sv_at_one([0, 0, 1], convention='G')"]},
          algorithms=SV_CREDITS,
          related=['hpl_algebra.sv_series'], guides=["multiloop"]),
    entry("hpl_algebra.sv_series", module="wolfsymb.hpl_algebra", setup=SVSETUP,
          usage=[("sv_series(word, z, point='0', L=None, convention='H')", "the expansion of L_word(z) at 0 (Σ L^p c H(u; z) H(v; z̄), L = log|z|², u and v without trailing zeros), at 1 (in H(1 − z), L = log|1 − z|²) or at 'inf' (in H(1/z), L = −log|z|²); sv_expansion_at_zero gives [(p, u, v, c)].")],
          details=['L(z) = L_X^reg(z) e^(x0 L) L̃_Y^reg(z̄); the log z̄ powers recombine with log z into L, so the coefficient of L^p is read from the terms without log z̄. At 1 and ∞ the maps 1 − z and 1/z are applied first.'],
          examples={"Basic examples": ['sv_series([0, 1], z)', "sv_series([0, 1], z, '1')"], "Options": ["sv_series([0, 1], z, point='1', L=parse('ell'), zbar=parse('zb'), convention='G')"]},
          algorithms=SV_CREDITS,
          related=['hpl_algebra.sv_diagonal'], guides=["multiloop"]),
    entry("hpl_algebra.sv_diagonal", module="wolfsymb.hpl_algebra", setup=SVSETUP,
          usage=[("sv_diagonal(word, n, L=None, convention='H')", 'Σ_p L^p [z^n z̄^n] of the expansion at 0 for n ≥ 1, as powers of 1/n times zSum(n − 1, …) (products of nested sums stuffled).')],
          details=['[x^n] H(0^(m1−1) 1 … 0^(mk−1) 1; x) = n^(−m1) Z_{m2…mk}(n − 1): hpl_coefficient; zsum_generating and zsum_stuffle go the other way and multiply.'],
          examples={"Basic examples": ["sv_diagonal([0, 0, 1, 1], n, convention='G')", 'hpl_coefficient([0, 1, 1], n)', "zsum_stuffle(parse('zSum(n, 1)*zSum(n, 2)'))"], "Options": ["from wolfsymb import symbol\nsv_diagonal([0, 1], symbol('n'), L=symbol('ell'))"]},
          algorithms=SV_CREDITS,
          related=['hpl_algebra.sv_series'], guides=["multiloop"]),
    entry("hpl_algebra.kn_shift", module="wolfsymb.hpl_algebra", setup=SVSETUP,
          usage=[("kn_shift(f, z, s, t, kind='z', convention='H')", "integration by parts with the Koba–Nielsen measure |z|^(2s−2)|1 − z|^(2t−2) d²z: an integrand g in svhpl(z, ·) with ∫ |z|² f = ∫ g (kind 'z') or ∫ |1 − z|² f = ∫ g ('1-z'); kn_crossing gives the folded crossing maps, kn_symmetrize the z ↔ z̄ projection.")],
          details=['On generating series z L ≃ A^(−1)(s + x0) L and z̄ L ≃ L (s + x0) B^(−1), with A = s + t + x0 − x1 and B = s + t + x0 − y1 (∂_z̄ L = L (x0/z̄ + y1/(1 − z̄))); (1 − z) L ≃ A^(−1)(t − x1) L, (1 − z̄) L ≃ L (t − y1) B^(−1).', "kn_crossing(f, z, s, t, kind): with A(s, t) = ∫ f, an integrand for the same measure giving A(t, s) ('st', z → 1 − z), A(u, t) ('su', z → 1/z with the |z|² shift) or A(s, u) ('tu', z → z/(z − 1) with the |1 − z|² shift), u = −s − t.", 'Checked against derivatives of the complex beta function through weight 2.'],
          examples={"Basic examples": ["kn_shift(parse('1'), z, s, t)", "kn_shift(parse('svhpl(z, 0)'), z, s, t)", "kn_crossing(parse('svhpl(z, 0)'), z, s, t, 'su')"], "Options": ["kn_shift(parse('svhpl(z, 1)'), z, *symbols('s t'), kind='1-z')", "kn_shift(parse('svmpl(z, 1)'), z, *symbols('s t'), convention='G')"]},
          algorithms=SV_CREDITS,
          related=['hpl_algebra.sv_transform'], guides=["multiloop"]),
    entry("hpl_algebra.zeta_reg", module="wolfsymb.hpl_algebra", setup=SVSETUP,
          usage=[('zeta_reg(n, b, eps)', 'ζ(n + 2ε, b1, …, bk) = Σ_(m1 > m2 > …) m1^(−n−2ε) m2^(−b1) … continued to n ≤ 1, as a Laurent polynomial in ε through ε^0 (EulerGamma kept).')],
          details=['n ≥ 2: the MZV; n = 1: (D.14)–(D.15), the leading ones of b split off with shuffle-regularised values and Γ(1 + 2ε)^(−1)(2ε)^(−i) factors; n ≤ 0: the Euler–Maclaurin recursion (D.12) with Bernoulli numbers.'],
          examples={"Basic examples": ['zeta_reg(1, [2], eps)', 'zeta_reg(0, [2], eps)', 'zeta_reg(1, [1, 2], eps)']},
          algorithms=SV_CREDITS,
          related=['hpl_algebra.sv_diagonal'], guides=["multiloop"]),

    entry("feynman_graph.graph_polynomial", module="wolfsymb.feynman_graph", setup=GSETUP,
          usage=[('graph_polynomial(edges, x=None)', 'the first Symanzik polynomial ψ = Σ over spanning trees T of Π_(e ∉ T) x_e, for edges (u, v) with vertices from 1.')],
          details=['second_polynomial gives φ (Euclidean signs, external momenta at vertices, kinematics as a map of products, masses per edge); forest_polynomial the spanning forest polynomials Φ^P.'],
          examples={"Basic examples": ['graph_polynomial(box)', "second_polynomial(box, momenta={1: 'p1', 2: 'p2', 3: 'p3', 4: '-p1-p2-p3'}, kinematics={'p1^2': 0, 'p2^2': 0, 'p3^2': 0, 'p1*p2': 's/2', 'p2*p3': 't/2', 'p1*p3': '-(s+t)/2'})", 'forest_polynomial(box, [[1], [3]])'], "Options": ["graph_polynomial([(1, 2), (2, 3), (3, 1)], x=['a', 'b', 'c'])"]},
          algorithms=GRAPH_CREDITS,
          related=['feynman_graph.polynomial_reduction'], guides=["multiloop"]),
    entry("feynman_graph.polynomial_reduction", module="wolfsymb.feynman_graph", setup=GSETUP,
          usage=[('polynomial_reduction(polys, variables, fubini=True, max_size=-1)', "Brown's polynomial reduction: for each set of eliminated variables the reduced polynomials (None when no variable can be eliminated linearly); linear_reducible_orders lists integration orders in which every step is linear.")],
          details=['S_[x] = irreducible factors of {f^x, f_x, f^x g_x − f_x g^x}, f = f^x x + f_x, for S linear in x; the Fubini reduction intersects S_I over the last variable eliminated.'],
          examples={"Basic examples": ["polynomial_reduction(['1 + x1 + x2', '1 + x1 + x1*x2'], ['x1', 'x2'])", "linear_reducible_orders([graph_polynomial(box)], ['x1', 'x2', 'x3'], 0)"], "Options": ["polynomial_reduction(['x + y + 1', 'x*y + x + y'], ['x', 'y'], fubini=False)", "polynomial_reduction(['x + y + 1', 'x*y + x + y'], ['x', 'y'], max_size=1)"]},
          algorithms=GRAPH_CREDITS,
          related=['feynman_graph.graph_polynomial'], guides=["multiloop"]),
    entry("mpl_tools.lyndon_decompose", module="wolfsymb.mpl_tools", setup=PSETUP,
          usage=[('lyndon_decompose(expr, order=None)', 'every G and HPL as a polynomial, under the shuffle product, in G (HPL) of Lyndon words; extract_zeros shuffles out trailing zeros, to_classical writes logarithms and Li_n.')],
          details=["Radford's theorem: for the Lyndon factorisation w = l1 l2 … lk, l1 ш … ш lk = α w + smaller words; the letters are ordered by order (HPLs: 0 < 1 < −1 as PolyLogTools)."],
          examples={"Basic examples": ["lyndon_decompose(parse('hpl(x, 1, 0, 0)'))", "extract_zeros(parse('mpl(z, a, 0)'))", "to_classical(parse('mpl(z, 0, 0, a) + hpl(x, 0, 0, 1)'))"], "Options": ["lyndon_decompose(parse('mpl(z, a, b)'), order=[parse('b'), parse('a')])"]},
          algorithms=PLT_CREDITS,
          related=['symbol_calculus.is_classical'], guides=["multiloop"]),
    entry("symbol_calculus.is_classical", module="wolfsymb.symbol_calculus", setup=PSETUP,
          usage=[('is_classical(f)', 'whether δ_(p,n−p) of the symbol of the weight-n function f vanishes for 2 ≤ p ≤ n − 2 (the criterion for classical polylogarithms); cobracket, product_projector and antipode give the pieces.')],
          details=['Π = ρ/n with ρ(a1…an) = ρ(a1…a(n−1)) ⊗ an − ρ(a2…an) ⊗ a1 kills products; δ_(p,q)(w) = Π(w[:p]) ⊗ Π(w[p:]) − Π(w[q:]) ⊗ Π(w[:q]).', 'At weight 4 the criterion is a theorem (Goncharov); beyond it is conjectured.'],
          examples={"Basic examples": ["is_classical(parse('polyLog(4, x)'))", "nonclassical_components(symbol_of(parse('mpl(1, 0, 1/x, 0, 1/(x*y))')))", "product_projector(symbol_of(parse('polyLog(2, x)*log(y)')))"]},
          algorithms=PLT_CREDITS,
          related=['symbol_calculus.coaction'], guides=["multiloop"]),
    entry("hyperlog.hyperint", module="wolfsymb.hyperlog", setup="from wolfsymb import parse, symbols, substitute\nfrom wolfsymb.hyperlog import *\nfrom wolfsymb.feynman_graph import *\nx, y = symbols('x y')\n",
          usage=[("hyperint(expr, variables, keep=(), allow_divergent=False, order='given')", "∫_0^∞ … ∫_0^∞ expr d(variables[0]) … by hyperlogarithms (HyperInt's algorithm), the result in the fibration basis of keep (a number when keep is empty); a variable given as (x, 0, 1) is integrated over (0, 1).")],
          details=['Each step: the integrand is Σ R(z) Π_k G(w_k; z_k) in the fibration basis of the remaining variables; partial fractions in z, a primitive (G(τ, w; z) for simple poles, by parts otherwise), and Reg_{z→∞} − Reg_{z→0} (expansions at ∞ through z ↦ 1/z). The constants Reg_{x→∞} G(u; x) are rewritten in the next variables by their derivative (Panzer eq. (2.27)) with the boundary value from rescaling and the decomposition by vanishing degree (§2.5); numbers become MZVs through x = y/(1 − y).', "Divergent terms must cancel (E_DIVERGENT otherwise, or allow_divergent for the regularised value). A non-linear polynomial gives E_NOT_LINEARLY_REDUCIBLE when it survives in the total: order='auto' then tries the other linearly reducible orders.", 'Letters on (0, ∞) that appear in between are passed above, by splitting the path there (Panzer, Lemma 2.18); the iπ terms must cancel (E_CONTOUR otherwise, as for an input with a branch point at positive arguments). With a kept variable y and a letter s > 0 in the result, read it at y + i0 for y > s.', 'Feynman periods: the kite 1/(ψφ) gives 6ζ(3), the wheels with three and four spokes 1/ψ² give 6ζ(3) and 20ζ(5).'],
          examples={"Basic examples": ["hyperint(parse('log(1+x)/(x*(1+x))'), [x])", 'hyperint(1/((1 + x)*(x + y)), [x], keep=[y])', 'hyperint(1/((1 + x)*(1 + y)*(1 + x + y)), [x, y])'], "Options": ["hyperint(parse('1/(x*(1+x))'), [x], allow_divergent=True)", "hyperint(1/((1 + x)*(1 + y)*(1 + x + y)), [x, y], order='auto', max_orders=5)"]},
          algorithms=GRAPH_CREDITS,
          related=['hyperlog.fibration_basis', 'feynman_graph.polynomial_reduction'], guides=["multiloop"]),
    entry("hyperlog.fibration_basis", module="wolfsymb.hyperlog", setup="from wolfsymb import parse, symbols, substitute\nfrom wolfsymb.hyperlog import *\nfrom wolfsymb.feynman_graph import *\nx, y = symbols('x y')\n",
          usage=[('fibration_basis(expr, variables)', "logs, G (mpl), hpl and polyLog of rational functions as Σ c Π_k mpl(variables[k], w_k) with the letters of w_k free of variables[0..k] (PolyLogTools' ToFibrationBasis, exact).")],
          details=['G(s1, …, sn; e) = Reg_{x→∞} G(Φ(w); x) through x ↦ x/(e − x), Φ(ω_s) = ω_{s/(e−s)} − ω_{−1}, after the trailing zeros are shuffled out; then the same rewriting as in hyperint. primitive and g_series give primitives and expansions at 0 of Σ R(x) G(w; x).'],
          examples={"Basic examples": ["fibration_basis(parse('polyLog(2, -x/y)'), [y, x])", "fibration_basis(parse('log(x + y)'), [x, y])", "primitive(parse('log(x)/(x + 1)^2'), x)"]},
          algorithms=GRAPH_CREDITS,
          related=['hyperlog.hyperint'], guides=["multiloop"]),
    entry("hyperlog.hyperint_eps", module="wolfsymb.hyperlog", setup="from wolfsymb import parse, symbols\nfrom wolfsymb.hyperlog import *\nx, y = symbols('x y')\n",
          usage=[("hyperint_eps(expr, variables, eps='eps', eps_order=0, keep=(), order='auto')", "∫ over (0, ∞)^n of a sum of products of powers P_i(x)^(a_i + b_i ε) with integer a_i, as a Laurent series through ε^eps_order.")],
          details=["find_divergences lists the scalings x_j → λ^(s_j) x_j, s ∈ {−1, 0, 1}^n, of degree ω ≤ 0 at ε = 0; dimreg removes them by the partial integration ∫f = −(1/ω) ∫ Σ_i (a_i + b_i ε)(E P_i − m_i P_i)/P_i f, which raises the degree by one (Panzer, arXiv:1401.4361). The convergent remainders are expanded in ε and integrated with hyperint.", "A divergence that ε does not regulate is an error (E_DIVERGENT)."],
          examples={"Basic examples": ["hyperint_eps(parse('x^(eps-1)*(1+x)^(-1-2*eps)'), [x], eps_order=2)", "find_divergences(parse('x^(eps-1)*y^eps*(1+x+y)^(-2-3*eps)'), [x, y])", "dimreg(parse('x^(eps-1)*(1+x)^(-1-2*eps)'), [x])"], "Options": ["hyperint_eps(parse('x^(e-1)*(y+x)^(-1-2*e)'), [x], eps='e', keep=[y], order='auto', max_orders=5)"]},
          algorithms=GRAPH_CREDITS + "- Removal of divergences by partial integration: E. Panzer, JHEP 03 (2014) 071,\n  [arXiv:1401.4361](https://arxiv.org/abs/1401.4361) (HyperInt's findDivergences, dimregPartial).\n",
          related=['hyperlog.hyperint', 'feynman_graph.feynman_integral'], guides=["multiloop"]),
    entry("feynman_graph.feynman_integral", module="wolfsymb.feynman_graph", setup="from wolfsymb import parse\nfrom wolfsymb.feynman_graph import *\n",
          usage=[("feynman_integral(edges, momenta=None, kinematics=None, masses=None, powers=None, dim='4 - 2*eps', eps='eps', eps_order=0, normalization='exp(L*eps*EulerGamma)', keep=None)", "the ε-expansion of the Euclidean integral ∏_l ∫ d^D k_l/π^(D/2) ∏_e (q_e² + m_e²)^(−ν_e) of a linearly reducible graph, times the normalisation (L loops).")],
          details=["feynman_parametric gives the representation Γ(ω)/∏Γ(ν_e) ∫ ∏x_e^(ν_e − 1) ψ^(ω − D/2) φ^(−ω), ω = Σν − L D/2; one Schwinger parameter is set to 1 (Cheng–Wu), the rest is hyperlog.hyperint_eps.", "The symbols of the kinematics are positive and the result is in their fibration basis."],
          examples={"Basic examples": ["feynman_integral([(1, 2), (1, 2)], momenta={1: 'p', 2: '-p'}, kinematics={'p^2': 1}, eps_order=1)", "feynman_integral([(1, 2), (2, 3), (3, 1)], momenta={1: 'p1', 2: 'p2', 3: '-p1-p2'}, kinematics={'p1^2': 0, 'p2^2': 0, 'p1*p2': 's/2'})"], "Options": ["feynman_integral([(1, 2), (1, 2)], momenta={1: 'p', 2: '-p'}, kinematics={'p^2': 's'}, masses=['m', '0'], keep=None)", "feynman_integral([(1, 2), (1, 2)], momenta={1: 'p', 2: '-p'}, kinematics={'p^2': 1}, powers=[2, 1], dim='6 - 2*e', eps='e', normalization='1')"]},
          algorithms=GRAPH_CREDITS,
          related=['hyperlog.hyperint_eps', 'feynman_graph.graph_polynomial'], guides=["multiloop"]),
    entry("harmonic_sums.ssum_series", module="wolfsymb.harmonic_sums", setup=SSUMSETUP,
          usage=[("ssum_series(expr, n, point=0, order=3, parity='even')", "the expansion of an expression in nested harmonic sums sSum(n, a1, …, ak) = Σ_{n ≥ i1 ≥ … ≥ ik ≥ 1} Π sign(a_j)^(i_j)/i_j^|a_j| (and zSum, and other functions of n) at any integer, or at 'oo'.")],
          details=["At n = −1, −2, … the sums have poles of order up to their weight. The coefficients are multiple zeta values and Euler sums, reduced to a basis (above weight 8, for Euler sums, they are left as zeta(s1, …)); at infinity they multiply powers of 1/n and log n.",
                   "A sum with negative indices has different analytic continuations from even and odd n: sSumEven(n, …) and sSumOdd(n, …). ssum_series uses the one chosen by parity, the parity of n; for sSum(k n + m, …) the parity of the argument follows. ssum_continue(expr, n, parity) makes the replacement alone.",
                   "The heads also work in series, limit, diff (the derivative is written in nested sums again) and evaluate at complex n. Away from the integers the numerical error is estimated from the last terms of the asymptotic expansion, not proved (Ball.certified is False). ssum(n, a1, …, parity=None) builds a call."],
          examples={"Basic examples": ["ssum_series('sSum(n, 2, 1)', 'n', -1, 1)", "ssum_series('sSum(n, 2, 1)', 'n', 'oo', 2)", "ssum_series('gamma(n)*sSum(n - 1, 2)', 'n', 0, 0)", "diff(parse('sSum(n, 2, 1)'), parse('n'))", "evaluate(parse('sSum(1/3 + 2*I, 2, 1)'), backend='arb', digits=20)"],
                    "Options": ["ssum_series('sSum(n, -2)', 'n', -1, order=1, parity='even')", "ssum_series('sSum(n, -2)', 'n', point=-1, order=1, parity='odd')"]},
          algorithms=SSUM_CREDITS,
          related=['harmonic_sums.ssum_mellin', 'hpl_algebra.sv_diagonal'], guides=["multiloop"]),
    entry("harmonic_sums.ssum_mellin", module="wolfsymb.harmonic_sums", setup=SSUMSETUP,
          usage=[("ssum_mellin(indices, x)", "(P, M), in harmonic polylogarithms of x, with S(n) = ∫₀¹ (xⁿ − 1)/(x − 1) P(x) dx + ∫₀¹ ((−x)ⁿ − 1)/(x + 1) M(x) dx.")],
          details=["ssum_stuffle(expr): products of sums with the same argument as linear combinations; zsum_to_ssum(expr): zSum (strict inequalities) in sSum."],
          examples={"Basic examples": ["ssum_mellin([2, 1], 'x')", "ssum_mellin([-2, 1], 'x')", "ssum_stuffle('sSum(n, 1)*sSum(n, -2)')", "zsum_to_ssum('zSum(n, 2, 1)')"]},
          algorithms=SSUM_CREDITS,
          related=['harmonic_sums.ssum_series'], guides=["multiloop"]),
    entry("sv_mpl.sv_expand", module="wolfsymb.sv_mpl", setup="from wolfsymb import parse\nfrom wolfsymb.sv_mpl import *\n",
          usage=[("sv_expand(expr, zbar=None)", "single-valued multiple polylogarithms svmpl(z, a1, …, an) (PolyLogTools' cG) with arbitrary constant letters as sums of G(u; z) G(v; z̄).")],
          details=["With 𝓛(z) = Σ_w 𝒢(w; z) w = L_X(z) L̃_Y(z̄), single-valuedness fixes y_a = 𝓛(a)⁻¹ x_a 𝓛(a), 𝓛(a) the regularised value at the letter a: the constants are single-valued values of lower weight (MZVs for letters 0, 1, Euler sums for 0, ±1, otherwise svmpl(1, …)); svmpl(a, 0) = log|a|².", "Normalisation: svmpl(z, a) = log|1 − z/a|² for a ≠ 0 and svmpl(z, 0) = log|z|²; log|z − a|² is sv_log(z, a).", "sv_dz, sv_dzbar: the Wirtinger derivatives, ∂̄𝓛 = 𝓛 Σ_a y_a/(z̄ − ā); sv_conjugate: the complex conjugate in the same functions; sv_shift: the functions of z − c or 1/z; sv_series: the expansion at any point; sv_map: the single-valued map on mpl, hpl, polyLog, log, ζ.", "The conjugate of a symbolic letter a is conjugate(a). svmpl evaluates numerically for complex letters."],
          examples={"Basic examples": ["sv_expand(parse('svmpl(z, a, b)'), 'zb')", "sv_dzbar(parse('svmpl(z, a, b)'), 'z')", "sv_series(parse('svmpl(z, 0, 1)'), 'z', 'oo', 1)", "sv_map(parse('polyLog(2, x) + zeta(3)'))"], "Options": ["sv_expand(parse('svmpl(z, a)'), zbar='zb')"]},
          algorithms=SVG_CREDITS,
          related=['sv_mpl.sv_integrate', 'hpl_algebra.sv_reduce'], guides=["multiloop"]),
    entry("sv_mpl.sv_integrate", module="wolfsymb.sv_mpl", setup="from wolfsymb import parse\nfrom wolfsymb.sv_mpl import *\n",
          usage=[("sv_integrate(expr, z, wrt='z', zbar=None)", "a single-valued primitive of Σ R(z, z̄) Π svmpl(z, w) in z, or in z̄ with wrt='zbar' (PolyLogTools' cGIntegrate).")],
          details=["In z the primitive follows that of G(w; z): partial fractions and integration by parts; in z̄ by conjugation. A pole at z = z̄ leads to a letter depending on z̄ and is not supported."],
          examples={"Basic examples": ["sv_integrate(parse('svmpl(z, a)/(z - b)^2'), 'z')", "sv_integrate(parse('svmpl(z, 1)/(conjugate(z) + 1)'), 'z', 'zbar')"], "Options": ["sv_integrate(parse('svmpl(z, 1)/(zb + 1)'), 'z', wrt='zbar', zbar='zb')"]},
          algorithms=SVG_CREDITS,
          related=['sv_mpl.sv_expand', 'sv_mpl.sv_plane_integral'], guides=["multiloop"]),
    entry("sv_mpl.sv_plane_integral", module="wolfsymb.sv_mpl", setup="from wolfsymb import parse\nfrom wolfsymb.sv_mpl import *\n",
          usage=[("sv_plane_integral(expr, z, zbar=None)", "∫_ℂ d²z/π expr, d²z = dRe z dIm z."),
                 ("sv_plane_integral(expr, z, regularization='LogCutoff', coefficients=False)", "the finite part of the integral over |z − a| > ε, |z| < 1/ε; with coefficients=True the list of the coefficients of log(ε)^q, q = 0, 1, …, summed over all points; with coefficients='points' those of log(ε_a)^q, q = 1, 2, …, for each point a."),
                 ("sv_plane_integral(expr, z, regularization='LogCutoff', log_radii={a: κ_a, …})", "the same with the radius ε r_a at the point a, κ_a = log r_a² (a = 'oo': |z| < 1/(ε r)).")],
          details=["With F a single-valued primitive, ∂_z F = expr, the integral is the coefficient of 1/z̄ of F at infinity minus the sum of the coefficients of 1/(z̄ − ā) at the singular points a.", "Convergence is checked on the expansions at every singular point and at infinity (E_DIVERGENT).", "LogCutoff cuts out the disc |z − a| < ε at 0 and at every singular point a, and |z| > 1/ε; powers of log ε are dropped or returned as coefficients, divergences like powers of 1/ε are still refused.", "The coefficients multiply log ε, ε the radius, not log ε²: ∫ d²z/(π|z|²) gives [0, −4], −2 from 0 and −2 from infinity."],
          examples={"Basic examples": ["sv_plane_integral(parse('svmpl(z,0)*svmpl(z,1)/(z*conjugate(z)*(z-1)*(conjugate(z)-1))'), 'z')", "sv_plane_integral(parse('svmpl(z,0)^2/((z^2-1)*(conjugate(z)^2-1))'), 'z')"], "Options": ["sv_plane_integral(parse('svmpl(z,0)*svmpl(z,1)/(z*zb*(z-1)*(zb-1))'), 'z', zbar='zb')", "sv_plane_integral(parse('1/(z*conjugate(z)*(z-1)*(conjugate(z)-1))'), 'z', regularization='LogCutoff', coefficients=True)", "sv_plane_integral(parse('1/(z*conjugate(z)*(z-1)*(conjugate(z)-1))'), 'z', regularization='LogCutoff', coefficients='points')", "sv_plane_integral(parse('1/(z*conjugate(z))'), 'z', regularization='LogCutoff', log_radii={0: 'k0', 'oo': 'k'})"]},
          algorithms=SVG_CREDITS + "\n- Cutoff at the punctures: P. Vanhove, F. Zerbini, [arXiv:1812.03018](https://arxiv.org/abs/1812.03018).",
          related=['sv_mpl.sv_integrate', 'sv_mpl.sv_plane_integral_sv'], guides=["multiloop"]),
    entry("sv_mpl.sv_plane_integral_sv", module="wolfsymb.sv_mpl", setup="from wolfsymb import parse\nfrom wolfsymb.sv_mpl import *\n",
          usage=[("sv_plane_integral_sv(expr, u, z, ubar=None, zbar=None, regularization=None, coefficients=False, log_radii=None)", "∫_ℂ d²u/π expr(u; z) as a function of the external point z, in svmpl(z, w) with letters free of z.")],
          details=["sv_plane_integral in u, followed by sv_fibration in z; the options are those of sv_plane_integral."],
          examples={"Basic examples": ["sv_plane_integral_sv(parse('(svmpl(z,0)+svmpl(u,z)-svmpl(u,0))*svmpl(u,0)/((u-1)*conjugate(u))'), 'u', 'z')"], "Options": ["sv_plane_integral_sv(parse('svmpl(u,z)/(u*conjugate(u))'), 'u', 'z', regularization='LogCutoff', coefficients=True)", "sv_plane_integral_sv(parse('zb*svmpl(u,0)*svmpl(u,z)/((u-1)*ub*u)'), 'u', 'z', ubar='ub', zbar='zb', regularization='LogCutoff')", "sv_plane_integral_sv(parse('1/((u-z)*(conjugate(u)-conjugate(z)))'), 'u', 'z', regularization='LogCutoff', log_radii={'z': 'svmpl(z,0)+svmpl(z,1)'})"]},
          algorithms=SVG_CREDITS,
          related=['sv_mpl.sv_plane_integral', 'sv_mpl.sv_fibration'], guides=["multiloop"]),
    entry("sv_mpl.sv_log", module="wolfsymb.sv_mpl", setup="from wolfsymb import parse\nfrom wolfsymb.sv_mpl import *\n",
          usage=[("sv_log(u, a)", "log|u − a|² = svmpl(u, a) + svmpl(a, 0), as a function of u with the letter a.")],
          details=["svmpl(u, a) alone is log|1 − u/a|²: sums over punctures Σ p_i log|u − z_i|² need the constant log|z_i|²."],
          examples={"Basic examples": ["sv_log('u', 'z')", "sv_dz(sv_log('u', 'z'), 'u')"]},
          algorithms=SVG_CREDITS,
          related=['sv_mpl.sv_plane_integral', 'sv_mpl.sv_expand'], guides=["multiloop"]),
    entry("sv_mpl.sv_convolve_log", module="wolfsymb.sv_mpl", setup="from wolfsymb import parse\nfrom wolfsymb.sv_mpl import *\n",
          usage=[("sv_convolve_log(rho, v, u, vbar=None, log_radii=None, external=None)", "∫_ℂ d²v/π log|u − v|² ρ(v) as a single-valued function of u: the solution of ∂_u ∂_ū C = ρ.")],
          details=["Prescription: the cutoff of sv_plane_integral with regularization='LogCutoff', that is the finite part of the integral over |v − a| > ε r_a (a = 0 and the singular points of ρ) and |v| < 1/(ε r). With r = 1 the expansion of C at a has no term proportional to log|u − a|² alone, and that at infinity no constant.", "The constants are written in svmpl(z, w), z = external: by default the only symbol in the letters of ρ."],
          examples={"Basic examples": ["sv_convolve_log(parse('1/(v*conjugate(v))'), 'v', 'u')", "sv_convolve_log(parse('1/((v-z)*(conjugate(v)-1))'), 'v', 'u')"], "Options": ["sv_convolve_log(parse('1/(v*vb)'), 'v', 'u', vbar='vb', log_radii={0: 'k'})", "sv_convolve_log(parse('svmpl(v,a)/((v-z)*(conjugate(v)-1))'), 'v', 'u', external='z')"]},
          algorithms=SVG_CREDITS,
          related=['sv_mpl.sv_plane_integral_sv', 'sv_mpl.sv_regular_value'], guides=["worldsheet-saddle", "multiloop"]),
    entry("sv_mpl.sv_regular_value", module="wolfsymb.sv_mpl", setup="from wolfsymb import parse\nfrom wolfsymb.sv_mpl import *\n",
          usage=[("sv_regular_value(expr, u, point, ubar=None, external=None)", "the constant term of expr at u = point with log|u − point|² → 0, in svmpl(z, w) with letters free of z.")],
          details=["z = external: by default the point when it is a symbol, else the only symbol in the letters. At infinity ('oo') log|1/u|² → 0."],
          examples={"Basic examples": ["sv_regular_value(parse('svmpl(u,z,0)'), 'u', 'z')", "sv_regular_value(parse('svmpl(u,z,1)'), 'u', 'oo')"], "Options": ["sv_regular_value(parse('ub*svmpl(u,z,a)/(ub-2)'), 'u', 1, ubar='ub', external='z')"]},
          algorithms=SVG_CREDITS,
          related=['sv_mpl.sv_convolve_log'], guides=["worldsheet-saddle", "multiloop"]),
    entry("sv_mpl.sv_product", module="wolfsymb.sv_mpl", setup="from wolfsymb import parse\nfrom wolfsymb.sv_mpl import *\n",
          usage=[("sv_product(a, b, …)", "the shuffle-reduced product of linear combinations of svmpl with arbitrary coefficients, collected in svmpl(z, w).")],
          details=["Sums are distributed in the kernel, every distinct product of functions is shuffled once and everything else is an opaque coefficient."],
          examples={"Basic examples": ["sv_product('c1*svmpl(z,0) + c2*svmpl(z,1)', 'c3*svmpl(z,0) + c4')"]},
          algorithms=SVG_CREDITS,
          related=['sv_mpl.sv_expand', 'hpl_algebra.sv_reduce'], guides=["worldsheet-saddle", "multiloop"]),
    entry("sv_mpl.sv_weight", module="wolfsymb.sv_mpl", setup="from wolfsymb import parse\nfrom wolfsymb.sv_mpl import *\n",
          usage=[("sv_weight(expr)", "{weight: part}: expand(expr) by transcendental weight.")],
          details=["The length of the words of svmpl, svhpl, mpl, hpl; log and π 1; ζ(n) and polyLog(n, x) n; mzv the sum of its indices; symbols and rational functions 0."],
          examples={"Basic examples": ["sv_weight(parse('s*svmpl(z,0,1)*zeta(3) + t*svmpl(z,1)^2 + pi^2'))"]},
          algorithms=SVG_CREDITS,
          related=['sv_mpl.sv_product'], guides=["worldsheet-saddle", "multiloop"]),
    entry("sv_mpl.sv_fibration", module="wolfsymb.sv_mpl", setup="from wolfsymb import parse\nfrom wolfsymb.sv_mpl import *\n",
          usage=[("sv_fibration(expr, z, zbar=None)", "every svmpl(x, a1, …, an) with x and the letters rational in z, such as svmpl(1, 0, 1, z/(z − 1)), in svmpl(z, w) with letters free of z.")],
          details=["The total differential of G(a1, …, an; x) holds for the single-valued functions with ∂_z, and is integrated in z; the constant is the limit z → 0 with log|z|² → 0, a product of single-valued values at 1 and infinity after the path is cut at the scales z^k of the letters.", "The differences of the letters, x and 0 must factor into linear polynomials in z; a letter may not depend on z and z̄ together."],
          examples={"Basic examples": ["sv_fibration(parse('svmpl(1,0,1,z/(z-1)) - svmpl(1,z/(z-1),1,1) - 2*zeta(3)'), 'z')", "sv_fibration(parse('svmpl(1, z, a, 0)'), 'z')"], "Options": ["sv_fibration(parse('zb*svmpl(1, z, 1)'), 'z', zbar='zb')"]},
          algorithms=SVG_CREDITS + "\n- Differential and boundary values follow the holomorphic fibration basis: E. Panzer, [arXiv:1403.3385](https://arxiv.org/abs/1403.3385).",
          related=['sv_mpl.sv_plane_integral_sv', 'hpl_algebra.sv_reduce'], guides=["multiloop"]),
    entry("graphical.graphical_function", module="wolfsymb.graphical", setup="from wolfsymb import parse\nfrom wolfsymb.graphical import *\n",
          usage=[("graphical_function(edges, z='z', zbar=None)", "the four-dimensional graphical function of a graph with external vertices 0, 1, z: edges 1/(x_u − x_v)², internal vertices integrated with d⁴x/π², (x_z)² = z z̄, (x_z − x_1)² = (z − 1)(z̄ − 1).")],
          details=["External edges are factors, components joined only at external vertices multiply, the labels 0, 1, z may be permuted (z → 1/z, z/(z − 1)), and an edge at z is appended by solving ∂∂̄[(z − z̄) f] = −(z − z̄) f_old: the antisymmetric single-valued double primitive without pure poles at 0, 1 or growth at infinity (graphical_append).", "A graph not reached by these steps, or needing a primitive with a pole at z = z̄, raises E_NOT_CONSTRUCTIBLE; a divergent one E_DIVERGENT."],
          examples={"Basic examples": ["graphical_function([('v', '0'), ('v', '1'), ('v', 'z')], zbar='zb')", "graphical_function([('a', '0'), ('a', '1'), ('a', 'b'), ('b', '0'), ('b', 'z')], z='z', zbar='zb')", "graphical_append(parse('1/(z*zb*(z-1)*(zb-1))'), zbar='zb')"]},
          algorithms=GF_CREDITS,
          related=['graphical.phi4_period', 'sv_mpl.sv_integrate'], guides=["multiloop"]),
    entry("graphical.phi4_period", module="wolfsymb.graphical", setup="from wolfsymb.graphical import *\n",
          usage=[("phi4_period(edges)", "the period of a primitive φ⁴ graph or of its 4-regular completion; a graph with a vertex of more than four edges is used as it is (it must have 2(V − 1) edges).")],
          details=["The choices of 0, 1, ∞ and z in the completed graph are tried until the graphical function is constructible; the last vertex is integrated with ∫ d²z/π."],
          examples={"Basic examples": ["phi4_period([(1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4)])", "phi4_period([(i, (i + k) % 7) for i in range(7) for k in (1, 2)])"]},
          algorithms=GF_CREDITS,
          related=['graphical.graphical_function', 'feynman_graph.graph_polynomial'], guides=["multiloop"]),
    entry("mpl_tools.g_to_li", module="wolfsymb.mpl_tools", setup="from wolfsymb import parse\nfrom wolfsymb.mpl_tools import *\nfrom wolfsymb.symbol_calculus import *\n",
          usage=[('g_to_li(expr)', 'G without trailing zeros as polyLog, nielsenPolyLog(n, p, z) = S_{n,p}(z) or multiPolyLog(m1, …, mk, x1, …, xk) = Σ_{0<n1<…<nk} x1^n1 … xk^nk/(n1^m1 … nk^mk); li_to_g is the inverse. Both heads evaluate numerically through G.')],
          details=['G(0^(m1−1), a1, …, 0^(mk−1), ak; z) = (−1)^k Li_{mk…m1}(a(k−1)/ak, …, a1/a2, z/a1) (PolyLogTools eq. (6)); S_{n,p}(z) = (−1)^p G(0^n, 1^p; z). Mathematica: PolyLog[n, p, z] and MultiPolyLog[{m}, {x}].'],
          examples={"Basic examples": ["g_to_li(parse('mpl(z, 0, a, 0, 0, b)'))", "g_to_li(parse('mpl(z, 0, a, a)'))", "li_to_g(parse('multiPolyLog(3, 2, x, y)'))"]},
          algorithms=PLT_CREDITS,
          related=['mpl_tools.lyndon_decompose'], guides=["multiloop"]),
    entry("symbol_calculus.coproduct_component", module="wolfsymb.symbol_calculus", setup="from wolfsymb import parse\nfrom wolfsymb.mpl_tools import *\nfrom wolfsymb.symbol_calculus import *\n",
          usage=[('coproduct_component(f, parts)', 'the coproduct component Δ_{n1,…,nk}(f) as Σ c CT(f1, …, fk), fi of weight ni.')],
          details=['(Δ_{n1…n(k−1)} ⊗ id) Δ_{n−nk, nk} (PolyLogTools eq. (24)); the two-factor component is symbol_calculus.coaction.'],
          examples={"Basic examples": ["coproduct_component(parse('polyLog(4, x)'), [1, 1, 2])", "coproduct_component(parse('polyLog(3, x)'), [2, 1])"]},
          algorithms=PLT_CREDITS,
          related=['symbol_calculus.coaction', 'symbol_calculus.is_classical'], guides=["multiloop"]),
    entry("feynman_de.balance", module="wolfsymb.feynman_de", setup=DESETUP,
          usage=[("balance(P, x1, x2, x)", "the balance (1 − P) + k(x) P, k = (x − x2)/(x − x1), for a projector P; x1 or x2 may be \"infinity\".")],
          details=["For P = u vᵀ/(v·u) with u a right eigenvector of the residue at x1 and v a left one at x2, the gauge shifts the eigenvalue of u at x1 by +1 and that of v at x2 by −1, and keeps the system Fuchsian."],
          examples={"Basic examples": ["balance([[1, 0], [0, 0]], 0, 1, x)", "balance([[1, 0], [0, 0]], 0, 'infinity', x)"]},
          algorithms=DE_CREDITS,
          related=["feynman_de.normalize", "feynman_de.gauge_transform"], guides=["multiloop"]),
    entry("feynman_de.fuchsify", module="wolfsymb.feynman_de", setup=DESETUP,
          usage=[("fuchsify(A, x)", "(A′, T) with A′ = gauge_transform(A, T, x) Fuchsian at every point, infinity included.")],
          details=["At a point of Poincaré rank p > 0 with leading matrix A₀, rank-one balances P = u vᵀ/(v·u) with A₀u = 0 (v invariant at the partner point), or vA₀ = 0 (u invariant at the partner), lower the order; the balance that most reduces Σ (rank, rank A₀) is taken, with other singular points, infinity, or a regular point as partner.",
                   "An invertible A₀ means an irregular singularity: no rational gauge makes the system Fuchsian, and an error is raised."],
          examples={"Basic examples": ["A, T = fuchsify([[eps/x, 0], [-1/x**2, eps/(x + 1)]], x)\nA", "is_fuchsian(A, x)"]},
          algorithms=DE_CREDITS,
          related=["feynman_de.normalize", "feynman_de.epsilon_form"], guides=["multiloop"]),
    entry("feynman_de.normalize", module="wolfsymb.feynman_de", setup=DESETUP,
          usage=[("normalize(A, x, eps)", "(A′, T) for a Fuchsian A, with every residue eigenvalue in [−1/2, 1/2) at eps = 0.")],
          details=["Each step pairs a right eigenvector u (eigenvalue < −1/2 at a point x1) with a left eigenvector v (eigenvalue ≥ 1/2 at x2), v·u ≠ 0, and applies balance(u vᵀ/(v·u), x1, x2); with no compatible pair a regular point is used as intermediary.",
                   "Eigenvalues must be rational at eps = 0; half-integer eigenvalues that cannot be paired need a change of variable (e.g. a square root), which is not attempted."],
          examples={"Basic examples": ["normalize([[(1 + eps)/x - (1 + eps)/(x - 1)]], x, eps)"]},
          algorithms=DE_CREDITS,
          related=["feynman_de.fuchsify", "feynman_de.epsilon_form"], guides=["multiloop"]),
    entry("feynman_de.epsilon_form", module="wolfsymb.feynman_de", setup=DESETUP,
          usage=[("epsilon_form(A, x, eps)", "(A′, T) with A′ = gauge_transform(A, T, x) = ε S(x) in d log form: fuchsify, normalize, then the constant ε-factorising gauge.")],
          details=["A system that is block-lower-triangular after a permutation (block_triangular) is reduced as in Lee's algorithm and Fuchsia: each diagonal block to ε-form, then each off-diagonal block Fuchsian by I + d/(x − x₀)^p with d + (ε/p)(a₀d − dc₀) + b₀/p = 0, then a constant ε-factorising gauge for the whole matrix.",
                   "Not every system has an ε-form by rational transformations (e.g. elliptic sectors, or ε⁰ couplings that are not removable); an error is raised then."],
          examples={"Basic examples": ["A = gauge_transform(box, [[x, 0, 0], [1/(x + 1)**2, 1, 0], [0, 1/x**2, 1/(x - 3)]], x)\nis_fuchsian(A, x)",
                                       "S, T = epsilon_form(A, x, eps)\nis_epsilon_form(S, eps), is_fuchsian(S, x)"]},
          algorithms=DE_CREDITS,
          related=["feynman_de.fuchsify", "feynman_de.normalize", "feynman_de.epsilon_factor"], guides=["multiloop"]),
    entry("feynman_de.block_triangular", module="wolfsymb.feynman_de", setup=DESETUP,
          usage=[("block_triangular(A)", "(P, sizes): a permutation matrix with gauge_transform(A, P, x) block-lower-triangular, the finest blocks by the dependency graph (strongly connected components, Tarjan), and their sizes.")],
          examples={"Basic examples": ["P, sizes = block_triangular(box)\nsizes"]},
          algorithms=DE_CREDITS,
          related=["feynman_de.epsilon_form"], guides=["multiloop"]),
    entry("feynman_de.transport", module="wolfsymb.feynman_de", setup=DESETUP,
          usage=[("transport(A, x, path, initial=None, digits=30, values=None)", "the certified transport matrix T with I(end) = T I(start) along a polygonal path, as rows of complex balls."),
                 ("transport([A1, A2, ...], [x, y, ...], [[x0, y0], [x1, y1], ...])", "the same for a Pfaffian system ∂I/∂x_i = A_i I in several variables.")],
          details=["The system is put over a common denominator and integrated by Taylor steps inside the discs of convergence, with a rigorous tail bound from the residual (Cauchy majorants), in ball arithmetic with precision raised until `digits` digits are certified.",
                   "Parameters such as ε must be given numeric values (values={eps: rational(1, 3)}); for the ε-expansion transport the ε-form solution order by order, or transport at several ε values.",
                   "Paths fix the branch: going around a singular point gives the monodromy. A segment through a singular point is refused."],
          examples={"Basic examples": ["transport([[0, 0], [1/x, 0]], x, [1, 3], digits=20)",
                                       "# x^ε around the origin through the upper half plane\ntransport([[eps/x]], x, [1, I, -1], digits=20, values={eps: rational(1, 3)})"]},
          algorithms=DE_CREDITS,
          related=["feynman_de.solve_canonical"], guides=["multiloop"]),
]
