"""Integer and number-theoretic functions (core plan C8)."""
from build_reference import entry

G = ["number-theory"]
SETUP = "from wolfsymb import *\nfrom fractions import Fraction\nn, = symbols('n')"
GUIDE = dict(name="number-theory", title="Integers and number theory",
             summary="Exact integer functions on FLINT: factorisation, primality, arithmetic functions, Jacobi and Kronecker symbols, modular arithmetic, digits and continued fractions. Integers of any size; symbolic input stays unevaluated, invalid input raises a coded error.",
             sections=[("Primes and factoring", ["factor_integer", "prime_q", "next_prime", "prime", "prime_pi"]),
                       ("Arithmetic functions", ["divisors", "divisor_sigma", "euler_phi", "moebius_mu", "jacobi_symbol", "kronecker_symbol"]),
                       ("Modular arithmetic", ["power_mod", "chinese_remainder", "extended_gcd"]),
                       ("Digits and continued fractions", ["integer_digits", "continued_fraction", "from_continued_fraction", "convergents"]),
                       ("Integer lattices", ["lattice_reduce"])])

POLICY = ("Exact integers (int, Fraction, exact number expressions) are evaluated. A symbolic argument that may still be an integer returns the unevaluated call. A float raises E_EXACTNESS, a non-integer or out-of-domain argument E_UNSUPPORTED_DOMAIN, an undefined value E_UNDEFINED.")
ERR = {"E_EXACTNESS": "a float or ball was given", "E_UNSUPPORTED_DOMAIN": "the argument is outside the function's domain"}


def e(name, alias, usage, ret, details, examples, related, **kw):
    return entry(name, usage, aliases=[alias], guides=G, setup=SETUP, returns=ret, errors=ERR,
                 details=details + [POLICY], examples={"Basic examples": examples}, related=related, **kw)


GUIDE["tutorial"] = """
Number theory enters physics through commensurability and modular structure: when are two frequencies in
resonance, which rational winding number approximates an irrational one, which primes divide a degeneracy. Every
function here is exact and works for integers of any size.

```python
from wolfsymb import *
convergents((1 + sqrt(5))/2, 6)       # 1, 2, 3/2, 5/3, 8/5, 13/8: rational winding numbers approaching the golden mean
continued_fraction(sqrt(3), 6)        # [1, 1, 2, 1, 2, 1]: the pattern is periodic, [1, [1, 2]]
factor_integer(2**32 + 1)             # [(641, 1), (6700417, 1)]
integer_digits(2024, base=2)          # the occupation pattern of 11 bits
```

See also: [Algebraic numbers and root objects](guide-algebraic-numbers.md) (the continued fractions of quadratic
irrationals are periodic exactly because they are algebraic of degree 2) and
[Recurrences and generating functions](guide-recurrences.md).
"""

ENTRIES = [
    e("factor_integer", "factorInteger", [("factor_integer(n)", "list of (prime, exponent) pairs of an integer or rational.")],
      "list of (prime, exponent) tuples",
      ["Uses FLINT fmpz_factor (trial division, Pollard rho, quadratic sieve). Matches Mathematica: a negative n starts with (-1, 1); 0 gives [(0, 1)]; 1 gives []; a rational p/q gives negative exponents for the primes of q, merged in increasing prime order."],
      ["factor_integer(360)", "factor_integer(Fraction(-3, 4))", "factor_integer(2**200 + 1)", "factor_integer(n)", "%ws\nfactorInteger(-360)"],
      ["prime_q", "divisors", "euler_phi"]),
    e("prime_q", "primeQ", [("prime_q(n, proof=False, details=False)", "True when |n| is prime.")],
      "bool, or (answer, proved) with details=True",
      ["Below 2^64 the test is deterministic (FLINT n_is_prime). Above it uses Baillie-PSW: a False answer is a proof of compositeness; True means no BPSW counterexample is known (none is). proof=True proves primality with FLINT fmpz_is_prime (can be slow beyond a few hundred digits). Like Mathematica, negative primes count and non-integer rationals give False."],
      ["prime_q(2**127 - 1)", "prime_q(561)", "prime_q(2**127 - 1, proof=True, details=True)", "%ws\nprimeQ({2, 4, 7})"],
      ["next_prime", "factor_integer"]),
    e("next_prime", "nextPrime", [("next_prime(n, k=1, proof=False)", "the k-th prime above n (below for negative k).")],
      "int", ["Above 2^64 the prime is BPSW-probable unless proof=True."],
      ["next_prime(100)", "next_prime(100, -2)", "next_prime(1000, k=3)", "next_prime(2**100)", "next_prime(2**100, proof=True)", "%ws\nnextPrime(100)"], ["prime", "prime_pi"]),
    e("prime", "prime", [("prime(n)", "the n-th prime, 1-based.")], "int", ["For 1 <= n <= 9*10^8 (FLINT n_nth_prime)."],
      ["prime(10)", "%ws\nprime(100)"], ["prime_pi", "next_prime"]),
    e("prime_pi", "primePi", [("prime_pi(x)", "the number of primes at most x.")], "int", ["For x up to 2*10^10 (FLINT n_prime_pi); a rational x uses its floor."],
      ["prime_pi(1000)", "%ws\nprimePi(10^6)"], ["prime", "next_prime"]),
    e("divisors", "divisors", [("divisors(n)", "the positive divisors of |n| in increasing order.")], "list of int",
      ["n = 0 is an error. At most 10^6 divisors."], ["divisors(12)", "len(divisors(2**10 * 3**5))", "%ws\ndivisors(36)"], ["divisor_sigma", "euler_phi"]),
    e("divisor_sigma", "divisorSigma", [("divisor_sigma(k, n)", "the sum of the k-th powers of the divisors of |n|.")], "int or Fraction",
      ["Argument order as Mathematica. A negative k gives a rational. n = 0 is an error."],
      ["divisor_sigma(1, 12)", "divisor_sigma(0, 12)", "divisor_sigma(-1, 6)", "%ws\ndivisorSigma(2, 10)"], ["divisors", "euler_phi"]),
    e("euler_phi", "eulerPhi", [("euler_phi(n)", "Euler's totient of |n|.")], "int", ["phi(0) = 0, as Mathematica."],
      ["euler_phi(36)", "%ws\neulerPhi(100)"], ["moebius_mu", "divisor_sigma"]),
    e("moebius_mu", "moebiusMu", [("moebius_mu(n)", "the Moebius function of |n|.")], "int", ["mu(0) = 0, as Mathematica."],
      ["moebius_mu(30)", "sum(moebius_mu(d) for d in divisors(360))", "%ws\nmoebiusMu(12)"], ["euler_phi", "divisors"]),
    e("jacobi_symbol", "jacobiSymbol", [("jacobi_symbol(n, m)", "the Jacobi symbol (n/m), m odd and positive.")], "int (-1, 0, 1)",
      ["Quadratic reciprocity algorithm; reduces to the Legendre symbol for prime m."],
      ["jacobi_symbol(2, 15)", "jacobi_symbol(5, 3**100)", "%ws\njacobiSymbol(2, 7)"], ["kronecker_symbol", "power_mod"]),
    e("kronecker_symbol", "kroneckerSymbol", [("kronecker_symbol(n, m)", "the Kronecker symbol (n/m) for any integers.")], "int (-1, 0, 1)",
      ["Extends the Jacobi symbol to even, zero and negative m."], ["kronecker_symbol(3, 8)", "kronecker_symbol(-1, -1)", "%ws\nkroneckerSymbol(5, 12)"],
      ["jacobi_symbol"]),
    e("power_mod", "powerMod", [("power_mod(a, b, m)", "a^b mod m, m positive; negative b uses the inverse.")], "int in 0..m-1",
      ["A non-invertible a with b < 0 raises E_UNDEFINED."], ["power_mod(3, -1, 7)", "power_mod(2, 10**30, 10**9 + 7)", "%ws\npowerMod(3, 100, 101)"],
      ["chinese_remainder", "extended_gcd"]),
    e("chinese_remainder", "chineseRemainder", [("chinese_remainder(remainders, moduli)", "the smallest non-negative solution of the congruences.")], "int in 0..lcm-1",
      ["The moduli need not be coprime; inconsistent congruences raise E_UNDEFINED."],
      ["chinese_remainder([2, 3, 2], [3, 5, 7])", "chinese_remainder([1, 3], [4, 6])", "%ws\nchineseRemainder({2,3,2},{3,5,7})"],
      ["power_mod", "extended_gcd"]),
    e("extended_gcd", "extendedGCD", [("extended_gcd(a, b, ...)", "(g, coefficients) with g = gcd = sum of coefficient*argument.")], "(int, list of int)",
      ["Bezout coefficients from the extended Euclidean algorithm; g >= 0. Several arguments are folded left to right."],
      ["g, (s, t) = extended_gcd(240, 46)\ng, s*240 + t*46", "%ws\nextendedGCD(12, 18)"], ["power_mod", "chinese_remainder"]),
    e("integer_digits", "integerDigits", [("integer_digits(n, base=10, length=None)", "the digits of |n|, most significant first.")], "list of int",
      ["With length: pad on the left with zeros, or keep the last digits, as Mathematica."],
      ["integer_digits(255, 2)", "integer_digits(255, base=2)", "integer_digits(123, 10, 5)", "integer_digits(5, base=2, length=8)", "integer_digits(123456, length=3)", "%ws\nintegerDigits(2^20)"], ["continued_fraction"]),
    e("continued_fraction", "continuedFraction", [("continued_fraction(x, n=None)", "the continued fraction terms of x.")], "list of int; periodic: [a0, ..., [period]]",
      ["A rational gives the finite expansion exactly. A quadratic irrational (an exact expression in Q(sqrt d)) gives [a0, ..., ak, [period]] exactly, as Mathematica's {a0, {period}}; with n a flat list of n terms. Other real constants (pi, E) need n and are certified with Arb balls."],
      ["continued_fraction(Fraction(415, 93))", "continued_fraction((1 + sqrt(5))/2)", "continued_fraction(sqrt(23), 7)", "continued_fraction(pi, 8)", "continued_fraction(pi, n=8)", "%ws\ncontinuedFraction(sqrt(2))"],
      ["from_continued_fraction", "convergents"]),
    e("from_continued_fraction", "fromContinuedFraction", [("from_continued_fraction(terms)", "the exact value of a (periodic) continued fraction.")], "int, Fraction or exact expression",
      ["A list ending in a list is periodic and gives a quadratic irrational as an expression."],
      ["from_continued_fraction([4, 2, 6, 7])", "from_continued_fraction([1, [1]])", "from_continued_fraction([3, [1, 2]])", "%ws\nfromContinuedFraction({1,{2}})"],
      ["continued_fraction", "convergents"]),
    e("convergents", "convergents", [("convergents(x, n=None)", "the convergents of a continued fraction, rational or quadratic irrational.")], "list of int or Fraction",
      ["x is a list of terms, a rational, or an irrational with n."],
      ["convergents([1, 2, 2, 2])", "convergents(sqrt(2), 5)", "convergents(pi, n=5)", "%ws\nconvergents({1,2,2,2})"], ["continued_fraction", "from_continued_fraction"]),
]
