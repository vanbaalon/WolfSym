// The transcendental Risch algorithm and the Risch-Norman ansatz on the kernel (core plan wave 10, W10-3):
// the C++ port of the algebraic core of python/wolfsymb/risch.py, which stays the reference
// (WOLFSYMB_PY_REFERENCE=1 selects it). Every step mirrors the Python implementation call for call on the same
// kernel operations (together, fraction, factor, gcd_poly, resultant, coefficients, solve_linear), so results are
// the same expressions; what the port removes is the interpreter around them.
//
//  - The differential field: a tower of exp and log kernels over Q(i)(x) (trigonometric functions through
//    exp(i w); in the Risch-Norman mode also tan(w/2) or tan(w), atan and special-function kernels).
//  - Bronstein's algorithm for the tower: Hermite reduction, the residue criterion (Rothstein-Trager, with
//    Lazard-Rioboo-Trager gcds over Q(i)[z]/(phi)), the polynomial part by limited integration (primitive
//    case) and the Risch differential equation for exponentials (weak normalisation, normal and special
//    denominators, degree bounds, SPDE, the non-cancellation and cancellation cases), parametric logarithmic
//    derivatives (with a Hermite-normal-form lattice step for several free integers).
//  - Risch-Norman (parallel integration): the antiderivative as U/V + sum c_j log(p_j) (+ scaled arctangents)
//    with V and the p_j read off the denominator, one linear system for the coefficients.
//
// References: M. Bronstein, Symbolic Integration I: Transcendental Functions, 2nd ed., Springer (2005),
// ch. 2 (Hermite, Rothstein-Trager, Lazard-Rioboo-Trager, Rioboo's LogToAtan), 5 (the transcendental
// case), 6 (the Risch differential equation), 7 (parametric problems); M. Rothstein, Aspects of symbolic
// integration and simplification of exponential and primitive functions, PhD thesis, Wisconsin (1976);
// B. M. Trager, Algebraic factoring and rational function integration, SYMSAC 1976; D. Lazard and R. Rioboo,
// Integration of rational functions: rational computation of the logarithmic part, J. Symbolic Comput. 9
// (1990) 113-115; R. Rioboo, Real algebraic closure of an ordered field, ISSAC 1992; A. C. Norman and
// P. M. A. Moore, Implementing the new Risch integration algorithm, 1977 (parallel integration);
// G. W. Cherry, Integration in finite terms with special functions: the error function, J. Symbolic
// Comput. 1 (1985) 283-302, and the logarithmic integral, SIAM J. Comput. 14 (1985) 1-12 (special kernels).
#pragma once

#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb::risch {

// Python built-in exceptions that the reference raises (ValueError for a non-Laurent polynomial, KeyError,
// ZeroDivisionError for a polynomial division by zero); the binding re-raises them with the same class.
struct PyValueError : std::runtime_error {
    using std::runtime_error::runtime_error;
};
struct PyZeroDivisionError : std::runtime_error {
    using std::runtime_error::runtime_error;
};
struct PyInternalError : std::runtime_error {   // AttributeError, KeyError, IndexError, StopIteration in Python
    using std::runtime_error::runtime_error;
};

struct RischOutcome {
    std::string status;   // "elementary", "nonelementary" or "undecided"
    Expr value;           // the antiderivative (status "elementary"; complex, not simplified)
    std::string text;     // the proof or the reason otherwise
};

// risch.risch_integrate(f, x, deadline) with deadline = now + seconds. `projection` is the text projection of
// str(Expr) for proofs ("surface" or "mathematica"). Kernel errors outside the algorithm's own handling
// propagate (as in Python).
RischOutcome risch_integrate(const Expr& f, const Expr& x, double seconds, const std::string& projection);

struct NormanOutcome {
    bool found = false;
    Expr value;            // T.back(G): the antiderivative in the original functions, before the real form
    bool has_tan = false;  // the tower has tan kernels (Python then rewrites the half angles back)
};

// risch.risch_norman(f, x, special, deadline, max_unknowns) up to the last two steps (_realify when the value
// is complex, _half_angle_back), which stay in Python.
NormanOutcome risch_norman(const Expr& f, const Expr& x, bool special, double seconds, long max_unknowns,
                           const std::string& projection);

// The iteration order of the Python set ns in risch._special_kernels (CPython's set of small ints): the
// exponents of an exponential kernel in the numerator and the denominator, shifted by od.
std::vector<long> special_exponent_order(const std::vector<long>& num_keys, bool in_num,
                                         const std::vector<long>& den_keys, bool in_den, long od);

// True when f has a sum that may be zero through a relation among constants (hiddenzero.cpp): the cheap filter in
// front of risch.clear_hidden_zeros. False means that no zero test is needed.
bool has_hidden_zero_candidates(const Expr& f, const Expr& x);

}  // namespace wolfsymb::risch
