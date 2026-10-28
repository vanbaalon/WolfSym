// Zero recognition (port of python/wolfsymb/zerotest.py, core plan wave 10, W10-2): the ladder L0 / rational canonical
// form / constant zero test / exponential form of the trigonometric functions (api.equivalent), exact algebraic numbers
// (qqbar), Calcium (ca_t), and an Arb enclosure that can only prove "nonzero". Numerics never give True.
//
// Same verdicts and rung names as the Python reference (fuzzed in tests/unit/test_cpp_zerotest_parity.py). Inputs
// outside the ported fragment (a context other than the default one) throw zt::Fallback.
#pragma once

#include <optional>
#include <string>
#include <tuple>
#include <vector>

#include "zerotest/common.hpp"

namespace wolfsymb::zt {

struct ZeroVerdict {
    Tri value = Tri::None;
    std::string rung;
};

// (value, rung) for e == 0; seconds NaN: no time budget (Python seconds=None), otherwise api.time_limit(seconds). A run
// out budget gives (None, "timeout").
ZeroVerdict zero_test(const Expr& e, double seconds);
// api.equivalent(d, 0, evidence=True) for d != 0 in characteristic 0: (True/False/None, method).
ZeroVerdict equivalent_zero(const Expr& d);
// is_zero(d, seconds) is True, skipped when point_nonzero(d).
bool proved_zero(const Expr& d, double seconds);

// The generic point of zerotest._generic_point: distinct rationals inside each symbol's assumption flags; false when
// a symbol has flags outside the six basic ones. `syms` sorted by name.
bool generic_point(const std::vector<Expr>& syms, int shift, ExprMap<Expr>& out);
// (re, im, radius) of d at the generic point `shift` (15 digits), or nullopt.
std::optional<std::tuple<double, double, double>> ball_at(const Expr& d, int shift);
// d is proved nonzero at a generic point (memoised per thread; clear_caches empties it).
bool point_nonzero(const Expr& d);
// d takes provably different values at two generic points.
bool point_nonconstant(const Expr& d);
void clear_caches();

// Free symbols sorted by name (Python: sorted(free_symbols(e), key=name)); throws Fallback when two symbols share a
// name (Python's order of a set would decide).
std::vector<Expr> symbols_by_name(const std::vector<Expr>& syms);

// The calls of a closed expression in the Calcium fragment: "zero", "nonzero", "unknown", "undefined", or "" when the
// expression is not translatable (zerotest._ca_tree is None).
std::string calcium_zero(const Expr& d);
// zerotest._algebraic_zero: True/False/None.
Tri algebraic_zero(const Expr& d);
// zerotest._numeric_nonzero with digits 30, 100, 300.
bool numeric_nonzero(const Expr& d);

// The set of function head names in e (simprules.heads); false when e has a reserved kind (heads() is None).
bool head_names(const Expr& e, std::vector<std::string>& out);
bool has_head_in(const Expr& e, std::initializer_list<const char*> names);

}  // namespace wolfsymb::zt
