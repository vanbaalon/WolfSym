// The sign / interval oracle of the simplifier (port of the decision core of python/wolfsymb/assumptions.py and of
// simprules.holds; core plan wave 10, W10-2): conservative real enclosures over the symbol facts, three-valued `ask`
// for comparisons, the sign of products, powers and sums with known comparisons, and the side-condition test `holds`.
//
// Same answers as the Python reference, including its number types: an interval endpoint is a Fraction, a Python int
// (integer symbols) or a float infinity, and the arithmetic follows Python's (0 * inf is nan, replaced by 0 in products).
#pragma once

#include <optional>
#include <vector>

#include "zerotest/common.hpp"

namespace wolfsymb::zt {

// An extended rational as Python sees it: a finite Fraction (or int), +inf, -inf or nan.
struct ExtQ {
    enum K : uint8_t { Fin, PInf, NInf, NaN };
    K k = Fin;
    Num q;              // the value when finite
    bool pyint = false; // a Python int rather than a Fraction (finite values only)

    static ExtQ fin(Num v, bool is_int = false) { ExtQ r; r.q = std::move(v); r.pyint = is_int; return r; }
    static ExtQ inf(bool positive) { ExtQ r; r.k = positive ? PInf : NInf; return r; }
    bool finite() const { return k == Fin; }
};

struct Interval {
    ExtQ lo, hi;
    bool lc = false, hc = false;
};

struct Fact {
    bool real = false, integer = false;
    ExtQ lo = ExtQ::inf(false), hi = ExtQ::inf(true);
    bool lo_closed = false, hi_closed = false;
    std::vector<Num> excluded;
};

enum class Sign : int8_t { None = 0, Pos, Neg, NonNeg, NonPos, Zero };

class Facts {
public:
    std::vector<Expr> predicates;   // in the order of Assumptions.predicates
    std::vector<Expr> residual;
    ExprMap<Fact> table;

    static Fact declared(const Expr& s);
    Fact fact(const Expr& s) const;
    bool real(const Expr& e) const;
    std::optional<Interval> interval(const Expr& e) const;
    Tri ask(const Expr& predicate) const;
    Sign sign(const Expr& e, int depth) const;
    // simprules.holds (without its memo): the predicate is proved.
    bool holds(const Expr& predicate) const;

private:
    Tri ask_one(const Expr& p) const;
    bool compare(bool strict, const Expr& a, const Expr& b) const;
    std::optional<Interval> difference_interval(const Expr& d) const;
    Expr eliminate_im(const Expr& e) const;
    Expr imag_part(const Expr& e) const;
};

const char* sign_name(Sign s);

}  // namespace wolfsymb::zt
