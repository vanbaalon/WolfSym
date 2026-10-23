// Text forms of series: FacetIR terms plus an O(...) remainder, and
// Mathematica's exact SeriesData representation.
#include "io/series_io.hpp"

#include "io/lower.hpp"

namespace wolfsymb {

namespace F = facet;

namespace {

Expr remainder_power(const SeriesResult& s) {
    Context* ctx = s.var.ctx();
    if (s.at_infinity) return pow(s.var, number(ctx, Num(-s.end, (unsigned long)s.den)));
    return pow(s.t_expr(), number(ctx, Num(s.end, (unsigned long)s.den)));
}

}  // namespace

// A term reads as negative when its coefficient is a negative number or a
// product with a negative coefficient.
static bool negative_term(const Expr& c) {
    if (is_number(c)) return num_of(c).is_real() && num_of(c).is_negative_real();
    if (c.kind() == Kind::Mul) return as<MulNode>(c).coeff.is_real() && as<MulNode>(c).coeff.is_negative_real();
    return false;
}

F::Ref series_to_facet(const SeriesResult& s, bool pretty) {
    F::Ref rem = F::compound("O", {to_facet(remainder_power(s), pretty)});
    // Terms in ascending powers of the expansion variable t, then the remainder.
    std::vector<F::Ref> plain;
    F::Ref acc;
    for (size_t i = 0; i < s.coeffs.size(); ++i) {
        const Expr& c = s.coeffs[i];
        if (is_zero(c)) continue;
        Expr power = s.term_power(s.start + (long)i);
        if (!pretty) {
            plain.push_back(to_facet(mul(c, power), false));
            continue;
        }
        bool negative = acc && negative_term(c);
        F::Ref term = to_facet(mul(negative ? neg(c) : c, power), true);
        if (!acc) acc = term;
        else acc = F::compound(negative ? "-" : "+", {acc, term});
    }
    F::Ref body;
    if (pretty) body = acc ? F::compound("+", {acc, rem}) : rem;
    else {
        plain.push_back(rem);
        body = plain.size() == 1 ? rem : F::compound("+", plain);
    }
    if (s.prefactor == s.var.ctx()->one()) return body;
    return F::compound("*", {to_facet(s.prefactor, pretty), body});
}

std::string print_series(const SeriesResult& s, const std::string& projection) {
    if (projection == "mathematica" || projection == "fullform") {
        bool full = projection == "fullform";
        Context* ctx = s.var.ctx();
        std::string coeffs;
        size_t n = s.coeffs.size();
        while (n > 0 && is_zero(s.coeffs[n - 1])) --n;  // Mathematica omits trailing zeros
        for (size_t i = 0; i < n; ++i)
            coeffs += (i ? ", " : "") + to_mathematica(s.coeffs[i], full);
        std::string point = s.at_infinity ? "Infinity" : to_mathematica(s.point, full);
        std::string sd = "SeriesData[" + to_mathematica(s.var, full) + ", " + point + ", {" + coeffs + "}, " +
                         std::to_string(s.start) + ", " + std::to_string(s.end) + ", " + std::to_string(s.den) + "]";
        if (s.prefactor == ctx->one()) return sd;
        return full ? "Times[" + to_mathematica(s.prefactor, true) + ", " + sd + "]"
                    : "(" + to_mathematica(s.prefactor) + ")*" + sd;
    }
    bool pretty = projection == "surface" || projection == "latex";
    F::Ref t = series_to_facet(s, pretty);
    if (projection == "surface") return F::print_surface(t);
    if (projection == "strict") return F::print_strict(t);
    if (projection == "core") return F::print_core(t);
    if (projection == "object") return F::print_object(t);
    if (projection == "latex") {
        std::string l = F::print_latex(t);
        return l;
    }
    throw UnsupportedInterchangeError("unknown projection '" + projection + "'");
}

}  // namespace wolfsymb
