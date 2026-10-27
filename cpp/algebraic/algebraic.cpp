#include <mutex>
#include <unordered_map>
#include "algebraic/algebraic.hpp"

#include <flint/acb.h>
#include <flint/arb.h>
#include <flint/arb_fmpz_poly.h>
#include <flint/fmpq.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_factor.h>

#include <algorithm>
#include <cmath>

#include "core/error.hpp"

namespace wolfsymb::algebraic {

namespace {

struct Z {
    fmpz_t v;
    Z() { fmpz_init(v); }
    explicit Z(const std::string& s) {
        fmpz_init(v);
        if (s.empty() || fmpz_set_str(v, s.c_str(), 10) != 0) {
            fmpz_clear(v);
            throw UnsupportedDomainError("algebraic: invalid integer '" + s + "'");
        }
    }
    ~Z() { fmpz_clear(v); }
    Z(const Z&) = delete;
    Z& operator=(const Z&) = delete;
    std::string str() const {
        char* c = fmpz_get_str(nullptr, 10, v);
        std::string s(c);
        flint_free(c);
        return s;
    }
};

struct ZPoly {
    fmpz_poly_t p;
    ZPoly() { fmpz_poly_init(p); }
    ~ZPoly() { fmpz_poly_clear(p); }
    ZPoly(const ZPoly&) = delete;
    ZPoly& operator=(const ZPoly&) = delete;
};

void check_degree(const AlgNum& a, const AlgNum& b, long limit) {
    long da = a.degree(), db = b.degree();
    if (da > 1 && db > 1 && da * db > limit)
        throw UnsupportedDomainError("algebraic: the result could have degree " + std::to_string(da * db) +
                                     ", over the limit " + std::to_string(limit));
}

// Mathematica's Root order (FLINT's qqbar_cmp_root_order is a different canonical order): real numbers before
// non-real ones; real numbers increasing; non-real numbers by real part, then by |imaginary part|, the member of a
// conjugate pair with negative imaginary part first (x^4 + 5 x^2 + 5: -1.18 I, 1.18 I, -1.90 I, 1.90 I).
int root_order(const qqbar_t a, const qqbar_t b) {
    bool ra = qqbar_is_real(a), rb = qqbar_is_real(b);
    if (ra != rb) return ra ? -1 : 1;
    int c = qqbar_cmp_re(a, b);
    if (c != 0) return c < 0 ? -1 : 1;
    if (ra) return 0;
    c = qqbar_cmpabs_im(a, b);
    if (c != 0) return c < 0 ? -1 : 1;
    c = qqbar_cmp_im(a, b);
    return c < 0 ? -1 : (c > 0 ? 1 : 0);
}

void set_poly(ZPoly& P, const std::vector<std::string>& coeffs) {
    for (size_t i = 0; i < coeffs.size(); ++i) {
        Z c(coeffs[i]);
        fmpz_poly_set_coeff_fmpz(P.p, (slong)i, c.v);
    }
}

}  // namespace

AlgNum AlgNum::from_integer(long n) {
    AlgNum r;
    qqbar_set_si(r.v_, n);
    return r;
}

AlgNum AlgNum::from_rational(const std::string& num, const std::string& den) {
    Z n(num), d(den);
    if (fmpz_is_zero(d.v)) throw DivisionByZeroError("algebraic: zero denominator");
    fmpq_t q;
    fmpq_init(q);
    fmpz_set(fmpq_numref(q), n.v);
    fmpz_set(fmpq_denref(q), d.v);
    fmpq_canonicalise(q);
    AlgNum r;
    qqbar_set_fmpq(r.v_, q);
    fmpq_clear(q);
    return r;
}

AlgNum AlgNum::imaginary_unit() {
    AlgNum r;
    qqbar_i(r.v_);
    return r;
}

namespace {
// Roots in root order, by coefficient list: isolating all the roots (factoring first) costs far more than building an
// expression from them, and the same polynomials recur (root objects are rebuilt from their coefficients on every use).
std::mutex roots_cache_mutex;
std::unordered_map<std::string, std::vector<AlgNum>>& roots_cache() {
    static std::unordered_map<std::string, std::vector<AlgNum>> c;
    return c;
}
}  // namespace

std::vector<AlgNum> AlgNum::all_roots(const std::vector<std::string>& coeffs) {
    std::string key;
    for (const auto& c : coeffs) { key += c; key += ','; }
    {
        std::lock_guard<std::mutex> lock(roots_cache_mutex);
        auto it = roots_cache().find(key);
        if (it != roots_cache().end()) return it->second;
    }
    std::vector<AlgNum> all = all_roots_uncached(coeffs);
    {
        std::lock_guard<std::mutex> lock(roots_cache_mutex);
        if (roots_cache().size() >= 256) roots_cache().clear();
        roots_cache().emplace(std::move(key), all);
    }
    return all;
}

std::vector<AlgNum> AlgNum::all_roots_uncached(const std::vector<std::string>& coeffs) {
    ZPoly P;
    set_poly(P, coeffs);
    if (fmpz_poly_degree(P.p) < 1) throw UnsupportedDomainError("root: the polynomial must be nonconstant");
    fmpz_poly_factor_t fac;
    fmpz_poly_factor_init(fac);
    fmpz_poly_factor(fac, P.p);
    std::vector<AlgNum> all;
    for (slong i = 0; i < fac->num; ++i) {
        slong d = fmpz_poly_degree(fac->p + i);
        if (d < 1) continue;
        qqbar_ptr rs = _qqbar_vec_init(d);
        qqbar_roots_fmpz_poly(rs, fac->p + i, QQBAR_ROOTS_IRREDUCIBLE);
        for (slong j = 0; j < d; ++j) {
            AlgNum a;
            qqbar_set(a.v_, rs + j);
            all.push_back(std::move(a));
        }
        _qqbar_vec_clear(rs, d);
    }
    fmpz_poly_factor_clear(fac);
    std::sort(all.begin(), all.end(), [](const AlgNum& a, const AlgNum& b) { return root_order(a.v_, b.v_) < 0; });
    return all;
}

AlgNum AlgNum::from_root(const std::vector<std::string>& coeffs, long k) {
    std::vector<AlgNum> all = all_roots(coeffs);
    if (k < 1 || k > (long)all.size())
        throw UnsupportedDomainError("root: index " + std::to_string(k) + " is out of range 1.." + std::to_string(all.size()));
    return all[k - 1];
}

AlgNum AlgNum::from_rational_poly_root(const std::vector<std::pair<std::string, std::string>>& coeffs, long k) {
    fmpq_poly_t Q;
    fmpq_poly_init(Q);
    for (size_t i = 0; i < coeffs.size(); ++i) {
        Z n(coeffs[i].first), d(coeffs[i].second);
        if (fmpz_is_zero(d.v)) {
            fmpq_poly_clear(Q);
            throw DivisionByZeroError("root: zero denominator");
        }
        fmpq_t q;
        fmpq_init(q);
        fmpz_set(fmpq_numref(q), n.v);
        fmpz_set(fmpq_denref(q), d.v);
        fmpq_canonicalise(q);
        fmpq_poly_set_coeff_fmpq(Q, (slong)i, q);
        fmpq_clear(q);
    }
    ZPoly P;
    fmpq_poly_get_numerator(P.p, Q);
    fmpq_poly_clear(Q);
    std::vector<std::string> cs;
    for (slong i = 0; i <= fmpz_poly_degree(P.p); ++i) {
        Z c;
        fmpz_poly_get_coeff_fmpz(c.v, P.p, i);
        cs.push_back(c.str());
    }
    return from_root(cs, k);
}

AlgNum AlgNum::add(const AlgNum& o, long lim) const { check_degree(*this, o, lim); AlgNum r; qqbar_add(r.v_, v_, o.v_); return r; }
AlgNum AlgNum::sub(const AlgNum& o, long lim) const { check_degree(*this, o, lim); AlgNum r; qqbar_sub(r.v_, v_, o.v_); return r; }
AlgNum AlgNum::mul(const AlgNum& o, long lim) const { check_degree(*this, o, lim); AlgNum r; qqbar_mul(r.v_, v_, o.v_); return r; }
AlgNum AlgNum::div(const AlgNum& o, long lim) const {
    if (o.is_zero()) throw DivisionByZeroError("algebraic: division by zero");
    check_degree(*this, o, lim);
    AlgNum r;
    qqbar_div(r.v_, v_, o.v_);
    return r;
}
AlgNum AlgNum::evaluate_rational_poly(const std::vector<std::pair<std::string, std::string>>& coeffs) const {
    fmpq_poly_t Q;
    fmpq_poly_init(Q);
    try {
        for (size_t i = 0; i < coeffs.size(); ++i) {
            Z n(coeffs[i].first), d(coeffs[i].second);
            if (fmpz_is_zero(d.v)) throw DivisionByZeroError("algebraic: zero denominator");
            fmpq_t q;
            fmpq_init(q);
            fmpz_set(fmpq_numref(q), n.v);
            fmpz_set(fmpq_denref(q), d.v);
            fmpq_canonicalise(q);
            fmpq_poly_set_coeff_fmpq(Q, (slong)i, q);
            fmpq_clear(q);
        }
    } catch (...) {
        fmpq_poly_clear(Q);
        throw;
    }
    AlgNum r;
    qqbar_evaluate_fmpq_poly(r.v_, Q, v_);
    fmpq_poly_clear(Q);
    return r;
}

AlgNum AlgNum::neg() const { AlgNum r; qqbar_neg(r.v_, v_); return r; }
AlgNum AlgNum::inv() const {
    if (is_zero()) throw DivisionByZeroError("algebraic: division by zero");
    AlgNum r;
    qqbar_inv(r.v_, v_);
    return r;
}
AlgNum AlgNum::conj() const { AlgNum r; qqbar_conj(r.v_, v_); return r; }
AlgNum AlgNum::re() const { AlgNum r; qqbar_re(r.v_, v_); return r; }
AlgNum AlgNum::im() const { AlgNum r; qqbar_im(r.v_, v_); return r; }

AlgNum AlgNum::pow_integer(long n) const {
    if (n < 0 && is_zero()) throw DivisionByZeroError("algebraic: 0 to a negative power");
    if (n > 4096 || n < -4096) throw UnsupportedDomainError("algebraic: exponent too large");
    AlgNum r;
    qqbar_pow_si(r.v_, v_, n);
    return r;
}

AlgNum AlgNum::pow_rational(long p, long q) const {
    if (q <= 0) throw UnsupportedDomainError("algebraic: the root order must be positive");
    if (q == 1) return pow_integer(p);
    if (q > 4096 || p > 4096 || p < -4096) throw UnsupportedDomainError("algebraic: exponent too large");
    if (is_zero()) {
        if (p <= 0) throw DivisionByZeroError("algebraic: 0 to a nonpositive power");
        return *this;
    }
    AlgNum t;
    qqbar_root_ui(t.v_, v_, (ulong)q);  // principal q-th root
    return t.pow_integer(p);
}

AlgNum AlgNum::sqrt() const { AlgNum r; qqbar_sqrt(r.v_, v_); return r; }

int AlgNum::compare_root_order(const AlgNum& o) const { return root_order(v_, o.v_); }

int AlgNum::sign() const {
    if (!is_real()) throw UnsupportedDomainError("algebraic: the sign of a non-real number is undefined");
    return qqbar_sgn_re(v_);
}

int AlgNum::compare_real(const AlgNum& o) const {
    if (!is_real() || !o.is_real()) throw UnsupportedDomainError("algebraic: comparison needs real numbers");
    int c = qqbar_cmp_re(v_, o.v_);
    return c < 0 ? -1 : (c > 0 ? 1 : 0);
}

std::vector<std::string> AlgNum::minimal_polynomial() const {
    std::vector<std::string> out;
    slong d = qqbar_degree(v_);
    for (slong i = 0; i <= d; ++i) {
        Z c;
        fmpz_set(c.v, QQBAR_COEFFS(v_) + i);
        out.push_back(c.str());
    }
    return out;
}

namespace {

// Index from certified enclosures of all roots of the minimal polynomial (arb_fmpz_poly_complex_roots), without
// building the conjugates as exact numbers. Returns 0 when the enclosures do not decide the order.
long index_by_enclosures(const qqbar_t v) {
    const slong d = qqbar_degree(v);
    if (d < 2) return 1;
    fmpz_poly_t f;
    fmpz_poly_init(f);
    fmpz_poly_set(f, QQBAR_POLY(v));  // shallow-safe copy
    long result = 0;
    if (qqbar_is_real(v)) {
        // A real number comes after no non-real root: its index is its place among the (sorted) real roots, which is
        // far cheaper than isolating all d complex roots.
        for (slong prec = 64; prec <= 1024 && result == 0; prec *= 4) {
            arb_ptr R = _arb_vec_init(d);
            slong nr = arb_fmpz_poly_real_roots(R, f, 0, prec);
            acb_t z;
            acb_init(z);
            qqbar_get_acb(z, v, prec);
            slong self = -1;
            int unique = 1;
            for (slong i = 0; i < nr; ++i)
                if (arb_overlaps(R + i, acb_realref(z))) { if (self >= 0) unique = 0; self = i; }
            if (unique && self >= 0) result = (long)self + 1;
            acb_clear(z);
            _arb_vec_clear(R, d);
        }
        if (result) { fmpz_poly_clear(f); return result; }
    }
    for (slong prec = 64; prec <= 1024 && result == 0; prec *= 4) {
        acb_ptr R = _acb_vec_init(d);
        arb_fmpz_poly_complex_roots(R, f, 0, prec);
        acb_t z, zc;
        acb_init(z);
        acb_init(zc);
        qqbar_get_acb(z, v, prec);
        acb_conj(zc, z);
        slong self = -1, conj = -1;
        int unique = 1;
        for (slong i = 0; i < d; ++i) {
            if (acb_overlaps(R + i, z)) { if (self >= 0) unique = 0; self = i; }
            if (acb_overlaps(R + i, zc)) { if (conj >= 0) unique = 0; conj = i; }
        }
        if (unique && self >= 0) {
            const bool vreal = arb_is_zero(acb_imagref(R + self));
            long found = 1;
            bool ok = true;
            for (slong j = 0; j < d && ok; ++j) {
                if (j == self) continue;
                const bool rreal = arb_is_zero(acb_imagref(R + j));
                if (rreal != vreal) { if (rreal) ++found; continue; }
                if (arb_lt(acb_realref(R + j), acb_realref(R + self))) { ++found; continue; }
                if (arb_gt(acb_realref(R + j), acb_realref(R + self))) continue;
                if (!vreal && j == conj) {  // conjugate: equal real part, imaginary parts of opposite sign
                    if (arb_lt(acb_imagref(R + j), acb_imagref(R + self))) ++found;
                    else if (!arb_gt(acb_imagref(R + j), acb_imagref(R + self))) ok = false;
                    continue;
                }
                ok = false;
            }
            if (ok) result = found;
        }
        acb_clear(z);
        acb_clear(zc);
        _acb_vec_clear(R, d);
    }
    fmpz_poly_clear(f);
    return result;
}

}  // namespace

long AlgNum::index() const {
    if (long k = index_by_enclosures(v_)) return k;
    slong d = qqbar_degree(v_);
    qqbar_ptr rs = _qqbar_vec_init(d);
    qqbar_conjugates(rs, v_);  // all roots of the minimal polynomial (FLINT's own order)
    long found = 1;            // 1 + the number of roots that precede this one in root order
    for (slong i = 0; i < d; ++i)
        if (!qqbar_equal(rs + i, v_) && root_order(rs + i, v_) < 0) ++found;
    _qqbar_vec_clear(rs, d);
    return found;
}

std::pair<std::string, std::string> AlgNum::rational_value() const {
    if (!is_rational()) throw UnsupportedDomainError("algebraic: not a rational number");
    fmpq_t q;
    fmpq_init(q);
    qqbar_get_fmpq(q, v_);
    Z n, d;
    fmpz_set(n.v, fmpq_numref(q));
    fmpz_set(d.v, fmpq_denref(q));
    fmpq_clear(q);
    return {n.str(), d.str()};
}

namespace {

// A real algebraic number of degree >= 3 to `prec` bits by interval Newton on its minimal polynomial from the stored
// isolating enclosure, with the working precision doubled each step (Moore 1966, Interval Analysis; the step
// m - f(m)/f'(X) contains the root of f in X whenever f'(X) excludes 0). About 35% cheaper than
// qqbar_get_acb at 6700 bits. Returns false (and leaves x unspecified) when a step is not finite or stalls.
bool real_newton(arb_t x, const qqbar_t v, slong prec) {
    fmpz_poly_t df;
    fmpz_poly_init(df);
    fmpz_poly_derivative(df, QQBAR_POLY(v));
    arb_t m, fm, dfx;
    arb_init(m);
    arb_init(fm);
    arb_init(dfx);
    arb_set(x, acb_realref(QQBAR_ENCLOSURE(v)));
    bool ok = arb_is_finite(x);
    slong acc = ok ? arb_rel_accuracy_bits(x) : 0;
    for (int it = 0; ok && it < 64 && acc < prec - 4; ++it) {
        const slong pr = std::min<slong>(prec, 2 * std::max<slong>(acc, 8) + 8);
        arb_get_mid_arb(m, x);
        arb_fmpz_poly_evaluate_arb(fm, QQBAR_POLY(v), m, pr);
        arb_fmpz_poly_evaluate_arb(dfx, df, x, std::min<slong>(pr, pr - acc + 40));  // the correction needs f' to pr - acc bits only
        if (arb_contains_zero(dfx)) { ok = false; break; }
        arb_div(fm, fm, dfx, pr);
        arb_sub(x, m, fm, pr);
        ok = arb_is_finite(x);
        const slong na = ok ? arb_rel_accuracy_bits(x) : 0;
        if (na <= acc) ok = false;  // no progress
        acc = na;
    }
    ok = ok && acc >= prec - 4;
    arb_clear(m);
    arb_clear(fm);
    arb_clear(dfx);
    fmpz_poly_clear(df);
    return ok;
}

}  // namespace

Enclosure AlgNum::enclosure(long digits) const {
    if (digits < 1) digits = 1;
    slong prec = (slong)std::ceil(digits * 3.33) + 16;
    acb_t z;
    acb_init(z);
    if (!(qqbar_degree(v_) >= 3 && qqbar_is_real(v_) && prec > 256 && real_newton(acb_realref(z), v_, prec))) {
        qqbar_get_acb(z, v_, prec);
    } else {
        arb_zero(acb_imagref(z));
    }
    Enclosure e;
    auto text = [&](const arb_t a) {
        char* c = arb_get_str(a, (slong)digits, ARB_STR_NO_RADIUS);
        std::string s(c);
        flint_free(c);
        return s;
    };
    e.real = text(acb_realref(z));
    e.imag = text(acb_imagref(z));
    e.real_d = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    e.imag_d = arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR);
    mag_t r;
    mag_init(r);
    mag_max(r, arb_radref(acb_realref(z)), arb_radref(acb_imagref(z)));
    e.radius = mag_get_d(r);
    mag_clear(r);
    acb_clear(z);
    return e;
}

std::string polynomial_text(const std::vector<std::string>& coeffs, const std::string& var) {
    std::string out;
    for (long i = (long)coeffs.size() - 1; i >= 0; --i) {
        std::string c = coeffs[(size_t)i];
        if (c == "0") continue;
        bool negative = c[0] == '-';
        std::string mag = negative ? c.substr(1) : c;
        bool unit = mag == "1" && i > 0;
        std::string term;
        if (!unit) term = mag;
        if (i > 0) {
            if (!unit) term += "*";
            term += var;
            if (i > 1) term += "^" + std::to_string(i);
        }
        if (out.empty()) out = (negative ? "-" : "") + term;
        else out += (negative ? " - " : " + ") + term;
    }
    return out.empty() ? "0" : out;
}

std::string AlgNum::to_facet() const {
    if (is_rational()) {
        auto [n, d] = rational_value();
        return d == "1" ? n : n + "/" + d;
    }
    return "root(" + polynomial_text(minimal_polynomial(), "x") + ", " + std::to_string(index()) + ")";
}

std::string AlgNum::to_mathematica() const {
    if (is_rational()) {
        auto [n, d] = rational_value();
        return d == "1" ? n : n + "/" + d;
    }
    // Root[#^5-#+1&, 1]: compact, no spaces
    std::string p = polynomial_text(minimal_polynomial(), "#");
    std::string compact;
    for (char c : p) if (c != ' ') compact += c;
    // "3*#" -> "3 #" is also valid, but "3*#" parses identically in Mathematica
    return "Root[" + compact + "&, " + std::to_string(index()) + "]";
}

namespace {

void cbor_head(std::string& out, int major, unsigned long long n) {
    unsigned char m = (unsigned char)(major << 5);
    if (n < 24) out.push_back((char)(m | n));
    else if (n < 256) { out.push_back((char)(m | 24)); out.push_back((char)n); }
    else if (n < 65536) { out.push_back((char)(m | 25)); out.push_back((char)(n >> 8)); out.push_back((char)n); }
    else if (n < 4294967296ULL) {
        out.push_back((char)(m | 26));
        for (int s = 24; s >= 0; s -= 8) out.push_back((char)(n >> s));
    } else {
        out.push_back((char)(m | 27));
        for (int s = 56; s >= 0; s -= 8) out.push_back((char)(n >> s));
    }
}

struct Reader {
    const std::string& b;
    size_t pos = 0;
    int major = 0;
    unsigned long long read_head() {
        if (pos >= b.size()) throw DeserializationError("root: truncated CBOR");
        unsigned char c = (unsigned char)b[pos++];
        major = c >> 5;
        unsigned info = c & 31;
        if (info < 24) return info;
        int nb = info == 24 ? 1 : info == 25 ? 2 : info == 26 ? 4 : info == 27 ? 8 : -1;
        if (nb < 0 || pos + (size_t)nb > b.size()) throw DeserializationError("root: invalid CBOR head");
        unsigned long long n = 0;
        for (int i = 0; i < nb; ++i) n = (n << 8) | (unsigned char)b[pos++];
        return n;
    }
    std::string read_text() {
        unsigned long long n = read_head();
        if (major != 3 || pos + n > b.size()) throw DeserializationError("root: expected a text string");
        std::string s = b.substr(pos, (size_t)n);
        pos += (size_t)n;
        return s;
    }
};

}  // namespace

std::string AlgNum::to_cbor() const {
    std::string out;
    auto cs = minimal_polynomial();
    cbor_head(out, 4, 4);
    cbor_head(out, 3, 13);
    out += "wolfsymb.root";
    cbor_head(out, 0, 1);
    cbor_head(out, 0, (unsigned long long)index());
    cbor_head(out, 4, cs.size());
    for (const auto& c : cs) {
        cbor_head(out, 3, c.size());
        out += c;
    }
    return out;
}

AlgNum AlgNum::from_cbor(const std::string& bytes) {
    Reader r{bytes};
    if (r.read_head() != 4 || r.major != 4) throw DeserializationError("root: expected a CBOR array");
    if (r.read_text() != "wolfsymb.root") throw DeserializationError("root: wrong format tag");
    if (r.read_head() != 1 || r.major != 0) throw DeserializationError("root: unsupported schema");
    unsigned long long k = r.read_head();
    if (r.major != 0) throw DeserializationError("root: bad index");
    unsigned long long n = r.read_head();
    if (r.major != 4 || n < 2 || n > 100000) throw DeserializationError("root: bad coefficient list");
    std::vector<std::string> cs;
    for (unsigned long long i = 0; i < n; ++i) cs.push_back(r.read_text());
    if (r.pos != bytes.size()) throw DeserializationError("root: trailing bytes");
    try {
        return from_root(cs, (long)k);
    } catch (const UnsupportedDomainError& e) {
        throw DeserializationError(e.what());
    }
}

}  // namespace wolfsymb::algebraic
