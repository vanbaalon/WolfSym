#include "num/num.hpp"

#include <gmp.h>
#include <flint/fmpz.h>

#include "core/error.hpp"
#include "core/hash.hpp"

namespace wolfsymb {

namespace {
struct FmpzOne {
    fmpz_t v;
    FmpzOne() { fmpz_init_set_ui(v, 1); }
};
}  // namespace

const fmpz* Num::one_fmpz() {
    static FmpzOne one;
    return one.v;
}

Num::Num(long p, unsigned long q) : Num() {
    if (q == 0) throw DivisionByZeroError("division by zero in rational(p, 0)");
    fmpq_set_si(re_, p, q);
}

Num Num::from_string(const std::string& s) {
    Num r;
    fmpz_t z;
    fmpz_init(z);
    if (s.empty() || fmpz_set_str(z, s.c_str(), 10) != 0) {
        fmpz_clear(z);
        throw ParseError("invalid integer literal '" + s + "'");
    }
    fmpq_set_fmpz_frac(r.re_, z, one_fmpz());
    fmpz_clear(z);
    return r;
}

Num Num::rational(const fmpz_t p, const fmpz_t q) {
    if (fmpz_is_zero(q)) throw DivisionByZeroError("division by zero");
    Num r;
    fmpq_set_fmpz_frac(r.re_, p, q);
    return r;
}

bool Num::is_minus_one() const {
    return is_integer() && fmpz_equal_si(fmpq_numref(re_), -1);
}

int Num::print_sign() const {
    int s = fmpq_sgn(re_);
    return s != 0 ? s : fmpq_sgn(im_);
}

Num Num::operator-() const {
    Num r;
    fmpq_neg(r.re_, re_);
    fmpq_neg(r.im_, im_);
    return r;
}

Num Num::operator+(const Num& o) const {
    Num r;
    fmpq_add(r.re_, re_, o.re_);
    fmpq_add(r.im_, im_, o.im_);
    return r;
}

Num Num::operator-(const Num& o) const {
    Num r;
    fmpq_sub(r.re_, re_, o.re_);
    fmpq_sub(r.im_, im_, o.im_);
    return r;
}

Num Num::operator*(const Num& o) const {
    Num r;
    if (is_real() && o.is_real()) {
        fmpq_mul(r.re_, re_, o.re_);
        return r;
    }
    fmpq_t t;
    fmpq_init(t);
    fmpq_mul(r.re_, re_, o.re_);
    fmpq_mul(t, im_, o.im_);
    fmpq_sub(r.re_, r.re_, t);
    fmpq_mul(r.im_, re_, o.im_);
    fmpq_mul(t, im_, o.re_);
    fmpq_add(r.im_, r.im_, t);
    fmpq_clear(t);
    return r;
}

Num Num::abs2() const {
    Num r;
    fmpq_t t;
    fmpq_init(t);
    fmpq_mul(r.re_, re_, re_);
    fmpq_mul(t, im_, im_);
    fmpq_add(r.re_, r.re_, t);
    fmpq_clear(t);
    return r;
}

Num Num::conj() const {
    Num r(*this);
    fmpq_neg(r.im_, r.im_);
    return r;
}

Num Num::operator/(const Num& o) const {
    if (o.is_zero()) throw DivisionByZeroError("division by zero");
    if (o.is_real()) {
        Num r;
        fmpq_div(r.re_, re_, o.re_);
        fmpq_div(r.im_, im_, o.re_);
        return r;
    }
    Num n = *this * o.conj();
    Num d = o.abs2();
    Num r;
    fmpq_div(r.re_, n.re_, d.re_);
    fmpq_div(r.im_, n.im_, d.re_);
    return r;
}

Num Num::pow(const fmpz_t e) const {
    if (fmpz_sgn(e) < 0) {
        if (is_zero()) throw DivisionByZeroError("0 raised to a negative power");
        fmpz_t ne;
        fmpz_init(ne);
        fmpz_neg(ne, e);
        Num r = Num(1) / pow(ne);
        fmpz_clear(ne);
        return r;
    }
    if (is_real()) {
        Num r;
        fmpz_pow_fmpz(fmpq_numref(r.re_), fmpq_numref(re_), e);
        fmpz_pow_fmpz(fmpq_denref(r.re_), fmpq_denref(re_), e);
        return r;
    }
    // Square-and-multiply over Q(i).
    Num result(1), base(*this);
    fmpz_t k;
    fmpz_init_set(k, e);
    while (!fmpz_is_zero(k)) {
        if (fmpz_is_odd(k)) result = result * base;
        fmpz_fdiv_q_2exp(k, k, 1);
        if (!fmpz_is_zero(k)) base = base * base;
    }
    fmpz_clear(k);
    return result;
}

Num Num::pow_si(long e) const {
    fmpz_t z;
    fmpz_init_set_si(z, e);
    Num r = pow(z);
    fmpz_clear(z);
    return r;
}

int Num::compare(const Num& o) const {
    int c = fmpq_cmp(re_, o.re_);
    if (c != 0) return c < 0 ? -1 : 1;
    c = fmpq_cmp(im_, o.im_);
    return c < 0 ? -1 : (c > 0 ? 1 : 0);
}

static uint64_t hash_fmpz(const fmpz_t z) {
    // Deterministic and address-free, in time independent of the size: the
    // value of a small integer; for a big one its sign, size and at most
    // eight sampled 64-bit limbs (equal integers have equal limbs).
    if (!COEFF_IS_MPZ(*z)) return hash_combine(0x9E3779B97F4A7C15ull, (uint64_t)*z);
    const __mpz_struct* m = COEFF_TO_PTR(*z);
    long n = m->_mp_size < 0 ? -(long)m->_mp_size : (long)m->_mp_size;
    uint64_t h = hash_combine((uint64_t)m->_mp_size, 0xC2B2AE3D27D4EB4Full);
    if (n <= 8) {
        for (long i = 0; i < n; ++i) h = hash_combine(h, (uint64_t)m->_mp_d[i]);
    } else {
        for (long i = 0; i < 4; ++i) h = hash_combine(h, (uint64_t)m->_mp_d[i]);
        for (long i = n - 4; i < n; ++i) h = hash_combine(h, (uint64_t)m->_mp_d[i]);
    }
    return h;
}

uint64_t Num::hash() const {
    uint64_t h = hash_fmpz(fmpq_numref(re_));
    h = hash_combine(h, hash_fmpz(fmpq_denref(re_)));
    h = hash_combine(h, hash_fmpz(fmpq_numref(im_)));
    h = hash_combine(h, hash_fmpz(fmpq_denref(im_)));
    return h;
}

std::string Num::rational_str(const fmpq_t q) const {
    char* s = fmpq_get_str(nullptr, 10, q);
    std::string r(s);
    flint_free(s);
    return r;
}

std::string Num::to_string() const {
    if (is_real()) return rational_str(re_);
    std::string im;
    fmpq_t a;
    fmpq_init(a);
    fmpq_abs(a, im_);
    im = fmpq_is_one(a) ? "I" : rational_str(a) + "*I";
    fmpq_clear(a);
    if (fmpq_is_zero(re_)) return (fmpq_sgn(im_) < 0 ? "-" : "") + im;
    return rational_str(re_) + (fmpq_sgn(im_) < 0 ? " - " : " + ") + im;
}

}  // namespace wolfsymb
