// Exact numbers in Q(i): re + im*i with re, im canonical FLINT rationals.
// The kind (integer / rational / gaussian) is derived, so equal values always
// have identical representations.
#pragma once

#include <flint/fmpq.h>
#include <flint/fmpz.h>

#include <cstdint>
#include <string>

namespace wolfsymb {

class Num {
public:
    Num() { fmpq_init(re_); fmpq_init(im_); }
    Num(long v) : Num() { fmpq_set_si(re_, v, 1); }
    Num(int v) : Num((long)v) {}  // exact match, so Num(0) never converts to a pointer
    Num(long p, unsigned long q);  // throws DivisionByZeroError if q == 0
    Num(const fmpz_t v) : Num() { fmpq_set_fmpz_frac(re_, v, one_fmpz()); }
    Num(const fmpq_t re, const fmpq_t im) : Num() { fmpq_set(re_, re); fmpq_set(im_, im); }
    static Num from_string(const std::string& s);  // decimal integer, optional sign
    static Num rational(const fmpz_t p, const fmpz_t q);
    static Num imaginary_unit() { Num r; fmpq_one(r.im_); return r; }
    // A real number taken from q by swapping (q is left holding the old value).
    static Num take_real(fmpq_t q) { Num r; fmpq_swap(r.re_, q); return r; }

    Num(const Num& o) : Num() { fmpq_set(re_, o.re_); fmpq_set(im_, o.im_); }
    Num(Num&& o) noexcept : Num() { fmpq_swap(re_, o.re_); fmpq_swap(im_, o.im_); }
    Num& operator=(const Num& o) {
        if (this != &o) { fmpq_set(re_, o.re_); fmpq_set(im_, o.im_); }
        return *this;
    }
    Num& operator=(Num&& o) noexcept { fmpq_swap(re_, o.re_); fmpq_swap(im_, o.im_); return *this; }
    ~Num() { fmpq_clear(re_); fmpq_clear(im_); }

    const fmpq* re() const { return re_; }
    const fmpq* im() const { return im_; }

    bool is_zero() const { return fmpq_is_zero(re_) && fmpq_is_zero(im_); }
    bool is_one() const { return fmpq_is_one(re_) && fmpq_is_zero(im_); }
    bool is_minus_one() const;
    bool is_real() const { return fmpq_is_zero(im_); }
    bool is_integer() const { return is_real() && fmpz_is_one(fmpq_denref(re_)); }
    bool is_positive_real() const { return is_real() && fmpq_sgn(re_) > 0; }
    bool is_negative_real() const { return is_real() && fmpq_sgn(re_) < 0; }
    bool fits_si() const { return is_integer() && fmpz_fits_si(fmpq_numref(re_)); }
    long get_si() const { return fmpz_get_si(fmpq_numref(re_)); }
    // "Sign" used for printing: sign of re, or of im when re == 0.
    int print_sign() const;

    Num operator-() const;
    Num operator+(const Num& o) const;
    Num operator-(const Num& o) const;
    Num operator*(const Num& o) const;
    Num operator/(const Num& o) const;  // throws DivisionByZeroError
    Num& operator+=(const Num& o) { *this = *this + o; return *this; }
    Num& operator*=(const Num& o) { *this = *this * o; return *this; }
    Num pow(const fmpz_t e) const;      // exact integer power
    Num pow_si(long e) const;
    Num conj() const;
    Num abs2() const;                   // re^2 + im^2

    bool operator==(const Num& o) const { return fmpq_equal(re_, o.re_) && fmpq_equal(im_, o.im_); }
    bool operator!=(const Num& o) const { return !(*this == o); }
    int compare(const Num& o) const;    // total order: re, then im
    uint64_t hash() const;

    std::string rational_str(const fmpq_t q) const;
    std::string to_string() const;      // "3/4", "1/2 + 3*I", "-I"

private:
    static const fmpz* one_fmpz();
    fmpq_t re_;
    fmpq_t im_;
};

}  // namespace wolfsymb
