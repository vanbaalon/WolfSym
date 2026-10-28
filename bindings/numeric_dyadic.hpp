// Exact transfer of finite mpmath points for internal numerical adapters.
// CPython 3.13+ public byte APIs and FLINT arf/fmpz operations; no float or decimal
// intermediate. Unsupported Python/endianness uses the existing string adapter.
#pragma once
#include <nanobind/nanobind.h>
#include <flint/arf.h>
#include <array>
#include <bit>
#include <stdexcept>

#if PY_VERSION_HEX >= 0x030D0000
namespace wolfsymb::dyadic {
namespace nb = nanobind;
struct Arf {
    arf_t value;
    Arf() { arf_init(value); }
    ~Arf() { arf_clear(value); }
    Arf(const Arf&)=delete;
};
struct Integer {
    fmpz_t value;
    Integer() { fmpz_init(value); }
    ~Integer() { fmpz_clear(value); }
    Integer(const Integer&)=delete;
};
inline void set(arf_t out, nb::handle value) {
    if (!nb::hasattr(value,"_mpf_")) throw std::invalid_argument("dyadic transfer requires a real mpmath point");
    nb::object raw=value.attr("_mpf_");
    if (!nb::isinstance<nb::tuple>(raw)) throw std::invalid_argument("invalid mpmath point tuple");
    auto parts=nb::borrow<nb::tuple>(raw);
    if (parts.size()!=4) throw std::invalid_argument("invalid mpmath point tuple");
    int sign; long exponent,bits;
    if (!nb::try_cast(parts[0],sign) || !nb::try_cast(parts[2],exponent) || !nb::try_cast(parts[3],bits))
        throw std::invalid_argument("dyadic point metadata exceeds transfer capacity");
    if ((sign!=0 && sign!=1) || bits<0) throw std::invalid_argument("nonfinite or malformed mpmath point");
    nb::object integer=nb::steal<nb::object>(PyNumber_Index(parts[1].ptr()));
    if (!integer.is_valid()) throw nb::python_error();
    std::array<ulong,64> limbs{}; // 4096 bits on supported 64-bit builds.
    auto bytes=PyLong_AsNativeBytes(integer.ptr(),limbs.data(),sizeof(limbs),
        Py_ASNATIVEBYTES_LITTLE_ENDIAN|Py_ASNATIVEBYTES_UNSIGNED_BUFFER|Py_ASNATIVEBYTES_REJECT_NEGATIVE);
    if (bytes<0) throw nb::python_error();
    if (size_t(bytes)>sizeof(limbs)) throw std::invalid_argument("dyadic mantissa exceeds transfer capacity");
    size_t length=(bytes+sizeof(ulong)-1)/sizeof(ulong);
    while (length && limbs[length-1]==0) --length;
    long actual=length ? long((length-1)*FLINT_BITS+std::bit_width(limbs[length-1])) : 0;
    if (bits!=actual || (length && !(limbs[0]&1)) || (!length && (sign || exponent)))
        throw std::invalid_argument("noncanonical mpmath point");
    if (length) arf_set_mpn(out,limbs.data(),length,sign); else arf_zero(out);
    arf_mul_2exp_si(out,out,exponent);
}
inline nb::tuple get(const arf_t value) {
    if (!arf_is_finite(value)) throw std::invalid_argument("nonfinite dyadic result");
    if (arf_is_zero(value)) return nb::make_tuple(0,0,0,0);
    Integer mantissa,exponent;
    arf_get_fmpz_2exp(mantissa.value,exponent.value,value);
    int sign=fmpz_sgn(mantissa.value)<0;
    fmpz_abs(mantissa.value,mantissa.value);
    auto bits=fmpz_bits(mantissa.value);
    std::array<ulong,64> limbs{};
    if (bits>sizeof(limbs)*8 || !fmpz_fits_si(exponent.value))
        throw std::invalid_argument("dyadic result exceeds transfer capacity");
    size_t length=(bits+FLINT_BITS-1)/FLINT_BITS;
    fmpz_get_ui_array(limbs.data(),length,mantissa.value);
    nb::object integer=nb::steal<nb::object>(PyLong_FromUnsignedNativeBytes(limbs.data(),length*sizeof(ulong),Py_ASNATIVEBYTES_LITTLE_ENDIAN));
    if (!integer.is_valid()) throw nb::python_error();
    return nb::make_tuple(sign,integer,fmpz_get_si(exponent.value),bits);
}
}
#endif
