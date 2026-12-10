// A Python int as an fmpz without a decimal round trip: hex text has no digit limit (Python refuses decimal
// conversion past 4300 digits) and is linear in the size.
#pragma once
#include <flint/fmpz.h>
#include <nanobind/nanobind.h>

inline void fmpz_set_pylong(fmpz_t z, PyObject* v) {
    int overflow = 0;
    long long x = PyLong_AsLongLongAndOverflow(v, &overflow);
    if (!overflow) {
        if (x == -1 && PyErr_Occurred()) throw nanobind::python_error();
        fmpz_set_si(z, slong(x));
        return;
    }
    PyObject* text = PyNumber_ToBase(v, 16);   // "0x..." or "-0x..."
    if (!text) throw nanobind::python_error();
    const char* c = PyUnicode_AsUTF8(text);
    bool negative = c && c[0] == '-';
    int bad = c ? fmpz_set_str(z, c + (negative ? 3 : 2), 16) : -1;
    Py_DECREF(text);
    if (bad) throw nanobind::python_error();
    if (negative) fmpz_neg(z, z);
}
