// Python side of the data codecs (cpp/io/data.hpp): tapes to Python values under explicit policies, and Python
// values to writer calls. wolfsymb.dataio (Python) is the public interface; these are its _core primitives.
#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstring>
#include <string>
#include <unordered_map>

#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>

#include "expr/expr.hpp"
#include "third_party/fast_float.h"
#include "io/data.hpp"
#include "pylong_fmpz.hpp"

namespace nb = nanobind;
using namespace wolfsymb;
using namespace wolfsymb::dataio;
using DKind = wolfsymb::dataio::Kind;


namespace {

[[noreturn]] void raise_data_error(const DataError& e) {
    nb::object errors = nb::module_::import_("wolfsymb.errors");
    nb::object cls = errors.attr("lookup")(e.cls());
    nb::dict data, where;
    if (e.offset >= 0) data["offset"] = e.offset;
    if (e.line >= 0) { where["line"] = e.line; where["column"] = e.column; }
    const char* what = e.what();
    nb::object msg = nb::steal(PyUnicode_DecodeUTF8(what, (Py_ssize_t)std::strlen(what), "replace"));
    nb::object exc = cls(msg, nb::str(e.code().c_str()), nb::arg("where") = where, nb::arg("data") = data);
    PyErr_SetObject(cls.ptr(), exc.ptr());
    throw nb::python_error();
}

// A buffer (bytes, bytearray, memoryview, mmap) or a str, held for the duration of a call.
struct Input {
    Py_buffer view{};
    bool has_view = false;
    std::string_view data;
    explicit Input(nb::handle h) {
        if (PyUnicode_Check(h.ptr())) {
            Py_ssize_t n;
            const char* c = PyUnicode_AsUTF8AndSize(h.ptr(), &n);
            if (!c) throw nb::python_error();
            data = std::string_view(c, (size_t)n);
            return;
        }
        if (PyObject_GetBuffer(h.ptr(), &view, PyBUF_SIMPLE) != 0) throw nb::python_error();
        has_view = true;
        data = std::string_view((const char*)view.buf, (size_t)view.len);
    }
    ~Input() {
        if (has_view) PyBuffer_Release(&view);
    }
};

nb::object pyint_from_decimal(std::string_view d) {
    if (d.size() <= 18) {
        long long v = 0;
        std::from_chars(d.data(), d.data() + d.size(), v);
        return nb::steal(PyLong_FromLongLong(v));
    }
    // through hex: Python limits decimal conversion to 4300 digits
    fmpz_t z;
    fmpz_init(z);
    fmpz_set_str(z, std::string(d).c_str(), 10);
    char* h = fmpz_get_str(nullptr, 16, z);
    fmpz_clear(z);
    nb::object r = nb::steal(PyLong_FromString(h, nullptr, 16));
    flint_free(h);
    if (!r.is_valid()) throw nb::python_error();
    return r;
}

std::string pyint_to_decimal(PyObject* v) {
    fmpz_t z;
    fmpz_init(z);
    fmpz_set_pylong(z, v);
    char* s = fmpz_get_str(nullptr, 10, z);
    std::string r(s);
    flint_free(s);
    fmpz_clear(z);
    return r;
}

Expr expr_rational(const std::string& num, const std::string& den) {
    fmpz_t p, q;
    fmpz_init(p);
    fmpz_init(q);
    fmpz_set_str(p, num.c_str(), 10);
    fmpz_set_str(q, den.c_str(), 10);
    Num v = Num::rational(p, q);
    fmpz_clear(p);
    fmpz_clear(q);
    return number(Context::default_context(), std::move(v));
}

// ---------------------------------------------------------------- tape -> Python

enum class Numbers { Float, Decimal, Fraction, Expr, String };

struct ReadPolicy {
    Numbers numbers = Numbers::Float;
    bool pairs = false;            // objects as lists of (key, value)
    int duplicates = 0;            // 0 last, 1 first, 2 error
    bool numpy = false;            // homogeneous numeric arrays as numpy arrays
    bool overflow_inf = false;     // decimals beyond the double range become +-inf instead of an error
    long max_exponent = 100000;
    nb::object decimal_cls, fraction_cls, tagged_cls, ext_cls, simple_cls, numpy_mod;
};

class ToPython {
public:
    ToPython(const Tape& t, const ReadPolicy& p) : t_(t), p_(p) {}

    nb::object value(size_t i) {
        const Item& it = t_.items[i];
        switch (it.kind) {
            case DKind::Null: case DKind::Undefined: return nb::none();
            case DKind::Simple: return p_.simple_cls((int)it.a);
            case DKind::False: return nb::bool_(false);
            case DKind::True: return nb::bool_(true);
            case DKind::Int: {
                int64_t v = (int64_t)it.a;
                if (p_.numbers == Numbers::Expr) return nb::cast(number(Context::default_context(), Num((long)v)));
                return nb::steal(PyLong_FromLongLong(v));
            }
            case DKind::BigInt: {
                std::string_view d = t_.text(it);
                if (p_.numbers == Numbers::Expr) return nb::cast(expr_rational(std::string(d), "1"));
                return pyint_from_decimal(d);
            }
            case DKind::Float: {
                double d;
                std::memcpy(&d, &it.a, 8);
                return nb::steal(PyFloat_FromDouble(d));
            }
            case DKind::Number: return decimal_number(t_.text(it));
            case DKind::Rational: return rational(t_.text(it));
            case DKind::String: {
                std::string_view s = t_.text(it);
                return nb::steal(PyUnicode_FromStringAndSize(s.data(), (Py_ssize_t)s.size()));
            }
            case DKind::Bytes: {
                std::string_view s = t_.text(it);
                return nb::steal(PyBytes_FromStringAndSize(s.data(), (Py_ssize_t)s.size()));
            }
            case DKind::Array: return array(i);
            case DKind::Object: return object(i);
            case DKind::Tag: return p_.tagged_cls((long long)it.a, value(i + 1));
            case DKind::Ext: {
                std::string_view s = t_.text(it);
                return p_.ext_cls((int)(int64_t)it.a, nb::steal(PyBytes_FromStringAndSize(s.data(), (Py_ssize_t)s.size())));
            }
        }
        return nb::none();
    }

private:
    nb::object decimal_number(std::string_view text) {
        switch (p_.numbers) {
            case Numbers::Float: {
                double d;
                auto r = fast_float::from_chars(text.data(), text.data() + text.size(), d);
                if (r.ec == std::errc::result_out_of_range) {  // d is +-inf on overflow, 0 or subnormal on underflow
                    if (std::isinf(d) && !p_.overflow_inf)
                        throw type_error("number " + std::string(text.substr(0, 40)) +
                                         " is beyond the machine range; read it with \"Numbers\" -> \"Exact\" or "
                                         "\"Decimal\", or allow infinities with \"Overflow\" -> \"Infinity\"");
                }
                return nb::steal(PyFloat_FromDouble(d));
            }
            case Numbers::Decimal: return p_.decimal_cls(nb::str(text.data(), text.size()));
            case Numbers::String: return nb::str(text.data(), text.size());
            case Numbers::Fraction: {
                auto [n, d] = decimal_to_rational(text, p_.max_exponent);
                return p_.fraction_cls(pyint_from_decimal(n), pyint_from_decimal(d));
            }
            case Numbers::Expr: {
                auto [n, d] = decimal_to_rational(text, p_.max_exponent);
                return nb::cast(expr_rational(n, d));
            }
        }
        return nb::none();
    }

    nb::object rational(std::string_view text) {
        size_t slash = text.find('/');
        std::string n(text.substr(0, slash)), d(text.substr(slash + 1));
        if (p_.numbers == Numbers::Expr) return nb::cast(expr_rational(n, d));
        if (p_.numbers == Numbers::String) return nb::str(text.data(), text.size());
        return p_.fraction_cls(pyint_from_decimal(n), pyint_from_decimal(d));  // exact data stays exact
    }

    nb::object key(size_t i) {
        const Item& it = t_.items[i];
        if (it.kind == DKind::String && it.len <= 64) {
            std::string_view s = t_.text(it);
            auto hit = keys_.find(s);
            if (hit != keys_.end()) return hit->second;
            nb::object k = nb::steal(PyUnicode_FromStringAndSize(s.data(), (Py_ssize_t)s.size()));
            if (keys_.size() < 20000) keys_.emplace(s, k);
            return k;
        }
        return value(i);
    }

    nb::object object(size_t i) {
        const Item& it = t_.items[i];
        size_t j = i + 1;
        if (p_.pairs) {
            nb::object out = nb::steal(PyList_New((Py_ssize_t)it.a));
            for (uint64_t k = 0; k < it.a; ++k) {
                nb::object kk = key(j);
                j = t_.next(j);
                nb::object vv = value(j);
                j = t_.next(j);
                PyList_SET_ITEM(out.ptr(), (Py_ssize_t)k, PyTuple_Pack(2, kk.ptr(), vv.ptr()));
            }
            return out;
        }
        nb::object out = nb::steal(PyDict_New());
        for (uint64_t k = 0; k < it.a; ++k) {
            nb::object kk = key(j);
            size_t key_at = j;
            j = t_.next(j);
            if (PyObject_Hash(kk.ptr()) == -1) {
                PyErr_Clear();
                throw type_error("a map key is not hashable (a list or map); read with \"Objects\" -> \"Pairs\"");
            }
            if (p_.duplicates != 0) {
                int has = PyDict_Contains(out.ptr(), kk.ptr());
                if (has < 0) throw nb::python_error();
                if (has) {
                    if (p_.duplicates == 2)
                        throw DataError("DataParseError", "E_IO_PARSE",
                                        "duplicate key " + std::string(nb::repr(kk).c_str()).substr(0, 80) +
                                            " (\"Duplicates\" -> \"Error\"; I-JSON forbids duplicates)",
                                        (int64_t)t_.items[key_at].off);
                    j = t_.next(j);  // first wins: skip this value
                    continue;
                }
            }
            nb::object vv = value(j);
            j = t_.next(j);
            if (PyDict_SetItem(out.ptr(), kk.ptr(), vv.ptr()) != 0) throw nb::python_error();
        }
        return out;
    }

    // the shape of a rectangular numeric array at i, or empty when it is not one; all_int: every leaf an Int
    bool numeric_shape(size_t i, std::vector<size_t>& shape, size_t depth, bool& all_int) {
        const Item& it = t_.items[i];
        if (it.kind != DKind::Array) return false;
        if (depth == shape.size()) shape.push_back((size_t)it.a);
        else if (shape[depth] != it.a) return false;
        if (it.a == 0) return false;  // empty rows: keep lists
        size_t j = i + 1;
        bool leaves = t_.items[j].kind != DKind::Array;
        if (leaves && depth + 1 != shape.size()) return false;
        for (uint64_t k = 0; k < it.a; ++k) {
            const Item& c = t_.items[j];
            if (leaves) {
                if (c.kind == DKind::Int) {}
                else if (c.kind == DKind::Float || (c.kind == DKind::Number && p_.numbers == Numbers::Float)) all_int = false;
                else return false;
                ++j;
            } else {
                if (!numeric_shape(j, shape, depth + 1, all_int)) return false;
                j = t_.next(j);
            }
        }
        return true;
    }

    void fill(size_t i, char*& out, bool all_int) {
        const Item& it = t_.items[i];
        size_t j = i + 1;
        for (uint64_t k = 0; k < it.a; ++k) {
            const Item& c = t_.items[j];
            if (c.kind == DKind::Array) { fill(j, out, all_int); j = t_.next(j); continue; }
            if (all_int) {
                int64_t v = (int64_t)c.a;
                std::memcpy(out, &v, 8);
            } else {
                double d;
                if (c.kind == DKind::Int) d = (double)(int64_t)c.a;
                else if (c.kind == DKind::Float) std::memcpy(&d, &c.a, 8);
                else {
                    std::string_view tx = t_.text(c);
                    auto r = fast_float::from_chars(tx.data(), tx.data() + tx.size(), d);
                    if (r.ec != std::errc()) d = nb::cast<double>(decimal_number(tx));  // out of range: policy
                }
                std::memcpy(out, &d, 8);
            }
            out += 8;
            ++j;
        }
    }

    nb::object array(size_t i) {
        const Item& it = t_.items[i];
        if (p_.numpy && it.a > 0) {
            std::vector<size_t> shape;
            bool all_int = true;
            if (numeric_shape(i, shape, 0, all_int)) {
                size_t n = 1;
                for (size_t s : shape) n *= s;
                nb::object buf = nb::steal(PyByteArray_FromStringAndSize(nullptr, (Py_ssize_t)(n * 8)));
                char* out = PyByteArray_AsString(buf.ptr());
                fill(i, out, all_int);
                nb::list sh;
                for (size_t s : shape) sh.append(s);
                nb::object arr = p_.numpy_mod.attr("frombuffer")(buf, nb::arg("dtype") = all_int ? "int64" : "float64");
                return arr.attr("reshape")(nb::tuple(sh));
            }
        }
        nb::object out = nb::steal(PyList_New((Py_ssize_t)it.a));
        size_t j = i + 1;
        for (uint64_t k = 0; k < it.a; ++k) {
            nb::object v = value(j);
            PyList_SET_ITEM(out.ptr(), (Py_ssize_t)k, v.release().ptr());
            j = t_.next(j);
        }
        return out;
    }

    const Tape& t_;
    const ReadPolicy& p_;
    std::unordered_map<std::string_view, nb::object> keys_;
};

ReadPolicy read_policy(const nb::dict& o) {
    ReadPolicy p;
    auto str = [&](const char* k, const char* d) {
        return o.contains(k) ? nb::cast<std::string>(o[k]) : std::string(d);
    };
    std::string n = str("numbers", "float");
    p.numbers = n == "float" ? Numbers::Float : n == "decimal" ? Numbers::Decimal : n == "fraction" ? Numbers::Fraction
              : n == "expr" ? Numbers::Expr : n == "string" ? Numbers::String
              : throw DataError("DataFormatError", "E_IO_FORMAT", "unknown numbers policy " + n);
    p.pairs = str("objects", "dict") == "pairs";
    std::string d = str("duplicates", "last");
    p.duplicates = d == "last" ? 0 : d == "first" ? 1 : 2;
    p.numpy = str("arrays", "list") == "numpy";
    p.overflow_inf = str("overflow", "error") == "inf";
    if (o.contains("max_exponent")) p.max_exponent = nb::cast<long>(o["max_exponent"]);
    nb::object m = nb::module_::import_("wolfsymb.dataio._values");
    p.tagged_cls = m.attr("Tagged");
    p.ext_cls = m.attr("Ext");
    p.simple_cls = m.attr("Simple");
    p.decimal_cls = nb::module_::import_("decimal").attr("Decimal");
    p.fraction_cls = nb::module_::import_("fractions").attr("Fraction");
    if (p.numpy) p.numpy_mod = nb::module_::import_("numpy");
    return p;
}

ReadLimits read_limits(const nb::dict& o) {
    ReadLimits l;
    if (o.contains("max_depth")) l.max_depth = nb::cast<size_t>(o["max_depth"]);
    if (o.contains("max_elements")) l.max_elements = nb::cast<size_t>(o["max_elements"]);
    return l;
}

nb::object parse(nb::handle data, const std::string& format, const nb::dict& opts) {
    try {
        Input in(data);
        ReadPolicy pol = read_policy(opts);
        ReadLimits lim = read_limits(opts);
        bool sequence = opts.contains("sequence") && nb::cast<bool>(opts["sequence"]);
        if (format == "jsonl") {
            JsonReadOptions jo{lim, opts.contains("lenient") && nb::cast<bool>(opts["lenient"])};
            int threads = opts.contains("threads") ? nb::cast<int>(opts["threads"]) : 1;
            std::vector<Tape> blocks;
            {
                nb::gil_scoped_release release;
                blocks = parse_json_lines(in.data, jo, threads);
            }
            size_t n = 0;
            for (auto& b : blocks) n += b.items[0].a;
            nb::object out = nb::steal(PyList_New((Py_ssize_t)n));
            size_t k = 0;
            for (auto& b : blocks) {
                ToPython conv(b, pol);
                size_t j = 1;
                for (uint64_t r = 0; r < b.items[0].a; ++r) {
                    PyList_SET_ITEM(out.ptr(), (Py_ssize_t)k++, conv.value(j).release().ptr());
                    j = b.next(j);
                }
            }
            return out;
        }
        Tape t;
        JsonReadOptions jo{lim, opts.contains("lenient") && nb::cast<bool>(opts["lenient"])};
        {
            nb::gil_scoped_release release;  // no Python access below
            if (format == "json") {
                t = parse_json(in.data, jo);
            } else if (format == "cbor") {
                t = parse_cbor(in.data, lim, sequence);
            } else if (format == "msgpack") {
                t = parse_msgpack(in.data, lim, sequence);
            } else {
                throw DataError("DataFormatError", "E_IO_FORMAT", "no native reader for " + format);
            }
        }
        if (t.items.empty()) return nb::none();
        if (opts.contains("validate") && nb::cast<bool>(opts["validate"])) return nb::int_(t.items.size());
        ToPython conv(t, pol);
        return conv.value(0);
    } catch (const DataError& e) {
        raise_data_error(e);
    }
}

// ---------------------------------------------------------------- Python -> writer

struct WritePolicy {
    std::string format;
    int rationals = 0;      // 0 exact (tag / terminating decimal), 1 string, 2 real
    int nonfinite = 0;      // 0 error, 1 null, 2 literal (JSON NaN/Infinity)
    int bigints = 0;        // 0 native, 1 string
    int bytes = 0;          // JSON: 0 error, 1 base64
    bool sort_keys = false;
    size_t max_depth = 10000;
    nb::object fallback, fraction_cls, decimal_cls, tagged_cls, ext_cls, simple_cls, raw_cls, expr_cls, b64;
};

// p/q as an exact decimal when q = 2^a 5^b; else empty
std::string terminating_decimal(const fmpz_t p, const fmpz_t q) {
    fmpz_t r, f;
    fmpz_init_set(r, q);
    fmpz_init(f);
    ulong a = 0, b = 0;
    while (fmpz_is_even(r)) { fmpz_fdiv_q_2exp(r, r, 1); ++a; }
    while (fmpz_divisible_si(r, 5)) { fmpz_divexact_si(r, r, 5); ++b; }
    std::string out;
    if (fmpz_is_one(r)) {
        ulong k = std::max(a, b);
        fmpz_ui_pow_ui(f, 10, k);
        fmpz_mul(f, f, p);
        fmpz_divexact(f, f, q);  // p 10^k / q, an integer
        bool neg = fmpz_sgn(f) < 0;
        fmpz_abs(f, f);
        char* s = fmpz_get_str(nullptr, 10, f);
        std::string digits(s);
        flint_free(s);
        if (digits.size() <= k) digits.insert(0, k - digits.size() + 1, '0');
        out = (neg ? "-" : "") + digits.substr(0, digits.size() - k);
        if (k) out += "." + digits.substr(digits.size() - k);
    }
    fmpz_clear(r);
    fmpz_clear(f);
    return out;
}

class FromPython {
public:
    FromPython(Emitter& em, const WritePolicy& p) : em_(em), p_(p) {}

    void value(nb::handle v, size_t depth) {
        if (depth > p_.max_depth)
            throw limit_error("value nested deeper than " + std::to_string(p_.max_depth) + " (\"MaxDepth\"; a cycle?)");
        PyObject* o = v.ptr();
        if (o == Py_None) { em_.null(); return; }
        if (PyBool_Check(o)) { em_.boolean(o == Py_True); return; }
        if (PyLong_CheckExact(o)) { integer(o); return; }
        if (PyFloat_CheckExact(o)) { real(PyFloat_AS_DOUBLE(o)); return; }
        if (PyUnicode_CheckExact(o)) { text(o); return; }
        if (PyList_CheckExact(o) || PyTuple_CheckExact(o)) {
            nb::object seq = nb::borrow(o);
            Py_ssize_t n = PySequence_Fast_GET_SIZE(o);
            em_.begin_array((size_t)n);
            for (Py_ssize_t k = 0; k < n; ++k) value(PySequence_Fast_GET_ITEM(o, k), depth + 1);
            em_.end_array();
            return;
        }
        if (PyDict_CheckExact(o)) { dict(o, depth); return; }
        if (PyBytes_Check(o) || PyByteArray_Check(o) || PyMemoryView_Check(o)) { binary(o); return; }
        if (nb::isinstance(v, p_.raw_cls)) {  // RawNumber: exact decimal text
            Py_ssize_t n;
            const char* c = PyUnicode_AsUTF8AndSize(o, &n);
            em_.decimal(std::string_view(c, (size_t)n));
            return;
        }
        if (nb::isinstance(v, p_.fraction_cls)) {
            fraction(v.attr("numerator").ptr(), v.attr("denominator").ptr());
            return;
        }
        if (nb::isinstance(v, p_.expr_cls)) {
            const Expr& e = nb::cast<const Expr&>(v);
            if (is_number(e) && num_of(e).is_real()) {
                const Num& x = num_of(e);
                exact(fmpq_numref(x.re()), fmpq_denref(x.re()));
                return;
            }
        }
        if (nb::isinstance(v, p_.decimal_cls)) {
            if (!nb::cast<bool>(v.attr("is_finite")())) { real(nb::cast<double>(nb::float_(v))); return; }
            std::string s = nb::cast<std::string>(nb::str(v));
            if (p_.format == "msgpack") real(std::strtod(s.c_str(), nullptr));
            else em_.decimal(s);
            return;
        }
        if (nb::isinstance(v, p_.tagged_cls)) {
            em_.tag(nb::cast<uint64_t>(v.attr("tag")));
            value(v.attr("value"), depth + 1);
            return;
        }
        if (nb::isinstance(v, p_.simple_cls)) {
            em_.simple((uint8_t)nb::cast<int>(v.attr("value")));
            return;
        }
        if (nb::isinstance(v, p_.ext_cls)) {
            nb::bytes b = nb::cast<nb::bytes>(v.attr("data"));
            em_.ext((int8_t)nb::cast<int>(v.attr("type")), std::string_view(b.c_str(), b.size()));
            return;
        }
        if (PyLong_Check(o)) { integer(o); return; }          // int subclasses (IntEnum, ...)
        if (PyFloat_Check(o)) { real(PyFloat_AsDouble(o)); return; }
        if (PyUnicode_Check(o)) { text(o); return; }
        // everything else: the Python fallback returns an equivalent plain value
        nb::object r = p_.fallback(v, p_.format);
        if (r.ptr() == o) throw type_error(std::string("cannot write a ") + Py_TYPE(o)->tp_name + " as " + p_.format);
        value(r, depth + 1);
    }

private:
    void integer(PyObject* o) {
        int overflow = 0;
        long long x = PyLong_AsLongLongAndOverflow(o, &overflow);
        if (!overflow) {
            if (x == -1 && PyErr_Occurred()) throw nb::python_error();
            em_.int64(x);
            return;
        }
        std::string d = pyint_to_decimal(o);
        if (p_.bigints == 1 && p_.format != "cbor") em_.string(d);
        else em_.bigint(d);
    }
    void real(double d) {
        if (!std::isfinite(d)) {
            if (p_.nonfinite == 1) { em_.null(); return; }
            if (p_.nonfinite == 0 && p_.format == "json")
                throw type_error("JSON has no NaN or Infinity; use \"NonFinite\" -> \"Null\" or \"Literal\"");
        }
        em_.float64(d);
    }
    void text(PyObject* o) {
        Py_ssize_t n;
        const char* c = PyUnicode_AsUTF8AndSize(o, &n);
        if (!c) {
            PyErr_Clear();
            throw type_error("a string with lone surrogates cannot be written as UTF-8");
        }
        em_.string(std::string_view(c, (size_t)n));
    }
    void binary(PyObject* o) {
        Py_buffer b;
        if (PyObject_GetBuffer(o, &b, PyBUF_SIMPLE) != 0) throw nb::python_error();
        std::string data((const char*)b.buf, (size_t)b.len);
        PyBuffer_Release(&b);
        if (p_.format == "json") {
            if (p_.bytes != 1) throw type_error("JSON has no byte strings; use \"Bytes\" -> \"Base64\"");
            nb::object enc = p_.b64(nb::bytes(data.data(), data.size()));
            em_.string(nb::cast<std::string>(enc.attr("decode")("ascii")));
            return;
        }
        em_.bytes(data);
    }
    void dict(PyObject* o, size_t depth) {
        Py_ssize_t n = PyDict_Size(o);
        std::vector<std::pair<PyObject*, PyObject*>> items;
        items.reserve((size_t)n);
        PyObject *k, *val;
        Py_ssize_t pos = 0;
        while (PyDict_Next(o, &pos, &k, &val)) items.emplace_back(k, val);
        if (p_.sort_keys) {
            std::vector<std::pair<std::string, size_t>> keys;
            for (size_t i = 0; i < items.size(); ++i) {
                nb::object s = nb::str(nb::handle(items[i].first));
                keys.emplace_back(nb::cast<std::string>(s), i);
            }
            std::sort(keys.begin(), keys.end());
            std::vector<std::pair<PyObject*, PyObject*>> sorted;
            for (auto& [_, i] : keys) sorted.push_back(items[i]);
            items.swap(sorted);
        }
        em_.begin_object(items.size());
        for (auto& [kk, vv] : items) {
            if (p_.format == "json" && !PyUnicode_Check(kk)) {
                // as Python's json module: numbers, booleans and None become their text
                if (PyBool_Check(kk)) em_.string(kk == Py_True ? "true" : "false");
                else if (kk == Py_None) em_.string("null");
                else if (PyLong_Check(kk)) em_.string(pyint_to_decimal(kk));
                else if (PyFloat_Check(kk)) em_.string(format_double(PyFloat_AsDouble(kk)));
                else {
                    nb::object r = p_.fallback(nb::handle(kk), nb::str("json-key"));
                    if (!PyUnicode_Check(r.ptr())) throw type_error("JSON object keys must be strings");
                    text(r.ptr());
                }
            } else {
                value(kk, depth + 1);
            }
            value(vv, depth + 1);
        }
        em_.end_object();
    }
    void fraction(PyObject* num, PyObject* den) {
        fmpz_t p, q;
        fmpz_init(p);
        fmpz_init(q);
        fmpz_set_pylong(p, num);
        fmpz_set_pylong(q, den);
        exact(p, q);
        fmpz_clear(p);
        fmpz_clear(q);
    }
    void exact(const fmpz_t p, const fmpz_t q) {
        auto dec = [](const fmpz_t z) {
            char* s = fmpz_get_str(nullptr, 10, z);
            std::string r(s);
            flint_free(s);
            return r;
        };
        if (fmpz_is_one(q)) {
            if (fmpz_fits_si(p)) em_.int64(fmpz_get_si(p));
            else if (p_.bigints == 1 && p_.format != "cbor") em_.string(dec(p));
            else em_.bigint(dec(p));
            return;
        }
        if (p_.rationals == 1) { em_.string(dec(p) + "/" + dec(q)); return; }
        if (p_.rationals == 2) {
            fmpq_t r;
            fmpq_init(r);
            fmpq_set_fmpz_frac(r, p, q);
            double d = fmpq_get_d(r);
            fmpq_clear(r);
            em_.float64(d);
            return;
        }
        if (p_.format == "cbor") { em_.rational(dec(p), dec(q)); return; }
        std::string t = terminating_decimal(p, q);
        if (!t.empty() && p_.format == "json") { em_.decimal(t); return; }
        throw type_error("the exact rational " + dec(p) + "/" + dec(q) + " has no exact " +
                         (p_.format == "json" ? "JSON number" : p_.format + " form") +
                         "; choose \"Rationals\" -> \"Real\" (nearest double) or \"String\" (\"p/q\")");
    }

    Emitter& em_;
    const WritePolicy& p_;
};

nb::bytes dump(nb::handle value, const std::string& format, const nb::dict& o, nb::object fallback) {
    try {
        WritePolicy p;
        p.format = format;
        auto str = [&](const char* k, const char* d) {
            return o.contains(k) ? nb::cast<std::string>(o[k]) : std::string(d);
        };
        std::string r = str("rationals", "exact"), nf = str("nonfinite", "error");
        p.rationals = r == "string" ? 1 : r == "real" ? 2 : 0;
        p.nonfinite = nf == "null" ? 1 : nf == "literal" ? 2 : 0;
        p.bigints = str("bigints", "native") == "string" ? 1 : 0;
        p.bytes = str("bytes", "error") == "base64" ? 1 : 0;
        p.sort_keys = o.contains("sort_keys") && nb::cast<bool>(o["sort_keys"]);
        if (o.contains("max_depth")) p.max_depth = nb::cast<size_t>(o["max_depth"]);
        p.fallback = fallback;
        nb::object m = nb::module_::import_("wolfsymb.dataio._values");
        p.tagged_cls = m.attr("Tagged");
        p.ext_cls = m.attr("Ext");
        p.simple_cls = m.attr("Simple");
        p.raw_cls = m.attr("RawNumber");
        p.decimal_cls = nb::module_::import_("decimal").attr("Decimal");
        p.fraction_cls = nb::module_::import_("fractions").attr("Fraction");
        p.expr_cls = nb::module_::import_("wolfsymb._core").attr("Expr");
        p.b64 = nb::module_::import_("base64").attr("b64encode");
        std::unique_ptr<Emitter> em;
        if (format == "json" || format == "jsonl") {
            JsonWriteOptions jo;
            jo.indent = o.contains("indent") && !o["indent"].is_none() ? nb::cast<int>(o["indent"]) : -1;
            jo.ensure_ascii = o.contains("ensure_ascii") && nb::cast<bool>(o["ensure_ascii"]);
            jo.allow_nonfinite = p.nonfinite == 2;
            if (format == "jsonl") {  // one compact record per line
                p.format = "json";
                jo.indent = -1;
                std::string out;
                for (nb::handle rec : nb::iter(value)) {
                    auto e = json_writer(jo);
                    FromPython w(*e, p);
                    w.value(rec, 0);
                    out += e->take();
                    out += '\n';
                }
                return nb::bytes(out.data(), out.size());
            }
            em = json_writer(jo);
        } else if (format == "cbor") {
            em = cbor_writer();
        } else if (format == "msgpack") {
            em = msgpack_writer();
        } else {
            throw DataError("DataFormatError", "E_IO_FORMAT", "no native writer for " + format);
        }
        FromPython w(*em, p);
        w.value(value, 0);
        std::string out = em->take();
        return nb::bytes(out.data(), out.size());
    } catch (const DataError& e) {
        raise_data_error(e);
    }
}

}  // namespace

void bind_dataio(nb::module_& m) {
    m.def("data_parse", &parse, nb::arg("data"), nb::arg("format"), nb::arg("options"),
          "Decode JSON ('json'), JSON Lines ('jsonl'), CBOR ('cbor') or MessagePack ('msgpack') under the given "
          "policies (see wolfsymb.dataio).");
    m.def("data_dump", &dump, nb::arg("value").none(), nb::arg("format"), nb::arg("options"), nb::arg("fallback"),
          "Encode a Python value as JSON, JSON Lines, CBOR or MessagePack bytes (see wolfsymb.dataio).");
}
