// CBOR (RFC 8949) for data, with the number tags that keep values exact, and MessagePack. See data.hpp.
// (cpp/io/cbor.cpp is the separate, schema-versioned serialisation of expressions.)
#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstring>

#include <flint/fmpq.h>
#include <flint/fmpz.h>

#include "io/data.hpp"
#include "third_party/fast_float.h"

namespace wolfsymb::dataio {

namespace {

struct Z {  // RAII fmpz
    fmpz_t v;
    Z() { fmpz_init(v); }
    ~Z() { fmpz_clear(v); }
    Z(const Z&) = delete;
    std::string dec() const {
        char* s = fmpz_get_str(nullptr, 10, v);
        std::string r(s);
        flint_free(s);
        return r;
    }
};

void fmpz_from_be_bytes(fmpz_t z, std::string_view b) {
    static const char* hexd = "0123456789abcdef";
    if (b.empty()) { fmpz_zero(z); return; }
    std::string h;
    h.reserve(b.size() * 2);
    for (unsigned char c : b) { h += hexd[c >> 4]; h += hexd[c & 15]; }
    fmpz_set_str(z, h.c_str(), 16);
}

std::string fmpz_to_be_bytes(const fmpz_t z) {  // z >= 0
    char* s = fmpz_get_str(nullptr, 16, z);
    std::string h(s);
    flint_free(s);
    if (h.size() % 2) h.insert(h.begin(), '0');
    std::string out(h.size() / 2, '\0');
    auto val = [](char c) { return c <= '9' ? c - '0' : c - 'a' + 10; };
    for (size_t i = 0; i < out.size(); ++i) out[i] = (char)(val(h[2 * i]) * 16 + val(h[2 * i + 1]));
    return out;
}

double half_to_double(uint16_t h) {
    int e = (h >> 10) & 0x1F, m = h & 0x3FF;
    double v = e == 0 ? std::ldexp(m, -24) : e == 31 ? (m ? NAN : INFINITY) : std::ldexp(m + 1024, e - 25);
    return (h & 0x8000) ? -v : v;
}

// ---------------------------------------------------------------- CBOR decoder

class CborReader {
public:
    CborReader(std::string_view in, Tape& t, const ReadLimits& lim) : s_(in), t_(t), lim_(lim) {}

    void item(size_t depth) {
        if (depth > lim_.max_depth)
            throw limit_error("CBOR nesting deeper than " + std::to_string(lim_.max_depth) + " (\"MaxDepth\")",
                              (int64_t)p_);
        size_t at = p_;
        uint8_t ib = byte();
        int major = ib >> 5, info = ib & 31;
        if (major == 7) { simple(info, at); return; }
        bool indefinite = info == 31;
        if (indefinite && (major == 0 || major == 1 || major == 6)) fail(at, "indefinite length on an integer or tag");
        uint64_t arg = indefinite ? 0 : argument(info, at);
        switch (major) {
            case 0:
                if (arg <= (uint64_t)INT64_MAX) { push(Kind::Int).a = arg; }
                else big_text(std::to_string(arg));
                return;
            case 1:
                if (arg <= (uint64_t)INT64_MAX) { push(Kind::Int).a = (uint64_t)(-(int64_t)arg - 1); }
                else { Z z; fmpz_set_ui(z.v, arg); fmpz_add_ui(z.v, z.v, 1); fmpz_neg(z.v, z.v); big_text(z.dec()); }
                return;
            case 2: case 3: {
                Item& it = push(major == 2 ? Kind::Bytes : Kind::String);
                size_t idx = index_of(it);
                if (indefinite) {
                    std::string data = chunks(major, at);
                    if (major == 3 && !valid_utf8(data)) fail(at, "invalid UTF-8 in a text string");
                    put_text(t_.items[idx], data);
                    return;
                }
                size_t start = p_;
                std::string_view data = take(arg, at);
                if (major == 3) {
                    bool ascii = true;
                    for (unsigned char c : data) if (c >= 0x80) { ascii = false; break; }
                    if (!ascii && !valid_utf8(data)) fail(at, "invalid UTF-8 in a text string");
                }
                t_.items[idx].off = start;  // in the input: no copy
                t_.items[idx].len = data.size();
                return;
            }
            case 4: case 5: {
                size_t idx = index_of(push(major == 4 ? Kind::Array : Kind::Object));
                uint64_t n = 0;
                if (indefinite) {
                    for (;;) {
                        if (peek() == 0xFF) { ++p_; break; }
                        item(depth + 1);
                        if (major == 5) item(depth + 1);
                        ++n;
                    }
                } else {
                    if (arg > s_.size()) fail(at, "container length beyond the input");
                    for (uint64_t k = 0; k < arg; ++k) {
                        item(depth + 1);
                        if (major == 5) item(depth + 1);
                    }
                    n = arg;
                }
                t_.items[idx].a = n;
                t_.items[idx].end = t_.items.size();
                return;
            }
            case 6: tagged(arg, at, depth); return;
        }
    }

    size_t pos() const { return p_; }
    bool done() const { return p_ >= s_.size(); }
    [[noreturn]] void fail(size_t at, const std::string& what) const {
        throw parse_error("CBOR", s_, at, what, false);
    }

private:
    uint8_t byte() {
        if (p_ >= s_.size()) fail(p_, "unexpected end of input");
        return (uint8_t)s_[p_++];
    }
    uint8_t peek() const {
        if (p_ >= s_.size()) fail(p_, "unexpected end of input (missing break)");
        return (uint8_t)s_[p_];
    }
    std::string_view take(uint64_t n, size_t at) {
        if (n > s_.size() - p_) fail(at, "string length beyond the input");
        std::string_view r = s_.substr(p_, (size_t)n);
        p_ += (size_t)n;
        return r;
    }
    uint64_t argument(int info, size_t at) {
        if (info < 24) return (uint64_t)info;
        int n = info == 24 ? 1 : info == 25 ? 2 : info == 26 ? 4 : info == 27 ? 8 : 0;
        if (!n) fail(at, "reserved additional information " + std::to_string(info));
        uint64_t v = 0;
        for (int k = 0; k < n; ++k) v = (v << 8) | byte();
        return v;
    }
    std::string chunks(int major, size_t at) {
        std::string out;
        for (;;) {
            uint8_t b = (uint8_t)s_[p_ < s_.size() ? p_ : (fail(p_, "unexpected end of input"), 0)];
            if (b == 0xFF) { ++p_; return out; }
            size_t cat = p_;
            uint8_t ib = byte();
            if ((ib >> 5) != major || (ib & 31) == 31) fail(cat, "invalid chunk in an indefinite-length string");
            out.append(take(argument(ib & 31, cat), cat));
        }
        (void)at;
    }
    Item& push(Kind k) {
        if (lim_.max_elements && t_.items.size() >= lim_.max_elements)
            throw limit_error("more than " + std::to_string(lim_.max_elements) + " values (\"MaxElements\")",
                              (int64_t)p_);
        t_.items.push_back(Item{k});
        return t_.items.back();
    }
    size_t index_of(const Item& it) const { return (size_t)(&it - t_.items.data()); }
    void put_text(Item& it, std::string_view data) {
        it.in_arena = true;
        it.off = t_.arena.size();
        it.len = data.size();
        t_.arena.append(data);
    }
    void big_text(const std::string& dec) {
        Item& it = push(Kind::BigInt);
        put_text(it, dec);
    }
    void number_text(Kind k, const std::string& text) {
        Item& it = push(k);
        put_text(it, text);
    }
    void simple(int info, size_t at) {
        switch (info) {
            case 20: push(Kind::False); return;
            case 21: push(Kind::True); return;
            case 22: push(Kind::Null); return;
            case 23: push(Kind::Simple).a = 23; return;
            case 24: { uint8_t v = byte(); if (v < 32) fail(at, "simple values below 32 take one byte (RFC 8949)"); push(Kind::Simple).a = v; return; }
            case 25: { uint16_t h = (uint16_t)((byte() << 8) | byte()); flt(half_to_double(h)); return; }
            case 26: {
                uint32_t b = 0;
                for (int k = 0; k < 4; ++k) b = (b << 8) | byte();
                float f;
                std::memcpy(&f, &b, 4);
                flt((double)f);
                return;
            }
            case 27: {
                uint64_t b = 0;
                for (int k = 0; k < 8; ++k) b = (b << 8) | byte();
                double d;
                std::memcpy(&d, &b, 8);
                flt(d);
                return;
            }
            case 31: fail(at, "unexpected break");
            default:
                if (info < 20) { push(Kind::Simple).a = (uint64_t)info; return; }  // unassigned simple values
                fail(at, "reserved simple value");
        }
    }
    void flt(double d) {
        Item& it = push(Kind::Float);
        std::memcpy(&it.a, &d, 8);
    }

    // an integer item at index i (Int or BigInt) as an fmpz
    void int_of(size_t i, fmpz_t z, size_t at) const {
        const Item& it = t_.items[i];
        if (it.kind == Kind::Int) fmpz_set_si(z, (slong)(int64_t)it.a);
        else if (it.kind == Kind::BigInt) fmpz_set_str(z, std::string(t_.text(it)).c_str(), 10);
        else fail(at, "an integer was expected inside the tag");
    }

    void tagged(uint64_t tag, size_t at, size_t depth) {
        if (tag == 55799) { item(depth + 1); return; }  // self-describe
        if (tag == 2 || tag == 3) {
            size_t i0 = t_.items.size();
            item(depth + 1);
            if (t_.items[i0].kind != Kind::Bytes) fail(at, "a bignum tag needs a byte string");
            Z z;
            fmpz_from_be_bytes(z.v, t_.text(t_.items[i0]));
            if (tag == 3) { fmpz_add_ui(z.v, z.v, 1); fmpz_neg(z.v, z.v); }
            t_.items.resize(i0);
            if (fmpz_fits_si(z.v)) push(Kind::Int).a = (uint64_t)(int64_t)fmpz_get_si(z.v);
            else big_text(z.dec());
            return;
        }
        if (tag == 4 || tag == 5 || tag == 30) {
            size_t i0 = t_.items.size();
            item(depth + 1);
            const Item& arr = t_.items[i0];
            if (arr.kind != Kind::Array || arr.a != 2) fail(at, "tag " + std::to_string(tag) + " needs a pair");
            Z first, second;
            int_of(i0 + 1, first.v, at);
            int_of(i0 + 2, second.v, at);
            t_.items.resize(i0);
            if (tag == 4) {  // decimal fraction [exponent, mantissa]
                if (!fmpz_fits_si(first.v) || std::labs(fmpz_get_si(first.v)) > 100000000)
                    throw limit_error("decimal fraction exponent out of range", (int64_t)at);
                number_text(Kind::Number, second.dec() + "e" + first.dec());
                return;
            }
            if (tag == 5) {  // bigfloat [exponent, mantissa] = mantissa * 2^exponent
                if (!fmpz_fits_si(first.v) || std::labs(fmpz_get_si(first.v)) > 1000000)
                    throw limit_error("bigfloat exponent out of range", (int64_t)at);
                long e = fmpz_get_si(first.v);
                Z q;
                fmpz_one(q.v);
                if (e >= 0) fmpz_mul_2exp(second.v, second.v, (ulong)e);
                else fmpz_mul_2exp(q.v, q.v, (ulong)-e);
                rational(second.v, q.v);
                return;
            }
            if (fmpz_sgn(second.v) <= 0) fail(at, "a rational (tag 30) needs a positive denominator");
            rational(first.v, second.v);
            return;
        }
        if (tag >= 64 && tag <= 87) { typed_array(tag, at, depth); return; }
        size_t idx = index_of(push(Kind::Tag));
        t_.items[idx].a = tag;
        item(depth + 1);
        t_.items[idx].end = t_.items.size();
    }

    void rational(const fmpz_t p, const fmpz_t q) {
        fmpq_t r;
        fmpq_init(r);
        fmpq_set_fmpz_frac(r, p, q);
        if (fmpz_is_one(fmpq_denref(r))) {
            if (fmpz_fits_si(fmpq_numref(r))) push(Kind::Int).a = (uint64_t)(int64_t)fmpz_get_si(fmpq_numref(r));
            else {
                char* s = fmpz_get_str(nullptr, 10, fmpq_numref(r));
                big_text(s);
                flint_free(s);
            }
        } else {
            char* s = fmpq_get_str(nullptr, 10, r);
            number_text(Kind::Rational, s);
            flint_free(s);
        }
        fmpq_clear(r);
    }

    void typed_array(uint64_t tag, size_t at, size_t depth) {
        size_t i0 = t_.items.size();
        item(depth + 1);
        if (t_.items[i0].kind != Kind::Bytes) fail(at, "a typed array needs a byte string");
        std::string data(t_.text(t_.items[i0]));
        t_.items.resize(i0);
        bool flt = (tag >> 4) & 1, sgn = (tag >> 3) & 1, little = (tag >> 2) & 1;
        unsigned ll = tag & 3;
        if (tag == 76) fail(at, "reserved typed-array tag 76");
        size_t w = flt ? (size_t)2 << ll : (size_t)1 << ll;
        if (tag == 68) little = false;  // uint8 clamped
        if (flt && w == 16) fail(at, "128-bit floats are not supported");
        if (data.size() % w) fail(at, "typed array length is not a multiple of its element size");
        size_t n = data.size() / w;
        size_t idx = index_of(push(Kind::Array));
        for (size_t k = 0; k < n; ++k) {
            uint64_t v = 0;
            for (size_t b = 0; b < w; ++b) {
                size_t j = little ? w - 1 - b : b;
                v = (v << 8) | (uint8_t)data[k * w + j];
            }
            if (flt) {
                double d;
                if (w == 2) d = half_to_double((uint16_t)v);
                else if (w == 4) { uint32_t u = (uint32_t)v; float f; std::memcpy(&f, &u, 4); d = f; }
                else std::memcpy(&d, &v, 8);
                Item& it = push(Kind::Float);
                std::memcpy(&it.a, &d, 8);
            } else if (sgn) {
                int64_t sv = w == 8 ? (int64_t)v : (int64_t)(v << (64 - 8 * w)) >> (64 - 8 * w);
                push(Kind::Int).a = (uint64_t)sv;
            } else if (v > (uint64_t)INT64_MAX) {
                big_text(std::to_string(v));
            } else {
                push(Kind::Int).a = v;
            }
        }
        t_.items[idx].a = n;
        t_.items[idx].end = t_.items.size();
    }

    std::string_view s_;
    Tape& t_;
    const ReadLimits& lim_;
    size_t p_ = 0;
};

// ---------------------------------------------------------------- MessagePack decoder

class MsgpackReader {
public:
    MsgpackReader(std::string_view in, Tape& t, const ReadLimits& lim) : s_(in), t_(t), lim_(lim) {}

    void item(size_t depth) {
        if (depth > lim_.max_depth)
            throw limit_error("MessagePack nesting deeper than " + std::to_string(lim_.max_depth) +
                              " (\"MaxDepth\")", (int64_t)p_);
        size_t at = p_;
        uint8_t b = byte();
        if (b <= 0x7F) { push(Kind::Int).a = b; return; }
        if (b >= 0xE0) { push(Kind::Int).a = (uint64_t)(int64_t)(int8_t)b; return; }
        if ((b & 0xF0) == 0x80) { container(Kind::Object, b & 0x0F, depth); return; }
        if ((b & 0xF0) == 0x90) { container(Kind::Array, b & 0x0F, depth); return; }
        if ((b & 0xE0) == 0xA0) { str(b & 0x1F, at); return; }
        switch (b) {
            case 0xC0: push(Kind::Null); return;
            case 0xC2: push(Kind::False); return;
            case 0xC3: push(Kind::True); return;
            case 0xC4: bin(be(1), at); return;
            case 0xC5: bin(be(2), at); return;
            case 0xC6: bin(be(4), at); return;
            case 0xC7: { uint64_t n = be(1); ext(n, at); return; }
            case 0xC8: { uint64_t n = be(2); ext(n, at); return; }
            case 0xC9: { uint64_t n = be(4); ext(n, at); return; }
            case 0xCA: { uint32_t u = (uint32_t)be(4); float f; std::memcpy(&f, &u, 4); flt(f); return; }
            case 0xCB: { uint64_t u = be(8); double d; std::memcpy(&d, &u, 8); flt(d); return; }
            case 0xCC: push(Kind::Int).a = be(1); return;
            case 0xCD: push(Kind::Int).a = be(2); return;
            case 0xCE: push(Kind::Int).a = be(4); return;
            case 0xCF: { uint64_t v = be(8); if (v > (uint64_t)INT64_MAX) { Item& it = push(Kind::BigInt); text(it, std::to_string(v)); } else push(Kind::Int).a = v; return; }
            case 0xD0: push(Kind::Int).a = (uint64_t)(int64_t)(int8_t)be(1); return;
            case 0xD1: push(Kind::Int).a = (uint64_t)(int64_t)(int16_t)be(2); return;
            case 0xD2: push(Kind::Int).a = (uint64_t)(int64_t)(int32_t)be(4); return;
            case 0xD3: push(Kind::Int).a = be(8); return;
            case 0xD4: ext(1, at); return;
            case 0xD5: ext(2, at); return;
            case 0xD6: ext(4, at); return;
            case 0xD7: ext(8, at); return;
            case 0xD8: ext(16, at); return;
            case 0xD9: str(be(1), at); return;
            case 0xDA: str(be(2), at); return;
            case 0xDB: str(be(4), at); return;
            case 0xDC: container(Kind::Array, be(2), depth); return;
            case 0xDD: container(Kind::Array, be(4), depth); return;
            case 0xDE: container(Kind::Object, be(2), depth); return;
            case 0xDF: container(Kind::Object, be(4), depth); return;
            default: fail(at, "the byte 0xC1 is never used");
        }
    }
    bool done() const { return p_ >= s_.size(); }
    size_t pos() const { return p_; }
    [[noreturn]] void fail(size_t at, const std::string& what) const {
        throw parse_error("MessagePack", s_, at, what, false);
    }

private:
    uint8_t byte() {
        if (p_ >= s_.size()) fail(p_, "unexpected end of input");
        return (uint8_t)s_[p_++];
    }
    uint64_t be(int n) {
        uint64_t v = 0;
        for (int k = 0; k < n; ++k) v = (v << 8) | byte();
        return v;
    }
    std::string_view take(uint64_t n, size_t at) {
        if (n > s_.size() - p_) fail(at, "length beyond the input");
        std::string_view r = s_.substr(p_, (size_t)n);
        p_ += (size_t)n;
        return r;
    }
    Item& push(Kind k) {
        if (lim_.max_elements && t_.items.size() >= lim_.max_elements)
            throw limit_error("more than " + std::to_string(lim_.max_elements) + " values (\"MaxElements\")",
                              (int64_t)p_);
        t_.items.push_back(Item{k});
        return t_.items.back();
    }
    void text(Item& it, std::string_view d) {
        it.in_arena = true;
        it.off = t_.arena.size();
        it.len = d.size();
        t_.arena.append(d);
    }
    void flt(double d) {
        Item& it = push(Kind::Float);
        std::memcpy(&it.a, &d, 8);
    }
    void str(uint64_t n, size_t at) {
        size_t start = p_;
        std::string_view d = take(n, at);
        bool ascii = true;
        for (unsigned char c : d) if (c >= 0x80) { ascii = false; break; }
        if (!ascii && !valid_utf8(d)) fail(at, "invalid UTF-8 in a str");
        Item& it = push(Kind::String);
        it.off = start;
        it.len = d.size();
    }
    void bin(uint64_t n, size_t at) {
        size_t start = p_;
        std::string_view d = take(n, at);
        Item& it = push(Kind::Bytes);
        it.off = start;
        it.len = d.size();
    }
    void ext(uint64_t n, size_t at) {
        int8_t type = (int8_t)byte();
        std::string_view d = take(n, at);
        Item& it = push(Kind::Ext);
        it.a = (uint64_t)(int64_t)type;
        text(it, d);
    }
    void container(Kind k, uint64_t n, size_t depth) {
        if (n > s_.size() - p_) fail(p_, "container length beyond the input");
        size_t idx = t_.items.size();
        push(k);
        for (uint64_t i = 0; i < n; ++i) {
            item(depth + 1);
            if (k == Kind::Object) item(depth + 1);
        }
        t_.items[idx].a = n;
        t_.items[idx].end = t_.items.size();
    }

    std::string_view s_;
    Tape& t_;
    const ReadLimits& lim_;
    size_t p_ = 0;
};

template <class Reader>
Tape decode(std::string_view input, const ReadLimits& limits, bool sequence) {
    Tape t;
    t.input = input;
    t.items.reserve(std::min<size_t>(input.size() / 2 + 16, size_t(1) << 26));
    Reader r(input, t, limits);
    if (!sequence) {
        r.item(0);
        if (!r.done()) r.fail(r.pos(), "unexpected bytes after the item (a sequence? use \"Sequence\" -> True)");
        return t;
    }
    t.items.push_back(Item{Kind::Array});
    while (!r.done()) {
        r.item(1);
        t.items[0].a++;
    }
    t.items[0].end = t.items.size();
    return t;
}

// ---------------------------------------------------------------- CBOR writer

class CborWriter : public Emitter {
public:
    void null() override { out_ += (char)0xF6; }
    void boolean(bool v) override { out_ += (char)(v ? 0xF5 : 0xF4); }
    void int64(int64_t v) override {
        if (v >= 0) head(0, (uint64_t)v);
        else head(1, (uint64_t)(-(v + 1)));
    }
    void bigint(std::string_view d) override {
        Z z;
        fmpz_set_str(z.v, std::string(d).c_str(), 10);
        big(z.v);
    }
    void float64(double v) override {
        // preferred serialisation: the shortest of half, single and double that keeps the value
        if (std::isnan(v)) { out_ += (char)0xF9; out_ += (char)0x7E; out_ += (char)0x00; return; }
        float f = (float)v;
        if ((double)f == v) {
            uint16_t h;
            if (to_half(f, h)) { out_ += (char)0xF9; out_ += (char)(h >> 8); out_ += (char)(h & 0xFF); return; }
            uint32_t u;
            std::memcpy(&u, &f, 4);
            out_ += (char)0xFA;
            for (int s = 24; s >= 0; s -= 8) out_ += (char)((u >> s) & 0xFF);
            return;
        }
        uint64_t u;
        std::memcpy(&u, &v, 8);
        out_ += (char)0xFB;
        for (int s = 56; s >= 0; s -= 8) out_ += (char)((u >> s) & 0xFF);
    }
    void decimal(std::string_view t) override {
        // tag 4 [exponent, mantissa], exact
        bool neg = !t.empty() && t[0] == '-';
        std::string digits;
        long frac = 0, exp = 0;
        size_t i = neg ? 1 : 0;
        for (; i < t.size() && t[i] >= '0' && t[i] <= '9'; ++i) digits += t[i];
        if (i < t.size() && t[i] == '.')
            for (++i; i < t.size() && t[i] >= '0' && t[i] <= '9'; ++i) { digits += t[i]; ++frac; }
        if (i < t.size() && (t[i] == 'e' || t[i] == 'E')) {
            auto r = std::from_chars(t.data() + i + 1 + (t[i + 1] == '+'), t.data() + t.size(), exp);
            (void)r;
        }
        if (frac == 0 && exp == 0) { bigint_or_int((neg ? "-" : "") + digits); return; }
        tag(4);
        head(4, 2);
        int64(exp - frac);
        bigint_or_int((neg ? "-" : "") + digits);
    }
    void rational(std::string_view num, std::string_view den) override {
        tag(30);
        head(4, 2);
        bigint_or_int(std::string(num));
        bigint_or_int(std::string(den));
    }
    void string(std::string_view s) override { head(3, s.size()); out_ += s; }
    void bytes(std::string_view s) override { head(2, s.size()); out_ += s; }
    void begin_array(size_t n) override { head(4, n); }
    void end_array() override {}
    void begin_object(size_t n) override { head(5, n); }
    void end_object() override {}
    void tag(uint64_t n) override { head(6, n); }
    void simple(uint8_t v) override {
        if (v >= 20 && v <= 23 && v != 23) throw type_error("simple values 20-22 are false, true and null");
        if (v >= 24 && v < 32) throw type_error("simple values 24-31 are reserved");
        if (v < 24) out_ += (char)(0xE0 | v);
        else { out_ += (char)0xF8; out_ += (char)v; }
    }
    void ext(int8_t, std::string_view) override { throw type_error("CBOR has no MessagePack extensions"); }
    std::string take() override { return std::move(out_); }

private:
    void head(int major, uint64_t v) {
        uint8_t m = (uint8_t)(major << 5);
        if (v < 24) out_ += (char)(m | v);
        else if (v <= 0xFF) { out_ += (char)(m | 24); out_ += (char)v; }
        else if (v <= 0xFFFF) { out_ += (char)(m | 25); out_ += (char)(v >> 8); out_ += (char)(v & 0xFF); }
        else if (v <= 0xFFFFFFFFull) {
            out_ += (char)(m | 26);
            for (int s = 24; s >= 0; s -= 8) out_ += (char)((v >> s) & 0xFF);
        } else {
            out_ += (char)(m | 27);
            for (int s = 56; s >= 0; s -= 8) out_ += (char)((v >> s) & 0xFF);
        }
    }
    void bigint_or_int(const std::string& d) {
        int64_t v;
        auto r = std::from_chars(d.data(), d.data() + d.size(), v);
        if (r.ec == std::errc() && r.ptr == d.data() + d.size()) { int64(v); return; }
        bigint(d);
    }
    void big(const fmpz_t z) {
        if (fmpz_fits_si(z)) { int64(fmpz_get_si(z)); return; }
        Z a;
        if (fmpz_sgn(z) >= 0) {
            if (fmpz_cmp_ui(z, UINT64_MAX) <= 0) { head(0, fmpz_get_ui(z)); return; }
            fmpz_set(a.v, z);
            tag(2);
        } else {
            fmpz_neg(a.v, z);
            fmpz_sub_ui(a.v, a.v, 1);  // -1 - n
            if (fmpz_cmp_ui(a.v, UINT64_MAX) <= 0) { head(1, fmpz_get_ui(a.v)); return; }
            tag(3);
        }
        std::string b = fmpz_to_be_bytes(a.v);
        bytes(b);
    }
    static bool to_half(float f, uint16_t& h) {
        uint32_t u;
        std::memcpy(&u, &f, 4);
        uint32_t sign = (u >> 16) & 0x8000;
        int e = (int)((u >> 23) & 0xFF);
        uint32_t m = u & 0x7FFFFF;
        if (e == 0xFF) { h = (uint16_t)(sign | 0x7C00 | (m ? 0x200 : 0)); return m == 0; }
        if (e == 0 && m == 0) { h = (uint16_t)sign; return true; }
        int he = e - 127 + 15;
        if (he >= 31) return false;
        if (he >= 1) {
            if (m & 0x1FFF) return false;
            h = (uint16_t)(sign | (he << 10) | (m >> 13));
            return true;
        }
        // subnormal half: value = hm * 2^-24 with hm = (m | 2^23) >> (14 - he)
        int shift = 14 - he;
        uint32_t full = m | 0x800000;
        if (shift > 24 || (full & ((1u << shift) - 1))) return false;
        h = (uint16_t)(sign | (full >> shift));
        return true;
    }
    std::string out_;
};

// ---------------------------------------------------------------- MessagePack writer

class MsgpackWriter : public Emitter {
public:
    void null() override { out_ += (char)0xC0; }
    void boolean(bool v) override { out_ += (char)(v ? 0xC3 : 0xC2); }
    void int64(int64_t v) override {
        if (v >= 0) {
            if (v <= 0x7F) out_ += (char)v;
            else if (v <= 0xFF) { out_ += (char)0xCC; be(v, 1); }
            else if (v <= 0xFFFF) { out_ += (char)0xCD; be(v, 2); }
            else if (v <= 0xFFFFFFFFll) { out_ += (char)0xCE; be(v, 4); }
            else { out_ += (char)0xCF; be(v, 8); }
        } else {
            if (v >= -32) out_ += (char)(int8_t)v;
            else if (v >= INT8_MIN) { out_ += (char)0xD0; be((uint64_t)v, 1); }
            else if (v >= INT16_MIN) { out_ += (char)0xD1; be((uint64_t)v, 2); }
            else if (v >= INT32_MIN) { out_ += (char)0xD2; be((uint64_t)v, 4); }
            else { out_ += (char)0xD3; be((uint64_t)v, 8); }
        }
    }
    void bigint(std::string_view d) override {
        uint64_t u;
        auto r = std::from_chars(d.data(), d.data() + d.size(), u);
        if (r.ec == std::errc() && r.ptr == d.data() + d.size()) { out_ += (char)0xCF; be(u, 8); return; }
        throw type_error("MessagePack integers have at most 64 bits (" + std::string(d.substr(0, 40)) +
                         "...); use \"BigIntegers\" -> \"String\"");
    }
    void float64(double v) override {
        uint64_t u;
        std::memcpy(&u, &v, 8);
        out_ += (char)0xCB;
        be(u, 8);
    }
    void decimal(std::string_view t) override {
        double d;
        auto r = fast_float::from_chars(t.data(), t.data() + t.size(), d);
        if (r.ec != std::errc()) throw type_error("number out of machine range for MessagePack: " + std::string(t));
        float64(d);
    }
    void rational(std::string_view, std::string_view) override {
        throw type_error("MessagePack has no exact rationals; use \"Rationals\" -> \"Real\" or \"String\"");
    }
    void string(std::string_view s) override {
        size_t n = s.size();
        if (n <= 31) out_ += (char)(0xA0 | n);
        else if (n <= 0xFF) { out_ += (char)0xD9; be(n, 1); }
        else if (n <= 0xFFFF) { out_ += (char)0xDA; be(n, 2); }
        else { out_ += (char)0xDB; be(n, 4); }
        out_ += s;
    }
    void bytes(std::string_view s) override {
        size_t n = s.size();
        if (n <= 0xFF) { out_ += (char)0xC4; be(n, 1); }
        else if (n <= 0xFFFF) { out_ += (char)0xC5; be(n, 2); }
        else { out_ += (char)0xC6; be(n, 4); }
        out_ += s;
    }
    void begin_array(size_t n) override {
        if (n <= 15) out_ += (char)(0x90 | n);
        else if (n <= 0xFFFF) { out_ += (char)0xDC; be(n, 2); }
        else { out_ += (char)0xDD; be(n, 4); }
    }
    void end_array() override {}
    void begin_object(size_t n) override {
        if (n <= 15) out_ += (char)(0x80 | n);
        else if (n <= 0xFFFF) { out_ += (char)0xDE; be(n, 2); }
        else { out_ += (char)0xDF; be(n, 4); }
    }
    void end_object() override {}
    void tag(uint64_t) override { throw type_error("MessagePack has no tags; use an extension type"); }
    void simple(uint8_t) override { throw type_error("MessagePack has no CBOR simple values"); }
    void ext(int8_t type, std::string_view d) override {
        size_t n = d.size();
        if (n == 1) out_ += (char)0xD4;
        else if (n == 2) out_ += (char)0xD5;
        else if (n == 4) out_ += (char)0xD6;
        else if (n == 8) out_ += (char)0xD7;
        else if (n == 16) out_ += (char)0xD8;
        else if (n <= 0xFF) { out_ += (char)0xC7; be(n, 1); }
        else if (n <= 0xFFFF) { out_ += (char)0xC8; be(n, 2); }
        else { out_ += (char)0xC9; be(n, 4); }
        out_ += (char)type;
        out_ += d;
    }
    std::string take() override { return std::move(out_); }

private:
    void be(uint64_t v, int n) {
        for (int s = 8 * (n - 1); s >= 0; s -= 8) out_ += (char)((v >> s) & 0xFF);
    }
    std::string out_;
};

}  // namespace

Tape parse_cbor(std::string_view input, const ReadLimits& limits, bool sequence) {
    return decode<CborReader>(input, limits, sequence);
}

Tape parse_msgpack(std::string_view input, const ReadLimits& limits, bool sequence) {
    return decode<MsgpackReader>(input, limits, sequence);
}

std::unique_ptr<Emitter> cbor_writer() { return std::make_unique<CborWriter>(); }
std::unique_ptr<Emitter> msgpack_writer() { return std::make_unique<MsgpackWriter>(); }

}  // namespace wolfsymb::dataio
