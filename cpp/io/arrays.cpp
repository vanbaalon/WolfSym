// NPY headers, Matrix Market and WXF (data-io plan IO3): see arrays.hpp.
#include "io/arrays.hpp"

#include <algorithm>
#include <cctype>
#include <charconv>
#include <cmath>
#include <cstring>
#include <functional>
#include <thread>

#include "third_party/fast_float.h"

namespace wolfsymb::dataio {

namespace {

DataError npy_error(const std::string& what) {
    return DataError("DataParseError", "E_IO_PARSE", "NPY: " + what);
}

uint32_t le32(const char* p) {
    uint32_t v;
    std::memcpy(&v, p, 4);   // little-endian hosts (x86-64, arm64)
    return v;
}

// the dict literal of an NPY header
struct Lit {
    std::string_view s;
    size_t i = 0;
    void ws() { while (i < s.size() && (s[i] == ' ' || s[i] == '\t' || s[i] == '\n' || s[i] == '\r')) ++i; }
    bool eat(char c) { ws(); if (i < s.size() && s[i] == c) { ++i; return true; } return false; }
    void need(char c) { if (!eat(c)) throw npy_error(std::string("expected '") + c + "' in the header"); }
    std::string str() {
        ws();
        if (i >= s.size() || (s[i] != '\'' && s[i] != '"')) throw npy_error("expected a quoted string in the header");
        char q = s[i++];
        std::string out;
        while (i < s.size() && s[i] != q) {
            if (s[i] == '\\' && i + 1 < s.size()) ++i;
            out.push_back(s[i++]);
        }
        if (i >= s.size()) throw npy_error("unterminated string in the header");
        ++i;
        return out;
    }
    std::string word() {
        ws();
        size_t a = i;
        while (i < s.size() && std::isalpha((unsigned char)s[i])) ++i;
        return std::string(s.substr(a, i - a));
    }
    uint64_t integer() {
        ws();
        uint64_t v = 0;
        auto r = std::from_chars(s.data() + i, s.data() + s.size(), v);
        if (r.ec != std::errc()) throw npy_error("expected a dimension in the shape");
        i = (size_t)(r.ptr - s.data());
        if (i < s.size() && s[i] == 'L') ++i;   // Python 2 longs
        return v;
    }
};

}  // namespace

NpyHeader parse_npy_header(std::string_view f) {
    NpyHeader h;
    if (f.size() < 10 || std::memcmp(f.data(), "\x93NUMPY", 6) != 0) throw npy_error("not an NPY file (no \\x93NUMPY magic)");
    h.major = (unsigned char)f[6];
    h.minor = (unsigned char)f[7];
    uint64_t hlen, start;
    if (h.major == 1) {
        hlen = (unsigned char)f[8] | ((unsigned)(unsigned char)f[9] << 8);
        start = 10;
    } else if (h.major == 2 || h.major == 3) {
        if (f.size() < 12) throw npy_error("truncated header");
        hlen = le32(f.data() + 8);
        start = 12;
    } else {
        throw npy_error("unsupported format version " + std::to_string(h.major) + "." + std::to_string(h.minor));
    }
    if (start + hlen > f.size()) throw npy_error("truncated header");
    h.data_offset = start + hlen;
    Lit p{f.substr(start, hlen)};
    if (h.major < 3) {
        for (char c : p.s)
            if ((unsigned char)c >= 0x80) throw npy_error("a non-ASCII header needs format version 3.0");
    }
    p.need('{');
    bool seen_d = false, seen_f = false, seen_s = false;
    while (!p.eat('}')) {
        std::string key = p.str();
        p.need(':');
        if (key == "descr") {
            p.ws();
            if (p.i < p.s.size() && p.s[p.i] == '[')
                throw DataError("DataTypeError", "E_IO_TYPE", "NPY: structured dtypes (record arrays) are not supported");
            h.descr = p.str();
            seen_d = true;
        } else if (key == "fortran_order") {
            std::string w = p.word();
            if (w != "True" && w != "False") throw npy_error("fortran_order must be True or False");
            h.fortran = w == "True";
            seen_f = true;
        } else if (key == "shape") {
            p.need('(');
            while (!p.eat(')')) {
                h.shape.push_back(p.integer());
                if (!p.eat(',')) { p.need(')'); break; }
            }
            seen_s = true;
        } else {
            throw npy_error("unknown header key '" + key + "'");
        }
        if (!p.eat(',')) { p.need('}'); break; }
    }
    if (!seen_d || !seen_f || !seen_s) throw npy_error("the header needs descr, fortran_order and shape");
    if (h.descr.find('O') != std::string::npos)
        throw DataError("DataTypeError", "E_IO_TYPE", "NPY: object arrays hold pickled Python objects and are never read");
    return h;
}

std::string npy_header(const std::string& descr, bool fortran, const std::vector<uint64_t>& shape) {
    std::string d = "{'descr': '" + descr + "', 'fortran_order': " + (fortran ? "True" : "False") + ", 'shape': (";
    for (size_t k = 0; k < shape.size(); ++k) {
        d += std::to_string(shape[k]);
        if (shape.size() == 1 || k + 1 < shape.size()) d += ",";
        if (k + 1 < shape.size()) d += " ";
    }
    d += "), }";
    if (!shape.empty()) {   // numpy leaves room for the growth axis to reach 21 digits
        size_t ax = std::to_string(shape[fortran ? shape.size() - 1 : 0]).size();
        d.append(ax < 21 ? 21 - ax : 0, ' ');
    }
    bool ascii = true;
    for (char c : d) ascii = ascii && (unsigned char)c < 0x80;
    auto wrap = [&](int major) {
        size_t prefix = 8 + (major == 1 ? 2 : 4);
        size_t hlen = d.size() + 1;
        size_t pad = 64 - ((prefix + hlen) % 64);
        if (pad == 64) pad = 0;
        size_t total = hlen + pad;
        std::string out = "\x93NUMPY";
        out.push_back((char)major);
        out.push_back(0);
        if (major == 1) {
            out.push_back((char)(total & 0xFF));
            out.push_back((char)((total >> 8) & 0xFF));
        } else {
            for (int b = 0; b < 4; ++b) out.push_back((char)((total >> (8 * b)) & 0xFF));
        }
        out += d;
        out.append(pad, ' ');
        out.push_back('\n');
        return std::make_pair(out, total);
    };
    if (!ascii) return wrap(3).first;
    auto v1 = wrap(1);
    if (v1.second < 65536) return v1.first;
    return wrap(2).first;
}

// ---------------------------------------------------------------- Matrix Market

namespace {

std::string lower(std::string_view s) {
    std::string t(s);
    for (char& c : t) c = (char)std::tolower((unsigned char)c);
    return t;
}

std::vector<std::string_view> split_ws(std::string_view s) {
    std::vector<std::string_view> out;
    size_t i = 0;
    while (i < s.size()) {
        while (i < s.size() && (s[i] == ' ' || s[i] == '\t' || s[i] == '\r')) ++i;
        size_t a = i;
        while (i < s.size() && s[i] != ' ' && s[i] != '\t' && s[i] != '\r') ++i;
        if (i > a) out.push_back(s.substr(a, i - a));
    }
    return out;
}

}  // namespace

MatrixMarket parse_matrix_market(std::string_view in, bool keep_text, const ReadLimits& limits) {
    MatrixMarket m;
    size_t pos = 0, n = in.size();
    auto next_line = [&](std::string_view& line) {
        if (pos >= n) return false;
        size_t e = in.find('\n', pos);
        if (e == std::string_view::npos) e = n;
        line = in.substr(pos, e - pos);
        pos = e + 1;
        return true;
    };
    auto err = [&](const std::string& what, size_t at) { return parse_error("MatrixMarket", in, at, what); };
    std::string_view line;
    if (!next_line(line)) throw err("empty file", 0);
    auto b = split_ws(line);
    if (b.size() < 5 || lower(b[0]) != "%%matrixmarket" || lower(b[1]) != "matrix")
        throw err("expected the banner %%MatrixMarket matrix <format> <field> <symmetry>", 0);
    m.format = lower(b[2]);
    m.field = lower(b[3]);
    m.symmetry = lower(b[4]);
    if (m.field == "double") m.field = "real";
    if (m.format != "coordinate" && m.format != "array") throw err("format must be coordinate or array", 0);
    if (m.field != "real" && m.field != "integer" && m.field != "complex" && m.field != "pattern")
        throw err("field must be real, integer, complex or pattern", 0);
    if (m.symmetry != "general" && m.symmetry != "symmetric" && m.symmetry != "skew-symmetric" && m.symmetry != "hermitian")
        throw err("symmetry must be general, symmetric, skew-symmetric or hermitian", 0);
    if (m.format == "array" && m.field == "pattern") throw err("an array cannot have the pattern field", 0);
    if (m.symmetry == "hermitian" && m.field != "complex") throw err("hermitian needs the complex field", 0);
    // comments, then the size line
    size_t at;
    while (true) {
        at = pos;
        if (!next_line(line)) throw err("missing the size line", pos);
        auto t = split_ws(line);
        if (t.empty()) continue;
        if (t[0][0] == '%') { m.comments.emplace_back(line.substr(std::min(line.size(), line.find('%') + 1))); continue; }
        size_t want = m.format == "coordinate" ? 3 : 2;
        if (t.size() != want) throw err("the size line needs " + std::to_string(want) + " numbers", at);
        auto num = [&](std::string_view s) {
            uint64_t v;
            auto r = std::from_chars(s.data(), s.data() + s.size(), v);
            if (r.ec != std::errc() || r.ptr != s.data() + s.size()) throw err("a size must be a nonnegative integer", at);
            return v;
        };
        m.rows = num(t[0]);
        m.cols = num(t[1]);
        if (m.format == "coordinate") m.entries = num(t[2]);
        else if (m.symmetry == "general") m.entries = m.rows * m.cols;
        else if (m.symmetry == "skew-symmetric") m.entries = m.rows * (m.rows - 1) / 2;
        else m.entries = m.rows * (m.rows + 1) / 2;
        break;
    }
    if (m.symmetry != "general" && m.rows != m.cols) throw err("a " + m.symmetry + " matrix must be square", at);
    if (limits.max_elements && m.entries > limits.max_elements) throw limit_error("MatrixMarket: more entries than max_elements");
    const size_t per = m.field == "pattern" ? 0 : m.field == "complex" ? 2 : 1;
    const bool coord = m.format == "coordinate";
    const bool lower_only = m.symmetry != "general";
    const bool skew = m.symmetry == "skew-symmetric";
    // the entry lines, parsed in parallel blocks (each block ends at a line end)
    struct Part {
        std::vector<int64_t> row, col, ints;
        std::vector<double> re, im;
        std::vector<std::string_view> tre, tim, big;
        std::vector<size_t> big_at;
        size_t err_at = SIZE_MAX;
        std::string err;
    };
    auto parse_part = [&](size_t a, size_t b, Part& P) {
        const char* base = in.data();
        size_t i = a;
        auto fail = [&](size_t at, std::string what) { if (P.err_at == SIZE_MAX) { P.err_at = at; P.err = std::move(what); } };
        while (i < b) {
            size_t ls = i;
            const char* e0 = (const char*)std::memchr(base + i, '\n', b - i);
            size_t le = e0 ? (size_t)(e0 - base) : b;
            i = le + 1;
            const char* p = base + ls;
            const char* e = base + le;
            auto skip = [&]() { while (p < e && (*p == ' ' || *p == '\t' || *p == '\r')) ++p; };
            auto token = [&]() {
                skip();
                const char* t = p;
                while (p < e && *p != ' ' && *p != '\t' && *p != '\r') ++p;
                return std::string_view(t, (size_t)(p - t));
            };
            skip();
            if (p == e || *p == '%') continue;
            if (coord) {
                std::string_view ti = token(), tj = token();
                int64_t r, c;
                auto r1 = std::from_chars(ti.data(), ti.data() + ti.size(), r);
                auto r2 = std::from_chars(tj.data(), tj.data() + tj.size(), c);
                if (r1.ec != std::errc() || r2.ec != std::errc() || r1.ptr != ti.data() + ti.size() ||
                    r2.ptr != tj.data() + tj.size() || r < 1 || c < 1 || (uint64_t)r > m.rows || (uint64_t)c > m.cols) {
                    fail(ls, "an index outside 1.." + std::to_string(m.rows) + " x 1.." + std::to_string(m.cols));
                    return;
                }
                if (lower_only && c > r) { fail(ls, "a " + m.symmetry + " matrix lists the lower triangle only"); return; }
                if (skew && r == c) { fail(ls, "a skew-symmetric matrix has no diagonal entries"); return; }
                P.row.push_back(r - 1);
                P.col.push_back(c - 1);
            }
            if (m.field == "integer") {
                std::string_view t = token();
                int64_t v;
                auto r = std::from_chars(t.data(), t.data() + t.size(), v);
                if (t.empty() || r.ptr != t.data() + t.size()) { fail(ls, "an integer entry is not an integer"); return; }
                if (r.ec != std::errc()) { v = 0; P.big_at.push_back(P.ints.size()); P.big.push_back(t); }
                P.ints.push_back(v);
            } else {
                for (size_t k = 0; k < per; ++k) {
                    std::string_view t = token();
                    double v;
                    auto r = fast_float::from_chars(t.data(), t.data() + t.size(), v);
                    if (t.empty() || r.ec != std::errc() || r.ptr != t.data() + t.size()) { fail(ls, "a value is not a number"); return; }
                    (k ? P.im : P.re).push_back(v);
                    if (keep_text) (k ? P.tim : P.tre).push_back(t);
                }
            }
            if (!token().empty()) { fail(ls, "an entry needs " + std::to_string((coord ? 2 : 0) + per) + " fields"); return; }
        }
    };
    size_t len = n - std::min(pos, n);
    unsigned hw = std::max(1u, std::thread::hardware_concurrency());
    size_t k = len < (size_t(4) << 20) ? 1 : std::min<size_t>(hw, len >> 21);
    std::vector<size_t> cut{std::min(pos, n)};
    for (size_t c = 1; c < k; ++c) {
        size_t at = cut[0] + len * c / k;
        const void* nl = std::memchr(in.data() + at, '\n', n - at);
        cut.push_back(nl ? (size_t)((const char*)nl - in.data()) + 1 : n);
    }
    cut.push_back(n);
    std::vector<Part> parts(cut.size() - 1);
    if (parts.size() == 1) parse_part(cut[0], cut[1], parts[0]);
    else {
        std::vector<std::thread> pool;
        for (size_t c = 0; c < parts.size(); ++c) pool.emplace_back(parse_part, cut[c], cut[c + 1], std::ref(parts[c]));
        for (auto& t : pool) t.join();
    }
    uint64_t got = 0;
    for (auto& P : parts) {
        if (P.err_at != SIZE_MAX) throw err(P.err, P.err_at);
        got += coord ? P.row.size() : (m.field == "integer" ? P.ints.size() : P.re.size());
    }
    if (got != m.entries)
        throw err("the size line gives " + std::to_string(m.entries) + " entries, the file has " + std::to_string(got), n);
    auto append = [](auto& dst, auto& src) { dst.insert(dst.end(), src.begin(), src.end()); };
    for (auto& P : parts) {
        size_t base = m.ints.size();
        append(m.row, P.row); append(m.col, P.col); append(m.ints, P.ints); append(m.re, P.re); append(m.im, P.im);
        append(m.text_re, P.tre); append(m.text_im, P.tim); append(m.bigints, P.big);
        for (size_t at : P.big_at) m.big_at.push_back(base + at);
    }
    if (!coord) {   // array form: column-major positions (lower triangle for symmetric kinds; skew: strictly lower)
        m.row.reserve(m.entries);
        m.col.reserve(m.entries);
        uint64_t ai = skew ? 1 : 0, aj = 0;
        for (uint64_t e = 0; e < m.entries; ++e) {
            m.row.push_back((int64_t)ai);
            m.col.push_back((int64_t)aj);
            if (++ai >= m.rows) { ++aj; ai = !lower_only ? 0 : skew ? aj + 1 : aj; }
        }
    }
    return m;
}

// ---------------------------------------------------------------- WXF

size_t wxf_elem_size(uint8_t c) {
    switch (c) {
        case 0: case 16: return 1;
        case 1: case 17: return 2;
        case 2: case 18: case 34: return 4;
        case 3: case 19: case 35: case 51: return 8;
        case 52: return 16;
        default: return 0;
    }
}

namespace {

struct WxfReader {
    std::string_view in;
    size_t i = 0;
    WxfTree t;
    ReadLimits lim;
    DataError bad(const std::string& what) { return parse_error("WXF", in, i, what, false); }
    uint64_t varint() {
        uint64_t v = 0;
        int shift = 0;
        while (true) {
            if (i >= in.size()) throw bad("truncated varint");
            uint8_t b = (uint8_t)in[i++];
            v |= (uint64_t)(b & 0x7F) << shift;
            if (!(b & 0x80)) return v;
            shift += 7;
            if (shift > 63) throw bad("varint too long");
        }
    }
    std::string_view take(uint64_t n) {
        if (n > in.size() - i) throw bad("truncated data");
        std::string_view s = in.substr(i, n);
        i += n;
        return s;
    }
    template <class T> T fixed() {
        T v;
        std::string_view s = take(sizeof(T));
        std::memcpy(&v, s.data(), sizeof(T));
        return v;
    }
    uint32_t node(size_t depth) {
        if (depth > lim.max_depth) throw limit_error("WXF: nesting deeper than max_depth", (int64_t)i);
        if (lim.max_elements && t.nodes.size() > lim.max_elements) throw limit_error("WXF: more than max_elements values", (int64_t)i);
        if (i >= in.size()) throw bad("truncated expression");
        uint8_t tok = (uint8_t)in[i++];
        uint32_t id = (uint32_t)t.nodes.size();
        t.nodes.push_back(WxfNode{});
        WxfNode nd{};
        switch (tok) {
            case 'f': {
                uint64_t n = varint();
                nd.kind = WxfKind::Function;
                std::vector<uint32_t> kids;
                kids.push_back(node(depth + 1));
                for (uint64_t k = 0; k < n; ++k) kids.push_back(node(depth + 1));
                nd.kids = std::move(kids);
                break;
            }
            case 'C': nd.kind = WxfKind::Integer; nd.i = fixed<int8_t>(); break;
            case 'j': nd.kind = WxfKind::Integer; nd.i = fixed<int16_t>(); break;
            case 'i': nd.kind = WxfKind::Integer; nd.i = fixed<int32_t>(); break;
            case 'L': nd.kind = WxfKind::Integer; nd.i = fixed<int64_t>(); break;
            case 'r': nd.kind = WxfKind::Real; nd.r = fixed<double>(); break;
            case 'I': nd.kind = WxfKind::BigInteger; nd.text = take(varint()); break;
            case 'R': nd.kind = WxfKind::BigReal; nd.text = take(varint()); break;
            case 'S': nd.kind = WxfKind::String; nd.text = take(varint());
                if (!valid_utf8(nd.text)) throw bad("a string is not UTF-8");
                break;
            case 'B': nd.kind = WxfKind::Bytes; nd.text = take(varint()); break;
            case 's': nd.kind = WxfKind::Symbol; nd.text = take(varint()); break;
            case 'A': {
                uint64_t n = varint();
                nd.kind = WxfKind::Association;
                for (uint64_t k = 0; k < n; ++k) {
                    if (i >= in.size()) throw bad("truncated association");
                    uint8_t r = (uint8_t)in[i++];
                    if (r != '-' && r != ':') throw bad("an association entry must be a rule");
                    uint32_t rid = (uint32_t)t.nodes.size();
                    t.nodes.push_back(WxfNode{});
                    WxfNode rn{};
                    rn.kind = r == '-' ? WxfKind::Rule : WxfKind::RuleDelayed;
                    uint32_t key = node(depth + 1);
                    uint32_t val = node(depth + 1);
                    rn.kids = {key, val};
                    t.nodes[rid] = std::move(rn);
                    nd.kids.push_back(rid);
                }
                break;
            }
            case 0xC1: case 0xC2: {
                nd.kind = tok == 0xC1 ? WxfKind::PackedArray : WxfKind::NumericArray;
                nd.elem = (uint8_t)take(1)[0];
                size_t es = wxf_elem_size(nd.elem);
                if (!es) throw bad("unknown array element type " + std::to_string(nd.elem));
                uint64_t rank = varint();
                if (rank == 0 || rank > 64) throw bad("array rank must be 1..64");
                uint64_t count = 1;
                for (uint64_t k = 0; k < rank; ++k) {
                    uint64_t d = varint();
                    nd.dims.push_back(d);
                    if (d && count > UINT64_MAX / d) throw bad("array too large");
                    count *= d;
                }
                if (lim.max_elements && count > lim.max_elements) throw limit_error("WXF: an array larger than max_elements");
                if (count > (in.size() - i) / es) throw bad("truncated array data");
                nd.text = take(count * es);
                break;
            }
            default:
                throw bad("unknown token 0x" + std::to_string(tok));
        }
        t.nodes[id] = std::move(nd);
        return id;
    }
};

}  // namespace

WxfTree parse_wxf(std::string_view in, const ReadLimits& limits) {
    if (in.size() < 2 || in[0] != '8' || (in[1] != ':' && in[1] != 'C'))
        throw parse_error("WXF", in, 0, "not WXF (expected the header 8:)", false);
    if (in[1] == 'C') throw parse_error("WXF", in, 0, "compressed WXF (8C:) must be inflated first", false);
    WxfReader r{in, 2, {}, limits};
    r.node(0);
    if (r.i != in.size()) throw parse_error("WXF", in, r.i, "trailing bytes after the expression", false);
    return std::move(r.t);
}

void WxfWriter::varint(uint64_t v) {
    do {
        uint8_t b = v & 0x7F;
        v >>= 7;
        if (v) b |= 0x80;
        out_.push_back((char)b);
    } while (v);
}

void WxfWriter::integer(int64_t v) {
    auto put = [&](const void* p, size_t n) { out_.append((const char*)p, n); };
    if (v >= INT8_MIN && v <= INT8_MAX) { int8_t x = (int8_t)v; out_.push_back('C'); put(&x, 1); }
    else if (v >= INT16_MIN && v <= INT16_MAX) { int16_t x = (int16_t)v; out_.push_back('j'); put(&x, 2); }
    else if (v >= INT32_MIN && v <= INT32_MAX) { int32_t x = (int32_t)v; out_.push_back('i'); put(&x, 4); }
    else { out_.push_back('L'); put(&v, 8); }
}

void WxfWriter::real(double v) {
    out_.push_back('r');
    out_.append((const char*)&v, 8);
}

void WxfWriter::array(bool packed, uint8_t elem, const std::vector<uint64_t>& dims, std::string_view data) {
    out_.push_back((char)(packed ? 0xC1 : 0xC2));
    out_.push_back((char)elem);
    varint(dims.size());
    for (uint64_t d : dims) varint(d);
    out_.append(data);
}

// ---------------------------------------------------------------- FullForm <-> WXF

namespace {

struct FNode {
    char kind;                 // 'f' function, 'i' integer, 'I' big integer, 'r' real, 'R' big real, 'S' string, 's' symbol
    std::string text;
    int64_t i = 0;
    double r = 0;
    std::vector<FNode> kids;   // function: head, args
};

struct FullFormParser {
    std::string_view s;
    size_t i = 0;
    DataError bad(const std::string& what) { return parse_error("FullForm", s, i, what); }
    void ws() { while (i < s.size() && std::isspace((unsigned char)s[i])) ++i; }
    FNode atom() {
        ws();
        if (i >= s.size()) throw bad("unexpected end");
        char c = s[i];
        FNode n;
        if (c == '"') {
            ++i;
            n.kind = 'S';
            while (true) {
                if (i >= s.size()) throw bad("unterminated string");
                char d = s[i++];
                if (d == '"') break;
                if (d == '\\' && i < s.size()) {
                    char e = s[i++];
                    if (e == 'n') n.text.push_back('\n');
                    else if (e == 't') n.text.push_back('\t');
                    else if (e == 'r') n.text.push_back('\r');
                    else if (e == ':' && i + 4 <= s.size()) {   // \:hhhh
                        unsigned cp = 0;
                        std::from_chars(s.data() + i, s.data() + i + 4, cp, 16);
                        i += 4;
                        if (cp < 0x80) n.text.push_back((char)cp);
                        else if (cp < 0x800) { n.text.push_back((char)(0xC0 | (cp >> 6))); n.text.push_back((char)(0x80 | (cp & 0x3F))); }
                        else { n.text.push_back((char)(0xE0 | (cp >> 12))); n.text.push_back((char)(0x80 | ((cp >> 6) & 0x3F))); n.text.push_back((char)(0x80 | (cp & 0x3F))); }
                    } else n.text.push_back(e);
                    continue;
                }
                n.text.push_back(d);
            }
            return n;
        }
        if (c == '-' || c == '.' || std::isdigit((unsigned char)c)) {
            size_t a = i;
            if (s[i] == '-') ++i;
            bool real = false, big_real = false;
            while (i < s.size() && std::isdigit((unsigned char)s[i])) ++i;
            if (i < s.size() && s[i] == '.') { real = true; ++i; while (i < s.size() && std::isdigit((unsigned char)s[i])) ++i; }
            std::string prec;
            if (i < s.size() && s[i] == '`') {
                real = true;
                ++i;
                if (i < s.size() && s[i] == '`') ++i;   // accuracy mark ``
                size_t p0 = i;
                while (i < s.size() && (std::isdigit((unsigned char)s[i]) || s[i] == '.')) ++i;
                prec.assign(s.substr(p0, i - p0));
                big_real = !prec.empty();
            }
            std::string exp;
            if (i + 1 < s.size() && s[i] == '*' && s[i + 1] == '^') {
                real = true;
                i += 2;
                size_t e0 = i;
                if (i < s.size() && (s[i] == '-' || s[i] == '+')) ++i;
                while (i < s.size() && std::isdigit((unsigned char)s[i])) ++i;
                exp.assign(s.substr(e0, i - e0));
            }
            std::string_view lit = s.substr(a, i - a);
            if (lit == "-" || lit == "." ) throw bad("a malformed number");
            if (!real) {
                n.kind = 'i';
                auto r = std::from_chars(lit.data(), lit.data() + lit.size(), n.i);
                if (r.ec != std::errc()) { n.kind = 'I'; n.text.assign(lit); }
                return n;
            }
            if (big_real) { n.kind = 'R'; n.text.assign(lit); return n; }
            std::string m(lit.substr(0, lit.find_first_of("`*")));
            if (!exp.empty()) m += "e" + exp;
            n.kind = 'r';
            auto r = fast_float::from_chars(m.data(), m.data() + m.size(), n.r);
            if (r.ec != std::errc()) throw bad("a real out of the machine range");
            return n;
        }
        if (std::isalpha((unsigned char)c) || c == '$' || c == '`') {
            size_t a = i;
            while (i < s.size() && (std::isalnum((unsigned char)s[i]) || s[i] == '$' || s[i] == '`')) ++i;
            n.kind = 's';
            n.text.assign(s.substr(a, i - a));
            return n;
        }
        throw bad(std::string("unexpected '") + c + "'");
    }
    FNode expr(size_t depth = 0) {
        if (depth > 100000) throw limit_error("FullForm: nesting too deep");
        FNode n = atom();
        while (true) {
            ws();
            if (i >= s.size() || s[i] != '[') return n;
            ++i;
            FNode f;
            f.kind = 'f';
            f.kids.push_back(std::move(n));
            ws();
            if (i < s.size() && s[i] == ']') { ++i; n = std::move(f); continue; }
            while (true) {
                f.kids.push_back(expr(depth + 1));
                ws();
                if (i < s.size() && s[i] == ',') { ++i; continue; }
                if (i < s.size() && s[i] == ']') { ++i; break; }
                throw bad("expected ',' or ']'");
            }
            n = std::move(f);
        }
    }
};

struct Qualify {
    const std::string& context;
    const std::unordered_set<std::string>* system;
};

bool is_list(const FNode& n) {
    return n.kind == 'f' && n.kids[0].kind == 's' && (n.kids[0].text == "List" || n.kids[0].text == "System`List");
}

// A rectangular List of machine integers or of machine reals (not mixed): its dimensions, else false
bool packable(const FNode& n, std::vector<uint64_t>& dims, char& leaf, size_t depth = 0) {
    if (!is_list(n) || n.kids.size() < 2) return false;
    uint64_t len = n.kids.size() - 1;
    if (depth == dims.size()) dims.push_back(len);
    else if (dims[depth] != len) return false;
    for (size_t k = 1; k < n.kids.size(); ++k) {
        const FNode& c = n.kids[k];
        if (c.kind == 'i' || c.kind == 'r') {
            if (depth + 1 != dims.size()) return false;
            if (leaf == 0) leaf = c.kind;
            else if (leaf != c.kind) return false;
        } else if (!packable(c, dims, leaf, depth + 1)) {
            return false;
        }
    }
    return true;
}

void pack_data(const FNode& n, std::string& out) {
    for (size_t k = 1; k < n.kids.size(); ++k) {
        const FNode& c = n.kids[k];
        if (c.kind == 'i') out.append((const char*)&c.i, 8);
        else if (c.kind == 'r') out.append((const char*)&c.r, 8);
        else pack_data(c, out);
    }
}

void encode(WxfWriter& w, const FNode& n, const Qualify& q) {
    switch (n.kind) {
        case 'f': {
            std::vector<uint64_t> dims;
            char leaf = 0;
            if (packable(n, dims, leaf)) {   // as Mathematica packs it: the same expression (SameQ), no parsing
                uint64_t count = 1;
                for (auto d : dims) count *= d;
                if (count >= 16) {
                    std::string data;
                    data.reserve(count * 8);
                    pack_data(n, data);
                    w.array(true, leaf == 'i' ? 3 : 35, dims, data);
                    break;
                }
            }
            w.function(n.kids.size() - 1);
            for (auto& k : n.kids) encode(w, k, q);
            break;
        }
        case 'i': w.integer(n.i); break;
        case 'I': w.big_integer(n.text); break;
        case 'r': w.real(n.r); break;
        case 'R': w.big_real(n.text); break;
        case 'S': w.string(n.text); break;
        case 's':
            if (!q.context.empty() && q.system && n.text.find('`') == std::string::npos && !q.system->count(n.text))
                w.symbol(q.context + n.text);
            else
                w.symbol(n.text);
            break;
    }
}

std::string mma_real(double v) {
    if (std::isnan(v)) return "Indeterminate";
    if (std::isinf(v)) return v > 0 ? "DirectedInfinity[1]" : "DirectedInfinity[-1]";
    std::string t = format_double(v);   // "1.5", "1e-10", "2.0"
    size_t e = t.find_first_of("eE");
    std::string m = e == std::string::npos ? t : t.substr(0, e);
    if (m.find('.') == std::string::npos) m += ".";
    if (e == std::string::npos) return m;
    return m + "*^" + t.substr(e + 1);
}

std::string mma_string(std::string_view s) {
    std::string out = "\"";
    for (char c : s) {
        if (c == '"' || c == '\\') { out.push_back('\\'); out.push_back(c); }
        else if (c == '\n') out += "\\n";
        else if (c == '\t') out += "\\t";
        else if (c == '\r') out += "\\r";
        else out.push_back(c);
    }
    return out + "\"";
}

void array_text(std::string& out, const WxfNode& n, size_t dim, size_t& at) {
    size_t es = wxf_elem_size(n.elem);
    out += "List[";
    for (uint64_t k = 0; k < n.dims[dim]; ++k) {
        if (k) out += ", ";
        if (dim + 1 < n.dims.size()) { array_text(out, n, dim + 1, at); continue; }
        const char* p = n.text.data() + at * es;
        ++at;
        switch (n.elem) {
            case 0: { int8_t v; std::memcpy(&v, p, 1); out += std::to_string(v); break; }
            case 1: { int16_t v; std::memcpy(&v, p, 2); out += std::to_string(v); break; }
            case 2: { int32_t v; std::memcpy(&v, p, 4); out += std::to_string(v); break; }
            case 3: { int64_t v; std::memcpy(&v, p, 8); out += std::to_string(v); break; }
            case 16: { uint8_t v; std::memcpy(&v, p, 1); out += std::to_string(v); break; }
            case 17: { uint16_t v; std::memcpy(&v, p, 2); out += std::to_string(v); break; }
            case 18: { uint32_t v; std::memcpy(&v, p, 4); out += std::to_string(v); break; }
            case 19: { uint64_t v; std::memcpy(&v, p, 8); out += std::to_string(v); break; }
            case 34: { float v; std::memcpy(&v, p, 4); out += mma_real(v); break; }
            case 35: { double v; std::memcpy(&v, p, 8); out += mma_real(v); break; }
            case 51: { float v[2]; std::memcpy(v, p, 8); out += "Complex[" + mma_real(v[0]) + ", " + mma_real(v[1]) + "]"; break; }
            case 52: { double v[2]; std::memcpy(v, p, 16); out += "Complex[" + mma_real(v[0]) + ", " + mma_real(v[1]) + "]"; break; }
        }
    }
    out += "]";
}

void fullform(std::string& out, const WxfTree& t, uint32_t id) {
    const WxfNode& n = t.nodes[id];
    switch (n.kind) {
        case WxfKind::Function:
            fullform(out, t, n.kids[0]);
            out += "[";
            for (size_t k = 1; k < n.kids.size(); ++k) {
                if (k > 1) out += ", ";
                fullform(out, t, n.kids[k]);
            }
            out += "]";
            break;
        case WxfKind::Integer: out += std::to_string(n.i); break;
        case WxfKind::BigInteger: case WxfKind::BigReal: out.append(n.text); break;
        case WxfKind::Real: out += mma_real(n.r); break;
        case WxfKind::String: out += mma_string(n.text); break;
        case WxfKind::Symbol: out.append(n.text); break;
        case WxfKind::Bytes: {
            out += "ByteArray[List[";
            for (size_t k = 0; k < n.text.size(); ++k) {
                if (k) out += ", ";
                out += std::to_string((unsigned char)n.text[k]);
            }
            out += "]]";
            break;
        }
        case WxfKind::Association:
            out += "Association[";
            for (size_t k = 0; k < n.kids.size(); ++k) {
                if (k) out += ", ";
                fullform(out, t, n.kids[k]);
            }
            out += "]";
            break;
        case WxfKind::Rule: case WxfKind::RuleDelayed:
            out += n.kind == WxfKind::Rule ? "Rule[" : "RuleDelayed[";
            fullform(out, t, n.kids[0]);
            out += ", ";
            fullform(out, t, n.kids[1]);
            out += "]";
            break;
        case WxfKind::PackedArray: case WxfKind::NumericArray: {
            size_t at = 0;
            if (n.kind == WxfKind::NumericArray) out += "NumericArray[";
            array_text(out, n, 0, at);
            if (n.kind == WxfKind::NumericArray) out += "]";
            break;
        }
    }
}

}  // namespace

std::string wxf_from_fullform(std::string_view text, const std::string& context,
                              const std::unordered_set<std::string>* system) {
    FullFormParser p{text};
    FNode n = p.expr();
    p.ws();
    if (p.i != text.size()) throw p.bad("trailing text after the expression");
    WxfWriter w;
    encode(w, n, Qualify{context, system});
    return w.take();
}

std::string fullform_of_wxf(const WxfTree& t, uint32_t node) {
    std::string out;
    fullform(out, t, node);
    return out;
}

}  // namespace wolfsymb::dataio
