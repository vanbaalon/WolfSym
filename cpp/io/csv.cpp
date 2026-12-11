// CSV, TSV and whitespace tables (data-io plan IO2): RFC 4180 tokenizing, column type inference, header
// detection, and the table as a tape (rows, records or columns), plus a threaded path for numeric tables.
#include "io/csv.hpp"

#include <algorithm>
#include <cctype>
#include <charconv>
#include <cstring>
#include <limits>
#include <thread>

#include "third_party/fast_float.h"

namespace wolfsymb::dataio {

namespace {

struct Field {
    uint64_t off = 0, len = 0;
    bool in_arena = false;
    bool quoted = false;
};

struct Rows {
    std::vector<Field> fields;
    std::vector<size_t> start;      // first field of each row; start.back() == fields.size() after finishing
    std::vector<size_t> line;       // line number of each row (1-based)
    std::vector<size_t> offset;     // byte offset of each row
    std::string arena;
    size_t rows() const { return start.size() - 1; }
    size_t width(size_t r) const { return start[r + 1] - start[r]; }
};

bool is_ws(char c) { return c == ' ' || c == '\t'; }

Rows tokenize(std::string_view in, const CsvOptions& o, const char* fmt) {
    Rows R;
    size_t i = 0, n = in.size(), line = 1;
    if (n >= 3 && (unsigned char)in[0] == 0xEF && (unsigned char)in[1] == 0xBB && (unsigned char)in[2] == 0xBF) i = 3;
    size_t skipped = 0;
    const char Q = o.quote, D = o.delimiter;
    auto at_eol = [&](size_t k) { return k >= n || in[k] == '\n' || in[k] == '\r'; };
    auto eat_eol = [&](size_t& k) {
        if (k < n && in[k] == '\r') ++k;
        if (k < n && in[k] == '\n') ++k;
        ++line;
    };
    while (i < n) {
        // a blank or comment line
        size_t k = i;
        while (k < n && is_ws(in[k])) ++k;
        if (at_eol(k) && (o.skip_blank || o.whitespace)) {
            if (k >= n) break;
            i = k;
            eat_eol(i);
            continue;
        }
        if (k < n && !o.comment.empty() && o.comment.find(in[k]) != std::string::npos) {
            while (k < n && in[k] != '\n' && in[k] != '\r') ++k;
            i = k;
            if (i < n) eat_eol(i);
            continue;
        }
        if (skipped < o.skip_rows) {   // leading lines skipped as text, before any tokenizing
            while (k < n && in[k] != '\n' && in[k] != '\r') ++k;
            i = k;
            if (i < n) eat_eol(i);
            ++skipped;
            continue;
        }
        if (o.limits.max_elements && R.fields.size() > o.limits.max_elements)
            throw limit_error(std::string(fmt) + ": more than max_elements cells", (int64_t)i);
        R.start.push_back(R.fields.size());
        R.line.push_back(line);
        R.offset.push_back(i);
        if (o.whitespace) i = k;
        // the fields of one record
        while (true) {
            Field f;
            if (i < n && in[i] == Q) {
                size_t open = i++;
                size_t s = i;
                bool escaped = false;
                std::string buf;
                while (true) {
                    if (i >= n) throw parse_error(fmt, in, open, "unterminated quoted field");
                    char c = in[i];
                    if (c == Q) {
                        if (i + 1 < n && in[i + 1] == Q) {     // "" is a literal quote
                            if (!escaped) { buf.assign(in.data() + s, i - s); escaped = true; }
                            buf.push_back(Q);
                            i += 2;
                            continue;
                        }
                        break;
                    }
                    if (c == '\n') ++line;
                    if (escaped) buf.push_back(c);
                    ++i;
                }
                size_t close = i++;
                f.quoted = true;
                if (escaped) {
                    f.in_arena = true;
                    f.off = R.arena.size();
                    f.len = buf.size();
                    R.arena += buf;
                } else {
                    f.off = s;
                    f.len = close - s;
                }
                // after the closing quote: a delimiter, the end of the line or of the input
                size_t after = i;
                if (o.whitespace) while (after < n && is_ws(in[after])) ++after;
                if (!(at_eol(after) || (!o.whitespace && in[after] == D) || (o.whitespace && after > i))) {
                    if (o.strict) throw parse_error(fmt, in, i, "text after a closing quote");
                    // lenient: the rest up to the delimiter belongs to the field
                    std::string txt(f.in_arena ? std::string_view(R.arena).substr(f.off, f.len) : in.substr(f.off, f.len));
                    size_t e = i;
                    while (e < n && in[e] != D && in[e] != '\n' && in[e] != '\r') ++e;
                    txt.append(in.data() + i, e - i);
                    f.in_arena = true;
                    f.off = R.arena.size();
                    f.len = txt.size();
                    R.arena += txt;
                    i = e;
                } else {
                    i = after;
                }
            } else {
                size_t s = i;
                if (o.whitespace) {
                    while (i < n && !is_ws(in[i]) && in[i] != '\n' && in[i] != '\r') ++i;
                } else {
                    while (i < n && in[i] != D && in[i] != '\n' && in[i] != '\r') {
                        if (in[i] == Q && o.strict) throw parse_error(fmt, in, i, "a quote inside an unquoted field");
                        ++i;
                    }
                }
                f.off = s;
                f.len = i - s;
            }
            R.fields.push_back(f);
            if (o.whitespace) {
                while (i < n && is_ws(in[i])) ++i;
                if (at_eol(i)) break;
                continue;
            }
            if (i < n && in[i] == D) { ++i; continue; }
            break;
        }
        if (i < n) eat_eol(i);
    }
    R.start.push_back(R.fields.size());
    return R;
}

enum Cls : uint8_t { CNull = 0, CInt = 1, CNum = 2, CBool = 4, CStr = 8 };

bool all_digits(std::string_view s) {
    if (s.empty()) return false;
    for (char c : s)
        if (c < '0' || c > '9') return false;
    return true;
}

bool lower_eq(std::string_view s, const char* w) {
    size_t n = std::strlen(w);
    if (s.size() != n) return false;
    for (size_t i = 0; i < n; ++i)
        if (std::tolower((unsigned char)s[i]) != w[i]) return false;
    return true;
}

// A decimal number: [+-] digits [. digits] [eEdD [+-] digits], or .digits, or inf/nan words.
bool is_number(std::string_view s, bool& special) {
    special = false;
    size_t i = 0, n = s.size();
    if (i < n && (s[i] == '+' || s[i] == '-')) ++i;
    std::string_view w = s.substr(i);
    if (lower_eq(w, "inf") || lower_eq(w, "infinity") || lower_eq(w, "nan")) { special = true; return true; }
    size_t d0 = i;
    while (i < n && s[i] >= '0' && s[i] <= '9') ++i;
    size_t ints = i - d0, fracs = 0;
    if (i < n && s[i] == '.') {
        ++i;
        size_t f0 = i;
        while (i < n && s[i] >= '0' && s[i] <= '9') ++i;
        fracs = i - f0;
    }
    if (ints + fracs == 0) return false;
    if (i < n && (s[i] == 'e' || s[i] == 'E' || s[i] == 'd' || s[i] == 'D')) {
        ++i;
        if (i < n && (s[i] == '+' || s[i] == '-')) ++i;
        size_t e0 = i;
        while (i < n && s[i] >= '0' && s[i] <= '9') ++i;
        if (i == e0) return false;
    }
    return i == n;
}

Cls classify(std::string_view s, const CsvOptions& o) {
    if (!o.missing.empty() && s == o.missing) return CNull;
    if (o.types_string) return CStr;       // every cell text, empty ones ""
    if (s.empty()) return CNull;
    std::string_view body = (s[0] == '+' || s[0] == '-') ? s.substr(1) : s;
    if (all_digits(body)) return (body.size() > 1 && body[0] == '0') ? CStr : CInt;   // 007: an identifier
    bool special;
    if (is_number(s, special)) return CNum;
    if (lower_eq(s, "true") || lower_eq(s, "false")) return CBool;
    return CStr;
}

Cls join(Cls a, Cls b) {
    if (a == CNull) return b;
    if (b == CNull) return a;
    if (a == b) return a;
    if ((a | b) == (CInt | CNum)) return CNum;
    return CStr;
}

// JSON number text for a numeric cell (no '+', a digit before '.', 'e' for Fortran D exponents)
std::string json_number(std::string_view s) {
    std::string t;
    size_t i = 0;
    if (s[0] == '+') i = 1;
    else if (s[0] == '-') { t.push_back('-'); i = 1; }
    if (i < s.size() && s[i] == '.') t.push_back('0');
    for (; i < s.size(); ++i) {
        char c = s[i];
        if (c == 'd' || c == 'D') c = 'e';
        if (c == '.' && (i + 1 == s.size() || !(s[i + 1] >= '0' && s[i + 1] <= '9'))) {
            continue;   // "5." -> "5"; "5.e3" -> "5e3"
        }
        t.push_back(c);
    }
    return t;
}

}  // namespace

CsvTable read_table(std::string_view in, const CsvOptions& o, const char* fmt) {
    size_t bad = 0;
    if (!valid_utf8(in, &bad))
        throw parse_error(fmt, in, bad, "the text is not UTF-8 (decode it first, e.g. from Latin-1)");
    Rows R = tokenize(in, o, fmt);
    CsvTable T;
    size_t nr = R.rows();
    auto text = [&](const Field& f) { return f.in_arena ? std::string_view(R.arena).substr(f.off, f.len) : in.substr(f.off, f.len); };
    size_t wmin = SIZE_MAX, wmax = 0;
    for (size_t r = 0; r < nr; ++r) { wmin = std::min(wmin, R.width(r)); wmax = std::max(wmax, R.width(r)); }
    if (nr == 0) wmin = 0;
    T.rows = nr;
    T.min_width = wmin;
    T.max_width = wmax;
    // column classes over rows 1.. (row 0 may be the header)
    std::vector<Cls> col(wmax, CNull), first(wmax, CNull);
    for (size_t r = 0; r < nr; ++r)
        for (size_t c = 0; c < R.width(r); ++c) {
            Cls k = classify(text(R.fields[R.start[r] + c]), o);
            if (r == 0) first[c] = k;
            else col[c] = join(col[c], k);
        }
    bool header;
    if (o.header >= 0) header = o.header == 1;
    else {
        // a header: every cell of the first row is text (non-empty, not a number) and some column below is typed
        bool texts = nr > 1 && R.width(0) > 0;
        for (size_t c = 0; c < R.width(0) && texts; ++c) texts = first[c] == CStr;
        bool typed = false;
        for (size_t c = 0; c < R.width(0); ++c) typed = typed || (col[c] != CStr && col[c] != CNull);
        header = texts && typed;
    }
    if (!header)
        for (size_t c = 0; c < wmax; ++c) col[c] = join(col[c], first[c]);
    T.header = header;
    for (Cls c : col) T.types.push_back(c == CInt ? "integer" : c == CNum ? "real" : c == CBool ? "boolean" : c == CNull ? "empty" : "string");
    for (size_t r = 0; r < nr && T.ragged.size() < 20; ++r)
        if (R.width(r) != wmax) T.ragged.push_back(R.line[r]);
    size_t first_data = header ? 1 : 0;
    // ---------------------------------------------------------------- the tape
    Tape& t = T.tape;
    t.input = in;
    t.arena = std::move(R.arena);
    auto add_cell = [&](const Field& f, Cls k) {
        std::string_view s = f.in_arena ? std::string_view(t.arena).substr(f.off, f.len) : in.substr(f.off, f.len);
        Item it{};
        Cls own = classify(s, o);
        if (own == CNull) {
            if (k == CStr) { it.kind = Kind::String; it.in_arena = f.in_arena; it.off = f.off; it.len = 0; }
            else it.kind = Kind::Null;
        } else if (k == CStr || k == CNull) {
            it.kind = Kind::String; it.in_arena = f.in_arena; it.off = f.off; it.len = f.len;
        } else if (k == CBool) {
            it.kind = (std::tolower((unsigned char)s[0]) == 't') ? Kind::True : Kind::False;
        } else if (own == CInt && k == CInt) {
            int64_t v = 0;
            std::string_view b = s[0] == '+' ? s.substr(1) : s;
            auto r = std::from_chars(b.data(), b.data() + b.size(), v);
            if (r.ec == std::errc() && r.ptr == b.data() + b.size()) { it.kind = Kind::Int; it.a = (uint64_t)v; }
            else {
                it.kind = Kind::BigInt;
                std::string d(b);
                it.in_arena = true; it.off = t.arena.size(); it.len = d.size(); t.arena += d;
            }
        } else {
            bool special;
            is_number(s, special);
            if (special) {
                std::string_view w = (s[0] == '+' || s[0] == '-') ? s.substr(1) : s;
                double v = lower_eq(w, "nan") ? std::numeric_limits<double>::quiet_NaN() : std::numeric_limits<double>::infinity();
                if (s[0] == '-') v = -v;
                it.kind = Kind::Float;
                std::memcpy(&it.a, &v, 8);
            } else {
                std::string j = json_number(s);
                it.kind = Kind::Number;
                if (j == s) { it.in_arena = f.in_arena; it.off = f.off; it.len = f.len; }
                else { it.in_arena = true; it.off = t.arena.size(); it.len = j.size(); t.arena += j; }
            }
        }
        t.items.push_back(it);
    };
    auto add_string = [&](const Field& f) {
        Item it{};
        it.kind = Kind::String; it.in_arena = f.in_arena; it.off = f.off; it.len = f.len;
        t.items.push_back(it);
    };
    auto open = [&](Kind k, uint64_t a) {
        Item it{};
        it.kind = k;
        it.a = a;
        t.items.push_back(it);
        return t.items.size() - 1;
    };
    auto close = [&](size_t i) { t.items[i].end = t.items.size(); };
    const std::string& mode = o.output;   // without a header line, records and columns are keyed "1", "2", ...
    auto names = [&](size_t c) -> std::string {
        if (header && c < R.width(0)) return std::string(text(R.fields[R.start[0] + c]));
        return std::to_string(c + 1);
    };
    if (mode == "rows" || mode == "array") {
        if (mode == "array" && wmin != wmax) {
            size_t r = first_data;
            while (r < nr && R.width(r) == wmax) ++r;
            if (r < nr)
                throw parse_error(fmt, in, R.offset[r], "a row of " + std::to_string(R.width(r)) + " cells among rows of " +
                                                         std::to_string(wmax) + " (array output needs a rectangular table)");
        }
        size_t from = mode == "array" ? first_data : 0;
        size_t root = open(Kind::Array, nr - from);
        for (size_t r = from; r < nr; ++r) {
            size_t row = open(Kind::Array, R.width(r));
            for (size_t c = 0; c < R.width(r); ++c) {
                const Field& f = R.fields[R.start[r] + c];
                if (r == 0 && header) add_string(f);
                else add_cell(f, col[c]);
            }
            close(row);
        }
        close(root);
    } else if (mode == "records") {
        size_t root = open(Kind::Array, nr - first_data);
        for (size_t r = first_data; r < nr; ++r) {
            if (R.width(r) > wmax) throw parse_error(fmt, in, R.offset[r], "a row longer than the header");
            size_t obj = open(Kind::Object, wmax);
            for (size_t c = 0; c < wmax; ++c) {
                std::string k = names(c);
                Item key{};
                key.kind = Kind::String; key.in_arena = true; key.off = t.arena.size(); key.len = k.size();
                t.arena += k;
                t.items.push_back(key);
                if (c < R.width(r)) add_cell(R.fields[R.start[r] + c], col[c]);
                else { Item nul{}; nul.kind = Kind::Null; t.items.push_back(nul); }
            }
            close(obj);
        }
        close(root);
    } else if (mode == "columns") {
        size_t root = open(Kind::Object, wmax);
        for (size_t c = 0; c < wmax; ++c) {
            std::string k = names(c);
            Item key{};
            key.kind = Kind::String; key.in_arena = true; key.off = t.arena.size(); key.len = k.size();
            t.arena += k;
            t.items.push_back(key);
            size_t arr = open(Kind::Array, nr - first_data);
            for (size_t r = first_data; r < nr; ++r) {
                if (c < R.width(r)) add_cell(R.fields[R.start[r] + c], col[c]);
                else { Item nul{}; nul.kind = Kind::Null; t.items.push_back(nul); }
            }
            close(arr);
        }
        close(root);
    } else {
        throw DataError("DataFormatError", "E_IO_FORMAT", std::string(fmt) + ": output must be rows, records, columns or array");
    }
    return T;
}

namespace {

// one line of numbers into out; false when a cell is not a number or the width differs
bool numeric_line(const char* p, const char* e, const CsvOptions& o, size_t cols, std::vector<double>& out, bool& ints) {
    size_t got = 0;
    char buf[64];
    while (true) {
        if (o.whitespace) while (p < e && is_ws(*p)) ++p;
        const char* s = p;
        if (o.whitespace) while (p < e && !is_ws(*p)) ++p;
        else while (p < e && *p != o.delimiter) ++p;
        const char* t = p;
        if (!o.whitespace) {   // spaces around a CSV number are allowed
            while (s < t && is_ws(*s)) ++s;
            while (t > s && is_ws(t[-1])) --t;
        }
        if (s == t) {
            if (o.whitespace && p >= e) break;
            return false;      // an empty cell: the general reader makes it null
        }
        const char* q = s;
        if (*q == '+') ++q;
        bool digits_only = true;
        bool has_d = false;
        for (const char* c = (*q == '-' ? q + 1 : q); c < t; ++c) {
            if (*c < '0' || *c > '9') digits_only = false;
            if (*c == 'd' || *c == 'D') has_d = true;
        }
        double v;
        if (has_d) {
            size_t len = (size_t)(t - q);
            if (len >= sizeof buf) return false;
            for (size_t k = 0; k < len; ++k) buf[k] = (q[k] == 'd' || q[k] == 'D') ? 'e' : q[k];
            auto r = fast_float::from_chars(buf, buf + len, v);
            if (r.ec != std::errc() || r.ptr != buf + len) return false;
        } else {
            auto r = fast_float::from_chars(q, t, v);
            if (r.ec != std::errc() || r.ptr != t) return false;
        }
        if (digits_only) {
            const char* b = (*q == '-') ? q + 1 : q;
            if (t - b > 1 && *b == '0') return false;          // 007: not a number column
            if (t - b > 15) ints = false;                        // beyond 2^53: keep exact in the general reader
        } else {
            ints = false;
        }
        out.push_back(v);
        ++got;
        if (p >= e) break;
        if (!o.whitespace) ++p;   // the delimiter
    }
    return got == cols;
}

}  // namespace

bool read_numeric_table(std::string_view in, const CsvOptions& o, int threads, NumericTable& out) {
    if (o.strict || o.skip_rows || !o.missing.empty() || o.types_string) return false;
    if (std::memchr(in.data(), o.quote, in.size())) return false;
    size_t i = 0, n = in.size();
    if (n >= 3 && (unsigned char)in[0] == 0xEF && (unsigned char)in[1] == 0xBB && (unsigned char)in[2] == 0xBF) i = 3;
    auto line_end = [&](size_t k) {
        const void* p = std::memchr(in.data() + k, '\n', n - k);
        return p ? (size_t)((const char*)p - in.data()) : n;
    };
    auto content = [&](size_t a, size_t b, const char*& s, const char*& e) {   // a line without CR; false if blank/comment
        s = in.data() + a;
        e = in.data() + b;
        if (e > s && e[-1] == '\r') --e;
        if (std::memchr(s, '\r', (size_t)(e - s))) return -1;           // old Mac line ends: general reader
        const char* f = s;
        while (f < e && is_ws(*f)) ++f;
        if (f == e) return 0;
        if (!o.comment.empty() && o.comment.find(*f) != std::string::npos) return 0;
        return 1;
    };
    // the first content line: numbers, or a header of names
    const char *s, *e;
    size_t first_end = 0;
    while (true) {
        if (i >= n) return false;
        size_t le = line_end(i);
        int c = content(i, le, s, e);
        if (c < 0) return false;
        first_end = le;
        if (c == 1) break;
        i = le + 1;
    }
    size_t cols = 0;
    {
        // count cells
        std::vector<double> tmp;
        bool ints = true;
        size_t k = 0;
        const char* p = s;
        if (o.whitespace) {
            while (p < e) { while (p < e && is_ws(*p)) ++p; if (p < e) ++k; while (p < e && !is_ws(*p)) ++p; }
        } else {
            k = 1;
            for (const char* c = s; c < e; ++c) k += *c == o.delimiter;
        }
        cols = k;
        if (o.header != 1 && numeric_line(s, e, o, cols, tmp, ints)) {
            i = first_end + 1;   // the first line is data: parsed again in front below
        } else {
            if (o.header == 0) return false;
            // a header: every cell must not be a number
            const char* p2 = s;
            std::vector<std::string> names;
            while (p2 <= e) {
                if (o.whitespace) while (p2 < e && is_ws(*p2)) ++p2;
                const char* a = p2;
                if (o.whitespace) while (p2 < e && !is_ws(*p2)) ++p2;
                else while (p2 < e && *p2 != o.delimiter) ++p2;
                const char* b = p2;
                if (!o.whitespace) { while (a < b && is_ws(*a)) ++a; while (b > a && is_ws(b[-1])) --b; }
                if (a == b && o.whitespace) break;
                std::string_view cell(a, (size_t)(b - a));
                if (cell.empty() || classify(cell, o) != CStr) return false;
                names.emplace_back(cell);
                if (p2 >= e) break;
                ++p2;
            }
            if (names.size() != cols) return false;
            out.header = std::move(names);
            i = first_end + 1;
        }
    }
    if (cols == 0) return false;
    // split the rest into chunks at line ends and parse them in parallel
    size_t body = i >= n ? n : i;
    size_t len = n - body;
    int k = threads <= 1 || len < (size_t(1) << 20) ? 1 : std::min(threads, (int)(len >> 18));
    std::vector<size_t> cut{body};
    for (int c = 1; c < k; ++c) {
        size_t at = body + len * (size_t)c / (size_t)k;
        at = std::min(line_end(std::max(at, cut.back())) + 1, n);
        cut.push_back(at);
    }
    cut.push_back(n);
    std::vector<std::vector<double>> parts(cut.size() - 1);
    std::vector<char> ok(parts.size(), 1), ints(parts.size(), 1);
    auto work = [&](size_t c) {
        size_t a = cut[c], b = cut[c + 1];
        std::vector<double>& v = parts[c];
        v.reserve((b - a) / 8 + 16);
        bool in_ints = true;
        while (a < b) {
            size_t le = std::min(line_end(a), b);
            const char *s1, *e1;
            int ct = content(a, le, s1, e1);
            if (ct < 0) { ok[c] = 0; return; }
            if (ct == 1 && !numeric_line(s1, e1, o, cols, v, in_ints)) { ok[c] = 0; return; }
            a = le + 1;
        }
        ints[c] = in_ints;
    };
    if (parts.size() == 1) work(0);
    else {
        std::vector<std::thread> pool;
        for (size_t c = 0; c < parts.size(); ++c) pool.emplace_back(work, c);
        for (auto& th : pool) th.join();
    }
    size_t total = 0;
    for (size_t c = 0; c < parts.size(); ++c) {
        if (!ok[c]) return false;
        total += parts[c].size();
        out.integers = out.integers && ints[c];
    }
    if (out.header.empty()) {   // the first line was data: parse it again in front
        std::vector<double> head;
        bool hi = true;
        numeric_line(s, e, o, cols, head, hi);
        out.integers = out.integers && hi;
        out.values = std::move(head);
    }
    out.values.reserve(out.values.size() + total);
    for (auto& p : parts) out.values.insert(out.values.end(), p.begin(), p.end());
    out.cols = cols;
    out.rows = out.values.size() / cols;
    if (o.limits.max_elements && out.values.size() > o.limits.max_elements)
        throw limit_error("CSV: more than max_elements cells");
    return true;
}

}  // namespace wolfsymb::dataio
