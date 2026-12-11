// JSON (RFC 8259, checked as I-JSON text) and JSON Lines: a strict iterative parser producing a tape, and a
// writer. See data.hpp.
#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstring>
#include <thread>

#include "io/data.hpp"

namespace wolfsymb::dataio {

// ---------------------------------------------------------------- shared helpers

DataError parse_error(std::string_view format, std::string_view input, size_t offset, const std::string& what,
                      bool text_positions) {
    offset = std::min(offset, input.size());
    if (!text_positions)
        return DataError("DataParseError", "E_IO_PARSE",
                         std::string(format) + ": " + what + " at byte " + std::to_string(offset), (int64_t)offset);
    int64_t line = 1;
    size_t start = 0;
    for (size_t i = 0; i < offset; ++i)
        if (input[i] == '\n') { ++line; start = i + 1; }
    int64_t column = 1;  // characters, not bytes
    for (size_t i = start; i < offset; ++i)
        if (((unsigned char)input[i] & 0xC0) != 0x80) ++column;
    return DataError("DataParseError", "E_IO_PARSE",
                     std::string(format) + ": " + what + " at line " + std::to_string(line) + ", column " +
                         std::to_string(column) + " (byte " + std::to_string(offset) + ")",
                     (int64_t)offset, line, column);
}

DataError limit_error(const std::string& what, int64_t offset) {
    return DataError("DataLimitError", "E_IO_LIMIT", what, offset);
}

DataError type_error(const std::string& what) { return DataError("DataTypeError", "E_IO_TYPE", what); }

bool valid_utf8(std::string_view s, size_t* bad) {
    const unsigned char* p = (const unsigned char*)s.data();
    size_t n = s.size(), i = 0;
    while (i < n) {
        unsigned c = p[i];
        if (c < 0x80) { ++i; continue; }
        size_t len;
        unsigned cp;
        if ((c & 0xE0) == 0xC0) { len = 2; cp = c & 0x1F; }
        else if ((c & 0xF0) == 0xE0) { len = 3; cp = c & 0x0F; }
        else if ((c & 0xF8) == 0xF0) { len = 4; cp = c & 0x07; }
        else { if (bad) *bad = i; return false; }
        if (i + len > n) { if (bad) *bad = i; return false; }
        for (size_t k = 1; k < len; ++k) {
            if ((p[i + k] & 0xC0) != 0x80) { if (bad) *bad = i; return false; }
            cp = (cp << 6) | (p[i + k] & 0x3F);
        }
        if ((len == 2 && cp < 0x80) || (len == 3 && cp < 0x800) || (len == 4 && cp < 0x10000) || cp > 0x10FFFF ||
            (cp >= 0xD800 && cp <= 0xDFFF)) {
            if (bad) *bad = i;
            return false;
        }
        i += len;
    }
    return true;
}

std::pair<std::string, std::string> decimal_to_rational(std::string_view t, long max_exponent) {
    bool neg = !t.empty() && t[0] == '-';
    size_t i = neg ? 1 : (!t.empty() && t[0] == '+' ? 1 : 0);
    std::string digits;
    long frac = 0;
    for (; i < t.size() && t[i] >= '0' && t[i] <= '9'; ++i) digits += t[i];
    if (i < t.size() && t[i] == '.')
        for (++i; i < t.size() && t[i] >= '0' && t[i] <= '9'; ++i) { digits += t[i]; ++frac; }
    long exp = 0;
    if (i < t.size() && (t[i] == 'e' || t[i] == 'E')) {
        ++i;
        bool eneg = i < t.size() && t[i] == '-';
        if (i < t.size() && (t[i] == '-' || t[i] == '+')) ++i;
        for (; i < t.size() && t[i] >= '0' && t[i] <= '9'; ++i) {
            exp = exp * 10 + (t[i] - '0');
            if (exp > max_exponent + 1000000) break;
        }
        if (eneg) exp = -exp;
    }
    size_t nz = digits.find_first_not_of('0');
    if (nz == std::string::npos) return {"0", "1"};
    digits.erase(0, nz);
    // strip trailing zeros of the digits into the exponent, so 1.000e2 is 100/1
    long scale = exp - frac;
    while (digits.size() > 1 && digits.back() == '0') { digits.pop_back(); ++scale; }
    if (std::labs(scale) > max_exponent)
        throw limit_error("exact number with decimal exponent " + std::to_string(scale) + " beyond the limit " +
                          std::to_string(max_exponent) + " (\"MaxExponent\")");
    std::string num = (neg ? "-" : "") + digits, den = "1";
    if (scale >= 0) num.append((size_t)scale, '0');
    else den.append((size_t)-scale, '0');
    return {num, den};
}

std::string format_double(double v) {
    char buf[64];
    auto r = std::to_chars(buf, buf + sizeof buf, v);
    std::string s(buf, r.ptr);
    if (std::isfinite(v) && s.find_first_of(".eEn") == std::string::npos) s += ".0";
    return s;
}

// ---------------------------------------------------------------- the parser

namespace {

inline bool is_ws(char c) { return c == ' ' || c == '\t' || c == '\n' || c == '\r'; }

class JsonParser {
public:
    JsonParser(std::string_view in, Tape& tape, const JsonReadOptions& opts, size_t base = 0, bool lines = false)
        : s_(in), t_(tape), o_(opts), base_(base), lines_(lines) {}

    // One value starting at pos (whitespace allowed around it); returns the position after it.
    size_t value(size_t pos) {
        p_ = pos;
        struct Frame { size_t index; bool object; };
        std::vector<Frame> stack;
        for (;;) {
            ws();
            // ---- a value
            if (p_ >= s_.size()) fail(stack.empty() ? "no value" : "unexpected end of input");
            char c = s_[p_];
            bool opened = false;
            switch (c) {
                case '{': case '[': {
                    if (stack.size() >= o_.limits.max_depth)
                        throw limit_error("JSON nesting deeper than " + std::to_string(o_.limits.max_depth) +
                                          " (\"MaxDepth\")", (int64_t)(base_ + p_));
                    bool obj = c == '{';
                    stack.push_back({push(obj ? Kind::Object : Kind::Array), obj});
                    ++p_;
                    ws();
                    char close = obj ? '}' : ']';
                    if (p_ < s_.size() && s_[p_] == close) { ++p_; close_top(stack); break; }
                    if (obj) key();
                    opened = true;
                    break;
                }
                case '"': string(); break;
                case 't': literal("true", Kind::True); break;
                case 'f': literal("false", Kind::False); break;
                case 'n': literal("null", Kind::Null); break;
                default:
                    if (c == '-' || (c >= '0' && c <= '9')) number();
                    else if (o_.lenient && (c == 'N' || c == 'I')) nonfinite();
                    else fail(std::string("unexpected character ") + describe(c));
            }
            if (opened) continue;
            // ---- after a value: commas and closings
            for (;;) {
                if (stack.empty()) return p_;
                Frame& f = stack.back();
                t_.items[f.index].a++;
                ws();
                if (p_ >= s_.size()) fail("unexpected end of input");
                char d = s_[p_];
                if (d == ',') {
                    ++p_;
                    ws();
                    if (o_.lenient && p_ < s_.size() && s_[p_] == (f.object ? '}' : ']')) {
                        ++p_;
                        close_top(stack);
                        continue;
                    }
                    if (f.object) key();
                    break;  // the next value
                }
                if (d == (f.object ? '}' : ']')) { ++p_; close_top(stack); continue; }
                fail(f.object ? "expected ',' or '}'" : "expected ',' or ']'");
            }
        }
    }

    void ws() {
        for (;;) {
            while (p_ < s_.size() && (lines_ ? (s_[p_] == ' ' || s_[p_] == '\t' || s_[p_] == '\r') : is_ws(s_[p_])))
                ++p_;
            if (o_.lenient && p_ + 1 < s_.size() && s_[p_] == '/' && (s_[p_ + 1] == '/' || s_[p_ + 1] == '*')) {
                if (s_[p_ + 1] == '/') {
                    while (p_ < s_.size() && s_[p_] != '\n') ++p_;
                } else {
                    size_t e = s_.find("*/", p_ + 2);
                    if (e == std::string_view::npos) fail("unterminated comment");
                    p_ = e + 2;
                }
                continue;
            }
            return;
        }
    }
    size_t pos() const { return p_; }
    [[noreturn]] void fail(const std::string& what) const { throw parse_error("JSON", full(), base_ + p_, what); }
    void set_full(std::string_view f) { full_ = f; }

private:
    std::string_view full() const { return full_.data() ? full_ : s_; }

    static std::string describe(char c) {
        unsigned char u = (unsigned char)c;
        static const char* hexd = "0123456789ABCDEF";
        if (u < 0x20 || u >= 0x7F) return std::string("byte 0x") + hexd[u >> 4] + hexd[u & 15];
        return std::string("'") + c + "'";
    }

    size_t push(Kind k) {
        if (o_.limits.max_elements && t_.items.size() >= o_.limits.max_elements)
            throw limit_error("more than " + std::to_string(o_.limits.max_elements) + " values (\"MaxElements\")",
                              (int64_t)(base_ + p_));
        t_.items.push_back(Item{k});
        return t_.items.size() - 1;
    }
    template <class Frames>
    void close_top(Frames& stack) {
        t_.items[stack.back().index].end = t_.items.size();
        stack.pop_back();
    }

    void key() {
        if (p_ >= s_.size() || s_[p_] != '"') fail("expected a string key");
        string();
        ws();
        if (p_ >= s_.size() || s_[p_] != ':') fail("expected ':'");
        ++p_;
    }

    void literal(const char* word, Kind k) {
        size_t n = std::strlen(word);
        if (s_.compare(p_, n, word) != 0) fail("invalid literal");
        p_ += n;
        push(k);
    }

    void nonfinite() {
        double v;
        if (s_.compare(p_, 3, "NaN") == 0) { v = NAN; p_ += 3; }
        else if (s_.compare(p_, 8, "Infinity") == 0) { v = INFINITY; p_ += 8; }
        else fail("invalid literal");
        Item& it = t_.items[push(Kind::Float)];
        std::memcpy(&it.a, &v, 8);
    }

    void number() {
        size_t start = p_;
        bool neg = s_[p_] == '-';
        if (neg) ++p_;
        if (o_.lenient && neg && s_.compare(p_, 8, "Infinity") == 0) {
            p_ += 8;
            double v = -INFINITY;
            Item& it = t_.items[push(Kind::Float)];
            std::memcpy(&it.a, &v, 8);
            return;
        }
        if (p_ >= s_.size() || !(s_[p_] >= '0' && s_[p_] <= '9')) fail("a digit must follow '-'");
        if (s_[p_] == '0') {
            ++p_;
            if (p_ < s_.size() && s_[p_] >= '0' && s_[p_] <= '9') fail("leading zero in a number");
        } else {
            while (p_ < s_.size() && s_[p_] >= '0' && s_[p_] <= '9') ++p_;
        }
        size_t int_end = p_;
        bool integral = true;
        if (p_ < s_.size() && s_[p_] == '.') {
            integral = false;
            ++p_;
            if (p_ >= s_.size() || !(s_[p_] >= '0' && s_[p_] <= '9')) fail("a digit must follow '.'");
            while (p_ < s_.size() && s_[p_] >= '0' && s_[p_] <= '9') ++p_;
        }
        if (p_ < s_.size() && (s_[p_] == 'e' || s_[p_] == 'E')) {
            integral = false;
            ++p_;
            if (p_ < s_.size() && (s_[p_] == '+' || s_[p_] == '-')) ++p_;
            if (p_ >= s_.size() || !(s_[p_] >= '0' && s_[p_] <= '9')) fail("a digit must follow the exponent");
            while (p_ < s_.size() && s_[p_] >= '0' && s_[p_] <= '9') ++p_;
        }
        size_t len = p_ - start;
        if (integral) {
            size_t nd = int_end - start - (neg ? 1 : 0);
            if (nd <= 18) {
                int64_t v = 0;
                for (size_t i = start + (neg ? 1 : 0); i < int_end; ++i) v = v * 10 + (s_[i] - '0');
                Item& it = t_.items[push(Kind::Int)];
                it.a = (uint64_t)(neg ? -v : v);
                return;
            }
            int64_t v;
            auto r = std::from_chars(s_.data() + start, s_.data() + int_end, v);
            if (r.ec == std::errc()) {
                Item& it = t_.items[push(Kind::Int)];
                it.a = (uint64_t)v;
                return;
            }
            Item& it = t_.items[push(Kind::BigInt)];
            it.off = base_ + start;
            it.len = len;
            return;
        }
        Item& it = t_.items[push(Kind::Number)];
        it.off = base_ + start;
        it.len = len;
    }

    static int hex(char c) {
        if (c >= '0' && c <= '9') return c - '0';
        if (c >= 'a' && c <= 'f') return c - 'a' + 10;
        if (c >= 'A' && c <= 'F') return c - 'A' + 10;
        return -1;
    }
    unsigned u4(size_t at) const {
        if (at + 4 > s_.size()) { const_cast<JsonParser*>(this)->p_ = at; fail("truncated \\u escape"); }
        unsigned v = 0;
        for (size_t k = 0; k < 4; ++k) {
            int h = hex(s_[at + k]);
            if (h < 0) { const_cast<JsonParser*>(this)->p_ = at + k; fail("invalid \\u escape"); }
            v = v * 16 + (unsigned)h;
        }
        return v;
    }
    static void put_utf8(std::string& out, unsigned cp) {
        if (cp < 0x80) out += (char)cp;
        else if (cp < 0x800) { out += (char)(0xC0 | (cp >> 6)); out += (char)(0x80 | (cp & 0x3F)); }
        else if (cp < 0x10000) {
            out += (char)(0xE0 | (cp >> 12));
            out += (char)(0x80 | ((cp >> 6) & 0x3F));
            out += (char)(0x80 | (cp & 0x3F));
        } else {
            out += (char)(0xF0 | (cp >> 18));
            out += (char)(0x80 | ((cp >> 12) & 0x3F));
            out += (char)(0x80 | ((cp >> 6) & 0x3F));
            out += (char)(0x80 | (cp & 0x3F));
        }
    }

    void string() {
        size_t start = ++p_;  // after the quote
        bool ascii = true;
        // fast scan: plain characters
        while (p_ < s_.size()) {
            unsigned char c = (unsigned char)s_[p_];
            if (c == '"' || c == '\\' || c < 0x20) break;
            if (c >= 0x80) ascii = false;
            ++p_;
        }
        if (p_ >= s_.size()) fail("unterminated string");
        if (s_[p_] == '"') {
            std::string_view body = s_.substr(start, p_ - start);
            if (!ascii) {
                size_t bad = 0;
                if (!valid_utf8(body, &bad)) { p_ = start + bad; fail("invalid UTF-8 in a string"); }
            }
            Item& it = t_.items[push(Kind::String)];
            it.off = base_ + start;
            it.len = p_ - start;
            ++p_;
            return;
        }
        // with escapes: copy into the arena
        std::string out(s_.substr(start, p_ - start));
        size_t from = start;
        for (;;) {
            if (p_ >= s_.size()) fail("unterminated string");
            unsigned char c = (unsigned char)s_[p_];
            if (c == '"') break;
            if (c < 0x20) fail("unescaped control character in a string");
            if (c == '\\') {
                if (p_ + 1 >= s_.size()) fail("unterminated string");
                char e = s_[p_ + 1];
                switch (e) {
                    case '"': out += '"'; break;
                    case '\\': out += '\\'; break;
                    case '/': out += '/'; break;
                    case 'b': out += '\b'; break;
                    case 'f': out += '\f'; break;
                    case 'n': out += '\n'; break;
                    case 'r': out += '\r'; break;
                    case 't': out += '\t'; break;
                    case 'u': {
                        unsigned cp = u4(p_ + 2);
                        size_t adv = 6;
                        if (cp >= 0xD800 && cp <= 0xDBFF) {
                            if (p_ + 7 < s_.size() && s_[p_ + 6] == '\\' && s_[p_ + 7] == 'u') {
                                unsigned lo = u4(p_ + 8);
                                if (lo < 0xDC00 || lo > 0xDFFF) fail("unpaired surrogate in a \\u escape");
                                cp = 0x10000 + ((cp - 0xD800) << 10) + (lo - 0xDC00);
                                adv = 12;
                            } else {
                                fail("unpaired surrogate in a \\u escape");
                            }
                        } else if (cp >= 0xDC00 && cp <= 0xDFFF) {
                            fail("unpaired surrogate in a \\u escape");
                        }
                        put_utf8(out, cp);
                        p_ += adv;
                        continue;
                    }
                    default: ++p_; fail("invalid escape");
                }
                p_ += 2;
                continue;
            }
            // a run of plain characters
            size_t run = p_;
            while (p_ < s_.size()) {
                unsigned char d = (unsigned char)s_[p_];
                if (d == '"' || d == '\\' || d < 0x20) break;
                ++p_;
            }
            std::string_view piece = s_.substr(run, p_ - run);
            size_t bad = 0;
            if (!valid_utf8(piece, &bad)) { p_ = run + bad; fail("invalid UTF-8 in a string"); }
            out.append(piece);
        }
        (void)from;
        if (!ascii) {
            size_t bad = 0;
            std::string_view head = s_.substr(start, std::min(out.size(), p_ - start));
            (void)head;
            if (!valid_utf8(out, &bad)) fail("invalid UTF-8 in a string");
        }
        Item& it = t_.items[push(Kind::String)];
        it.in_arena = true;
        it.off = t_.arena.size();
        it.len = out.size();
        t_.arena += out;
        ++p_;
    }

    std::string_view s_;
    std::string_view full_{};
    Tape& t_;
    const JsonReadOptions& o_;
    size_t base_;
    bool lines_;
    size_t p_ = 0;
};

}  // namespace

Tape parse_json(std::string_view input, const JsonReadOptions& opts) {
    Tape t;
    t.input = input;
    size_t start = 0;
    if (input.size() >= 3 && (unsigned char)input[0] == 0xEF && (unsigned char)input[1] == 0xBB &&
        (unsigned char)input[2] == 0xBF)
        start = 3;
    t.items.reserve(std::min<size_t>(input.size() / 4 + 16, size_t(1) << 26));
    JsonParser p(input, t, opts);
    p.value(start);
    p.ws();
    if (p.pos() != input.size()) p.fail("unexpected text after the value");
    return t;
}

namespace {

// Parse the records of lines [from, to) of input into one tape (an array of them).
Tape parse_block(std::string_view input, size_t from, size_t to, const JsonReadOptions& opts) {
    Tape t;
    t.input = input;
    t.items.push_back(Item{Kind::Array});
    size_t pos = from;
    while (pos < to) {
        size_t eol = input.find('\n', pos);
        if (eol == std::string_view::npos || eol > to) eol = to;
        std::string_view line = input.substr(pos, eol - pos);
        size_t k = 0;
        while (k < line.size() && is_ws(line[k])) ++k;
        if (k < line.size()) {
            JsonParser p(line, t, opts, pos, true);
            p.set_full(input);
            size_t after = p.value(0);
            (void)after;
            p.ws();
            if (p.pos() != line.size()) p.fail("unexpected text after the record (one JSON value per line)");
            t.items[0].a++;
        }
        pos = eol + 1;
    }
    t.items[0].end = t.items.size();
    return t;
}

}  // namespace

std::vector<Tape> parse_json_lines(std::string_view input, const JsonReadOptions& opts, int threads) {
    size_t start = 0;
    if (input.size() >= 3 && (unsigned char)input[0] == 0xEF && (unsigned char)input[1] == 0xBB &&
        (unsigned char)input[2] == 0xBF)
        start = 3;
    if (opts.lenient) {
        JsonReadOptions strict_lines = opts;  // comments could span lines: keep lenient values but per line
        (void)strict_lines;
    }
    size_t n = input.size();
    int k = threads <= 1 || n < (size_t(1) << 20) ? 1 : std::min(threads, (int)(n >> 19));
    std::vector<size_t> cuts{start};
    for (int i = 1; i < k; ++i) {
        size_t c = start + (n - start) * (size_t)i / (size_t)k;
        size_t e = input.find('\n', c);
        if (e == std::string_view::npos) break;
        if (e + 1 > cuts.back()) cuts.push_back(e + 1);
    }
    cuts.push_back(n);
    std::vector<Tape> out(cuts.size() - 1);
    if (out.size() == 1) {
        out[0] = parse_block(input, cuts[0], cuts[1], opts);
        return out;
    }
    std::vector<std::exception_ptr> errors(out.size());
    std::vector<std::thread> pool;
    for (size_t i = 0; i < out.size(); ++i)
        pool.emplace_back([&, i] {
            try {
                out[i] = parse_block(input, cuts[i], cuts[i + 1], opts);
            } catch (...) {
                errors[i] = std::current_exception();
            }
        });
    for (auto& th : pool) th.join();
    for (auto& e : errors)
        if (e) std::rethrow_exception(e);  // the first block with an error: the earliest error position
    return out;
}

// ---------------------------------------------------------------- the writer

namespace {

class JsonWriter : public Emitter {
public:
    explicit JsonWriter(const JsonWriteOptions& o) : o_(o) {}

    void null() override { pre(); out_ += "null"; }
    void boolean(bool v) override { pre(); out_ += v ? "true" : "false"; }
    void int64(int64_t v) override {
        pre();
        char buf[24];
        auto r = std::to_chars(buf, buf + sizeof buf, v);
        out_.append(buf, r.ptr);
    }
    void bigint(std::string_view d) override { pre(); out_ += d; }
    void float64(double v) override {
        if (!std::isfinite(v)) {
            if (!o_.allow_nonfinite)
                throw type_error("JSON has no NaN or Infinity (value " + format_double(v) +
                                 "); use \"NonFinite\" -> \"Null\" or \"Literal\"");
            pre();
            out_ += std::isnan(v) ? "NaN" : (v > 0 ? "Infinity" : "-Infinity");
            return;
        }
        pre();
        out_ += format_double(v);
    }
    void decimal(std::string_view t) override { pre(); out_ += t; }
    void rational(std::string_view, std::string_view) override {
        throw type_error("JSON has no exact rationals: the writer received one");
    }
    void string(std::string_view s) override { pre(); quote(s); }
    void bytes(std::string_view) override { throw type_error("JSON has no byte strings"); }
    void begin_array(size_t) override { pre(); out_ += '['; stack_.push_back({false, 0}); }
    void end_array() override { close(']'); }
    void begin_object(size_t) override { pre(); out_ += '{'; stack_.push_back({true, 0}); }
    void end_object() override { close('}'); }
    void tag(uint64_t) override {}  // JSON has no tags: the value is written alone
    void simple(uint8_t) override { throw type_error("JSON has no CBOR simple values (undefined)"); }
    void ext(int8_t, std::string_view) override { throw type_error("JSON has no MessagePack extensions"); }
    std::string take() override { return std::move(out_); }

private:
    struct Level { bool object; size_t n; };

    void newline(size_t depth) {
        out_ += '\n';
        out_.append(depth * (size_t)o_.indent, ' ');
    }
    void pre() {
        if (stack_.empty()) return;
        Level& l = stack_.back();
        bool is_key = l.object && l.n % 2 == 0;
        if (l.object && !is_key) {
            out_ += o_.indent >= 0 ? ": " : ":";
        } else {
            if (l.n > 0) out_ += ',';
            if (o_.indent >= 0) newline(stack_.size());
        }
        l.n++;
    }
    void close(char c) {
        Level l = stack_.back();
        stack_.pop_back();
        if (o_.indent >= 0 && l.n > 0) newline(stack_.size());
        out_ += c;
    }
    void quote(std::string_view s) {
        static const char* hexd = "0123456789abcdef";
        out_ += '"';
        size_t i = 0, n = s.size();
        while (i < n) {
            size_t run = i;
            while (i < n) {
                unsigned char c = (unsigned char)s[i];
                if (c < 0x20 || c == '"' || c == '\\' || (o_.ensure_ascii && c >= 0x80)) break;
                ++i;
            }
            out_.append(s.data() + run, i - run);
            if (i >= n) break;
            unsigned char c = (unsigned char)s[i];
            switch (c) {
                case '"': out_ += "\\\""; ++i; continue;
                case '\\': out_ += "\\\\"; ++i; continue;
                case '\n': out_ += "\\n"; ++i; continue;
                case '\r': out_ += "\\r"; ++i; continue;
                case '\t': out_ += "\\t"; ++i; continue;
                case '\b': out_ += "\\b"; ++i; continue;
                case '\f': out_ += "\\f"; ++i; continue;
                default: break;
            }
            unsigned cp;
            if (c < 0x80) { cp = c; ++i; }
            else {
                size_t len = (c & 0xE0) == 0xC0 ? 2 : (c & 0xF0) == 0xE0 ? 3 : 4;
                cp = c & (len == 2 ? 0x1F : len == 3 ? 0x0F : 0x07);
                for (size_t k = 1; k < len && i + k < n; ++k) cp = (cp << 6) | ((unsigned char)s[i + k] & 0x3F);
                i += len;
            }
            auto u = [&](unsigned v) {
                out_ += "\\u";
                for (int sh = 12; sh >= 0; sh -= 4) out_ += hexd[(v >> sh) & 0xF];
            };
            if (cp >= 0x10000) {
                cp -= 0x10000;
                u(0xD800 + (cp >> 10));
                u(0xDC00 + (cp & 0x3FF));
            } else {
                u(cp);
            }
        }
        out_ += '"';
    }

    JsonWriteOptions o_;
    std::string out_;
    std::vector<Level> stack_;
};

}  // namespace

std::unique_ptr<Emitter> json_writer(const JsonWriteOptions& opts) { return std::make_unique<JsonWriter>(opts); }

}  // namespace wolfsymb::dataio
