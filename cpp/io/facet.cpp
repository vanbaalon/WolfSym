// FacetIR projections: lexers, parsers and printers for the generic tree.
// Grammar and precedences follow FacetIR docs/spec.md §4-§9.
#include "io/facet.hpp"

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstring>
#include <map>
#include <set>
#include <sstream>

#include "core/error.hpp"
#include "core/utf8.hpp"

namespace wolfsymb::facet {

// ---------------------------------------------------------------- constructors

static Ref make_atom(Tag t, std::string v) {
    auto n = std::make_shared<Node>();
    n->tag = t;
    n->text = std::move(v);
    return n;
}

Ref sym(std::string name) { return make_atom(Tag::Sym, std::move(name)); }
Ref integer(std::string value) { return make_atom(Tag::Int, std::move(value)); }
Ref rat(std::string value) { return make_atom(Tag::Rat, std::move(value)); }
Ref real(std::string value) { return make_atom(Tag::Real, std::move(value)); }
Ref str(std::string value) { return make_atom(Tag::Str, std::move(value)); }

Ref compound(std::string head, std::vector<Ref> args, std::vector<std::pair<std::string, Ref>> attrs) {
    std::sort(attrs.begin(), attrs.end(), [](auto& a, auto& b) { return a.first < b.first; });
    for (size_t i = 1; i < attrs.size(); ++i)
        if (attrs[i].first == attrs[i - 1].first) throw ParseError("duplicate attribute :" + attrs[i].first);
    auto n = std::make_shared<Node>();
    n->tag = Tag::Compound;
    n->text = std::move(head);
    n->args = std::move(args);
    n->attrs = std::move(attrs);
    return n;
}

bool same_tree(const Ref& a, const Ref& b) {
    if (a == b) return true;
    if (a->tag != b->tag || a->text != b->text || a->args.size() != b->args.size() ||
        a->attrs.size() != b->attrs.size())
        return false;
    for (size_t i = 0; i < a->args.size(); ++i)
        if (!same_tree(a->args[i], b->args[i])) return false;
    for (size_t i = 0; i < a->attrs.size(); ++i)
        if (a->attrs[i].first != b->attrs[i].first || !same_tree(a->attrs[i].second, b->attrs[i].second))
            return false;
    return true;
}

bool is_root_node(const Node& r) {
    if (r.tag != Tag::Compound || r.text != "root" || !r.attrs.empty() || r.args.size() < 4) return false;
    for (auto& a : r.args)
        if (a->tag != Tag::Int) return false;
    const std::string& k = r.args[0]->text;
    return !k.empty() && k[0] != '-' && k != "0";
}

bool is_root_call(const Ref& r) { return is_root_node(*r); }

namespace {
bool scan_roots(const Ref& r, std::set<std::string>& syms) {
    bool found = false;
    if (r->tag == Tag::Sym) syms.insert(r->text);
    if (r->tag != Tag::Compound) return false;
    if (is_root_node(*r)) found = true;
    for (auto& a : r->args) found = scan_roots(a, syms) || found;
    for (auto& kv : r->attrs) found = scan_roots(kv.second, syms) || found;
    return found;
}
}  // namespace

std::string root_placeholder(const Ref& tree) {
    std::set<std::string> syms;
    if (!scan_roots(tree, syms)) return "x";
    for (const char* c : {"x", "y", "z", "t", "u", "v", "w"})
        if (!syms.count(c)) return c;
    for (int i = 1;; ++i) {
        std::string c = "x" + std::to_string(i);
        if (!syms.count(c)) return c;
    }
}

std::string root_poly_node(const Node& call, const std::string& var, bool latex) {
    const auto& a = call.args;
    std::string out;
    for (long i = (long)a.size() - 1; i >= 1; --i) {
        long deg = i - 1;
        std::string c = a[(size_t)i]->text;
        if (c == "0") continue;
        bool neg = c[0] == '-';
        std::string mag = neg ? c.substr(1) : c;
        bool unit = mag == "1" && deg > 0;
        std::string term = unit ? "" : mag;
        if (deg > 0) {
            if (!unit && !latex) term += "*";
            term += var;
            if (deg > 1) term += latex ? "^{" + std::to_string(deg) + "}" : "^" + std::to_string(deg);
        }
        if (out.empty()) out = (neg ? "-" : "") + term;
        else out += (neg ? " - " : " + ") + term;
    }
    return out.empty() ? "0" : out;
}

std::string root_poly_text(const Ref& call, const std::string& var, bool latex) {
    return root_poly_node(*call, var, latex);
}

namespace {

constexpr size_t kMaxInput = 64u << 20;  // 64 MB
constexpr int kMaxDepth = 4000;

[[noreturn]] void fail(const std::string& what, size_t pos) {
    throw ParseError(what + " at offset " + std::to_string(pos));
}

std::string json_escape(const std::string& s) {
    std::string out = "\"";
    for (unsigned char c : s) {
        switch (c) {
            case '"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\n': out += "\\n"; break;
            case '\t': out += "\\t"; break;
            case '\r': out += "\\r"; break;
            case '\b': out += "\\b"; break;
            case '\f': out += "\\f"; break;
            default:
                if (c < 0x20) {
                    char buf[8];
                    std::snprintf(buf, sizeof buf, "\\u%04x", c);
                    out += buf;
                } else {
                    out += (char)c;
                }
        }
    }
    return out + "\"";
}

// Reads a JSON string starting at in[i] == '"'; advances i past the quote.
std::string read_json_string(const std::string& in, size_t& i) {
    size_t start = i++;
    std::string out;
    while (i < in.size() && in[i] != '"') {
        char c = in[i++];
        if (c != '\\') { out += c; continue; }
        if (i >= in.size()) fail("unterminated string", start);
        char e = in[i++];
        switch (e) {
            case '"': out += '"'; break;
            case '\\': out += '\\'; break;
            case '/': out += '/'; break;
            case 'n': out += '\n'; break;
            case 't': out += '\t'; break;
            case 'r': out += '\r'; break;
            case 'b': out += '\b'; break;
            case 'f': out += '\f'; break;
            case 'u': {
                if (i + 4 > in.size()) fail("bad \\u escape", i);
                unsigned v = std::stoul(in.substr(i, 4), nullptr, 16);
                i += 4;
                if (v < 0x80) out += (char)v;
                else if (v < 0x800) { out += (char)(0xC0 | (v >> 6)); out += (char)(0x80 | (v & 0x3F)); }
                else { out += (char)(0xE0 | (v >> 12)); out += (char)(0x80 | ((v >> 6) & 0x3F)); out += (char)(0x80 | (v & 0x3F)); }
                break;
            }
            default: fail("bad escape", i - 1);
        }
    }
    if (i >= in.size()) fail("unterminated string", start);
    ++i;
    return out;
}

// ---------------------------------------------------------------- surface/strict lexer

enum class T { Ident, Int, Real, Str, Op, End };
struct Tok {
    T t;
    std::string s;
    size_t pos;
    bool space = false;  // whitespace (or a comment) precedes the token
};

bool ident_start(char c) { return ascii_alpha(c) || c == '_' || c == '?' || c == '\\'; }
bool ident_cont(char c) { return ascii_alpha(c) || ascii_digit(c) || c == '_' || c == '?' || c == '\\'; }

std::vector<Tok> lex(const std::string& in) {
    if (in.size() > kMaxInput) throw ParseError("input too large");
    static const char* multi[] = {"===", "...?", "...", "::", ":=", "~>", "~=", "=>", "|->", "|>",
                                  "->", "..", ">=", "<=", "!=", ".(", "//", "/.", "&&", "||"};
    std::vector<Tok> out;
    size_t i = 0, n = in.size();
    while (true) {
        // whitespace and comments
        size_t before_ws = i;
        while (i < n) {
            if (std::isspace((unsigned char)in[i])) { ++i; continue; }
            if (in[i] == '#') {
                if (i + 1 < n && in[i + 1] == '|') {
                    size_t start = i;
                    int depth = 0;
                    while (i < n) {
                        if (in.compare(i, 2, "#|") == 0) { ++depth; i += 2; }
                        else if (in.compare(i, 2, "|#") == 0) { --depth; i += 2; if (depth == 0) break; }
                        else ++i;
                    }
                    if (depth != 0) fail("unterminated block comment", start);
                    continue;
                }
                while (i < n && in[i] != '\n') ++i;  // line comment (and #: doc sugar)
                continue;
            }
            break;
        }
        if (i >= n) break;
        size_t start = i;
        bool space = start > before_ws || start == 0;
        char c = in[i];
        if (std::isdigit((unsigned char)c) || (c == '-' && i + 1 < n && std::isdigit((unsigned char)in[i + 1]))) {
            if (c == '-') ++i;
            while (i < n && std::isdigit((unsigned char)in[i])) ++i;
            if (i + 1 < n && in[i] == '.' && in[i + 1] != '.' && std::isdigit((unsigned char)in[i + 1])) {
                ++i;
                while (i < n && std::isdigit((unsigned char)in[i])) ++i;
                out.push_back({T::Real, in.substr(start, i - start), start, space});
            } else {
                out.push_back({T::Int, in.substr(start, i - start), start, space});
            }
            continue;
        }
        // Unicode constants and operator aliases (§4.2.1)
        {
            static const struct { const char* glyph; T t; const char* as; } uni[] = {
                {"\xCF\x80", T::Ident, "pi"},  {"\xE2\x88\x9E", T::Ident, "inf"}, {"\xE2\x85\x88", T::Ident, "I"},
                {"\xE2\x86\x92", T::Op, "->"}, {"\xE2\x86\xA6", T::Op, "|->"},  {"\xE2\x89\xA4", T::Op, "<="},
                {"\xE2\x89\xA5", T::Op, ">="}, {"\xE2\x89\xA0", T::Op, "!="},
                {"\xE2\x9F\xB6", T::Op, "->"},   // ⟶
                {"\xE2\xA9\xBD", T::Op, "<="},   // ⩽
                {"\xE2\xA9\xBE", T::Op, ">="},   // ⩾
                {"\xE2\x89\x94", T::Op, ":="},   // ≔
                {"\xC3\x97", T::Op, "*"},        // ×
                {"\xC2\xB7", T::Op, "*"},        // · (middle dot)
                {"\xE2\x8B\x85", T::Op, "*"},    // ⋅ (dot operator)
                {"\xC3\xB7", T::Op, "/"},        // ÷
                {"\xE2\x88\x92", T::Op, "-"},    // − (minus sign)
                {"\xE2\x88\xA7", T::Op, "&&"},   // ∧
                {"\xE2\x88\xA8", T::Op, "||"},   // ∨
                {"\xC2\xAC", T::Op, "!"},        // ¬
                {"\xE2\x88\x88", T::Op, "\xE2\x88\x88"},  // ∈: element(a, b)
                {"\xE2\x80\xB2", T::Op, "'"},    // ′ (prime): u′(x)
                {"\xE2\x88\x82", T::Ident, "diff"},       // ∂
                {"\xE2\x88\x91", T::Ident, "sum"},        // ∑
                {"\xE2\x88\x8F", T::Ident, "product"},    // ∏
                {"\xE2\x88\xAB", T::Ident, "integrate"},  // ∫
                {"\xE2\x84\x9D", T::Ident, "Reals"},      // ℝ
                {"\xE2\x84\x82", T::Ident, "Complexes"},  // ℂ
                {"\xE2\x84\xA4", T::Ident, "Integers"},   // ℤ
                {"\xE2\x84\x9A", T::Ident, "Rationals"},  // ℚ
                {"\xE2\x84\x99", T::Ident, "Primes"},     // ℙ
            };
            bool hit = false;
            for (const auto& u : uni) {
                size_t len = std::strlen(u.glyph);
                if (in.compare(i, len, u.glyph) == 0) {
                    out.push_back({u.t, u.as, start, space});
                    i += len;
                    hit = true;
                    break;
                }
            }
            if (hit) continue;
            // ″ ‴: second and third primes
            if (in.compare(i, 3, "\xE2\x80\xB3") == 0 || in.compare(i, 3, "\xE2\x80\xB4") == 0) {
                int k = in[i + 2] == '\xB3' ? 2 : 3;
                for (int j = 0; j < k; ++j) out.push_back({T::Op, "'", start, j == 0 && space});
                i += 3;
                continue;
            }
            // √x, ∛x, ∜x: prefix roots of the following operand
            if (in.compare(i, 3, "\xE2\x88\x9A") == 0 || in.compare(i, 3, "\xE2\x88\x9B") == 0 ||
                in.compare(i, 3, "\xE2\x88\x9C") == 0) {
                const char kind = in[i + 2];
                out.push_back({T::Op, kind == '\x9A' ? "\xE2\x88\x9A" : kind == '\x9B' ? "\xE2\x88\x9B" : "\xE2\x88\x9C",
                               start, space});
                i += 3;
                continue;
            }
            // x², x⁻¹, xⁿ: superscript exponents, x^2, x^-1 and x^n
            {
                std::string digits;
                bool neg = false, letter_n = false;
                size_t j = i;
                while (j < n) {
                    uint32_t cp = 0;
                    size_t len = utf8_decode(in, j, cp);
                    if (!len) break;
                    int d = cp == 0x2070 ? 0 : cp == 0x00B9 ? 1 : cp == 0x00B2 ? 2 : cp == 0x00B3 ? 3
                          : (cp >= 0x2074 && cp <= 0x2079) ? (int)(cp - 0x2070) : -1;
                    if (d >= 0 && !letter_n) digits += (char)('0' + d);
                    else if (cp == 0x207B && digits.empty() && !neg && j == i) neg = true;
                    else if (cp == 0x207A && digits.empty() && j == i) {}
                    else if (cp == 0x207F && digits.empty() && j == i + (neg ? 3 : 0)) letter_n = true;
                    else break;
                    j += len;
                }
                if (!digits.empty() || letter_n) {
                    out.push_back({T::Op, "^", start, false});
                    if (letter_n) {
                        if (neg) out.push_back({T::Op, "-", start, false});
                        out.push_back({T::Ident, "n", start, false});
                    } else {
                        out.push_back({T::Int, (neg ? "-" : "") + digits, start, false});
                    }
                    i = j;
                    continue;
                }
            }
            // °: degrees, a factor pi/180
            if (in.compare(i, 2, "\xC2\xB0") == 0) {
                for (const char* s : {"*", "(", "pi", "/", "180", ")"})
                    out.push_back({std::isdigit((unsigned char)s[0]) ? T::Int : std::isalpha((unsigned char)s[0]) ? T::Ident : T::Op,
                                   s, start, false});
                i += 2;
                continue;
            }
            // ½ ⅓ ¼ ...: vulgar fractions, as the parenthesised rational
            {
                uint32_t cp = 0;
                size_t len = utf8_decode(in, i, cp);
                static const struct { uint32_t cp; const char* num; const char* den; } fr[] = {
                    {0x00BD, "1", "2"},  {0x2153, "1", "3"}, {0x2154, "2", "3"}, {0x00BC, "1", "4"}, {0x00BE, "3", "4"},
                    {0x2155, "1", "5"},  {0x2156, "2", "5"}, {0x2157, "3", "5"}, {0x2158, "4", "5"}, {0x2159, "1", "6"},
                    {0x215A, "5", "6"},  {0x2150, "1", "7"}, {0x215B, "1", "8"}, {0x215C, "3", "8"}, {0x215D, "5", "8"},
                    {0x215E, "7", "8"},  {0x2151, "1", "9"}, {0x2152, "1", "10"},
                };
                bool found = false;
                if (len)
                    for (const auto& f : fr)
                        if (f.cp == cp) {
                            out.push_back({T::Op, "(", start, space});
                            out.push_back({T::Int, f.num, start, false});
                            out.push_back({T::Op, "/", start, false});
                            out.push_back({T::Int, f.den, start, false});
                            out.push_back({T::Op, ")", start, false});
                            i += len;
                            found = true;
                            break;
                        }
                if (found) continue;
            }
            // ℏ is the same identifier as ħ
            if (in.compare(i, 3, "\xE2\x84\x8F") == 0) {
                std::string name = "\xC4\xA7";
                i += 3;
                while (i < n) {
                    if (ident_cont(in[i])) { name += in[i++]; continue; }
                    size_t u = utf8_continuation_len(in, i);
                    if (!u) break;
                    name += in.substr(i, u);
                    i += u;
                }
                out.push_back({T::Ident, name, start, space});
                continue;
            }
            // non-breaking and thin spaces separate tokens like ASCII space
            if (in.compare(i, 2, "\xC2\xA0") == 0 || in.compare(i, 3, "\xE2\x80\x89") == 0 ||
                in.compare(i, 3, "\xE2\x80\xAF") == 0) {
                i += (unsigned char)in[i] == 0xC2 ? 2 : 3;
                continue;
            }
            if (in.compare(i, 3, "\xE2\x84\xAF") == 0 || in.compare(i, 3, "\xE2\x85\x87") == 0) {
                // ℯ, ⅇ: Euler's number, written exp(1) (the name e stays free for variables)
                out.push_back({T::Ident, "exp", start, space});
                out.push_back({T::Op, "(", start, false});
                out.push_back({T::Int, "1", start, false});
                out.push_back({T::Op, ")", start, false});
                i += 3;
                continue;
            }
        }
        if (ident_start(c) || utf8_letter_len(in, i)) {
            while (i < n) {
                if (ident_cont(in[i])) { ++i; continue; }
                size_t u = utf8_continuation_len(in, i);
                if (!u) break;
                i += u;
            }
            if (in.compare(i, 4, "...?") == 0) i += 4;
            else if (in.compare(i, 3, "...") == 0) i += 3;
            out.push_back({T::Ident, utf8_nfc_identifier(in.substr(start, i - start)), start, space});
            continue;
        }
        if (c == '"') {
            std::string s = read_json_string(in, i);
            out.push_back({T::Str, s, start, space});
            continue;
        }
        bool matched = false;
        for (const char* m : multi) {
            size_t len = std::char_traits<char>::length(m);
            if (in.compare(i, len, m) == 0) {
                out.push_back({T::Op, m, start, space});
                i += len;
                matched = true;
                break;
            }
        }
        if (matched) continue;
        if (std::string("()[]{},;:|+-*/^@=<>._\\'!").find(c) != std::string::npos) {
            out.push_back({T::Op, std::string(1, c), start, space});
            ++i;
            continue;
        }
        fail(std::string("unexpected character '") + c + "'", i);
    }
    out.push_back({T::End, "", n});
    return out;
}

struct BinOp {
    int prec;
    bool right;
    const char* head;
};

const std::map<std::string, BinOp>& binops() {
    static const std::map<std::string, BinOp> t = {
        {"@", {10, false, "@"}},   {"|>", {10, false, "|>"}},  {"//", {12, false, "//"}},
        {"||", {20, false, "||"}}, {"&&", {27, false, "&&"}},  {"/.", {42, false, "/."}},
        {"=>", {20, false, "=>"}},
        {"~>", {20, false, "~>"}}, {"~=", {20, false, "~="}},  {":=", {25, false, ":="}},
        {"=", {30, false, "="}},   {"===", {30, false, "==="}}, {"!=", {30, false, "!="}},
        {">", {30, false, ">"}},   {"<", {30, false, "<"}},    {">=", {30, false, ">="}},
        {"<=", {30, false, "<="}}, {"\xE2\x88\x88", {30, false, "element"}},  // x ∈ Reals
        {"..", {35, false, "range"}}, {"|->", {40, true, "lam"}},
        {"->", {45, true, "->"}},  {"+", {50, false, "+"}},    {"-", {50, false, "-"}},
        {"*", {60, false, "*"}},   {"/", {60, false, "/"}},    {"^", {70, true, "^"}},
    };
    return t;
}

// ---------------------------------------------------------------- surface parser

class SurfaceParser {
public:
    explicit SurfaceParser(const std::string& in) : toks_(lex(in)) {}

    Ref parse() {
        if (peek().t == T::Ident && (peek().s == "rule" || peek().s == "goal") && toks_[pos_ + 1].t == T::Ident)
            fail("rule and goal declarations are not supported by WolfSymb", peek().pos);
        if (peek().t == T::End) fail("empty input", 0);
        Ref r = expr(0);
        if (peek().t != T::End) fail("unexpected '" + peek().s + "'", peek().pos);
        return r;
    }

private:
    const Tok& peek() const { return toks_[pos_]; }
    Tok next() { return toks_[pos_++]; }
    bool at_op(const char* s) const { return peek().t == T::Op && peek().s == s; }
    void expect(const char* s) {
        if (!at_op(s)) fail(std::string("expected '") + s + "'", peek().pos);
        ++pos_;
    }

    struct DepthGuard {
        int& d;
        explicit DepthGuard(int& x, size_t pos) : d(x) {
            if (++d > kMaxDepth) fail("expression nested too deeply", pos);
        }
        ~DepthGuard() { --d; }
    };

    // A token that starts a juxtaposed operand (implicit multiplication, FacetIR §5.5):
    // an identifier, a non-negative number or '('. After an operand '-' and '+' are binary.
    static bool starts_operand(const Tok& t) {
        if (t.t == T::Ident) return t.s != "rule" && t.s != "goal" && t.s != "when" && t.s != "with";
        if (t.t == T::Int || t.t == T::Real) return t.s[0] != '-';
        return t.t == T::Op && (t.s == "(" || is_root_glyph(t.s));
    }

    // √ ∛ ∜: prefix roots (2√2 is a product)
    static bool is_root_glyph(const std::string& s) {
        return s == "\xE2\x88\x9A" || s == "\xE2\x88\x9B" || s == "\xE2\x88\x9C";
    }

    Ref expr(int min_prec) {
        DepthGuard g(depth_, peek().pos);
        Ref left = primary();
        while (true) {
            const Tok& t = peek();
            std::string op;
            if (t.t == T::Ident && t.s == "with") {
                // e with (k := v, ...): a copy of an object with fields replaced (just above :=)
                const int prec = 26;
                if (prec < min_prec) break;
                ++pos_;
                expect("(");
                std::vector<Ref> a{left};
                for (const Ref& u : args_until(")")) {
                    if (!u->is(":=") || u->args.size() != 2 || u->args[0]->tag != Tag::Sym)
                        fail("with needs (name := value, ...)", t.pos);
                    a.push_back(u);
                }
                left = compound("with", a);
                continue;
            }
            if (t.t == T::Op && binops().count(t.s)) {
                op = t.s;
            } else if (t.t == T::Int && t.s[0] == '-') {
                // "x -1" and "x-1": after an operand the minus is binary.
                op = "-";
            } else if (starts_operand(t)) {
                // Juxtaposition: "2 x", "a b", "(a + b)(c - d)" at the precedence of '*'.
                const int prec = 60;
                if (prec < min_prec) break;
                Ref right = expr(prec + 1);
                left = compound("*", {left, right});
                continue;
            } else {
                break;
            }
            const BinOp& b = binops().at(op);
            if (b.prec < min_prec) break;
            if (t.t == T::Int) {
                toks_[pos_].s = t.s.substr(1);  // split "-1" into "-" and "1"
                toks_[pos_].pos += 1;
            } else {
                ++pos_;
            }
            // A lambda body extends over comparisons and logic (spec §5.4.1): x |-> x > 2 && x < 5.
            Ref right = expr(op == "|->" ? kLamBody : b.right ? b.prec : b.prec + 1);
            if ((op == "+" || op == "-") && run_long(left)) {
                // A long run of + and - becomes one n-ary sum (b - c as + neg(c)): a left-nested chain is as
                // deep as the number of terms and overflowed the stack in later passes for 10^5+ terms.
                std::vector<Ref> a;
                if (left->is("+") && left->attrs.empty()) a = left->args; else a.push_back(left);
                a.push_back(op == "-" ? compound("neg", {right}) : right);
                left = compound("+", a);
                continue;
            }
            left = combine(op, b, left, right);
        }
        return left;
    }

    // Short sums keep the binary tree (a + b, a - b); from 64 nested terms on the run is flattened.
    static bool run_long(const Ref& l) {
        int depth = 0;
        const Node* n = l.get();
        while (n && (n->text == "+" || n->text == "-") && n->is_compound() && n->attrs.empty() && n->args.size() >= 2 &&
               depth < 64) {
            if (n->text == "+" && n->args.size() > 2) return true;  // already flattened
            n = n->args[0].get();
            ++depth;
        }
        return depth >= 64;
    }

    Ref combine(const std::string& op, const BinOp& b, const Ref& l, const Ref& r) {
        if (op == "@") {
            // Context: attach as an attribute when the target is a compound and
            // the context has one argument (FacetIR §5.8).
            if (l->is_compound() && r->is_compound() && r->args.size() == 1 && r->attrs.empty() &&
                r->text != "subst") {
                auto attrs = l->attrs;
                attrs.push_back({r->text, r->args[0]});
                return compound(l->text, l->args, attrs);
            }
            if (r->is("subst")) {
                std::vector<Ref> a{l};
                a.insert(a.end(), r->args.begin(), r->args.end());
                return compound("subst", a);
            }
            return compound("@", {l, r});
        }
        if (op == "|->") {
            if (l->is("params")) {
                std::vector<Ref> a;
                for (auto& q : l->args) a.push_back(compound("binder", {q, sym("_")}));
                a.push_back(r);
                return compound("lam", a);
            }
            return compound("lam", {compound("binder", {l, sym("_")}), r});
        }
        return compound(b.head, {l, r});
    }

    std::vector<Ref> args_until(const char* close) {
        std::vector<Ref> out;
        if (at_op(close)) { ++pos_; return out; }
        while (true) {
            out.push_back(expr(0));
            if (at_op(",")) { ++pos_; continue; }
            expect(close);
            return out;
        }
    }

    Ref ident_atom(const std::string& name, size_t pos) {
        if (name[0] == '?') {
            std::string base = name.substr(1), kind = "one";
            if (base.size() > 4 && base.compare(base.size() - 4, 4, "...?") == 0) { base.resize(base.size() - 4); kind = "seq?"; }
            else if (base.size() > 3 && base.compare(base.size() - 3, 3, "...") == 0) { base.resize(base.size() - 3); kind = "seq"; }
            return compound("meta", {sym(base)}, {{"kind", sym(kind)}});
        }
        size_t u = name.find('_');
        if (u != std::string::npos && u > 0 && u + 1 < name.size())
            return compound("idx", {sym(name.substr(0, u)), compound("down", {sym(name.substr(u + 1))})});
        (void)pos;
        return sym(name);
    }

    // Prefix minus binds below '^' and above '*' (FacetIR §5.2): -x^2 is -(x^2).
    static constexpr int kNegPrec = 65;
    static constexpr int kLamBody = 20;
    static constexpr int kNotPrec = 28;

    Ref primary() {
        Tok t = next();
        switch (t.t) {
            case T::Int:
            case T::Real:
                if (t.s[0] == '-' && at_op("^")) {
                    // -2^2 is -(2^2): the literal's sign is a prefix minus here.
                    Ref mag = t.t == T::Int ? integer(t.s.substr(1)) : real(t.s.substr(1));
                    return compound("neg", {continue_from(mag, kNegPrec)});
                }
                return t.t == T::Int ? integer(t.s) : real(t.s);
            case T::Str: return str(t.s);
            case T::End: fail("unexpected end of input", t.pos);
            case T::Op:
                if (t.s == "(") {
                    Ref r = expr(0);
                    if (at_op(",")) {
                        // (x, y) |-> body: a parameter list
                        std::vector<Ref> params{r};
                        while (at_op(",")) { ++pos_; params.push_back(expr(0)); }
                        expect(")");
                        if (!at_op("|->")) fail("a parenthesised list must be followed by |->", t.pos);
                        for (auto& q : params)
                            if (q->tag != Tag::Sym) fail("lambda parameters must be identifiers", t.pos);
                        return compound("params", params);
                    }
                    expect(")");
                    return postfix_index(r);
                }
                if (t.s == "-") {
                    DepthGuard g(depth_, t.pos);
                    return compound("neg", {expr(kNegPrec)});
                }
                if (t.s == "!") {
                    // !p is not(p): above && and ||, below comparisons (!a = b is not(a = b))
                    DepthGuard g(depth_, t.pos);
                    return compound("not", {expr(kNotPrec)});
                }
                if (is_root_glyph(t.s)) {
                    // √x, √(x + 1), ∛x: the root of the next operand, binding tighter than ^ (√x^2 is (√x)^2)
                    DepthGuard g(depth_, t.pos);
                    Ref a = expr(binops().at("^").prec + 1);
                    if (t.s == "\xE2\x88\x9A") return compound("sqrt", {a});
                    const char* den = t.s == "\xE2\x88\x9B" ? "3" : "4";
                    return compound("^", {a, compound("/", {integer("1"), integer(den)})});
                }
                if (t.s == "{") return compound("list", args_until("}"));   // {a, b}: a list
                // Lenient: strict-style operator call such as +(x, y).
                if (binops().count(t.s) && at_op("(")) {
                    ++pos_;
                    return compound(binops().at(t.s).head, args_until(")"));
                }
                fail("unexpected '" + t.s + "'", t.pos);
            case T::Ident: {
                // A call, index or binder form needs the bracket right after the identifier;
                // with whitespace in between it is a juxtaposed product (FacetIR §5.5).
                const bool tight = !peek().space;
                if (tight && at_op("'")) return primed(t);
                if (tight && at_op("(")) { ++pos_; return postfix_index(compound(t.s, args_until(")"))); }
                if (tight && at_op("{")) { ++pos_; return compound(t.s, args_until("}")); }
                if (tight && at_op(".(")) { ++pos_; return compound("broadcast", {sym(t.s), compound("args", args_until(")"))}); }
                if (tight && at_op("[")) return postfix_index(bracket(t));
                return postfix_index(ident_atom(t.s, t.pos));
            }
        }
        fail("unexpected token", t.pos);
    }

    // f(x)[i, j] and (expr)[i]: '[' right after a call or a closing parenthesis indexes the result.
    // obj::m and obj::m(x, y): a member of an object (left associative: a::b::c is (a::b)::c).
    Ref postfix_index(Ref r) {
        while (true) {
            if (at_op("[") && !peek().space) {
                ++pos_;
                std::vector<Ref> a{r};
                std::vector<Ref> idx = args_until("]");
                a.insert(a.end(), idx.begin(), idx.end());
                r = compound("at", a);
            } else if (at_op("::")) {
                ++pos_;
                Tok m = next();
                if (m.t != T::Ident) fail("expected a member name after '::'", m.pos);
                Ref member = sym(m.s);
                if (at_op("(") && !peek().space) {
                    ++pos_;
                    member = compound(m.s, args_until(")"));
                }
                r = compound("::", {r, member});
            } else {
                return r;
            }
        }
    }

    // The rest of an expression whose first operand is already parsed (used for -2^2).
    Ref continue_from(Ref left, int min_prec) {
        while (at_op("^")) {
            const BinOp& b = binops().at("^");
            if (b.prec < min_prec) break;
            ++pos_;
            left = compound("^", {left, expr(b.prec)});
        }
        return left;
    }

    // u'(x), u''(x): derivatives of a one-argument call with respect to its argument.
    Ref primed(const Tok& head) {
        int order = 0;
        while (at_op("'") && !peek().space) { ++pos_; ++order; }
        if (!at_op("(") || peek().space) fail("a prime must be followed by a call u'(x)", head.pos);
        ++pos_;
        std::vector<Ref> args = args_until(")");
        if (args.size() != 1) fail("primes need a one-argument call; use diff[x](u(x, y))", head.pos);
        if (args[0]->tag != Tag::Sym) {
            // u'(0), u''(a + 1): the derivative evaluated at a point (Mathematica Derivative[k][u][a])
            return compound("fderiv", {sym(head.s), compound("seq", {integer(std::to_string(order))}), args[0]});
        }
        std::vector<Ref> d{compound(head.s, args)};
        for (int k = 0; k < order; ++k) d.push_back(args[0]);
        return compound("diff", d);
    }

    // ident '[' ... ']' followed by '(' body ')' is a binder form; otherwise
    // it is concrete indexed access (at v i ...).
    Ref bracket(const Tok& head) {
        ++pos_;  // '['
        std::vector<Ref> items;
        std::vector<Ref> domains;  // parallel: null for plain items
        if (!at_op("]")) {
            while (true) {
                Ref item = expr(0);
                Ref dom;
                if (at_op(":")) { ++pos_; dom = expr(0); }
                items.push_back(item);
                domains.push_back(dom);
                if (at_op(",")) { ++pos_; continue; }
                break;
            }
        }
        expect("]");
        if (!at_op("(") || peek().space) {
            // a binder form needs its '(' right after ']'; otherwise this is indexing
            std::vector<Ref> a{ident_atom(head.s, head.pos)};
            a.insert(a.end(), items.begin(), items.end());
            return postfix_index(compound("at", a));
        }
        ++pos_;
        Ref body = expr(0);
        expect(")");
        if (head.s == "diff") {
            // diff[x, y : 2](f): an integer after ':' repeats the variable
            std::vector<Ref> a{body};
            for (size_t k = 0; k < items.size(); ++k) {
                int times = 1;
                if (domains[k]) {
                    if (domains[k]->tag != Tag::Int || domains[k]->text[0] == '-')
                        fail("diff[x : n] needs a non-negative integer order", head.pos);
                    times = std::stoi(domains[k]->text);
                }
                for (int r = 0; r < times; ++r) a.push_back(items[k]);
            }
            if (a.size() == 1) return body;
            return compound("diff", a);
        }
        if (items.size() != 1) fail("binder forms take one variable", head.pos);
        Ref binder;
        if (domains[0]) binder = compound("binder", {items[0], domains[0]});
        else if (items[0]->is("->") && items[0]->args.size() == 2)
            binder = compound("binder", {items[0]->args[0], compound("approach", {items[0]->args[1]})});
        else fail("binder needs 'x : domain' or 'x -> target'", head.pos);
        return compound(head.s, {binder, body});
    }

    std::vector<Tok> toks_;
    size_t pos_ = 0;
    int depth_ = 0;
};

// ---------------------------------------------------------------- strict parser

class StrictParser {
public:
    explicit StrictParser(const std::string& in) : toks_(lex(in)) {}

    Ref parse() {
        Ref r = expr();
        if (toks_[pos_].t != T::End) fail("unexpected '" + toks_[pos_].s + "'", toks_[pos_].pos);
        return r;
    }

private:
    Ref expr() {
        if (++depth_ > kMaxDepth) fail("expression nested too deeply", toks_[pos_].pos);
        Tok t = toks_[pos_++];
        Ref r;
        bool callable = t.t == T::Ident || (t.t == T::Op && binops().count(t.s));
        if (callable && toks_[pos_].t == T::Op && toks_[pos_].s == "(") {
            ++pos_;
            std::string head = t.t == T::Op ? binops().at(t.s).head : t.s;
            std::vector<Ref> args;
            std::vector<std::pair<std::string, Ref>> attrs;
            if (!(toks_[pos_].t == T::Op && toks_[pos_].s == ")")) {
                while (true) {
                    const Tok& a = toks_[pos_];
                    const Tok& b = toks_[pos_ + 1];
                    if (a.t == T::Ident && b.t == T::Op && (b.s == "=" || b.s == "=>")) {
                        pos_ += 2;
                        if (b.s == "=>") {
                            // FacetIR prints attribute values without a space, so
                            // "key=>(...)" is key = >(...) and "key=>=(...)" is key = >=(...).
                            Tok& n = toks_[pos_];
                            if (n.t == T::Op && n.s == "=" && n.pos == b.pos + 2) n = Tok{T::Op, ">=", b.pos + 1};
                            else toks_[--pos_] = Tok{T::Op, ">", b.pos + 1};
                        }
                        attrs.push_back({a.s, expr()});
                    } else {
                        args.push_back(expr());
                    }
                    if (toks_[pos_].t == T::Op && toks_[pos_].s == ",") { ++pos_; continue; }
                    break;
                }
            }
            if (!(toks_[pos_].t == T::Op && toks_[pos_].s == ")")) fail("expected ')'", toks_[pos_].pos);
            ++pos_;
            if (head == "rat" && args.size() == 2 && attrs.empty() && args[0]->tag == Tag::Int &&
                args[1]->tag == Tag::Int)
                r = rat(args[0]->text + "/" + args[1]->text);
            else
                r = compound(head, args, attrs);
        } else {
            switch (t.t) {
                case T::Int: r = integer(t.s); break;
                case T::Real: r = real(t.s); break;
                case T::Str: r = str(t.s); break;
                case T::Ident: r = sym(t.s); break;
                default: fail("unexpected '" + t.s + "'", t.pos);
            }
        }
        --depth_;
        return r;
    }

    std::vector<Tok> toks_;
    size_t pos_ = 0;
    int depth_ = 0;
};

// ---------------------------------------------------------------- core parser

class CoreParser {
public:
    explicit CoreParser(const std::string& in) : in_(in) {
        if (in.size() > kMaxInput) throw ParseError("input too large");
    }

    Ref parse() {
        Ref r = expr();
        skip();
        if (i_ != in_.size()) fail("trailing input", i_);
        return r;
    }

private:
    void skip() {
        while (i_ < in_.size()) {
            if (std::isspace((unsigned char)in_[i_])) ++i_;
            else if (in_[i_] == ';') { while (i_ < in_.size() && in_[i_] != '\n') ++i_; }
            else break;
        }
    }

    std::string token() {
        size_t s = i_;
        while (i_ < in_.size() && !std::isspace((unsigned char)in_[i_]) && in_[i_] != '(' && in_[i_] != ')') ++i_;
        if (s == i_) fail("expected an atom", s);
        return in_.substr(s, i_ - s);
    }

    static bool all_digits(const std::string& s, size_t from) {
        if (from >= s.size()) return false;
        for (size_t k = from; k < s.size(); ++k)
            if (!std::isdigit((unsigned char)s[k])) return false;
        return true;
    }

    Ref atom(const std::string& t) {
        size_t sign = (t[0] == '-' && t.size() > 1) ? 1 : 0;
        if (all_digits(t, sign)) return integer(t);
        size_t slash = t.find('/');
        if (slash != std::string::npos && all_digits(t.substr(0, slash), sign) && all_digits(t, slash + 1)) {
            if (t.find_first_not_of('0', slash + 1) == std::string::npos) fail("zero denominator", i_);
            return rat(t);
        }
        size_t dot = t.find('.');
        if (dot != std::string::npos && all_digits(t.substr(0, dot), sign) && all_digits(t, dot + 1)) return real(t);
        return sym(t);
    }

    Ref expr() {
        if (++depth_ > kMaxDepth) fail("expression nested too deeply", i_);
        skip();
        if (i_ >= in_.size()) fail("unexpected end of input", i_);
        Ref r;
        if (in_[i_] == '(') {
            ++i_;
            skip();
            std::string head = token();
            std::vector<Ref> args;
            std::vector<std::pair<std::string, Ref>> attrs;
            while (true) {
                skip();
                if (i_ >= in_.size()) fail("unterminated list", i_);
                if (in_[i_] == ')') { ++i_; break; }
                if (in_[i_] == ':' && i_ + 1 < in_.size() && std::isalpha((unsigned char)in_[i_ + 1])) {
                    ++i_;
                    std::string key = token();
                    attrs.push_back({key, expr()});
                } else {
                    args.push_back(expr());
                }
            }
            r = compound(head, args, attrs);
        } else if (in_[i_] == '"') {
            r = str(read_json_string(in_, i_));
        } else if (in_[i_] == ')') {
            fail("unexpected ')'", i_);
        } else {
            r = atom(token());
        }
        --depth_;
        return r;
    }

    const std::string& in_;
    size_t i_ = 0;
    int depth_ = 0;
};

// ---------------------------------------------------------------- object (JSON) parser

class ObjectParser {
public:
    explicit ObjectParser(const std::string& in) : in_(in) {
        if (in.size() > kMaxInput) throw ParseError("input too large");
    }

    Ref parse() {
        Ref r = node();
        ws();
        if (i_ != in_.size()) fail("trailing input", i_);
        return r;
    }

private:
    struct JVal {
        enum K { Null, Bool, Num, Str, Arr, Obj } k = Null;
        std::string s;
        std::vector<JVal> arr;
        std::vector<std::pair<std::string, JVal>> obj;
        size_t pos = 0;
    };

    void ws() { while (i_ < in_.size() && std::isspace((unsigned char)in_[i_])) ++i_; }

    JVal value() {
        if (++depth_ > kMaxDepth) fail("JSON nested too deeply", i_);
        ws();
        JVal v;
        v.pos = i_;
        if (i_ >= in_.size()) fail("unexpected end of JSON", i_);
        char c = in_[i_];
        if (c == '{') {
            v.k = JVal::Obj;
            ++i_;
            ws();
            if (i_ < in_.size() && in_[i_] == '}') { ++i_; }
            else while (true) {
                ws();
                if (i_ >= in_.size() || in_[i_] != '"') fail("expected a key", i_);
                std::string key = read_json_string(in_, i_);
                ws();
                if (i_ >= in_.size() || in_[i_] != ':') fail("expected ':'", i_);
                ++i_;
                v.obj.push_back({key, value()});
                ws();
                if (i_ < in_.size() && in_[i_] == ',') { ++i_; continue; }
                if (i_ < in_.size() && in_[i_] == '}') { ++i_; break; }
                fail("expected ',' or '}'", i_);
            }
        } else if (c == '[') {
            v.k = JVal::Arr;
            ++i_;
            ws();
            if (i_ < in_.size() && in_[i_] == ']') { ++i_; }
            else while (true) {
                v.arr.push_back(value());
                ws();
                if (i_ < in_.size() && in_[i_] == ',') { ++i_; continue; }
                if (i_ < in_.size() && in_[i_] == ']') { ++i_; break; }
                fail("expected ',' or ']'", i_);
            }
        } else if (c == '"') {
            v.k = JVal::Str;
            v.s = read_json_string(in_, i_);
        } else if (in_.compare(i_, 4, "true") == 0 || in_.compare(i_, 5, "false") == 0 || in_.compare(i_, 4, "null") == 0) {
            v.k = in_[i_] == 'n' ? JVal::Null : JVal::Bool;
            i_ += in_[i_] == 'f' ? 5 : 4;
        } else {
            v.k = JVal::Num;
            size_t s = i_;
            while (i_ < in_.size() && (std::isdigit((unsigned char)in_[i_]) || std::strchr("+-.eE", in_[i_]))) ++i_;
            if (s == i_) fail("unexpected character in JSON", i_);
            v.s = in_.substr(s, i_ - s);
        }
        --depth_;
        return v;
    }

    static const JVal* field(const JVal& o, const char* key) {
        for (auto& [k, v] : o.obj)
            if (k == key) return &v;
        return nullptr;
    }

    Ref to_node(const JVal& v) {
        if (v.k != JVal::Obj) fail("expected a FacetIR object", v.pos);
        if (const JVal* a = field(v, "atom")) {
            const JVal* val = field(v, "value");
            if (a->k != JVal::Str || !val || val->k != JVal::Str) fail("atom needs string 'atom' and 'value'", v.pos);
            if (a->s == "sym") return sym(val->s);
            if (a->s == "int") return integer(val->s);
            if (a->s == "rat") return rat(val->s);
            if (a->s == "real") return real(val->s);
            if (a->s == "str") return str(val->s);
            fail("unknown atom kind '" + a->s + "'", v.pos);
        }
        const JVal* h = field(v, "head");
        if (!h || h->k != JVal::Str) fail("compound needs a string 'head'", v.pos);
        std::vector<Ref> args;
        if (const JVal* a = field(v, "args")) {
            if (a->k != JVal::Arr) fail("'args' must be an array", a->pos);
            for (auto& x : a->arr) args.push_back(to_node(x));
        }
        std::vector<std::pair<std::string, Ref>> attrs;
        if (const JVal* a = field(v, "attrs")) {
            if (a->k != JVal::Obj) fail("'attrs' must be an object", a->pos);
            for (auto& [k, x] : a->obj) attrs.push_back({k, to_node(x)});
        }
        return compound(h->s, args, attrs);
    }

    Ref node() { return to_node(value()); }

    const std::string& in_;
    size_t i_ = 0;
    int depth_ = 0;
};

// ---------------------------------------------------------------- printers

int binary_prec(const Node& n) {
    if (!n.is_compound()) return -1;
    if (n.args.size() >= 2) {
        static const std::map<std::string, int> p = {
            {"|>", 10}, {"=>", 20}, {"~>", 20}, {"~=", 20}, {":=", 25}, {"=", 30}, {"===", 30},
            {"!=", 30}, {">", 30}, {"<", 30}, {">=", 30}, {"<=", 30}, {"+", 50}, {"*", 60}};
        auto it = p.find(n.text);
        if (it != p.end()) return it->second;
    }
    if (n.args.size() == 2) {
        if (n.text == "-") return 50;
        if (n.text == "/") return 60;
        if (n.text == "^") return 70;
        if (n.text == "range") return 35;
        if (n.text == "->") return 45;
        if (n.text == "/.") return 42;
        if (n.text == "//") return 12;
        if (n.text == "&&") return 27;
        if (n.text == "||") return 20;
    }
    return -1;
}

int prec(const Ref& r) {
    switch (r->tag) {
        case Tag::Int: return r->text[0] == '-' ? 65 : 100;  // a negative literal reads like a prefix minus
        case Tag::Rat: return 60;
        case Tag::Compound: {
            int b = binary_prec(*r);
            if (b >= 0) return b;
            if ((r->text == "neg" || r->text == "-") && r->args.size() == 1) return 65;
            if (r->text == "lam" && r->args.size() >= 2) return 19;  // the body reaches down to 20
            if (r->text == "with" && r->args.size() >= 2) return 26;
            if (!r->attrs.empty()) return 10;
            return 100;
        }
        default: return 100;
    }
}

bool simple_ident(const std::string& s) {
    if (s.empty() || !std::isalpha((unsigned char)s[0])) return false;
    for (char c : s)
        if (!std::isalnum((unsigned char)c)) return false;
    return true;
}

class SurfacePrinter {
public:
    explicit SurfacePrinter(std::string var = "x") : var_(std::move(var)) {}
    std::string print(const Ref& r) {
        std::string s = body(r);
        if (!r->is_compound() || r->is("meta")) return s;  // meta prints its :kind as ?a / ?a...
        for (auto& [k, v] : r->attrs) s += " @ " + k + "(" + print(v) + ")";
        return s;
    }

private:
    std::string var_;
    std::string wrap(const Ref& r, bool w) { return w ? "(" + print(r) + ")" : print(r); }

    std::string join(const std::vector<Ref>& a, size_t from = 0) {
        std::string s;
        for (size_t i = from; i < a.size(); ++i) s += (i > from ? ", " : "") + print(a[i]);
        return s;
    }

    std::string body(const Ref& r) {
        switch (r->tag) {
            case Tag::Sym: case Tag::Int: case Tag::Rat: case Tag::Real: return r->text;
            case Tag::Str: return json_escape(r->text);
            case Tag::Compound: break;
        }
        const Node& n = *r;
        const auto& a = n.args;
        int p = binary_prec(n);
        if (p >= 0) {
            bool right_assoc = n.text == "^" || n.text == "->";
            std::string op = n.text == "range" ? ".." : n.text;
            std::string sep = (n.text == "^" || n.text == "range") ? op : " " + op + " ";
            std::string s;
            for (size_t i = 0; i < a.size(); ++i) {
                if (i && n.text == "+" && a[i]->is("neg") && a[i]->args.size() == 1 && a[i]->attrs.empty()) {
                    const Ref& t = a[i]->args[0];  // a + neg(b) prints as a - b
                    s += " - " + wrap(t, prec(t) <= p);
                    continue;
                }
                int q = prec(a[i]);
                bool w;
                if (i == 0) {
                    w = q < p || (right_assoc && q == p);
                    if (n.text == "^" && (a[0]->tag == Tag::Rat || (a[0]->tag == Tag::Int && a[0]->text[0] == '-')))
                        w = true;
                } else {
                    w = q < p || (!right_assoc && q == p);
                    if (n.text == "^" && a[i]->tag == Tag::Int && a[i]->text[0] == '-') w = false;
                }
                s += (i ? sep : "") + wrap(a[i], w);
            }
            return s;
        }
        if (is_root_call(r)) return "root(" + root_poly_text(r, var_) + ", " + a[0]->text + ")";
        if (n.text == "fderiv" && a.size() == 3 && a[0]->tag == Tag::Sym && a[1]->is("seq") &&
            a[1]->args.size() == 1 && a[1]->args[0]->tag == Tag::Int && a[2]->tag != Tag::Sym) {
            int k = std::stoi(a[1]->args[0]->text);   // u'(0): the derivative at a point
            if (k >= 1 && k <= 3) return a[0]->text + std::string(k, '\'') + "(" + print(a[2]) + ")";
        }
        if (n.text == "::" && a.size() == 2) {
            bool w = prec(a[0]) < 100 && a[0]->tag == Tag::Compound && !a[0]->is("::");
            return wrap(a[0], w) + "::" + print(a[1]);
        }
        if (n.text == "with" && a.size() >= 2) {
            std::string s = wrap(a[0], prec(a[0]) < 30) + " with (";
            for (size_t i = 1; i < a.size(); ++i) s += (i > 1 ? ", " : "") + print(a[i]);
            return s + ")";
        }
        if ((n.text == "neg" || n.text == "-") && a.size() == 1) {
            // -x^2 reads as -(x^2) (FacetIR §5.2): only children binding below '^' need parentheses
            bool w = prec(a[0]) < 66 || a[0]->tag == Tag::Int || a[0]->tag == Tag::Rat;
            return "-" + wrap(a[0], w);
        }
        if (n.text == "diff" && a.size() >= 2 && n.attrs.empty()) {
            std::string vars;
            for (size_t i = 1; i < a.size(); ++i) vars += (i > 1 ? ", " : "") + print(a[i]);
            return "diff[" + vars + "](" + print(a[0]) + ")";
        }
        if (n.text == "lam" && a.size() > 2 && n.attrs.empty()) {
            std::string ps;
            bool ok = true;
            for (size_t i = 0; i + 1 < a.size(); ++i) {
                ok = ok && a[i]->is("binder") && a[i]->args.size() == 2 && a[i]->args[0]->tag == Tag::Sym &&
                     a[i]->args[1]->tag == Tag::Sym && a[i]->args[1]->text == "_";
                if (ok) ps += (i ? ", " : "") + a[i]->args[0]->text;
            }
            if (ok) return "(" + ps + ") |-> " + wrap(a.back(), prec(a.back()) < 20);
        }
        if (a.size() == 2 && a[0]->is("binder") && a[0]->args.size() == 2 && simple_ident(n.text)) {
            const Ref& v = a[0]->args[0];
            const Ref& d = a[0]->args[1];
            if (d->is("approach") && d->args.size() == 1)
                return n.text + "[" + print(v) + " -> " + print(d->args[0]) + "](" + print(a[1]) + ")";
            if (n.text == "lam" && d->tag == Tag::Sym && d->text == "_")
                return print(v) + " |-> " + wrap(a[1], prec(a[1]) < 20);
            return n.text + "[" + print(v) + " : " + print(d) + "](" + print(a[1]) + ")";
        }
        if (n.text == "meta" && a.size() == 1 && a[0]->tag == Tag::Sym) {
            std::string kind = "one";
            for (auto& [k, v] : n.attrs)
                if (k == "kind") kind = v->text;
            return "?" + a[0]->text + (kind == "seq" ? "..." : kind == "seq?" ? "...?" : "");
        }
        if (n.text == "idx" && a.size() == 2 && a[0]->tag == Tag::Sym && a[1]->is("down") && a[1]->args.size() == 1 &&
            a[1]->args[0]->tag == Tag::Sym)
            return a[0]->text + "_" + a[1]->args[0]->text;
        if (n.text == "at" && !a.empty() && a[0]->tag == Tag::Sym) return a[0]->text + "[" + join(a, 1) + "]";
        if (n.text == "list") return "{" + join(a) + "}";
        if (n.text == "set" || n.text == "seq" || n.text == "dict") return n.text + "{" + join(a) + "}";
        if (simple_ident(n.text)) return n.text + "(" + join(a) + ")";
        return n.text + "(" + join(a) + ")";  // operator head with unusual arity: strict style
    }
};

void strict_into(const Ref& r, std::string& out) {
    switch (r->tag) {
        case Tag::Sym: case Tag::Int: case Tag::Real: out += r->text; return;
        case Tag::Str: out += json_escape(r->text); return;
        case Tag::Rat: {
            size_t s = r->text.find('/');
            out += "rat(" + r->text.substr(0, s) + ", " + r->text.substr(s + 1) + ")";
            return;
        }
        case Tag::Compound: break;
    }
    out += r->text + "(";
    bool first = true;
    for (auto& a : r->args) {
        if (!first) out += ", ";
        first = false;
        strict_into(a, out);
    }
    for (auto& [k, v] : r->attrs) {
        if (!first) out += ", ";
        first = false;
        out += k + "=";
        strict_into(v, out);
    }
    out += ")";
}

void core_into(const Ref& r, std::string& out) {
    switch (r->tag) {
        case Tag::Sym: case Tag::Int: case Tag::Rat: case Tag::Real: out += r->text; return;
        case Tag::Str: out += json_escape(r->text); return;
        case Tag::Compound: break;
    }
    out += "(" + r->text;
    for (auto& a : r->args) {
        out += " ";
        core_into(a, out);
    }
    for (auto& [k, v] : r->attrs) {
        out += " :" + k + " ";
        core_into(v, out);
    }
    out += ")";
}

void object_into(const Ref& r, std::string& out) {
    static const char* kinds[] = {"sym", "int", "rat", "real", "str"};
    if (r->tag != Tag::Compound) {
        out += "{\"atom\":\"";
        out += kinds[(int)r->tag];
        out += "\",\"value\":" + json_escape(r->text) + "}";
        return;
    }
    out += "{\"head\":" + json_escape(r->text) + ",\"args\":[";
    for (size_t i = 0; i < r->args.size(); ++i) {
        if (i) out += ",";
        object_into(r->args[i], out);
    }
    out += "]";
    if (!r->attrs.empty()) {
        out += ",\"attrs\":{";
        for (size_t i = 0; i < r->attrs.size(); ++i) {
            if (i) out += ",";
            out += json_escape(r->attrs[i].first) + ":";
            object_into(r->attrs[i].second, out);
        }
        out += "}";
    }
    out += "}";
}

// ---------------------------------------------------------------- LaTeX

const std::map<std::string, std::string>& greek() {
    static const std::map<std::string, std::string> g = {
        {"pi", "\\pi"}, {"alpha", "\\alpha"}, {"beta", "\\beta"}, {"gamma", "\\gamma"},
        {"delta", "\\delta"}, {"epsilon", "\\epsilon"}, {"theta", "\\theta"}, {"lambda", "\\lambda"},
        {"mu", "\\mu"}, {"nu", "\\nu"}, {"sigma", "\\sigma"}, {"omega", "\\omega"}, {"eta", "\\eta"},
        {"phi", "\\phi"}, {"psi", "\\psi"}, {"chi", "\\chi"}, {"rho", "\\rho"}, {"tau", "\\tau"},
        {"kappa", "\\kappa"}, {"xi", "\\xi"}, {"zeta", "\\zeta"}, {"Gamma", "\\Gamma"}, {"Delta", "\\Delta"},
        {"Lambda", "\\Lambda"}, {"Omega", "\\Omega"}, {"Phi", "\\Phi"}, {"Psi", "\\Psi"}, {"Sigma", "\\Sigma"},
        {"I", "\\mathrm{i}"}, {"EulerGamma", "\\gamma_{E}"}, {"Catalan", "G"},
    };
    return g;
}

class LatexPrinter {
public:
    explicit LatexPrinter(std::string var = "x") : var_(std::move(var)) {}
    std::string print(const Ref& r) {
        switch (r->tag) {
            case Tag::Sym: {
                if (r->text == "true" || r->text == "false") return "\\mathrm{" + r->text + "}";
                auto it = greek().find(r->text);
                if (it != greek().end()) return it->second;
                return r->text.size() == 1 ? r->text : "\\mathrm{" + r->text + "}";
            }
            case Tag::Int: case Tag::Real: return r->text;
            case Tag::Str: return "\\text{" + r->text + "}";
            case Tag::Rat: {
                size_t s = r->text.find('/');
                std::string num = r->text.substr(0, s);
                bool negative = num[0] == '-';
                return std::string(negative ? "-" : "") + "\\frac{" + num.substr(negative ? 1 : 0) + "}{" +
                       r->text.substr(s + 1) + "}";
            }
            case Tag::Compound: return compound_(*r);
        }
        return "";
    }

private:
    std::string paren(const std::string& s) { return "\\left(" + s + "\\right)"; }
    std::string wrapped(const Ref& r, int need) { return prec(r) < need ? paren(print(r)) : print(r); }
    std::string args(const std::vector<Ref>& a, size_t from = 0) {
        std::string s;
        for (size_t i = from; i < a.size(); ++i) s += (i > from ? ", " : "") + print(a[i]);
        return s;
    }

    std::string var_;

    std::string compound_(const Node& n) {
        const auto& a = n.args;
        static const std::map<std::string, std::string> fn = {
            {"sin", "\\sin"}, {"cos", "\\cos"}, {"tan", "\\tan"}, {"sinh", "\\sinh"}, {"cosh", "\\cosh"},
            {"tanh", "\\tanh"}, {"log", "\\log"}, {"asin", "\\arcsin"}, {"acos", "\\arccos"},
            {"atan", "\\arctan"}, {"asinh", "\\operatorname{arsinh}"}, {"acosh", "\\operatorname{arcosh}"},
            {"atanh", "\\operatorname{artanh}"}, {"Gamma", "\\Gamma"}, {"zeta", "\\zeta"},
            {"sec", "\\sec"}, {"csc", "\\csc"}, {"cot", "\\cot"}, {"sech", "\\operatorname{sech}"},
            {"csch", "\\operatorname{csch}"}, {"coth", "\\coth"}};
        if (n.text == "+" && a.size() >= 2) {
            std::string s = print(a[0]);
            for (size_t i = 1; i < a.size(); ++i) {
                if (a[i]->is("neg") && a[i]->args.size() == 1) {
                    s += " - " + wrapped(a[i]->args[0], 51);
                    continue;
                }
                std::string t = wrapped(a[i], 51);
                if (!t.empty() && t[0] == '-') s += " - " + t.substr(1);
                else s += " + " + t;
            }
            return s;
        }
        if (n.text == "-" && a.size() == 2) return print(a[0]) + " - " + wrapped(a[1], 51);
        if ((n.text == "neg" || n.text == "-") && a.size() == 1) return "-" + wrapped(a[0], 61);
        if (n.text == "*" && a.size() >= 2) {
            std::string s = wrapped(a[0], 60);
            for (size_t i = 1; i < a.size(); ++i) {
                bool numeric = a[i]->tag == Tag::Int || a[i]->tag == Tag::Rat || a[i]->tag == Tag::Real;
                s += (numeric ? " \\cdot " : " ") + wrapped(a[i], 61);
            }
            return s;
        }
        if (n.text == "/" && a.size() == 2) return "\\frac{" + print(a[0]) + "}{" + print(a[1]) + "}";
        if (n.text == "^" && a.size() == 2) {
            const Ref& b = a[0];
            bool w = prec(b) < 100 || b->tag == Tag::Rat || (b->tag == Tag::Int && b->text[0] == '-');
            return (w ? paren(print(b)) : print(b)) + "^{" + print(a[1]) + "}";
        }
        if (n.text == "sqrt" && a.size() == 1) return "\\sqrt{" + print(a[0]) + "}";
        if ((n.text == "<" || n.text == "<=" || n.text == "!=" || n.text == "eq" || n.text == "&&" || n.text == "||") &&
            a.size() == 2) {
            const char* op = n.text == "<" ? " < " : n.text == "<=" ? " \\le " : n.text == "!=" ? " \\ne "
                             : n.text == "eq" ? " = " : n.text == "&&" ? " \\land " : " \\lor ";
            bool logic = n.text == "&&" || n.text == "||";
            auto side = [&](const Ref& x) {
                bool wrap = logic && (x->is("&&") || x->is("||")) && !x->is(n.text.c_str());
                return wrap ? paren(print(x)) : print(x);
            };
            return side(a[0]) + op + side(a[1]);
        }
        if (n.text == "not" && a.size() == 1) return "\\lnot " + paren(print(a[0]));
        if (n.text == "piecewise" && !a.empty()) {
            std::string s = "\\begin{cases} ";
            for (size_t i = 0; i + 1 < a.size(); i += 2) s += print(a[i]) + " & " + print(a[i + 1]) + " \\\\ ";
            return s + print(a.back()) + " & \\text{otherwise} \\end{cases}";
        }
        if (n.text == "re" && a.size() == 1) return "\\operatorname{Re}" + paren(print(a[0]));
        if (n.text == "im" && a.size() == 1) return "\\operatorname{Im}" + paren(print(a[0]));
        if (n.text == "conjugate" && a.size() == 1) return "\\overline{" + print(a[0]) + "}";
        if (n.text == "abs" && a.size() == 1) return "\\left|" + print(a[0]) + "\\right|";
        if (n.text == "arg" && a.size() == 1) return "\\arg" + paren(print(a[0]));
        static const std::map<std::string, std::string> special = {
            {"erf", "\\operatorname{erf}"}, {"erfc", "\\operatorname{erfc}"}, {"airyAi", "\\operatorname{Ai}"},
            {"airyBi", "\\operatorname{Bi}"}, {"airyAiPrime", "\\operatorname{Ai}'"}, {"airyBiPrime", "\\operatorname{Bi}'"},
            {"ellipticK", "K"}, {"ellipticE", "E"}, {"expIntegralEi", "\\operatorname{Ei}"},
            {"sinIntegral", "\\operatorname{Si}"}, {"cosIntegral", "\\operatorname{Ci}"},
            {"sinhIntegral", "\\operatorname{Shi}"}, {"coshIntegral", "\\operatorname{Chi}"},
            {"logIntegral", "\\operatorname{li}"}, {"erfi", "\\operatorname{erfi}"}, {"fresnelS", "S"},
            {"fresnelC", "C"}};
        if (auto sp = special.find(n.text); sp != special.end() && a.size() == 1) return sp->second + paren(print(a[0]));
        static const std::map<std::string, std::string> indexed = {
            {"besselJ", "J"}, {"besselY", "Y"}, {"besselI", "I"}, {"besselK", "K"}, {"expIntegralE", "E"},
            {"polyLog", "\\operatorname{Li}"}};
        {  // hypergeometric functions: {}_pF_q(a; b; z), regularized {}_p\tilde{F}_q, Tricomi U(a, b, z)
            static const std::map<std::string, std::pair<int, int>> fixed = {
                {"hypergeometric0F1", {0, 1}}, {"hypergeometric0F1Regularized", {0, 1}}, {"hypergeometric1F1", {1, 1}},
                {"hypergeometric1F1Regularized", {1, 1}}, {"hypergeometric2F1", {2, 1}},
                {"hypergeometric2F1Regularized", {2, 1}}};
            size_t p = 0, q = 0, first = 0;
            bool hyper = false;
            if (auto fx = fixed.find(n.text); fx != fixed.end() && a.size() == (size_t)(fx->second.first + fx->second.second + 1)) {
                p = (size_t)fx->second.first;
                q = (size_t)fx->second.second;
                hyper = true;
            } else if ((n.text == "hypergeometricPFQ" || n.text == "hypergeometricPFQRegularized") && a.size() >= 3 &&
                       a[0]->tag == Tag::Int && a[1]->tag == Tag::Int) {
                p = std::stoul(a[0]->text);
                q = std::stoul(a[1]->text);
                first = 2;
                hyper = a.size() == p + q + 3;
            }
            if (hyper) {
                bool reg = n.text.size() > 11 && n.text.compare(n.text.size() - 11, 11, "Regularized") == 0;
                auto list = [&](size_t from, size_t k) {
                    std::string out;
                    for (size_t i = 0; i < k; ++i) out += (i ? ", " : "") + print(a[from + i]);
                    return out;
                };
                return "{}_{" + std::to_string(p) + "}" + (reg ? "\\tilde{F}" : "F") + "_{" + std::to_string(q) +
                       "}\\left(" + list(first, p) + "; " + list(first + p, q) + "; " + print(a.back()) + "\\right)";
            }
            if (n.text == "hypergeometricU" && a.size() == 3) return "U" + paren(args(a));
            // Appell F1..F4 with Mathematica's TraditionalForm grouping, e.g. F_1(a; b_1, b_2; c; x, y)
            if (n.text.size() == 8 && n.text.compare(0, 7, "appellF") == 0 && n.text[7] >= '1' && n.text[7] <= '4') {
                static const std::map<char, std::vector<int>> groups = {
                    {'1', {1, 2, 1, 2}}, {'2', {1, 2, 2, 2}}, {'3', {2, 2, 1, 2}}, {'4', {2, 2, 2}}};
                const auto& g = groups.at(n.text[7]);
                size_t total = 0;
                for (int k : g) total += (size_t)k;
                if (a.size() == total) {
                    std::string out = std::string("F_{") + n.text[7] + "}\\left(";
                    size_t i = 0;
                    for (size_t j = 0; j < g.size(); ++j) {
                        for (int k = 0; k < g[j]; ++k, ++i) out += (k ? ", " : "") + print(a[i]);
                        if (j + 1 < g.size()) out += "; ";
                    }
                    return out + "\\right)";
                }
            }
            // HG4: hypergeometricPFQDerivative(p, q, m..., n..., a..., b..., z) as
            // \frac{\partial^{K}}{\partial a_1^{m_1} ...} {}_pF_q(a; b; z)
            if (n.text == "hypergeometricPFQDerivative" && a.size() >= 3 && a[0]->tag == Tag::Int &&
                a[1]->tag == Tag::Int) {
                size_t dp = std::stoul(a[0]->text), dq = std::stoul(a[1]->text);
                if (a.size() == 2 * dp + 2 * dq + 3) {
                    long K = 0;
                    std::string den;
                    for (size_t i = 0; i < dp + dq; ++i) {
                        if (a[2 + i]->tag != Tag::Int) { K = -1; break; }
                        long m = std::stol(a[2 + i]->text);
                        if (m == 0) continue;
                        K += m;
                        den += "\\partial " + print(a[2 + dp + dq + i]) + (m > 1 ? "^{" + std::to_string(m) + "}" : "") + " ";
                    }
                    if (K > 0) {
                        auto list = [&](size_t from, size_t k) {
                            std::string out;
                            for (size_t i = 0; i < k; ++i) out += (i ? ", " : "") + print(a[from + i]);
                            return out;
                        };
                        size_t f = 2 + dp + dq;
                        return "\\frac{\\partial" + (K > 1 ? "^{" + std::to_string(K) + "}" : std::string()) + "}{" + den +
                               "}{}_{" + std::to_string(dp) + "}F_{" + std::to_string(dq) + "}\\left(" + list(f, dp) + "; " +
                               list(f + dp, dq) + "; " + print(a.back()) + "\\right)";
                    }
                }
            }
        }
        if (n.text == "ellipticF" && a.size() == 2) return "F\\left(" + print(a[0]) + " \\middle| " + print(a[1]) + "\\right)";
        if (n.text == "ellipticE" && a.size() == 2) return "E\\left(" + print(a[0]) + " \\middle| " + print(a[1]) + "\\right)";
        if (n.text == "ellipticPi" && a.size() == 2) return "\\Pi\\left(" + print(a[0]) + " \\middle| " + print(a[1]) + "\\right)";
        if (n.text == "ellipticPi" && a.size() == 3)
            return "\\Pi\\left(" + print(a[0]) + "; " + print(a[1]) + " \\middle| " + print(a[2]) + "\\right)";
        static const std::map<std::string, std::string> jacobi = {
            {"jacobiSN", "\\operatorname{sn}"}, {"jacobiCN", "\\operatorname{cn}"}, {"jacobiDN", "\\operatorname{dn}"},
            {"jacobiAmplitude", "\\operatorname{am}"}};
        if (auto jc = jacobi.find(n.text); jc != jacobi.end() && a.size() == 2)
            return jc->second + "\\left(" + print(a[0]) + " \\middle| " + print(a[1]) + "\\right)";
        static const std::map<std::string, std::string> weierstrass = {
            {"weierstrassP", "\\wp"}, {"weierstrassPPrime", "\\wp'"}, {"weierstrassZeta", "\\zeta"},
            {"weierstrassSigma", "\\sigma"}};
        if (auto ws = weierstrass.find(n.text); ws != weierstrass.end() && a.size() == 3)
            return ws->second + "\\left(" + print(a[0]) + "; " + print(a[1]) + ", " + print(a[2]) + "\\right)";
        if (n.text.rfind("carlsonR", 0) == 0 && n.text.size() == 9) return "R_{" + n.text.substr(8) + "}" + paren(args(a));
        if ((n.text == "legendreP" || n.text == "legendreQ") && a.size() >= 2 && a.size() <= 4) {
            // P_n(x), P_n^m(x); type 2 (Ferrers) in sans serif \mathsf{P}, type 3 (Hobson) as \mathrm{P}
            std::string L = n.text == "legendreP" ? "P" : "Q";
            if (a.size() == 4 && a[2]->tag == Tag::Int && a[2]->text == "2") L = "\\mathsf{" + L + "}";
            if (a.size() == 4 && a[2]->tag == Tag::Int && a[2]->text == "3") L = "\\mathrm{" + L + "}";
            std::string sup = a.size() >= 3 ? "^{" + print(a[1]) + "}" : "";
            return L + "_{" + print(a[0]) + "}" + sup + paren(print(a.back()));
        }
        if (auto ix = indexed.find(n.text); ix != indexed.end() && a.size() == 2)
            return ix->second + "_{" + print(a[0]) + "}" + paren(print(a[1]));
        if (n.text == "floor" && a.size() == 1) return "\\left\\lfloor " + print(a[0]) + " \\right\\rfloor";
        if (n.text == "ceil" && a.size() == 1) return "\\left\\lceil " + print(a[0]) + " \\right\\rceil";
        if (n.text == "sign" && a.size() == 1) return "\\operatorname{sgn}" + paren(print(a[0]));
        if (n.text == "unitStep" && a.size() == 1) return "\\theta" + paren(print(a[0]));
        if ((n.text == "min" || n.text == "max") && !a.empty()) return "\\" + n.text + paren(args(a));
        if (n.text == "exp" && a.size() == 1) return "e^{" + print(a[0]) + "}";
        if (n.text == "polygamma" && a.size() == 2) return "\\psi^{(" + print(a[0]) + ")}" + paren(print(a[1]));
        if (n.text == "hpl" && a.size() >= 2) return "H_{" + args(a, 1) + "}" + paren(print(a[0]));
        if (n.text == "svhpl" && a.size() >= 1) return "\\mathcal{L}_{" + args(a, 1) + "}" + paren(print(a[0]));
        if (n.text == "svmpl" && a.size() >= 1) return "\\mathcal{G}_{" + args(a, 1) + "}" + paren(print(a[0]));
        if (n.text == "zSum" && a.size() >= 1) return "Z_{" + args(a, 1) + "}" + paren(print(a[0]));
        if (n.text == "sSum" && a.size() >= 1) return "S_{" + args(a, 1) + "}" + paren(print(a[0]));
        if ((n.text == "sSumEven" || n.text == "sSumOdd") && a.size() >= 1)
            return std::string("S^{") + (n.text == "sSumEven" ? "+" : "-") + "}_{" + args(a, 1) + "}" + paren(print(a[0]));
        if (n.text == "mpl" && a.size() >= 2) return "G" + paren(args(a, 1) + "; " + print(a[0]));
        if (n.text == "diff" && a.size() >= 2) {
            std::string den;
            for (size_t i = 1; i < a.size(); ++i) den += "\\partial " + print(a[i]);
            std::string num = a.size() == 2 ? "\\partial" : "\\partial^{" + std::to_string(a.size() - 1) + "}";
            return "\\frac{" + num + "}{" + den + "} " + wrapped(a[0], 100);
        }
        if (n.text == "fderiv" && a.size() >= 2 && a[1]->is("seq")) {
            std::string ord;
            for (size_t i = 0; i < a[1]->args.size(); ++i) ord += (i ? "," : "") + print(a[1]->args[i]);
            return print(a[0]) + "^{(" + ord + ")}" + paren(args(a, 2));
        }
        auto it = fn.find(n.text);
        if (it != fn.end()) return it->second + paren(args(a));
        if (is_root_node(n))
            return "\\operatorname{root}\\left(" + root_poly_node(n, var_, true) + ", " +
                   a[0]->text + "\\right)";
        std::string head = n.text.size() == 1 ? n.text : "\\operatorname{" + n.text + "}";
        return head + paren(args(a));
    }
};

}  // namespace

Ref read_surface(const std::string& input) { return SurfaceParser(input).parse(); }
Ref read_strict(const std::string& input) { return StrictParser(input).parse(); }
Ref read_core(const std::string& input) { return CoreParser(input).parse(); }
Ref read_object(const std::string& input) { return ObjectParser(input).parse(); }

std::string print_surface(const Ref& r) { return SurfacePrinter(root_placeholder(r)).print(r); }
std::string print_strict(const Ref& r) { std::string s; strict_into(r, s); return s; }
std::string print_core(const Ref& r) { std::string s; core_into(r, s); return s; }
std::string print_object(const Ref& r) { std::string s; object_into(r, s); return s; }
std::string print_latex(const Ref& r) { return LatexPrinter(root_placeholder(r)).print(r); }

}  // namespace wolfsymb::facet
