#include "io/cbor.hpp"

#include <flint/fmpz.h>

#include "expr/ops.hpp"

namespace wolfsymb {

namespace {

// ---------------------------------------------------------------- encoder

class Writer {
public:
    std::string out;

    void head(int major, uint64_t v) {
        uint8_t m = (uint8_t)(major << 5);
        if (v < 24) { out += (char)(m | v); }
        else if (v <= 0xFF) { out += (char)(m | 24); out += (char)v; }
        else if (v <= 0xFFFF) { out += (char)(m | 25); be(v, 2); }
        else if (v <= 0xFFFFFFFFull) { out += (char)(m | 26); be(v, 4); }
        else { out += (char)(m | 27); be(v, 8); }
    }
    void be(uint64_t v, int n) {
        for (int i = n - 1; i >= 0; --i) out += (char)((v >> (8 * i)) & 0xFF);
    }
    void uint(uint64_t v) { head(0, v); }
    void text(const std::string& s) { head(3, s.size()); out += s; }
    void array(size_t n) { head(4, n); }
    void map(size_t n) { head(5, n); }

    void integer(const fmpz_t z) {
        if (fmpz_sgn(z) >= 0 && fmpz_abs_fits_ui(z)) { head(0, fmpz_get_ui(z)); return; }
        fmpz_t m;
        fmpz_init(m);
        if (fmpz_sgn(z) < 0) {
            fmpz_neg(m, z);
            fmpz_sub_ui(m, m, 1);  // CBOR negative: -1 - m
            if (fmpz_abs_fits_ui(m)) { head(1, fmpz_get_ui(m)); fmpz_clear(m); return; }
            head(6, 3);
        } else {
            fmpz_set(m, z);
            head(6, 2);
        }
        std::string bytes;
        while (!fmpz_is_zero(m)) {
            bytes.insert(bytes.begin(), (char)fmpz_fdiv_ui(m, 256));
            fmpz_fdiv_q_2exp(m, m, 8);
        }
        head(2, bytes.size());
        out += bytes;
        fmpz_clear(m);
    }

    void num(const Num& v) {
        array(4);
        integer(fmpq_numref(v.re()));
        integer(fmpq_denref(v.re()));
        integer(fmpq_numref(v.im()));
        integer(fmpq_denref(v.im()));
    }
};

// ---------------------------------------------------------------- decoder

struct CV {
    int major = 0;
    uint64_t u = 0;
    std::string s;          // bytes or text
    std::vector<CV> items;  // array items, or map key/value pairs flattened
    uint64_t tag = 0;
    bool tagged = false;
};

class Reader {
public:
    Reader(const std::string& in) : in_(in) {}

    CV value(int depth = 0) {
        if (depth > 32) bad("nesting too deep");
        uint8_t b = byte();
        CV v;
        v.major = b >> 5;
        uint64_t arg = argument(b & 31);
        switch (v.major) {
            case 0: case 1: v.u = arg; break;
            case 2: case 3:
                if (arg > in_.size() - i_) bad("string length exceeds input");
                v.s = in_.substr(i_, arg);
                i_ += arg;
                break;
            case 4:
                if (arg > in_.size() - i_) bad("array length exceeds input");
                v.items.reserve(arg);
                for (uint64_t k = 0; k < arg; ++k) v.items.push_back(value(depth + 1));
                break;
            case 5:
                if (arg > (in_.size() - i_) / 2) bad("map length exceeds input");
                for (uint64_t k = 0; k < 2 * arg; ++k) v.items.push_back(value(depth + 1));
                break;
            case 6: {
                CV inner = value(depth + 1);
                inner.tag = arg;
                inner.tagged = true;
                return inner;
            }
            default: bad("unsupported CBOR major type");
        }
        return v;
    }

    bool done() const { return i_ == in_.size(); }

    [[noreturn]] static void bad(const std::string& m) { throw DeserializationError("invalid WolfSymb data: " + m); }

private:
    uint8_t byte() {
        if (i_ >= in_.size()) bad("truncated input");
        return (uint8_t)in_[i_++];
    }
    uint64_t argument(uint8_t info) {
        if (info < 24) return info;
        int n = info == 24 ? 1 : info == 25 ? 2 : info == 26 ? 4 : info == 27 ? 8 : 0;
        if (!n) bad("indefinite lengths are not allowed");
        uint64_t v = 0;
        for (int k = 0; k < n; ++k) v = (v << 8) | byte();
        return v;
    }

    const std::string& in_;
    size_t i_ = 0;
};

const CV& field(const CV& map, const char* key) {
    if (map.major != 5) Reader::bad("expected a map");
    for (size_t k = 0; k + 1 < map.items.size(); k += 2)
        if (map.items[k].major == 3 && map.items[k].s == key) return map.items[k + 1];
    Reader::bad(std::string("missing field '") + key + "'");
}

uint64_t as_uint(const CV& v) {
    if (v.major != 0 || v.tagged) Reader::bad("expected an unsigned integer");
    return v.u;
}

bool valid_utf8(const std::string& s) {
    size_t i = 0, n = s.size();
    while (i < n) {
        unsigned char c = (unsigned char)s[i];
        int len = c < 0x80 ? 1 : (c >> 5) == 6 ? 2 : (c >> 4) == 14 ? 3 : (c >> 3) == 30 ? 4 : 0;
        if (!len || i + len > n) return false;
        for (int k = 1; k < len; ++k)
            if (((unsigned char)s[i + k] >> 6) != 2) return false;
        i += len;
    }
    return true;
}

const std::string& as_text(const CV& v) {
    if (v.major != 3) Reader::bad("expected text");
    if (!valid_utf8(v.s)) Reader::bad("text is not valid UTF-8");
    return v.s;
}

const std::vector<CV>& as_array(const CV& v, size_t min = 0) {
    if (v.major != 4 || v.items.size() < min) Reader::bad("expected an array");
    return v.items;
}

void to_fmpz(const CV& v, fmpz_t z) {
    if (v.tagged && (v.tag == 2 || v.tag == 3) && v.major == 2) {
        if (v.s.size() > (1u << 24)) Reader::bad("integer too large");
        fmpz_zero(z);
        for (unsigned char c : v.s) {
            fmpz_mul_2exp(z, z, 8);
            fmpz_add_ui(z, z, c);
        }
        if (v.tag == 3) { fmpz_add_ui(z, z, 1); fmpz_neg(z, z); }
        return;
    }
    if (v.tagged) Reader::bad("unexpected tag");
    if (v.major == 0) { fmpz_set_ui(z, v.u); return; }
    if (v.major == 1) { fmpz_set_ui(z, v.u); fmpz_add_ui(z, z, 1); fmpz_neg(z, z); return; }
    Reader::bad("expected an integer");
}

Num to_num(const CV& v) {
    const auto& a = as_array(v, 4);
    if (a.size() != 4) Reader::bad("a number has four integers");
    fmpz_t p[4];
    for (auto& x : p) fmpz_init(x);
    for (int k = 0; k < 4; ++k) to_fmpz(a[k], p[k]);
    bool ok = fmpz_sgn(p[1]) > 0 && fmpz_sgn(p[3]) > 0;
    fmpq_t re, im;
    fmpq_init(re);
    fmpq_init(im);
    if (ok) {
        fmpq_set_fmpz_frac(re, p[0], p[1]);
        fmpq_set_fmpz_frac(im, p[2], p[3]);
        // Canonical encodings only: reject unreduced fractions.
        ok = fmpz_equal(fmpq_numref(re), p[0]) && fmpz_equal(fmpq_numref(im), p[2]);
    }
    Num r(re, im);
    fmpq_clear(re);
    fmpq_clear(im);
    for (auto& x : p) fmpz_clear(x);
    if (!ok) Reader::bad("non-canonical rational");
    return r;
}

}  // namespace

std::string serialize(const Expr& root) {
    std::vector<Expr> nodes = postorder(root);
    ExprMap<uint64_t> index;
    for (size_t i = 0; i < nodes.size(); ++i) index.emplace(nodes[i], i);
    Writer w;
    const ContextSettings& cs = root.ctx()->settings();
    w.map(5);
    w.text("format"); w.text("wolfsymb");
    w.text("schema"); w.uint(kSchemaVersion);
    w.text("context");
    w.map(2);
    w.text("characteristic"); w.uint((uint64_t)cs.characteristic);
    w.text("conventions");
    w.map(cs.conventions.size());
    for (auto& [k, v] : cs.conventions) { w.text(k); w.text(v); }
    w.text("nodes");
    w.array(nodes.size());
    for (const Expr& n : nodes) {
        switch (n.kind()) {
            case Kind::Number:
                w.array(2); w.uint(0); w.num(num_of(n));
                break;
            case Kind::Constant:
                w.array(2); w.uint(1); w.uint((uint64_t)as<ConstantNode>(n).id);
                break;
            case Kind::Symbol:
                w.array(3); w.uint(2); w.text(as<SymbolNode>(n).name); w.uint(as<SymbolNode>(n).assumptions);
                break;
            case Kind::Call: {
                auto& c = as<CallNode>(n);
                w.array(3); w.uint(3);
                w.array(c.head->is_derivative() ? 3 : 2);
                w.text(c.head->name);
                w.uint((uint64_t)std::max(c.head->arity, 0));  // 0 for the variadic ncmul
                if (c.head->is_derivative()) {
                    w.array(c.head->orders.size());
                    for (int o : c.head->orders) w.uint((uint64_t)o);
                }
                w.array(c.args.size());
                for (auto& a : c.args) w.uint(index.at(a));
                break;
            }
            case Kind::Pow:
                w.array(3); w.uint(4); w.uint(index.at(as<PowNode>(n).base)); w.uint(index.at(as<PowNode>(n).exp));
                break;
            case Kind::Mul: {
                auto& m = as<MulNode>(n);
                w.array(3); w.uint(5); w.num(m.coeff);
                w.array(m.factors.size());
                for (auto& f : m.factors) w.uint(index.at(f));
                break;
            }
            case Kind::Add: {
                auto& a = as<AddNode>(n);
                w.array(3); w.uint(6); w.num(a.constant);
                w.array(a.terms.size());
                for (size_t i = 0; i < a.terms.size(); ++i) {
                    w.array(2); w.num(a.coeffs[i]); w.uint(index.at(a.terms[i]));
                }
                break;
            }
            default:
                throw UnsupportedInterchangeError("cannot serialise this node kind");
        }
    }
    w.text("root"); w.uint(index.at(root));
    return w.out;
}

Expr deserialize(const std::string& bytes, Context* ctx, size_t max_bytes) {
    if (bytes.size() > max_bytes) throw DeserializationError("input exceeds max_bytes");
    Reader r(bytes);
    CV top = r.value();
    if (!r.done()) Reader::bad("trailing bytes");
    if (as_text(field(top, "format")) != "wolfsymb") Reader::bad("not WolfSymb data");
    uint64_t schema = as_uint(field(top, "schema"));
    if (schema != (uint64_t)kSchemaVersion)
        throw DeserializationError("unsupported schema version " + std::to_string(schema));
    if (!ctx) {
        const CV& c = field(top, "context");
        ContextSettings s;
        s.characteristic = (long)as_uint(field(c, "characteristic"));
        const CV& conv = field(c, "conventions");
        if (conv.major != 5) Reader::bad("conventions must be a map");
        for (size_t k = 0; k + 1 < conv.items.size(); k += 2)
            s.conventions[as_text(conv.items[k])] = as_text(conv.items[k + 1]);
        ctx = Context::get(s);
    }
    const auto& nodes = as_array(field(top, "nodes"));
    std::vector<Expr> built;
    built.reserve(nodes.size());
    auto ref = [&](const CV& v) -> const Expr& {
        uint64_t i = as_uint(v);
        if (i >= built.size()) Reader::bad("forward or out-of-range node reference");
        return built[i];
    };
    for (const CV& nv : nodes) {
        const auto& a = as_array(nv, 2);
        switch (as_uint(a[0])) {
            case 0: built.push_back(number(ctx, to_num(a[1]))); break;
            case 1: {
                uint64_t id = as_uint(a[1]);
                if (id > 2) Reader::bad("unknown constant");
                built.push_back(constant(ctx, (ConstantId)id));
                break;
            }
            case 2: {
                if (a.size() != 3) Reader::bad("symbol node");
                uint64_t bits = as_uint(a[2]);
                if (bits > 0xFFFFFFFFull) Reader::bad("assumption bits");
                built.push_back(symbol(ctx, as_text(a[1]), (uint32_t)bits));
                break;
            }
            case 3: {
                if (a.size() != 3) Reader::bad("call node");
                const auto& hs = as_array(a[1], 2);
                const std::string& name = as_text(hs[0]);
                uint64_t arity = as_uint(hs[1]);
                if (arity > 1024) Reader::bad("arity");
                const Head* h = ctx->function(name, is_variadic_head_name(name) ? -1 : (int)arity);  // variadic heads are written with arity 0
                if (hs.size() == 3) {
                    std::vector<int> orders;
                    for (auto& o : as_array(hs[2])) {
                        uint64_t k = as_uint(o);
                        if (k > 1000000) Reader::bad("derivative order");
                        orders.push_back((int)k);
                    }
                    h = ctx->derivative(h, orders);
                }
                std::vector<Expr> args;
                for (auto& x : as_array(a[2])) args.push_back(ref(x));
                built.push_back(call(h, args, ctx));
                break;
            }
            case 4:
                if (a.size() != 3) Reader::bad("power node");
                built.push_back(pow(ref(a[1]), ref(a[2])));
                break;
            case 5: {
                if (a.size() != 3) Reader::bad("product node");
                std::vector<Expr> args{number(ctx, to_num(a[1]))};
                for (auto& x : as_array(a[2])) args.push_back(ref(x));
                built.push_back(mul(ctx, args));
                break;
            }
            case 6: {
                if (a.size() != 3) Reader::bad("sum node");
                std::vector<Expr> args{number(ctx, to_num(a[1]))};
                for (auto& t : as_array(a[2])) {
                    const auto& p = as_array(t, 2);
                    args.push_back(scale(to_num(p[0]), ref(p[1])));
                }
                built.push_back(add(ctx, args));
                break;
            }
            default:
                Reader::bad("unknown node kind");
        }
    }
    return ref(field(top, "root"));
}

}  // namespace wolfsymb
