#include "io/lower.hpp"

#include <algorithm>
#include <cctype>
#include <map>
#include <set>

#include "core/utf8.hpp"
#include "expr/ops.hpp"

namespace wolfsymb {

namespace F = facet;

namespace {

// ---------------------------------------------------------------- expression -> tree

F::Ref rational_atom(const fmpq* q) {
    Num tmp;
    std::string s = tmp.rational_str(q);
    return fmpz_is_one(fmpq_denref(q)) ? F::integer(s) : F::rat(s);
}

F::Ref num_tree(const Num& v, bool pretty) {
    if (v.is_real()) return rational_atom(v.re());
    F::Ref i = F::sym("I");
    fmpq_t m;
    fmpq_init(m);
    fmpq_set(m, v.im());
    bool im_negative = fmpq_sgn(m) < 0;
    if (pretty && im_negative && !fmpq_is_zero(v.re())) fmpq_neg(m, m);  // shown as re - |im| I
    F::Ref imag;
    if (fmpq_is_one(m)) imag = i;
    else if (pretty && fmpq_equal_si(m, -1)) imag = F::compound("neg", {i});
    else imag = F::compound("*", {rational_atom(m), i});
    fmpq_clear(m);
    if (fmpq_is_zero(v.re())) return imag;
    F::Ref re = rational_atom(v.re());
    if (pretty && im_negative) return F::compound("-", {re, imag});
    return F::compound("+", {re, imag});
}

class TreeBuilder {
public:
    explicit TreeBuilder(bool pretty) : pretty_(pretty) {}

    F::Ref build(const Expr& e) {
        auto it = memo_.find(e);
        if (it != memo_.end()) return it->second;
        F::Ref r = pretty_ ? pretty(e) : plain(e);
        memo_.emplace(e, r);
        return r;
    }

private:
    F::Ref call_tree(const Expr& e) {
        auto& c = as<CallNode>(e);
        std::vector<F::Ref> args;
        for (auto& a : c.args) args.push_back(build(a));
        if (!c.head->is_derivative()) {
            switch (c.head->builtin) {  // predicates print as operators; true/false as names
                case Builtin::Lt: return F::compound("<", args);
                case Builtin::Le: return F::compound("<=", args);
                case Builtin::Ne: return F::compound("!=", args);
                case Builtin::True: return F::sym("true");
                case Builtin::False: return F::sym("false");
                default: break;
            }
            if (c.head->special == Special::And || c.head->special == Special::Or) {
                const char* op = c.head->special == Special::And ? "&&" : "||";
                F::Ref r = args[0];
                for (size_t i = 1; i < args.size(); ++i) r = F::compound(op, {r, args[i]});
                return r;
            }
            // multiple zeta values print as zeta(s1, s2, ...); depth 1 stays mzv(s)
            return F::compound(c.head->special == Special::MZV && args.size() >= 2 ? "zeta" : c.head->name, args);
        }
        // Derivative of a user function: diff sugar when the arguments are
        // distinct symbols, otherwise (fderiv f (seq orders...) args...).
        bool distinct_symbols = true;
        ExprSet seen;
        for (auto& a : c.args) distinct_symbols &= a.kind() == Kind::Symbol && seen.insert(a).second;
        if (distinct_symbols) {
            std::vector<F::Ref> d{F::compound(c.head->name, args)};
            for (size_t i = 0; i < c.args.size(); ++i)
                for (int k = 0; k < c.head->orders[i]; ++k) d.push_back(args[i]);
            return F::compound("diff", d);
        }
        std::vector<F::Ref> orders;
        for (int o : c.head->orders) orders.push_back(F::integer(std::to_string(o)));
        std::vector<F::Ref> d{F::sym(c.head->name), F::compound("seq", orders)};
        d.insert(d.end(), args.begin(), args.end());
        return F::compound("fderiv", d);
    }

    F::Ref atom(const Expr& e) {
        switch (e.kind()) {
            case Kind::Symbol: return F::sym(as<SymbolNode>(e).name);
            case Kind::Constant:
                switch (as<ConstantNode>(e).id) {
                    case ConstantId::Pi: return F::sym("pi");
                    case ConstantId::EulerGamma: return F::sym("EulerGamma");
                    case ConstantId::Catalan: return F::sym("Catalan");
                    case ConstantId::E: return F::compound("exp", {F::integer("1")});
                }
                break;
            case Kind::Call: return call_tree(e);
            default: break;
        }
        return nullptr;
    }

    // ---- canonical (plain) trees: n-ary + and *, explicit ^

    F::Ref plain(const Expr& e) {
        switch (e.kind()) {
            case Kind::Number: return num_tree(num_of(e), false);
            case Kind::Pow: return F::compound("^", {build(as<PowNode>(e).base), build(as<PowNode>(e).exp)});
            case Kind::Mul: {
                auto& m = as<MulNode>(e);
                std::vector<F::Ref> a;
                if (!m.coeff.is_one()) a.push_back(num_tree(m.coeff, false));
                for (auto& f : m.factors) a.push_back(build(f));
                return F::compound("*", a);
            }
            case Kind::Add: {
                auto& s = as<AddNode>(e);
                std::vector<F::Ref> a;
                for (size_t i = 0; i < s.terms.size(); ++i) {
                    if (s.coeffs[i].is_one()) { a.push_back(build(s.terms[i])); continue; }
                    std::vector<F::Ref> t{num_tree(s.coeffs[i], false)};
                    const Expr& r = s.terms[i];
                    if (r.kind() == Kind::Mul)
                        for (auto& f : as<MulNode>(r).factors) t.push_back(build(f));
                    else
                        t.push_back(build(r));
                    a.push_back(F::compound("*", t));
                }
                if (!s.constant.is_zero()) a.push_back(num_tree(s.constant, false));
                return F::compound("+", a);
            }
            default: return atom(e);
        }
    }

    // ---- pretty trees: subtraction, division, sqrt

    // Power factor b^k written for a numerator (k > 0 or symbolic).
    F::Ref power_tree(const Expr& b, const Expr& k) {
        if (is_one(k)) return build(b);
        if (is_number(k) && num_of(k) == Num(1, 2)) return F::compound("sqrt", {build(b)});
        return F::compound("^", {build(b), build(k)});
    }

    // c * prod(factors) with c != 0, as numerator / denominator.
    F::Ref product_tree(const Num& c, const std::vector<Expr>& factors) {
        std::vector<F::Ref> num, den;
        bool negative = c.is_real() && c.is_negative_real();
        if (!c.is_real()) {
            num.push_back(num_tree(c, true));
        } else {
            Num a = negative ? -c : c;
            auto int_atom = [](const fmpz* z) {
                char* s = fmpz_get_str(nullptr, 10, z);
                F::Ref r = F::integer(s);
                flint_free(s);
                return r;
            };
            if (!fmpz_is_one(fmpq_numref(a.re()))) num.push_back(int_atom(fmpq_numref(a.re())));
            if (!fmpz_is_one(fmpq_denref(a.re()))) den.push_back(int_atom(fmpq_denref(a.re())));
        }
        for (auto& f : factors) {
            auto [b, k] = f.kind() == Kind::Pow ? std::make_pair(as<PowNode>(f).base, as<PowNode>(f).exp)
                                                : std::make_pair(f, f.ctx()->one());
            if (is_number(k) && num_of(k).is_negative_real()) den.push_back(power_tree(b, number(f.ctx(), -num_of(k))));
            else num.push_back(power_tree(b, k));
        }
        if (negative) {
            if (num.empty()) num.push_back(F::integer("-1"));
            else if (num[0]->tag == F::Tag::Int) num[0] = F::integer("-" + num[0]->text);
            else num[0] = F::compound("neg", {num[0]});
        }
        F::Ref n = num.empty() ? F::integer("1") : num.size() == 1 ? num[0] : F::compound("*", num);
        if (den.empty()) return n;
        F::Ref d = den.size() == 1 ? den[0] : F::compound("*", den);
        return F::compound("/", {n, d});
    }

    F::Ref term_tree(const Num& c, const Expr& rest) {
        std::vector<Expr> f = rest.kind() == Kind::Mul ? as<MulNode>(rest).factors : std::vector<Expr>{rest};
        if (rest.kind() == Kind::Mul && !as<MulNode>(rest).coeff.is_one())
            return product_tree(c * as<MulNode>(rest).coeff, f);
        return product_tree(c, f);
    }

    F::Ref pretty(const Expr& e) {
        switch (e.kind()) {
            case Kind::Number: return num_tree(num_of(e), true);
            case Kind::Pow: return product_tree(Num(1), {e});
            case Kind::Mul: return product_tree(as<MulNode>(e).coeff, as<MulNode>(e).factors);
            case Kind::Add: {
                auto& s = as<AddNode>(e);
                // Terms in canonical order with the constant last, but lead with
                // a positive term when there is one: y - x^2 rather than -(x^2) + y,
                // and 1 - x rather than -x + 1.
                std::vector<long> order;  // term indices; -1 stands for the constant
                for (size_t i = 0; i < s.terms.size(); ++i) order.push_back((long)i);
                if (!s.constant.is_zero()) order.push_back(-1);
                // Negative reals and negative imaginary multiples print with a minus.
                auto negative = [](const Num& c) {
                    return c.is_real() ? c.is_negative_real() : (fmpq_is_zero(c.re()) && fmpq_sgn(c.im()) < 0);
                };
                auto coef = [&](long i) -> const Num& { return i < 0 ? s.constant : s.coeffs[i]; };
                if (negative(coef(order[0]))) {
                    auto it = std::find_if(order.begin(), order.end(), [&](long i) { return !negative(coef(i)); });
                    if (it != order.end()) std::rotate(order.begin(), it, it + 1);
                }
                auto piece = [&](long i, const Num& c) { return i < 0 ? num_tree(c, true) : term_tree(c, s.terms[i]); };
                // One n-ary node, subtracted terms as neg(...) (printed "a - b"): a nested chain
                // would make printing and freeing recurse once per term.
                std::vector<F::Ref> pieces;
                for (long i : order) {
                    const Num& c = coef(i);
                    if (pieces.empty()) pieces.push_back(piece(i, c));
                    else if (negative(c)) pieces.push_back(F::compound("neg", {piece(i, -c)}));
                    else pieces.push_back(piece(i, c));
                }
                return pieces.size() == 1 ? pieces[0] : F::compound("+", pieces);
            }
            default: return atom(e);
        }
    }

    bool pretty_;
    ExprMap<F::Ref> memo_;
};

// ---------------------------------------------------------------- tree -> expression

const std::set<std::string>& unsupported_heads() {
    static const std::set<std::string> s = {
        "binder", "range", "approach", "lam", "int", "sum", "prod", "lim", "forall", "exists",
        "set", "seq", "setbuild", "dict", "pair", "at", "slice", "end", "idx", "up", "down",
        "meta", "rule", "goal", "broadcast", "args", "subst", "@", "=",
        "===", "~=", "~>", "=>", ":=", "->", "|>", "params",
        // Operations: evaluated by a kernel entry point, never by parsing.
        "simplify", "expand", "factor", "solve", "together", "cancel", "apart", "series", "limit",
        "integrate", "collect", "evaluate", "N", "normal", "seriesCoefficient", "coeff", "O"};
    return s;
}

// Heads the kernel entry point evaluates (see io/kernel.hpp).
const std::set<std::string>& operation_heads() {
    static const std::set<std::string> s = {"expand", "together", "cancel", "factor", "series", "lim",
                                            "normal", "N", "seriesCoefficient", "coeff"};
    return s;
}

class Lowerer {
public:
    explicit Lowerer(const ReadOptions& o) : o_(o), ctx_(o.ctx) {}

    Expr lower(const F::Ref& r) {
        switch (r->tag) {
            case F::Tag::Int: return number(ctx_, Num::from_string(r->text));
            case F::Tag::Rat: {
                size_t s = r->text.find('/');
                Num p = Num::from_string(r->text.substr(0, s));
                Num q = Num::from_string(r->text.substr(s + 1));
                return number(ctx_, p / q);
            }
            case F::Tag::Real:
                throw ExactnessError("real literal '" + r->text + "': WolfSymb works with exact numbers; write it as a rational");
            case F::Tag::Str:
                throw UnsupportedInterchangeError("string atoms are not expressions in WolfSymb");
            case F::Tag::Sym: return symbol_ref(r->text);
            case F::Tag::Compound: return lower_compound(*r);
        }
        throw UnsupportedInterchangeError("unknown FacetIR node");
    }

private:
    Expr symbol_ref(const std::string& name) {
        if (o_.symbols) {
            auto it = o_.symbols->find(name);
            if (it != o_.symbols->end()) {
                if (it->second.ctx() != ctx_) throw ContextMismatchError("symbol '" + name + "' belongs to another context");
                return it->second;
            }
        }
        if (name == "I") return imaginary_unit(ctx_);
        if (name == "true" || name == "false")
            return call(ctx_->builtin(name == "true" ? Builtin::True : Builtin::False), {}, ctx_);
        if (name == "pi") return constant(ctx_, ConstantId::Pi);
        if (name == "EulerGamma") return constant(ctx_, ConstantId::EulerGamma);
        if (name == "Catalan") return constant(ctx_, ConstantId::Catalan);
        if (name == "inf") throw UnsupportedInterchangeError("infinity (inf) is not supported by this WolfSymb version");
        if (o_.strict) throw ParseError("unknown symbol '" + name + "'");
        if (!valid_identifier(name))
            throw UnsupportedInterchangeError("FacetIR name '" + name +
                                              "' is not a WolfSymb symbol (indices and meta variables are not supported yet)");
        return symbol(ctx_, name);
    }

    std::vector<Expr> lower_args(const F::Node& n) {
        std::vector<Expr> a;
        a.reserve(n.args.size());
        for (auto& x : n.args) a.push_back(lower(x));
        return a;
    }

    void arity(const F::Node& n, size_t k) {
        if (n.args.size() != k)
            throw ArityError("FacetIR head '" + n.text + "' takes " + std::to_string(k) + " argument(s), got " +
                             std::to_string(n.args.size()));
    }

    const Head* function_head(const std::string& name, size_t nargs) {
        int want = is_variadic_head_name(name) ? -1 : (int)nargs;
        if (const Head* h = ctx_->find_function(name, want)) {
            if (h->arity >= 0 && h->arity != (int)nargs)
                throw ArityError("'" + name + "' takes " + std::to_string(h->arity) + " argument(s), got " +
                                 std::to_string(nargs));
            return h;
        }
        if (o_.strict) throw ParseError("unknown function '" + name + "'");
        if (!valid_identifier(name)) throw UnsupportedInterchangeError("FacetIR head '" + name + "' is not supported");
        return ctx_->function(name, is_variadic_head_name(name) ? -1 : (int)nargs);
    }

    Expr lower_compound(const F::Node& n) {
        for (auto& [k, v] : n.attrs)
            if (k != "doc")
                throw UnsupportedInterchangeError("FacetIR attribute :" + k + " is not supported yet (on '" + n.text + "')");
        const std::string& h = n.text;
        // Chains a + b - c + ... (nested binary nodes from the parsers) are
        // flattened into one sum; building them pairwise is quadratic.
        if (h == "+" || (h == "-" && n.args.size() == 2)) {
            std::vector<Expr> terms;
            std::vector<std::pair<const F::Ref*, bool>> stack;
            auto push_children = [&](const F::Node& x, bool negate) {
                if (x.text == "+") {
                    for (auto it = x.args.rbegin(); it != x.args.rend(); ++it) stack.push_back({&*it, negate});
                } else {
                    stack.push_back({&x.args[1], !negate});
                    stack.push_back({&x.args[0], negate});
                }
            };
            push_children(n, false);
            while (!stack.empty()) {
                auto [x, negate] = stack.back();
                stack.pop_back();
                const F::Node& xn = **x;
                bool chain = xn.is_compound() && xn.attrs.empty() &&
                             (xn.text == "+" || (xn.text == "-" && xn.args.size() == 2));
                if (chain) {
                    push_children(xn, negate);
                    continue;
                }
                Expr v = lower(*x);
                terms.push_back(negate ? neg(v) : v);
            }
            return add(ctx_, terms);
        }
        if (h == "*") {
            std::vector<Expr> factors;
            std::vector<const F::Ref*> stack;
            for (auto it = n.args.rbegin(); it != n.args.rend(); ++it) stack.push_back(&*it);
            while (!stack.empty()) {
                const F::Ref* x = stack.back();
                stack.pop_back();
                if ((*x)->is("*") && (*x)->attrs.empty()) {
                    for (auto it = (*x)->args.rbegin(); it != (*x)->args.rend(); ++it) stack.push_back(&*it);
                } else {
                    factors.push_back(lower(*x));
                }
            }
            return mul(ctx_, factors);
        }
        if (h == "-") {
            arity(n, 1);
            return neg(lower(n.args[0]));
        }
        if (h == "neg") { arity(n, 1); return neg(lower(n.args[0])); }
        if (h == "/.") {
            // e /. x -> v, e /. list(x -> 1, y -> 2): simultaneous substitution of symbols;
            // other left-hand sides are replaced as subtrees
            arity(n, 2);
            Expr e = lower(n.args[0]);
            std::vector<F::Ref> rules;
            const F::Ref& r = n.args[1];
            if (r->is("list") || r->is("set")) rules = r->args;
            else rules.push_back(r);
            ExprMap<Expr> sym_rules;
            for (const F::Ref& rule : rules) {
                if (!rule->is("->") || rule->args.size() != 2)
                    throw UnsupportedInterchangeError("/. needs rules lhs -> rhs");
                Expr lhs = lower(rule->args[0]), rhs = lower(rule->args[1]);
                if (lhs.kind() == Kind::Symbol) sym_rules[lhs] = rhs;
                else e = replace(e, lhs, rhs);
            }
            return sym_rules.empty() ? e : substitute(e, sym_rules);
        }
        if (h == "//") {
            // e // f is f(e); e // f(a, b) is f(e, a, b)
            arity(n, 2);
            const F::Ref& f = n.args[1];
            if (f->tag == F::Tag::Sym) return lower(F::compound(f->text, {n.args[0]}));
            if (f->is_compound()) {
                std::vector<F::Ref> a{n.args[0]};
                a.insert(a.end(), f->args.begin(), f->args.end());
                return lower(F::compound(f->text, a, f->attrs));
            }
            throw UnsupportedInterchangeError("// needs a function on its right");
        }
        if (h == "/") { arity(n, 2); return div(lower(n.args[0]), lower(n.args[1])); }
        // predicates (GFX-CORE-002): a > b is lt(b, a), a >= b is le(b, a); == is eq
        if (h == "<" || h == ">" || h == "<=" || h == ">=" || h == "!=" || h == "==") {
            arity(n, 2);
            Expr a = lower(n.args[0]), b = lower(n.args[1]);
            Builtin k = (h == "<" || h == ">") ? Builtin::Lt : (h == "<=" || h == ">=") ? Builtin::Le
                        : h == "!=" ? Builtin::Ne : Builtin::Eq;
            bool swap = h == ">" || h == ">=";
            return call(ctx_->builtin(k), swap ? std::vector<Expr>{b, a} : std::vector<Expr>{a, b}, ctx_);
        }
        if (h == "&&" || h == "||") return call(ctx_->function(h == "&&" ? "and" : "or", -1), lower_args(n), ctx_);
        if (h == "^") { arity(n, 2); return pow(lower(n.args[0]), lower(n.args[1])); }
        if (h == "sqrt") { arity(n, 1); return pow(lower(n.args[0]), ctx_->half()); }
        if (h == "rat") { arity(n, 2); return div(lower(n.args[0]), lower(n.args[1])); }
        if (h == "clamp") {  // clamp(x, lo, hi) = min(max(x, lo), hi)
            arity(n, 3);
            auto a = lower_args(n);
            return call(ctx_->function("min", -1), {call(ctx_->function("max", -1), {a[0], a[1]}, ctx_), a[2]}, ctx_);
        }
        if (h == "diff") {
            if (n.args.size() < 2) throw ArityError("diff needs a body and at least one variable");
            Expr body = lower(n.args[0]);
            for (size_t i = 1; i < n.args.size(); ++i) {
                Expr v = lower(n.args[i]);
                if (v.kind() != Kind::Symbol) throw UnsupportedInterchangeError("diff variables must be symbols");
                body = diff(body, v);
            }
            return body;
        }
        if (h == "fderiv") {
            if (n.args.size() < 2 || n.args[0]->tag != F::Tag::Sym || !n.args[1]->is("seq"))
                throw UnsupportedInterchangeError("fderiv needs (fderiv f (seq orders...) args...)");
            std::vector<int> orders;
            for (auto& o : n.args[1]->args) {
                if (o->tag != F::Tag::Int) throw UnsupportedInterchangeError("fderiv orders must be integers");
                orders.push_back(std::stoi(o->text));
            }
            size_t nargs = n.args.size() - 2;
            const Head* base = function_head(n.args[0]->text, nargs);
            std::vector<Expr> args;
            for (size_t i = 2; i < n.args.size(); ++i) args.push_back(lower(n.args[i]));
            // a built-in head at distinct symbols: differentiate, so closed forms (d/dz of 2F1, d/dx of AppellF1)
            // come out as diff(...) would give them; parameters stay derivative heads
            if (base->builtin != Builtin::None && orders.size() == args.size()) {
                // every differentiated slot holds a symbol that no other argument depends on
                bool distinct = true;
                for (size_t i = 0; i < args.size() && distinct; ++i) {
                    if (!orders[i]) continue;
                    distinct = args[i].kind() == Kind::Symbol;
                    for (size_t j = 0; j < args.size() && distinct; ++j)
                        if (j != i && depends_on(args[j], args[i])) distinct = false;
                }
                if (distinct) {
                    Expr body = call(base, args, ctx_);
                    for (size_t i = 0; i < args.size(); ++i)
                        for (int k = 0; k < orders[i]; ++k) body = diff(body, args[i]);
                    return body;
                }
            }
            return call(ctx_->derivative(base, orders), args, ctx_);
        }
        if (o_.operation && operation_heads().count(h)) return o_.operation(n);
        if (unsupported_heads().count(h))
            throw UnsupportedInterchangeError("FacetIR head '" + h + "' is not supported by this WolfSymb version");
        if ((h == "zeta" && n.args.size() >= 2) || h == "mzv")  // multiple zeta value (mzv(-1): alternating, depth 1)
            return call(ctx_->function("mzv", -1), lower_args(n), ctx_);
        // The script names that differ from the native head names (one name table with scripts and convert.py):
        // gamma(x) is Gamma(x), ceiling(x) is ceil(x). A bare `gamma` stays a symbol.
        if ((h == "gamma" || h == "Gamma") && n.args.size() == 3) {  // the generalized Gamma(a, z0, z1) = Gamma(a, z0) - Gamma(a, z1)
            std::vector<Expr> l = lower_args(n);
            return sub(call(ctx_->builtin(Builtin::GammaUpper), {l[0], l[1]}, ctx_),
                       call(ctx_->builtin(Builtin::GammaUpper), {l[0], l[2]}, ctx_));
        }
        Builtin b = builtin_from_native(h == "gamma" ? "Gamma" : h == "ceiling" ? "ceil" : h, (int)n.args.size());
        if (b != Builtin::None) {
            arity(n, (size_t)builtin_arity(b));
            return call(ctx_->builtin(b), lower_args(n), ctx_);
        }
        const Head* fh = function_head(h, n.args.size());
        return call(fh, lower_args(n), ctx_);
    }

    const ReadOptions& o_;
    Context* ctx_;
};

// ---------------------------------------------------------------- Mathematica printer

const char* mma_builtin(const std::string& native) {
    if (native == "ncmul") return "NonCommutativeMultiply";
    if (native == "mzv") return "MZV";
    if (native == "min") return "Min";
    if (native == "max") return "Max";
    Builtin b = builtin_from_native(native);
    return b == Builtin::None ? nullptr : builtin_mathematica_name(b);
}

int mma_prec(const F::Ref& r) {
    switch (r->tag) {
        case F::Tag::Int: return r->text[0] == '-' ? 480 : 1000;
        case F::Tag::Rat: return 400;
        case F::Tag::Compound:
            if ((r->text == "+" || r->text == "-") && r->args.size() >= 2) return 310;
            if ((r->text == "*" || r->text == "/") && r->args.size() >= 2) return 400;
            if (r->text == "neg" || (r->text == "-" && r->args.size() == 1)) return 480;
            if (r->text == "ncmul" && r->args.size() >= 2) return 510;
            if (r->text == "^") return 590;
            if (r->text == "||") return 215;
            if (r->text == "&&") return 216;
            if (r->text == "<" || r->text == "<=" || r->text == "!=" || r->text == "eq") return 290;
            return 1000;
        default: return 1000;
    }
}

std::string mma_input(const F::Ref& r);

std::string mma_wrap(const F::Ref& r, bool w) { return w ? "(" + mma_input(r) + ")" : mma_input(r); }

std::string mma_args(const std::vector<F::Ref>& a, size_t from = 0) {
    std::string s;
    for (size_t i = from; i < a.size(); ++i) s += (i > from ? ", " : "") + mma_input(a[i]);
    return s;
}

// Greek letters: WolfSymb/FacetIR names alpha, Gamma, ... <-> \[Alpha], \[CapitalGamma], ...
const std::vector<std::pair<std::string, std::string>>& greek_names() {
    static const std::vector<std::pair<std::string, std::string>> g = [] {
        std::vector<std::pair<std::string, std::string>> v;
        for (const char* n : {"Alpha", "Beta", "Gamma", "Delta", "Epsilon", "Zeta", "Eta", "Theta", "Iota",
                              "Kappa", "Lambda", "Mu", "Nu", "Xi", "Omicron", "Rho", "Sigma", "Tau", "Upsilon",
                              "Phi", "Chi", "Psi", "Omega"}) {
            std::string lower = n;
            lower[0] = (char)std::tolower((unsigned char)lower[0]);
            v.push_back({lower, std::string("\\[") + n + "]"});
            v.push_back({n, std::string("\\[Capital") + n + "]"});
        }
        return v;
    }();
    return g;
}

// Subscript characters at the end of a name (x₁, vₓ) -> Subscript[x, 1] / Subscript[v, x]: Mathematica symbols
// cannot contain them. Returns the ASCII/Greek letter or digit a subscript code point stands for, else "".
const char* mma_subscript_char(uint32_t cp) {
    static const char* digits[] = {"0", "1", "2", "3", "4", "5", "6", "7", "8", "9"};
    if (cp >= 0x2080 && cp <= 0x2089) return digits[cp - 0x2080];
    switch (cp) {
        case 0x2090: return "a"; case 0x2091: return "e"; case 0x2092: return "o"; case 0x2093: return "x";
        case 0x2095: return "h"; case 0x2096: return "k"; case 0x2097: return "l"; case 0x2098: return "m";
        case 0x2099: return "n"; case 0x209A: return "p"; case 0x209B: return "s"; case 0x209C: return "t";
        case 0x1D62: return "i"; case 0x1D63: return "r"; case 0x1D64: return "u"; case 0x1D65: return "v";
        case 0x1D66: return "\\[Beta]"; case 0x1D67: return "\\[Gamma]"; case 0x1D68: return "\\[Rho]";
        case 0x1D69: return "\\[Phi]"; case 0x1D6A: return "\\[Chi]";
        default: return "";
    }
}

// Inverse of the printer's Subscript[x, 1] handling: the subscript text for a digit string or a letter string
// (every character must have a subscript form), or "" when there is none.
std::string mma_subscript_text(const std::string& t) {
    std::string out;
    for (char c : t) {
        uint32_t cp = 0;
        if (c >= '0' && c <= '9') cp = 0x2080 + (c - '0');
        else {
            for (uint32_t k : {0x2090u, 0x2091u, 0x2092u, 0x2093u, 0x2095u, 0x2096u, 0x2097u, 0x2098u, 0x2099u, 0x209Au,
                               0x209Bu, 0x209Cu, 0x1D62u, 0x1D63u, 0x1D64u, 0x1D65u})
                if (mma_subscript_char(k)[0] == c && mma_subscript_char(k)[1] == 0) cp = k;
        }
        if (!cp) return "";
        utf8_append(out, cp);
    }
    return out;
}

std::string mma_symbol(const std::string& s) {
    {   // trailing run of subscript characters
        size_t cut = s.size();
        std::vector<std::string> parts;                 // subscript pieces, right to left
        while (cut > 0) {
            size_t b = cut - 1;
            while (b > 0 && ((unsigned char)s[b] & 0xC0) == 0x80) --b;
            uint32_t cp = 0;
            if (!utf8_decode(s, b, cp)) break;
            const char* t = mma_subscript_char(cp);
            if (!*t) break;
            parts.push_back(t);
            cut = b;
        }
        if (cut > 0 && cut < s.size()) {
            std::string digits, letters, sub;
            for (auto it = parts.rbegin(); it != parts.rend(); ++it) {
                bool d = (*it)[0] >= '0' && (*it)[0] <= '9';
                if (d) { if (!letters.empty()) { sub += (sub.empty() ? "" : ", ") + letters; letters.clear(); } digits += *it; }
                else { if (!digits.empty()) { sub += (sub.empty() ? "" : ", ") + digits; digits.clear(); } letters += *it; }
            }
            if (!digits.empty()) sub += (sub.empty() ? "" : ", ") + digits;
            if (!letters.empty()) sub += (sub.empty() ? "" : ", ") + letters;
            return "Subscript[" + mma_symbol(s.substr(0, cut)) + ", " + sub + "]";
        }
    }
    if (s == "pi") return "Pi";
    if (s == "true") return "True";
    if (s == "false") return "False";
    for (auto& [name, mma] : greek_names())
        if (name == s) return mma;
    return s;  // I, EulerGamma and user names are spelled the same
}

std::string mma_derivative(const std::string& f, const std::vector<std::string>& orders, const std::string& args) {
    std::string o;
    for (size_t i = 0; i < orders.size(); ++i) o += (i ? ", " : "") + orders[i];
    const char* name = mma_builtin(f);  // Derivative[1, 0, 0, 0][Hypergeometric2F1], not the native name (HG4)
    return "Derivative[" + o + "][" + (name ? std::string(name) : f) + "][" + args + "]";
}

std::string mma_input(const F::Ref& r) {
    switch (r->tag) {
        case F::Tag::Sym: return mma_symbol(r->text);
        case F::Tag::Int: case F::Tag::Rat: return r->text;
        case F::Tag::Real: return r->text;
        case F::Tag::Str: return "\"" + r->text + "\"";
        case F::Tag::Compound: break;
    }
    const auto& a = r->args;
    const std::string& h = r->text;
    int p = mma_prec(r);
    if (F::is_root_call(r)) {   // Root[#^5-#+1&, 1]
        std::string poly, compact = F::root_poly_text(r, "#");
        for (char c : compact) if (c != ' ') poly += c;
        return "Root[" + poly + "&, " + a[0]->text + "]";
    }
    if (h == "ncmul" && a.size() >= 2) {
        std::string out;
        for (size_t i = 0; i < a.size(); ++i) out += (i ? "**" : "") + mma_wrap(a[i], mma_prec(a[i]) <= 510);
        return out;
    }
    if ((h == "+" || h == "*") && a.size() >= 2) {
        std::string sep = h == "+" ? " + " : "*";
        std::string s;
        for (size_t i = 0; i < a.size(); ++i) {
            if (i && h == "+" && a[i]->is("neg") && a[i]->args.size() == 1) {  // a + neg(b): a - b
                s += " - " + mma_wrap(a[i]->args[0], mma_prec(a[i]->args[0]) <= p);
                continue;
            }
            s += (i ? sep : "") + mma_wrap(a[i], mma_prec(a[i]) < p);
        }
        return s;
    }
    if ((h == "-" || h == "/") && a.size() == 2)
        return mma_wrap(a[0], mma_prec(a[0]) < p) + (h == "-" ? " - " : "/") + mma_wrap(a[1], mma_prec(a[1]) <= p);
    if (h == "neg" || (h == "-" && a.size() == 1)) return "-" + mma_wrap(a[0], mma_prec(a[0]) < 480 || mma_prec(a[0]) == 400);
    if (h == "^" && a.size() == 2) {
        bool wb = mma_prec(a[0]) <= 590;
        bool we = mma_prec(a[1]) < 1000;
        return mma_wrap(a[0], wb) + "^" + mma_wrap(a[1], we);
    }
    if (h == "sqrt") return "Sqrt[" + mma_args(a) + "]";
    if ((h == "<" || h == "<=" || h == "!=" || h == "eq" || h == "&&" || h == "||") && a.size() == 2) {
        const char* op = h == "<" ? " < " : h == "<=" ? " <= " : h == "!=" ? " != " : h == "eq" ? " == " : h == "&&" ? " && " : " || ";
        return mma_wrap(a[0], mma_prec(a[0]) <= p) + op + mma_wrap(a[1], mma_prec(a[1]) <= p);
    }
    if (h == "not" && a.size() == 1) return "!" + mma_wrap(a[0], mma_prec(a[0]) < 1000);
    if (h == "piecewise" && !a.empty()) {  // Piecewise[{{v1, c1}, ...}, default]
        std::string s = "Piecewise[{";
        for (size_t i = 0; i + 1 < a.size(); i += 2) s += std::string(i ? ", " : "") + "{" + mma_input(a[i]) + ", " + mma_input(a[i + 1]) + "}";
        return s + "}, " + mma_input(a.back()) + "]";
    }
    if (h == "rootSum" && a.size() == 3) {  // RootSum[Function[t, p], Function[t, form]]
        std::string t = mma_input(a[2]);
        return "RootSum[Function[" + t + ", " + mma_input(a[0]) + "], Function[" + t + ", " + mma_input(a[1]) + "]]";
    }
    // atan2(y, x) is Mathematica's ArcTan[x, y] (x first)
    if (h == "atan2" && a.size() == 2) return "ArcTan[" + mma_input(a[1]) + ", " + mma_input(a[0]) + "]";
    if (h == "diff" && a.size() >= 2 && a[0]->is_compound()) {
        const auto& call = *a[0];
        std::vector<std::string> orders;
        for (auto& arg : call.args) {
            int k = 0;
            for (size_t i = 1; i < a.size(); ++i) k += F::same_tree(a[i], arg);
            orders.push_back(std::to_string(k));
        }
        return mma_derivative(call.text, orders, mma_args(call.args));
    }
    if (h == "fderiv" && a.size() >= 2) {
        std::vector<std::string> orders;
        for (auto& o : a[1]->args) orders.push_back(o->text);
        return mma_derivative(a[0]->text, orders, mma_args(a, 2));
    }
    if ((h == "zeta" && a.size() >= 2) || h == "mzv") return "MZV[" + mma_args(a) + "]";
    // hpl(x, m...) <-> HPL[{m...}, x] (Maitre's HPL), mpl(y, a...) <-> G[{a...}, y].
    if ((h == "hpl" || h == "mpl") && !a.empty())
        return std::string(h == "hpl" ? "HPL" : "G") + "[{" + mma_args(a, 1) + "}, " + mma_input(a[0]) + "]";
    // nielsenPolyLog(n, p, z) <-> PolyLog[n, p, z]; multiPolyLog(m..., x...) <-> MultiPolyLog[{m...}, {x...}]
    if (h == "nielsenPolyLog" && a.size() == 3) return "PolyLog[" + mma_args(a) + "]";
    if (h == "multiPolyLog" && !a.empty() && a.size() % 2 == 0) {
        std::vector<F::Ref> m(a.begin(), a.begin() + (long)a.size() / 2), x(a.begin() + (long)a.size() / 2, a.end());
        return "MultiPolyLog[{" + mma_args(m) + "}, {" + mma_args(x) + "}]";
    }
    // svhpl(z, a...) <-> SVHPL[{a...}, z], svmpl(z, a...) <-> SVG[{a...}, z], zSum(n, b...) <-> ZSum[{b...}, n]
    if ((h == "svhpl" || h == "svmpl" || h == "zSum") && !a.empty())
        return std::string(h == "svhpl" ? "SVHPL" : h == "svmpl" ? "SVG" : "ZSum") + "[{" + mma_args(a, 1) + "}, " +
               mma_input(a[0]) + "]";
    // sSum(n, a...) <-> SSum[{a...}, n], and the continuations sSumEven, sSumOdd
    if ((h == "sSum" || h == "sSumEven" || h == "sSumOdd") && !a.empty())
        return "S" + h.substr(1) + "[{" + mma_args(a, 1) + "}, " + mma_input(a[0]) + "]";
    // hypergeometricPFQ(p, q, a..., b..., z) <-> HypergeometricPFQ[{a...}, {b...}, z]
    if ((h == "hypergeometricPFQ" || h == "hypergeometricPFQRegularized") && a.size() >= 3 && a[0]->tag == F::Tag::Int &&
        a[1]->tag == F::Tag::Int) {
        size_t p = std::stoul(a[0]->text), q = std::stoul(a[1]->text);
        if (a.size() == p + q + 3) {
            auto list = [&](size_t from, size_t n) {
                std::string out;
                for (size_t i = 0; i < n; ++i) out += (i ? ", " : "") + mma_input(a[from + i]);
                return "{" + out + "}";
            };
            return std::string(h == "hypergeometricPFQ" ? "HypergeometricPFQ" : "HypergeometricPFQRegularized") + "[" +
                   list(2, p) + ", " + list(2 + p, q) + ", " + mma_input(a.back()) + "]";
        }
    }
    // hypergeometricPFQDerivative(p, q, m..., n..., a..., b..., z) ->
    //   Derivative[{m...}, {n...}, 0][HypergeometricPFQ][{a...}, {b...}, z] (HG4)
    if (h == "hypergeometricPFQDerivative" && a.size() >= 3 && a[0]->tag == F::Tag::Int && a[1]->tag == F::Tag::Int) {
        size_t p = std::stoul(a[0]->text), q = std::stoul(a[1]->text);
        if (a.size() == 2 * p + 2 * q + 3) {
            auto list = [&](size_t from, size_t n) {
                std::string out;
                for (size_t i = 0; i < n; ++i) out += (i ? ", " : "") + mma_input(a[from + i]);
                return "{" + out + "}";
            };
            return "Derivative[" + list(2, p) + ", " + list(2 + p, q) + ", 0][HypergeometricPFQ][" +
                   list(2 + p + q, p) + ", " + list(2 + 2 * p + q, q) + ", " + mma_input(a.back()) + "]";
        }
    }
    if (h.rfind("weierstrass", 0) == 0 && a.size() == 3)
        if (const char* name = mma_builtin(h))
            return std::string(name) + "[" + mma_input(a[0]) + ", {" + mma_args(a, 1) + "}]";
    if (const char* name = mma_builtin(h)) return std::string(name) + "[" + mma_args(a) + "]";
    return h + "[" + mma_args(a) + "]";
}

// FullForm written from the expression itself, faithful to Mathematica's
// internal form: Rational[p, q], Complex[a, b], Power[E, x] for exp(x).
std::string full_real(const fmpq* q) {
    Num tmp;
    if (fmpz_is_one(fmpq_denref(q))) return tmp.rational_str(q);
    char* n = fmpz_get_str(nullptr, 10, fmpq_numref(q));
    char* d = fmpz_get_str(nullptr, 10, fmpq_denref(q));
    std::string r = std::string("Rational[") + n + ", " + d + "]";
    flint_free(n);
    flint_free(d);
    return r;
}

std::string full_number(const Num& v) {
    if (v.is_real()) return full_real(v.re());
    return "Complex[" + full_real(v.re()) + ", " + full_real(v.im()) + "]";
}

std::string full_form(const Expr& e) {
    auto join = [](const std::vector<std::string>& parts) {
        std::string s;
        for (size_t i = 0; i < parts.size(); ++i) s += (i ? ", " : "") + parts[i];
        return s;
    };
    switch (e.kind()) {
        case Kind::Number: return full_number(num_of(e));
        case Kind::Symbol: return mma_symbol(as<SymbolNode>(e).name);
        case Kind::Constant:
            switch (as<ConstantNode>(e).id) {
                case ConstantId::Pi: return "Pi";
                case ConstantId::EulerGamma: return "EulerGamma";
                case ConstantId::Catalan: return "Catalan";
                case ConstantId::E: return "E";
            }
            return "E";
        case Kind::Pow: return "Power[" + full_form(as<PowNode>(e).base) + ", " + full_form(as<PowNode>(e).exp) + "]";
        case Kind::Mul: {
            auto& m = as<MulNode>(e);
            std::vector<std::string> parts;
            if (!m.coeff.is_one()) parts.push_back(full_number(m.coeff));
            for (auto& f : m.factors) parts.push_back(full_form(f));
            return "Times[" + join(parts) + "]";
        }
        case Kind::Add: {
            auto& a = as<AddNode>(e);
            std::vector<std::string> parts;
            if (!a.constant.is_zero()) parts.push_back(full_number(a.constant));
            for (size_t i = 0; i < a.terms.size(); ++i) {
                if (a.coeffs[i].is_one()) { parts.push_back(full_form(a.terms[i])); continue; }
                std::vector<std::string> t{full_number(a.coeffs[i])};
                const Expr& r = a.terms[i];
                if (r.kind() == Kind::Mul)
                    for (auto& f : as<MulNode>(r).factors) t.push_back(full_form(f));
                else
                    t.push_back(full_form(r));
                parts.push_back("Times[" + join(t) + "]");
            }
            return "Plus[" + join(parts) + "]";
        }
        case Kind::Call: {
            auto& c = as<CallNode>(e);
            std::vector<std::string> args;
            for (auto& x : c.args) args.push_back(full_form(x));
            if (c.head->builtin == Builtin::Exp) return is_one(c.args[0]) ? "E" : "Power[E, " + args[0] + "]";
            if (c.head->is_derivative()) {
                std::vector<std::string> o;
                for (int k : c.head->orders) o.push_back(std::to_string(k));
                const char* bn = mma_builtin(c.head->name);  // Derivative[1, 0, 0, 0][Hypergeometric2F1]
                return "Derivative[" + join(o) + "][" + (bn ? std::string(bn) : c.head->name) + "][" + join(args) + "]";
            }
            if (c.head->special == Special::HPL || c.head->special == Special::MPL) {
                std::vector<std::string> word(args.begin() + 1, args.end());
                return std::string(c.head->special == Special::HPL ? "HPL" : "G") + "[List[" + join(word) + "], " + args[0] + "]";
            }
            if (c.head->special == Special::SVHPL || c.head->special == Special::SVMPL || c.head->special == Special::ZSum) {
                std::vector<std::string> word(args.begin() + 1, args.end());
                const char* m = c.head->special == Special::SVHPL ? "SVHPL" : c.head->special == Special::SVMPL ? "SVG" : "ZSum";
                return std::string(m) + "[List[" + join(word) + "], " + args[0] + "]";
            }
            if (c.head->special == Special::SSum || c.head->special == Special::SSumEven || c.head->special == Special::SSumOdd) {
                std::vector<std::string> word(args.begin() + 1, args.end());
                return "S" + c.head->name.substr(1) + "[List[" + join(word) + "], " + args[0] + "]";
            }
            if ((c.head->special == Special::PFQ || c.head->special == Special::PFQRegularized) && args.size() >= 3 &&
                is_integer_number(c.args[0]) && is_integer_number(c.args[1])) {
                size_t p = (size_t)num_of(c.args[0]).get_si(), q = (size_t)num_of(c.args[1]).get_si();
                if (args.size() == p + q + 3) {
                    std::vector<std::string> up(args.begin() + 2, args.begin() + 2 + (long)p);
                    std::vector<std::string> lo(args.begin() + 2 + (long)p, args.end() - 1);
                    return std::string(c.head->special == Special::PFQ ? "HypergeometricPFQ" : "HypergeometricPFQRegularized") +
                           "[List[" + join(up) + "], List[" + join(lo) + "], " + args.back() + "]";
                }
            }
            if (c.head->special == Special::PFQDerivative && args.size() >= 3 && is_integer_number(c.args[0]) &&
                is_integer_number(c.args[1])) {  // HG4
                size_t p = (size_t)num_of(c.args[0]).get_si(), q = (size_t)num_of(c.args[1]).get_si();
                if (args.size() == 2 * p + 2 * q + 3) {
                    auto part = [&](size_t from, size_t n) {
                        return std::vector<std::string>(args.begin() + (long)from, args.begin() + (long)(from + n));
                    };
                    return "Derivative[List[" + join(part(2, p)) + "], List[" + join(part(2 + p, q)) +
                           "], 0][HypergeometricPFQ][List[" + join(part(2 + p + q, p)) + "], List[" +
                           join(part(2 + 2 * p + q, q)) + "], " + args.back() + "]";
                }
            }
            if (c.head->builtin == Builtin::RootSum && args.size() == 3)
                return "RootSum[Function[" + args[2] + ", " + args[0] + "], Function[" + args[2] + ", " + args[1] + "]]";
            const char* name = mma_builtin(c.head->name);
            if (name && c.head->name.rfind("weierstrass", 0) == 0 && args.size() == 3)
                return std::string(name) + "[" + args[0] + ", List[" + args[1] + ", " + args[2] + "]]";
            return std::string(name ? name : c.head->name.c_str()) + "[" + join(args) + "]";
        }
        default: return "Null";
    }
}

// ---------------------------------------------------------------- Mathematica reader

class MmaParser {
public:
    explicit MmaParser(const std::string& in) : in_(in) {
        if (in.size() > (64u << 20)) throw ParseError("input too large");
        lex();
    }

    F::Ref parse() {
        F::Ref r = rule();
        if (toks_[p_].k != K::End) fail("unexpected '" + toks_[p_].s + "'");
        return r;
    }

private:
    enum class K { Ident, Int, Real, Str, Op, End };
    struct Tok { K k; std::string s; size_t pos; };

    [[noreturn]] void fail(const std::string& m) {
        throw ParseError("Mathematica input: " + m + " at offset " + std::to_string(toks_[p_].pos));
    }

    // the name of the Greek letter (as \[Name]), pi or infinity written as a UTF-8 character at i, else ""
    std::string raw_letter(size_t i) const {
        static const std::map<std::string, std::string> table = [] {
            std::map<std::string, std::string> t{{"\u03C0", "Pi"}, {"\u221E", "Infinity"}};
            static const char* code[][2] = {
                {"Alpha", "\u03B1"}, {"Beta", "\u03B2"}, {"Gamma", "\u03B3"}, {"Delta", "\u03B4"}, {"Epsilon", "\u03F5"},
                {"CurlyEpsilon", "\u03B5"}, {"Zeta", "\u03B6"}, {"Eta", "\u03B7"}, {"Theta", "\u03B8"}, {"CurlyTheta", "\u03D1"},
                {"Iota", "\u03B9"}, {"Kappa", "\u03BA"}, {"CurlyKappa", "\u03F0"}, {"Lambda", "\u03BB"}, {"Mu", "\u03BC"}, {"Nu", "\u03BD"},
                {"Xi", "\u03BE"}, {"Omicron", "\u03BF"}, {"CurlyPi", "\u03D6"}, {"Rho", "\u03C1"}, {"CurlyRho", "\u03F1"},
                {"FinalSigma", "\u03C2"}, {"Sigma", "\u03C3"}, {"Tau", "\u03C4"}, {"Upsilon", "\u03C5"}, {"Phi", "\u03D5"},
                {"CurlyPhi", "\u03C6"}, {"Chi", "\u03C7"}, {"Psi", "\u03C8"}, {"Omega", "\u03C9"},
                {"CapitalAlpha", "\u0391"}, {"CapitalBeta", "\u0392"}, {"CapitalGamma", "\u0393"}, {"CapitalDelta", "\u0394"},
                {"CapitalEpsilon", "\u0395"}, {"CapitalZeta", "\u0396"}, {"CapitalEta", "\u0397"}, {"CapitalTheta", "\u0398"},
                {"CapitalIota", "\u0399"}, {"CapitalKappa", "\u039A"}, {"CapitalLambda", "\u039B"}, {"CapitalMu", "\u039C"},
                {"CapitalNu", "\u039D"}, {"CapitalXi", "\u039E"}, {"CapitalOmicron", "\u039F"}, {"CapitalPi", "\u03A0"},
                {"CapitalRho", "\u03A1"}, {"CapitalSigma", "\u03A3"}, {"CapitalTau", "\u03A4"}, {"CapitalUpsilon", "\u03A5"},
                {"CapitalPhi", "\u03A6"}, {"CapitalChi", "\u03A7"}, {"CapitalPsi", "\u03A8"}, {"CapitalOmega", "\u03A9"}};
            for (auto& [name, mma] : greek_names())
                for (auto& c : code)
                    if (mma == "\\[" + std::string(c[0]) + "]") t.emplace(c[1], name);
            return t;
        }();
        unsigned char c = (unsigned char)in_[i];
        if (c < 0x80) return "";
        auto it = table.find(in_.substr(i, c >= 0xE0 ? 3 : 2));
        return it == table.end() ? "" : it->second;
    }

    void lex() {
        size_t i = 0, n = in_.size();
        while (true) {
            while (i < n) {
                if (std::isspace((unsigned char)in_[i])) { ++i; continue; }
                if (in_[i] == '\\' && i + 1 < n && (in_[i + 1] == '\n' || in_[i + 1] == '\r')) { i += 2; continue; }
                if (in_.compare(i, 2, "(*") == 0) {
                    int depth = 0;
                    size_t start = i;
                    while (i < n) {
                        if (in_.compare(i, 2, "(*") == 0) { ++depth; i += 2; }
                        else if (in_.compare(i, 2, "*)") == 0) { i += 2; if (--depth == 0) break; }
                        else ++i;
                    }
                    if (depth) throw ParseError("unterminated comment at offset " + std::to_string(start));
                    continue;
                }
                break;
            }
            if (i >= n) break;
            size_t s = i;
            char c = in_[i];
            if (std::isdigit((unsigned char)c) || (c == '.' && i + 1 < n && std::isdigit((unsigned char)in_[i + 1]))) {
                bool real = false;
                while (i < n && std::isdigit((unsigned char)in_[i])) ++i;
                if (i < n && in_[i] == '.' && !(i + 1 < n && in_[i + 1] == '.')) {
                    real = true;
                    ++i;
                    while (i < n && std::isdigit((unsigned char)in_[i])) ++i;
                }
                while (i < n && (in_[i] == '`' || (in_[i] == '*' && i + 1 < n && in_[i + 1] == '^'))) {
                    real = true;  // precision marks and *^ exponents
                    if (in_[i] == '`') { ++i; while (i < n && (std::isdigit((unsigned char)in_[i]) || in_[i] == '.' || in_[i] == '`')) ++i; }
                    else { i += 2; if (i < n && in_[i] == '-') ++i; while (i < n && std::isdigit((unsigned char)in_[i])) ++i; }
                }
                toks_.push_back({real ? K::Real : K::Int, in_.substr(s, i - s), s});
                continue;
            }
            // a \[TensorProduct] b (InputForm writes the private-use character U+F3DA, which shows as a blank)
            if (in_.compare(i, 16, "\\[TensorProduct]") == 0 || in_.compare(i, 3, "\xEF\x8F\x9A") == 0) {
                toks_.push_back({K::Op, "tensor", s});
                i += in_[i] == '\\' ? 16 : 3;
                continue;
            }
            // ASCII only: in a UTF-8 locale isalpha accepts the first byte of a longer character
            auto ascii_alnum = [&](size_t k) { return (unsigned char)in_[k] < 0x80 && std::isalnum((unsigned char)in_[k]); };
            if (ascii_alnum(i) || c == '$' || (c == '\\' && i + 1 < n && in_[i + 1] == '[') || !raw_letter(i).empty()) {
                std::string name;
                while (i < n) {
                    if (ascii_alnum(i) || in_[i] == '$' || in_[i] == '`') {
                        name += in_[i++];
                    } else if (std::string raw = raw_letter(i); !raw.empty()) {  // InputForm writes the letters themselves
                        name += raw;
                        i += (unsigned char)in_[i] >= 0xE0 ? 3 : 2;
                    } else if (in_[i] == '\\' && i + 1 < n && in_[i + 1] == '[') {
                        size_t close = in_.find(']', i);
                        if (close == std::string::npos) throw ParseError("unterminated named character at offset " + std::to_string(i));
                        std::string full = in_.substr(i, close - i + 1);
                        i = close + 1;
                        std::string mapped;
                        if (full == "\\[Pi]") mapped = "Pi";
                        else if (full == "\\[ImaginaryI]") mapped = "I";
                        else if (full == "\\[ExponentialE]") mapped = "E";
                        else if (full == "\\[Infinity]") mapped = "Infinity";
                        else
                            for (auto& [nm, mma] : greek_names())
                                if (mma == full) mapped = nm;
                        if (mapped.empty()) throw ParseError("unsupported named character " + full + " at offset " + std::to_string(s));
                        name += mapped;
                    } else {
                        break;
                    }
                }
                toks_.push_back({K::Ident, name, s});
                continue;
            }
            if (c == '"') {
                ++i;
                while (i < n && in_[i] != '"') i += in_[i] == '\\' ? 2 : 1;
                if (i >= n) throw ParseError("unterminated string at offset " + std::to_string(s));
                ++i;
                toks_.push_back({K::Str, in_.substr(s + 1, i - s - 2), s});
                continue;
            }
            if (in_.compare(i, 2, "->") == 0 || in_.compare(i, 2, "**") == 0 || in_.compare(i, 2, "==") == 0 ||
                in_.compare(i, 2, "<=") == 0 || in_.compare(i, 2, ">=") == 0 || in_.compare(i, 2, "!=") == 0 ||
                in_.compare(i, 2, "&&") == 0 || in_.compare(i, 2, "||") == 0) {
                toks_.push_back({K::Op, in_.substr(i, 2), s});
                i += 2;
                continue;
            }
            if (std::string("+-*/^()[],{}'<>!").find(c) != std::string::npos) {
                toks_.push_back({K::Op, std::string(1, c), s});
                ++i;
                continue;
            }
            size_t len = 1;  // the whole UTF-8 character
            while (i + len < n && ((unsigned char)in_[i + len] & 0xC0) == 0x80) ++len;
            throw ParseError("Mathematica input: unsupported character '" + in_.substr(i, len) + "' at offset " + std::to_string(i));
        }
        toks_.push_back({K::End, "", n});
    }

    bool op(const char* s) const { return toks_[p_].k == K::Op && toks_[p_].s == s; }

    void guard() {
        if (++depth_ > 4000) fail("expression nested too deeply");
    }

    // a -> b (Rule), the lowest precedence in this subset
    F::Ref rule() {
        F::Ref l = disjunction();
        if (op("->")) {
            ++p_;
            return F::compound("->", {l, disjunction()});
        }
        return l;
    }

    // a || b, a && b, !a, comparisons (Mathematica's precedences: Or < And < Not < Equal/Less)
    F::Ref disjunction() {
        F::Ref l = conjunction();
        while (op("||")) { ++p_; l = F::compound("||", {l, conjunction()}); }
        return l;
    }
    F::Ref conjunction() {
        F::Ref l = negation();
        while (op("&&")) { ++p_; l = F::compound("&&", {l, negation()}); }
        return l;
    }
    F::Ref negation() {
        if (op("!")) { ++p_; return F::compound("not", {negation()}); }
        return comparison();
    }
    // a < b < c is (a < b) && (b < c); == stays an equation node (algebra relations read it)
    F::Ref comparison() {
        F::Ref l = sum();
        F::Ref result;
        while (op("<") || op(">") || op("<=") || op(">=") || op("!=") || op("==")) {
            std::string o = toks_[p_++].s;
            F::Ref r = sum();
            F::Ref c = F::compound(o, {l, r});
            result = result ? F::compound("&&", {result, c}) : c;
            l = r;
        }
        return result ? result : l;
    }

    // One flat n-ary sum (a - b is a + neg(b)): a left-nested binary chain would be as deep as the number of
    // terms, and later recursive passes over a sum of 10^5+ terms overflowed the stack.
    F::Ref sum() {
        guard();
        F::Ref l = product();
        if (!op("+") && !op("-")) {
            --depth_;
            return l;
        }
        std::vector<F::Ref> terms{l};
        std::vector<char> minus{0};
        while (op("+") || op("-")) {
            minus.push_back(toks_[p_++].s == "-");
            terms.push_back(product());
        }
        --depth_;
        if (terms.size() < 64) {  // short sums keep the binary tree the converter expects
            F::Ref acc = terms[0];
            for (size_t i = 1; i < terms.size(); ++i) acc = F::compound(minus[i] ? "-" : "+", {acc, terms[i]});
            return acc;
        }
        for (size_t i = 1; i < terms.size(); ++i)
            if (minus[i]) terms[i] = F::compound("neg", {terms[i]});
        return F::compound("+", terms);
    }

    bool starts_primary() const {
        auto k = toks_[p_].k;
        return k == K::Int || k == K::Real || k == K::Ident || k == K::Str || op("(") || op("{");
    }

    F::Ref product() {
        F::Ref l = unary();
        while (true) {
            if (op("*")) { ++p_; l = F::compound("*", {l, unary()}); }
            else if (op("/")) { ++p_; l = F::compound("/", {l, unary()}); }
            else if (starts_primary()) { l = F::compound("*", {l, unary()}); }
            else break;
        }
        return l;
    }

    F::Ref unary() {
        guard();
        F::Ref r;
        if (op("-")) { ++p_; r = F::compound("neg", {unary()}); }
        else if (op("+")) { ++p_; r = unary(); }
        else r = tensor();
        --depth_;
        return r;
    }

    // a \[TensorProduct] b (precedence 495): tighter than Times and Dot, looser than **.
    F::Ref tensor() {
        F::Ref l = ncproduct();
        if (!op("tensor")) return l;
        std::vector<F::Ref> args{l};
        while (op("tensor")) {
            ++p_;
            args.push_back(ncproduct());
        }
        return head_call("TensorProduct", args);
    }

    // a ** b ** c (NonCommutativeMultiply): tighter than Times, looser than Power.
    F::Ref ncproduct() {
        F::Ref l = power();
        if (!op("**")) return l;
        std::vector<F::Ref> args{l};
        while (op("**")) {
            ++p_;
            args.push_back(power());
        }
        return F::compound("ncmul", args);
    }

    F::Ref power() {
        F::Ref b = postfix();
        if (op("^")) {
            ++p_;
            return F::compound("^", {b, unary()});
        }
        return b;
    }

    std::vector<F::Ref> bracket_args() {
        ++p_;  // '['
        std::vector<F::Ref> a;
        if (op("]")) { ++p_; return a; }
        while (true) {
            a.push_back(rule());
            if (op(",")) { ++p_; continue; }
            if (!op("]")) fail("expected ']'");
            ++p_;
            return a;
        }
    }

    F::Ref postfix() {
        Tok t = toks_[p_];
        if (t.k == K::Ident && toks_[p_ + 1].k == K::Op && toks_[p_ + 1].s == "'") {
            // f'[x], f''[x]: Derivative[n][f][x] for a function of one argument.
            ++p_;
            int n = 0;
            while (op("'")) { ++p_; ++n; }
            if (!op("[")) fail("f' must be applied to an argument");
            std::vector<F::Ref> args = bracket_args();
            if (args.size() != 1) fail("f'[...] is only defined for functions of one argument");
            return F::compound("fderiv", {F::sym(t.s), F::compound("seq", {F::integer(std::to_string(n))}), args[0]});
        }
        if (t.k == K::Ident && toks_[p_ + 1].k == K::Op && toks_[p_ + 1].s == "[") {
            ++p_;
            std::vector<F::Ref> a = bracket_args();
            if (t.s == "Derivative") {
                if (!op("[")) fail("Derivative[n][f][args] expected");
                std::vector<F::Ref> f = bracket_args();
                if (f.size() != 1 || f[0]->tag != F::Tag::Sym) fail("Derivative applies to a function name");
                if (!op("[")) fail("Derivative[n][f] must be applied to arguments");
                std::vector<F::Ref> args = bracket_args();
                // Derivative[{m..}, {n..}, k][HypergeometricPFQ][{a..}, {b..}, z] -> hypergeometricPFQDerivative
                // (p, q, m.., n.., a.., b.., z), differentiated k times in a symbol z (HG4 layout).
                if (f[0]->text == "HypergeometricPFQ" && a.size() == 3 && args.size() == 3 && a[0]->is("seq") &&
                    a[1]->is("seq") && args[0]->is("seq") && args[1]->is("seq")) {
                    size_t p = args[0]->args.size(), q = args[1]->args.size();
                    if (a[0]->args.size() != p || a[1]->args.size() != q)
                        fail("Derivative[{m..}, {n..}, k][HypergeometricPFQ]: one order per parameter");
                    std::vector<F::Ref> d{F::integer(std::to_string(p)), F::integer(std::to_string(q))};
                    for (auto& o : a[0]->args) d.push_back(o);
                    for (auto& o : a[1]->args) d.push_back(o);
                    for (auto& o : d)
                        if (o->tag != F::Tag::Int) fail("Derivative orders must be integers");
                    d.insert(d.end(), args[0]->args.begin(), args[0]->args.end());
                    d.insert(d.end(), args[1]->args.begin(), args[1]->args.end());
                    d.push_back(args[2]);
                    F::Ref r = F::compound("hypergeometricPFQDerivative", d);
                    if (a[2]->tag != F::Tag::Int) fail("Derivative orders must be integers");
                    long k = std::stol(a[2]->text);
                    if (k < 0 || k > 10000) fail("derivative order out of range");
                    if (k == 0) return r;
                    if (args[2]->tag != F::Tag::Sym) fail("a z-derivative of HypergeometricPFQ at a point: write it with /.");
                    std::vector<F::Ref> dd{r};
                    for (long j = 0; j < k; ++j) dd.push_back(args[2]);
                    return F::compound("diff", dd);
                }
                // Mathematica's built-in names (Hypergeometric2F1, AppellF1, ...) differentiate the native heads
                if (Builtin fb = builtin_from_mathematica(f[0]->text); fb != Builtin::None)
                    f[0] = F::sym(builtin_native_name(fb));
                std::vector<F::Ref> d{f[0], F::compound("seq", a)};
                d.insert(d.end(), args.begin(), args.end());
                return F::compound("fderiv", d);
            }
            if (op("[")) fail("curried calls are only supported for Derivative");
            return head_call(t.s, a);
        }
        return primary();
    }

    F::Ref head_call(const std::string& h, std::vector<F::Ref> a) {
        auto need = [&](size_t k) {
            if (a.size() != k) fail(h + " takes " + std::to_string(k) + " argument(s)");
        };
        if (h == "Series") {
            // Series[f, {x, a, n}] -> (series (binder x (approach a)) f :need (order n))
            if (a.size() != 2 || !a[1]->is("seq") || a[1]->args.size() != 3) fail("Series[f, {x, a, n}] expected");
            auto& spec = a[1]->args;
            F::Ref binder = F::compound("binder", {spec[0], F::compound("approach", {spec[1]})});
            return F::compound("series", {binder, a[0]}, {{"need", F::compound("order", {spec[2]})}});
        }
        if (h == "SeriesCoefficient") {
            if (a.size() != 2 || !a[1]->is("seq") || a[1]->args.size() != 3) fail("SeriesCoefficient[f, {x, a, n}] expected");
            auto& spec = a[1]->args;
            return F::compound("seriesCoefficient", {a[0], spec[0], spec[1], spec[2]});
        }
        if (h == "Limit") {
            // Limit[f, x -> a, Direction -> d]
            if (a.size() < 2 || !a[1]->is("->") || a[1]->args.size() != 2) fail("Limit[f, x -> a] expected");
            F::Ref binder = F::compound("binder", {a[1]->args[0], F::compound("approach", {a[1]->args[1]})});
            std::vector<std::pair<std::string, F::Ref>> attrs;
            for (size_t i = 2; i < a.size(); ++i) {
                if (!a[i]->is("->") || a[i]->args[0]->tag != F::Tag::Sym || a[i]->args[0]->text != "Direction")
                    fail("unsupported Limit option");
                const F::Ref& d = a[i]->args[1];
                std::string side;
                // Mathematica: Direction -> -1 or "FromAbove" approaches from larger values.
                // -1 reaches here as the integer "-1" or as neg(1) / -(1) / Times[-1]
                auto is_int = [](const F::Ref& v, const char* text) { return v->tag == F::Tag::Int && v->text == text; };
                bool minus_one = is_int(d, "-1") ||
                                 ((d->is("neg") || d->is("-") || d->is("Times")) && d->args.size() == 1 && is_int(d->args[0], "1")) ||
                                 (d->is("Times") && d->args.size() == 2 && is_int(d->args[0], "-1") && is_int(d->args[1], "1"));
                if ((d->tag == F::Tag::Str && d->text == "FromAbove") || minus_one)
                    side = "above";
                else if ((d->tag == F::Tag::Str && d->text == "FromBelow") || (d->tag == F::Tag::Int && d->text == "1"))
                    side = "below";
                else if (d->tag == F::Tag::Str && (d->text == "TwoSided" || d->text == "Reals"))
                    side = "both";
                else if (d->tag == F::Tag::Sym && d->text == "Reals")
                    side = "both";
                else
                    fail("unsupported Limit direction");
                attrs.push_back({"from", F::sym(side)});
            }
            return F::compound("lim", {binder, a[0]}, attrs);
        }
        if (h == "Normal") { need(1); return F::compound("normal", a); }
        if (h == "N") {
            if (a.size() == 1) return F::compound("N", a);
            need(2);
            return F::compound("N", {a[0]}, {{"need", F::compound("digits", {a[1]})}});
        }
        if (h == "D") {
            // D[e, x], D[e, x, y], D[e, {x, n}]: evaluated on reading, like diff[...].
            if (a.size() < 2) fail("D needs an expression and at least one variable");
            std::vector<F::Ref> d{a[0]};
            for (size_t i = 1; i < a.size(); ++i) {
                if (a[i]->is("seq")) {
                    if (a[i]->args.size() != 2 || a[i]->args[1]->tag != F::Tag::Int) fail("D[e, {x, n}] needs an integer n");
                    long k = std::stol(a[i]->args[1]->text);
                    if (k < 0 || k > 10000) fail("derivative order out of range");
                    for (long j = 0; j < k; ++j) d.push_back(a[i]->args[0]);
                } else {
                    d.push_back(a[i]);
                }
            }
            if (d.size() == 1) return a[0];
            return F::compound("diff", d);
        }
        // Operations map to their FacetIR heads, which reading rejects: they are
        // evaluated by a kernel entry point, never by parsing.
        static const std::map<std::string, std::string> operations = {
            {"Expand", "expand"}, {"Together", "together"}, {"Cancel", "cancel"}, {"Factor", "factor"},
            {"Simplify", "simplify"}, {"FullSimplify", "simplify"},
            {"Integrate", "integrate"}, {"Solve", "solve"}, {"Apart", "apart"},
            {"Collect", "collect"}, {"Sum", "sum"}, {"Product", "prod"}};
        auto op_it = operations.find(h);
        if (op_it != operations.end()) {
            // Options of the polynomial operations: Modulus -> p and, for Factor,
            // GaussianIntegers -> True or Extension -> I, as FacetIR need(...) attributes.
            bool polynomial = h == "Expand" || h == "Together" || h == "Cancel" || h == "Factor";
            std::vector<F::Ref> args;
            std::vector<F::Ref> needs;
            for (const F::Ref& x : a) {
                bool option = polynomial && x->is("->") && x->args.size() == 2 && x->args[0]->tag == F::Tag::Sym;
                if (!option) {
                    args.push_back(x);
                    continue;
                }
                const std::string& name = x->args[0]->text;
                const F::Ref& v = x->args[1];
                if (name == "Modulus") {
                    if (v->tag != F::Tag::Int) fail("Modulus -> p needs an integer p");
                    if (v->text != "0") needs.push_back(F::compound("modulus", {v}));
                } else if (h == "Factor" && (name == "GaussianIntegers" || name == "Extension")) {
                    // True/False are read as the Boolean names true/false
                    bool on = name == "GaussianIntegers" ? v->tag == F::Tag::Sym && (v->text == "true" || v->text == "True")
                                                         : v->tag == F::Tag::Sym && v->text == "I";
                    bool off = v->tag == F::Tag::Sym && (v->text == "false" || v->text == "False" || v->text == "None");
                    if (!on && !off) fail(name + " supports only " + (name == "Extension" ? "I or None" : "True or False"));
                    if (on) needs.push_back(F::sym("gaussian"));
                } else {
                    fail(h + ": option " + name + " is not supported");
                }
            }
            if (needs.size() > 1) fail(h + ": Modulus and Gaussian integers cannot be combined");
            if (needs.empty()) return F::compound(op_it->second, args);
            return F::compound(op_it->second, args, {{"need", needs[0]}});
        }
        if (h == "Subscript" && a.size() == 2 && a[0]->tag == F::Tag::Sym &&
            (a[1]->tag == F::Tag::Int || a[1]->tag == F::Tag::Sym) && a[1]->text[0] != '-') {   // Subscript[x, 1] -> x₁
            std::string sub = mma_subscript_text(a[1]->text);
            if (!sub.empty()) return F::sym(a[0]->text + sub);
        }
        if (h == "Plus") return F::compound("+", a);
        if (h == "NonCommutativeMultiply") return F::compound("ncmul", a);
        if (h == "MZV") return F::compound(a.size() == 1 ? "mzv" : "zeta", a);
        if (h == "List") return F::compound("seq", a);
        if (h == "Min" || h == "Max") return F::compound(h == "Min" ? "min" : "max", a);
        if (h == "Clip" && a.size() == 2 && a[1]->is("seq") && a[1]->args.size() == 2)   // Clip[x, {lo, hi}]
            return F::compound("clamp", {a[0], a[1]->args[0], a[1]->args[1]});
        if (h == "Clip") fail("Clip[x, {lo, hi}] is supported; Clip[x] and replacement values are not");
        if ((h == "HypergeometricPFQ" || h == "HypergeometricPFQRegularized") && a.size() == 3) {
            if (!a[0]->is("seq") || !a[1]->is("seq")) fail(h + "[{a1, ..., ap}, {b1, ..., bq}, z]");
            std::vector<F::Ref> args{F::integer(std::to_string(a[0]->args.size())), F::integer(std::to_string(a[1]->args.size()))};
            args.insert(args.end(), a[0]->args.begin(), a[0]->args.end());
            args.insert(args.end(), a[1]->args.begin(), a[1]->args.end());
            args.push_back(a[2]);
            return F::compound(h == "HypergeometricPFQ" ? "hypergeometricPFQ" : "hypergeometricPFQRegularized", args);
        }
        if ((h == "HPL" || h == "G") && a.size() == 2 && a[0]->is("seq")) {
            std::vector<F::Ref> args{a[1]};
            args.insert(args.end(), a[0]->args.begin(), a[0]->args.end());
            return F::compound(h == "HPL" ? "hpl" : "mpl", args);
        }
        if (h == "PolyLog" && a.size() == 3) return F::compound("nielsenPolyLog", a);
        if (h == "MultiPolyLog" && a.size() == 2 && a[0]->is("seq") && a[1]->is("seq") && a[0]->args.size() == a[1]->args.size()) {
            std::vector<F::Ref> args(a[0]->args.begin(), a[0]->args.end());
            args.insert(args.end(), a[1]->args.begin(), a[1]->args.end());
            return F::compound("multiPolyLog", args);
        }
        if ((h == "SVHPL" || h == "SVG" || h == "ZSum") && a.size() == 2 && a[0]->is("seq")) {
            std::vector<F::Ref> args{a[1]};
            args.insert(args.end(), a[0]->args.begin(), a[0]->args.end());
            return F::compound(h == "SVHPL" ? "svhpl" : h == "SVG" ? "svmpl" : "zSum", args);
        }
        if ((h == "SSum" || h == "SSumEven" || h == "SSumOdd") && a.size() == 2 && a[0]->is("seq")) {
            std::vector<F::Ref> args{a[1]};
            args.insert(args.end(), a[0]->args.begin(), a[0]->args.end());
            return F::compound("s" + h.substr(1), args);
        }
        if (h == "Zeta" && a.size() != 1) fail("Zeta[s, a] (Hurwitz zeta) is not supported; multiple zeta values are MZV[s1, s2, ...]");
        if (h == "Times") return F::compound("*", a);
        if (h == "Power") { need(2); return F::compound("^", a); }
        if (h == "Subtract") { need(2); return F::compound("-", a); }
        if (h == "Divide") { need(2); return F::compound("/", a); }
        if (h == "Minus") { need(1); return F::compound("neg", a); }
        if (h == "Sqrt") { need(1); return F::compound("sqrt", a); }
        if (h == "Rational") {
            need(2);
            if (a[0]->tag == F::Tag::Int && a[1]->tag == F::Tag::Int) return F::rat(a[0]->text + "/" + a[1]->text);
            return F::compound("/", a);
        }
        if (h == "Complex") { need(2); return F::compound("+", {a[0], F::compound("*", {a[1], F::sym("I")})}); }
        // Sec, Csc, Cot, Sech, Csch, Coth are heads of their own (sec, csc, ...), through the built-in name table.
        if (h == "ArcCot") { need(1); return F::compound("atan", {F::compound("^", {a[0], F::integer("-1")})}); }
        // the other reciprocal inverses on Mathematica's principal branches: ArcSec[z] = ArcCos[1/z], ...
        if (h == "ArcCoth" || h == "ArcSec" || h == "ArcCsc" || h == "ArcSech" || h == "ArcCsch") {
            need(1);
            const char* f = h == "ArcCoth" ? "atanh" : h == "ArcSec" ? "acos" : h == "ArcCsc" ? "asin"
                          : h == "ArcSech" ? "acosh" : "asinh";
            return F::compound(f, {F::compound("^", {a[0], F::integer("-1")})});
        }
        if (h == "ArcTan" && a.size() == 2) return F::compound("atan2", {a[1], a[0]});  // ArcTan[x, y]
        static const std::map<std::string, std::string> logic = {
            {"Less", "<"}, {"LessEqual", "<="}, {"Greater", ">"}, {"GreaterEqual", ">="}, {"Equal", "=="},
            {"Unequal", "!="}, {"And", "&&"}, {"Or", "||"}};
        auto lg = logic.find(h);
        if (lg != logic.end()) {
            if (a.size() < 2) fail(h + " needs two arguments");
            F::Ref r = F::compound(lg->second, {a[0], a[1]});
            for (size_t i = 2; i < a.size(); ++i)   // Less[a, b, c] chains, And[a, b, c] nests
                r = (h == "And" || h == "Or") ? F::compound(lg->second, {r, a[i]})
                                              : F::compound("&&", {r, F::compound(lg->second, {a[i - 1], a[i]})});
            return r;
        }
        if (h == "Piecewise") {  // Piecewise[{{v1, c1}, ...}, default]; the default is 0 when omitted
            if (a.empty() || a.size() > 2 || !a[0]->is("seq")) fail("Piecewise[{{value, condition}, ...}, default]");
            std::vector<F::Ref> out;
            for (auto& pair : a[0]->args) {
                if (!pair->is("seq") || pair->args.size() != 2) fail("Piecewise needs {value, condition} pairs");
                out.push_back(pair->args[0]);
                out.push_back(pair->args[1]);
            }
            out.push_back(a.size() == 2 ? a[1] : F::integer("0"));
            return F::compound("piecewise", out);
        }
        if (h == "Log" && a.size() == 2)
            return F::compound("/", {F::compound("log", {a[1]}), F::compound("log", {a[0]})});
        if (h == "Gamma" && a.size() == 3)  // Gamma[a, z0, z1] = Gamma[a, z0] - Gamma[a, z1]
            return F::compound("-", {F::compound("Gamma", {a[0], a[1]}), F::compound("Gamma", {a[0], a[2]})});
        if (h == "PolyGamma" && a.size() == 1) return F::compound("polygamma", {F::integer("0"), a[0]});
        if (h.rfind("Weierstrass", 0) == 0 && a.size() == 2 && a[1]->is("seq") && a[1]->args.size() == 2)
            if (Builtin wb = builtin_from_mathematica(h); wb != Builtin::None)  // WeierstrassP[u, {g2, g3}]
                return F::compound(builtin_native_name(wb), {a[0], a[1]->args[0], a[1]->args[1]});
        if ((h == "InverseJacobiSN" || h == "InverseJacobiCN") && a.size() == 2)  // F(asin v | m), F(acos v | m)
            return F::compound("ellipticF", {F::compound(h == "InverseJacobiSN" ? "asin" : "acos", {a[0]}), a[1]});
        if (h == "RootSum" && a.size() == 2) {  // RootSum[Function[t, p], Function[s, form]] -> rootSum(p, form, t)
            auto fn = [](const F::Ref& r) {
                return r->is("Function") && r->args.size() == 2 && r->args[0]->tag == F::Tag::Sym;
            };
            if (!fn(a[0]) || !fn(a[1])) fail("RootSum[Function[t, p], Function[t, form]] (named variables, not slots)");
            std::function<F::Ref(const F::Ref&)> rename = [&](const F::Ref& r) -> F::Ref {
                if (r->tag == F::Tag::Sym) return r->text == a[1]->args[0]->text ? a[0]->args[0] : r;
                if (r->tag != F::Tag::Compound) return r;
                std::vector<F::Ref> kids;
                for (auto& k : r->args) kids.push_back(rename(k));
                return F::compound(r->text, kids);
            };
            return F::compound("rootSum", {a[0]->args[1], rename(a[1]->args[1]), a[0]->args[0]});
        }
        Builtin b = builtin_from_mathematica(h);
        if (b != Builtin::None) return F::compound(builtin_native_name(b), a);
        return F::compound(h, a);
    }

    F::Ref primary() {
        Tok t = toks_[p_++];
        switch (t.k) {
            case K::Int: return F::integer(t.s);
            case K::Real: return F::real(t.s);
            case K::Str: return F::str(t.s);
            case K::Ident:
                if (t.s == "E") return F::compound("exp", {F::integer("1")});
                if (t.s == "Pi") return F::sym("pi");
                if (t.s == "Infinity") return F::sym("inf");
                if (t.s == "True") return F::sym("true");
                if (t.s == "False") return F::sym("false");
                return F::sym(t.s);
            case K::Op:
                if (t.s == "(") {
                    F::Ref r = rule();
                    if (!op(")")) fail("expected ')'");
                    ++p_;
                    return r;
                }
                if (t.s == "{") {  // a list: an ordered FacetIR seq
                    std::vector<F::Ref> items;
                    if (op("}")) { ++p_; return F::compound("seq", items); }
                    while (true) {
                        items.push_back(rule());
                        if (op(",")) { ++p_; continue; }
                        if (!op("}")) fail("expected '}'");
                        ++p_;
                        return F::compound("seq", items);
                    }
                }
                --p_;
                fail("unexpected '" + t.s + "'");
            case K::End:
                --p_;
                fail("unexpected end of input");
        }
        fail("unexpected token");
    }

    const std::string& in_;
    std::vector<Tok> toks_;
    size_t p_ = 0;
    int depth_ = 0;
};

}  // namespace

Expr from_facet(const F::Ref& tree, const ReadOptions& opts) {
    if (!opts.ctx) throw UnsupportedDomainError("from_facet: no context given");
    return Lowerer(opts).lower(tree);
}

F::Ref to_facet(const Expr& e, bool pretty) { return TreeBuilder(pretty).build(e); }

Expr parse_text(const std::string& text, const std::string& projection, const ReadOptions& opts) {
    F::Ref t;
    if (projection == "surface") t = F::read_surface(text);
    else if (projection == "strict") t = F::read_strict(text);
    else if (projection == "core") t = F::read_core(text);
    else if (projection == "object") t = F::read_object(text);
    else if (projection == "mathematica" || projection == "fullform") return from_mathematica(text, opts);
    else throw UnsupportedInterchangeError("unknown projection '" + projection + "'");
    return from_facet(t, opts);
}

std::string print_text(const Expr& e, const std::string& projection) {
    if (projection == "surface") return F::print_surface(to_facet(e, true));
    if (projection == "strict") return F::print_strict(to_facet(e, false));
    if (projection == "core") return F::print_core(to_facet(e, false));
    if (projection == "object") return F::print_object(to_facet(e, false));
    if (projection == "latex") return F::print_latex(to_facet(e, true));
    if (projection == "mathematica") return to_mathematica(e, false);
    if (projection == "fullform") return to_mathematica(e, true);
    throw UnsupportedInterchangeError("unknown projection '" + projection + "'");
}

std::string print_latex(const Expr& e) { return F::print_latex(to_facet(e, true)); }

std::string to_mathematica(const Expr& e, bool full) {
    return full ? full_form(e) : mma_input(to_facet(e, true));
}

Expr from_mathematica(const std::string& text, const ReadOptions& opts) {
    return from_facet(MmaParser(text).parse(), opts);
}

F::Ref read_mathematica_tree(const std::string& text) { return MmaParser(text).parse(); }

}  // namespace wolfsymb
