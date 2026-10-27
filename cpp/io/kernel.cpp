#include "io/kernel.hpp"

#include "expr/ops.hpp"
#include "poly/modular.hpp"
#include "poly/poly.hpp"

namespace wolfsymb {

namespace F = facet;

namespace {

class Runner {
public:
    explicit Runner(const ReadOptions& o) : opts_(o) {
        opts_.operation = [this](const F::Node& n) { return as_expression(eval_node(n), n.text); };
    }

    RunResult eval(const F::Ref& t) {
        if (t->is_compound() && is_operation(t->text)) return eval_node(*t);
        RunResult r;
        r.expr = lower(t);
        return r;
    }

private:
    static bool is_operation(const std::string& h) {
        return h == "expand" || h == "together" || h == "cancel" || h == "factor" || h == "series" || h == "lim" ||
               h == "normal" || h == "N" || h == "seriesCoefficient";
    }

    Expr lower(const F::Ref& t) { return from_facet(t, opts_); }

    static Expr as_expression(const RunResult& r, const std::string& head) {
        switch (r.kind) {
            case RunResult::Kind::Expression: return r.expr;
            case RunResult::Kind::Limit:
                if (r.limit.kind == LimitKind::Finite) return r.limit.value;
                throw UnsupportedDomainError("the limit inside this expression is not finite");
            default:
                throw UnsupportedDomainError("the result of " + head + " cannot be used inside an expression"
                                             " (use normal(...) to turn a series into an expression)");
        }
    }

    const F::Ref* attr(const F::Node& n, const char* key) {
        for (auto& [k, v] : n.attrs)
            if (k == key) return &v;
        return nullptr;
    }

    // (binder x (approach a)) -> variable, point, infinity flag (+1, -1, 0)
    void binder(const F::Node& n, Expr& var, Expr& point, int& infinity) {
        if (n.args.size() != 2 || !n.args[0]->is("binder") || n.args[0]->args.size() != 2 ||
            !n.args[0]->args[1]->is("approach") || n.args[0]->args[1]->args.size() != 1)
            throw UnsupportedInterchangeError(n.text + " needs the form " + n.text + "[x -> point](f)");
        var = lower(n.args[0]->args[0]);
        if (var.kind() != Kind::Symbol) throw UnsupportedDomainError(n.text + ": the variable must be a symbol");
        const F::Ref& p = n.args[0]->args[1]->args[0];
        infinity = 0;
        if (p->tag == F::Tag::Sym && p->text == "inf") infinity = 1;
        else if ((p->is("neg") || p->is("-")) && p->args.size() == 1 && p->args[0]->tag == F::Tag::Sym &&
                 p->args[0]->text == "inf")
            infinity = -1;
        point = infinity ? opts_.ctx->zero() : lower(p);
    }

    Num order_of(const F::Node& n, long fallback) {
        const F::Ref* need = attr(n, "need");
        if (!need) return Num(fallback);
        if (!(*need)->is("order") || (*need)->args.size() != 1)
            throw UnsupportedInterchangeError("expected @ need(order(n))");
        Expr o = lower((*need)->args[0]);
        if (!is_number(o) || !num_of(o).is_real()) throw UnsupportedDomainError("the order must be a rational number");
        return num_of(o);
    }

    RunResult eval_node(const F::Node& n) {
        RunResult r;
        const std::string& h = n.text;
        auto one_arg = [&]() -> Expr {
            if (n.args.size() != 1) throw ArityError(h + " takes one argument");
            return as_expression(eval(n.args[0]), h);
        };
        if (h == "expand" || h == "together" || h == "cancel" || h == "factor") {
            // @ need(modulus(p)): over F_p (cancel is the canonical form over F_p, as together);
            // factor @ need(gaussian): over Q(i).
            uint64_t p = 0;
            bool gaussian = false;
            if (const F::Ref* need = attr(n, "need")) {
                const F::Ref& q = *need;
                if (q->is("modulus") && q->args.size() == 1 && q->args[0]->tag == F::Tag::Int) {
                    unsigned long long v = 0;
                    try {
                        v = std::stoull(q->args[0]->text);
                    } catch (const std::exception&) {
                        throw UnsupportedDomainError(h + ": the modulus must be a prime below 2^64");
                    }
                    p = v;
                } else if (h == "factor" && q->tag == F::Tag::Sym && q->text == "gaussian") {
                    gaussian = true;
                } else {
                    throw UnsupportedInterchangeError(h == "factor" ? "expected @ need(modulus(p)) or @ need(gaussian)"
                                                                    : "expected @ need(modulus(p))");
                }
            }
            Expr e = one_arg();
            if (h == "expand") r.expr = p ? expand_mod(e, p) : expand(e);
            else if (h == "factor") r.expr = p ? factor_mod(e, p) : gaussian ? factor(e, true) : factor(e);
            else if (p) r.expr = together_mod(e, p);
            else r.expr = h == "together" ? together(e) : cancel(e);
            return r;
        }
        if (h == "series") {
            Expr var, point;
            int infinity;
            binder(n, var, point, infinity);
            Expr f = as_expression(eval(n.args[1]), h);
            r.kind = RunResult::Kind::Series;
            if (infinity < 0) {
                std::vector<SeriesResult> parts = series_parts_minus_infinity(f, var, order_of(n, 6));
                if (parts.size() != 1) throw UnsupportedDomainError("series at -inf: a sum of terms with different prefactors");
                r.series = parts[0];
                return r;
            }
            r.series = series(f, var, point, infinity > 0, order_of(n, 6));
            return r;
        }
        if (h == "lim") {
            Expr var, point;
            int infinity;
            binder(n, var, point, infinity);
            int direction = 0;
            if (const F::Ref* from = attr(n, "from")) {
                std::string s = (*from)->tag == F::Tag::Sym ? (*from)->text : "";
                if (s == "above") direction = 1;
                else if (s == "below") direction = -1;
                else if (s != "both") throw UnsupportedInterchangeError("from(...) must be above, below or both");
            }
            Expr f = as_expression(eval(n.args[1]), h);
            r.kind = RunResult::Kind::Limit;
            r.limit = limit(f, var, point, infinity, direction);
            return r;
        }
        if (h == "normal") {
            if (n.args.size() != 1) throw ArityError("normal takes one argument");
            RunResult s = eval(n.args[0]);
            r.expr = s.kind == RunResult::Kind::Series ? s.series.truncate() : as_expression(s, h);
            return r;
        }
        if (h == "seriesCoefficient") {
            if (n.args.size() != 4) throw ArityError("seriesCoefficient(f, x, a, n)");
            Expr f = as_expression(eval(n.args[0]), h);
            Expr var = lower(n.args[1]);
            bool inf = n.args[2]->tag == F::Tag::Sym && n.args[2]->text == "inf";
            Expr point = inf ? opts_.ctx->zero() : lower(n.args[2]);
            Expr k = lower(n.args[3]);
            if (!is_number(k) || !num_of(k).is_real()) throw UnsupportedDomainError("the exponent must be a rational number");
            r.expr = series(f, var, point, inf, num_of(k)).coefficient(num_of(k));
            return r;
        }
        if (h == "N") {
            long digits = 16;
            if (const F::Ref* need = attr(n, "need")) {
                if (!(*need)->is("digits") || (*need)->args.size() != 1 || (*need)->args[0]->tag != F::Tag::Int)
                    throw UnsupportedInterchangeError("expected @ need(digits(d))");
                digits = std::stol((*need)->args[0]->text);
            }
            r.kind = RunResult::Kind::Numeric;
            r.numeric = evaluate_arb(one_arg(), digits);
            return r;
        }
        throw UnsupportedInterchangeError("unknown operation " + h);
    }

    ReadOptions opts_;
};

}  // namespace

RunResult run_facet(const F::Ref& tree, const ReadOptions& opts) { return Runner(opts).eval(tree); }

RunResult run_text(const std::string& text, const std::string& dialect, const ReadOptions& opts) {
    F::Ref t;
    if (dialect == "surface") t = F::read_surface(text);
    else if (dialect == "strict") t = F::read_strict(text);
    else if (dialect == "core") t = F::read_core(text);
    else if (dialect == "object") t = F::read_object(text);
    else if (dialect == "mathematica" || dialect == "fullform") t = read_mathematica_tree(text);
    else throw UnsupportedInterchangeError("unknown dialect '" + dialect + "'");
    return run_facet(t, opts);
}

}  // namespace wolfsymb
