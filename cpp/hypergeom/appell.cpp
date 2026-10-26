// The Appell heads (see appell.hpp).
#include "hypergeom/appell.hpp"

#include <cmath>
#include <memory>
#include <mutex>

#include "core/error.hpp"
#include "expr/ops.hpp"
#include "holonomic/pfaffian.hpp"

namespace wolfsymb::hypergeom {

namespace {

// Immortal (allocated once, never destroyed): evaluator threads that released the GIL may still take the lock while
// the interpreter shuts down and static destructors run (the pattern of cpp/eta/eta.cpp; tests/unit/test_shutdown.py).
std::mutex& hook_mutex() {
    static std::mutex& m = *new std::mutex;
    return m;
}
AppellHook* g_hook = nullptr;  // never freed (it may hold a Python object; freeing at exit is unsafe)

// Index layout: number of parameters before (x, y).
size_t nparams(int kind) { return kind == 1 || kind == 4 ? 4 : 5; }

}  // namespace

int appell_kind(const Head* h) {
    if (h->is_derivative()) return 0;
    switch (h->builtin) {
        case Builtin::AppellF1: return 1;
        case Builtin::AppellF2: return 2;
        case Builtin::AppellF3: return 3;
        case Builtin::AppellF4: return 4;
        default: return 0;
    }
}

Expr appell_l0(Context* ctx, const Head* head, const std::vector<Expr>& args) {
    int kind = appell_kind(head);
    if (!kind || args.size() != nparams(kind) + 2) return Expr();
    const Expr& x = args[args.size() - 2];
    const Expr& y = args.back();
    if (is_zero(x) && is_zero(y)) return ctx->one();
    const auto& a = args;
    switch (kind) {
        case 1:  // (a)_{m+n} (b1)_m (b2)_n / (c)_{m+n}
            if (is_zero(a[0]) || (is_zero(a[1]) && is_zero(a[2]))) return ctx->one();
            break;
        case 2:  // (a)_{m+n} (b1)_m (b2)_n / ((c1)_m (c2)_n)
            if (is_zero(a[0]) || (is_zero(a[1]) && is_zero(a[2]))) return ctx->one();
            break;
        case 3:  // (a1)_m (a2)_n (b1)_m (b2)_n / (c)_{m+n}
            if ((is_zero(a[0]) || is_zero(a[2])) && (is_zero(a[1]) || is_zero(a[3]))) return ctx->one();
            break;
        case 4:  // (a)_{m+n} (b)_{m+n} / ((c1)_m (c2)_n)
            if (is_zero(a[0]) || is_zero(a[1])) return ctx->one();
            break;
    }
    return Expr();
}

Expr appell_partial(const CallNode& c, size_t k, Context* ctx) {
    int kind = appell_kind(c.head);
    size_t np = nparams(kind);
    if (!kind || k < np) return Expr();  // a parameter: derivative head
    bool dx = k == np;
    std::vector<Expr> a(c.args);
    Expr one = ctx->one();
    auto inc = [&](size_t i) { a[i] = add(a[i], one); };
    auto inv = [&](const Expr& e) { return pow(e, ctx->minus_one()); };
    std::vector<Expr> f;
    switch (kind) {
        case 1:  // d/dx F1 = a b1/c F1(a+1; b1+1, b2; c+1); d/dy: b2
            f = {c.args[0], c.args[dx ? 1 : 2], inv(c.args[3])};
            inc(0), inc(dx ? 1 : 2), inc(3);
            break;
        case 2:  // d/dx F2 = a b1/c1 F2(a+1; b1+1, b2; c1+1, c2)
            f = {c.args[0], c.args[dx ? 1 : 2], inv(c.args[dx ? 3 : 4])};
            inc(0), inc(dx ? 1 : 2), inc(dx ? 3 : 4);
            break;
        case 3:  // d/dx F3 = a1 b1/c F3(a1+1, a2; b1+1, b2; c+1)
            f = {c.args[dx ? 0 : 1], c.args[dx ? 2 : 3], inv(c.args[4])};
            inc(dx ? 0 : 1), inc(dx ? 2 : 3), inc(4);
            break;
        default:  // d/dx F4 = a b/c1 F4(a+1, b+1; c1+1, c2)
            f = {c.args[0], c.args[1], inv(c.args[dx ? 2 : 3])};
            inc(0), inc(1), inc(dx ? 2 : 3);
            break;
    }
    f.push_back(call(c.head, a, ctx));
    return mul(ctx, f);
}

namespace {

double mid_abs(const acb_struct* v) {
    double re = arf_get_d(arb_midref(acb_realref(v)), ARF_RND_NEAR);
    double im = arf_get_d(arb_midref(acb_imagref(v)), ARF_RND_NEAR);
    double r = std::hypot(re, im) + mag_get_d(arb_radref(acb_realref(v))) + mag_get_d(arb_radref(acb_imagref(v)));
    return std::isfinite(r) ? r : INFINITY;
}

// g = max_i G_i |z_i| of the tail bound (pfaffian.hpp): F1, F3 G = 1; F2 G = 2; F4 G = 4.
double series_ratio(int kind, double ax, double ay) {
    double G = kind == 2 ? 2 : kind == 4 ? 4 : 1;
    return G * std::max(ax, ay);
}

constexpr double kSeriesMax = 0.75;  // beyond this the transport (hook) is cheaper and as reliable

holo::Source ball_src(const acb_struct* v) {
    acb_t t;
    acb_init(t);
    acb_set(t, v);
    std::string d = holo::ball_dump(t);
    acb_clear(t);
    return holo::ball_source(d);
}

}  // namespace

bool appell_in_series_region(const CallNode& c, const std::function<const acb_struct*(const Expr&)>& at) {
    int kind = appell_kind(c.head);
    if (!kind) return false;
    double ax = mid_abs(at(c.args[c.args.size() - 2])), ay = mid_abs(at(c.args.back()));
    return series_ratio(kind, ax, ay) <= kSeriesMax;
}

void appell_evaluate(acb_t res, const CallNode& c, const std::function<const acb_struct*(const Expr&)>& at,
                     slong prec) {
    int kind = appell_kind(c.head);
    if (!kind) throw UnsupportedDomainError("evaluate: not an Appell call");
    // the argument balls carry ~prec bits: ask the series for what they can deliver (the evaluator raises prec
    // until the final ball is accurate enough)
    long digits = std::max<long>(5, (long)((prec - 24) / 3.3219));
    if (appell_in_series_region(c, at)) {
        const auto& a = c.args;
        holo::HornSum hs;
        hs.nvars = 2;
        auto F = [&](size_t i, std::vector<int> ell) { return holo::HornFactor{ball_src(at(a[i])), std::move(ell)}; };
        auto one = [](std::vector<int> ell) { return holo::HornFactor{holo::exact_source(1), std::move(ell)}; };
        switch (kind) {
            case 1:
                hs.num = {F(0, {1, 1}), F(1, {1, 0}), F(2, {0, 1})};
                hs.den = {F(3, {1, 1}), one({1, 0}), one({0, 1})};
                break;
            case 2:
                hs.num = {F(0, {1, 1}), F(1, {1, 0}), F(2, {0, 1})};
                hs.den = {F(3, {1, 0}), F(4, {0, 1}), one({1, 0}), one({0, 1})};
                break;
            case 3:
                hs.num = {F(0, {1, 0}), F(1, {0, 1}), F(2, {1, 0}), F(3, {0, 1})};
                hs.den = {F(4, {1, 1}), one({1, 0}), one({0, 1})};
                break;
            default:
                hs.num = {F(0, {1, 1}), F(1, {1, 1})};
                hs.den = {F(2, {1, 0}), F(3, {0, 1}), one({1, 0}), one({0, 1})};
                break;
        }
        hs.scale = holo::exact_source(1);
        std::vector<holo::Source> z{ball_src(at(a[a.size() - 2])), ball_src(at(a.back()))};
        holo::HornSumResult r = holo::horn_sum(hs, z, {{0, 0}}, digits, std::max<long>(4 * prec, 1 << 12));
        holo::ball_load(res, r.dump.at(0));
        return;
    }
    AppellHook hook;
    {
        std::lock_guard<std::mutex> lock(hook_mutex());
        if (g_hook) hook = *g_hook;
    }
    if (!hook)
        throw NoCertifiedMethod("evaluate: " + c.head->name + " outside the region of its double series needs the "
                                "Pfaffian continuation of wolfsymb.hypergeom (import wolfsymb)");
    for (const Expr& e : c.args)
        if (!is_number(e))
            throw NoCertifiedMethod("evaluate: " + c.head->name + " outside the region of its double series is "
                                    "continued for exact (Gaussian) rational parameters and arguments only");
    std::string dump = hook(kind, c.args, digits + 5);
    holo::ball_load(res, dump);
}

void set_appell_hook(AppellHook hook) {
    std::lock_guard<std::mutex> lock(hook_mutex());
    if (!g_hook) g_hook = new AppellHook();
    *g_hook = std::move(hook);
}

bool has_appell_hook() {
    std::lock_guard<std::mutex> lock(hook_mutex());
    return g_hook && *g_hook;
}

}  // namespace wolfsymb::hypergeom
