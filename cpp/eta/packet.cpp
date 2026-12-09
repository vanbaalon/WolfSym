#include "eta/packet.hpp"

#include <algorithm>
#include <atomic>
#include <climits>
#include <functional>
#include <utility>

#include "core/deadline.hpp"
#include "core/error.hpp"
#include "core/pool.hpp"
#include "core/threads.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "numeric/eval.hpp"

namespace wolfsymb {

namespace {

constexpr int kUnknownWeight = INT_MIN / 4;  // an atom without an MZV weight (e.g. 1/pi)
constexpr long kInf = LONG_MAX / 4;

const ZetaRing::Poly& zero_poly() {
    static const ZetaRing::Poly& z = *new ZetaRing::Poly;
    return z;
}

ZetaRing::Poly num_poly(const Num& v) {
    ZetaRing::Poly p;
    if (!v.is_zero()) p.emplace(ZetaRing::Mono{}, v);
    return p;
}

Num i_power(long k) {  // i^k
    long r = ((k % 4) + 4) % 4;
    if (r == 0) return Num(1);
    if (r == 1) return Num::imaginary_unit();
    if (r == 2) return Num(-1);
    return -Num::imaginary_unit();
}

// binomial(n, k) for any integer n (generalised), k >= 0.
Num gen_binomial(long n, long k) {
    Num r(1);
    for (long i = 0; i < k; ++i) r = r * Num(n - i) / Num(i + 1);
    return r;
}

int letter_with(int s, long add) {  // the letter s with its index raised by add, twist kept
    long idx = std::labs((long)s) + add;
    return (int)(s < 0 ? -idx : idx);
}

}  // namespace

// ---------------------------------------------------------------- the ring

struct ZetaRing::EtaCaches {
    std::map<std::pair<EtaWord, long>, ZetaRing::Poly> lattice;
    std::map<std::tuple<EtaWord, long, int>, ZSeries> series;
    std::map<std::tuple<EtaWord, long, int>, ZSeries> reduced;  // the same series in the Data Mine basis
};

ZetaRing::ZetaRing(Context* ctx, std::string even_basis)
    : eta_caches_(std::make_shared<EtaCaches>()), ctx_(ctx), even_basis_(std::move(even_basis)) {
    if (even_basis_ != "pi" && even_basis_ != "zeta")
        throw UnsupportedDomainError("ZetaRing: even_basis must be 'pi' or 'zeta'");
}

int ZetaRing::zeta_atom(const ZetaWord& w) {
    if (w.empty() || w[0] == 1) throw UnsupportedDomainError("ZetaRing: zeta atoms are nonempty convergent words");
    auto it = zeta_ids_.find(w);
    if (it != zeta_ids_.end()) return it->second;
    int id = (int)atoms_.size();
    atoms_.push_back({AtomKind::Zeta, w, Expr(), (int)eta_weight(w)});
    zeta_ids_.emplace(w, id);
    return id;
}

int ZetaRing::gamma_atom() {
    if (gamma_id_ < 0) {
        gamma_id_ = (int)atoms_.size();
        atoms_.push_back({AtomKind::Gamma, {}, constant(ctx_, ConstantId::EulerGamma), 1});
    }
    return gamma_id_;
}

int ZetaRing::expr_atom(const Expr& e, int weight) {
    auto it = expr_ids_.find(e);
    if (it != expr_ids_.end()) return it->second;
    int id = (int)atoms_.size();
    Atom at{AtomKind::Other, {}, e, weight};
    // an algebraic number b^(p/q), b and p/q rational: atom^q = b^p
    if (e.kind() == Kind::Pow && as<PowNode>(e).base.kind() == Kind::Number && as<PowNode>(e).exp.kind() == Kind::Number) {
        const Num& b = num_of(as<PowNode>(e).base);
        const Num& x = num_of(as<PowNode>(e).exp);
        if (x.is_real() && !x.is_integer() && fmpz_fits_si(fmpq_denref(x.re())) && fmpz_fits_si(fmpq_numref(x.re()))) {
            long p = fmpz_get_si(fmpq_numref(x.re())), q = fmpz_get_si(fmpq_denref(x.re()));
            if (q >= 2 && q <= 64 && std::labs(p) <= 64) {
                at.alg_q = q;
                at.alg_power = b.pow_si(p);
                special_ = true;
            }
        }
    }
    atoms_.push_back(std::move(at));
    expr_ids_.emplace(e, id);
    return id;
}

int ZetaRing::inverse_atom(int a) {
    if (atoms_[a].inverse >= 0) return atoms_[a].inverse;
    Expr e = atoms_[a].kind == AtomKind::Zeta ? mzv_expr(ctx_, atoms_[a].word) : atoms_[a].expr;
    int w = atoms_[a].weight == 0 ? 0 : kUnknownWeight;
    int b = expr_atom(pow_si(e, -1), w);
    if (b == a) throw Error("InternalError", "E_INTERNAL", "eta series: an atom equal to its inverse");
    atoms_[a].inverse = b;
    atoms_[b].inverse = a;
    special_ = true;
    return b;
}

// atom^q of an algebraic atom becomes the rational b^p; an atom times its inverse becomes 1.
void ZetaRing::normalize(Mono& m, Num& c) const {
    bool changed = false;
    for (size_t i = 0; i < m.size();) {
        size_t j = i;
        while (j < m.size() && m[j] == m[i]) ++j;
        const Atom& at = atoms_[m[i]];
        size_t n = j - i;
        if (at.alg_q && (long)n >= at.alg_q) {
            long k = (long)n / at.alg_q;
            c = c * at.alg_power.pow_si(k);
            m.erase(m.begin() + (long)i, m.begin() + (long)i + k * at.alg_q);
            changed = true;
            continue;
        }
        i = j;
    }
    for (size_t i = 0; i < m.size(); ++i) {
        int inv = atoms_[m[i]].inverse;
        if (inv < 0) continue;
        auto it = std::find(m.begin(), m.end(), inv);
        if (it == m.end()) continue;
        size_t pos = (size_t)(it - m.begin());
        m.erase(m.begin() + (long)std::max(i, pos));
        m.erase(m.begin() + (long)std::min(i, pos));
        changed = true;
        i = (size_t)-1;  // restart
    }
    (void)changed;
}

ZetaRing::Poly ZetaRing::inverse(const Poly& c) {
    Num v;
    if (numeric(c, &v)) {
        if (v.is_zero()) throw DivisionByZeroError("eta series: division by zero");
        return Poly{{Mono{}, Num(1) / v}};
    }
    if (c.size() == 1) {  // a monomial: exact
        const auto& [m, k] = *c.begin();
        Num coef = Num(1) / k;
        Mono inv;
        for (int a : m) {
            if (atoms_[a].alg_q) {  // a^-1 = b^-p a^(q-1)
                coef = coef / atoms_[a].alg_power;
                inv.insert(inv.end(), (size_t)(atoms_[a].alg_q - 1), a);
            } else {
                inv.push_back(inverse_atom(a));
            }
        }
        std::sort(inv.begin(), inv.end());
        normalize(inv, coef);
        return Poly{{inv, coef}};
    }
    // a sum: the atom 1/c (exact, not simplified against c)
    bool trans = false;
    for (auto& [m, k] : c)
        for (int a : m) trans |= atoms_[a].weight != 0;
    return Poly{{Mono{expr_atom(pow_si(to_expr(c), -1), trans ? kUnknownWeight : 0)}, Num(1)}};
}

int ZetaRing::mono_weight(const Mono& m) const {
    int w = 0;
    for (int a : m) {
        if (atoms_[a].weight == kUnknownWeight) return kUnknownWeight;
        w += atoms_[a].weight;
    }
    return w;
}

int ZetaRing::poly_weight(const Poly& p) const {
    int w = -1;
    for (auto& [m, c] : p) w = std::max(w, mono_weight(m));
    return w;
}

void ZetaRing::add_to(Poly& acc, const Poly& p, const Num& c) {
    if (c.is_zero()) return;
    for (auto& [m, v] : p) {
        auto [it, fresh] = acc.try_emplace(m, c.is_one() ? v : v * c);
        if (!fresh) {
            it->second += c.is_one() ? v : v * c;
            if (it->second.is_zero()) acc.erase(it);
        }
    }
}

namespace {
void check_weight(const ZetaRing& R, int w, const ZetaRing::Mono& m) {
    if (w != kUnknownWeight) return;
    std::string what;
    for (int a : m)
        if (R.atom(a).weight == kUnknownWeight) what = print_text(R.atom(a).expr, "surface");
    throw UnsupportedDomainError("weight filter: the factor " + what + " has no MZV weight");
}
}  // namespace

ZetaRing::Poly ZetaRing::mul(const Poly& a, const Poly& b, int max_weight) const {
    Poly out;
    if (a.empty() || b.empty()) return out;
    std::vector<int> wb;
    if (max_weight >= 0) {
        wb.reserve(b.size());
        for (auto& [m, c] : b) {
            wb.push_back(mono_weight(m));
            check_weight(*this, wb.back(), m);
        }
    }
    Mono merged;
    for (auto& [ma, ca] : a) {
        int wa = 0;
        if (max_weight >= 0) {
            wa = mono_weight(ma);
            check_weight(*this, wa, ma);
            if (wa > max_weight) continue;
        }
        size_t j = 0;
        for (auto& [mb, cb] : b) {
            if (max_weight >= 0 && wa + wb[j++] > max_weight) continue;
            merged.clear();
            std::merge(ma.begin(), ma.end(), mb.begin(), mb.end(), std::back_inserter(merged));
            Num v = ca * cb;
            if (special_) normalize(merged, v);
            auto [it, fresh] = out.try_emplace(merged, v);
            if (!fresh) {
                it->second += v;
                if (it->second.is_zero()) out.erase(it);
            }
        }
    }
    return out;
}

ZetaRing::Poly ZetaRing::weight_filter(const Poly& p, int max_weight) const {
    if (max_weight < 0) return p;
    Poly out;
    for (auto& [m, c] : p) {
        int w = mono_weight(m);
        check_weight(*this, w, m);
        if (w <= max_weight) out.emplace(m, c);
    }
    return out;
}

bool ZetaRing::numeric(const Poly& p, Num* value) {
    if (p.empty()) {
        if (value) *value = Num(0);
        return true;
    }
    if (p.size() == 1 && p.begin()->first.empty()) {
        if (value) *value = p.begin()->second;
        return true;
    }
    return false;
}

ZetaRing::Poly ZetaRing::from_expr(const Expr& e) {
    ExprMap<Poly> memo;
    std::function<Poly(const Expr&)> go = [&](const Expr& x) -> Poly {
        auto it = memo.find(x);
        if (it != memo.end()) return it->second;
        Poly r;
        auto atom_poly = [&](int id) { return Poly{{Mono{id}, Num(1)}}; };
        auto transcendental = [&](const Expr& y) {  // contains a weighted atom
            for (const Expr& n : postorder(y)) {
                if (n.kind() == Kind::Constant) return true;
                if (n.kind() == Kind::Call) {
                    auto& c = as<CallNode>(n);
                    if (c.head->builtin == Builtin::Zeta || c.head->special == Special::MZV || c.head->builtin == Builtin::Log)
                        return true;
                }
            }
            return false;
        };
        switch (x.kind()) {
        case Kind::Number:
            r = num_poly(num_of(x));
            break;
        case Kind::Constant: {
            auto id = as<ConstantNode>(x).id;
            if (id == ConstantId::EulerGamma) r = atom_poly(gamma_atom());
            else if (id == ConstantId::Pi) r = atom_poly(expr_atom(x, 1));
            else r = atom_poly(expr_atom(x, id == ConstantId::Catalan ? 2 : 0));
            break;
        }
        case Kind::Symbol:
            r = atom_poly(expr_atom(x, 0));
            break;
        case Kind::Add: {
            auto& a = as<AddNode>(x);
            r = num_poly(a.constant);
            for (size_t i = 0; i < a.terms.size(); ++i) add_to(r, go(a.terms[i]), a.coeffs[i]);
            break;
        }
        case Kind::Mul: {
            auto& m = as<MulNode>(x);
            r = num_poly(m.coeff);
            for (const Expr& f : m.factors) r = mul(r, go(f));
            break;
        }
        case Kind::Pow: {
            auto& p = as<PowNode>(x);
            if (is_integer_number(p.exp) && num_of(p.exp).fits_si() && num_of(p.exp).get_si() >= 0) {
                long n = num_of(p.exp).get_si();
                Poly base;
                if (p.base.kind() == Kind::Constant && as<ConstantNode>(p.base).id == ConstantId::Pi) {
                    // π^2 = 6 ζ(2)
                    r = num_poly(Num(6).pow_si(n / 2));
                    Poly z2{{Mono(n / 2, zeta_atom({2})), Num(1)}};
                    r = mul(r, z2);
                    if (n % 2) r = mul(r, atom_poly(expr_atom(p.base, 1)));
                    break;
                }
                base = go(p.base);
                r = num_poly(Num(1));
                for (long k = 0; k < n; ++k) r = mul(r, base);
                break;
            }
            r = atom_poly(expr_atom(x, transcendental(x) ? kUnknownWeight : 0));
            break;
        }
        case Kind::Call: {
            auto& c = as<CallNode>(x);
            if (c.head->builtin == Builtin::Zeta && c.args.size() == 1 && is_integer_number(c.args[0]) &&
                num_of(c.args[0]).fits_si() && num_of(c.args[0]).get_si() >= 2) {
                r = atom_poly(zeta_atom({(int)num_of(c.args[0]).get_si()}));
            } else if (c.head->special == Special::MZV && !c.head->is_derivative()) {
                ZetaWord w = eta_indices(x, 0);
                if (w.empty()) {
                    r = num_poly(Num(1));
                } else if (w[0] != 1) {
                    r = atom_poly(zeta_atom(w));
                } else {  // stuffle regularisation with ζ(1) = γ_E (the eta convention)
                    auto parts = eta_regularize(w);
                    Poly g = atom_poly(gamma_atom()), gk = num_poly(Num(1));
                    for (size_t k = 0; k < parts.size(); ++k) {
                        for (auto& [y, v] : parts[k]) add_to(r, mul(gk, y.empty() ? num_poly(Num(1)) : atom_poly(zeta_atom(y))), v);
                        gk = mul(gk, g);
                    }
                }
            } else if (c.head->builtin == Builtin::Log && c.args.size() == 1 && c.args[0].kind() == Kind::Number) {
                r = atom_poly(expr_atom(x, 1));
            } else {
                r = atom_poly(expr_atom(x, transcendental(x) ? kUnknownWeight : 0));
            }
            break;
        }
        default:
            r = atom_poly(expr_atom(x, kUnknownWeight));
        }
        memo.emplace(x, r);
        return r;
    };
    return go(e);
}

Expr ZetaRing::to_expr(const Poly& p) const {
    std::vector<Expr> atom_expr(atoms_.size());
    auto atom_of = [&](int id) -> const Expr& {
        if (!atom_expr[id].get()) {
            const Atom& a = atoms_[id];
            if (a.kind == AtomKind::Zeta)
                atom_expr[id] = (a.word == ZetaWord{2} && even_basis_ == "pi")
                                    ? wolfsymb::mul(number(ctx_, Num(1, 6)), pow_si(constant(ctx_, ConstantId::Pi), 2))
                                    : mzv_expr(ctx_, a.word);
            else
                atom_expr[id] = a.expr;
        }
        return atom_expr[id];
    };
    std::vector<Expr> terms;
    terms.reserve(p.size());
    for (auto& [m, c] : p) {
        std::vector<Expr> f{number(ctx_, c)};
        for (int a : m) f.push_back(atom_of(a));
        terms.push_back(wolfsymb::mul(ctx_, f));
    }
    return add(ctx_, terms);
}

const ZetaRing::Poly& ZetaRing::reduce_atom(int a) {
    auto it = reduced_.find(a);
    if (it != reduced_.end()) return it->second;
    Poly r;
    if (atoms_[a].kind != AtomKind::Zeta) {
        r = Poly{{Mono{a}, Num(1)}};
    } else {
        ZetaWord w = atoms_[a].word;
        int level = 1;
        for (int s : w)
            if (s < 0) level = 2;
        std::vector<ZetaTerm> terms = zeta_reduce_word(w, level);
        std::vector<ZetaWord> gens = zeta_generators((int)eta_weight(w), level);
        for (const ZetaTerm& term : terms) {
            Mono mm;
            for (int g : term.gens) mm.push_back(zeta_atom(gens[g]));
            std::sort(mm.begin(), mm.end());
            add_to(r, Poly{{mm, Num(1)}}, term.coeff);
        }
    }
    return reduced_.emplace(a, std::move(r)).first->second;
}

// The reduction of a monomial: reduction(prefix) * reduction(last atom), memoised (sorted monomials of a
// packet share their prefixes, so each partial product is formed once).
const ZetaRing::Poly& ZetaRing::reduce_mono(const Mono& m) {
    auto it = reduced_mono_.find(m);
    if (it != reduced_mono_.end()) return it->second;
    Poly r;
    if (m.empty()) r = num_poly(Num(1));
    else if (m.size() == 1) r = reduce_atom(m[0]);
    else {
        Mono prefix(m.begin(), m.end() - 1);
        Poly head = reduce_mono(prefix);  // copy: the map may rehash below
        r = mul(head, reduce_atom(m.back()));
    }
    return reduced_mono_.emplace(m, std::move(r)).first->second;
}

// Horner form over the monomial trie: the monomials of p are sorted, so those sharing a prefix are contiguous;
//   sum_m c_m prod_i red(a_i) = c_prefix + sum_a red(a) * [reduction of the monomials continuing with a],
// one product per trie node, of polynomials that are already summed (and cancelled) below it.
ZetaRing::Poly ZetaRing::reduce(const Poly& p) {
    std::vector<std::pair<const Mono*, const Num*>> items;
    items.reserve(p.size());
    for (auto& [m, c] : p) items.push_back({&m, &c});
    std::function<Poly(size_t, size_t, size_t)> node = [&](size_t lo, size_t hi, size_t depth) -> Poly {
        check_deadline();
        Poly out;
        size_t i = lo;
        while (i < hi && items[i].first->size() == depth) {  // monomials ending here (they sort first)
            add_to(out, Poly{{Mono{}, Num(1)}}, *items[i].second);
            ++i;
        }
        while (i < hi) {
            int a = (*items[i].first)[depth];
            size_t j = i;
            while (j < hi && (*items[j].first)[depth] == a) ++j;
            Poly below = node(i, j, depth + 1);
            add_to(out, mul(below, reduce_atom(a)), Num(1));
            i = j;
        }
        return out;
    };
    return node(0, items.size(), 0);
}

// ---------------------------------------------------------------- series

const ZetaRing::Poly& ZSeries::at(long k) const {
    if (k < val) return zero_poly();
    if (k >= end()) throw Error("UnsupportedDomainError", "E_ETA_DEPTH",
                                "eta series: the coefficient of u^" + std::to_string(k) + " is beyond the computed order");
    return c[(size_t)(k - val)];
}

namespace zseries {

ZSeries constant(const ZetaRing::Poly& p, long order) {
    ZSeries s;
    if (p.empty() || order < 0) {
        s.val = order + 1;
        return s;
    }
    s.val = 0;
    s.c.assign((size_t)order + 1, {});
    s.c[0] = p;
    return s;
}

ZSeries monomial(const Num& c, long power, long order) {
    ZSeries s;
    if (c.is_zero() || power > order) {
        s.val = order + 1;
        return s;
    }
    s.val = power;
    s.c.assign((size_t)(order - power + 1), {});
    s.c[0] = num_poly(c);
    return s;
}

ZSeries add(const ZSeries& a, const ZSeries& b, const Num& cb) {
    ZSeries s;
    long e = std::min(a.end(), b.end());
    s.val = std::min({a.val, b.val, e});
    for (long k = s.val; k < e; ++k) {
        ZetaRing::Poly p = a.at(k);
        ZetaRing::add_to(p, b.at(k), cb);
        s.c.push_back(std::move(p));
    }
    return s;
}

ZSeries scale(const ZetaRing& R, const ZSeries& a, const ZetaRing::Poly& c, int max_weight) {
    ZSeries s;
    s.val = a.val;
    s.c.reserve(a.c.size());
    for (auto& x : a.c) s.c.push_back(R.mul(c, x, max_weight));
    return s;
}

ZSeries mul(const ZetaRing& R, const ZSeries& a0, const ZSeries& b0, int max_weight) {
    // leading zeros removed: the known range of the product depends on the true valuations
    const ZSeries a = strip(a0), b = strip(b0);
    ZSeries s;
    long e = std::min(a.end() + b.val, b.end() + a.val);
    s.val = std::min(a.val + b.val, e);
    long len = e - s.val;
    if (len <= 0) return s;
    s.c.assign((size_t)len, {});
    auto coefficient = [&](long t) {
        ZetaRing::Poly acc;
        for (long i = std::max(0L, t - (long)b.c.size() + 1); i <= t && i < (long)a.c.size(); ++i) {
            if (a.c[i].empty() || b.c[t - i].empty()) continue;
            ZetaRing::add_to(acc, R.mul(a.c[i], b.c[t - i], max_weight), Num(1));
        }
        s.c[(size_t)t] = std::move(acc);
    };
    size_t work = 0;
    for (auto& x : a.c) work += x.size();
    for (auto& x : b.c) work += x.size();
    int nt = std::min<long>(std::max(1, get_threads()), len);
    if (nt <= 1 || work < 64) {
        for (long t = 0; t < len; ++t) coefficient(t);
        return s;
    }
    std::atomic<long> next{0};
    parallel_for(nt, [&](int) {
        for (;;) {
            long t = next.fetch_add(1);
            if (t >= len) break;
            coefficient(len - 1 - t);  // the largest coefficients first
        }
    });
    return s;
}

ZSeries strip(const ZSeries& a) {
    ZSeries s = a;
    size_t k = 0;
    while (k < s.c.size() && s.c[k].empty()) ++k;
    s.val += (long)k;
    s.c.erase(s.c.begin(), s.c.begin() + (long)k);
    return s;
}

ZSeries truncate(const ZSeries& a, long end) {
    if (end >= a.end()) return a;
    ZSeries s;
    if (end <= a.val) {
        s.val = end;
        return s;
    }
    s.val = a.val;
    s.c.assign(a.c.begin(), a.c.begin() + (end - a.val));
    return s;
}

ZSeries inv(ZetaRing& R, const ZSeries& a0, int max_weight) {
    ZSeries a = strip(a0);
    if (a.c.empty())
        throw Error("UnsupportedDomainError", "E_ETA_DEPTH",
                    "eta series: cannot invert a series with no nonzero coefficient below u^" + std::to_string(a.end()));
    // 1/c0: a number, or exact in the ring (algebraic numbers such as sqrt(3), symbols, MZVs)
    ZetaRing::Poly r0 = R.inverse(a.c[0]);
    ZSeries s;
    s.val = -a.val;
    size_t n = a.c.size();
    s.c.resize(n);
    s.c[0] = r0;
    for (size_t k = 1; k < n; ++k) {
        check_deadline();
        ZetaRing::Poly acc;
        for (size_t j = 1; j <= k; ++j)
            if (!a.c[j].empty() && !s.c[k - j].empty()) ZetaRing::add_to(acc, R.mul(a.c[j], s.c[k - j], max_weight), Num(1));
        s.c[k] = R.mul(acc, r0, max_weight);
        for (auto& [m, v] : s.c[k]) v = -v;
    }
    return s;
}

ZSeries pow(ZetaRing& R, const ZSeries& a, long n, int max_weight) {
    if (n < 0) return pow(R, inv(R, a, max_weight), -n, max_weight);
    if (n == 0) return constant(num_poly(Num(1)), std::max(0L, (long)a.c.size() - 1));
    ZSeries result, base = a;
    bool have = false;
    while (n) {
        if (n & 1) {
            result = have ? mul(R, result, base, max_weight) : base;
            have = true;
        }
        n >>= 1;
        if (n) base = mul(R, base, base, max_weight);
    }
    return result;
}

ZSeries log(ZetaRing& R, const ZSeries& a0, int max_weight) {
    ZSeries a = strip(a0);
    if (a.c.empty() || a.val != 0)
        throw UnsupportedDomainError("eta series: log needs a series with a nonzero value at u = 0 (valuation " +
                                     std::to_string(a.c.empty() ? a.end() : a.val) + ")");
    Num c0;
    bool num0 = ZetaRing::numeric(a.c[0], &c0);
    ZetaRing::Poly r0 = R.inverse(a.c[0]);  // b = a / c0 has constant term 1
    size_t n = a.c.size();
    std::vector<ZetaRing::Poly> b(n);
    for (size_t k = 0; k < n; ++k) b[k] = R.mul(a.c[k], r0);
    ZSeries s;
    s.val = 0;
    s.c.resize(n);
    if (!num0 || !c0.is_one()) {  // log c0 (weight 1 for a number, no MZV weight otherwise)
        Expr lc = call(R.ctx()->builtin(Builtin::Log), {num0 ? number(R.ctx(), c0) : R.to_expr(a.c[0])}, R.ctx());
        s.c[0] = ZetaRing::Poly{{ZetaRing::Mono{R.expr_atom(lc, num0 ? 1 : kUnknownWeight)}, Num(1)}};
    }
    // k b_k = sum_{j=1..k} j l_j b_(k-j):  l_k = b_k - (1/k) sum_{j=1..k-1} j l_j b_(k-j)
    for (size_t k = 1; k < n; ++k) {
        check_deadline();
        ZetaRing::Poly acc;
        for (size_t j = 1; j < k; ++j)
            if (!s.c[j].empty() && !b[k - j].empty()) ZetaRing::add_to(acc, R.mul(s.c[j], b[k - j], max_weight), Num((long)j));
        s.c[k] = R.weight_filter(b[k], max_weight);
        ZetaRing::add_to(s.c[k], acc, Num(-1) / Num((long)k));
    }
    return s;
}

ZSeries exp(ZetaRing& R, const ZSeries& a0, int max_weight) {
    ZSeries a = strip(a0);
    long e = a.end();
    if (!a.c.empty() && a.val < 0) throw UnsupportedDomainError("eta series: exp of a series with a pole at u = 0");
    if (e <= 0) return constant(num_poly(Num(1)), e - 1);
    std::vector<ZetaRing::Poly> c((size_t)e);
    for (long k = 0; k < e; ++k) c[(size_t)k] = a.at(k);
    ZSeries s;
    s.val = 0;
    s.c.resize((size_t)e);
    Num v0;
    bool num0 = ZetaRing::numeric(c[0], &v0);
    if (num0 && v0.is_zero()) s.c[0] = num_poly(Num(1));
    else {  // exp c0 as an atom
        Expr ec = call(R.ctx()->builtin(Builtin::Exp), {num0 ? number(R.ctx(), v0) : R.to_expr(c[0])}, R.ctx());
        s.c[0] = ZetaRing::Poly{{ZetaRing::Mono{R.expr_atom(ec, num0 ? 0 : kUnknownWeight)}, Num(1)}};
    }
    // k e_k = sum_{j=1..k} j a_j e_(k-j)
    for (long k = 1; k < e; ++k) {
        check_deadline();
        ZetaRing::Poly acc;
        for (long j = 1; j <= k; ++j)
            if (!c[(size_t)j].empty() && !s.c[(size_t)(k - j)].empty())
                ZetaRing::add_to(acc, R.mul(c[(size_t)j], s.c[(size_t)(k - j)], max_weight), Num(j));
        ZetaRing::add_to(s.c[(size_t)k], acc, Num(1) / Num(k));
    }
    return s;
}

ZSeries weight_filter(const ZetaRing& R, const ZSeries& a, int max_weight) {
    if (max_weight < 0) return a;
    ZSeries s;
    s.val = a.val;
    for (auto& x : a.c) s.c.push_back(R.weight_filter(x, max_weight));
    return s;
}

ZSeries reduce(ZetaRing& R, const ZSeries& a) {
    ZSeries s;
    s.val = a.val;
    for (auto& x : a.c) s.c.push_back(R.reduce(x));
    return s;
}

std::vector<ZSeries> zhukovsky(const ZetaRing& R, const std::vector<ZSeries>& f, long kmax, int max_weight) {
    if (kmax >= (long)f.size())
        throw UnsupportedDomainError("zhukovsky: [h^" + std::to_string(kmax) + "] needs the series f_0 .. f_" +
                                     std::to_string(kmax));
    std::vector<ZSeries> out;
    for (long k = 0; k <= kmax; ++k) {
        long v = kInf, e = kInf;
        for (long l = 0; l <= k; ++l) {
            const ZSeries& g = f[(size_t)(k - l)];
            v = std::min(v, g.val - 2 * l);
            e = std::min(e, g.end() - 2 * l);
        }
        ZSeries s;
        s.val = std::min(v, e);
        for (long m = s.val; m < e; ++m) {
            ZetaRing::Poly acc;
            for (long l = 0; l <= k; ++l) {
                const ZetaRing::Poly& c = f[(size_t)(k - l)].at(m + 2 * l);
                if (!c.empty()) ZetaRing::add_to(acc, R.weight_filter(c, max_weight), gen_binomial(m + 2 * l, l));
            }
            s.c.push_back(std::move(acc));
        }
        out.push_back(std::move(s));
    }
    return out;
}

}  // namespace zseries

// ---------------------------------------------------------------- eta at u = 0

long eta_valuation(const EtaWord& w, long m) {
    if (m >= 1) return 0;
    long k = (long)w.size(), best = 0;
    for (long j = 1; j <= k; ++j)
        if (k - j <= -m) best = std::max(best, (long)eta_index(w[(size_t)j - 1]));
    return -best;
}

namespace {

using EtaCache = ZetaRing::EtaCaches;

// η_W(i m), m >= 1, as a ring element (twists: W = letters, negative = alternating slot).
ZetaRing::Poly lattice_value(ZetaRing& R, EtaCache& C, const EtaWord& W, long m) {
    if (W.empty()) return num_poly(Num(1));
    auto key = std::make_pair(W, m);
    auto it = C.lattice.find(key);
    if (it != C.lattice.end()) return it->second;
    ZetaRing::Poly r;
    if (m == 1 && W[0] == 1) {
        // regularised: a polynomial in η_1(i) = -i γ_E with convergent coefficients
        auto parts = eta_regularize(W);
        ZetaRing::Poly e1{{ZetaRing::Mono{R.gamma_atom()}, -Num::imaginary_unit()}}, ek = num_poly(Num(1));
        for (size_t k = 0; k < parts.size(); ++k) {
            for (auto& [y, v] : parts[k]) ZetaRing::add_to(r, R.mul(ek, lattice_value(R, C, y, 1)), v);
            ek = R.mul(ek, e1);
        }
    } else if (m == 1) {
        r = ZetaRing::Poly{{ZetaRing::Mono{R.zeta_atom(W)}, i_power(-eta_weight(W)) * Num(eta_twist(W))}};
    } else {
        // η_W(x + i) = Z_W η_W(x) - z_k x^-|s_k| η_W'(x + i),  x = i (m - 1)
        Num x = Num::imaginary_unit() * Num(m - 1);
        EtaWord pre(W.begin(), W.end() - 1);
        Num c = x.pow_si(-eta_index(W.back()));
        if (W.back() > 0) c = -c;
        ZetaRing::add_to(r, lattice_value(R, C, W, m - 1), Num(eta_twist(W)));
        ZetaRing::add_to(r, lattice_value(R, C, pre, m), c);
    }
    C.lattice.emplace(key, r);
    return r;
}

ZSeries eta_series_impl(ZetaRing& R, EtaCache& C, const EtaWord& W, long m, long order, int maxw) {
    if (W.empty()) return zseries::constant(num_poly(Num(1)), order);
    auto key = std::make_tuple(W, m, maxw);
    auto it = C.series.find(key);
    if (it != C.series.end() && it->second.end() > order) return zseries::truncate(it->second, order + 1);
    ZSeries s;
    if (m >= 1) {
        long weight = eta_weight(W);
        long n_eff = order;
        if (maxw >= 0 && m == 1) n_eff = std::min(order, (long)maxw - weight);  // [u^n] has weight |W| + n
        s.val = 0;
        if (order < 0) s.val = order + 1;
        else s.c.assign((size_t)order + 1, {});
        // (1/n!) d^n η_W = (-1)^n sum over compositions n = n1 + ... + nk of prod_j C(s_j + n_j - 1, n_j) η_{W + n}
        EtaWord cur = W;
        size_t k = W.size();
        for (long n = 0; n <= n_eff; ++n) {
            check_deadline();
            ZetaRing::Poly acc;
            std::function<void(size_t, long, Num)> rec = [&](size_t j, long left, Num c) {
                if (j + 1 == k) {
                    cur[j] = letter_with(W[j], left);
                    c = c * gen_binomial(eta_index(W[j]) + left - 1, left);
                    ZetaRing::add_to(acc, lattice_value(R, C, cur, m), c);
                    return;
                }
                for (long t = 0; t <= left; ++t) {
                    cur[j] = letter_with(W[j], t);
                    rec(j + 1, left - t, c * gen_binomial(eta_index(W[j]) + t - 1, t));
                }
            };
            rec(0, n, n % 2 ? Num(-1) : Num(1));
            s.c[(size_t)n] = R.weight_filter(acc, maxw);
        }
    } else {
        // η_W(x) = Z_W [η_W(x + i) + z_k x^-s η_W'(x + i)],  x = u + i m
        long sk = eta_index(W.back());
        Num zk(W.back() < 0 ? -1 : 1), ZW(eta_twist(W));
        EtaWord pre(W.begin(), W.end() - 1);
        ZSeries A = eta_series_impl(R, C, W, m + 1, order, maxw), PB;
        if (m == 0) {
            PB = eta_series_impl(R, C, pre, 1, order + sk, maxw);
            PB.val -= sk;
        } else {
            // x^-s = (i m)^-s (1 + u/(i m))^-s, through u^(order - v(B)) since B may have a pole
            ZSeries B = eta_series_impl(R, C, pre, m + 1, order - std::min(0L, eta_valuation(pre, m + 1)), maxw), P;
            long porder = order - std::min(0L, eta_valuation(pre, m + 1));
            P.val = 0;
            Num im = Num::imaginary_unit() * Num(m);
            for (long n = 0; n <= porder; ++n) P.c.push_back(num_poly(gen_binomial(-sk, n) * im.pow_si(-sk - n)));
            if (porder < 0) P.val = porder + 1;
            PB = zseries::mul(R, P, B, maxw);
        }
        s = zseries::add(A, PB, zk);
        for (auto& x : s.c) {
            ZetaRing::Poly y;
            ZetaRing::add_to(y, x, ZW);
            x = std::move(y);
        }
        s = zseries::truncate(s, order + 1);
    }
    C.series[key] = s;
    return s;
}

}  // namespace

ZSeries eta_series(ZetaRing& R, const EtaWord& w, long m, long order, int max_weight) {
    zeta_stats_count("eta_series_requests");
    return eta_series_impl(R, R.eta_caches(), w, m, order, max_weight);
}

ZSeries eta_series_reduced(ZetaRing& R, const EtaWord& w, long m, long order, int max_weight) {
    zeta_stats_count("eta_series_requests");
    auto& C = R.eta_caches();
    auto key = std::make_tuple(w, m, max_weight);
    auto it = C.reduced.find(key);
    if (it != C.reduced.end() && it->second.end() > order) return zseries::truncate(it->second, order + 1);
    ZSeries s = zseries::reduce(R, eta_series_impl(R, C, w, m, order, max_weight));
    C.reduced[key] = s;
    return s;
}

// ---------------------------------------------------------------- expressions: plan and Laurent expansion

namespace {

struct Laurent {
    Laurent(ZetaRing& r, Expr var, int max_weight, bool reduce_atoms)
        : R(r), u(std::move(var)), maxw(max_weight), reduce(reduce_atoms) {}
    ZetaRing& R;
    Expr u;
    int maxw;
    bool reduce;
    std::map<std::pair<EtaWord, long>, long> requests;  // (word, m) -> highest order
    bool exact = true;
    ExprMap<bool> dep_memo, eta_memo;
    ExprMap<long> v_memo;
    ExprMap<ZSeries> s_memo;

    bool depends(const Expr& e) {
        auto it = dep_memo.find(e);
        if (it != dep_memo.end()) return it->second;
        bool d = e == u;
        if (!d)
            for (const Expr& k : children(e))
                if (depends(k)) { d = true; break; }
        dep_memo.emplace(e, d);
        return d;
    }
    bool has_eta(const Expr& e) {
        auto it = eta_memo.find(e);
        if (it != eta_memo.end()) return it->second;
        bool d = e.kind() == Kind::Call && as<CallNode>(e).head->special == Special::Eta;
        if (!d)
            for (const Expr& k : children(e))
                if (has_eta(k)) { d = true; break; }
        eta_memo.emplace(e, d);
        return d;
    }
    static bool is_eta(const Expr& e) {
        return e.kind() == Kind::Call && as<CallNode>(e).head->special == Special::Eta;
    }
    static bool is_call(const Expr& e, Builtin b) {
        return e.kind() == Kind::Call && as<CallNode>(e).head->builtin == b && as<CallNode>(e).args.size() == 1;
    }
    static bool is_exp_pow(const Expr& e) {
        return e.kind() == Kind::Pow && as<PowNode>(e).base.kind() == Kind::Constant &&
               as<ConstantNode>(as<PowNode>(e).base).id == ConstantId::E;
    }
    // eta(u + i m, w...): (w, m); throws unless the argument is u plus an integer multiple of i.
    std::pair<EtaWord, long> eta_parts(const Expr& e) {
        auto& c = as<CallNode>(e);
        Expr d = sub(c.args[0], u);
        if (d.kind() == Kind::Number) {
            const Num& n = num_of(d);
            if (fmpq_is_zero(n.re()) && fmpz_is_one(fmpq_denref(n.im())) && fmpz_fits_si(fmpq_numref(n.im())))
                return {eta_indices(e, 1), fmpz_get_si(fmpq_numref(n.im()))};
        }
        throw UnsupportedDomainError("eta series: the argument of " + print_text(e, "surface") +
                                     " must be u + i m with an integer m (expansions are taken at u = 0)");
    }
    static long sum_v(long a, long b) { return (a >= kInf || b >= kInf) ? kInf : a + b; }

    long vlow(const Expr& e) {  // a lower bound of the valuation at u = 0 (kInf for 0)
        auto it = v_memo.find(e);
        if (it != v_memo.end()) return it->second;
        long v = 0;
        if (!depends(e)) v = is_zero(e) ? kInf : 0;
        else if (e == u) v = 1;
        else if (is_eta(e)) { auto [w, m] = eta_parts(e); v = eta_valuation(w, m); }
        else if (e.kind() == Kind::Add) {
            auto& a = as<AddNode>(e);
            v = a.constant.is_zero() ? kInf : 0;
            for (auto& t : a.terms) v = std::min(v, vlow(t));
        } else if (e.kind() == Kind::Mul) {
            for (auto& f : as<MulNode>(e).factors) v = sum_v(v, vlow(f));
        } else if (e.kind() == Kind::Pow && !is_exp_pow(e)) {
            auto& p = as<PowNode>(e);
            long n = int_exponent(p.exp, e);
            if (n >= 0) v = n == 0 ? 0 : (vlow(p.base) >= kInf ? kInf : n * vlow(p.base));
            else v = n * vexact(p.base);
        } else {
            v = 0;  // exp, log and anything regular
        }
        v_memo.emplace(e, v);
        return v;
    }
    long int_exponent(const Expr& x, const Expr& whole) {
        if (is_integer_number(x) && num_of(x).fits_si()) return num_of(x).get_si();
        throw UnsupportedDomainError("eta series: " + print_text(whole, "surface") +
                                     " has a non-integer power of an expression in u");
    }
    // The exact valuation (needed under negative powers): computed from the series itself.
    long vexact(const Expr& b) {
        long lo = vlow(b);
        if (lo >= kInf) throw DivisionByZeroError("eta series: division by zero");
        if (!depends(b)) return 0;
        if (requests_only && has_eta(b)) {  // planning computes no eta series: structure where it is exact
            if (is_eta(b)) return lo;
            if (b.kind() == Kind::Mul) {
                long v = 0;
                for (auto& f : as<MulNode>(b).factors) v += vexact(f);
                return v;
            }
            if (b.kind() == Kind::Pow && !is_exp_pow(b)) return int_exponent(as<PowNode>(b).exp, b) * vexact(as<PowNode>(b).base);
            exact = false;  // a sum (or log) containing eta: the lower bound is used
            return lo;
        }
        for (long extra = 4; extra <= 256; extra *= 2) {
            ZSeries s = zseries::strip(series(b, lo + extra));
            if (!s.c.empty()) return s.val;
        }
        throw Error("UnsupportedDomainError", "E_ETA_DEPTH",
                    "eta series: no nonzero coefficient found in " + print_text(b, "surface") + " (is it zero?)");
    }

    bool requests_only = false;

    // Every function of u must be eta, exp or log, and every power of an expression in u an integer power.
    void validate(const Expr& e) {
        for (const Expr& n : postorder(e)) {
            if (!depends(n)) continue;
            if (n.kind() == Kind::Call && !is_eta(n) && !is_call(n, Builtin::Exp) && !is_call(n, Builtin::Log))
                throw UnsupportedDomainError("eta series: unsupported function of u: " + print_text(n, "surface") +
                                             " (expressions are built from rational functions of u, eta, exp and log)");
            if (n.kind() == Kind::Pow && !is_exp_pow(n) && depends(as<PowNode>(n).base)) int_exponent(as<PowNode>(n).exp, n);
            if (is_eta(n)) eta_parts(n);
        }
    }

    void plan(const Expr& e, long N) {
        if (!depends(e) || !has_eta(e)) return;
        if (is_eta(e)) {
            auto [w, m] = eta_parts(e);
            if (N < eta_valuation(w, m)) return;
            auto key = std::make_pair(w, m);
            auto it = requests.find(key);
            if (it == requests.end()) requests.emplace(key, N);
            else it->second = std::max(it->second, N);
            return;
        }
        switch (e.kind()) {
        case Kind::Add:
            for (auto& t : as<AddNode>(e).terms) plan(t, N);
            return;
        case Kind::Mul: {
            auto& m = as<MulNode>(e);
            std::vector<long> v;
            long V = 0;
            for (auto& f : m.factors) {
                v.push_back(vlow(f));
                V = sum_v(V, v.back());
            }
            if (V >= kInf) return;
            for (size_t i = 0; i < m.factors.size(); ++i) plan(m.factors[i], N - (V - v[i]));
            return;
        }
        case Kind::Pow: {
            auto& p = as<PowNode>(e);
            if (is_exp_pow(e)) { plan(p.exp, N); return; }
            long n = int_exponent(p.exp, e);
            long vb = n >= 0 ? vlow(p.base) : vexact(p.base);
            if (n == 0 || vb >= kInf) return;
            plan(p.base, N - (n - 1) * vb);
            return;
        }
        case Kind::Call:
            if (is_call(e, Builtin::Exp) || is_call(e, Builtin::Log)) { plan(as<CallNode>(e).args[0], N); return; }
            [[fallthrough]];
        default:
            throw UnsupportedDomainError("eta series: unsupported function of u: " + print_text(e, "surface"));
        }
    }

    ZSeries series(const Expr& e, long N) {
        check_deadline();
        auto it = s_memo.find(e);
        if (it != s_memo.end() && it->second.end() > N) return zseries::truncate(it->second, N + 1);
        ZSeries s = compute(e, N);
        s = zseries::truncate(s, N + 1);
        if (s.end() <= N && s.end() < kInf / 2)
            throw Error("InternalError", "E_INTERNAL", "eta series: the depth plan fell short at " + print_text(e, "surface"));
        s_memo[e] = s;
        return s;
    }

    ZetaRing::Poly coefficient_poly(const Expr& e) {
        ZetaRing::Poly p = R.from_expr(e);
        if (reduce) p = R.reduce(p);
        return R.weight_filter(p, maxw);
    }

    ZSeries compute(const Expr& e, long N) {
        if (!depends(e)) return zseries::constant(coefficient_poly(e), N);
        if (e == u) return zseries::monomial(Num(1), 1, N);
        if (is_eta(e)) {
            auto [w, m] = eta_parts(e);
            return reduce ? eta_series_reduced(R, w, m, N, maxw) : eta_series(R, w, m, N, maxw);
        }
        switch (e.kind()) {
        case Kind::Add: {
            auto& a = as<AddNode>(e);
            ZSeries s = zseries::constant(coefficient_poly(number(R.ctx(), a.constant)), N);
            for (size_t i = 0; i < a.terms.size(); ++i) s = zseries::add(s, series(a.terms[i], N), a.coeffs[i]);
            return s;
        }
        case Kind::Mul: {
            auto& m = as<MulNode>(e);
            std::vector<long> v;
            long V = 0;
            for (auto& f : m.factors) {
                v.push_back(vlow(f));
                V = sum_v(V, v.back());
            }
            if (V >= kInf || m.coeff.is_zero()) return zseries::constant({}, N);
            // u-free factors first (as one coefficient), then the series factors
            // the partial product of the factors taken so far is needed through N - (valuations still to come)
            ZSeries s = zseries::constant(num_poly(m.coeff), N - V);
            std::vector<size_t> order;
            for (size_t i = 0; i < m.factors.size(); ++i) order.push_back(i);
            std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return depends(m.factors[a]) < depends(m.factors[b]); });
            long rest = V;
            for (size_t i : order) {
                rest -= v[i];
                s = zseries::truncate(zseries::mul(R, s, series(m.factors[i], N - (V - v[i])), maxw), N - rest + 1);
            }
            return s;
        }
        case Kind::Pow: {
            auto& p = as<PowNode>(e);
            if (is_exp_pow(e)) return zseries::exp(R, series(p.exp, N), maxw);
            long n = int_exponent(p.exp, e);
            if (n == 0) return zseries::constant(num_poly(Num(1)), N);
            long vb = n > 0 ? vlow(p.base) : vexact(p.base);
            if (vb >= kInf) return zseries::constant({}, N);
            ZSeries b = series(p.base, N - (n - 1) * vb);
            return zseries::pow(R, b, n, maxw);
        }
        case Kind::Call: {
            auto& c = as<CallNode>(e);
            if (is_call(e, Builtin::Exp)) {
                if (vlow(c.args[0]) < 0 && vexact(c.args[0]) < 0)
                    throw UnsupportedDomainError("eta series: exp of an expression with a pole at u = 0");
                return zseries::exp(R, series(c.args[0], N), maxw);
            }
            if (is_call(e, Builtin::Log)) {
                if (vexact(c.args[0]) != 0)
                    throw UnsupportedDomainError("eta series: log of an expression with a zero or pole at u = 0");
                return zseries::log(R, series(c.args[0], N), maxw);
            }
            break;
        }
        default:
            break;
        }
        throw UnsupportedDomainError("eta series: unsupported function of u: " + print_text(e, "surface"));
    }
};

}  // namespace

EtaPlan eta_depth_plan(const Expr& e, const Expr& u, long order, int max_weight) {
    ZetaRing R(e.ctx());
    Laurent L{R, u, max_weight, false};
    L.requests_only = true;
    L.validate(e);
    L.plan(e, order);
    EtaPlan out;
    out.exact = L.exact;
    for (auto& [key, N] : L.requests) {
        EtaPlanEntry en;
        en.word = key.first;
        en.shift = key.second;
        en.order = N;
        en.valuation = eta_valuation(en.word, en.shift);
        long w = eta_weight(en.word);
        if (max_weight >= 0 && en.shift == 1 && en.order > max_weight - w) {
            en.order = max_weight - w;
            en.weight_capped = true;
            if (en.order < en.valuation) continue;  // every coefficient is above the weight cap
        }
        en.weight = w + en.order;
        out.max_weight_needed = std::max(out.max_weight_needed, en.weight);
        out.entries.push_back(std::move(en));
    }
    return out;
}

ZSeries eta_laurent(ZetaRing& R, const Expr& e, const Expr& u, long order, int max_weight, bool reduce) {
    zeta_stats_count("eta_laurent_requests");
    Laurent L{R, u, max_weight, reduce};
    L.validate(e);
    ZSeries s = L.series(e, order);
    return zseries::weight_filter(R, s, max_weight);
}

Expr zeta_reduce_ring(const Expr& e, const std::string& even_basis) {
    bool any = false;
    for (const Expr& n : postorder(e)) {
        if (n.kind() != Kind::Call) continue;
        auto& c = as<CallNode>(n);
        if (c.head->special == Special::MZV && !c.head->is_derivative()) {
            for (size_t i = 0; i < c.args.size(); ++i)
                if (!is_integer_number(c.args[i]) || !num_of(c.args[i]).fits_si() || num_of(c.args[i]).get_si() < 1 ||
                    (i == 0 && num_of(c.args[i]).get_si() == 1))
                    return Expr();  // alternating, divergent or symbolic: the general path decides
            any = true;
        } else if (c.head->builtin == Builtin::Zeta) {
            any = true;
        }
    }
    if (!any) return Expr();
    ZetaRing R(e.ctx(), even_basis);
    ZetaRing::Poly p = R.from_expr(e);
    for (size_t a = 0; a < R.atom_count(); ++a)
        if (R.atom(a).weight == kUnknownWeight) return Expr();  // an MZV under a non-polynomial operation
    return R.to_expr(R.reduce(p));
}

double eta_series_check(ZetaRing& R, const ZSeries& s, const EtaWord& w, long m, long digits) {
    // c_k = (1/P) sum_j f(r ω^j) (r ω^j)^-k on r = 1/2; the nearest other singularity is at |u| >= 1, so the
    // aliasing error is about 2^-P relative to the coefficients: P = 3.33 digits + 2 (order + |val|) + 32.
    long lo = s.val, hi = s.end() - 1;
    if (hi < lo) return 0;
    slong prec = (slong)(digits * 3.33) + 64;
    long P = (long)(digits * 3.33) + 2 * (std::labs(lo) + std::labs(hi)) + 32;
    acb_ptr pts = _acb_vec_init(P), vals = _acb_vec_init(P);
    acb_t z, t, acc, ref, d, sh;
    acb_init(z); acb_init(t); acb_init(acc); acb_init(ref); acb_init(d); acb_init(sh);
    double worst = 0;
    try {
        acb_set_si(sh, 0);
        arb_set_si(acb_imagref(sh), m);
        for (long j = 0; j < P; ++j) {  // u_j = r exp(2 pi i j / P), evaluated at u_j + i m
            acb_set_si(t, 2 * j);
            acb_div_si(t, t, P, prec);
            acb_exp_pi_i(z, t, prec);
            acb_mul_2exp_si(z, z, -1);
            acb_set(pts + j, z);
            acb_add(vals + j, z, sh, prec);
        }
        acb_ptr args = _acb_vec_init(P);
        _acb_vec_set(args, vals, P);
        eta_acb_batch(vals, {w}, args, (size_t)P, prec);
        _acb_vec_clear(args, P);
        for (long k = lo; k <= hi; ++k) {
            check_deadline();
            acb_zero(acc);
            for (long j = 0; j < P; ++j) {
                acb_pow_si(t, pts + j, -k, prec);
                acb_addmul(acc, vals + j, t, prec);
            }
            acb_div_si(acc, acc, P, prec);
            evaluate_acb(ref, R.to_expr(s.at(k)), digits + 10);
            acb_sub(d, acc, ref, prec);
            double num = arf_get_d(arb_midref(acb_realref(d)), ARF_RND_NEAR), numi = arf_get_d(arb_midref(acb_imagref(d)), ARF_RND_NEAR);
            double den = std::max(1.0, std::hypot(arf_get_d(arb_midref(acb_realref(ref)), ARF_RND_NEAR),
                                                  arf_get_d(arb_midref(acb_imagref(ref)), ARF_RND_NEAR)));
            worst = std::max(worst, std::hypot(num, numi) / den);
        }
    } catch (...) {
        _acb_vec_clear(pts, P); _acb_vec_clear(vals, P);
        acb_clear(z); acb_clear(t); acb_clear(acc); acb_clear(ref); acb_clear(d); acb_clear(sh);
        throw;
    }
    _acb_vec_clear(pts, P); _acb_vec_clear(vals, P);
    acb_clear(z); acb_clear(t); acb_clear(acc); acb_clear(ref); acb_clear(d); acb_clear(sh);
    zeta_stats_count("self_checks");
    return worst;
}

double zeta_reduce_check(const std::vector<ZetaWord>& words, long digits) {
    Context* ctx = Context::default_context();
    double worst = 0;
    for (const ZetaWord& w : words) {
        Expr direct = mzv_expr(ctx, w);
        Expr reduced = zeta_reduce(direct, "pi");
        BallDoubles b = evaluate_arb_doubles(sub(direct, reduced), digits);
        BallDoubles v = evaluate_arb_doubles(direct, digits);
        worst = std::max(worst, std::hypot(b.real_d, b.imag_d) / std::max(1.0, std::hypot(v.real_d, v.imag_d)));
    }
    zeta_stats_count("self_checks");
    return worst;
}

}  // namespace wolfsymb
