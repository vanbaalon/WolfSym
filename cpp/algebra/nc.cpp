#include "algebra/nc.hpp"

#include <algorithm>
#include <deque>
#include <functional>
#include <exception>
#include <set>
#include <thread>

#include "core/threads.hpp"

#include "core/deadline.hpp"
#include "core/pool.hpp"
#include "algebra/quotient.hpp"
#include "poly/modular.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "poly/poly.hpp"

namespace wolfsymb {

namespace {

namespace F = facet;

using WordMap = std::map<Word, Coef, std::function<bool(const Word&, const Word&)>>;

Word concat(const Word& a, const Word& b) {
    Word r;
    r.reserve(a.size() + b.size());
    r.insert(r.end(), a.begin(), a.end());
    r.insert(r.end(), b.begin(), b.end());
    return r;
}

Word concat3(const Word& a, const Word& b, const Word& c) {
    Word r;
    r.reserve(a.size() + b.size() + c.size());
    r.insert(r.end(), a.begin(), a.end());
    r.insert(r.end(), b.begin(), b.end());
    r.insert(r.end(), c.begin(), c.end());
    return r;
}

// Replace delta(k) for integer k by 1 (k = 0) or 0.
Expr eval_delta(const Expr& e) {
    bool any = false;
    for (const Expr& n : postorder(e))
        if (n.kind() == Kind::Call && as<CallNode>(n).head->name == "delta") { any = true; break; }
    if (!any) return e;
    ExprMap<Expr> memo;
    for (const Expr& n : postorder(e)) {
        std::vector<Expr> kids = children(n);
        bool changed = false;
        for (auto& k : kids) {
            auto it = memo.find(k);
            if (it != memo.end() && it->second != k) { k = it->second; changed = true; }
        }
        Expr r = changed ? rebuild(n, kids) : n;
        if (r.kind() == Kind::Call) {
            auto& c = as<CallNode>(r);
            if (c.head->name == "delta" && c.args.size() == 1 && is_integer_number(c.args[0]))
                r = num_of(c.args[0]).is_zero() ? e.ctx()->one() : e.ctx()->zero();
        }
        memo.emplace(n, r);
    }
    return memo.at(e);
}

bool tree_mentions(const F::Ref& r, const std::function<bool(const F::Node&)>& pred) {
    if (pred(*r)) return true;
    for (const auto& a : r->args)
        if (tree_mentions(a, pred)) return true;
    return false;
}

}  // namespace

// ---------------------------------------------------------------- construction

NCAlgebra::NCAlgebra(Context* ctx, std::vector<Family> families, long characteristic)
    : ctx_(ctx), families_(std::move(families)), p_(characteristic) {
    static std::atomic<uint64_t> next_id{1};
    instance_id_ = next_id.fetch_add(1);
    if (p_ < 0 || p_ == 1) throw UnsupportedDomainError("algebra: characteristic must be 0 or a prime");
    for (size_t i = 0; i < families_.size(); ++i) {
        const auto& f = families_[i];
        if (!valid_identifier(f.name)) throw UnsupportedDomainError("algebra: invalid generator name '" + f.name + "'");
        if (f.name == "ncmul" || f.name == "comm" || f.name == "anticomm" || f.name == "delta")
            throw UnsupportedDomainError("algebra: '" + f.name + "' is reserved");
        if (f.nlabels < 0) throw UnsupportedDomainError("algebra: negative number of labels");
        if (!family_index_.emplace(f.name, (int)i).second)
            throw UnsupportedDomainError("algebra: repeated generator '" + f.name + "'");
    }
    ac_.push_back(ACNode{});
}

NCAlgebra::~NCAlgebra() {
    for (auto& c : chunks_) delete[] c.load();
}

int NCAlgebra::family_index(const std::string& name) const {
    auto it = family_index_.find(name);
    return it == family_index_.end() ? -1 : it->second;
}

uint32_t NCAlgebra::gen(int family, const std::vector<long>& labels) const {
    if (family < 0 || family >= (int)families_.size()) throw UnsupportedDomainError("algebra: unknown generator family");
    if ((int)labels.size() != families_[family].nlabels)
        throw UnsupportedDomainError("algebra: generator '" + families_[family].name + "' takes " +
                                     std::to_string(families_[family].nlabels) + " labels");
    std::lock_guard<std::mutex> lock(mu_);
    auto key = std::make_pair(family, labels);
    auto it = gen_index_.find(key);
    if (it != gen_index_.end()) return it->second;
    Expr atom;
    const auto& f = families_[family];
    if (f.nlabels == 0) {
        atom = symbol(ctx_, f.name);
    } else {
        std::vector<Expr> args;
        for (long l : labels) args.push_back(integer(ctx_, l));
        atom = call(ctx_->function(f.name, f.nlabels), args, ctx_);
    }
    uint32_t id = ngens_.load(std::memory_order_relaxed);
    if (id >= kChunk * kChunks) throw UnsupportedDomainError("algebra: too many generators");
    GenInfo* chunk = chunks_[id / kChunk].load(std::memory_order_relaxed);
    if (!chunk) {
        chunk = new GenInfo[kChunk];
        chunks_[id / kChunk].store(chunk, std::memory_order_release);
    }
    chunk[id % kChunk] = GenInfo{family, labels, atom};
    std::atomic_thread_fence(std::memory_order_release);
    ngens_.store(id + 1, std::memory_order_release);
    gen_index_.emplace(key, id);
    return id;
}

Expr NCAlgebra::atom(uint32_t g) const { return info(g).atom; }

int NCAlgebra::family_of(uint32_t g) const { return info(g).family; }

std::vector<long> NCAlgebra::labels_of(uint32_t g) const { return info(g).labels; }

int NCAlgebra::compare_gen(uint32_t a, uint32_t b) const {
    if (a == b) return 0;
    const GenInfo &x = info(a), &y = info(b);
    if (x.family != y.family) return x.family < y.family ? -1 : 1;
    if (x.labels != y.labels) return x.labels < y.labels ? -1 : 1;
    return 0;
}

int NCAlgebra::compare_words(const Word& a, const Word& b) const {
    if (a.size() != b.size()) return a.size() < b.size() ? -1 : 1;
    for (size_t i = 0; i < a.size(); ++i)
        if (a[i] != b[i]) return compare_gen(a[i], b[i]);
    return 0;
}

// ---------------------------------------------------------------- coefficients

Coef NCAlgebra::reduce_mod(const Num& n) const {
    if (!p_) return Coef(n);
    if (!n.is_real()) throw UnsupportedDomainError("algebra: Gaussian coefficients are not supported modulo p");
    fmpz_t num, den, p, r;
    fmpz_init(num);
    fmpz_init(den);
    fmpz_init(p);
    fmpz_init(r);
    fmpz_set(num, fmpq_numref(n.re()));
    fmpz_set(den, fmpq_denref(n.re()));
    fmpz_set_si(p, p_);
    if (fmpz_divisible(den, p)) {
        for (auto* x : {num, den, p, r}) fmpz_clear(x);
        throw DivisionByZeroError("algebra: denominator divisible by the characteristic");
    }
    fmpz_invmod(den, den, p);
    fmpz_mul(r, num, den);
    fmpz_mod(r, r, p);
    Num out(r);
    for (auto* x : {num, den, p, r}) fmpz_clear(x);
    return Coef(out);
}

Coef NCAlgebra::coef(const Expr& e) const {
    if (is_number(e)) return reduce_mod(num_of(e));
    if (p_) {
        // Rational functions over F_p in canonical form.
        Expr t = together_mod(e, (uint64_t)p_);
        if (is_number(t)) return reduce_mod(num_of(t));
        Coef c;
        c.expr = t;
        return c;
    }
    Expr t = coeff_ring_ ? coeff_ring_->reduce(e) : together(e);
    if (is_number(t)) return Coef(num_of(t));
    Coef c;
    c.expr = t;
    return c;
}

Expr NCAlgebra::coef_expr(const Coef& c) const { return c.symbolic() ? c.expr : number(ctx_, c.num); }

bool NCAlgebra::coef_zero(const Coef& c) const { return !c.symbolic() && c.num.is_zero(); }

Coef NCAlgebra::cadd(const Coef& a, const Coef& b) const {
    if (!a.symbolic() && !b.symbolic()) return p_ ? reduce_mod(a.num + b.num) : Coef(a.num + b.num);
    return coef(wolfsymb::add(coef_expr(a), coef_expr(b)));  // coef() normalises modulo p when p > 0
}

Coef NCAlgebra::cmul(const Coef& a, const Coef& b) const {
    if (!a.symbolic() && !b.symbolic()) return p_ ? reduce_mod(a.num * b.num) : Coef(a.num * b.num);
    if (!a.symbolic() && a.num.is_one()) return b;
    if (!b.symbolic() && b.num.is_one()) return a;
    if (coef_zero(a) || coef_zero(b)) return Coef(Num(0));
    return coef(wolfsymb::mul(coef_expr(a), coef_expr(b)));
}

Coef NCAlgebra::cneg(const Coef& a) const {
    if (!a.symbolic()) return p_ ? reduce_mod(-a.num) : Coef(-a.num);
    return coef(wolfsymb::neg(a.expr));
}

Coef NCAlgebra::cinv(const Coef& a) const {
    if (coef_zero(a)) throw DivisionByZeroError("algebra: division by a zero coefficient");
    if (!a.symbolic()) return p_ ? reduce_mod(Num(1) / a.num) : Coef(Num(1) / a.num);
    return coef(wolfsymb::pow(a.expr, ctx_->minus_one()));
}

bool NCAlgebra::central(const Coef& c) const {
    if (!c.symbolic() || ore_.empty()) return true;
    for (const auto& [f, o] : ore_)
        if (depends_on(c.expr, o.var) || ring_dependent(c.expr, o.var)) return false;
    return true;
}

// A coefficient-ring generator is an algebraic function of an Ore variable when a relation
// links it to the variable, directly or through other generators. Its shift or derivative is
// not an element of the ring, so such coefficients are refused instead of being treated as
// constants (generator-free reductions, e.g. xp + 1/xp -> u/g, shift normally).
void NCAlgebra::refresh_ring_dependents() {
    ring_dependents_.clear();
    if (!coeff_ring_) return;
    const auto& gens = coeff_ring_->generators();
    const auto& rels = coeff_ring_->relations();
    for (const auto& [f, o] : ore_) {
        if (ring_dependents_.count(o.var)) continue;
        std::vector<bool> dep(gens.size(), false);
        std::vector<bool> linked(rels.size(), false);
        for (size_t r = 0; r < rels.size(); ++r) linked[r] = depends_on(rels[r], o.var);
        for (bool grew = true; grew;) {
            grew = false;
            for (size_t r = 0; r < rels.size(); ++r) {
                if (!linked[r]) continue;
                for (size_t g = 0; g < gens.size(); ++g)
                    if (!dep[g] && depends_on(rels[r], gens[g])) dep[g] = grew = true;
            }
            for (size_t r = 0; r < rels.size(); ++r)
                for (size_t g = 0; g < gens.size() && !linked[r]; ++g)
                    if (dep[g] && depends_on(rels[r], gens[g])) linked[r] = grew = true;
        }
        std::vector<Expr> out;
        for (size_t g = 0; g < gens.size(); ++g)
            if (dep[g]) out.push_back(gens[g]);
        ring_dependents_.emplace(o.var, std::move(out));
    }
}

Expr NCAlgebra::ring_dependent(const Expr& e, const Expr& var) const {
    auto it = ring_dependents_.find(var);
    if (it == ring_dependents_.end()) return Expr();
    for (const Expr& g : it->second)
        if (depends_on(e, g)) return g;
    return Expr();
}

void NCAlgebra::check_ring_free(const Expr& e, const Expr& var) const {
    if (Expr g = ring_dependent(e, var))
        throw UnsupportedDomainError("algebra: the Ore operator in '" + print_text(var, "surface") + "' does not act on the coefficient-ring generator '" +
                                     print_text(g, "surface") + "', whose relations depend on '" + print_text(var, "surface") +
                                     "'; keep it to the left of the operator or write the coefficient without it");
}

Coef NCAlgebra::sigma(const Ore& o, const Coef& c) const {
    if (!c.symbolic() || !o.shift) return c;
    check_ring_free(c.expr, o.var);
    if (!depends_on(c.expr, o.var)) return c;
    return coef(substitute(c.expr, ExprMap<Expr>{{o.var, wolfsymb::add(o.var, o.shift)}}));
}

Coef NCAlgebra::delta(const Ore& o, const Coef& c) const {
    if (!o.derivation || !c.symbolic()) return Coef(Num(0));
    check_ring_free(c.expr, o.var);
    if (!depends_on(c.expr, o.var)) return Coef(Num(0));
    return coef(diff(c.expr, o.var, 1));
}

// ---------------------------------------------------------------- term maps

Terms NCAlgebra::combine(WordMap& m) const {
    Terms out;
    out.reserve(m.size());
    for (auto& [w, c] : m)
        if (!coef_zero(c)) out.emplace_back(w, std::move(c));
    return out;
}

Terms NCAlgebra::add(const Terms& a, const Terms& b) const {
    // Merge two sorted lists.
    Terms out;
    out.reserve(a.size() + b.size());
    size_t i = 0, j = 0;
    while (i < a.size() || j < b.size()) {
        int c = i == a.size() ? -1 : j == b.size() ? 1 : compare_words(a[i].first, b[j].first);
        if (c > 0) out.push_back(a[i++]);
        else if (c < 0) out.push_back(b[j++]);
        else {
            Coef s = cadd(a[i].second, b[j].second);
            if (!coef_zero(s)) out.emplace_back(a[i].first, std::move(s));
            ++i;
            ++j;
        }
    }
    return out;
}

Terms NCAlgebra::neg(const Terms& a) const {
    Terms out = a;
    for (auto& [w, c] : out) c = cneg(c);
    return out;
}

Terms NCAlgebra::scale(const Coef& c, const Terms& a) const {
    if (coef_zero(c)) return {};
    Terms out;
    for (const auto& [w, k] : a) {
        Coef v = cmul(c, k);
        if (!coef_zero(v)) out.emplace_back(w, std::move(v));
    }
    return out;
}

Terms NCAlgebra::commute(const Word& w, const Coef& c) const {
    if (central(c)) return Terms{{w, c}};
    // Words without derivations: the shifts commute, so apply their total
    // to each variable once (S^k f(u) = f(u + k*step) S^k).
    {
        bool pure = true;
        ExprMap<std::vector<Expr>> shifts;
        for (uint32_t x : w) {
            auto it = ore_.find(family_of(x));
            if (it == ore_.end()) continue;
            if (it->second.derivation) { pure = false; break; }
            if (it->second.shift) shifts[it->second.var].push_back(it->second.shift);
        }
        if (pure) {
            ExprMap<Expr> subs;
            for (auto& [v, ks] : shifts) {
                check_ring_free(c.expr, v);
                std::vector<Expr> parts{v};
                parts.insert(parts.end(), ks.begin(), ks.end());
                subs.emplace(v, wolfsymb::add(ctx_, parts));
            }
            if (subs.empty()) return Terms{{w, c}};
            return Terms{{w, coef(substitute(c.expr, subs))}};
        }
    }
    // Apply the letters of w to c from the right: x (d v) = sigma_x(d) (x v) + delta_x(d) v.
    std::vector<std::pair<Word, Coef>> cur{{Word{}, c}};
    for (size_t i = w.size(); i-- > 0;) {
        check_deadline();
        uint32_t x = w[i];
        auto it = ore_.find(family_of(x));
        std::vector<std::pair<Word, Coef>> next;
        for (auto& [v, d] : cur) {
            if (it == ore_.end() || central(d)) {
                Word xv{x};
                xv.insert(xv.end(), v.begin(), v.end());
                next.emplace_back(std::move(xv), d);
                continue;
            }
            Word xv{x};
            xv.insert(xv.end(), v.begin(), v.end());
            Coef s = sigma(it->second, d);
            if (!coef_zero(s)) next.emplace_back(std::move(xv), s);
            Coef dd = delta(it->second, d);
            if (!coef_zero(dd)) next.emplace_back(v, dd);
        }
        cur = std::move(next);
    }
    WordMap m([this](const Word& a, const Word& b) { return compare_words(a, b) > 0; });
    for (auto& [v, d] : cur) {
        auto [pos, inserted] = m.emplace(v, d);
        if (!inserted) pos->second = cadd(pos->second, d);
    }
    return combine(m);
}

Terms NCAlgebra::free_mul(const Terms& a, const Terms& b) const {
    WordMap m([this](const Word& x, const Word& y) { return compare_words(x, y) > 0; });
    for (const auto& [w1, c1] : a)
        for (const auto& [w2, c2] : b) {
            for (auto& [v, k] : commute(w1, c2)) {
                Word w = concat(v, w2);
                Coef c = cmul(c1, k);
                auto [pos, inserted] = m.emplace(std::move(w), c);
                if (!inserted) pos->second = cadd(pos->second, c);
            }
        }
    return combine(m);
}

// ---------------------------------------------------------------- rules

void NCAlgebra::rebuild_automaton() {
    ac_.assign(1, ACNode{});
    for (size_t r = 0; r < rules_.size(); ++r) {
        int s = 0;
        for (uint32_t x : rules_[r].lhs) {
            auto it = ac_[s].next.find(x);
            if (it == ac_[s].next.end()) {
                ac_.push_back(ACNode{});
                int n = (int)ac_.size() - 1;
                ac_[s].next.emplace(x, n);
                s = n;
            } else {
                s = it->second;
            }
        }
        ac_[s].out.push_back((int)r);
    }
    // Breadth-first failure links.
    std::deque<int> q;
    for (auto& [x, n] : ac_[0].next) {
        ac_[n].fail = 0;
        q.push_back(n);
    }
    while (!q.empty()) {
        int s = q.front();
        q.pop_front();
        for (auto& [x, n] : ac_[s].next) {
            int f = ac_[s].fail;
            while (f && !ac_[f].next.count(x)) f = ac_[f].fail;
            auto it = ac_[f].next.find(x);
            ac_[n].fail = (it != ac_[f].next.end() && it->second != n) ? it->second : 0;
            for (int o : ac_[ac_[n].fail].out) ac_[n].out.push_back(o);
            q.push_back(n);
        }
    }
}

void NCAlgebra::add_relation(const Terms& rel) {
    Terms r = reduce(rel);
    if (r.empty()) return;
    const Word lhs = r[0].first;
    Coef inv = cinv(r[0].second);
    Terms rhs;
    for (size_t i = 1; i < r.size(); ++i) rhs.emplace_back(r[i].first, cneg(cmul(inv, r[i].second)));
    if (lhs.empty()) throw UnsupportedDomainError("algebra: the relations imply 1 = 0");
    rules_.push_back(WordRule{lhs, std::move(rhs)});
    rebuild_automaton();
    std::unique_lock<std::shared_mutex> lock(cache_mu_);
    exchange_cache_.clear();
    cache_generation_.fetch_add(1, std::memory_order_acq_rel);
}

std::vector<NCAlgebra::ExchangeView> NCAlgebra::exchange_templates() const {
    std::vector<ExchangeView> out;
    for (const auto& [key, list] : exchanges_)
        for (const Exchange& ex : list) {
            ExchangeView v{key.first, key.second, ex.vx, ex.vy, ex.lambda, {}};
            for (const TTerm& t : ex.rest) {
                std::vector<std::pair<int, std::vector<Expr>>> word;
                for (const TLetter& l : t.word) word.push_back({l.family, l.labels});
                v.rest.push_back({t.coeff, std::move(word)});
            }
            out.push_back(std::move(v));
        }
    return out;
}

void NCAlgebra::add_exchange(int fx, std::vector<Expr> vx, int fy, std::vector<Expr> vy, Expr lambda, TElem rest) {
    if (is_zero(lambda)) throw UnsupportedDomainError("algebra: exchange coefficient must be nonzero");
    exchanges_[{fx, fy}].push_back(Exchange{vx, vy, lambda, rest});
    if (fx != fy) {
        // Y X = lambda^-1 X Y - lambda^-1 rest.
        Expr inv = wolfsymb::pow(lambda, ctx_->minus_one());
        TElem r2;
        for (const TTerm& t : rest) r2.push_back(TTerm{wolfsymb::neg(wolfsymb::mul(inv, t.coeff)), t.word});
        exchanges_[{fy, fx}].push_back(Exchange{vy, vx, inv, r2});
    }
    std::unique_lock<std::shared_mutex> lock(cache_mu_);
    exchange_cache_.clear();
    cache_generation_.fetch_add(1, std::memory_order_acq_rel);
}

void NCAlgebra::set_ore(int family, Expr var, Expr shift, bool derivation) {
    if (family < 0 || family >= (int)families_.size()) throw UnsupportedDomainError("algebra: unknown generator");
    if (var.kind() != Kind::Symbol) throw UnsupportedDomainError("algebra: the Ore variable must be a symbol");
    if (p_) throw UnsupportedDomainError("algebra: Ore generators need characteristic 0");
    if (derivation && shift && !is_zero(shift))
        throw UnsupportedDomainError("algebra: d/dvar is not a derivation twisted by a shift of the same variable");
    ore_[family] = Ore{var, shift, derivation};
    refresh_ring_dependents();
}

void NCAlgebra::set_coefficient_ring(std::shared_ptr<const QuotientRing> ring) {
    if (p_) throw UnsupportedDomainError("algebra: quotient-ring coefficients need characteristic 0");
    coeff_ring_ = std::move(ring);
    refresh_ring_dependents();
}

Terms NCAlgebra::instantiate(const TElem& t, const ExprMap<Expr>& binding) const {
    WordMap m([this](const Word& a, const Word& b) { return compare_words(a, b) > 0; });
    for (const TTerm& term : t) {
        Expr c = binding.empty() ? term.coeff : substitute(term.coeff, binding);
        c = eval_delta(c);
        Coef k = coef(c);
        if (coef_zero(k)) continue;
        Word w;
        for (const TLetter& l : term.word) {
            std::vector<long> labels;
            for (const Expr& e : l.labels) {
                Expr v = binding.empty() ? e : substitute(e, binding);
                if (!is_integer_number(v) || !num_of(v).fits_si())
                    throw UnsupportedDomainError("algebra: generator labels must evaluate to integers");
                labels.push_back(num_of(v).get_si());
            }
            w.push_back(gen(l.family, labels));
        }
        auto [pos, inserted] = m.emplace(std::move(w), k);
        if (!inserted) pos->second = cadd(pos->second, k);
    }
    return combine(m);
}

const Terms* NCAlgebra::exchange_rhs(uint32_t x, uint32_t y) const {
    int c = compare_gen(x, y);
    if (c < 0) return nullptr;
    uint64_t key = ((uint64_t)x << 32) | y;
    // Per-thread cache in front of the shared one: no lock on the hot path.
    struct Local {
        uint64_t owner = 0;
        uint64_t generation = 0;
        std::unordered_map<uint64_t, const Terms*> map;
    };
    thread_local Local local;
    uint64_t gen_now = cache_generation_.load(std::memory_order_acquire);
    if (local.owner != instance_id_ || local.generation != gen_now) {
        local.owner = instance_id_;
        local.generation = gen_now;
        local.map.clear();
    }
    if (auto lit = local.map.find(key); lit != local.map.end()) return lit->second;
    {
        std::shared_lock<std::shared_mutex> lock(cache_mu_);
        auto it = exchange_cache_.find(key);
        if (it != exchange_cache_.end()) {
            const Terms* r = it->second ? &*it->second : nullptr;
            local.map.emplace(key, r);
            return r;
        }
    }
    std::optional<Terms> result;
    int fx = family_of(x), fy = family_of(y);
    auto it = exchanges_.find({fx, fy});
    for (size_t cand = 0; it != exchanges_.end() && cand < it->second.size() && !result; ++cand) {
        const Exchange& ex = it->second[cand];
        ExprMap<Expr> binding;
        bool ok = true;
        auto bind = [&](const std::vector<Expr>& pat, const std::vector<long>& labels) {
            for (size_t i = 0; i < pat.size() && ok; ++i) {
                Expr v = integer(ctx_, labels[i]);
                if (pat[i].kind() == Kind::Symbol) {
                    auto [pos, inserted] = binding.emplace(pat[i], v);
                    if (!inserted && pos->second != v) ok = false;
                } else if (pat[i] != v) {
                    ok = false;
                }
            }
        };
        bind(ex.vx, labels_of(x));
        bind(ex.vy, labels_of(y));
        if (ok) {
            Coef lam = coef(eval_delta(binding.empty() ? ex.lambda : substitute(ex.lambda, binding)));
            Terms rest = instantiate(ex.rest, binding);
            Word xy{x, y};
            if (c > 0) {
                // X Y -> lambda Y X + rest.
                Terms r = add(Terms{{Word{y, x}, lam}}, rest);
                for (const auto& [w, k] : r)
                    if (compare_words(w, xy) >= 0)
                        throw UnsupportedDomainError("algebra: exchange relation does not decrease the word order");
                result = std::move(r);
            } else {
                // X X = lambda X X + rest: X X -> rest / (1 - lambda) unless lambda = 1.
                Coef one_minus = cadd(Coef(Num(1)), cneg(lam));
                if (!coef_zero(one_minus)) {
                    Terms r = scale(cinv(one_minus), rest);
                    for (const auto& [w, k] : r)
                        if (compare_words(w, xy) >= 0)
                            throw UnsupportedDomainError("algebra: exchange relation does not decrease the word order");
                    result = std::move(r);
                } else if (!rest.empty()) {
                    throw UnsupportedDomainError("algebra: inconsistent exchange relation for equal generators");
                }
            }
        }
    }
    std::unique_lock<std::shared_mutex> lock(cache_mu_);
    auto [pos, inserted] = exchange_cache_.emplace(key, std::move(result));
    const Terms* r = pos->second ? &*pos->second : nullptr;
    local.map.emplace(key, r);
    return r;
}

std::optional<NCAlgebra::Match> NCAlgebra::find_match(const Word& w) const {
    std::optional<Match> best;
    if (!rules_.empty()) {
        int s = 0;
        for (size_t i = 0; i < w.size(); ++i) {
            while (s && !ac_[s].next.count(w[i])) s = ac_[s].fail;
            auto it = ac_[s].next.find(w[i]);
            s = it == ac_[s].next.end() ? 0 : it->second;
            for (int r : ac_[s].out) {
                size_t len = rules_[r].lhs.size(), start = i + 1 - len;
                if (!best || start < best->pos) best = Match{start, len, &rules_[r].rhs};
            }
        }
    }
    if (!exchanges_.empty()) {
        size_t limit = best ? best->pos : w.size();
        for (size_t i = 0; i + 1 < w.size() && i < limit; ++i) {
            if (const Terms* r = exchange_rhs(w[i], w[i + 1])) {
                best = Match{i, 2, r};
                break;
            }
        }
    }
    return best;
}

std::vector<NCAlgebra::Match> NCAlgebra::all_matches(const Word& w) const {
    std::vector<Match> out;
    if (!rules_.empty()) {
        int s = 0;
        for (size_t i = 0; i < w.size(); ++i) {
            while (s && !ac_[s].next.count(w[i])) s = ac_[s].fail;
            auto it = ac_[s].next.find(w[i]);
            s = it == ac_[s].next.end() ? 0 : it->second;
            for (int r : ac_[s].out) {
                size_t len = rules_[r].lhs.size();
                out.push_back(Match{i + 1 - len, len, &rules_[r].rhs});
            }
        }
    }
    for (size_t i = 0; i + 1 < w.size(); ++i)
        if (const Terms* r = exchange_rhs(w[i], w[i + 1])) out.push_back(Match{i, 2, r});
    return out;
}

Terms NCAlgebra::rewrite(const Word& w, const Coef& c, const Match& m) const {
    Word prefix(w.begin(), w.begin() + m.pos), suffix(w.begin() + m.pos + m.len, w.end());
    Terms out;
    for (const auto& [rw, rc] : *m.rhs) {
        if (central(rc)) {
            out.emplace_back(concat3(prefix, rw, suffix), cmul(c, rc));
            continue;
        }
        for (auto& [pre, k] : commute(prefix, rc)) out.emplace_back(concat3(pre, rw, suffix), cmul(c, k));
    }
    return out;
}

Terms NCAlgebra::reduce(Terms t) const { return reduce_serial(t); }

Terms NCAlgebra::reduce_serial(const Terms& t) const {
    WordMap pending([this](const Word& a, const Word& b) { return compare_words(a, b) > 0; });
    for (auto& [w, c] : t) {
        auto [pos, inserted] = pending.emplace(w, c);
        if (!inserted) pos->second = cadd(pos->second, c);
    }
    Terms out;
    long steps = 0;
    while (!pending.empty()) {
        if ((++steps & 63) == 0) check_deadline();
        auto it = pending.begin();
        Word w = it->first;
        Coef c = std::move(it->second);
        pending.erase(it);
        if (coef_zero(c)) continue;
        std::optional<Match> m = find_match(w);
        if (!m) {
            out.emplace_back(std::move(w), std::move(c));
            continue;
        }
        for (auto& [nw, nc] : rewrite(w, c, *m)) {
            auto [pos, inserted] = pending.emplace(std::move(nw), nc);
            if (!inserted) pos->second = cadd(pos->second, nc);
        }
    }
    return out;
}

// ---------------------------------------------------------------- arithmetic

Terms NCAlgebra::mul(const Terms& a, const Terms& b) const {
    // Large products: reduce(a_i * b) for chunks of a in parallel, then merge.
    size_t workers = std::min<size_t>((size_t)get_threads(), a.size() / 8);
    if (workers <= 1 || a.size() * b.size() < 20000) return reduce(free_mul(a, b));
    std::vector<Terms> results(workers);
    parallel_for((int)workers, [&](int w) {
        Terms part;
        for (size_t i = (size_t)w; i < a.size(); i += workers) part.push_back(a[i]);
        results[w] = reduce(free_mul(part, b));
    });
    while (results.size() > 1) {
        std::vector<Terms> next;
        for (size_t i = 0; i + 1 < results.size(); i += 2) next.push_back(add(results[i], results[i + 1]));
        if (results.size() % 2) next.push_back(std::move(results.back()));
        results = std::move(next);
    }
    return std::move(results[0]);
}

Terms NCAlgebra::pow(const Terms& a, long k) const {
    if (k < 0) throw UnsupportedDomainError("algebra: negative powers are not defined");
    Terms r{{Word{}, Coef(Num(1))}};
    Terms base = a;
    while (k) {
        if (k & 1) r = mul(r, base);
        k >>= 1;
        if (k) base = mul(base, base);
    }
    return r;
}

Terms NCAlgebra::commutator(const Terms& a, const Terms& b) const { return add(mul(a, b), neg(mul(b, a))); }

Terms NCAlgebra::generator(uint32_t g) const { return reduce(Terms{{Word{g}, Coef(Num(1))}}); }

Terms NCAlgebra::scalar(const Expr& c) const {
    Coef k = coef(c);
    if (coef_zero(k)) return {};
    return Terms{{Word{}, k}};
}

std::vector<std::pair<Word, Terms>> NCAlgebra::rules() const {
    std::vector<std::pair<Word, Terms>> out;
    for (const auto& r : rules_) out.emplace_back(r.lhs, r.rhs);
    return out;
}

// ---------------------------------------------------------------- conversion

Expr NCAlgebra::to_expr(const Terms& t) const {
    std::vector<Expr> terms;
    for (const auto& [w, c] : t) {
        Expr word;
        if (w.empty()) word = ctx_->one();
        else if (w.size() == 1) word = atom(w[0]);
        else {
            std::vector<Expr> atoms;
            for (uint32_t g : w) atoms.push_back(atom(g));
            word = call(ctx_->function("ncmul", -1), atoms, ctx_);
        }
        terms.push_back(wolfsymb::mul(coef_expr(c), word));
    }
    return wolfsymb::add(ctx_, terms);
}

Terms NCAlgebra::from_expr(const Expr& e) const {
    // Generator atom -> id, or nullopt.
    auto letter = [&](const Expr& a) -> std::optional<uint32_t> {
        if (a.kind() == Kind::Symbol) {
            int f = family_index(as<SymbolNode>(a).name);
            if (f >= 0 && families_[f].nlabels == 0) return gen(f, {});
        } else if (a.kind() == Kind::Call) {
            auto& c = as<CallNode>(a);
            int f = family_index(c.head->name);
            if (f >= 0 && families_[f].nlabels == (int)c.args.size() && !c.head->is_derivative()) {
                std::vector<long> labels;
                for (const Expr& x : c.args) {
                    if (!is_integer_number(x) || !num_of(x).fits_si())
                        throw UnsupportedDomainError("algebra: generator labels must be integers");
                    labels.push_back(num_of(x).get_si());
                }
                return gen(f, labels);
            }
        }
        return std::nullopt;
    };
    auto word_of = [&](const Expr& f, Word& w) -> bool {
        Expr base = f;
        long k = 1;
        if (f.kind() == Kind::Pow && is_integer_number(as<PowNode>(f).exp) && num_of(as<PowNode>(f).exp).is_positive_real()) {
            base = as<PowNode>(f).base;
            k = num_of(as<PowNode>(f).exp).get_si();
        }
        Word one;
        if (auto g = letter(base)) one.push_back(*g);
        else if (base.kind() == Kind::Call && as<CallNode>(base).head->special == Special::NCMul) {
            for (const Expr& a : as<CallNode>(base).args) {
                auto g = letter(a);
                if (!g) throw UnsupportedDomainError("algebra: ncmul arguments must be generators");
                one.push_back(*g);
            }
        } else {
            return false;
        }
        for (long i = 0; i < k; ++i) w.insert(w.end(), one.begin(), one.end());
        return true;
    };
    auto mentions_generator = [&](const Expr& x) {
        for (const Expr& n : postorder(x)) {
            if (letter(n)) return true;
            if (n.kind() == Kind::Call && as<CallNode>(n).head->special == Special::NCMul) return true;
        }
        return false;
    };
    Terms raw;
    auto term = [&](const Num& k, const Expr& t) {
        Word w;
        std::vector<Expr> scalars;
        std::vector<Expr> factors = t.kind() == Kind::Mul ? as<MulNode>(t).factors : std::vector<Expr>{t};
        Num coeff = k;
        if (t.kind() == Kind::Mul) coeff = coeff * as<MulNode>(t).coeff;
        int words = 0;
        for (const Expr& f : factors) {
            if (word_of(f, w)) {
                ++words;
                continue;
            }
            if (mentions_generator(f))
                throw UnsupportedDomainError("algebra: generators inside a function or denominator");
            scalars.push_back(f);
        }
        if (words > 1)
            throw UnsupportedDomainError("algebra: a commutative product of generators is ambiguous; use ncmul or the algebra's multiplication");
        scalars.push_back(number(ctx_, coeff));
        Coef c = coef(wolfsymb::mul(ctx_, scalars));
        if (!coef_zero(c)) raw.emplace_back(std::move(w), std::move(c));
    };
    if (e.kind() == Kind::Add) {
        auto& a = as<AddNode>(e);
        if (!a.constant.is_zero()) raw.emplace_back(Word{}, reduce_mod(a.constant));
        for (size_t i = 0; i < a.terms.size(); ++i) term(a.coeffs[i], a.terms[i]);
    } else {
        term(Num(1), e);
    }
    return reduce(raw);
}

TElem NCAlgebra::parse_tree(const F::Ref& r, bool allow_patterns) const {
    const F::Node& n = *r;
    auto is_gen_node = [&](const F::Node& x) {
        if (x.tag == F::Tag::Sym) {
            int f = family_index(x.text);
            return f >= 0 && families_[f].nlabels == 0;
        }
        if (x.is_compound()) {
            if (x.text == "ncmul" || x.text == "NonCommutativeMultiply") return true;
            int f = family_index(x.text);
            return f >= 0 && families_[f].nlabels > 0;
        }
        return false;
    };
    ReadOptions opts;
    opts.ctx = ctx_;
    auto scalar_term = [&](const F::Ref& x) { return TElem{TTerm{from_facet(x, opts), {}}}; };
    if (!tree_mentions(r, is_gen_node)) return scalar_term(r);

    auto tadd = [](TElem a, const TElem& b) {
        a.insert(a.end(), b.begin(), b.end());
        return a;
    };
    auto tneg = [&](TElem a) {
        for (auto& t : a) t.coeff = wolfsymb::neg(t.coeff);
        return a;
    };
    auto to_telem = [&](const Terms& t) {
        TElem out;
        for (const auto& [w, c] : t) {
            TTerm tt{coef_expr(c), {}};
            for (uint32_t g : w) {
                TLetter l{family_of(g), {}};
                for (long v : labels_of(g)) l.labels.push_back(integer(ctx_, v));
                tt.word.push_back(l);
            }
            out.push_back(tt);
        }
        return out;
    };
    auto tmul = [&](const TElem& a, const TElem& b) {
        if (has_ore()) {
            bool pa = false, pb = false;
            for (const auto& t : a)
                for (const auto& l : t.word)
                    for (const auto& x : l.labels) pa = pa || !is_integer_number(x);
            for (const auto& t : b)
                for (const auto& l : t.word)
                    for (const auto& x : l.labels) pb = pb || !is_integer_number(x);
            if (pa || pb) throw UnsupportedDomainError("algebra: pattern labels are not supported with Ore generators");
            return to_telem(free_mul(instantiate(a, {}), instantiate(b, {})));
        }
        TElem out;
        for (const auto& x : a)
            for (const auto& y : b) {
                TTerm t{wolfsymb::mul(x.coeff, y.coeff), x.word};
                t.word.insert(t.word.end(), y.word.begin(), y.word.end());
                out.push_back(std::move(t));
            }
        return out;
    };

    if (n.tag == F::Tag::Sym) {
        int f = family_index(n.text);
        return TElem{TTerm{ctx_->one(), {TLetter{f, {}}}}};
    }
    const std::string& h = n.text;
    if (h == "+") {
        TElem out;
        for (const auto& a : n.args) out = tadd(out, parse_tree(a, allow_patterns));
        return out;
    }
    if (h == "-" && n.args.size() == 2) return tadd(parse_tree(n.args[0], allow_patterns), tneg(parse_tree(n.args[1], allow_patterns)));
    if (h == "neg" || (h == "-" && n.args.size() == 1)) return tneg(parse_tree(n.args[0], allow_patterns));
    if (h == "*" || h == "ncmul" || h == "NonCommutativeMultiply") {
        TElem out{TTerm{ctx_->one(), {}}};
        for (const auto& a : n.args) out = tmul(out, parse_tree(a, allow_patterns));
        return out;
    }
    if (h == "/" && n.args.size() == 2) {
        if (tree_mentions(n.args[1], is_gen_node)) throw UnsupportedDomainError("algebra: division by a generator");
        Expr d = wolfsymb::pow(from_facet(n.args[1], opts), ctx_->minus_one());
        TElem out = parse_tree(n.args[0], allow_patterns);
        for (auto& t : out) t.coeff = wolfsymb::mul(t.coeff, d);
        return out;
    }
    if (h == "^" && n.args.size() == 2) {
        if (tree_mentions(n.args[1], is_gen_node)) throw UnsupportedDomainError("algebra: generator in an exponent");
        Expr k = from_facet(n.args[1], opts);
        if (!is_integer_number(k) || num_of(k).is_negative_real() || !num_of(k).fits_si())
            throw UnsupportedDomainError("algebra: powers of generators need a nonnegative integer exponent");
        TElem base = parse_tree(n.args[0], allow_patterns), out{TTerm{ctx_->one(), {}}};
        for (long i = 0; i < num_of(k).get_si(); ++i) out = tmul(out, base);
        return out;
    }
    int f = family_index(h);
    if (f >= 0 && families_[f].nlabels > 0) {
        if ((int)n.args.size() != families_[f].nlabels)
            throw UnsupportedDomainError("algebra: generator '" + h + "' takes " + std::to_string(families_[f].nlabels) + " labels");
        TLetter l{f, {}};
        for (const auto& a : n.args) {
            Expr v = from_facet(a, opts);
            if (!is_integer_number(v) && !(allow_patterns && v.kind() != Kind::Number))
                throw UnsupportedDomainError("algebra: generator labels must be integers");
            l.labels.push_back(v);
        }
        return TElem{TTerm{ctx_->one(), {l}}};
    }
    throw UnsupportedDomainError("algebra: generators inside '" + h + "' are not supported");
}

namespace {

std::string nc_preprocess(const std::string& text) {
    std::string s = text;
    for (size_t p = s.find("**"); p != std::string::npos; p = s.find("**", p)) s.replace(p, 2, "*");
    return s;
}

F::Ref read_tree(const std::string& text, const std::string& dialect) {
    std::string s = nc_preprocess(text);
    if (dialect == "surface") return F::read_surface(s);
    if (dialect == "mathematica") return read_mathematica_tree(s);
    throw UnsupportedInterchangeError("algebra: unknown dialect '" + dialect + "' (use surface or mathematica)");
}

}  // namespace

Terms NCAlgebra::parse(const std::string& text, const std::string& dialect) const {
    return reduce(instantiate(parse_tree(read_tree(text, dialect), false), {}));
}

void NCAlgebra::add_relation_text(const std::string& text, const std::string& dialect) {
    F::Ref t = read_tree(text, dialect);
    F::Ref lhs = t, rhs;
    if ((t->is("=") || t->is("===") || t->is("==")) && t->args.size() == 2) {
        lhs = t->args[0];
        rhs = t->args[1];
    }
    auto single_letter = [&](const TElem& e) -> const TLetter* {
        if (e.size() != 1 || e[0].word.size() != 1 || !is_one(e[0].coeff)) return nullptr;
        return &e[0].word[0];
    };
    auto same_letter = [](const TLetter& a, const TLetter& b) { return a.family == b.family && a.labels == b.labels; };
    // comm(X, Y) = R and anticomm(X, Y) = R.
    if (rhs && (lhs->is("comm") || lhs->is("anticomm") || lhs->is("Commutator") || lhs->is("Anticommutator")) &&
        lhs->args.size() == 2) {
        TElem x = parse_tree(lhs->args[0], true), y = parse_tree(lhs->args[1], true);
        const TLetter *lx = single_letter(x), *ly = single_letter(y);
        if (!lx || !ly) throw UnsupportedDomainError("algebra: comm/anticomm take two generators");
        bool anti = lhs->is("anticomm") || lhs->is("Anticommutator");
        add_exchange(lx->family, lx->labels, ly->family, ly->labels, anti ? ctx_->minus_one() : ctx_->one(),
                     parse_tree(rhs, true));
        return;
    }
    TElem L = parse_tree(lhs, true);
    TElem R = rhs ? parse_tree(rhs, true) : TElem{};
    // X*Y = lambda*Y*X + rest.
    if (L.size() == 1 && L[0].word.size() == 2 && is_one(L[0].coeff)) {
        const TLetter &X = L[0].word[0], &Y = L[0].word[1];
        for (size_t i = 0; i < R.size(); ++i) {
            if (R[i].word.size() == 2 && same_letter(R[i].word[0], Y) && same_letter(R[i].word[1], X)) {
                TElem rest;
                for (size_t j = 0; j < R.size(); ++j)
                    if (j != i) rest.push_back(R[j]);
                add_exchange(X.family, X.labels, Y.family, Y.labels, R[i].coeff, rest);
                return;
            }
        }
    }
    // A general relation on concrete generators.
    TElem diffe = L;
    for (const TTerm& t : R) diffe.push_back(TTerm{wolfsymb::neg(t.coeff), t.word});
    add_relation(instantiate(diffe, {}));
}

std::string NCAlgebra::to_text(const Terms& t, const std::string& dialect) const {
    if (t.empty()) return "0";
    bool mma = dialect == "mathematica";
    auto show = [&](const Expr& e) { return mma ? to_mathematica(e) : print_text(e, "surface"); };
    std::string out;
    for (size_t i = 0; i < t.size(); ++i) {
        const auto& [w, c] = t[i];
        std::string ws;
        for (size_t j = 0; j < w.size();) {
            size_t k = j;
            while (k < w.size() && w[k] == w[j]) ++k;
            std::string a = show(atom(w[j]));
            ws += (j ? "**" : "") + (k - j > 1 ? a + "^" + std::to_string(k - j) : a);
            j = k;
        }
        Expr ce = coef_expr(c);
        std::string cs;
        bool negative = false;
        // A negative rational factor (numeric or in a symbolic coefficient) becomes the sign.
        if (ce.kind() == Kind::Number ? num_of(ce).print_sign() < 0
                                      : ce.kind() == Kind::Mul && as<MulNode>(ce).coeff.is_negative_real()) {
            negative = true;
            ce = wolfsymb::neg(ce);
        }
        if (w.empty()) cs = show(ce);
        else if (is_one(ce)) cs = ws;
        else {
            std::string s = show(ce);
            // Parenthesise sums, complex numbers and quotients: (1/q)*x**y, not 1 / q*x**y.
            bool paren = ce.kind() == Kind::Add || (is_number(ce) && !num_of(ce).is_real()) ||
                         s.find('/') != std::string::npos || s.find(" + ") != std::string::npos ||
                         s.find(" - ") != std::string::npos;
            cs = (paren ? "(" + s + ")" : s) + "*" + ws;
        }
        if (i == 0) out += negative ? "-" + cs : cs;
        else out += (negative ? " - " : " + ") + cs;
    }
    return out;
}

// ---------------------------------------------------------------- confluence

ConfluenceReport NCAlgebra::check_confluence(int max_degree, long label_range, bool complete, int max_new_rules) {
    ConfluenceReport rep;
    // Test generators: all named generators plus family members with labels in [-K, K].
    std::vector<uint32_t> test;
    for (size_t f = 0; f < families_.size(); ++f) {
        int k = families_[f].nlabels;
        if (k == 0) {
            test.push_back(gen((int)f, {}));
            continue;
        }
        std::vector<long> labels(k, -label_range);
        while (true) {
            test.push_back(gen((int)f, labels));
            int i = 0;
            while (i < k && ++labels[i] > label_range) labels[i++] = -label_range;
            if (i == k) break;
        }
    }
    for (int round = 0;; ++round) {
        std::set<Word> words;
        auto consider = [&](Word w) {
            if ((int)w.size() <= max_degree) words.insert(std::move(w));
            else rep.complete = false;
        };
        // Word-rule overlaps and inclusions.
        for (const auto& a : rules_)
            for (const auto& b : rules_) {
                for (size_t k = 1; k < std::min(a.lhs.size(), b.lhs.size()); ++k)
                    if (std::equal(a.lhs.end() - k, a.lhs.end(), b.lhs.begin()))
                        consider(concat(a.lhs, Word(b.lhs.begin() + k, b.lhs.end())));
                if (&a != &b && b.lhs.size() < a.lhs.size() &&
                    std::search(a.lhs.begin(), a.lhs.end(), b.lhs.begin(), b.lhs.end()) != a.lhs.end())
                    consider(a.lhs);
            }
        if (!exchanges_.empty()) {
            for (uint32_t x : test)
                for (uint32_t y : test) {
                    if (!exchange_rhs(x, y)) continue;
                    for (uint32_t z : test)
                        if (exchange_rhs(y, z)) consider(Word{x, y, z});
                }
            for (const auto& r : rules_) {
                for (uint32_t z : test)
                    if (exchange_rhs(r.lhs.back(), z)) consider(concat(r.lhs, Word{z}));
                for (uint32_t x : test)
                    if (exchange_rhs(x, r.lhs.front())) consider(concat(Word{x}, r.lhs));
                for (size_t i = 0; i + 1 < r.lhs.size(); ++i)
                    if (exchange_rhs(r.lhs[i], r.lhs[i + 1])) consider(r.lhs);
            }
        }
        bool added = false;
        for (const Word& w : words) {
            check_deadline();
            std::vector<Match> ms = all_matches(w);
            if (ms.size() < 2) continue;
            ++rep.checked;
            Terms first = reduce(rewrite(w, Coef(Num(1)), ms[0]));
            for (size_t i = 1; i < ms.size(); ++i) {
                Terms other = reduce(rewrite(w, Coef(Num(1)), ms[i]));
                if (other.size() == first.size() && std::equal(first.begin(), first.end(), other.begin(),
                        [&](const auto& a, const auto& b) {
                            return a.first == b.first && coef_zero(cadd(a.second, cneg(b.second)));
                        }))
                    continue;
                if (complete && (int)rep.added.size() < max_new_rules) {
                    Terms d = add(first, neg(other));
                    add_relation(d);
                    rep.added.emplace_back(rules_.back().lhs, rules_.back().rhs);
                    added = true;
                    break;
                }
                rep.confluent = false;
                if (rep.failures.size() < 20) rep.failures.push_back(NCFailure{w, first, other});
                break;
            }
            if (added) break;
        }
        if (!added) break;
        if ((int)rep.added.size() >= max_new_rules) {
            rep.complete = false;
            // One more pass to report what remains.
            complete = false;
        }
    }
    // Ore data must be compatible with the rules: lhs * c and rhs * c agree
    // for test coefficients c in each Ore variable.
    if (!ore_.empty()) {
        std::vector<Coef> tests;
        ExprSet vars;
        for (auto& [f, o] : ore_) vars.insert(o.var);
        for (const Expr& v : vars)
            for (const Expr& c : {v, pow_si(v, 2), wolfsymb::pow(wolfsymb::add(v, ctx_->one()), ctx_->minus_one())})
                tests.push_back(coef(c));
        auto has_ore_letter = [&](const Word& w) {
            for (uint32_t x : w)
                if (ore_.count(family_of(x))) return true;
            return false;
        };
        std::vector<std::pair<Word, Terms>> rules_to_check;
        for (const auto& r : rules_)
            if (has_ore_letter(r.lhs)) rules_to_check.emplace_back(r.lhs, r.rhs);
        for (uint32_t x : test)
            for (uint32_t y : test)
                if (const Terms* rhs = exchange_rhs(x, y))
                    if (has_ore_letter(Word{x, y})) rules_to_check.emplace_back(Word{x, y}, *rhs);
        for (const auto& [lhs, rhs] : rules_to_check) {
            check_deadline();
            for (const Coef& c : tests) {
                ++rep.checked;
                Terms a = reduce(free_mul(Terms{{lhs, Coef(Num(1))}}, Terms{{Word{}, c}}));
                Terms b = reduce(free_mul(rhs, Terms{{Word{}, c}}));
                Terms d = add(a, neg(b));
                if (!d.empty()) {
                    rep.confluent = false;
                    if (rep.failures.size() < 20) rep.failures.push_back(NCFailure{lhs, a, b});
                    break;
                }
            }
        }
    }
    return rep;
}

}  // namespace wolfsymb
