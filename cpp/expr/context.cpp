// Contexts, interning tables, reference counting and declarations.
#include <cctype>
#include <cstdio>
#include <sstream>

#include "core/hash.hpp"
#include "expr/expr.hpp"

#include <flint/ulong_extras.h>

namespace wolfsymb {

// ---------------------------------------------------------------- assumptions

uint32_t normalize_assumptions(uint32_t a) {
    if (a & kPositive) a |= kReal | kNonzero | kNonnegative;
    if (a & kNegative) a |= kReal | kNonzero;
    if (a & kNonnegative) a |= kReal;
    if (a & kInteger) a |= kReal;
    if ((a & kPositive) && (a & kNegative))
        throw AssumptionError("a symbol cannot be both positive and negative");
    if ((a & kNegative) && (a & kNonnegative))
        throw AssumptionError("a symbol cannot be both negative and nonnegative");
    return a;
}

// ---------------------------------------------------------------- Expr

Expr::Expr(const Node* n) : n_(n) {
    if (n_) n_->rc.fetch_add(1, std::memory_order_relaxed);
}

Expr::Expr(const Expr& o) : n_(o.n_) {
    if (n_) n_->rc.fetch_add(1, std::memory_order_relaxed);
}

Expr& Expr::operator=(const Expr& o) {
    if (o.n_) o.n_->rc.fetch_add(1, std::memory_order_relaxed);
    const Node* old = n_;
    n_ = o.n_;
    if (old && old->rc.fetch_sub(1, std::memory_order_acq_rel) == 1) old->ctx->dispose(old);
    return *this;
}

Expr& Expr::operator=(Expr&& o) noexcept {
    if (this != &o) {
        const Node* old = n_;
        n_ = o.n_;
        o.n_ = nullptr;
        if (old && old->rc.fetch_sub(1, std::memory_order_acq_rel) == 1) old->ctx->dispose(old);
    }
    return *this;
}

Expr::~Expr() {
    if (n_ && n_->rc.fetch_sub(1, std::memory_order_acq_rel) == 1) n_->ctx->dispose(n_);
}

void check_same_context(const Expr& a, const Expr& b) {
    if (a.ctx() != b.ctx())
        throw ContextMismatchError("expressions from different contexts cannot be combined; use wolfsymb.import_");
}

// ---------------------------------------------------------------- builtins

namespace {
struct BuiltinInfo {
    Builtin b;
    const char* native;
    const char* mathematica;
    int arity;
};
const BuiltinInfo kBuiltins[] = {
    {Builtin::Exp, "exp", "Exp", 1},       {Builtin::Log, "log", "Log", 1},
    {Builtin::Sin, "sin", "Sin", 1},       {Builtin::Cos, "cos", "Cos", 1},
    {Builtin::Tan, "tan", "Tan", 1},       {Builtin::Sinh, "sinh", "Sinh", 1},
    {Builtin::Cosh, "cosh", "Cosh", 1},    {Builtin::Tanh, "tanh", "Tanh", 1},
    {Builtin::ASin, "asin", "ArcSin", 1},  {Builtin::ACos, "acos", "ArcCos", 1},
    {Builtin::ATan, "atan", "ArcTan", 1},  {Builtin::ASinh, "asinh", "ArcSinh", 1},
    {Builtin::ACosh, "acosh", "ArcCosh", 1}, {Builtin::ATanh, "atanh", "ArcTanh", 1},
    {Builtin::Gamma, "Gamma", "Gamma", 1}, {Builtin::Zeta, "zeta", "Zeta", 1},
    {Builtin::PolyGamma, "polygamma", "PolyGamma", 2},
    {Builtin::StieltjesGamma, "stieltjesGamma", "StieltjesGamma", 1},
    {Builtin::HarmonicNumber, "harmonicNumber", "HarmonicNumber", 1},
    {Builtin::HarmonicNumber2, "harmonicNumber", "HarmonicNumber", 2},
    {Builtin::HurwitzZeta, "hurwitzZeta", "HurwitzZeta", 2},
    {Builtin::BarnesG, "barnesG", "BarnesG", 1},
    {Builtin::EllipticTheta2, "ellipticTheta", "EllipticTheta", 2},
    {Builtin::EllipticTheta, "ellipticTheta", "EllipticTheta", 3},
    {Builtin::StieltjesGamma2, "stieltjesGamma", "StieltjesGamma", 2},
    {Builtin::Re, "re", "Re", 1},          {Builtin::Im, "im", "Im", 1},
    {Builtin::Conjugate, "conjugate", "Conjugate", 1}, {Builtin::Abs, "abs", "Abs", 1},
    {Builtin::Arg, "arg", "Arg", 1},
    // atan2(y, x): y first (as C); Mathematica's ArcTan[x, y] takes x first (the I/O layer swaps).
    {Builtin::ATan2, "atan2", "ArcTan", 2},
    {Builtin::Lt, "lt", "Less", 2},        {Builtin::Le, "le", "LessEqual", 2},
    {Builtin::Eq, "eq", "Equal", 2},       {Builtin::Ne, "ne", "Unequal", 2},
    {Builtin::Not, "not", "Not", 1},
    {Builtin::True, "true", "True", 0},    {Builtin::False, "false", "False", 0},
    {Builtin::Floor, "floor", "Floor", 1}, {Builtin::Ceil, "ceil", "Ceiling", 1},
    {Builtin::Truncate, "truncate", "IntegerPart", 1}, {Builtin::Round, "round", "Round", 1},
    {Builtin::FractionalPart, "fractionalPart", "FractionalPart", 1}, {Builtin::Sign, "sign", "Sign", 1},
    {Builtin::UnitStep, "unitStep", "UnitStep", 1},
    {Builtin::Erf, "erf", "Erf", 1}, {Builtin::Erfc, "erfc", "Erfc", 1},
    {Builtin::BesselJ, "besselJ", "BesselJ", 2}, {Builtin::BesselY, "besselY", "BesselY", 2},
    {Builtin::BesselI, "besselI", "BesselI", 2}, {Builtin::BesselK, "besselK", "BesselK", 2},
    {Builtin::AiryAi, "airyAi", "AiryAi", 1}, {Builtin::AiryBi, "airyBi", "AiryBi", 1},
    {Builtin::AiryAiPrime, "airyAiPrime", "AiryAiPrime", 1}, {Builtin::AiryBiPrime, "airyBiPrime", "AiryBiPrime", 1},
    {Builtin::EllipticK, "ellipticK", "EllipticK", 1}, {Builtin::EllipticE, "ellipticE", "EllipticE", 1},
    {Builtin::ExpIntegralEi, "expIntegralEi", "ExpIntegralEi", 1}, {Builtin::ExpIntegralE, "expIntegralE", "ExpIntegralE", 2},
    {Builtin::EllipticF, "ellipticF", "EllipticF", 2}, {Builtin::EllipticEInc, "ellipticE", "EllipticE", 2},
    {Builtin::EllipticPi, "ellipticPi", "EllipticPi", 2}, {Builtin::EllipticPiInc, "ellipticPi", "EllipticPi", 3},
    {Builtin::CarlsonRF, "carlsonRF", "CarlsonRF", 3}, {Builtin::CarlsonRD, "carlsonRD", "CarlsonRD", 3},
    {Builtin::CarlsonRJ, "carlsonRJ", "CarlsonRJ", 4}, {Builtin::CarlsonRC, "carlsonRC", "CarlsonRC", 2},
    {Builtin::CarlsonRG, "carlsonRG", "CarlsonRG", 3},
    {Builtin::JacobiSN, "jacobiSN", "JacobiSN", 2}, {Builtin::JacobiCN, "jacobiCN", "JacobiCN", 2},
    {Builtin::JacobiDN, "jacobiDN", "JacobiDN", 2}, {Builtin::JacobiAmplitude, "jacobiAmplitude", "JacobiAmplitude", 2},
    {Builtin::WeierstrassP, "weierstrassP", "WeierstrassP", 3},
    {Builtin::WeierstrassPPrime, "weierstrassPPrime", "WeierstrassPPrime", 3},
    {Builtin::WeierstrassZeta, "weierstrassZeta", "WeierstrassZeta", 3},
    {Builtin::WeierstrassSigma, "weierstrassSigma", "WeierstrassSigma", 3},
    {Builtin::RootSum, "rootSum", "RootSum", 3},
    {Builtin::SinIntegral, "sinIntegral", "SinIntegral", 1}, {Builtin::CosIntegral, "cosIntegral", "CosIntegral", 1},
    {Builtin::SinhIntegral, "sinhIntegral", "SinhIntegral", 1}, {Builtin::CoshIntegral, "coshIntegral", "CoshIntegral", 1},
    {Builtin::LogIntegral, "logIntegral", "LogIntegral", 1}, {Builtin::Erfi, "erfi", "Erfi", 1},
    {Builtin::FresnelS, "fresnelS", "FresnelS", 1}, {Builtin::FresnelC, "fresnelC", "FresnelC", 1},
    {Builtin::PolyLog, "polyLog", "PolyLog", 2},
    {Builtin::Hypergeometric0F1, "hypergeometric0F1", "Hypergeometric0F1", 2},
    {Builtin::Hypergeometric0F1Regularized, "hypergeometric0F1Regularized", "Hypergeometric0F1Regularized", 2},
    {Builtin::Hypergeometric1F1, "hypergeometric1F1", "Hypergeometric1F1", 3},
    {Builtin::Hypergeometric1F1Regularized, "hypergeometric1F1Regularized", "Hypergeometric1F1Regularized", 3},
    {Builtin::HypergeometricU, "hypergeometricU", "HypergeometricU", 3},
    {Builtin::Hypergeometric2F1, "hypergeometric2F1", "Hypergeometric2F1", 4},
    {Builtin::Hypergeometric2F1Regularized, "hypergeometric2F1Regularized", "Hypergeometric2F1Regularized", 4},
    {Builtin::AppellF1, "appellF1", "AppellF1", 6}, {Builtin::AppellF2, "appellF2", "AppellF2", 7},
    {Builtin::AppellF3, "appellF3", "AppellF3", 7}, {Builtin::AppellF4, "appellF4", "AppellF4", 6},
    {Builtin::Sec, "sec", "Sec", 1},       {Builtin::Csc, "csc", "Csc", 1},
    {Builtin::Cot, "cot", "Cot", 1},       {Builtin::Sech, "sech", "Sech", 1},
    {Builtin::Csch, "csch", "Csch", 1},    {Builtin::Coth, "coth", "Coth", 1},
    {Builtin::LegendreP, "legendreP", "LegendreP", 2}, {Builtin::LegendreP3, "legendreP", "LegendreP", 3},
    {Builtin::LegendreP4, "legendreP", "LegendreP", 4}, {Builtin::LegendreQ, "legendreQ", "LegendreQ", 2},
    {Builtin::LegendreQ3, "legendreQ", "LegendreQ", 3}, {Builtin::LegendreQ4, "legendreQ", "LegendreQ", 4},
};
const BuiltinInfo* info(Builtin b) {
    for (const auto& i : kBuiltins)
        if (i.b == b) return &i;
    return nullptr;
}
}  // namespace

const char* builtin_mathematica_name(Builtin b) { return info(b) ? info(b)->mathematica : ""; }
const char* builtin_native_name(Builtin b) { return info(b) ? info(b)->native : ""; }
int builtin_arity(Builtin b) { return info(b) ? info(b)->arity : -1; }

Builtin builtin_from_native(const std::string& name) {
    for (const auto& i : kBuiltins)
        if (name == i.native) return i.b;
    return Builtin::None;
}

Builtin builtin_from_native(const std::string& name, int arity) {
    Builtin first = Builtin::None;
    for (const auto& i : kBuiltins)
        if (name == i.native) {
            if (i.arity == arity) return i.b;
            if (first == Builtin::None) first = i.b;
        }
    return first;
}

Builtin builtin_from_mathematica(const std::string& name) {
    for (const auto& i : kBuiltins)
        if (name == i.mathematica) return i.b;
    return Builtin::None;
}

// ---------------------------------------------------------------- hashing

static uint64_t compute_hash(const Node& n) {
    uint64_t h = hash_combine(kHashSeed, (uint64_t)n.kind);
    switch (n.kind) {
        case Kind::Number:
            return hash_combine(h, static_cast<const NumberNode&>(n).value.hash());
        case Kind::Constant:
            return hash_combine(h, (uint64_t)static_cast<const ConstantNode&>(n).id);
        case Kind::Symbol: {
            auto& s = static_cast<const SymbolNode&>(n);
            return hash_combine(hash_combine(h, hash_bytes(s.name)), s.assumptions);
        }
        case Kind::Call: {
            auto& c = static_cast<const CallNode&>(n);
            h = hash_combine(h, c.head->hash);
            for (auto& a : c.args) h = hash_combine(h, a.hash());
            return h;
        }
        case Kind::Pow: {
            auto& p = static_cast<const PowNode&>(n);
            return hash_combine(hash_combine(h, p.base.hash()), p.exp.hash());
        }
        case Kind::Mul: {
            auto& m = static_cast<const MulNode&>(n);
            h = hash_combine(h, m.coeff.hash());
            for (auto& f : m.factors) h = hash_combine(h, f.hash());
            return h;
        }
        case Kind::Add: {
            auto& a = static_cast<const AddNode&>(n);
            h = hash_combine(h, a.constant.hash());
            for (size_t i = 0; i < a.terms.size(); ++i)
                h = hash_combine(hash_combine(h, a.coeffs[i].hash()), a.terms[i].hash());
            return h;
        }
        default:
            return h;
    }
}

bool Context::NodeShallowEq::operator()(const Node* a, const Node* b) const {
    if (a == b) return true;
    if (a->kind != b->kind || a->hash != b->hash) return false;
    switch (a->kind) {
        case Kind::Number:
            return static_cast<const NumberNode*>(a)->value == static_cast<const NumberNode*>(b)->value;
        case Kind::Constant:
            return static_cast<const ConstantNode*>(a)->id == static_cast<const ConstantNode*>(b)->id;
        case Kind::Symbol: {
            auto x = static_cast<const SymbolNode*>(a);
            auto y = static_cast<const SymbolNode*>(b);
            return x->name == y->name && x->assumptions == y->assumptions;
        }
        case Kind::Call: {
            auto x = static_cast<const CallNode*>(a);
            auto y = static_cast<const CallNode*>(b);
            return x->head == y->head && x->args == y->args;
        }
        case Kind::Pow: {
            auto x = static_cast<const PowNode*>(a);
            auto y = static_cast<const PowNode*>(b);
            return x->base == y->base && x->exp == y->exp;
        }
        case Kind::Mul: {
            auto x = static_cast<const MulNode*>(a);
            auto y = static_cast<const MulNode*>(b);
            return x->coeff == y->coeff && x->factors == y->factors;
        }
        case Kind::Add: {
            auto x = static_cast<const AddNode*>(a);
            auto y = static_cast<const AddNode*>(b);
            return x->constant == y->constant && x->coeffs == y->coeffs && x->terms == y->terms;
        }
        default:
            return false;
    }
}

// ---------------------------------------------------------------- Context

static std::string settings_key(const ContextSettings& s) {
    std::ostringstream os;
    os << "characteristic=" << s.characteristic;
    for (auto& [k, v] : s.conventions) os << ";" << k << "=" << v;
    return os.str();
}

Context::Context(ContextSettings s) : settings_(std::move(s)), shards_(new Shard[kShards]) {
    std::string key = settings_key(settings_);
    id_hash_ = hash_bytes(key);
    char buf[32];
    std::snprintf(buf, sizeof buf, "ctx:%016llx", (unsigned long long)id_hash_);
    id_ = buf;
}

Context* Context::get(const ContextSettings& s) {
    if (s.characteristic != 0 && (s.characteristic < 2 || !n_is_prime((ulong)s.characteristic)))
        throw UnsupportedDomainError("the characteristic must be 0 or a word-size prime");
    // contexts are immortal, and so is the registry: threads that released the GIL may still look contexts up
    // while exit() runs the static destructors
    static std::mutex& mu = *new std::mutex;
    static auto& registry = *new std::map<std::string, Context*>;
    std::lock_guard<std::mutex> lock(mu);
    std::string key = settings_key(s);
    auto it = registry.find(key);
    if (it != registry.end()) return it->second;
    Context* c = new Context(s);
    registry.emplace(key, c);
    c->zero_ = number(c, Num(0));
    c->one_ = number(c, Num(1));
    c->minus_one_ = number(c, Num(-1));
    c->half_ = number(c, Num(1, 2));
    return c;
}

Context* Context::default_context() {
    static Context* c = get(ContextSettings{});
    return c;
}

Expr Context::intern(std::unique_ptr<Node> cand) {
    if(cand->kind==Kind::Number) {
        auto& value=static_cast<NumberNode&>(*cand).value;
        if(value.is_integer() && !COEFF_IS_MPZ(*fmpq_numref(value.re())))
            return intern_number(std::move(value));
    }
    cand->ctx = this;
    cand->hash = compute_hash(*cand);
    Shard& s = shards_[cand->hash % kShards];
    const Node* found = nullptr;
    {
        std::lock_guard<std::mutex> lock(s.mu);
        auto it = s.table.find(cand.get());
        if (it != s.table.end()) {
            const Node* ex = *it;
            uint32_t c = ex->rc.load(std::memory_order_relaxed);
            while (c != 0) {
                if (ex->rc.compare_exchange_weak(c, c + 1, std::memory_order_acq_rel)) {
                    found = ex;
                    break;
                }
            }
            if (!found) s.table.erase(it);  // dying node: replace it
        }
        if (!found) {
            const Node* n = cand.release();
            n->rc.store(1, std::memory_order_relaxed);
            s.table.insert(n);
            return Expr::adopt(n);
        }
    }
    // `cand` is destroyed here, outside the shard lock, because releasing its
    // children may dispose of nodes in the same shard.
    return Expr::adopt(found);
}

void Context::dispose(const Node* n) {
    // Iterative destruction: deep DAGs must not overflow the stack.
    thread_local bool active = false;
    thread_local std::vector<const Node*> pending;
    pending.push_back(n);
    if (active) return;
    active = true;
    while (!pending.empty()) {
        const Node* x = pending.back();
        pending.pop_back();
        x->ctx->really_dispose(x);
    }
    active = false;
}

void Context::really_dispose(const Node* n) {
    Shard& s = shards_[n->hash % kShards];
    {
        std::lock_guard<std::mutex> lock(s.mu);
        if (n->rc.load(std::memory_order_acquire) != 0) return;
        if(n->kind==Kind::Number && static_cast<const NumberNode*>(n)->value.is_integer() &&
           !COEFF_IS_MPZ(*fmpq_numref(static_cast<const NumberNode*>(n)->value.re()))) {
            s.integers.erase(*fmpq_numref(static_cast<const NumberNode*>(n)->value.re()),n);
        } else {
            auto it = s.table.find(n);
            if (it != s.table.end() && *it == n) s.table.erase(it);
        }
    }
    delete n;
}

size_t Context::live_nodes() const {
    size_t total = 0;
    for (size_t i = 0; i < kShards; ++i) {
        std::lock_guard<std::mutex> lock(shards_[i].mu);
        total += shards_[i].table.size() + shards_[i].integers.size();
    }
    return total;
}

static void validate_name(const std::string& name, const char* what) {
    if (!valid_identifier(name))
        throw DeclarationConflictError(std::string("invalid ") + what + " name '" + name +
                                       "': use letters and digits, starting with a letter");
}

const Head* Context::builtin(Builtin b) {
    std::lock_guard<std::mutex> lock(heads_mu_);
    std::string key = std::string("builtin:") + builtin_native_name(b);
    if (builtin_from_native(builtin_native_name(b)) != b)  // a name shared by arity: the later entries
        key += "/" + std::to_string(builtin_arity(b));
    auto it = heads_.find(key);
    if (it != heads_.end()) return it->second.get();
    auto h = std::make_unique<Head>();
    h->name = builtin_native_name(b);
    h->arity = builtin_arity(b);
    h->builtin = b;
    h->key = key;
    h->hash = hash_bytes(key);
    const Head* r = h.get();
    heads_.emplace(key, std::move(h));
    return r;
}

Special special_from_name(const std::string& name) {
    if (name == "ncmul") return Special::NCMul;
    if (name == "eta") return Special::Eta;
    if (name == "mzv") return Special::MZV;
    if (name == "hpl") return Special::HPL;
    if (name == "mpl") return Special::MPL;
    if (name == "and") return Special::And;
    if (name == "or") return Special::Or;
    if (name == "piecewise") return Special::Piecewise;
    if (name == "min") return Special::Min;
    if (name == "max") return Special::Max;
    if (name == "hypergeometricPFQ") return Special::PFQ;
    if (name == "hypergeometricPFQRegularized") return Special::PFQRegularized;
    if (name == "hypergeometricPFQDerivative") return Special::PFQDerivative;
    return Special::None;
}

bool is_variadic_head_name(const std::string& name) { return special_from_name(name) != Special::None; }

const Head* Context::function(const std::string& name, int arity) {
    Builtin b = builtin_from_native(name, arity);
    if (b != Builtin::None) {
        if (arity != builtin_arity(b))
            throw DeclarationConflictError("'" + name + "' is a built-in function of arity " +
                                           std::to_string(builtin_arity(b)));
        return builtin(b);
    }
    validate_name(name, "function");
    if (name == "I" || name == "pi" || name == "inf" || name == "EulerGamma" || name == "Catalan")  // protected names (FacetIR)
        throw DeclarationConflictError("'" + name + "' is a protected name");
    // Variadic heads: the noncommutative product, eta(u, s1, ..., sk), the
    // multiple zeta value mzv(s1, ..., sk) (written zeta(s1, ..., sk)), the
    // harmonic polylogarithm hpl(x, m1, ..., mk) and Goncharov's mpl(y, a1, ..., an).
    // These names are reserved (audit A5): declaring them with a fixed arity is a conflict,
    // not a silent override; the kernel and the parser ask for them with arity -1.
    if (is_variadic_head_name(name)) {
        if (arity != -1)
            throw DeclarationConflictError("'" + name + "' is a built-in variadic head and cannot be declared with arity " +
                                           std::to_string(arity));
    } else if (arity < 0) {
        throw ArityError("function arity must be non-negative");
    }
    // A function is identified by its name and arity (f(x) and f(x, y) are different
    // functions, as in Mathematica); the hash and the derivative keys use the name only, so
    // digests of single-arity uses are unchanged.
    std::lock_guard<std::mutex> lock(heads_mu_);
    std::string key = "fn:" + name;
    std::string slot = key + "/" + std::to_string(arity);
    auto it = heads_.find(slot);
    if (it != heads_.end()) return it->second.get();
    auto h = std::make_unique<Head>();
    h->name = name;
    h->arity = arity;
    h->special = special_from_name(name);
    h->key = key;
    h->hash = hash_bytes(key);
    const Head* r = h.get();
    heads_.emplace(slot, std::move(h));
    return r;
}

const Head* Context::find_function(const std::string& name, int arity) const {
    Builtin b = builtin_from_native(name, arity);
    if (b != Builtin::None) return const_cast<Context*>(this)->builtin(b);
    std::lock_guard<std::mutex> lock(heads_mu_);
    auto it = heads_.find("fn:" + name + "/" + std::to_string(arity));
    return it == heads_.end() ? nullptr : it->second.get();
}

const Head* Context::derivative(const Head* base, const std::vector<int>& orders_in) {
    std::vector<int> orders = orders_in;
    if (base->is_derivative()) {
        if (orders.size() != base->orders.size()) throw ArityError("derivative order count mismatch");
        for (size_t i = 0; i < orders.size(); ++i) orders[i] += base->orders[i];
        base = base->base;
    }
    if ((int)orders.size() != base->arity)
        throw ArityError("Derivative needs one order per argument of '" + base->name + "'");
    bool all_zero = true;
    for (int o : orders) {
        if (o < 0) throw ArityError("derivative orders must be non-negative");
        all_zero = all_zero && o == 0;
    }
    if (all_zero) return base;
    std::string key = "d:" + base->key + ":";
    for (size_t i = 0; i < orders.size(); ++i) key += (i ? "," : "") + std::to_string(orders[i]);
    std::lock_guard<std::mutex> lock(heads_mu_);
    auto it = heads_.find(key);
    if (it != heads_.end()) return it->second.get();
    auto h = std::make_unique<Head>();
    h->name = base->name;
    h->arity = base->arity;
    h->base = base;
    h->orders = orders;
    h->key = key;
    h->hash = hash_bytes(key);
    const Head* r = h.get();
    heads_.emplace(key, std::move(h));
    return r;
}

}  // namespace wolfsymb
