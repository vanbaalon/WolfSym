// Immutable, hash-consed expression DAG (V1 §5.1, PLAN-V4 §3.1-3.2, §4.1, §4.3).
//
// Every node is interned in its Context, so within one context two expressions
// are L0-equal exactly when they are the same pointer. Constructors (the
// builders at the bottom of this file) apply the L0 rules of docs_external/semantics.md.
#pragma once

#include <atomic>
#include <cstdint>
#include <initializer_list>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include "core/error.hpp"
#include "num/num.hpp"
#include "expr/integer_table.hpp"
#include "expr/node_set.hpp"

namespace wolfsymb {

class Context;
struct Node;

// Kind order is part of the canonical order and of the serialisation format.
enum class Kind : uint8_t {
    Number = 0,
    Constant = 1,
    Symbol = 2,
    Call = 3,
    Pow = 4,
    Mul = 5,
    Add = 6,
    OrderedMul = 7,  // reserved for operator algebras (V1 §5.5)
    SuperMul = 8,    // reserved for supercommutative products
};

// Catalan: Catalan's constant G = beta(2) = 0.9159655941... (Mathematica Catalan, LaTeX G).
enum class ConstantId : uint8_t { Pi = 0, E = 1, EulerGamma = 2, Catalan = 3 };

// Symbol assumptions, closed under implication by normalize_assumptions().
enum Assumption : uint32_t {
    kReal = 1u << 0,
    kPositive = 1u << 1,
    kNegative = 1u << 2,
    kNonnegative = 1u << 3,
    kNonzero = 1u << 4,
    kInteger = 1u << 5,
};
uint32_t normalize_assumptions(uint32_t bits);  // throws AssumptionError

// ---------------------------------------------------------------- Expr handle

class Expr {
public:
    Expr() = default;
    explicit Expr(const Node* n);  // takes a new reference
    Expr(const Expr& o);
    Expr(Expr&& o) noexcept : n_(o.n_) { o.n_ = nullptr; }
    Expr& operator=(const Expr& o);
    Expr& operator=(Expr&& o) noexcept;
    ~Expr();  // inline below Context: drops the reference, disposing of the node at zero

    // Adopt a node whose reference count was already incremented for us.
    static Expr adopt(const Node* n) { Expr e; e.n_ = n; return e; }

    const Node* get() const { return n_; }
    const Node* operator->() const { return n_; }
    explicit operator bool() const { return n_ != nullptr; }
    bool operator==(const Expr& o) const { return n_ == o.n_; }
    bool operator!=(const Expr& o) const { return n_ != o.n_; }

    Kind kind() const;
    Context* ctx() const;
    uint64_t hash() const;

private:
    const Node* n_ = nullptr;
};

struct ExprPtrHash {
    size_t operator()(const Expr& e) const { return std::hash<const void*>()(e.get()); }
};
template <class V>
using ExprMap = std::unordered_map<Expr, V, ExprPtrHash>;
using ExprSet = std::unordered_set<Expr, ExprPtrHash>;

// ---------------------------------------------------------------- Function heads

enum class Builtin : uint8_t {
    None = 0,
    Exp, Log, Sin, Cos, Tan, Sinh, Cosh, Tanh,
    ASin, ACos, ATan, ASinh, ACosh, ATanh,
    Gamma, Zeta, PolyGamma, StieltjesGamma,
    // Complex projections, modulus and phase (GFX-CORE-001): not holomorphic; derivatives need a
    // real variable. arg is principal, in (-pi, pi]; arg(0) and atan2(0, 0) are undefined.
    Re, Im, Conjugate, Abs, Arg, ATan2,
    // Predicates (GFX-CORE-002): lt, le order real values (gt/ge are lt/le with the arguments
    // swapped), eq/ne compare; not; the Boolean values true(), false() (nullary, printed true/false).
    Lt, Le, Eq, Ne, Not, True, False,
    // Real scalar helpers (GFX-CORE-003): real arguments only; round is ties-to-even (as Mathematica's
    // Round), fractionalPart(x) = x - truncate(x), unitStep(0) = 1, sign is the real sign.
    Floor, Ceil, Truncate, Round, FractionalPart, Sign, UnitStep,
    // Special functions (GFX-CORE-008), as Mathematica: Bessel functions take (nu, z), ellipticK/E the
    // parameter m, expIntegralE (n, z); the Airy derivatives close Ai'' = z Ai.
    Erf, Erfc, BesselJ, BesselY, BesselI, BesselK, AiryAi, AiryBi, AiryAiPrime, AiryBiPrime, EllipticK, EllipticE,
    ExpIntegralEi, ExpIntegralE,
    // Elliptic integrals (integration plan P1), Mathematica's conventions: parameter m, amplitude phi;
    // ellipticE and ellipticPi exist with 1/2 and 2/3 arguments (complete and incomplete). Carlson's
    // symmetric forms R_F(x,y,z), R_D(x,y,z), R_J(x,y,z,p), R_C(x,y), R_G(x,y,z).
    EllipticF, EllipticEInc, EllipticPi, EllipticPiInc, CarlsonRF, CarlsonRD, CarlsonRJ, CarlsonRC, CarlsonRG,
    // Jacobi functions of (u, m) and Weierstrass functions of (u, g2, g3) (Mathematica WeierstrassP[u, {g2, g3}]).
    JacobiSN, JacobiCN, JacobiDN, JacobiAmplitude, WeierstrassP, WeierstrassPPrime, WeierstrassZeta, WeierstrassSigma,
    // rootSum(p, form, t): the sum of form over the roots t of the polynomial p (integration plan P4; t is bound,
    // Mathematica RootSum[Function[t, p], Function[t, form]]). Rules in integrate/rational.hpp.
    RootSum,
    // Special-function answers of integration (plan P7), as Mathematica: Si, Ci, Shi, Chi, li, erfi, the
    // normalized Fresnel S, C (sin(pi t^2/2)), and the polylogarithm PolyLog[s, z] (order first).
    SinIntegral, CosIntegral, SinhIntegral, CoshIntegral, LogIntegral, Erfi, FresnelS, FresnelC, PolyLog,
    // Hypergeometric functions (HG-01, docs/hypergeom-contract.md), Mathematica's names and principal values:
    // 0F1(b; z), 1F1(a; b; z), U(a, b, z), 2F1(a, b; c; z) and their regularized forms (divided by prod Gamma(b_j)).
    // The variadic pFq is the reserved head hypergeometricPFQ (Special::PFQ). Rules in hypergeom/heads.cpp.
    Hypergeometric0F1, Hypergeometric0F1Regularized, Hypergeometric1F1, Hypergeometric1F1Regularized, HypergeometricU,
    Hypergeometric2F1, Hypergeometric2F1Regularized,
    // Appell's double hypergeometric functions (Mathematica AppellF1..AppellF4, argument order as Mathematica):
    // F1(a, b1, b2, c, x, y), F2(a, b1, b2, c1, c2, x, y), F3(a1, a2, b1, b2, c, x, y), F4(a, b, c1, c2, x, y).
    // Rules in hypergeom/appell.cpp.
    AppellF1, AppellF2, AppellF3, AppellF4,
    // Reciprocal trigonometric and hyperbolic functions (Mathematica Sec, Csc, Cot, Sech, Csch, Coth): real heads
    // with their own derivatives and numerics; sec(x) is not rewritten to 1/cos(x) at L0 (integrate does it).
    Sec, Csc, Cot, Sech, Csch, Coth,
    // Legendre functions, Mathematica's LegendreP/LegendreQ: (n, z), (n, m, z) and (n, m, type, z), type 1 (default),
    // 2 (Ferrers, cuts (-inf, -1) and (1, inf)) or 3 (Hobson, cut (-inf, 1)). Arb's acb_hypgeom_legendre_p/q.
    LegendreP, LegendreP3, LegendreP4, LegendreQ, LegendreQ3, LegendreQ4,
    HarmonicNumber, HarmonicNumber2, HurwitzZeta, BarnesG, EllipticTheta2, EllipticTheta, StieltjesGamma2,
    // Weber's parabolic cylinder function D_nu(z) (Mathematica ParabolicCylinderD[nu, z]; DLMF 12: D_nu = U(-nu-1/2, .)).
    ParabolicCylinderD,
    // The upper incomplete gamma function Gamma(a, z) (Mathematica Gamma[a, z]; the one-argument Gamma is the complete
    // one) and the regularized Q(a, z) = Gamma(a, z)/Gamma(a) (GammaRegularized[a, z]); principal branch, cut z in
    // (-inf, 0]. Gamma[a, z0, z1] is read as Gamma(a, z0) - Gamma(a, z1).
    GammaUpper, GammaRegularized,
    // The Lambert W function (Mathematica ProductLog[z], ProductLog[k, z]): w exp(w) = z on branch k; the principal
    // branch has its cut on (-inf, -1/e]. Arb's acb_lambertw.
    ProductLog, ProductLog2,
};

// The reserved variadic heads (audit A5): typed identities instead of name comparisons. Their
// rules (L0, derivatives) live in the domain modules and are found through expr/traits.hpp.
// PFQ, PFQRegularized: hypergeometricPFQ(p, q, a1..ap, b1..bq, z) and its regularized form (HG-01; the layout
// p, q, a..., b..., z is version 1 of the head in CBOR and FacetIR).
// PFQDerivative: hypergeometricPFQDerivative(p, q, m1..mp, n1..nq, a1..ap, b1..bq, z), parameter derivatives of pFq
// (HG4, hypergeom/derivative.hpp).
// SVHPL, SVMPL: single-valued HPLs svhpl(z, a...) and svmpl(z, a...); ZSum: nested sums zSum(n, b...)
// (polylog/svhpl.hpp). SSum, SSumEven, SSumOdd: harmonic sums sSum(n, a...) and their continuations (polylog/ssum.hpp).
enum class Special : uint8_t { None = 0, NCMul, Eta, MZV, HPL, MPL, And, Or, Piecewise, Min, Max, PFQ, PFQRegularized,
                               PFQDerivative, SVHPL, SVMPL, ZSum, SSum, SSumEven, SSumOdd };

// A declared function head. Heads are declarations: owned by their context,
// never freed, and identified by (name, arity) or by (base head, orders) for
// derivative heads Derivative[n1, ..., nk][f].
struct Head {
    std::string name;          // native name ("sin", "f"); for derivatives, the base name
    int arity = 1;
    Builtin builtin = Builtin::None;
    Special special = Special::None;
    const Head* base = nullptr;  // non-null for derivative heads
    std::vector<int> orders;     // derivative orders per argument
    uint64_t hash = 0;
    std::string key;             // unique key within the context

    bool is_derivative() const { return base != nullptr; }
};

Special special_from_name(const std::string& name);  // the reserved variadic heads
const char* builtin_mathematica_name(Builtin b);
const char* builtin_native_name(Builtin b);
Builtin builtin_from_native(const std::string& name);
// The built-in of that name and arity (names may be shared by arity: ellipticE(m), ellipticE(phi, m));
// a name with no entry of that arity gives its first entry (so the arity error is reported).
Builtin builtin_from_native(const std::string& name, int arity);
Builtin builtin_from_mathematica(const std::string& name);
int builtin_arity(Builtin b);
// The reserved variadic heads ncmul, eta, mzv, hpl, mpl (declared with arity -1 only).
bool is_variadic_head_name(const std::string& name);

// ---------------------------------------------------------------- Nodes

struct Node {
    mutable std::atomic<uint32_t> rc{1};
    const Kind kind;
    uint64_t hash = 0;
    Context* ctx = nullptr;

    explicit Node(Kind k) : kind(k) {}
    virtual ~Node() = default;
};

struct NumberNode final : Node {
    Num value;
    explicit NumberNode(Num v) : Node(Kind::Number), value(std::move(v)) {}
};

struct ConstantNode final : Node {
    ConstantId id;
    explicit ConstantNode(ConstantId i) : Node(Kind::Constant), id(i) {}
};

struct SymbolNode final : Node {
    std::string name;
    uint32_t assumptions;
    SymbolNode(std::string n, uint32_t a) : Node(Kind::Symbol), name(std::move(n)), assumptions(a) {}
};

struct CallNode final : Node {
    const Head* head;
    std::vector<Expr> args;
    CallNode(const Head* h, std::vector<Expr> a) : Node(Kind::Call), head(h), args(std::move(a)) {}
};

struct PowNode final : Node {
    Expr base, exp;
    PowNode(Expr b, Expr e) : Node(Kind::Pow), base(std::move(b)), exp(std::move(e)) {}
};

// coeff * prod(factors); factors are atoms or Pow nodes with distinct bases,
// sorted by (base, exponent). Never a single factor with coeff 1. The result
// depends only on the multiset of flattened factors (no distribution).
struct MulNode final : Node {
    Num coeff;
    std::vector<Expr> factors;
    MulNode(Num c, std::vector<Expr> f) : Node(Kind::Mul), coeff(std::move(c)), factors(std::move(f)) {}
};

// constant + sum(coeffs[i] * terms[i]); terms are non-numeric, never Add, never
// a Mul with coeff != 1; distinct and sorted canonically. Numeric multiples of
// sums are flattened, so the result depends only on the multiset of terms.
struct AddNode final : Node {
    Num constant;
    std::vector<Num> coeffs;
    std::vector<Expr> terms;
    AddNode(Num c, std::vector<Num> k, std::vector<Expr> t)
        : Node(Kind::Add), constant(std::move(c)), coeffs(std::move(k)), terms(std::move(t)) {}
};

template <class T>
inline const T& as(const Expr& e) { return static_cast<const T&>(*e.get()); }

inline Kind Expr::kind() const { return n_->kind; }
inline Context* Expr::ctx() const { return n_->ctx; }
inline uint64_t Expr::hash() const { return n_->hash; }

// ---------------------------------------------------------------- Context

struct ContextSettings {
    long characteristic = 0;
    std::map<std::string, std::string> conventions;  // no silent defaults (PLAN-V4 §3.6)
};

// Lock of an interning shard: a test-and-test-and-set spin lock. The critical sections are a few probes of a
// hash table, so the uncontended cost (one atomic exchange, inline) matters; std::mutex went through
// pthread_mutex_lock/unlock. Waiters yield after a short spin (lock_slow).
class ShardLock {
public:
    void lock() noexcept {
        if (flag_.exchange(true, std::memory_order_acquire)) lock_slow();
    }
    void unlock() noexcept { flag_.store(false, std::memory_order_release); }

private:
    void lock_slow() noexcept;
    std::atomic<bool> flag_{false};
};

// Storage of interned nodes: free blocks per size class (16-byte steps), kept by an interning shard and used under
// its lock. A dead node's block goes back to its shard (the shard of its hash, the one it was allocated from) and
// is reused by the next node created there, so creating and freeing nodes rarely reaches malloc. At most kCap
// blocks per class are kept; beyond that they are freed. Builds with AddressSanitizer keep none (every block goes
// back to the allocator, so use after free is still detected).
class NodePool {
public:
    static constexpr size_t kGrain = 16, kClasses = 8, kCap = 128;
    void* allocate(size_t bytes);
    void release(void* p, size_t bytes) noexcept;

private:
    struct Free { Free* next; };
    Free* head_[kClasses] = {};
    uint32_t count_[kClasses] = {};
};

// Immutable context: settings plus the interning tables and declarations.
// Contexts are registered by content and live for the whole process, so
// context(settings) is idempotent and nodes never outlive their context.
class Context {
public:
    static Context* get(const ContextSettings& s);
    static Context* default_context();

    const ContextSettings& settings() const { return settings_; }
    const std::string& id() const { return id_; }
    uint64_t id_hash() const { return id_hash_; }

    // Interning: returns the canonical node equal to `cand`, consuming it.
    Expr intern(std::unique_ptr<Node> cand);
    Expr intern_number(Num value);  // stack lookup; allocate only on a miss
    // Interning without a candidate node: the key (kind, children, payload) is hashed and looked up first, and a
    // node is created, from the shard's free blocks, only when no equal node exists. The vector arguments are
    // moved into the node on a miss; the overloads taking const references copy them only then. The node is
    // built exactly as given (no L0 rules: the builders in build.cpp apply them).
    Expr make_pow(const Expr& base, const Expr& exp);
    Expr make_call(const Head* head, std::vector<Expr>&& args);
    Expr make_call(const Head* head, const std::vector<Expr>& args);
    Expr make_mul(Num&& coeff, std::vector<Expr>&& factors);
    Expr make_mul(const Num& coeff, const std::vector<Expr>& factors);
    Expr make_add(Num&& constant, std::vector<Num>&& coeffs, std::vector<Expr>&& terms);
    Expr make_symbol(const std::string& name, uint32_t assumptions);
    Expr make_constant(ConstantId id);
    void dispose(const Node* n);  // called when a node's refcount reaches zero
    size_t live_nodes() const;
    struct InternStats { size_t nodes=0, buckets=0, used=0, max_chain=0;
        size_t integer_nodes=0, integer_slots=0, integer_max_probe=0; };
    InternStats interning_stats() const;  // read-only profiling, outside timed work

    // Declarations.
    const Head* function(const std::string& name, int arity);  // idempotent
    const Head* builtin(Builtin b) {
        // heads are immortal: after the first declaration a lock-free array lookup
        if (const Head* h = builtin_cache_[(uint8_t)b].load(std::memory_order_acquire)) return h;
        return declare_builtin(b);
    }
    const Head* derivative(const Head* base, const std::vector<int>& orders);
    const Head* find_function(const std::string& name, int arity) const;

    // Frequently used numbers, held permanently.
    const Expr& zero() const { return zero_; }
    const Expr& one() const { return one_; }
    const Expr& minus_one() const { return minus_one_; }
    const Expr& half() const { return half_; }
    // The internal base E of exponentials in products (exp(a) = E^a while a product is built; never a result).
    const Expr& e_base() const { return e_base_; }

private:
    explicit Context(ContextSettings s);
    void really_dispose(const Node* n);
    const Head* declare_builtin(Builtin b);
    // The node equal to the key (hash, match), else the one create(memory) builds in a block of `bytes`.
    template <class Match, class Create>
    Expr find_or_create(uint64_t hash, size_t bytes, Match&& match, Create&& create);

    static constexpr size_t kShards = 64;
    // One cache line per shard (no false sharing of the locks); the free blocks, used only when a node is created
    // or destroyed, are kept apart (pools_[i] belongs to shards_[i] and is guarded by its lock).
    struct alignas(128) Shard {
        mutable ShardLock mu;
        NodeSet<Node> table;
        IntegerInternTable integers;
    };

    ContextSettings settings_;
    std::string id_;
    uint64_t id_hash_ = 0;
    std::unique_ptr<Shard[]> shards_;
    std::unique_ptr<NodePool[]> pools_;
    mutable std::mutex heads_mu_;
    std::map<std::string, std::unique_ptr<Head>> heads_;
    std::atomic<const Head*> builtin_cache_[256] = {};
    Expr zero_, one_, minus_one_, half_, e_base_;
};

// Reference counting, inline (copies and destructions of handles are the most frequent kernel operations).
inline Expr::Expr(const Node* n) : n_(n) {
    if (n_) n_->rc.fetch_add(1, std::memory_order_relaxed);
}
inline Expr::Expr(const Expr& o) : n_(o.n_) {
    if (n_) n_->rc.fetch_add(1, std::memory_order_relaxed);
}
inline Expr& Expr::operator=(const Expr& o) {
    if (o.n_) o.n_->rc.fetch_add(1, std::memory_order_relaxed);
    const Node* old = n_;
    n_ = o.n_;
    if (old && old->rc.fetch_sub(1, std::memory_order_acq_rel) == 1) old->ctx->dispose(old);
    return *this;
}
inline Expr& Expr::operator=(Expr&& o) noexcept {
    if (this != &o) {
        const Node* old = n_;
        n_ = o.n_;
        o.n_ = nullptr;
        if (old && old->rc.fetch_sub(1, std::memory_order_acq_rel) == 1) old->ctx->dispose(old);
    }
    return *this;
}
inline Expr::~Expr() {
    if (n_ && n_->rc.fetch_sub(1, std::memory_order_acq_rel) == 1) n_->ctx->dispose(n_);
}

void check_same_context(const Expr& a, const Expr& b);

// ---------------------------------------------------------------- Builders (L0)

Expr number(Context* ctx, Num v);
Expr integer(Context* ctx, long v);
Expr imaginary_unit(Context* ctx);
Expr constant(Context* ctx, ConstantId id);
Expr symbol(Context* ctx, const std::string& name, uint32_t assumptions = 0);
bool valid_identifier(const std::string& name);  // [A-Za-z][A-Za-z0-9]*, Greek/Latin letters too (Facet §4.2.1)
// True when e is known to be real (real numbers, real-assumed symbols, projections, real functions of them).
bool is_known_real(const Expr& e, int depth = 0);
Expr add(Context* ctx, const std::vector<Expr>& args);
Expr mul(Context* ctx, const std::vector<Expr>& args);
Expr add(Context* ctx, std::initializer_list<Expr> args);  // add(ctx, {a, b}) without a temporary vector
Expr mul(Context* ctx, std::initializer_list<Expr> args);
Expr pow(const Expr& base, const Expr& exp);
Expr call(const Head* head, const std::vector<Expr>& args, Context* ctx);

Expr add(const Expr& a, const Expr& b);
Expr sub(const Expr& a, const Expr& b);
Expr mul(const Expr& a, const Expr& b);
Expr div(const Expr& a, const Expr& b);
Expr neg(const Expr& a);
Expr pow_si(const Expr& base, long e);
Expr scale(const Num& c, const Expr& e);
// constant + sum(coeffs[i] * terms[i]) in canonical form; the terms may be arbitrary expressions.
Expr add_weighted(Context* ctx, const Num& constant, const std::vector<Num>& coeffs, const std::vector<Expr>& terms);

// Trusted constructors for kernels that already produce L0 form (e.g. the
// polynomial back-conversion). The caller guarantees the invariants stated
// on MulNode and AddNode: factors sorted by compare_factors with distinct
// bases; terms sorted by compare_terms, distinct, non-numeric, coefficients
// nonzero. Nothing is checked.
Expr make_mul_l0(Context* ctx, Num coeff, std::vector<Expr> factors);
Expr make_add_l0(Context* ctx, Num constant, std::vector<Num> coeffs, std::vector<Expr> terms);

// Rebuild a node of the same kind and payload over new children (applies L0).
// Children are in the order given by children().
std::vector<Expr> children(const Expr& e);
Expr rebuild(const Expr& e, const std::vector<Expr>& kids);

// Canonical total order (PLAN-V4 §3.1 rule 4): depends only on structure,
// names and values, never on addresses, hashes or declaration counters.
int compare(const Expr& a, const Expr& b);
int compare_heads(const Head* a, const Head* b);
int compare_factors(const Expr& f, const Expr& g);  // Mul factors: by base, then exponent
int compare_terms(const Expr& a, const Expr& b);    // Add terms: graded lex, highest degree first
// compare_terms for two terms already known to have the same total degree.
int compare_terms_same_degree(const Expr& a, const Expr& b);

// Small helpers.
inline bool is_number(const Expr& e) { return e.kind() == Kind::Number; }
inline const Num& num_of(const Expr& e) { return as<NumberNode>(e).value; }
bool is_integer_number(const Expr& e);
bool is_zero(const Expr& e);
bool is_one(const Expr& e);
// Split a Mul factor into (base, exponent); exp(a) splits as (E, a).
std::pair<Expr, Expr> split_power(const Expr& f);
// Split an Add term into (numeric coefficient, rest).
std::pair<Num, Expr> split_coeff(const Expr& t);

}  // namespace wolfsymb
