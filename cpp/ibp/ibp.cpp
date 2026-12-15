#include "ibp/ibp.hpp"
#include "core/cite.hpp"

#include <algorithm>
#include <atomic>
#include <functional>
#include <map>
#include <set>
#include <string>
#include <unordered_map>

#include <flint/fmpq.h>
#include <flint/fmpq_mat.h>
#include <flint/fmpz.h>
#include <flint/nmod_mat.h>
#include <flint/ulong_extras.h>

#include "core/deadline.hpp"
#include "core/error.hpp"
#include "core/pool.hpp"
#include "core/threads.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "poly/poly.hpp"

namespace wolfsymb {
namespace ibp {

namespace {

// ---------------------------------------------------------------- modular arithmetic

struct Zp {
    ulong p, pinv;
    explicit Zp(ulong prime) : p(prime), pinv(n_preinvert_limb(prime)) {}
    ulong add(ulong a, ulong b) const { return n_addmod(a, b, p); }
    ulong sub(ulong a, ulong b) const { return n_submod(a, b, p); }
    ulong mul(ulong a, ulong b) const { return n_mulmod2_preinv(a, b, p, pinv); }
    ulong inv(ulong a) const { return n_invmod(a, p); }
    ulong neg(ulong a) const { return a ? p - a : 0; }
    ulong of(const Num& q) const {  // a rational number mod p (throws on a bad prime)
        if (!q.is_real()) throw UnsupportedDomainError("ibp: complex kinematic values are not supported");
        ulong n = fmpz_fdiv_ui(fmpq_numref(q.re()), p), d = fmpz_fdiv_ui(fmpq_denref(q.re()), p);
        if (d == 0) throw Error("InternalError", "E_INTERNAL", "ibp: unlucky prime");
        return mul(n, inv(d));
    }
    ulong of_si(long v) const { return v >= 0 ? (ulong)v % p : neg((ulong)(-v) % p); }
};

// ---------------------------------------------------------------- the family

Num num_value(const Expr& e, const char* what) {
    if (e.kind() != Kind::Number || !num_of(e).is_real())
        throw UnsupportedDomainError(std::string("ibp: ") + what + " must be rational numbers in this version (got " +
                                     print_text(e, "surface") + ")");
    return num_of(e);
}

// A value linear in the kinematic symbols: c + Σ_k a_k s_k.
struct Lin {
    Num c;
    std::map<int, Num> a;
    Lin() = default;
    Lin(const Num& v) : c(v) {}
    bool is_zero() const {
        if (!c.is_zero()) return false;
        for (auto& [k, v] : a)
            if (!v.is_zero()) return false;
        return true;
    }
    Lin& operator+=(const Lin& o) {
        c += o.c;
        for (auto& [k, v] : o.a) a[k] += v;
        return *this;
    }
    friend Lin operator*(const Num& f, const Lin& l) {
        Lin r;
        r.c = f * l.c;
        for (auto& [k, v] : l.a) r.a[k] = f * v;
        return r;
    }
    friend Lin operator+(Lin x, const Lin& y) { x += y; return x; }
    friend Lin operator-(Lin x, const Lin& y) { x += Num(-1) * y; return x; }
};

struct Family {
    int L = 0, E = 0, N = 0, M = 0;
    std::vector<Expr> syms;                        // kinematic symbols (masses, invariants)
    std::vector<std::vector<std::vector<Num>>> Q;  // Q[b][x][y], momenta 0..L-1 loop, L.. external
    std::vector<Lin> c;                            // constants of D_b
    std::vector<std::vector<Lin>> ee;              // p_e . p_f
    // q_j . ∂_{k_i} D_b = Σ_a K[i][j][b][a] D_a + K0[i][j][b]
    std::vector<std::vector<std::vector<std::vector<Num>>>> K;
    std::vector<std::vector<std::vector<Lin>>> K0;
    // scalar products (x, y) with a loop momentum, and SP_s = Σ_a Mi[s][a] (D_a - cst_a)
    std::vector<std::pair<int, int>> sp;
    std::vector<std::vector<int>> spi;
    std::vector<std::vector<Num>> Mi;
    std::vector<Lin> cst;
    Expr expr(Context* ctx, const Lin& l) const {
        std::vector<Expr> parts{number(ctx, l.c)};
        for (auto& [k, v] : l.a) parts.push_back(mul(number(ctx, v), syms[(size_t)k]));
        return add(ctx, parts);
    }
};

// A kinematic value: a rational number or a linear form in symbols.
Lin lin_value(const Expr& e, std::vector<Expr>& syms, const char* what) {
    if (e.kind() == Kind::Number) return Lin(num_value(e, what));
    for (const Expr& n : postorder(e))
        if (n.kind() == Kind::Symbol && std::find(syms.begin(), syms.end(), n) == syms.end()) syms.push_back(n);
    Lin out;
    for (auto& [ex, co] : coefficients(expand(e), syms)) {
        long deg = 0;
        int which = -1;
        for (size_t k = 0; k < ex.size(); ++k)
            if (ex[k]) { deg += ex[k]; which = (int)k; }
        Num v = num_value(co, what);
        if (deg == 0) out.c += v;
        else if (deg == 1) out.a[which] += v;
        else throw UnsupportedDomainError(std::string("ibp: ") + what + " must be linear in the symbols (got " +
                                          print_text(e, "surface") + "; use a symbol for m^2)");
    }
    return out;
}

Family build_family(const FamilySpec& spec) {
    Family F;
    F.L = (int)spec.loop.size();
    F.E = (int)spec.external.size();
    F.N = (int)spec.propagators.size();
    F.M = F.L + F.E;
    if (F.L == 0) throw UnsupportedDomainError("ibp: no loop momenta");
    const int nsp = F.L * (F.L + 1) / 2 + F.L * F.E;
    if (F.N != nsp)
        throw UnsupportedDomainError("ibp: " + std::to_string(nsp) + " propagators are needed (L(L+1)/2 + L E, irreducible "
                                     "numerators included), " + std::to_string(F.N) + " given");
    if (F.N > 30) throw UnsupportedDomainError("ibp: at most 30 propagators");
    std::vector<Expr> mom = spec.loop;
    mom.insert(mom.end(), spec.external.begin(), spec.external.end());
    F.ee.assign((size_t)F.E, std::vector<Lin>((size_t)F.E));
    std::vector<std::vector<bool>> have((size_t)F.E, std::vector<bool>((size_t)F.E, false));
    for (auto& [e, f, v] : spec.kinematics) {
        if (e < 0 || f < 0 || e >= F.E || f >= F.E) throw UnsupportedDomainError("ibp: kinematics index out of range");
        F.ee[(size_t)e][(size_t)f] = F.ee[(size_t)f][(size_t)e] = lin_value(v, F.syms, "kinematic invariants");
        have[(size_t)e][(size_t)f] = have[(size_t)f][(size_t)e] = true;
    }
    for (int e = 0; e < F.E; ++e)
        for (int f = e; f < F.E; ++f)
            if (!have[(size_t)e][(size_t)f])
                throw UnsupportedDomainError("ibp: the product " + print_text(spec.external[(size_t)e], "surface") + "." +
                                             print_text(spec.external[(size_t)f], "surface") + " is not given");
    F.Q.assign((size_t)F.N, std::vector<std::vector<Num>>((size_t)F.M, std::vector<Num>((size_t)F.M)));
    F.c.assign((size_t)F.N, Lin(Num(0)));
    for (int b = 0; b < F.N; ++b) {
        for (auto& [ex, co] : coefficients(expand(spec.propagators[(size_t)b]), mom)) {
            long deg = 0;
            for (long v : ex) deg += v;
            if (deg == 0) { F.c[(size_t)b] = lin_value(co, F.syms, "masses"); continue; }
            Num v = num_value(co, "propagator coefficients");
            if (deg != 2) throw UnsupportedDomainError("ibp: propagators must be quadratic in the momenta");
            int x = -1, y = -1;
            for (int t = 0; t < F.M; ++t)
                for (long k = 0; k < ex[(size_t)t]; ++k) (x < 0 ? x : y) = t;
            if (x == y) F.Q[(size_t)b][(size_t)x][(size_t)x] += v;
            else {
                F.Q[(size_t)b][(size_t)x][(size_t)y] += v / Num(2);
                F.Q[(size_t)b][(size_t)y][(size_t)x] += v / Num(2);
            }
        }
    }
    // scalar products with a loop momentum: (x, y), x < L, y >= x
    std::vector<std::pair<int, int>> sp;
    std::vector<std::vector<int>> spi((size_t)F.M, std::vector<int>((size_t)F.M, -1));
    for (int x = 0; x < F.L; ++x)
        for (int y = x; y < F.M; ++y) {
            spi[(size_t)x][(size_t)y] = spi[(size_t)y][(size_t)x] = (int)sp.size();
            sp.push_back({x, y});
        }
    // D_b = Σ_s Mm[b][s] SP_s + cst[b]
    std::vector<Lin> cst((size_t)F.N);
    fmpq_mat_t Mm, Mi;
    fmpq_mat_init(Mm, F.N, F.N);
    fmpq_mat_init(Mi, F.N, F.N);
    for (int b = 0; b < F.N; ++b) {
        cst[(size_t)b] = F.c[(size_t)b];
        for (int x = 0; x < F.M; ++x)
            for (int y = 0; y < F.M; ++y) {
                const Num& q = F.Q[(size_t)b][(size_t)x][(size_t)y];
                if (q.is_zero()) continue;
                if (x >= F.L && y >= F.L) { cst[(size_t)b] += q * F.ee[(size_t)(x - F.L)][(size_t)(y - F.L)]; continue; }
                int s = spi[(size_t)x][(size_t)y];
                fmpq_add(fmpq_mat_entry(Mm, b, s), fmpq_mat_entry(Mm, b, s), q.re());
            }
    }
    if (!fmpq_mat_inv(Mi, Mm)) {
        fmpq_mat_clear(Mm);
        fmpq_mat_clear(Mi);
        throw UnsupportedDomainError("ibp: the propagators do not form a basis of the scalar products (add irreducible "
                                     "numerators or remove linearly dependent propagators)");
    }
    fmpq_t zero;
    fmpq_init(zero);
    auto mi = [&](int s, int a) { return Num(fmpq_mat_entry(Mi, s, a), zero); };
    F.K.assign((size_t)F.L, std::vector<std::vector<std::vector<Num>>>((size_t)F.M));
    F.K0.assign((size_t)F.L, std::vector<std::vector<Lin>>((size_t)F.M));
    for (int i = 0; i < F.L; ++i)
        for (int j = 0; j < F.M; ++j) {
            auto& K = F.K[(size_t)i][(size_t)j];
            auto& K0 = F.K0[(size_t)i][(size_t)j];
            K.assign((size_t)F.N, std::vector<Num>((size_t)F.N));
            K0.assign((size_t)F.N, Lin(Num(0)));
            for (int b = 0; b < F.N; ++b) {
                // q_j . ∂_{k_i} D_b = 2 Σ_y Q_b[i][y] (m_j . m_y)
                std::vector<Num> spc((size_t)sp.size());
                Lin k0(Num(0));
                for (int y = 0; y < F.M; ++y) {
                    Num q = F.Q[(size_t)b][(size_t)i][(size_t)y] * Num(2);
                    if (q.is_zero()) continue;
                    if (j >= F.L && y >= F.L) k0 += q * F.ee[(size_t)(j - F.L)][(size_t)(y - F.L)];
                    else spc[(size_t)spi[(size_t)j][(size_t)y]] += q;
                }
                // SP_s = Σ_a Mi[s][a] (D_a - cst_a)
                for (size_t s = 0; s < sp.size(); ++s) {
                    if (spc[s].is_zero()) continue;
                    for (int a = 0; a < F.N; ++a) {
                        Num w = spc[s] * mi((int)s, a);
                        if (w.is_zero()) continue;
                        K[(size_t)b][(size_t)a] += w;
                        k0 = k0 - w * cst[(size_t)a];
                    }
                }
                K0[(size_t)b] = k0;
            }
        }
    F.sp = sp;
    F.spi = spi;
    F.cst = cst;
    F.Mi.assign(sp.size(), std::vector<Num>((size_t)F.N));
    for (size_t s2 = 0; s2 < sp.size(); ++s2)
        for (int a = 0; a < F.N; ++a) F.Mi[s2][(size_t)a] = mi((int)s2, a);
    fmpq_clear(zero);
    fmpq_mat_clear(Mm);
    fmpq_mat_clear(Mi);
    return F;
}

// ---------------------------------------------------------------- Symanzik polynomials and zero sectors

std::pair<Expr, Expr> symanzik_of(const Family& F, const std::vector<Expr>& x) {
    Context* ctx = x[0].ctx();
    const int L = F.L;
    auto zeroE = ctx->zero();
    std::vector<std::vector<Expr>> A((size_t)L, std::vector<Expr>((size_t)L, zeroE));
    std::vector<std::vector<Expr>> beta((size_t)L, std::vector<Expr>((size_t)F.E, zeroE));
    std::vector<Expr> Cparts;
    for (int b = 0; b < F.N; ++b) {
        const Expr& xb = x[(size_t)b];
        for (int l = 0; l < L; ++l) {
            for (int l2 = 0; l2 < L; ++l2) {
                const Num& q = F.Q[(size_t)b][(size_t)l][(size_t)l2];
                if (!q.is_zero()) A[(size_t)l][(size_t)l2] = add(A[(size_t)l][(size_t)l2], mul(number(ctx, q), xb));
            }
            for (int e = 0; e < F.E; ++e) {
                const Num& q = F.Q[(size_t)b][(size_t)l][(size_t)(L + e)];
                if (!q.is_zero()) beta[(size_t)l][(size_t)e] = add(beta[(size_t)l][(size_t)e], mul(number(ctx, q), xb));
            }
        }
        Lin cb = F.c[(size_t)b];
        for (int e = 0; e < F.E; ++e)
            for (int f = 0; f < F.E; ++f) cb += F.Q[(size_t)b][(size_t)(L + e)][(size_t)(L + f)] * F.ee[(size_t)e][(size_t)f];
        if (!cb.is_zero()) Cparts.push_back(mul(F.expr(ctx, cb), xb));
    }
    Expr C = add(ctx, Cparts);
    // determinant and adjugate by cofactors (L is small)
    std::function<Expr(const std::vector<std::vector<Expr>>&)> det = [&](const std::vector<std::vector<Expr>>& m) -> Expr {
        size_t n = m.size();
        if (n == 0) return ctx->one();
        if (n == 1) return m[0][0];
        std::vector<Expr> parts;
        for (size_t c0 = 0; c0 < n; ++c0) {
            std::vector<std::vector<Expr>> minor;
            for (size_t r = 1; r < n; ++r) {
                std::vector<Expr> row;
                for (size_t cc = 0; cc < n; ++cc)
                    if (cc != c0) row.push_back(m[r][cc]);
                minor.push_back(row);
            }
            Expr t = mul(m[0][c0], det(minor));
            parts.push_back(c0 % 2 ? neg(t) : t);
        }
        return expand(add(ctx, parts));
    };
    Expr U = det(A);
    // F = Σ_{l,l'} adj(A)_{l l'} (J_l . J_l') - C U,  J_l = Σ_e β_{l e} p_e
    std::vector<Expr> fparts{neg(mul(C, U))};
    for (int l = 0; l < L; ++l)
        for (int l2 = 0; l2 < L; ++l2) {
            // adj(A)_{l l2} = (-1)^(l+l2) det(A without row l2, column l)
            std::vector<std::vector<Expr>> minor;
            for (int r = 0; r < L; ++r) {
                if (r == l2) continue;
                std::vector<Expr> row;
                for (int cc = 0; cc < L; ++cc)
                    if (cc != l) row.push_back(A[(size_t)r][(size_t)cc]);
                minor.push_back(row);
            }
            Expr adj = det(minor);
            if ((l + l2) % 2) adj = neg(adj);
            std::vector<Expr> jj;
            for (int e = 0; e < F.E; ++e)
                for (int f = 0; f < F.E; ++f)
                    if (!F.ee[(size_t)e][(size_t)f].is_zero())
                        jj.push_back(mul(ctx, {F.expr(ctx, F.ee[(size_t)e][(size_t)f]), beta[(size_t)l][(size_t)e],
                                               beta[(size_t)l2][(size_t)f]}));
            fparts.push_back(mul(adj, add(ctx, jj)));
        }
    return {U, expand(add(ctx, fparts))};
}

struct ZeroTester {
    std::vector<std::vector<long>> monos;  // exponent vectors of U and F
    std::map<unsigned, bool> memo;
    bool zero(unsigned mask, int N) {
        auto it = memo.find(mask);
        if (it != memo.end()) return it->second;
        std::vector<int> vars;
        for (int b = 0; b < N; ++b)
            if (mask >> b & 1u) vars.push_back(b);
        std::vector<const std::vector<long>*> kept;
        for (auto& m : monos) {
            bool ok = true;
            for (int b = 0; b < N && ok; ++b)
                if (!(mask >> b & 1u) && m[(size_t)b]) ok = false;
            if (ok) kept.push_back(&m);
        }
        bool z;
        if (kept.empty() || vars.empty()) {
            z = true;
        } else {
            // Σ_b c_b α_b = 1 for every kept monomial α: solvable <=> scaleless (Lee–Pomeransky)
            slong R = (slong)kept.size(), Cn = (slong)vars.size();
            fmpq_mat_t A;
            fmpq_mat_init(A, R, Cn + 1);
            for (slong r = 0; r < R; ++r) {
                for (slong c = 0; c < Cn; ++c) fmpq_set_si(fmpq_mat_entry(A, r, c), (*kept[(size_t)r])[(size_t)vars[(size_t)c]], 1);
                fmpq_set_si(fmpq_mat_entry(A, r, Cn), 1, 1);
            }
            slong rank = fmpq_mat_rref(A, A);
            z = true;
            for (slong r = 0; r < rank && z; ++r) {
                bool lead_aug = true;
                for (slong c = 0; c < Cn; ++c)
                    if (!fmpq_is_zero(fmpq_mat_entry(A, r, c))) { lead_aug = false; break; }
                if (lead_aug) z = false;  // a row 0 = 1: inconsistent
            }
            fmpq_mat_clear(A);
        }
        memo.emplace(mask, z);
        return z;
    }
};

// Sector symmetries (Pak 1111.0868; LiteRed): a bijection σ from the propagators of sector S to those of S' with
// U_S'(σx) = U_S(x) and F_S'(σx) = F_S(x) gives I(a) = I(σa) for integrals without numerators.
struct SymFinder {
    using PolyMap = std::map<std::vector<long>, Expr>;
    PolyMap U, F;
    int N;
    std::map<unsigned, std::pair<PolyMap, PolyMap>> restricted;
    const std::pair<PolyMap, PolyMap>& of(unsigned mask) {
        auto it = restricted.find(mask);
        if (it != restricted.end()) return it->second;
        auto keep = [&](const PolyMap& P) {
            PolyMap out;
            for (auto& [e, c] : P) {
                bool ok = true;
                for (int b = 0; b < N && ok; ++b)
                    if (!(mask >> b & 1u) && e[(size_t)b]) ok = false;
                if (ok) out.emplace(e, c);
            }
            return out;
        };
        return restricted.emplace(mask, std::make_pair(keep(U), keep(F))).first->second;
    }
    // a cheap invariant: sizes and the sorted multiset of coefficients
    std::string signature(unsigned mask) {
        auto& [u, f] = of(mask);
        std::vector<std::string> cu, cf;
        for (auto& [e, c] : u) cu.push_back(print_text(c, "surface"));
        for (auto& [e, c] : f) cf.push_back(print_text(c, "surface"));
        std::sort(cu.begin(), cu.end());
        std::sort(cf.begin(), cf.end());
        std::string sig = std::to_string(__builtin_popcount(mask)) + "|";
        for (auto& x : cu) sig += x + ",";
        sig += "|";
        for (auto& x : cf) sig += x + ",";
        return sig;
    }
    bool maps(unsigned S, unsigned T, const std::vector<int>& from, const std::vector<int>& to) {
        auto& [us, fs] = of(S);
        auto& [ut, ft] = of(T);
        if (us.size() != ut.size() || fs.size() != ft.size()) return false;
        auto check = [&](const PolyMap& a, const PolyMap& b) {
            std::vector<long> e2((size_t)N);
            for (auto& [e, c] : a) {
                std::fill(e2.begin(), e2.end(), 0);
                for (size_t i = 0; i < from.size(); ++i) e2[(size_t)to[i]] = e[(size_t)from[i]];
                auto it = b.find(e2);
                if (it == b.end() || !(it->second == c)) return false;
            }
            return true;
        };
        return check(us, ut) && check(fs, ft);
    }
    // all bijections S -> T preserving U and F (at most `cap`)
    std::vector<std::vector<int>> bijections(unsigned S, unsigned T, size_t cap = 64) {
        std::vector<int> from, to;
        for (int b = 0; b < N; ++b) {
            if (S >> b & 1u) from.push_back(b);
            if (T >> b & 1u) to.push_back(b);
        }
        std::vector<std::vector<int>> out;
        if (from.size() != to.size() || from.size() > 8) return out;
        std::sort(to.begin(), to.end());
        do {
            check_deadline();
            if (maps(S, T, from, to)) {
                std::vector<int> sigma((size_t)N, -1);
                for (size_t i = 0; i < from.size(); ++i) sigma[(size_t)from[i]] = to[i];
                out.push_back(sigma);
                if (out.size() >= cap) break;
            }
        } while (std::next_permutation(to.begin(), to.end()));
        return out;
    }
};

// ---------------------------------------------------------------- loop-momentum maps for sector symmetries

using QMat = std::vector<std::vector<Num>>;

// A quadratic form q (M x M) plus a constant written back in the propagators: Σ_a W[a] D_a + w.
void decompose(const Family& F, const QMat& Q, const Lin& c, std::vector<Num>& W, Lin& w) {
    std::vector<Num> spc(F.sp.size());
    w = c;
    for (int x = 0; x < F.M; ++x)
        for (int y = 0; y < F.M; ++y) {
            const Num& q = Q[(size_t)x][(size_t)y];
            if (q.is_zero()) continue;
            if (x >= F.L && y >= F.L) w += q * F.ee[(size_t)(x - F.L)][(size_t)(y - F.L)];
            else spc[(size_t)F.spi[(size_t)x][(size_t)y]] += q;
        }
    W.assign((size_t)F.N, Num(0));
    for (size_t s = 0; s < F.sp.size(); ++s) {
        if (spc[s].is_zero()) continue;
        for (int a = 0; a < F.N; ++a) {
            Num v = spc[s] * F.Mi[s][(size_t)a];
            if (v.is_zero()) continue;
            W[(size_t)a] += v;
            w = w - v * F.cst[(size_t)a];
        }
    }
}

// T^t Q T
QMat transform(const QMat& Q, const QMat& T) {
    size_t M = Q.size();
    QMat QT(M, std::vector<Num>(M)), R(M, std::vector<Num>(M));
    for (size_t x = 0; x < M; ++x)
        for (size_t z = 0; z < M; ++z)
            for (size_t y = 0; y < M; ++y)
                if (!Q[x][y].is_zero() && !T[y][z].is_zero()) QT[x][z] += Q[x][y] * T[y][z];
    for (size_t x = 0; x < M; ++x)
        for (size_t z = 0; z < M; ++z)
            for (size_t w = 0; w < M; ++w)
                if (!T[x][w].is_zero() && !QT[x][z].is_zero()) R[w][z] += T[x][w] * QT[x][z];
    return R;
}

// D = s (v.m)^2 + c: the line momentum v (first non-zero entry 1); false when Q is not of rank one
bool line_of(const QMat& Q, Num& s, std::vector<Num>& v) {
    size_t M = Q.size(), x = 0;
    while (x < M && Q[x][x].is_zero()) ++x;
    if (x == M) return false;
    v.assign(M, Num(0));
    for (size_t y = 0; y < M; ++y) v[y] = Q[x][y] / Q[x][x];
    size_t f = 0;
    while (v[f].is_zero()) ++f;
    Num lead = v[f];
    for (auto& e : v) e = e / lead;
    s = Q[x][x] / (v[x] * v[x]);
    for (size_t a = 0; a < M; ++a)
        for (size_t b = 0; b < M; ++b)
            if (!(Q[a][b] == s * v[a] * v[b])) return false;
    return true;
}

// T (momenta m -> T m: loop rows A k + B p, external rows identity) with D_b(T m) = D_sigma(b)(m) for the lines b of
// S, det A = ±1; empty when there is none (or it is not unique).
QMat momentum_map(const Family& F, unsigned S, const std::vector<int>& sigma) {
    const int L = F.L, M = F.M, nU = L * M;
    std::vector<int> lines;
    for (int b = 0; b < F.N; ++b)
        if (S >> b & 1u) lines.push_back(b);
    std::vector<Num> sb, st;
    std::vector<std::vector<Num>> vb, vt;
    for (int b : lines) {
        Num s1, s2;
        std::vector<Num> v1, v2;
        if (!line_of(F.Q[(size_t)b], s1, v1) || !line_of(F.Q[(size_t)sigma[(size_t)b]], s2, v2) || !(s1 == s2)) return {};
        bool loop1 = false, loop2 = false;
        for (int i = 0; i < L; ++i) { loop1 |= !v1[(size_t)i].is_zero(); loop2 |= !v2[(size_t)i].is_zero(); }
        if (!loop1 || !loop2) return {};
        vb.push_back(v1);
        vt.push_back(v2);
    }
    // rows: Σ_i vb[i] T[i][j] = ε vt[j] - (j >= L) vb[j], unknown T[i][j] at column i*M + j
    QMat found;
    std::vector<std::vector<Num>> rows;
    std::function<void(size_t)> dfs = [&](size_t k) {
        if (!found.empty()) return;
        check_deadline();
        // consistency and (at the end) uniqueness of the system so far
        fmpq_mat_t A;
        fmpq_mat_init(A, (slong)std::max<size_t>(rows.size(), 1), nU + 1);
        for (size_t r = 0; r < rows.size(); ++r)
            for (int c = 0; c <= nU; ++c) fmpq_set(fmpq_mat_entry(A, r, c), rows[r][(size_t)c].re());
        slong rank = rows.empty() ? 0 : fmpq_mat_rref(A, A);
        bool ok = true;
        for (slong r = 0; r < rank && ok; ++r) {
            bool lead_aug = true;
            for (int c = 0; c < nU; ++c)
                if (!fmpq_is_zero(fmpq_mat_entry(A, r, c))) { lead_aug = false; break; }
            if (lead_aug) ok = false;
        }
        if (ok && k == lines.size()) {
            if (rank == nU) {
                QMat T((size_t)M, std::vector<Num>((size_t)M));
                for (int x = L; x < M; ++x) T[(size_t)x][(size_t)x] = Num(1);
                for (slong r = 0; r < rank; ++r) {
                    int lead = 0;
                    while (fmpq_is_zero(fmpq_mat_entry(A, r, lead))) ++lead;
                    fmpq_t z;
                    fmpq_init(z);
                    T[(size_t)(lead / M)][(size_t)(lead % M)] = Num(fmpq_mat_entry(A, r, nU), z);
                    fmpq_clear(z);
                }
                // det A = ±1
                fmpq_mat_t Am;
                fmpq_mat_init(Am, L, L);
                for (int i = 0; i < L; ++i)
                    for (int j = 0; j < L; ++j) fmpq_set(fmpq_mat_entry(Am, i, j), T[(size_t)i][(size_t)j].re());
                fmpq_t det;
                fmpq_init(det);
                fmpq_mat_det(det, Am);
                bool unimodular = fmpq_is_one(det) || (fmpz_equal_si(fmpq_numref(det), -1) && fmpz_is_one(fmpq_denref(det)));
                fmpq_clear(det);
                fmpq_mat_clear(Am);
                bool exact = unimodular;
                for (size_t i = 0; i < lines.size() && exact; ++i) {
                    std::vector<Num> W;
                    Lin w;
                    decompose(F, transform(F.Q[(size_t)lines[i]], T), F.c[(size_t)lines[i]], W, w);
                    for (int a = 0; a < F.N && exact; ++a)
                        if (!(W[(size_t)a] == Num(a == sigma[(size_t)lines[i]] ? 1 : 0))) exact = false;
                    if (!w.is_zero()) exact = false;
                }
                if (exact) found = std::move(T);
            }
        }
        fmpq_mat_clear(A);
        if (!ok || k == lines.size() || !found.empty()) return;
        for (int eps : {1, -1}) {
            size_t before = rows.size();
            for (int j = 0; j < M; ++j) {
                std::vector<Num> row((size_t)nU + 1);
                for (int i = 0; i < L; ++i) row[(size_t)(i * M + j)] = vb[k][(size_t)i];
                Num rhs = Num(eps) * vt[k][(size_t)j];
                if (j >= L) rhs = rhs - vb[k][(size_t)j];
                row[(size_t)nU] = rhs;
                rows.push_back(std::move(row));
            }
            dfs(k + 1);
            rows.resize(before);
            if (!found.empty()) return;
        }
    };
    dfs(0);
    return found;
}

// A coefficient linear in the kinematic symbols, or "not representable" (a product of two symbolic factors).
struct LinCoef {
    Lin v;
    bool ok = true;
};
LinCoef lin_mul(const LinCoef& a, const Lin& b) {
    if (!a.ok) return a;
    bool asym = !a.v.a.empty(), bsym = false;
    for (auto& [k, x] : b.a) bsym |= !x.is_zero();
    for (auto& [k, x] : a.v.a) asym |= !x.is_zero();
    if (asym && bsym) return {Lin(), false};
    if (!bsym) return {b.c * a.v, true};
    return {a.v.c * b, true};
}


// ---------------------------------------------------------------- Baikov syzygies (IBP vectors without dots)

using Mono = std::vector<int>;
using Poly = std::map<Mono, Num>;

void poly_add(Poly& p, const Mono& m, const Num& c) {
    if (c.is_zero()) return;
    auto it = p.find(m);
    if (it == p.end()) p.emplace(m, c);
    else {
        it->second += c;
        if (it->second.is_zero()) p.erase(it);
    }
}
Poly poly_mul(const Poly& a, const Poly& b) {
    Poly r;
    for (auto& [ma, ca] : a)
        for (auto& [mb, cb] : b) {
            Mono m(ma);
            for (size_t i = 0; i < m.size(); ++i) m[i] += mb[i];
            poly_add(r, m, ca * cb);
        }
    return r;
}

// The Baikov polynomial: the Gram determinant of (k_1..k_L, p_1..p_E) with the scalar products written in z_b = D_b.
Poly baikov_polynomial(const Family& F) {
    const int M = F.M, N = F.N;
    for (auto& l : F.cst)
        for (auto& [k, v] : l.a)
            if (!v.is_zero()) throw UnsupportedDomainError("ibp: syzygy seeding needs numeric kinematics and masses");
    for (auto& r : F.ee)
        for (auto& l : r)
            for (auto& [k, v] : l.a)
                if (!v.is_zero()) throw UnsupportedDomainError("ibp: syzygy seeding needs numeric kinematics and masses");
    std::vector<std::vector<Poly>> G((size_t)M, std::vector<Poly>((size_t)M));
    for (int x = 0; x < M; ++x)
        for (int y = 0; y < M; ++y) {
            Poly& g = G[(size_t)x][(size_t)y];
            if (x >= F.L && y >= F.L) { poly_add(g, Mono((size_t)N, 0), F.ee[(size_t)(x - F.L)][(size_t)(y - F.L)].c); continue; }
            int s = F.spi[(size_t)x][(size_t)y];
            for (int a = 0; a < N; ++a) {
                const Num& w = F.Mi[(size_t)s][(size_t)a];
                if (w.is_zero()) continue;
                Mono m((size_t)N, 0);
                m[(size_t)a] = 1;
                poly_add(g, m, w);
                poly_add(g, Mono((size_t)N, 0), Num(-1) * w * F.cst[(size_t)a].c);
            }
        }
    // Leibniz expansion (M <= 6 or so)
    std::vector<int> perm((size_t)M);
    for (int i = 0; i < M; ++i) perm[(size_t)i] = i;
    Poly P;
    do {
        int inv = 0;
        for (int i = 0; i < M; ++i)
            for (int j = i + 1; j < M; ++j)
                if (perm[(size_t)i] > perm[(size_t)j]) ++inv;
        Poly t{{Mono((size_t)N, 0), Num(inv % 2 ? -1 : 1)}};
        for (int i = 0; i < M && !t.empty(); ++i) t = poly_mul(t, G[(size_t)i][(size_t)perm[(size_t)i]]);
        for (auto& [m, c] : t) poly_add(P, m, c);
    } while (std::next_permutation(perm.begin(), perm.end()));
    return P;
}

// monomials of total degree <= D in N variables
void monomials_upto(int N, int D, std::vector<Mono>& out) {
    Mono m((size_t)N, 0);
    std::function<void(int, int)> rec = [&](int i, int left) {
        if (i == N) { out.push_back(m); return; }
        for (int e = 0; e <= left; ++e) {
            m[(size_t)i] = e;
            rec(i + 1, left - e);
        }
        m[(size_t)i] = 0;
    };
    rec(0, D);
}

// The canonical reduced kernel basis of a sparse matrix over Z/p (columns in order; leftmost pivots, full back
// substitution): one vector per free column f with x_f = 1 and the other free columns 0. Rows: (column, value).
using SRow = std::vector<std::pair<size_t, ulong>>;
std::vector<SRow> sparse_kernel(std::vector<SRow> rows, size_t C, ulong p) {
    const ulong pinv = n_preinvert_limb(p);
    auto axpy = [&](const SRow& a, const SRow& b, ulong f) {  // a - f b
        SRow out;
        out.reserve(a.size() + b.size());
        size_t i = 0, j = 0;
        while (i < a.size() || j < b.size()) {
            if (j == b.size() || (i < a.size() && a[i].first < b[j].first)) out.push_back(a[i++]);
            else if (i == a.size() || b[j].first < a[i].first) {
                out.push_back({b[j].first, n_negmod(n_mulmod2_preinv(f, b[j].second, p, pinv), p)});
                ++j;
            } else {
                ulong v = n_submod(a[i].second, n_mulmod2_preinv(f, b[j].second, p, pinv), p);
                if (v) out.push_back({a[i].first, v});
                ++i;
                ++j;
            }
        }
        return out;
    };
    std::vector<long> piv_row(C, -1);
    std::vector<SRow> piv;
    // shortest rows first limits fill-in
    std::sort(rows.begin(), rows.end(), [](const SRow& a, const SRow& b) { return a.size() < b.size(); });
    for (auto& r0 : rows) {
        check_deadline();
        SRow r = r0;
        std::sort(r.begin(), r.end());
        // reduce by existing pivots, leftmost first
        size_t k = 0;
        while (k < r.size()) {
            long pr = piv_row[r[k].first];
            if (pr < 0) { ++k; continue; }
            r = axpy(r, piv[(size_t)pr], r[k].second);
        }
        if (r.empty()) continue;
        // pivot: the leftmost column
        ulong inv = n_invmod(r[0].second, p);
        for (auto& [c, v] : r) v = n_mulmod2_preinv(v, inv, p, pinv);
        piv_row[r[0].first] = (long)piv.size();
        piv.push_back(std::move(r));
    }
    // back substitution, pivots by decreasing column
    std::vector<size_t> order;
    for (size_t c = 0; c < C; ++c)
        if (piv_row[c] >= 0) order.push_back(c);
    for (size_t t = order.size(); t-- > 0;) {
        SRow& r = piv[(size_t)piv_row[order[t]]];
        size_t k = 1;
        while (k < r.size()) {
            long pr = piv_row[r[k].first];
            if (pr < 0) { ++k; continue; }
            ulong f = r[k].second;
            r = axpy(r, piv[(size_t)pr], f);
        }
    }
    std::vector<SRow> K;
    std::vector<long> free_index(C, -1);
    for (size_t c = 0; c < C; ++c)
        if (piv_row[c] < 0) {
            free_index[c] = (long)K.size();
            K.emplace_back();
        }
    // column order within each kernel vector: increasing (pivot columns c ascending, the free column itself)
    for (size_t c = 0; c < C; ++c) {
        if (piv_row[c] < 0) {
            K[(size_t)free_index[c]].push_back({c, 1});
            continue;
        }
        for (auto& [col, v] : piv[(size_t)piv_row[c]])
            if (col != c) K[(size_t)free_index[col]].push_back({c, n_negmod(v, p)});
    }
    return K;
}

struct Syzygy {
    std::vector<Poly> a;  // a_i, divisible by z_i on the lines of the sector
    Poly b;               // Σ a_i ∂_i P = b P
};

// An exact basis of the syzygies (a, b) of degree <= D with z_i | a_i for the lines of S: the kernel of a linear map,
// row-reduced modulo 62-bit primes and lifted to Q by CRT and rational reconstruction until stable.
std::vector<Syzygy> sector_syzygies(const Poly& P, int N, unsigned S, int D) {
    std::vector<Mono> mons;
    monomials_upto(N, D, mons);
    // unknowns: (i, monomial) for a_i, then (N, monomial) for b
    std::vector<std::pair<int, Mono>> cols;
    for (int i = 0; i < N; ++i)
        for (auto& m : mons)
            if (!(S >> i & 1u) || m[(size_t)i] >= 1) cols.push_back({i, m});
    // deg(b P) = deg b + deg P <= D + deg P - 1: b has degree <= D - 1
    for (auto& m : mons) {
        int deg = 0;
        for (int e : m) deg += e;
        if (deg < D) cols.push_back({N, m});
    }
    std::vector<Poly> dP((size_t)N);
    for (auto& [m, c] : P)
        for (int i = 0; i < N; ++i)
            if (m[(size_t)i] > 0) {
                Mono m2(m);
                m2[(size_t)i] -= 1;
                poly_add(dP[(size_t)i], m2, c * Num((long)m[(size_t)i]));
            }
    // columns as sparse vectors over the result monomials
    std::map<Mono, size_t> rowid;
    std::vector<std::vector<std::pair<size_t, Num>>> colv(cols.size());
    for (size_t c = 0; c < cols.size(); ++c) {
        auto& [i, m] = cols[c];
        const Poly& f = i < N ? dP[(size_t)i] : P;
        Num sign(i < N ? 1 : -1);
        for (auto& [mm, cc] : f) {
            Mono r(m);
            for (int t = 0; t < N; ++t) r[(size_t)t] += mm[(size_t)t];
            auto it = rowid.emplace(r, rowid.size()).first;
            colv[c].push_back({it->second, sign * cc});
        }
    }
    const size_t R = std::max<size_t>(rowid.size(), 1), C = cols.size();
    // modular kernels
    std::vector<std::vector<fmpz>> acc;
    fmpz_t mod;
    fmpz_init_set_ui(mod, 1);
    std::vector<std::vector<size_t>> pattern;
    std::vector<std::vector<Num>> last;
    bool have_last = false, done = false;
    size_t best = SIZE_MAX;
    for (int t = 0; t < 40 && !done; ++t) {
        check_deadline();
        ulong p = n_nextprime((UWORD(1) << 61) + (ulong)t * 999983, 1);
        ulong pinv = n_preinvert_limb(p);
        auto red = [&](const Num& q, bool& ok) -> ulong {
            ulong dn = fmpz_fdiv_ui(fmpq_denref(q.re()), p);
            if (!dn) { ok = false; return 0; }
            return n_mulmod2_preinv(fmpz_fdiv_ui(fmpq_numref(q.re()), p), n_invmod(dn, p), p, pinv);
        };
        std::vector<SRow> rows(R);
        bool ok = true;
        for (size_t c = 0; c < C && ok; ++c)
            for (auto& [r, v] : colv[c]) {
                ulong x = red(v, ok);
                if (x) rows[r].push_back({c, x});
            }
        if (!ok) continue;
        // merge duplicate columns within a row (one column per (unknown, P-term) pair can hit a row twice)
        for (auto& row : rows) {
            std::sort(row.begin(), row.end());
            std::vector<std::pair<size_t, ulong>> m;
            for (auto& e : row) {
                if (!m.empty() && m.back().first == e.first) m.back().second = n_addmod(m.back().second, e.second, p);
                else m.push_back(e);
            }
            m.erase(std::remove_if(m.begin(), m.end(), [](auto& e) { return e.second == 0; }), m.end());
            row = std::move(m);
        }
        std::vector<SRow> K = sparse_kernel(std::move(rows), C, p);
        std::vector<std::vector<size_t>> pat(K.size());
        for (size_t i = 0; i < K.size(); ++i)
            for (auto& e : K[i]) pat[i].push_back(e.first);
        if (K.size() > best) continue;  // unlucky prime: the kernel grew
        if (K.size() < best || pat != pattern) {
            if (K.size() == best && pat > pattern) continue;
            for (auto& r : acc)
                for (auto& z : r) fmpz_clear(&z);
            acc.assign(K.size(), {});
            for (size_t i = 0; i < K.size(); ++i) {
                acc[i].resize(K[i].size());
                for (auto& z : acc[i]) fmpz_init(&z);
            }
            fmpz_one(mod);
            best = K.size();
            pattern = pat;
            have_last = false;
        }
        if (K.empty()) { done = true; last.clear(); break; }
        for (size_t i = 0; i < K.size(); ++i)
            for (size_t j = 0; j < K[i].size(); ++j) fmpz_CRT_ui(&acc[i][j], &acc[i][j], mod, K[i][j].second, p, 0);
        fmpz_mul_ui(mod, mod, p);
        std::vector<std::vector<Num>> Q(acc.size());
        bool rec = true;
        fmpq_t q;
        fmpq_init(q);
        for (size_t i = 0; i < acc.size() && rec; ++i)
            for (size_t j = 0; j < acc[i].size() && rec; ++j) {
                rec = fmpq_reconstruct_fmpz(q, &acc[i][j], mod);
                Q[i].push_back(Num::rational(fmpq_numref(q), fmpq_denref(q)));
            }
        fmpq_clear(q);
        if (rec && have_last) {
            done = true;
            for (size_t i = 0; i < Q.size() && done; ++i)
                for (size_t j = 0; j < Q[i].size() && done; ++j)
                    if (!(Q[i][j] == last[i][j])) done = false;
        }
        if (rec) { last = std::move(Q); have_last = true; }
    }
    for (auto& r : acc)
        for (auto& z : r) fmpz_clear(&z);
    fmpz_clear(mod);
    if (!done) throw Error("InternalError", "E_INTERNAL", "ibp: syzygy reconstruction did not stabilise");
    std::vector<Syzygy> out;
    for (size_t r = 0; r < last.size(); ++r) {
        Syzygy z;
        z.a.assign((size_t)N, {});
        for (size_t j = 0; j < last[r].size(); ++j) {
            auto& [i, m] = cols[pattern[r][j]];
            poly_add(i < N ? z.a[(size_t)i] : z.b, m, last[r][j]);
        }
        out.push_back(std::move(z));
    }
    return out;
}

// ---------------------------------------------------------------- integrals

struct Store {
    int N;
    std::unordered_map<std::string, uint32_t> id;
    std::vector<Index> ints;
    explicit Store(int n) : N(n) {}
    static std::string key(const Index& a) {
        std::string k(a.size(), '\0');
        for (size_t i = 0; i < a.size(); ++i) k[i] = (char)(a[i] + 64);
        return k;
    }
    uint32_t get(const Index& a) {
        auto [it, fresh] = id.try_emplace(key(a), (uint32_t)ints.size());
        if (fresh) ints.push_back(a);
        return it->second;
    }
};

unsigned sector_of(const Index& a) {
    unsigned m = 0;
    for (size_t b = 0; b < a.size(); ++b)
        if (a[b] > 0) m |= 1u << b;
    return m;
}

// Laporta weight: lines, sector, dots, numerator powers, then the indices.
bool simpler(const Index& x, const Index& y) {
    auto stats = [](const Index& a) {
        long t = 0, r = 0, s = 0;
        for (int v : a) {
            if (v > 0) { ++t; r += v - 1; }
            else s -= v;
        }
        return std::make_tuple(t, r, s);
    };
    auto [tx, rx, sx] = stats(x);
    auto [ty, ry, sy] = stats(y);
    if (tx != ty) return tx < ty;
    unsigned mx = sector_of(x), my = sector_of(y);
    if (mx != my) return mx < my;
    if (rx != ry) return rx < ry;
    if (sx != sy) return sx < sy;
    return x < y;
}

struct Term {
    uint32_t id;
    Lin alpha;   // coefficient alpha + beta d, alpha linear in the kinematic symbols
    Num beta;
};
using Equation = std::vector<Term>;

// ---------------------------------------------------------------- elimination mod p at one value of d

using Row = std::vector<std::pair<uint32_t, ulong>>;  // (rank, coefficient), rank descending

struct Solve {
    std::vector<int> pivot;   // rank -> row index or -1
    std::vector<Row> rows;
    std::vector<size_t> independent;  // equations that gave a pivot
};

Row row_of(const Zp& Z, const Equation& eq, const std::vector<uint32_t>& rank, ulong d, const std::vector<ulong>& kv) {
    std::map<uint32_t, ulong, std::greater<uint32_t>> acc;
    for (const Term& t : eq) {
        ulong v = Z.add(Z.of(t.alpha.c), Z.mul(Z.of(t.beta), d));
        for (auto& [k, a] : t.alpha.a) v = Z.add(v, Z.mul(Z.of(a), kv[(size_t)k]));
        if (!v) continue;
        ulong& s = acc[rank[t.id]];
        s = Z.add(s, v);
    }
    Row r;
    for (auto& [k, v] : acc)
        if (v) r.push_back({k, v});
    return r;
}

Row combine(const Zp& Z, const Row& a, const Row& b, ulong f) {  // a - f b
    Row out;
    out.reserve(a.size() + b.size());
    size_t i = 0, j = 0;
    while (i < a.size() || j < b.size()) {
        if (j == b.size() || (i < a.size() && a[i].first > b[j].first)) out.push_back(a[i++]);
        else if (i == a.size() || b[j].first > a[i].first) {
            out.push_back({b[j].first, Z.neg(Z.mul(f, b[j].second))});
            ++j;
        } else {
            ulong v = Z.sub(a[i].second, Z.mul(f, b[j].second));
            if (v) out.push_back({a[i].first, v});
            ++i, ++j;
        }
    }
    return out;
}

Solve eliminate(const Zp& Z, const std::vector<Equation>& eqs, const std::vector<size_t>& use,
                const std::vector<uint32_t>& rank, size_t nranks, ulong d, const std::vector<ulong>& kv) {
    Solve S;
    S.pivot.assign(nranks, -1);
    for (size_t e : use) {
        check_deadline();
        Row r = row_of(Z, eqs[e], rank, d, kv);
        while (!r.empty()) {
            int pv = S.pivot[r[0].first];
            if (pv < 0) {
                ulong iv = Z.inv(r[0].second);
                for (auto& [k, v] : r) v = Z.mul(v, iv);
                S.pivot[r[0].first] = (int)S.rows.size();
                S.rows.push_back(std::move(r));
                S.independent.push_back(e);
                break;
            }
            r = combine(Z, r, S.rows[(size_t)pv], r[0].second);
        }
    }
    return S;
}

// target rank -> {master rank: coefficient}
std::map<uint32_t, ulong> express(const Zp& Z, const Solve& S, uint32_t target,
                                  std::unordered_map<uint32_t, std::map<uint32_t, ulong>>& memo) {
    auto it = memo.find(target);
    if (it != memo.end()) return it->second;
    std::map<uint32_t, ulong> out;
    int pv = S.pivot[target];
    if (pv < 0) {
        out[target] = 1;
    } else {
        const Row& r = S.rows[(size_t)pv];
        for (size_t k = 1; k < r.size(); ++k) {
            for (auto& [m, v] : express(Z, S, r[k].first, memo)) {
                ulong& s = out[m];
                s = Z.sub(s, Z.mul(r[k].second, v));
            }
        }
        for (auto i2 = out.begin(); i2 != out.end();) i2 = i2->second ? std::next(i2) : out.erase(i2);
    }
    memo.emplace(target, out);
    return out;
}

// ---------------------------------------------------------------- Thiele interpolation mod p

struct Thiele {
    std::vector<ulong> xs, as;
    int agree = 0;
    bool done = false;
    bool eval(const Zp& Z, ulong x, ulong& out) const {
        if (as.empty()) return false;
        ulong v = as.back();
        for (size_t i = as.size() - 1; i-- > 0;) {
            if (!v) return false;
            v = Z.add(as[i], Z.mul(Z.sub(x, xs[i]), Z.inv(v)));
        }
        out = v;
        return true;
    }
    void add(const Zp& Z, ulong x, ulong y) {
        if (done) return;
        ulong pred;
        if (eval(Z, x, pred) && pred == y) {
            if (++agree >= 2) done = true;
            return;
        }
        agree = 0;
        ulong t = y;
        for (size_t i = 0; i < as.size(); ++i) {
            ulong den = Z.sub(t, as[i]);
            if (!den) return;  // a degenerate point: skip it
            t = Z.mul(Z.sub(x, xs[i]), Z.inv(den));
        }
        xs.push_back(x);
        as.push_back(t);
    }
    // numerator and denominator (low to high), the denominator monic
    void rational(const Zp& Z, std::vector<ulong>& num, std::vector<ulong>& den, bool by_constant = false) const {
        num = {as.back()};
        den = {1};
        for (size_t i = as.size() - 1; i-- > 0;) {
            // (N, D) <- (a_i N + (x - x_i) D, N)
            std::vector<ulong> n2(std::max(num.size(), den.size() + 1), 0);
            for (size_t k = 0; k < num.size(); ++k) n2[k] = Z.add(n2[k], Z.mul(as[i], num[k]));
            for (size_t k = 0; k < den.size(); ++k) {
                n2[k + 1] = Z.add(n2[k + 1], den[k]);
                n2[k] = Z.sub(n2[k], Z.mul(xs[i], den[k]));
            }
            den = num;
            num = n2;
        }
        auto trim = [](std::vector<ulong>& v) { while (v.size() > 1 && !v.back()) v.pop_back(); };
        trim(num);
        trim(den);
        if (by_constant) {  // den(0) = 1 (false when den(0) = 0)
            if (!den[0]) { num.clear(); return; }
            ulong c0 = Z.inv(den[0]);
            for (auto& v : num) v = Z.mul(v, c0);
            for (auto& v : den) v = Z.mul(v, c0);
            return;
        }
        ulong lc = Z.inv(den.back());
        for (auto& v : num) v = Z.mul(v, lc);
        for (auto& v : den) v = Z.mul(v, lc);
    }
};

}  // namespace

std::pair<Expr, Expr> symanzik(const FamilySpec& spec, const std::vector<Expr>& x) {
    Family F = build_family(spec);
    if ((int)x.size() != F.N) throw UnsupportedDomainError("symanzik: one variable per propagator");
    return symanzik_of(F, x);
}

bool sector_is_zero(const FamilySpec& spec, unsigned mask) {
    Family F = build_family(spec);
    Context* ctx = spec.loop[0].ctx();
    std::vector<Expr> x;
    for (int b = 0; b < F.N; ++b) x.push_back(symbol(ctx, "ibpx" + std::to_string(b + 1)));
    auto [U, Fp] = symanzik_of(F, x);
    ZeroTester T;
    for (auto& [ex, co] : coefficients(U, x)) T.monos.push_back(ex);
    for (auto& [ex, co] : coefficients(Fp, x)) T.monos.push_back(ex);
    return T.zero(mask, F.N);
}

Reduction reduce(const FamilySpec& spec, const std::vector<Index>& targets, const Expr& d, const Options& opts) {
    WOLFSYMB_CITE("ChetyrkinTkachov1981");
    WOLFSYMB_CITE("Laporta2000");
    Family F = build_family(spec);
    Context* ctx = d.ctx();
    for (auto& t : targets)
        if ((int)t.size() != F.N) throw UnsupportedDomainError("ibp: a target has the wrong number of indices");
    // zero sectors
    std::vector<Expr> x;
    for (int b = 0; b < F.N; ++b) x.push_back(symbol(ctx, "ibpx" + std::to_string(b + 1)));
    auto [U, Fp] = symanzik_of(F, x);
    ZeroTester ZT;
    SymFinder SF;
    SF.N = F.N;
    for (auto& [ex, co] : coefficients(U, x)) {
        ZT.monos.push_back(ex);
        SF.U[ex] = co;
    }
    for (auto& [ex, co] : coefficients(Fp, x)) {
        ZT.monos.push_back(ex);
        SF.F[ex] = co;
    }
    // seeds: every non-zero subsector of the targets' sectors, dots <= rmax, numerator powers <= smax
    int rmax = opts.max_dots, smax = opts.max_numerator;
    std::set<unsigned> top;
    for (auto& t : targets) {
        int r = 0, s = 0;
        for (int v : t) {
            if (v > 0) r += v - 1;
            else s -= v;
        }
        if (opts.max_dots < 0) rmax = std::max(rmax, r);
        if (opts.max_numerator < 0) smax = std::max(smax, s);
        top.insert(sector_of(t));
    }
    rmax = std::max(rmax, 0);
    smax = std::max(smax, 0);
    std::set<unsigned> sectors;
    for (unsigned T : top)
        for (unsigned s = T;; s = (s - 1) & T) {  // all subsets of T
            if (s && !ZT.zero(s, F.N)) sectors.insert(s);
            if (s == 0) break;
        }
    Store store(F.N);
    std::vector<Equation> eqs;
    long R_symmetry_relations = 0, R_syzygy_relations = 0;
    auto add_equations = [&](const Index& a) {
        for (int i = 0; i < F.L; ++i)
            for (int j = 0; j < F.M; ++j) {
                std::map<Index, std::pair<Lin, Num>> acc;
                for (int b = 0; b < F.N; ++b) {
                    if (a[(size_t)b] == 0) continue;
                    Num cb(-(long)a[(size_t)b]);
                    Index up = a;
                    up[(size_t)b] += 1;
                    const auto& Kb = F.K[(size_t)i][(size_t)j][(size_t)b];
                    for (int cc = 0; cc < F.N; ++cc) {
                        if (Kb[(size_t)cc].is_zero()) continue;
                        Index t = up;
                        t[(size_t)cc] -= 1;
                        acc[t].first += Lin(cb * Kb[(size_t)cc]);
                    }
                    const Lin& k0 = F.K0[(size_t)i][(size_t)j][(size_t)b];
                    if (!k0.is_zero()) acc[up].first += cb * k0;
                }
                if (j == i) acc[a].second += Num(1);  // ∂_k . k = d
                Equation eq;
                for (auto& [t, ab] : acc) {
                    if (ab.first.is_zero() && ab.second.is_zero()) continue;
                    unsigned m = sector_of(t);
                    if (m == 0 || ZT.zero(m, F.N)) continue;  // scaleless
                    eq.push_back({store.get(t), ab.first, ab.second});
                }
                if (!eq.empty()) eqs.push_back(std::move(eq));
            }
    };
    for (unsigned S : sectors) {
        std::vector<int> pos, negs;
        for (int b = 0; b < F.N; ++b) (S >> b & 1u ? pos : negs).push_back(b);
        Index a((size_t)F.N, 0);
        // dots on pos, numerator powers on negs
        std::function<void(size_t, int, const std::function<void()>&)> dist_pos = [&](size_t k, int left, const std::function<void()>& next) {
            if (k == pos.size()) { next(); return; }
            for (int r = 0; r <= left; ++r) {
                a[(size_t)pos[k]] = 1 + r;
                dist_pos(k + 1, left - r, next);
            }
        };
        std::function<void(size_t, int)> dist_neg = [&](size_t k, int left) {
            if (k == negs.size()) { add_equations(a); return; }
            for (int s = 0; s <= left; ++s) {
                a[(size_t)negs[k]] = -s;
                dist_neg(k + 1, left - s);
            }
        };
        if (opts.laporta) dist_pos(0, rmax, [&] { dist_neg(0, smax); });
    }
    // dot-free IBP relations from Baikov syzygies (Gluza–Kajda–Kosower; Larsen–Zhang; NeatIBP): for z^(-ν) with ν = 1
    // on the lines of S and numerators elsewhere, 0 = ∫ Σ_i ∂_i (a_i P^γ z^(-ν)) = ∫ [Σ ∂_i a_i + γ b - Σ_i ν_i a_i / z_i]
    // P^γ z^(-ν), γ = (d - L - E - 1)/2
    if (opts.syzygy_degree > 0) {
        Poly P = baikov_polynomial(F);
        const Num g0 = Num(-(long)(F.L + F.E + 1), 2UL), g1 = Num(1, 2UL);
        // the syzygies of each sector, in parallel
        std::vector<unsigned> secs(sectors.begin(), sectors.end());
        std::vector<std::vector<Syzygy>> all_syz(secs.size());
        {
            std::atomic<size_t> next{0};
            int nthr = std::max(1, std::min<int>(opts.threads > 0 ? opts.threads : pool_width(), (int)secs.size()));
            parallel_for(nthr, [&](int) {
                for (;;) {
                    size_t k = next.fetch_add(1);
                    if (k >= secs.size()) break;
                    all_syz[k] = sector_syzygies(P, F.N, secs[k], opts.syzygy_degree);
                }
            });
        }
        for (size_t si = 0; si < secs.size(); ++si) {
            unsigned S = secs[si];
            const auto& syz = all_syz[si];
            std::vector<int> pos, negs;
            for (int b = 0; b < F.N; ++b) (S >> b & 1u ? pos : negs).push_back(b);
            Index nu((size_t)F.N, 0);
            for (int b : pos) nu[(size_t)b] = 1;
            auto emit = [&]() {
                for (auto& z : syz) {
                    std::map<Index, std::pair<Lin, Num>> acc;
                    auto put = [&](const Mono& mu, int shift_i, const Num& alpha, const Num& beta) {
                        Index t((size_t)F.N);
                        for (int b = 0; b < F.N; ++b) t[(size_t)b] = nu[(size_t)b] - mu[(size_t)b] + (b == shift_i ? 1 : 0);
                        auto& e = acc[t];
                        e.first += Lin(alpha);
                        e.second += beta;
                    };
                    for (int i = 0; i < F.N; ++i)
                        for (auto& [mu, c] : z.a[(size_t)i]) {
                            if (mu[(size_t)i] > 0) {
                                Mono m2(mu);
                                m2[(size_t)i] -= 1;
                                put(m2, -1, c * Num((long)mu[(size_t)i]), Num(0));
                            }
                            if (nu[(size_t)i] != 0) put(mu, i, Num(-(long)nu[(size_t)i]) * c, Num(0));
                        }
                    for (auto& [mu, c] : z.b) put(mu, -1, c * g0, c * g1);
                    Equation eq;
                    for (auto& [t, ab] : acc) {
                        if (ab.first.is_zero() && ab.second.is_zero()) continue;
                        unsigned m = sector_of(t);
                        if (m == 0 || ZT.zero(m, F.N)) continue;
                        eq.push_back({store.get(t), ab.first, ab.second});
                    }
                    if (!eq.empty()) { eqs.push_back(std::move(eq)); ++R_syzygy_relations; }
                }
            };
            std::function<void(size_t, int)> gen = [&](size_t k, int left) {
                if (k == negs.size()) { emit(); return; }
                for (int t = 0; t <= left; ++t) {
                    nu[(size_t)negs[k]] = -t;
                    gen(k + 1, left - t);
                }
                nu[(size_t)negs[k]] = 0;
            };
            gen(0, smax);
        }
    }
    // symmetry relations I(a) = I(σ a) for numerator-free seeds: each sector to the representative of its class
    // (the smallest mask with the same U and F up to relabelling), and the automorphisms of the representative
    if (opts.symmetries >= 1) {
        std::map<std::string, std::vector<unsigned>> classes;
        for (unsigned S : sectors) classes[SF.signature(S)].push_back(S);
        std::map<unsigned, std::vector<std::vector<int>>> to_rep;  // sector -> maps to its representative
        for (auto& [sig, group] : classes) {
            std::vector<unsigned> reps;
            for (unsigned S : group) {
                bool placed = false;
                for (unsigned Rp : reps) {
                    auto bij = SF.bijections(S, Rp, 1);
                    if (!bij.empty()) { to_rep[S] = bij; placed = true; break; }
                }
                if (!placed) {
                    reps.push_back(S);
                    auto aut = SF.bijections(S, S);
                    if (aut.size() > 1) to_rep[S] = aut;  // the identity is among them (harmless)
                }
            }
        }
        R_symmetry_relations = 0;
        for (unsigned S : sectors) {
            auto it = to_rep.find(S);
            if (it == to_rep.end()) continue;
            std::vector<int> pos;
            for (int b = 0; b < F.N; ++b)
                if (S >> b & 1u) pos.push_back(b);
            Index a((size_t)F.N, 0);
            std::function<void(size_t, int)> gen = [&](size_t k, int left) {
                if (k == pos.size()) {
                    for (auto& sigma : it->second) {
                        Index b2((size_t)F.N, 0);
                        for (int q : pos) b2[(size_t)sigma[(size_t)q]] = a[(size_t)q];
                        if (b2 == a) continue;
                        eqs.push_back({{store.get(a), Lin(Num(1)), Num(0)}, {store.get(b2), Lin(Num(-1)), Num(0)}});
                        ++R_symmetry_relations;
                    }
                    return;
                }
                for (int r = 0; r <= left; ++r) {
                    a[(size_t)pos[k]] = 1 + r;
                    gen(k + 1, left - r);
                }
            };
            gen(0, rmax + 1);
        }
        // with numerators: a loop-momentum map T realising σ (D_b(T k) = D_σ(b)(k) on the lines of S) turns the
        // numerators D_c, c not in S, into Σ_e W_ce D_e + w_c in the target sector (LiteRed, Kira)
        if (opts.symmetries >= 2 && smax > 0) {
            for (unsigned S : sectors) {
                auto it = to_rep.find(S);
                if (it == to_rep.end()) continue;
                std::vector<int> pos, negs;
                for (int b = 0; b < F.N; ++b) (S >> b & 1u ? pos : negs).push_back(b);
                for (auto& sigma : it->second) {
                    bool identity = true;
                    for (int q : pos) identity &= sigma[(size_t)q] == q;
                    if (identity) continue;
                    QMat T = momentum_map(F, S, sigma);
                    if (T.empty()) continue;
                    std::vector<std::vector<Num>> W((size_t)F.N);
                    std::vector<Lin> w((size_t)F.N);
                    for (int c : negs) decompose(F, transform(F.Q[(size_t)c], T), F.c[(size_t)c], W[(size_t)c], w[(size_t)c]);
                    Index a((size_t)F.N, 0);
                    auto relation = [&]() {
                        int s0 = 0;
                        for (int c : negs) s0 -= a[(size_t)c];
                        if (s0 == 0) return;  // numerator-free: done above
                        // expand Π_c (Σ_e W_ce D_e + w_c)^(-a_c) as Σ_n coef Π_e D_e^(n_e)
                        std::map<Index, LinCoef> poly{{Index((size_t)F.N, 0), {Lin(Num(1)), true}}};
                        for (int c : negs)
                            for (int r = 0; r < -a[(size_t)c]; ++r) {
                                std::map<Index, LinCoef> next;
                                auto acc = [&](const Index& n, const LinCoef& v) {
                                    auto jt = next.find(n);
                                    if (jt == next.end()) next.emplace(n, v);
                                    else if (!v.ok || !jt->second.ok) jt->second.ok = false;
                                    else jt->second.v += v.v;
                                };
                                for (auto& [n, v] : poly) {
                                    if (!w[(size_t)c].is_zero()) acc(n, lin_mul(v, w[(size_t)c]));
                                    for (int e = 0; e < F.N; ++e) {
                                        if (W[(size_t)c][(size_t)e].is_zero()) continue;
                                        Index n2 = n;
                                        n2[(size_t)e] += 1;
                                        acc(n2, {W[(size_t)c][(size_t)e] * v.v, v.ok});
                                    }
                                }
                                poly = std::move(next);
                            }
                        Equation eq{{store.get(a), Lin(Num(1)), Num(0)}};
                        for (auto& [n, v] : poly) {
                            if (!v.ok) return;  // a coefficient non-linear in the kinematic symbols: skip
                            if (v.v.is_zero()) continue;
                            Index a2((size_t)F.N, 0);
                            for (int q : pos) a2[(size_t)sigma[(size_t)q]] = a[(size_t)q];
                            for (int e = 0; e < F.N; ++e) a2[(size_t)e] -= n[(size_t)e];
                            unsigned m = sector_of(a2);
                            if (m == 0 || ZT.zero(m, F.N)) continue;
                            eq.push_back({store.get(a2), Num(-1) * v.v, Num(0)});
                        }
                        eqs.push_back(std::move(eq));
                        ++R_symmetry_relations;
                    };
                    std::function<void(size_t, int)> gen_neg = [&](size_t k, int left) {
                        if (k == negs.size()) { relation(); return; }
                        for (int t = 0; t <= left; ++t) {
                            a[(size_t)negs[k]] = -t;
                            gen_neg(k + 1, left - t);
                        }
                    };
                    std::function<void(size_t, int)> gen_pos = [&](size_t k, int left) {
                        if (k == pos.size()) { gen_neg(0, smax); return; }
                        for (int r = 0; r <= left; ++r) {
                            a[(size_t)pos[k]] = 1 + r;
                            gen_pos(k + 1, left - r);
                        }
                    };
                    gen_pos(0, rmax);
                }
            }
        }
    }
    for (auto& t : targets) store.get(t);
    // ranks: simplest first
    std::vector<uint32_t> order(store.ints.size());
    for (uint32_t i = 0; i < order.size(); ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) { return simpler(store.ints[a], store.ints[b]); });
    std::vector<uint32_t> rank(order.size());
    for (uint32_t r = 0; r < order.size(); ++r) rank[order[r]] = r;
    // equations simplest first (by their most complex integral)
    std::vector<size_t> use(eqs.size());
    std::vector<uint32_t> top_rank(eqs.size(), 0);
    for (size_t e = 0; e < eqs.size(); ++e) {
        use[e] = e;
        for (auto& t : eqs[e]) top_rank[e] = std::max(top_rank[e], rank[t.id]);
    }
    std::stable_sort(use.begin(), use.end(), [&](size_t a, size_t b) { return top_rank[a] < top_rank[b]; });

    Reduction R;
    R.targets = targets;
    R.symmetry_relations = R_symmetry_relations;
    R.syzygy_relations = R_syzygy_relations;
    for (unsigned z = 1; z < (1u << std::min(F.N, 20)); ++z)
        if (ZT.memo.count(z) && ZT.memo[z]) R.zero_sectors.push_back(z);
    R.equations = (long)eqs.size();
    R.integrals = (long)store.ints.size();
    std::vector<uint32_t> target_rank;
    std::vector<char> target_zero;
    for (auto& t : targets) {
        target_rank.push_back(rank[store.get(t)]);
        unsigned m = sector_of(t);
        target_zero.push_back(m == 0 || ZT.zero(m, F.N));
    }

    // probe: select independent equations and fix the masters
    ulong p = n_nextprime(UWORD(1) << 61, 1);  // 62-bit primes, increasing
    std::vector<uint32_t> master_ranks;
    {
        Zp Z(p);
        std::vector<ulong> kv0;
        for (size_t k = 0; k < F.syms.size(); ++k) kv0.push_back(1000033 + 7919 * k);
        Solve S = eliminate(Z, eqs, use, rank, order.size(), 1000003, kv0);
        std::vector<size_t> sel = S.independent;
        std::sort(sel.begin(), sel.end(), [&](size_t a, size_t b) { return top_rank[a] < top_rank[b]; });
        use = sel;
        std::unordered_map<uint32_t, std::map<uint32_t, ulong>> memo;
        std::set<uint32_t> ms;
        for (size_t t = 0; t < target_rank.size(); ++t)
            if (!target_zero[t])
                for (auto& [m, v] : express(Z, S, target_rank[t], memo)) ms.insert(m);
        master_ranks.assign(ms.rbegin(), ms.rend());
    }
    R.selected = (long)use.size();
    for (uint32_t m : master_ranks) R.masters.push_back(store.ints[order[m]]);
    const size_t nt = targets.size(), nm = master_ranks.size();
    std::map<uint32_t, size_t> mpos;
    for (size_t k = 0; k < nm; ++k) mpos[master_ranks[k]] = k;

    if (!F.syms.empty()) {
        // Symbolic kinematics (FiniteFlow / FireFly style): v = t z + s along random directions z through the fixed
        // point s (the same for every prime); Thiele in t with den(t = 0) = 1; the coefficient of t^k is a
        // homogeneous polynomial of degree k in z, found by dense interpolation mod p; CRT and rational
        // reconstruction; f(v) = Σ_k N_k(v - s) / Σ_k D_k(v - s).
        const size_t mv = F.syms.size() + 1;
        std::vector<Expr> vars{d};
        vars.insert(vars.end(), F.syms.begin(), F.syms.end());
        std::vector<long> shift(mv);
        for (size_t i = 0; i < mv; ++i) shift[i] = 1009 + 37 * (long)i;
        int threads = opts.threads > 0 ? opts.threads : std::max(1, get_threads());
        auto evaluate = [&](const Zp& Z, const std::vector<ulong>& v, std::vector<ulong>& out) -> bool {
            std::vector<ulong> kv(v.begin() + 1, v.end());
            Solve S = eliminate(Z, eqs, use, rank, order.size(), v[0], kv);
            std::unordered_map<uint32_t, std::map<uint32_t, ulong>> memo;
            out.assign(nt * nm, 0);
            for (size_t t = 0; t < nt; ++t) {
                if (target_zero[t]) continue;
                for (auto& [m, c] : express(Z, S, target_rank[t], memo)) {
                    auto it = mpos.find(m);
                    if (it == mpos.end()) return false;
                    out[t * nm + it->second] = c;
                }
            }
            return true;
        };
        std::map<int, std::vector<std::vector<int>>> mono_memo;
        std::function<const std::vector<std::vector<int>>&(int)> monos = [&](int k) -> const std::vector<std::vector<int>>& {
            auto it = mono_memo.find(k);
            if (it != mono_memo.end()) return it->second;
            std::vector<std::vector<int>> out;
            std::vector<int> e(mv, 0);
            std::function<void(size_t, int)> rec = [&](size_t i, int left) {
                if (i + 1 == mv) { e[i] = left; out.push_back(e); return; }
                for (int a = left; a >= 0; --a) { e[i] = a; rec(i + 1, left - a); }
            };
            rec(0, k);
            return mono_memo.emplace(k, std::move(out)).first->second;
        };
        std::vector<std::vector<fmpz>> res(nt * nm);
        std::vector<std::vector<Num>> last(nt * nm);
        std::vector<int> degn(nt * nm, -1), degd(nt * nm, -1);
        fmpz_t modulus;
        fmpz_init_set_ui(modulus, 1);
        bool finished = false;
        for (int prime_no = 0; prime_no < 40 && !finished; ++prime_no) {
            p = n_nextprime(p, 1);
            Zp Z(p);
            ulong rs = p ^ 0x9e3779b97f4a7c15ULL;
            auto rnd = [&]() { rs = rs * 6364136223846793005ULL + 1442695040888963407ULL; return (rs >> 3) % p; };
            auto along = [&](const std::vector<ulong>& z, std::vector<std::vector<ulong>>& nums,
                             std::vector<std::vector<ulong>>& dens) -> bool {
                std::vector<Thiele> th(nt * nm);
                int rounds = 0;
                bool done = false;
                while (!done) {
                    check_deadline();
                    if (++rounds > 300) throw Error("InternalError", "E_INTERNAL", "ibp: the reconstruction in t did not converge");
                    std::vector<ulong> ts((size_t)threads);
                    for (auto& t : ts) t = rnd();
                    std::vector<std::vector<ulong>> vals((size_t)threads);
                    std::vector<char> ok((size_t)threads, 1);
                    std::atomic<int> next{0};
                    parallel_for(threads, [&](int) {
                        for (;;) {
                            int k = next.fetch_add(1);
                            if (k >= threads) break;
                            std::vector<ulong> v(mv);
                            for (size_t i = 0; i < mv; ++i) v[i] = Z.add(Z.mul(ts[(size_t)k], z[i]), Z.of_si(shift[i]));
                            ok[(size_t)k] = evaluate(Z, v, vals[(size_t)k]);
                        }
                    });
                    R.samples += threads;
                    for (int k = 0; k < threads; ++k)
                        if (ok[(size_t)k])
                            for (size_t c = 0; c < th.size(); ++c) th[c].add(Z, ts[(size_t)k], vals[(size_t)k][c]);
                    done = std::all_of(th.begin(), th.end(), [](const Thiele& t) { return t.done; });
                }
                nums.assign(th.size(), {});
                dens.assign(th.size(), {});
                for (size_t c = 0; c < th.size(); ++c) {
                    th[c].rational(Z, nums[c], dens[c], true);
                    if (nums[c].empty()) return false;
                }
                return true;
            };
            std::vector<std::vector<ulong>> zs;
            std::vector<std::vector<std::vector<ulong>>> NV, DV;
            {
                std::vector<ulong> z0(mv);
                for (auto& v : z0) v = rnd();
                std::vector<std::vector<ulong>> n0, d0;
                if (!along(z0, n0, d0)) continue;
                bool consistent = true;
                for (size_t c = 0; c < nt * nm; ++c) {
                    int dn = (int)n0[c].size() - 1, dd = (int)d0[c].size() - 1;
                    if (degn[c] < 0) { degn[c] = dn; degd[c] = dd; }
                    else if (degn[c] != dn || degd[c] != dd) consistent = false;
                }
                if (!consistent) continue;
                zs.push_back(z0);
                NV.push_back(n0);
                DV.push_back(d0);
            }
            int K = 0;
            for (size_t c = 0; c < nt * nm; ++c) K = std::max({K, degn[c], degd[c]});
            const size_t P = monos(K).size() + 1;  // the last point checks
            while (zs.size() < P) {
                std::vector<ulong> z(mv);
                for (auto& v : z) v = rnd();
                std::vector<std::vector<ulong>> n1, d1;
                if (!along(z, n1, d1)) continue;
                bool ok = true;
                for (size_t c = 0; c < nt * nm && ok; ++c)
                    ok = (int)n1[c].size() - 1 == degn[c] && (int)d1[c].size() - 1 == degd[c];
                if (!ok) continue;
                zs.push_back(z);
                NV.push_back(n1);
                DV.push_back(d1);
            }
            // interpolation: for each degree k, V x = values with V_jm = Π z_j^e_m (one matrix per k, all coefficients)
            std::vector<std::vector<ulong>> flat(nt * nm);
            bool check_ok = true;
            for (int part = 0; part < 2 && check_ok; ++part)
                for (int k = 0; k <= K && check_ok; ++k) {
                    const auto& ms = monos(k);
                    slong Mk = (slong)ms.size();
                    std::vector<size_t> cols;
                    for (size_t c = 0; c < nt * nm; ++c)
                        if ((part ? degd[c] : degn[c]) >= k) cols.push_back(c);
                    if (cols.empty()) continue;
                    nmod_mat_t V, B, X;
                    nmod_mat_init(V, Mk, Mk, p);
                    nmod_mat_init(B, Mk, (slong)cols.size(), p);
                    nmod_mat_init(X, Mk, (slong)cols.size(), p);
                    auto mono_at = [&](const std::vector<ulong>& z, const std::vector<int>& e) {
                        ulong v = 1;
                        for (size_t i = 0; i < mv; ++i)
                            for (int r = 0; r < e[i]; ++r) v = Z.mul(v, z[i]);
                        return v;
                    };
                    for (slong j = 0; j < Mk; ++j) {
                        for (slong m = 0; m < Mk; ++m) nmod_mat_entry(V, j, m) = mono_at(zs[(size_t)j], ms[(size_t)m]);
                        for (size_t q = 0; q < cols.size(); ++q)
                            nmod_mat_entry(B, j, (slong)q) = (part ? DV : NV)[(size_t)j][cols[q]][(size_t)k];
                    }
                    if (!nmod_mat_solve(X, V, B)) check_ok = false;
                    for (size_t q = 0; q < cols.size() && check_ok; ++q) {
                        // check at the last point
                        ulong acc = 0;
                        for (slong m = 0; m < Mk; ++m)
                            acc = Z.add(acc, Z.mul(nmod_mat_entry(X, m, (slong)q), mono_at(zs.back(), ms[(size_t)m])));
                        if (acc != (part ? DV : NV).back()[cols[q]][(size_t)k]) check_ok = false;
                        for (slong m = 0; m < Mk; ++m) flat[cols[q]].push_back(nmod_mat_entry(X, m, (slong)q));
                    }
                    nmod_mat_clear(V);
                    nmod_mat_clear(B);
                    nmod_mat_clear(X);
                }
            if (!check_ok) continue;  // an unlucky prime or too few points
            ++R.primes;
            fmpz_t r;
            fmpz_init(r);
            for (size_t c = 0; c < nt * nm; ++c) {
                if (res[c].empty()) {
                    res[c].assign(flat[c].size(), fmpz());
                    for (auto& z : res[c]) fmpz_init(&z);
                }
                for (size_t k = 0; k < flat[c].size(); ++k) {
                    fmpz_CRT_ui(r, &res[c][k], modulus, flat[c][k], p, 0);
                    fmpz_set(&res[c][k], r);
                }
            }
            fmpz_clear(r);
            fmpz_mul_ui(modulus, modulus, p);
            bool all_ok = true, same = true;
            fmpq_t q, zero;
            fmpq_init(q);
            fmpq_init(zero);
            for (size_t c = 0; c < nt * nm && all_ok; ++c) {
                std::vector<Num> rv;
                for (auto& z : res[c]) {
                    if (!fmpq_reconstruct_fmpz(q, &z, modulus)) { all_ok = false; break; }
                    rv.push_back(Num(q, zero));
                }
                if (rv != last[c]) same = false;
                last[c] = rv;
            }
            fmpq_clear(q);
            fmpq_clear(zero);
            if (all_ok && same && prime_no > 0) finished = true;
        }
        fmpz_clear(modulus);
        for (auto& v : res)
            for (auto& z : v) fmpz_clear(&z);
        if (!finished) throw Error("InternalError", "E_INTERNAL", "ibp: the multivariate reconstruction did not stabilise");
        std::vector<Expr> shifted;
        for (size_t i = 0; i < mv; ++i) shifted.push_back(sub(vars[i], integer(ctx, shift[i])));
        R.coefficients.assign(nt, std::vector<Expr>(nm));
        for (size_t c = 0; c < nt * nm; ++c) {
            std::vector<Expr> np, dp;
            size_t pos = 0;
            for (int part = 0; part < 2; ++part)
                for (int k = 0; k <= (part ? degd[c] : degn[c]); ++k)
                    for (auto& e : monos(k)) {
                        const Num& v = last[c][pos++];
                        if (v.is_zero()) continue;
                        std::vector<Expr> f{number(ctx, v)};
                        for (size_t i = 0; i < mv; ++i)
                            if (e[i]) f.push_back(pow_si(shifted[i], e[i]));
                        (part ? dp : np).push_back(mul(ctx, f));
                    }
            R.coefficients[c / nm][c % nm] = factor(together(div(add(ctx, np), add(ctx, dp))));
        }
        return R;
    }

    // samples in d, prime by prime; Thiele per coefficient; CRT + rational reconstruction
    struct Coef {
        std::vector<fmpz> num, den;  // CRT residues
        std::vector<Num> qnum, qden, last_num, last_den;
        size_t dn = 0, dd = 0;
    };
    std::vector<Coef> coefs(nt * nm);
    fmpz_t modulus;
    fmpz_init_set_ui(modulus, 1);
    int threads = opts.threads > 0 ? opts.threads : std::max(1, get_threads());
    bool finished = false;
    int stable = 0;
    for (int prime_no = 0; prime_no < 40 && !finished; ++prime_no) {
        p = n_nextprime(p, 1);
        Zp Z(p);
        std::vector<Thiele> th(nt * nm);
        ulong next_d = 7919;
        bool all_done = false;
        int rounds = 0;
        while (!all_done) {
            check_deadline();
            if (++rounds > 400) throw Error("InternalError", "E_INTERNAL", "ibp: the reconstruction in d did not converge");
            std::vector<ulong> ds((size_t)threads);
            for (auto& v : ds) v = (next_d += 104729) % p;
            std::vector<std::vector<ulong>> vals((size_t)threads);
            std::vector<char> ok((size_t)threads, 1);
            std::atomic<int> next{0};
            parallel_for(threads, [&](int) {
                for (;;) {
                    int k = next.fetch_add(1);
                    if (k >= threads) break;
                    Solve S = eliminate(Z, eqs, use, rank, order.size(), ds[(size_t)k], {});
                    std::unordered_map<uint32_t, std::map<uint32_t, ulong>> memo;
                    std::vector<ulong> v(nt * nm, 0);
                    for (size_t t = 0; t < nt && ok[(size_t)k]; ++t)
                        if (!target_zero[t])
                        for (auto& [m, c] : express(Z, S, target_rank[t], memo)) {
                            auto it = mpos.find(m);
                            if (it == mpos.end()) { ok[(size_t)k] = 0; break; }  // an unlucky point
                            v[t * nm + it->second] = c;
                        }
                    vals[(size_t)k] = std::move(v);
                }
            });
            ++R.samples;
            for (int k = 0; k < threads; ++k) {
                if (!ok[(size_t)k]) continue;
                for (size_t c = 0; c < th.size(); ++c) th[c].add(Z, ds[(size_t)k], vals[(size_t)k][c]);
            }
            all_done = std::all_of(th.begin(), th.end(), [](const Thiele& t) { return t.done; });
            R.samples += threads - 1;
        }
        // CRT
        bool consistent = true;
        std::vector<std::vector<ulong>> nums(th.size()), dens(th.size());
        for (size_t c = 0; c < th.size(); ++c) {
            th[c].rational(Z, nums[c], dens[c]);
            if (prime_no > 0 && (nums[c].size() != coefs[c].dn || dens[c].size() != coefs[c].dd)) consistent = false;
        }
        if (!consistent) continue;  // an unlucky prime
        ++R.primes;
        fmpz_t r;
        fmpz_init(r);
        for (size_t c = 0; c < th.size(); ++c) {
            Coef& C = coefs[c];
            if (prime_no == 0 || C.num.empty()) {
                C.dn = nums[c].size();
                C.dd = dens[c].size();
                C.num.assign(C.dn, fmpz());
                C.den.assign(C.dd, fmpz());
                for (auto& z : C.num) fmpz_init(&z);
                for (auto& z : C.den) fmpz_init(&z);
            }
            for (size_t k = 0; k < C.dn; ++k) {
                fmpz_CRT_ui(r, &C.num[k], modulus, nums[c][k], p, 0);
                fmpz_set(&C.num[k], r);
            }
            for (size_t k = 0; k < C.dd; ++k) {
                fmpz_CRT_ui(r, &C.den[k], modulus, dens[c][k], p, 0);
                fmpz_set(&C.den[k], r);
            }
        }
        fmpz_clear(r);
        fmpz_mul_ui(modulus, modulus, p);
        // rational reconstruction; done when it agrees with the previous prime's
        bool all_ok = true, same = true;
        fmpq_t q;
        fmpq_init(q);
        fmpq_t zero;
        fmpq_init(zero);
        for (auto& C : coefs) {
            std::vector<Num> rn, rd;
            for (auto& z : C.num) {
                if (!fmpq_reconstruct_fmpz(q, &z, modulus)) { all_ok = false; break; }
                rn.push_back(Num(q, zero));
            }
            if (!all_ok) break;
            for (auto& z : C.den) {
                if (!fmpq_reconstruct_fmpz(q, &z, modulus)) { all_ok = false; break; }
                rd.push_back(Num(q, zero));
            }
            if (!all_ok) break;
            if (rn != C.last_num || rd != C.last_den) same = false;
            C.last_num = rn;
            C.last_den = rd;
        }
        fmpq_clear(q);
        fmpq_clear(zero);
        if (all_ok && same && prime_no > 0) {
            if (++stable >= 1) finished = true;
        } else {
            stable = 0;
        }
    }
    fmpz_clear(modulus);
    for (auto& C : coefs) {
        for (auto& z : C.num) fmpz_clear(&z);
        for (auto& z : C.den) fmpz_clear(&z);
    }
    if (!finished) throw Error("InternalError", "E_INTERNAL", "ibp: the rational reconstruction did not stabilise");
    R.coefficients.assign(nt, std::vector<Expr>(nm));
    for (size_t t = 0; t < nt; ++t)
        for (size_t m = 0; m < nm; ++m) {
            const Coef& C = coefs[t * nm + m];
            std::vector<Expr> np, dp;
            for (size_t k = 0; k < C.last_num.size(); ++k) np.push_back(mul(number(ctx, C.last_num[k]), pow_si(d, (long)k)));
            for (size_t k = 0; k < C.last_den.size(); ++k) dp.push_back(mul(number(ctx, C.last_den[k]), pow_si(d, (long)k)));
            R.coefficients[t][m] = factor(div(add(ctx, np), add(ctx, dp)));
        }
    return R;
}

}  // namespace ibp
}  // namespace wolfsymb
