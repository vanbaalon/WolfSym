#include "de/de.hpp"
#include "core/cite.hpp"

#include <algorithm>
#include <functional>
#include <map>

#include "core/deadline.hpp"
#include "holonomic/pfaffian.hpp"
#include "holonomic/sources.hpp"
#include "core/error.hpp"
#include "expr/ops.hpp"
#include "io/lower.hpp"
#include "linear/symbolic_matrix.hpp"
#include "poly/poly.hpp"

namespace wolfsymb {
namespace de {

namespace {

Context* ctx_of(const Mat& A) {
    for (auto& r : A)
        for (auto& e : r) return e.ctx();
    return Context::default_context();
}

void check_square(const Mat& A, const char* what) {
    for (auto& r : A)
        if (r.size() != A.size()) throw UnsupportedDomainError(std::string(what) + ": a square matrix is needed");
    if (A.empty()) throw UnsupportedDomainError(std::string(what) + ": an empty matrix");
}

Mat mat_mul(const Mat& A, const Mat& B) {
    Context* ctx = ctx_of(A);
    size_t n = A.size(), m = B[0].size(), k = B.size();
    Mat C(n, std::vector<Expr>(m));
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < m; ++j) {
            std::vector<Expr> parts;
            for (size_t l = 0; l < k; ++l)
                if (!is_zero(A[i][l]) && !is_zero(B[l][j])) parts.push_back(mul(A[i][l], B[l][j]));
            C[i][j] = together(add(ctx, parts));
        }
    return C;
}

Mat mat_inverse(const Mat& T) {
    size_t n = T.size();
    std::vector<Expr> flat;
    for (auto& r : T) flat.insert(flat.end(), r.begin(), r.end());
    auto inv = symbolic_inverse(flat, n);
    if (!inv) throw UnsupportedDomainError("de: the gauge matrix is outside Q(x, ε, parameters)");
    Mat out(n, std::vector<Expr>(n));
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) out[i][j] = inv->values[i * n + j];
    return out;
}

bool has_symbol(const Expr& e, const Expr& s) {
    for (const Expr& n : postorder(e))
        if (n == s) return true;
    return false;
}

// valuation at t = 0 of a rational function, and its coefficient of t^k
long low_degree(const Expr& p, const Expr& t) {
    long low = LONG_MAX;
    for (auto& [ex, co] : coefficients(expand(p), {t})) low = std::min(low, ex[0]);
    return low;
}

long valuation(const Expr& r, const Expr& t) {
    if (is_zero(r)) return LONG_MAX / 4;
    auto [n, d] = fraction(together(r));
    return low_degree(n, t) - low_degree(d, t);
}

Expr laurent_coeff(const Expr& r, const Expr& t, long k) {
    Context* ctx = t.ctx();
    if (is_zero(r)) return ctx->zero();
    auto [num, den] = fraction(together(r));
    std::map<long, Expr> nm, dm;
    for (auto& [ex, co] : coefficients(expand(num), {t})) nm[ex[0]] = co;
    for (auto& [ex, co] : coefficients(expand(den), {t})) dm[ex[0]] = co;
    long ln = nm.begin()->first, ld = dm.begin()->first, v = ln - ld;
    if (k < v) return ctx->zero();
    long count = k - v + 1;
    std::vector<Expr> q;
    Expr d0 = dm.begin()->second;
    for (long i = 0; i < count; ++i) {
        std::vector<Expr> s{nm.count(ln + i) ? nm[ln + i] : ctx->zero()};
        for (long j = 1; j <= i; ++j)
            if (dm.count(ld + j)) s.push_back(neg(mul(dm[ld + j], q[(size_t)(i - j)])));
        q.push_back(together(div(add(ctx, s), d0)));
    }
    return q.back();
}

std::vector<Expr> linear_poles(const Mat& A, const Expr& x) {
    std::vector<Expr> out;
    auto known = [&](const Expr& p) {
        for (auto& q : out)
            if (is_zero(together(sub(p, q)))) return true;
        return false;
    };
    for (auto& row : A)
        for (auto& e : row) {
            if (is_zero(e)) continue;
            auto [num, den] = fraction(together(e));
            std::function<void(const Expr&)> walk = [&](const Expr& f) {
                if (f.kind() == Kind::Mul) { for (auto& g : as<MulNode>(f).factors) walk(g); return; }
                if (f.kind() == Kind::Pow && is_integer_number(as<PowNode>(f).exp)) { walk(as<PowNode>(f).base); return; }
                long deg = degree(f, x);
                if (deg <= 0) return;
                if (deg > 1)
                    throw UnsupportedDomainError("de: the singular factor " + print_text(f, "surface") +
                                                 " is not linear in x (algebraic singular points are not supported yet)");
                std::map<long, Expr> cs;
                for (auto& [ex, co] : coefficients(expand(f), {x})) cs[ex[0]] = co;
                Expr p = together(neg(div(cs.count(0) ? cs[0] : x.ctx()->zero(), cs[1])));
                if (!known(p)) out.push_back(p);
            };
            walk(factor(den));
        }
    return out;
}

// Nullspace over Q(ε, parameters) by Gaussian elimination (rows are equations, columns unknowns).
std::vector<std::vector<Expr>> nullspace(std::vector<std::vector<Expr>> M, size_t ncols, Context* ctx) {
    std::vector<int> pivot_col;
    size_t r = 0;
    for (size_t c = 0; c < ncols && r < M.size(); ++c) {
        check_deadline();
        size_t piv = M.size();
        for (size_t i = r; i < M.size(); ++i) {
            M[i][c] = together(M[i][c]);
            if (!is_zero(M[i][c])) {
                if (piv == M.size() || (M[i][c].kind() == Kind::Number && M[piv][c].kind() != Kind::Number)) piv = i;
            }
        }
        if (piv == M.size()) continue;
        std::swap(M[r], M[piv]);
        Expr inv = div(ctx->one(), M[r][c]);
        for (size_t j = c; j < ncols; ++j) M[r][j] = together(mul(M[r][j], inv));
        for (size_t i = 0; i < M.size(); ++i) {
            if (i == r) continue;
            Expr f = together(M[i][c]);
            if (is_zero(f)) continue;
            for (size_t j = c; j < ncols; ++j) M[i][j] = together(sub(M[i][j], mul(f, M[r][j])));
        }
        pivot_col.push_back((int)c);
        ++r;
    }
    std::vector<char> is_piv(ncols, 0);
    for (int c : pivot_col) is_piv[(size_t)c] = 1;
    std::vector<std::vector<Expr>> basis;
    for (size_t f = 0; f < ncols; ++f) {
        if (is_piv[f]) continue;
        std::vector<Expr> v(ncols, ctx->zero());
        v[f] = ctx->one();
        for (size_t k = 0; k < pivot_col.size(); ++k) v[(size_t)pivot_col[k]] = together(neg(M[k][f]));
        basis.push_back(v);
    }
    return basis;
}

}  // namespace

Mat gauge_transform(const Mat& A, const Mat& T, const Expr& x) {
    check_square(A, "gauge_transform");
    check_square(T, "gauge_transform");
    Mat Ti = mat_inverse(T);
    Mat dT(T.size(), std::vector<Expr>(T.size()));
    for (size_t i = 0; i < T.size(); ++i)
        for (size_t j = 0; j < T.size(); ++j) dT[i][j] = diff(T[i][j], x);
    Mat a = mat_mul(mat_mul(Ti, A), T), b = mat_mul(Ti, dT);
    for (size_t i = 0; i < a.size(); ++i)
        for (size_t j = 0; j < a.size(); ++j) a[i][j] = factor(together(sub(a[i][j], b[i][j])));
    return a;
}

std::vector<SingularPoint> singular_points(const Mat& A, const Expr& x) {
    check_square(A, "singular_points");
    Context* ctx = x.ctx();
    Expr t = symbol(ctx, "deLocalT");
    std::vector<SingularPoint> out;
    auto analyse = [&](const Mat& B, SingularPoint sp) {
        long v = LONG_MAX / 4;
        for (auto& row : B)
            for (auto& e : row) v = std::min(v, valuation(e, t));
        if (v >= 0) return;
        sp.rank = -v - 1;
        sp.residue.assign(B.size(), std::vector<Expr>(B.size()));
        for (size_t i = 0; i < B.size(); ++i)
            for (size_t j = 0; j < B.size(); ++j) sp.residue[i][j] = factor(laurent_coeff(B[i][j], t, -1));
        out.push_back(std::move(sp));
    };
    for (const Expr& p : linear_poles(A, x)) {
        ExprMap<Expr> at{{x, add(p, t)}};
        Mat B(A.size(), std::vector<Expr>(A.size()));
        for (size_t i = 0; i < A.size(); ++i)
            for (size_t j = 0; j < A.size(); ++j) B[i][j] = together(substitute(A[i][j], at));
        SingularPoint sp;
        sp.point = p;
        analyse(B, sp);
    }
    {
        ExprMap<Expr> at{{x, pow_si(t, -1)}};
        Mat B(A.size(), std::vector<Expr>(A.size()));
        for (size_t i = 0; i < A.size(); ++i)
            for (size_t j = 0; j < A.size(); ++j) B[i][j] = together(neg(mul(pow_si(t, -2), substitute(A[i][j], at))));
        SingularPoint sp;
        sp.point = ctx->zero();
        sp.infinity = true;
        analyse(B, sp);
    }
    return out;
}

bool is_fuchsian(const Mat& A, const Expr& x) {
    for (auto& sp : singular_points(A, x))
        if (sp.rank > 0) return false;
    return true;
}

bool is_epsilon_form(const Mat& A, const Expr& eps) {
    for (auto& row : A)
        for (auto& e : row)
            if (has_symbol(together(div(e, eps)), eps)) return false;
    return true;
}

Mat epsilon_factor(const Mat& A, const Expr& x, const Expr& eps) {
    check_square(A, "epsilon_factor");
    Context* ctx = x.ctx();
    size_t n = A.size();
    auto sps = singular_points(A, x);
    for (auto& sp : sps)
        if (sp.rank > 0)
            throw UnsupportedDomainError("epsilon_factor: the system is not Fuchsian (Poincaré rank " + std::to_string(sp.rank) +
                                         " at " + (sp.infinity ? std::string("infinity") : print_text(sp.point, "surface")) +
                                         "); reduce it first (Lee's balances)");
    Expr mu = number(ctx, Num(3, 11));
    // A_k(ε) X - (ε/μ) X A_k(μ) = 0 for every finite residue
    std::vector<std::vector<Expr>> rows;
    ExprMap<Expr> at_mu{{eps, mu}};
    Expr ratio = div(eps, mu);
    for (auto& sp : sps) {
        if (sp.infinity) continue;
        const Mat& R = sp.residue;
        Mat Rm(n, std::vector<Expr>(n));
        for (size_t i = 0; i < n; ++i)
            for (size_t j = 0; j < n; ++j) Rm[i][j] = together(substitute(R[i][j], at_mu));
        for (size_t i = 0; i < n; ++i)
            for (size_t j = 0; j < n; ++j) {
                std::vector<Expr> row(n * n, ctx->zero());
                for (size_t l = 0; l < n; ++l) {
                    row[l * n + j] = add(row[l * n + j], R[i][l]);                   // (A X)_ij
                    row[i * n + l] = sub(row[i * n + l], mul(ratio, Rm[l][j]));      // (X A(μ))_ij
                }
                rows.push_back(row);
            }
    }
    auto basis = nullspace(rows, n * n, ctx);
    if (basis.empty()) throw UnsupportedDomainError("epsilon_factor: no constant gauge factorises ε (normalise the eigenvalues first, or the system has no ε-form by a "
                                             "rational transformation)");
    // a generic invertible combination
    const long coef[] = {1, 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31};
    for (int attempt = 0; attempt < 6; ++attempt) {
        Mat X(n, std::vector<Expr>(n, ctx->zero()));
        for (size_t b = 0; b < basis.size(); ++b) {
            Expr c = integer(ctx, coef[(b + (size_t)attempt) % 12] + attempt);
            for (size_t i = 0; i < n; ++i)
                for (size_t j = 0; j < n; ++j) X[i][j] = add(X[i][j], mul(c, basis[b][i * n + j]));
        }
        std::vector<Expr> flat;
        for (auto& r : X)
            for (auto& e : r) flat.push_back(together(e));
        auto det = symbolic_det(flat, n);
        if (det && !is_zero(*det)) {
            for (auto& r : X)
                for (auto& e : r) e = factor(together(e));
            return X;
        }
    }
    throw UnsupportedDomainError("epsilon_factor: no invertible constant gauge found (the system is not ε-factorisable "
                                 "by a constant transformation)");
}

std::vector<Expr> solve_canonical(const Mat& A, const Expr& x, const Expr& eps, const Mat& boundary, int order) {
    WOLFSYMB_CITE("Henn2013");
    check_square(A, "solve_canonical");
    Context* ctx = x.ctx();
    size_t n = A.size();
    if (!is_epsilon_form(A, eps)) throw UnsupportedDomainError("solve_canonical: the system is not in ε-form");
    if ((int)boundary.size() < order + 1)
        throw UnsupportedDomainError("solve_canonical: boundary values for every order 0.." + std::to_string(order) + " are needed");
    for (auto& b : boundary)
        if (b.size() != n) throw UnsupportedDomainError("solve_canonical: a boundary vector has the wrong length");
    auto sps = singular_points(A, x);
    std::vector<Expr> letters;
    std::vector<Mat> M;
    for (auto& sp : sps) {
        if (sp.rank > 0) throw UnsupportedDomainError("solve_canonical: the system is not Fuchsian");
        if (sp.infinity) continue;
        letters.push_back(sp.point);
        Mat m(n, std::vector<Expr>(n));
        for (size_t i = 0; i < n; ++i)
            for (size_t j = 0; j < n; ++j) m[i][j] = together(div(sp.residue[i][j], eps));
        M.push_back(m);
    }
    // the regular (polynomial) part must vanish for a d log form
    {
        std::vector<std::vector<Expr>> R(n, std::vector<Expr>(n));
        for (size_t i = 0; i < n; ++i)
            for (size_t j = 0; j < n; ++j) {
                std::vector<Expr> parts{A[i][j]};
                for (size_t k = 0; k < M.size(); ++k) parts.push_back(neg(div(mul(eps, M[k][i][j]), sub(x, letters[k]))));
                if (!is_zero(together(add(ctx, parts))))
                    throw UnsupportedDomainError("solve_canonical: A is not Σ M_i/(x - x_i) (a polynomial part remains)");
            }
    }
    // words w with P_w = M_{w1} ... M_{wj}
    struct WordData { std::vector<int> w; Mat P; };
    std::vector<std::vector<Expr>> comp(n);  // parts per component
    std::vector<WordData> layer{{{}, Mat(n, std::vector<Expr>(n, ctx->zero()))}};
    for (size_t i = 0; i < n; ++i) layer[0].P[i][i] = ctx->one();
    const Head* G = ctx->function("mpl", -1);
    for (int j = 0; j <= order; ++j) {
        check_deadline();
        for (auto& wd : layer) {
            std::vector<Expr> gargs{x};
            for (int l : wd.w) gargs.push_back(letters[(size_t)l]);
            Expr g = wd.w.empty() ? ctx->one() : call(G, gargs, ctx);
            for (int k = j; k <= order; ++k) {
                const auto& c = boundary[(size_t)(k - j)];
                for (size_t r = 0; r < n; ++r) {
                    std::vector<Expr> s;
                    for (size_t q = 0; q < n; ++q)
                        if (!is_zero(wd.P[r][q]) && !is_zero(c[q])) s.push_back(mul(wd.P[r][q], c[q]));
                    Expr v = together(add(ctx, s));
                    if (!is_zero(v)) comp[r].push_back(mul(ctx, {pow_si(eps, k), v, g}));
                }
            }
        }
        if (j == order) break;
        std::vector<WordData> next;
        for (auto& wd : layer)
            for (size_t l = 0; l < M.size(); ++l) {
                Mat P = mat_mul(wd.P, M[l]);
                bool zero = true;
                for (auto& row : P)
                    for (auto& e : row) zero &= is_zero(e);
                if (zero) continue;
                std::vector<int> w2 = wd.w;
                w2.push_back((int)l);
                next.push_back({w2, P});
            }
        layer = std::move(next);
    }
    std::vector<Expr> out;
    for (auto& parts : comp) out.push_back(add(ctx, parts));
    return out;
}


// ---------------------------------------------------------------- Lee's balances (after Fuchsia, arXiv:1701.04269)

namespace {

struct Pt {
    Expr p;
    bool inf = false;
};

bool same_pt(const Pt& a, const Pt& b) { return a.inf == b.inf && (a.inf || is_zero(together(sub(a.p, b.p)))); }

Mat identity(size_t n, Context* ctx) {
    Mat I(n, std::vector<Expr>(n, ctx->zero()));
    for (size_t i = 0; i < n; ++i) I[i][i] = ctx->one();
    return I;
}

// A in the local coordinate t at a point (x = p + t, or x = 1/t with dx = -dt/t^2)
Mat local(const Mat& A, const Expr& x, const Pt& pt, const Expr& t) {
    size_t n = A.size();
    Mat B(n, std::vector<Expr>(n));
    ExprMap<Expr> at{{x, pt.inf ? pow_si(t, -1) : add(pt.p, t)}};
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) {
            Expr e = substitute(A[i][j], at);
            B[i][j] = together(pt.inf ? neg(mul(pow_si(t, -2), e)) : e);
        }
    return B;
}

// the coefficient of t^-(rank+1) (the residue for rank 0)
Mat leading(const Mat& A, const Expr& x, const Pt& pt, long rank) {
    Expr t = symbol(x.ctx(), "deLocalT");
    Mat B = local(A, x, pt, t);
    for (auto& r : B)
        for (auto& e : r) e = together(laurent_coeff(e, t, -rank - 1));
    return B;
}

Mat transpose(const Mat& A) {
    Mat T(A[0].size(), std::vector<Expr>(A.size()));
    for (size_t i = 0; i < A.size(); ++i)
        for (size_t j = 0; j < A[0].size(); ++j) T[j][i] = A[i][j];
    return T;
}

std::vector<std::vector<Expr>> kernel(const Mat& A, Context* ctx) { return nullspace(A, A[0].size(), ctx); }

struct Eig {
    Expr lam;
    std::vector<std::vector<Expr>> right, left;
};

// eigenvalues rational in the parameters (linear factors of the characteristic polynomial) with eigenvectors
std::vector<Eig> eigen(const Mat& R, Context* ctx) {
    size_t n = R.size();
    Expr L = symbol(ctx, "deLambda");
    std::vector<Expr> flat;
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) flat.push_back(i == j ? sub(R[i][j], L) : R[i][j]);
    auto det = symbolic_det(flat, n);
    std::vector<Expr> lams;
    if (det) {
        Expr num = fraction(together(*det)).first;
        std::function<void(const Expr&)> walk = [&](const Expr& f) {
            if (f.kind() == Kind::Mul) { for (auto& g : as<MulNode>(f).factors) walk(g); return; }
            if (f.kind() == Kind::Pow && is_integer_number(as<PowNode>(f).exp)) { walk(as<PowNode>(f).base); return; }
            if (degree(f, L) != 1) return;
            std::map<long, Expr> cs;
            for (auto& [ex, co] : coefficients(expand(f), {L})) cs[ex[0]] = co;
            Expr lam = together(neg(div(cs.count(0) ? cs[0] : ctx->zero(), cs[1])));
            for (auto& q : lams)
                if (is_zero(together(sub(q, lam)))) return;
            lams.push_back(lam);
        };
        walk(factor(num));
    }
    std::vector<Eig> out;
    for (auto& lam : lams) {
        Mat S = R;
        for (size_t i = 0; i < n; ++i) S[i][i] = together(sub(S[i][i], lam));
        out.push_back({lam, kernel(S, ctx), kernel(transpose(S), ctx)});
    }
    return out;
}

Expr dot(const std::vector<Expr>& v, const std::vector<Expr>& u, Context* ctx) {
    std::vector<Expr> parts;
    for (size_t i = 0; i < v.size(); ++i)
        if (!is_zero(v[i]) && !is_zero(u[i])) parts.push_back(mul(v[i], u[i]));
    return together(add(ctx, parts));
}

// B = (1 - P) + k P: k = (x - x2)/(x - x1); -(x - x2) for x1 = ∞; -1/(x - x1) for x2 = ∞
Expr balance_k(const Pt& a, const Pt& b, const Expr& x) {
    if (a.inf) return neg(sub(x, b.p));
    if (b.inf) return neg(pow_si(sub(x, a.p), -1));
    return div(sub(x, b.p), sub(x, a.p));
}

Mat balance_matrix(const Mat& P, const Pt& a, const Pt& b, const Expr& x) {
    Context* ctx = x.ctx();
    Expr k = balance_k(a, b, x);
    size_t n = P.size();
    Mat B(n, std::vector<Expr>(n));
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j)
            B[i][j] = together(add(i == j ? ctx->one() : ctx->zero(), mul(sub(k, ctx->one()), P[i][j])));
    return B;
}

// M' = B^-1 (M B - B') = (coP + P/k) M (coP + k P) - (k'/k) P
Mat balance_apply(const Mat& M, const Mat& P, const Pt& a, const Pt& b, const Expr& x) {
    Context* ctx = x.ctx();
    size_t n = M.size();
    Expr k = balance_k(a, b, x), dk = diff(k, x);
    Mat L(n, std::vector<Expr>(n)), R(n, std::vector<Expr>(n));
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) {
            Expr id = i == j ? ctx->one() : ctx->zero();
            L[i][j] = together(add(id, mul(sub(pow_si(k, -1), ctx->one()), P[i][j])));
            R[i][j] = together(add(id, mul(sub(k, ctx->one()), P[i][j])));
        }
    Mat out = mat_mul(mat_mul(L, M), R);
    Expr c = together(div(dk, k));
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) out[i][j] = factor(together(sub(out[i][j], mul(c, P[i][j]))));
    return out;
}

Mat projector(const std::vector<Expr>& u, const std::vector<Expr>& v, const Expr& s) {
    size_t n = u.size();
    Mat P(n, std::vector<Expr>(n));
    for (size_t i = 0; i < n; ++i)
        for (size_t j = 0; j < n; ++j) P[i][j] = together(div(mul(u[i], v[j]), s));
    return P;
}

std::vector<std::vector<Expr>> units(size_t n, Context* ctx) {
    std::vector<std::vector<Expr>> out;
    for (size_t i = 0; i < n; ++i) {
        std::vector<Expr> e(n, ctx->zero());
        e[i] = ctx->one();
        out.push_back(e);
    }
    return out;
}

// Σ over points of positive Poincaré rank of rank (n + 1) + rank of the leading matrix
long irregularity(const Mat& M, const Expr& x) {
    size_t n = M.size();
    long m = 0;
    for (auto& sp : singular_points(M, x)) {
        if (sp.rank <= 0) continue;
        Mat A0 = leading(M, x, {sp.point, sp.infinity}, sp.rank);
        m += sp.rank * (long)(n + 1) + (long)(n - kernel(A0, x.ctx()).size());
    }
    return m;
}

// regular points 1, -1, 2, -2, ... that are not singular
std::vector<Pt> fresh_points(const std::vector<SingularPoint>& sps, Context* ctx, size_t count) {
    std::vector<Pt> out;
    for (long c = 1; out.size() < count && c < 1000; ++c)
        for (long s : {c, -c}) {
            Pt q{integer(ctx, s), false};
            bool hit = false;
            for (auto& sp : sps) hit = hit || same_pt(q, {sp.point, sp.infinity});
            if (!hit && out.size() < count) out.push_back(q);
        }
    return out;
}

}  // namespace

Mat balance(const Mat& P, const Expr& x1, bool x1_inf, const Expr& x2, bool x2_inf, const Expr& x) {
    return balance_matrix(P, {x1, x1_inf}, {x2, x2_inf}, x);
}

std::pair<Mat, Mat> fuchsify(const Mat& A, const Expr& x) {
    WOLFSYMB_CITE("Lee2015");
    check_square(A, "fuchsify");
    Context* ctx = x.ctx();
    size_t n = A.size();
    Mat M = A, T = identity(n, ctx);
    long cur = irregularity(M, x);
    for (int iter = 0; cur > 0; ++iter) {
        check_deadline();
        if (iter > 64 * (int)n) throw UnsupportedDomainError("fuchsify: no progress after many balances");
        auto sps = singular_points(M, x);
        const SingularPoint* bad = nullptr;
        for (auto& sp : sps)
            if (sp.rank > 0 && (!bad || sp.rank > bad->rank)) bad = &sp;
        Pt here{bad->point, bad->infinity};
        Mat A0 = leading(M, x, here, bad->rank);
        auto rker = kernel(A0, ctx), lker = kernel(transpose(A0), ctx);
        if (rker.empty())
            throw UnsupportedDomainError("fuchsify: the leading matrix at " +
                                         (here.inf ? std::string("infinity") : print_text(here.p, "surface")) +
                                         " is invertible (an irregular singularity; the system cannot be made Fuchsian)");
        // candidate partners: the other singular points (and infinity), then regular points
        std::vector<std::pair<Pt, long>> partners;  // point, rank (-1: regular)
        bool inf_seen = false;
        for (auto& sp : sps) {
            Pt q{sp.point, sp.infinity};
            inf_seen = inf_seen || sp.infinity;
            if (!same_pt(q, here)) partners.push_back({q, sp.rank});
        }
        if (!inf_seen && !here.inf) partners.push_back({Pt{ctx->zero(), true}, -1});
        for (auto& q : fresh_points(sps, ctx, 2)) partners.push_back({q, -1});
        long best = cur;
        Mat bestM, bestB;
        for (int pass = 0; pass < 2 && bestM.empty(); ++pass)
            for (auto& [q, rank] : partners) {
                if ((rank < 0) != (pass == 1)) continue;
                std::vector<std::vector<Expr>> qr, ql;  // invariant vectors at the partner
                if (rank < 0) qr = ql = units(n, ctx);
                else
                    for (auto& e : eigen(leading(M, x, q, rank), ctx)) {
                        qr.insert(qr.end(), e.right.begin(), e.right.end());
                        ql.insert(ql.end(), e.left.begin(), e.left.end());
                    }
                auto consider = [&](const std::vector<Expr>& u, const std::vector<Expr>& v, const Pt& a, const Pt& b) {
                    Expr s = dot(v, u, ctx);
                    if (is_zero(s)) return;
                    Mat P = projector(u, v, s);
                    Mat M2 = balance_apply(M, P, a, b, x);
                    long m2 = irregularity(M2, x);
                    if (m2 < best) { best = m2; bestM = M2; bestB = balance_matrix(P, a, b, x); }
                };
                for (auto& u : rker)
                    for (auto& v : ql) consider(u, v, here, q);  // lowers the order at `here` (A0 u = 0)
                for (auto& v : lker)
                    for (auto& u : qr) consider(u, v, q, here);  // v A0 = 0
            }
        if (bestM.empty())
            throw UnsupportedDomainError("fuchsify: no rank-one balance lowers the Poincaré rank at " +
                                         (here.inf ? std::string("infinity") : print_text(here.p, "surface")) +
                                         " (Moser-irreducible here, or a higher-rank projector is needed)");
        M = bestM;
        T = mat_mul(T, bestB);
        cur = best;
    }
    for (auto& r : T)
        for (auto& e : r) e = factor(together(e));
    return {M, T};
}

std::pair<Mat, Mat> normalize(const Mat& A, const Expr& x, const Expr& eps) {
    check_square(A, "normalize");
    Context* ctx = x.ctx();
    size_t n = A.size();
    Mat M = A, T = identity(n, ctx);
    ExprMap<Expr> at0{{eps, ctx->zero()}};
    Num half(1, 2), mhalf(-1, 2);
    for (int iter = 0;; ++iter) {
        check_deadline();
        if (iter > 64 * (int)n) throw UnsupportedDomainError("normalize: no progress after many balances");
        auto sps = singular_points(M, x);
        struct Side { Pt pt; std::vector<Expr> vec; };
        std::vector<Side> low, high;  // right eigenvectors with λ(0) < -1/2, left ones with λ(0) >= 1/2
        for (auto& sp : sps) {
            if (sp.rank > 0) throw UnsupportedDomainError("normalize: the system is not Fuchsian (use fuchsify first)");
            for (auto& e : eigen(sp.residue, ctx)) {
                Expr l0 = together(substitute(e.lam, at0));
                if (!is_number(l0))
                    throw UnsupportedDomainError("normalize: the residue eigenvalue " + print_text(e.lam, "surface") +
                                                 " is not a rational number at eps = 0");
                if (num_of(l0).compare(mhalf) < 0)
                    for (auto& u : e.right) low.push_back({{sp.point, sp.infinity}, u});
                if (num_of(l0).compare(half) >= 0)
                    for (auto& v : e.left) high.push_back({{sp.point, sp.infinity}, v});
            }
        }
        if (low.empty() && high.empty()) break;
        bool done = false;
        for (auto& lo : low) {
            for (auto& hi : high) {
                if (same_pt(lo.pt, hi.pt)) continue;
                Expr s = dot(hi.vec, lo.vec, ctx);
                if (is_zero(s)) continue;
                Mat P = projector(lo.vec, hi.vec, s);
                M = balance_apply(M, P, lo.pt, hi.pt, x);
                T = mat_mul(T, balance_matrix(P, lo.pt, hi.pt, x));
                done = true;
                break;
            }
            if (done) break;
        }
        if (done) continue;
        // no compatible pair: move one unit through a regular point (Fuchsia's fallback)
        Pt r = fresh_points(sps, ctx, 1)[0];
        bool inf_singular = false;
        for (auto& sp : sps) inf_singular = inf_singular || sp.infinity;
        if (!inf_singular) r = Pt{ctx->zero(), true};
        const Side& sd = !low.empty() ? low[0] : high[0];
        std::vector<Expr> w;
        for (auto& e : units(n, ctx))
            if (!is_zero(dot(e, sd.vec, ctx))) { w = e; break; }
        Mat P = !low.empty() ? projector(sd.vec, w, dot(w, sd.vec, ctx)) : projector(w, sd.vec, dot(sd.vec, w, ctx));
        Pt a = !low.empty() ? sd.pt : r, b = !low.empty() ? r : sd.pt;
        M = balance_apply(M, P, a, b, x);
        T = mat_mul(T, balance_matrix(P, a, b, x));
    }
    for (auto& r : T)
        for (auto& e : r) e = factor(together(e));
    return {M, T};
}

namespace {

std::pair<Mat, Mat> epsilon_form_whole(const Mat& A, const Expr& x, const Expr& eps) {
    auto [M1, T1] = fuchsify(A, x);
    auto [M2, T2] = normalize(M1, x, eps);
    Mat X = epsilon_factor(M2, x, eps);
    return {gauge_transform(M2, X, x), mat_mul(mat_mul(T1, T2), X)};
}

Mat sub_block(const Mat& A, size_t r0, size_t r1, size_t c0, size_t c1) {
    Mat B(r1 - r0, std::vector<Expr>(c1 - c0));
    for (size_t i = r0; i < r1; ++i)
        for (size_t j = c0; j < c1; ++j) B[i - r0][j - c0] = A[i][j];
    return B;
}

// Solve d + (eps/p)(a0 d - d c0) + b0/p = 0 for the ni x nj matrix d.
Mat solve_offdiag(const Mat& a0, const Mat& c0, const Mat& b0, long p, const Expr& eps, Context* ctx) {
    size_t ni = a0.size(), nj = c0.size(), N = ni * nj;
    Expr f = div(eps, integer(ctx, p));
    std::vector<std::vector<Expr>> rows;
    for (size_t i = 0; i < ni; ++i)
        for (size_t j = 0; j < nj; ++j) {
            std::vector<Expr> row(N + 1, ctx->zero());
            row[i * nj + j] = ctx->one();
            for (size_t l = 0; l < ni; ++l) row[l * nj + j] = add(row[l * nj + j], mul(f, a0[i][l]));
            for (size_t l = 0; l < nj; ++l) row[i * nj + l] = sub(row[i * nj + l], mul(f, c0[l][j]));
            row[N] = div(b0[i][j], integer(ctx, p));
            rows.push_back(row);
        }
    for (auto& v : nullspace(rows, N + 1, ctx)) {
        Expr last = together(v[N]);
        if (is_zero(last)) continue;
        Mat d(ni, std::vector<Expr>(nj));
        for (size_t i = 0; i < ni; ++i)
            for (size_t j = 0; j < nj; ++j) d[i][j] = together(div(v[i * nj + j], last));
        return d;
    }
    throw UnsupportedDomainError("epsilon_form: an off-diagonal block cannot be made Fuchsian");
}

}  // namespace

std::pair<Mat, std::vector<size_t>> block_triangular(const Mat& A) {
    check_square(A, "block_triangular");
    size_t n = A.size();
    // Tarjan: i -> j when A[i][j] != 0; components come out dependencies first
    std::vector<long> index(n, -1), low(n, 0);
    std::vector<char> on(n, 0);
    std::vector<size_t> stack, order, sizes;
    long counter = 0;
    std::function<void(size_t)> visit = [&](size_t v) {
        index[v] = low[v] = counter++;
        stack.push_back(v);
        on[v] = 1;
        for (size_t w = 0; w < n; ++w) {
            if (w == v || is_zero(A[v][w])) continue;
            if (index[w] < 0) { visit(w); low[v] = std::min(low[v], low[w]); }
            else if (on[w]) low[v] = std::min(low[v], index[w]);
        }
        if (low[v] == index[v]) {
            std::vector<size_t> comp;
            size_t w;
            do { w = stack.back(); stack.pop_back(); on[w] = 0; comp.push_back(w); } while (w != v);
            std::sort(comp.begin(), comp.end());
            order.insert(order.end(), comp.begin(), comp.end());
            sizes.push_back(comp.size());
        }
    };
    for (size_t v = 0; v < n; ++v)
        if (index[v] < 0) visit(v);
    Context* ctx = ctx_of(A);
    Mat T(n, std::vector<Expr>(n, ctx->zero()));
    for (size_t k = 0; k < n; ++k) T[order[k]][k] = ctx->one();
    return {T, sizes};
}

std::pair<Mat, Mat> epsilon_form(const Mat& A, const Expr& x, const Expr& eps) {
    WOLFSYMB_CITE("Lee2015");
    check_square(A, "epsilon_form");
    Context* ctx = x.ctx();
    size_t n = A.size();
    auto [P, sizes] = block_triangular(A);
    if (sizes.size() == 1) return epsilon_form_whole(A, x, eps);
    Mat M = gauge_transform(A, P, x), T = P;
    std::vector<size_t> start{0};
    for (size_t s : sizes) start.push_back(start.back() + s);
    size_t nb = sizes.size();
    // 1. each diagonal block to ε-form
    {
        Mat D = identity(n, ctx);
        for (size_t b = 0; b < nb; ++b) {
            Mat blk = sub_block(M, start[b], start[b + 1], start[b], start[b + 1]);
            Mat Tb = epsilon_form_whole(blk, x, eps).second;
            for (size_t i = 0; i < sizes[b]; ++i)
                for (size_t j = 0; j < sizes[b]; ++j) D[start[b] + i][start[b] + j] = Tb[i][j];
        }
        M = gauge_transform(M, D, x);
        T = mat_mul(T, D);
    }
    // 2. off-diagonal blocks Fuchsian: I + (d/(x - x0)^p in block (i, j)), d x^p at infinity
    Expr t = symbol(ctx, "deLocalT");
    for (int sweep = 0;; ++sweep) {
        check_deadline();
        if (sweep > 64 * (int)n) throw UnsupportedDomainError("epsilon_form: no progress on the off-diagonal blocks");
        bool changed = false;
        for (size_t bi = 1; bi < nb && !changed; ++bi)
            for (size_t bj = 0; bj < bi && !changed; ++bj) {
                Mat off = sub_block(M, start[bi], start[bi + 1], start[bj], start[bj + 1]);
                bool zero = true;
                for (auto& r : off)
                    for (auto& e : r) zero = zero && is_zero(e);
                if (zero) continue;
                // ranks of the off-diagonal block, at the singular points of the whole matrix
                for (auto& sp : singular_points(M, x)) {
                    Pt pt{sp.point, sp.infinity};
                    Mat loc = local(off, x, pt, t);
                    long v = LONG_MAX / 4;
                    for (auto& r : loc)
                        for (auto& e : r) v = std::min(v, valuation(e, t));
                    long p = -v - 1;
                    if (p < 1) continue;
                    Mat b0(loc.size(), std::vector<Expr>(loc[0].size()));
                    for (size_t i = 0; i < loc.size(); ++i)
                        for (size_t j = 0; j < loc[0].size(); ++j) b0[i][j] = together(laurent_coeff(loc[i][j], t, -p - 1));
                    auto res = [&](size_t b) {
                        Mat r = leading(sub_block(M, start[b], start[b + 1], start[b], start[b + 1]), x, pt, 0);
                        for (auto& row : r)
                            for (auto& e : row) e = together(div(e, eps));
                        return r;
                    };
                    Mat d = solve_offdiag(res(bi), res(bj), b0, p, eps, ctx);
                    Expr shape = pt.inf ? pow_si(x, p) : pow_si(sub(x, pt.p), -p);
                    Mat G = identity(n, ctx);
                    for (size_t i = 0; i < sizes[bi]; ++i)
                        for (size_t j = 0; j < sizes[bj]; ++j) G[start[bi] + i][start[bj] + j] = together(mul(d[i][j], shape));
                    M = gauge_transform(M, G, x);
                    T = mat_mul(T, G);
                    changed = true;
                    break;
                }
            }
        if (!changed) break;
    }
    // 3. a constant ε-factorising gauge for the whole matrix
    Mat X = epsilon_factor(M, x, eps);
    M = gauge_transform(M, X, x);
    T = mat_mul(T, X);
    for (auto& r : T)
        for (auto& e : r) e = factor(together(e));
    return {M, T};
}

Transport transport(const std::vector<Mat>& A, const std::vector<Expr>& vars, const std::vector<std::vector<Expr>>& path,
                    const Mat& initial, long digits) {
    namespace H = holo;
    if (A.empty() || A.size() != vars.size())
        throw UnsupportedDomainError("transport: one matrix per variable is needed");
    for (auto& m : A) check_square(m, "transport");
    Context* ctx = vars[0].ctx();
    size_t n = A[0].size(), d = vars.size();
    for (auto& m : A)
        if (m.size() != n) throw UnsupportedDomainError("transport: the matrices have different sizes");
    if (path.size() < 2) throw UnsupportedDomainError("transport: a path of at least two points is needed");
    for (auto& pt : path)
        if (pt.size() != d) throw UnsupportedDomainError("transport: each path point needs one coordinate per variable");
    // common denominator
    Expr D = ctx->one();
    for (auto& m : A)
        for (auto& r : m)
            for (auto& e : r) {
                if (is_zero(e)) continue;
                Expr den = fraction(together(e)).second;
                Expr g = gcd_poly(D, den);
                D = expand(cancel(div(mul(D, den), g)));
            }
    auto mpoly = [&](const Expr& p) {
        H::MPoly out;
        for (auto& [ex, co] : coefficients(expand(p), vars)) {
            if (!free_symbols(co).empty())
                throw UnsupportedDomainError("transport: the coefficient " + print_text(co, "surface") +
                                             " is not numeric (substitute values for eps and the parameters)");
            std::vector<int> e2;
            for (long k : ex) e2.push_back((int)k);
            out.exps.push_back(e2);
            out.coef.push_back(H::expr_source(co));
        }
        return out;
    };
    H::PfaffianSystem sys;
    sys.nvars = (int)d;
    sys.rank = (int)n;
    sys.den = mpoly(D);
    for (auto& m : A) {
        std::vector<H::MPoly> entries;
        for (auto& r : m)
            for (auto& e : r) {
                Expr num = is_zero(e) ? ctx->zero() : cancel(mul(e, D));
                if (!is_zero(num) && !is_number(fraction(together(num)).second))
                    throw UnsupportedDomainError("transport: internal error (entry not polynomial over the denominator)");
                entries.push_back(mpoly(num));
            }
        sys.num.push_back(entries);
    }
    std::vector<std::vector<H::Source>> pts;
    for (auto& pt : path) {
        std::vector<H::Source> v;
        for (auto& c : pt) v.push_back(H::expr_source(c));
        pts.push_back(v);
    }
    std::vector<std::vector<H::Source>> right;
    for (auto& r : initial) {
        std::vector<H::Source> v;
        for (auto& c : r) v.push_back(H::expr_source(c));
        right.push_back(v);
    }
    if (!initial.empty() && initial.size() != n) throw UnsupportedDomainError("transport: initial data needs one row per component");
    H::ConnectOptions opt;
    opt.digits = digits;
    auto R = H::pfaffian_transport(sys, pts, initial.empty() ? nullptr : &right, opt);
    Transport out;
    out.rows = R.matrix.rows;
    out.cols = R.matrix.cols;
    out.display = R.matrix.display;
    out.dump = R.matrix.dump;
    out.min_distance = R.min_distance;
    out.prec = R.matrix.prec;
    return out;
}

}  // namespace de
}  // namespace wolfsymb
