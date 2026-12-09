#include "de/de.hpp"

#include <algorithm>
#include <functional>
#include <map>

#include "core/deadline.hpp"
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
    if (basis.empty()) throw UnsupportedDomainError("epsilon_factor: no constant gauge factorises ε (normalise the eigenvalues first)");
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

}  // namespace de
}  // namespace wolfsymb
