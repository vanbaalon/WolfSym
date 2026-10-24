#include "groebner/rur.hpp"

#include <map>
#include <random>

#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <flint/nmod_poly.h>

#include "groebner/f4_impl.hpp"

namespace wolfsymb::gb {

namespace {

using namespace detail;



struct NPoly {  // nmod_poly with RAII
    nmod_poly_t p;
    explicit NPoly(ulong n) { nmod_poly_init(p, n); }
    NPoly(const NPoly& o) { nmod_poly_init_mod(p, o.p->mod); nmod_poly_set(p, o.p); }
    ~NPoly() { nmod_poly_clear(p); }
};

uint32_t mod_q(const fmpq* q, uint32_t p, bool& ok) {
    ulong d = fmpz_fdiv_ui(fmpq_denref(q), p);
    if (d == 0) { ok = false; return 0; }
    ulong n = fmpz_fdiv_ui(fmpq_numref(q), p);
    return (uint32_t)n_mulmod2_preinv(n, n_invmod(d, p), p, n_preinvert_limb(p));
}

// Standard monomials of a zero-dimensional leading ideal (exponent vectors), increasing in
// grevlex; nullopt if infinitely many (some variable has no pure power among the leads).
bool standard_monomials(const std::vector<std::vector<uint32_t>>& leads, int n, std::vector<std::vector<uint32_t>>& out,
                        size_t limit) {
    std::vector<uint32_t> bound(n, 0);
    for (const auto& e : leads) {
        int nz = -1, cnt = 0;
        for (int i = 0; i < n; ++i)
            if (e[i]) { nz = i; ++cnt; }
        if (cnt == 0) { out.clear(); return true; }  // unit ideal
        if (cnt == 1 && (bound[nz] == 0 || e[nz] < bound[nz])) bound[nz] = e[nz];
    }
    for (int i = 0; i < n; ++i)
        if (bound[i] == 0) return false;
    auto divides = [&](const std::vector<uint32_t>& a, const std::vector<uint32_t>& b) {
        for (int i = 0; i < n; ++i)
            if (a[i] > b[i]) return false;
        return true;
    };
    // Breadth-first from 1: a standard monomial's divisors are standard.
    out.clear();
    std::vector<std::vector<uint32_t>> frontier{std::vector<uint32_t>(n, 0)};
    std::map<std::vector<uint32_t>, char> seen;
    seen[frontier[0]] = 1;
    while (!frontier.empty()) {
        std::vector<std::vector<uint32_t>> next;
        for (auto& m : frontier) {
            bool standard = true;
            for (const auto& e : leads)
                if (divides(e, m)) { standard = false; break; }
            if (!standard) continue;
            out.push_back(m);
            if (out.size() > limit) throw UnsupportedDomainError("solve: more than " + std::to_string(limit) + " solutions");
            for (int i = 0; i < n; ++i) {
                auto c = m;
                ++c[i];
                if (seen.emplace(c, 1).second) next.push_back(std::move(c));
            }
        }
        frontier.swap(next);
    }
    return true;
}

struct ModRUR {
    bool ok = false;       // false: unlucky prime (a denominator) or degenerate projection
    bool separating = true;
    std::vector<uint32_t> m;               // squarefree part of mu, low to high, monic
    std::vector<uint32_t> mu;              // minimal polynomial of t (multiplicities), degree D
    std::vector<std::vector<uint32_t>> g;  // per variable, modulo m
    std::vector<std::vector<uint32_t>> im;  // Gaussian input: imaginary parts of {m, mu, g...}
    double t_nf = 0, t_iter = 0, t_post = 0;  // seconds: normal forms, Krylov iteration, BM and numerators
};

// The RUR modulo p with t = x_{n-1}, from the reduced basis over Q.
ModRUR rur_mod(const std::vector<QPoly>& basis, int n, uint32_t p, const std::vector<std::vector<uint32_t>>& S,
               uint64_t seed, uint32_t sqrt_m1 = 0) {
    ModRUR R;
    F4 f(n, Order::DegRevLex, p);
    std::vector<Poly> G;
    bool ok = true;
    for (const QPoly& q : basis) {
        std::vector<std::pair<Mon, uint32_t>> terms;
        for (const Term& t : q) {
            uint32_t c = mod_q(t.coeff.re(), p, ok);
            if (ok && !t.coeff.is_real()) c = (uint32_t)((c + (uint64_t)mod_q(t.coeff.im(), p, ok) * sqrt_m1) % p);  // i -> s
            if (!ok) return R;
            if (c) terms.push_back({f.T.insert(t.exp.data()), c});
        }
        std::sort(terms.begin(), terms.end(), [&](auto& a, auto& b) { return f.T.cmp(a.first, b.first) > 0; });
        Poly g;
        for (auto& [mm, c] : terms) { g.m.push_back(mm); g.c.push_back(c); }
        if (g.m.empty() || g.c[0] != 1) return R;  // the leading coefficient vanished (or is not 1)
        G.push_back(std::move(g));
    }
    f.set_basis(std::move(G));
    const size_t D = S.size();
    std::vector<Mon> smon(D);
    std::map<Mon, uint32_t> sidx;
    for (size_t k = 0; k < D; ++k) {
        smon[k] = f.T.insert(S[k].data());
        sidx[smon[k]] = (uint32_t)k;
    }
    // Columns of M_t (t = last variable): t*s standard (a shift) or its normal form.
    std::vector<uint32_t> xn(n, 0);
    xn[n - 1] = 1;
    Mon t = f.T.insert(xn.data());
    std::vector<int64_t> shift(D, -1);
    std::vector<Mon> border;
    std::vector<size_t> border_col;
    for (size_t k = 0; k < D; ++k) {
        Mon ts = f.T.mul(t, smon[k]);
        auto it = sidx.find(ts);
        if (it != sidx.end()) shift[k] = it->second;
        else { border.push_back(ts); border_col.push_back(k); }
    }
    // Vectors of the variables x_i (standard or a normal form) for the parametrization.
    std::vector<Mon> xs(n);
    for (int i = 0; i < n; ++i) {
        std::vector<uint32_t> e(n, 0);
        e[i] = 1;
        xs[i] = f.T.insert(e.data());
    }
    std::vector<Mon> todo = border;
    std::vector<int> xs_nf(n, -1);
    for (int i = 0; i < n; ++i)
        if (!sidx.count(xs[i])) { xs_nf[i] = (int)todo.size(); todo.push_back(xs[i]); }
    double t0 = now();
    auto nfs = f.normal_forms(todo);
    R.t_nf = now() - t0;
    // Border columns of M_t as dense vectors (contiguous, vectorizable dot products) unless
    // that would be too large, then as (row, value) pairs.
    const size_t B = border.size();
    const bool dense_cols = B * D <= (size_t)64 << 20;
    std::vector<uint32_t> dmat(dense_cols ? B * D : 0, 0);
    std::vector<std::vector<std::pair<uint32_t, uint32_t>>> sparse(dense_cols ? 0 : B);
    for (size_t bi = 0; bi < B; ++bi)
        for (auto& [mm, c] : nfs[bi]) {
            if (dense_cols) dmat[bi * D + sidx.at(mm)] = c;
            else sparse[bi].push_back({sidx.at(mm), c});
        }
    std::vector<std::vector<std::pair<uint32_t, uint32_t>>> vx(n);
    for (int i = 0; i < n; ++i) {
        if (xs_nf[i] < 0) vx[i].push_back({sidx.at(xs[i]), 1});
        else for (auto& [mm, c] : nfs[xs_nf[i]]) vx[i].push_back({sidx.at(mm), c});
    }
    const uint32_t one_idx = sidx.at(f.T.one());
    // Transposed iteration u_{k+1} = u_k M_t; a_k = u_k[1], b_k^(i) = u_k . v_i. With p < 2^28
    // a product is below 2^56, so 256 of them sum in 64 bits before one reduction.
    std::mt19937_64 rng(seed ^ p);
    std::vector<uint32_t> u(D), w(D);
    for (auto& x : u) x = (uint32_t)(rng() % p);
    auto dot_dense = [&](const uint32_t* col) {
        uint64_t total = 0;
        for (size_t j0 = 0; j0 < D; j0 += 256) {
            const size_t j1 = std::min(D, j0 + 256);
            uint64_t acc = 0;
            for (size_t j = j0; j < j1; ++j) acc += (uint64_t)u[j] * col[j];
            total = (total + acc % p) % p;
        }
        return (uint32_t)total;
    };
    auto dot_sparse = [&](const std::vector<std::pair<uint32_t, uint32_t>>& col) {
        uint64_t total = 0, acc = 0;
        size_t cnt = 0;
        for (auto& [r, c] : col) {
            acc += (uint64_t)u[r] * c;
            if (++cnt == 256) { total = (total + acc % p) % p; acc = 0; cnt = 0; }
        }
        return (uint32_t)((total + acc % p) % p);
    };
    const size_t L2 = 2 * D;
    double t1 = now();
    std::vector<ulong> a(L2);
    std::vector<std::vector<ulong>> b(n, std::vector<ulong>(L2));
    for (size_t k = 0; k < L2; ++k) {
        if ((k & 63) == 0) check_deadline();
        a[k] = u[one_idx];
        for (int i = 0; i < n; ++i) b[i][k] = dot_sparse(vx[i]);
        if (k + 1 == L2) break;
        // (u M)_j = u . column_j
        for (size_t j = 0; j < D; ++j)
            if (shift[j] >= 0) w[j] = u[shift[j]];
        for (size_t bi = 0; bi < B; ++bi)
            w[border_col[bi]] = dense_cols ? dot_dense(dmat.data() + bi * D) : dot_sparse(sparse[bi]);
        u.swap(w);
    }
    R.t_iter = now() - t1;
    double t2 = now();
    // Minimal polynomial by Berlekamp-Massey (FLINT's V is the minimal polynomial up to a
    // scalar; its degree is the linear complexity).
    nmod_berlekamp_massey_t BM;
    nmod_berlekamp_massey_init(BM, p);
    nmod_berlekamp_massey_add_points(BM, a.data(), (slong)L2);
    nmod_berlekamp_massey_reduce(BM);
    NPoly mu(p);
    nmod_poly_set(mu.p, nmod_berlekamp_massey_V_poly(BM));
    nmod_berlekamp_massey_clear(BM);
    slong L = nmod_poly_degree(mu.p);
    if ((size_t)L != D) {
        R.ok = true;
        R.separating = false;
        return R;
    }
    nmod_poly_make_monic(mu.p, mu.p);
    // P_m = sum_{j=m+1}^{L} mu_j a_{j-m-1}; Q_i likewise with b^(i); x_i = Q_i / P mod mu.
    auto numerator = [&](const std::vector<ulong>& s) {
        NPoly r(p);
        const ulong* mc = mu.p->coeffs;
        for (slong mm = 0; mm < L; ++mm) {
            uint64_t total = 0, acc = 0;
            int cnt = 0;
            for (slong j = mm + 1; j <= L; ++j) {
                acc += (uint64_t)mc[j] * s[j - mm - 1];
                if (++cnt == 256) { total = (total + acc % p) % p; acc = 0; cnt = 0; }
            }
            nmod_poly_set_coeff_ui(r.p, mm, (ulong)((total + acc % p) % p));
        }
        return r;
    };
    // Shape polynomials h_i = Q_i / P mod mu (exact in A = K[t]/(mu) whenever 1 is a cyclic
    // vector, i.e. deg mu = D, also with multiple solutions). The distinct solutions are the
    // roots of the squarefree part f = mu / gcd(mu, mu'); g_i = h_i f' mod f.
    NPoly P = numerator(a), Pinv(p);
    if (!nmod_poly_invmod(Pinv.p, P.p, mu.p)) { R.ok = false; return R; }  // degenerate projection
    NPoly dmu(p), gd(p), sf(p), dsf(p), rem(p);
    nmod_poly_derivative(dmu.p, mu.p);
    nmod_poly_gcd(gd.p, mu.p, dmu.p);
    nmod_poly_divrem(sf.p, rem.p, mu.p, gd.p);
    nmod_poly_make_monic(sf.p, sf.p);
    nmod_poly_derivative(dsf.p, sf.p);
    const slong F = nmod_poly_degree(sf.p);
    R.m.resize(F + 1);
    for (slong j = 0; j <= F; ++j) R.m[j] = (uint32_t)nmod_poly_get_coeff_ui(sf.p, j);
    R.mu.resize(L + 1);
    for (slong j = 0; j <= L; ++j) R.mu[j] = (uint32_t)nmod_poly_get_coeff_ui(mu.p, j);
    R.g.resize(n);
    for (int i = 0; i < n; ++i) {
        NPoly Q = numerator(b[i]), h(p), gi(p);
        nmod_poly_mulmod(h.p, Q.p, Pinv.p, mu.p);
        nmod_poly_rem(h.p, h.p, sf.p);
        nmod_poly_mulmod(gi.p, h.p, dsf.p, sf.p);
        R.g[i].assign(F, 0);
        for (slong j = 0; j <= nmod_poly_degree(gi.p); ++j) R.g[i][j] = (uint32_t)nmod_poly_get_coeff_ui(gi.p, j);
    }
    R.ok = true;
    R.t_post = now() - t2;
    return R;
}

bool reproduces(const std::vector<std::vector<Num>>& q, const std::vector<std::vector<uint32_t>>& v, uint32_t p, uint32_t s) {
    for (size_t k = 0; k < q.size(); ++k)
        for (size_t j = 0; j < q[k].size(); ++j) {
            bool ok = true;
            uint32_t c = mod_q(q[k][j].re(), p, ok);
            if (ok && !q[k][j].is_real()) c = (uint32_t)((c + (uint64_t)mod_q(q[k][j].im(), p, ok) * s) % p);
            if (!ok || c != v[k][j]) return false;
        }
    return true;
}

}  // namespace

RURStatus rur_last_variable(const std::vector<QPoly>& basis, int n, RUR& out, long& dimension, int threads) {
    // Leading monomials (the basis is reduced and sorted by decreasing leading monomial, but
    // terms are in no particular order: find the grevlex maximum).
    MonTable T(n, Order::DegRevLex);
    std::vector<std::vector<uint32_t>> leads;
    for (const QPoly& q : basis) {
        Mon best = 0;
        bool first = true;
        for (const Term& t : q) {
            Mon m = T.insert(t.exp.data());
            if (first || T.cmp(m, best) > 0) { best = m; first = false; }
        }
        const uint16_t* e = T.exp(best);
        leads.push_back(std::vector<uint32_t>(e, e + n));
    }
    std::vector<std::vector<uint32_t>> S;
    if (!standard_monomials(leads, n, S, 200000)) { dimension = -1; return RURStatus::NotZeroDimensional; }
    dimension = (long)S.size();
    if (S.empty()) return RURStatus::NotZeroDimensional;
    std::sort(S.begin(), S.end(), [&](auto& x, auto& y) { return T.cmp(T.insert(x.data()), T.insert(y.data())) < 0; });

    if (threads <= 0) threads = (int)std::min(8u, std::max(1u, std::thread::hardware_concurrency()));
    // Primes below 2^31 downward, skipping those that divide a denominator of the basis.
    // Primes below 2^28 (the iteration sums products in 64 bits; see rur_mod).
    // Gaussian coefficients: primes p = 1 mod 4 and both embeddings i -> +-s, as in F4.
    bool gaussian = false;
    for (const QPoly& q : basis)
        for (const Term& t : q) gaussian = gaussian || !t.coeff.is_real();
    ulong next = (1ul << 28) - 57;  // a prime
    auto take_prime = [&]() {
        while (true) {
            ulong pp = next;
            do next -= 2; while (!n_is_prime(next));
            if (!gaussian || pp % 4 == 1) return (uint32_t)pp;
        }
    };
    auto sqrt_m1 = [&](uint32_t p) { return gaussian ? (uint32_t)n_sqrtmod(p - 1, p) : 0u; };
    // Images {m, mu, g_1..g_n} lifted in geometric batches (batched CRT, denominator reuse),
    // fully reconstructed when the witness coefficients are stable, and accepted when a
    // further prime reproduces the reconstruction.
    Lift lift, lift_im;
    size_t degree = 0;
    long good = 0, used = 0;
    bool witnesses_ok = false;
    auto batch_run = [&](int batch, std::vector<uint32_t>& ps, std::vector<ModRUR>& res) {
        ps.resize(batch);
        for (auto& pp : ps) pp = take_prime();
        res.assign(batch, ModRUR{});
        std::atomic<int> next_k{0};
        parallel_for(std::min(threads, batch), [&](int) {
            for (int k; (k = next_k.fetch_add(1)) < batch;) {
                uint32_t sq = sqrt_m1(ps[k]);
                res[k] = rur_mod(basis, n, ps[k], S, 0x5eed + (uint64_t)k, sq);
                if (!gaussian || !res[k].ok || !res[k].separating) continue;
                // The conjugate embedding; real and imaginary parts (c+ + c-)/2, (c+ - c-)/(2s).
                ModRUR r2 = rur_mod(basis, n, ps[k], S, 0x5eed + 7 + (uint64_t)k, ps[k] - sq);
                ModRUR& r1 = res[k];
                if (!r2.ok || !r2.separating || r2.m.size() != r1.m.size() || r2.mu.size() != r1.mu.size()) {
                    r1.ok = false;
                    continue;
                }
                uint64_t p = ps[k], inv2 = n_invmod(2, p), inv2s = n_invmod((2ull * sq) % p, p);
                auto split = [&](std::vector<uint32_t>& a, const std::vector<uint32_t>& b, std::vector<uint32_t>& im) {
                    im.assign(a.size(), 0);
                    for (size_t j = 0; j < a.size(); ++j) {
                        uint64_t x = a[j], y = b[j];
                        im[j] = (uint32_t)((x + p - y) % p * inv2s % p);
                        a[j] = (uint32_t)((x + y) % p * inv2 % p);
                    }
                };
                r1.im.resize(2 + r1.g.size());
                split(r1.m, r2.m, r1.im[0]);
                split(r1.mu, r2.mu, r1.im[1]);
                for (size_t i = 0; i < r1.g.size(); ++i) split(r1.g[i], r2.g[i], r1.im[2 + i]);
            }
        });
        used += batch;
    };
    for (int round = 0; round < 100000; ++round) {
        check_deadline();
        if (witnesses_ok) {
            std::vector<std::vector<Num>> cand;
            if (lift.reconstruct(cand, threads)) {
                std::vector<uint32_t> ps;
                std::vector<std::vector<Num>> cim;
                bool have_im = !gaussian || lift_im.reconstruct(cim, threads);
                if (have_im && gaussian)
                    for (size_t a = 0; a < cand.size(); ++a)
                        for (size_t b = 0; b < cand[a].size(); ++b) cand[a][b] = Num(cand[a][b].re(), cim[a][b].re());
                // Check under i -> s with a single embedding (no conjugate needed).
                if (have_im) ps.assign(1, take_prime());
                if (have_im) {
                ModRUR r = rur_mod(basis, n, ps[0], S, 0x5eed + 99, sqrt_m1(ps[0]));
                ++used;
                if (r.ok && r.separating && r.m.size() == degree) {
                    std::vector<std::vector<uint32_t>> v{r.m, r.mu};
                    for (auto& gi : r.g) v.push_back(gi);
                    if (reproduces(cand, v, ps[0], sqrt_m1(ps[0]))) {
                        out.m = cand[0];
                        out.mu = cand[1];
                        out.g.assign(cand.begin() + 2, cand.end());
                        out.weights.assign(n, Num(0));
                        out.weights[n - 1] = Num(1);
                        return RURStatus::Ok;
                    }
                }
                }
            }
        }
        int batch = round == 0 ? 1 : (int)std::max<long>(threads, ((long)(0.15 * (double)used) + threads - 1) / threads * threads);
        std::vector<uint32_t> ps;
        std::vector<ModRUR> res;
        batch_run(batch, ps, res);
        std::vector<Aligned> imgs, imgs_im;
        std::vector<uint32_t> ips;
        for (int k = 0; k < batch; ++k) {
            ModRUR& r = res[k];
            if (!r.ok) continue;
            if (!r.separating) {
                // Not separating modulo this prime: over Q as well with high probability (the
                // projection is random); the first primes decide it.
                if (good == 0 && round <= 1) return RURStatus::NotSeparating;
                continue;
            }
            // A prime dividing the discriminant of the squarefree part gives a smaller degree.
            if (r.m.size() < degree) continue;
            if (r.m.size() > degree) {
                degree = r.m.size();
                lift = Lift();
                lift_im = Lift();
                good = 0;
                imgs.clear();
                imgs_im.clear();
                ips.clear();
            }
            Aligned v{r.m, r.mu};
            for (auto& gi : r.g) v.push_back(gi);
            imgs.push_back(std::move(v));
            if (gaussian) imgs_im.push_back(r.im);
            ips.push_back(ps[k]);
            ++good;
        }
        if (imgs.empty()) continue;
        std::vector<const Aligned*> ptrs, ptrs_im;
        for (auto& v : imgs) ptrs.push_back(&v);
        for (auto& v : imgs_im) ptrs_im.push_back(&v);
        lift.add_batch(ptrs, ips, threads);
        if (gaussian) lift_im.add_batch(ptrs_im, ips, threads);
        witnesses_ok = lift.witnesses_stable() && (!gaussian || lift_im.witnesses_stable());
    }
    throw UnsupportedDomainError("solve: no stable reconstruction of the univariate representation");
}

RUR rur(const std::vector<QPoly>& input, int n, long& dimension) {
    std::vector<QPoly> G = groebner_q(input, n, Order::DegRevLex);
    RUR out;
    RURStatus st = rur_last_variable(G, n, out, dimension);
    if (st == RURStatus::NotZeroDimensional) {
        if (dimension == 0) return out;  // no solutions
        throw UnsupportedDomainError("solve: the system has infinitely many solutions (positive-dimensional)");
    }
    if (st == RURStatus::Ok) return out;
    // Adjoin t = x_{n-1} + sum c_i x_i as a new last variable (msolve's genericity fix).
    // Separation fails only on finitely many hyperplanes of weights, but small weights keep
    // the coefficients of m small: nonzero weights from growing ranges.
    std::mt19937 rng(20261024);
    for (int attempt = 0; attempt < 6; ++attempt) {
        const long range = attempt == 0 ? 10 : attempt == 1 ? 100 : attempt == 2 ? 1000 : 100000;
        std::vector<long> c(n);
        for (auto& ci : c) {
            do ci = (long)(rng() % (2 * range + 1)) - range; while (ci == 0);
        }
        c[n - 1] = 1;
        std::vector<QPoly> ext;
        for (const QPoly& q : input) {
            QPoly e;
            for (const Term& t : q) {
                auto x = t.exp;
                x.push_back(0);
                e.push_back({x, t.coeff});
            }
            ext.push_back(std::move(e));
        }
        QPoly lin;
        std::vector<uint32_t> tz(n + 1, 0);
        tz[n] = 1;
        lin.push_back({tz, Num(1)});
        for (int i = 0; i < n; ++i)
            if (c[i]) {
                std::vector<uint32_t> xi(n + 1, 0);
                xi[i] = 1;
                lin.push_back({xi, Num(-c[i])});
            }
        ext.push_back(lin);
        std::vector<QPoly> G2 = groebner_q(ext, n + 1, Order::DegRevLex);
        long d2 = 0;
        RUR r2;
        if (rur_last_variable(G2, n + 1, r2, d2) == RURStatus::Ok) {
            r2.g.pop_back();  // t itself
            r2.weights.assign(n, Num(0));
            for (int i = 0; i < n; ++i) r2.weights[i] = Num(c[i]);
            dimension = d2;
            return r2;
        }
    }
    throw UnsupportedDomainError("solve: no linear form generates the quotient algebra (solutions of higher multiplicity structure); not supported yet");
}

}  // namespace wolfsymb::gb
