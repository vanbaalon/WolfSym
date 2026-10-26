// Dense rational fast path. Python objects are packed once; FLINT performs exact
// arithmetic, with the GIL released. Unsupported domains return None so the
// public adapter retains symbolic, Gaussian, sparse and explicit-method behavior.
#pragma once
#include <flint/fmpq_mat.h>
#include <flint/fmpz_mat.h>
#include <flint/nmod_mat.h>
#include "core/scope_exit.hpp"
#include "core/hash.hpp"

namespace rational_matrices {
// Native dense bounds are separate from explicit SparseArray.normal's default.
constexpr slong dense_slots = 1100000;
constexpr slong product_macs = 1100000000;
struct Matrix {
    fmpq_mat_t q;
    Matrix(slong m, slong n) { fmpq_mat_init(q, m, n); }
    ~Matrix() { fmpq_mat_clear(q); }
    Matrix(const Matrix&) = delete;
};
inline bool sequence(nb::handle h) { return PyList_Check(h.ptr()) || PyTuple_Check(h.ptr()); }
struct Shape { slong m = 0, n = 0; bool vector = false; };
inline bool shape(nb::handle h, Shape& s, bool allow_vector) {
    if (!sequence(h) || nb::len(h) == 0) return false;
    s.m = nb::len(h);
    nb::sequence rows = nb::borrow<nb::sequence>(h);
    s.vector = !sequence(rows[0]);
    if (s.vector && !allow_vector) return false;
    s.n = s.vector ? 1 : nb::len(nb::handle(rows[0]));
    if (!s.n || s.m > 100000 || s.n > 100000 || s.m * (s.n + 1) > dense_slots) return false;
    for (nb::handle row : rows) {
        if (s.vector ? sequence(row) : (!sequence(row) || nb::len(row) != size_t(s.n))) return false;
    }
    return true;
}
inline bool pack(Matrix& a, nb::handle h, Shape s, Context*& ctx) {
    nb::sequence rows = nb::borrow<nb::sequence>(h);
    for (slong i = 0; i < s.m; ++i) {
        check_deadline();
        for (slong j = 0; j < s.n; ++j) {
            auto item = [](nb::handle seq, slong k) { return nb::handle(PyList_Check(seq.ptr()) ? PyList_GET_ITEM(seq.ptr(), k) : PyTuple_GET_ITEM(seq.ptr(), k)); };
            nb::handle v = s.vector ? item(rows, i) : item(item(rows, i), j);
            if (nb::isinstance<Expr>(v)) {
                const Expr& e = nb::cast<const Expr&>(v);
                if (!is_number(e) || !num_of(e).is_real() || e.ctx()->settings().characteristic) return false;
                if (!num_of(e).is_zero()) {
                    if (ctx && ctx != e.ctx()) return false;
                    ctx = e.ctx();
                }
                fmpq_set(fmpq_mat_entry(a.q, i, j), num_of(e).re());
                continue;
            }
            std::optional<Expr> e;
            if (nb::isinstance<Expr>(v) || PyLong_Check(v.ptr())) e = scalar_of(v, Context::default_context());
            else {
                auto Fr = nb::module_::import_("fractions").attr("Fraction");
                if (!nb::isinstance(v, Fr)) return false;
                auto p = scalar_of(nb::borrow<nb::object>(v.attr("numerator")), Context::default_context());
                auto q = scalar_of(nb::borrow<nb::object>(v.attr("denominator")), Context::default_context());
                e = div(*p, *q);
            }
            if (!e || !is_number(*e) || !num_of(*e).is_real() || e->ctx()->settings().characteristic) return false;
            if (!num_of(*e).is_zero()) {
                if (ctx && ctx != e->ctx()) return false;
                ctx = e->ctx();
            }
            fmpq_set(fmpq_mat_entry(a.q, i, j), num_of(*e).re());
        }
    }
    return true;
}
// A result-local cache shares Python wrappers for repeated integer atoms.
// Every cached pointer is borrowed from a list slot in the result, which keeps
// it alive throughout this call. Collisions only evict cache entries, never
// values. No references or answers are retained across calls.
struct MaterializedScalar {
    fmpq* rational = nullptr;
    slong integer = 0;
    bool small = false;
    bool consume = false;
};
inline MaterializedScalar scalar_view(fmpq* q,bool consume) {
    bool small=fmpz_is_one(fmpq_denref(q)) && !COEFF_IS_MPZ(*fmpq_numref(q));
    return {q,small?*fmpq_numref(q):0,small,consume};
}
template<class Get> inline nb::object materialize(slong m,slong n,Context* ctx,bool vector,Get get) {
    struct Cached { slong key = 0; PyObject* value = nullptr; };
    size_t slots=1;
    size_t count=size_t(m)*n;
    while(slots<std::min<size_t>(65536,count*2))slots*=2;
    std::vector<Cached> cache(count>=64?slots:0);
    auto expr_type=nb::type<Expr>();
    fmpq_t zero;fmpq_init(zero);auto clear_zero=scope_exit([&]{fmpq_clear(zero);});
    nb::list result = nb::steal<nb::list>(PyList_New(m));
    for (slong i = 0; i < m; ++i) {
        check_deadline();
        nb::list row = nb::steal<nb::list>(PyList_New(vector ? 0 : n));
        for (slong j = 0; j < n; ++j) {
            auto value=get(i,j);
            Cached* cached=nullptr;
            if(!cache.empty() && value.small) {
                slong key=value.integer;
                cached=&cache[mix64(uint64_t(key))&(slots-1)];
                if(cached->value && cached->key==key) {
                    Py_INCREF(cached->value);
                    if(vector)PyList_SET_ITEM(result.ptr(),i,cached->value);
                    else PyList_SET_ITEM(row.ptr(),j,cached->value);
                    continue;
                }
                cached->key=key;
            }
            // Nanobind's public instance API avoids repeated type lookup and
            // ownership-policy dispatch for this known by-value Expr binding.
            auto e=nb::inst_alloc(expr_type);
            Num number_value=value.small?Num(value.integer):value.consume?Num::take_real(value.rational):Num(value.rational,zero);
            new (nb::inst_ptr<Expr>(e)) Expr(number(ctx,std::move(number_value)));
            nb::inst_mark_ready(e);
            if(cached)cached->value=e.ptr();
            if (vector) PyList_SET_ITEM(result.ptr(), i, e.release().ptr());
            else PyList_SET_ITEM(row.ptr(), j, e.release().ptr());
        }
        if (!vector) PyList_SET_ITEM(result.ptr(), i, row.release().ptr());
    }
    return result;
}
inline nb::object unpack(Matrix& a,Context* ctx,bool vector=false) {
    return materialize(a.q->r,a.q->c,ctx,vector,[&](slong i,slong j){return scalar_view(fmpq_mat_entry(a.q,i,j),true);});
}
} // namespace rational_matrices
#include "packed_matrix.hpp"
namespace rational_matrices {
inline nb::object dispatch(const std::string& op, nb::handle left, nb::handle right, long exponent, long compact_threshold) {
    InterruptScope interrupt;
    check_deadline();
    Shape a, b;
    if (!shape(left, a, false)) return nb::none();
    bool binary = op == "solve" || op == "dot";
    if (binary && (!shape(right, b, true) || (op == "solve" ? a.m != b.m || a.m != a.n : a.n != b.m))) return nb::none();
    if ((op == "det" || op == "power" || op == "inverse") && a.m != a.n) return nb::none();
    if (binary && (a.m * (b.n + 1) > dense_slots || (op == "dot" && a.m*a.n*b.n > product_macs))) return nb::none();
    if (op == "power" && (exponent < -1000000 || exponent > 1000000)) return nb::none();
    if (op == "power" && (exponent > 1 || exponent < -1) && a.n*a.n*a.n > product_macs) return nb::none();
    if(op=="dot" && !b.vector && compact_threshold>0 && a.m*b.n>=compact_threshold) {
        auto ap=try_packed(left,a);if(!ap)return nb::none();
        auto bp=try_packed(right,b);if(!bp)return nb::none();
        nb::dict result;result["value"]=packed_dot(*ap,*bp);result["method"]="packed_exact";return result;
    }
    Matrix A(a.m, a.n), B(binary ? b.m : 0, binary ? b.n : 0);
    Context* ctx = nullptr;
    if (!pack(A, left, a, ctx) || (binary && !pack(B, right, b, ctx))) return nb::none();
    if (!ctx) ctx = Context::default_context();
    nb::dict result;
    result["method"] = "flint_rational";
    if (op == "det") {
        fmpq_t d; fmpq_init(d);
        auto cleanup = scope_exit([&] { fmpq_clear(d); });
        { nb::gil_scoped_release release; fmpq_mat_det(d, A.q); check_deadline(); }
        result["value"] = number(ctx, Num::take_real(d));
    } else if (op == "rank") {
        fmpz_mat_t Z; fmpz_mat_init(Z, a.m, a.n);
        auto cleanup = scope_exit([&] { fmpz_mat_clear(Z); });
        slong rank;
        { nb::gil_scoped_release release;
          fmpq_mat_get_fmpz_mat_rowwise(Z, nullptr, A.q);
          // Full rank modulo a prime proves full rank over Q. A deficient
          // modular image is inconclusive and always falls back to exact rank.
          nmod_mat_t modular; nmod_mat_init(modular, a.m, a.n, 2147483647UL);
          auto clear_modular = scope_exit([&] { nmod_mat_clear(modular); });
          fmpz_mat_get_nmod_mat(modular, Z);
          rank = nmod_mat_rank(modular);
          if (rank != std::min(a.m, a.n)) rank = fmpz_mat_rank(Z);
          check_deadline(); }
        result["value"] = rank;
    } else if (op == "solve" || op == "dot" || op == "inverse") {
        if (op == "dot") { // Product can be rectangular.
            Matrix product(a.m, b.n);
            { nb::gil_scoped_release release; multiply(product, A, B); check_deadline(); }
            result["value"] = unpack(product, ctx, b.vector);
        } else {
            Matrix C(a.n, op == "inverse" ? a.n : b.n);
            int ok;
            { nb::gil_scoped_release release;
              ok = op == "inverse" ? fmpq_mat_inv(C.q, A.q) : fmpq_mat_solve(C.q, A.q, B.q);
              check_deadline(); }
            if (!ok) return nb::none(); // Singular systems need the generic consistency/free-coordinate path.
            result["value"] = unpack(C, ctx, op == "solve" && b.vector);
            result["rank"] = a.n;
        }
    } else if (op == "rref" || op == "null") {
        Matrix R(a.m, a.n);
        slong rank;
        { nb::gil_scoped_release release; rank = fmpq_mat_rref(R.q, A.q); check_deadline(); }
        std::vector<slong> pivots, free;
        slong r = 0;
        for (slong j = 0; j < a.n; ++j) {
            if (r < rank && !fmpq_is_zero(fmpq_mat_entry(R.q, r, j))) { pivots.push_back(j); ++r; }
            else free.push_back(j);
        }
        result["rank"] = rank;
        if (op == "rref") { result["pivots"] = pivots; result["value"] = unpack(R, ctx); }
        else {
            if (slong(free.size()) * (a.n + 1) > dense_slots) throw UnsupportedDomainError("dense nullspace exceeds allocation budget");
            Matrix N(free.size(), a.n);
            for (slong i = 0; i < slong(free.size()); ++i) {
                fmpq_one(fmpq_mat_entry(N.q, i, free[i]));
                for (slong k = 0; k < rank; ++k) fmpq_neg(fmpq_mat_entry(N.q, i, pivots[k]), fmpq_mat_entry(R.q, k, free[i]));
            }
            result["value"] = unpack(N, ctx); result["nullity"] = free.size();
        }
    } else if (op == "power") {
        Matrix R(a.n, a.n), T(a.n, a.n);
        { nb::gil_scoped_release release;
          if (exponent < 0) {
              if (!fmpq_mat_inv(T.q, A.q)) throw UnsupportedDomainError("Inverse: singular matrix");
              fmpq_mat_swap(T.q, A.q); exponent = -exponent;
          }
          fmpq_mat_one(R.q);
          while (exponent) {
              check_deadline();
              if (exponent & 1) { fmpq_mat_mul(T.q, R.q, A.q); fmpq_mat_swap(T.q, R.q); }
              exponent /= 2;
              if (exponent) { fmpq_mat_mul(T.q, A.q, A.q); fmpq_mat_swap(T.q, A.q); }
          }
          check_deadline(); }
        result["value"] = unpack(R, ctx);
    } else return nb::none();
    return result;
}
} // namespace rational_matrices
