// Dense rational fast path. Python objects are packed once; FLINT performs exact
// arithmetic, with the GIL released. Unsupported domains return None so the
// public adapter retains symbolic, Gaussian, sparse and explicit-method behavior.
#pragma once
#include <flint/fmpq_mat.h>
#include <flint/fmpz_mat.h>
#include <flint/nmod_mat.h>
#include "core/scope_exit.hpp"
#include "core/hash.hpp"
#include "pylong_fmpz.hpp"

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
// One rational entry (an exact real WolfSymb number, a Python int or a Fraction); false for anything else.
inline bool pack_entry(fmpq* dst, nb::handle v, Context*& ctx) {
    if (nb::isinstance<Expr>(v)) {
        const Expr& e = nb::cast<const Expr&>(v);
        if (!is_number(e) || !num_of(e).is_real() || e.ctx()->settings().characteristic) return false;
        if (!num_of(e).is_zero()) {
            if (ctx && ctx != e.ctx()) return false;
            ctx = e.ctx();
        }
        fmpq_set(dst, num_of(e).re());
        return true;
    }
    if (PyLong_Check(v.ptr()) && !PyBool_Check(v.ptr())) {
        int overflow = 0;
        long x = PyLong_AsLongAndOverflow(v.ptr(), &overflow);
        if (!overflow) {
            if (x) {
                if (ctx && ctx != Context::default_context()) return false;
                ctx = Context::default_context();
            }
            fmpq_set_si(dst, x, 1);
            return true;
        }
    }
    if (PyLong_Check(v.ptr()) && !PyBool_Check(v.ptr())) {   // a big int: no Expr, no decimal text
        if (ctx && ctx != Context::default_context()) return false;
        ctx = Context::default_context();
        fmpz_set_pylong(fmpq_numref(dst), v.ptr());
        fmpz_one(fmpq_denref(dst));
        return true;
    }
    std::optional<Expr> e;
    {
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
    fmpq_set(dst, num_of(*e).re());
    return true;
}
inline bool pack(Matrix& a, nb::handle h, Shape s, Context*& ctx) {
    nb::sequence rows = nb::borrow<nb::sequence>(h);
    auto item = [](nb::handle seq, slong k) { return nb::handle(PyList_Check(seq.ptr()) ? PyList_GET_ITEM(seq.ptr(), k) : PyTuple_GET_ITEM(seq.ptr(), k)); };
    for (slong i = 0; i < s.m; ++i) {
        check_deadline();
        for (slong j = 0; j < s.n; ++j) {
            nb::handle v = s.vector ? item(rows, i) : item(item(rows, i), j);
            if (!pack_entry(fmpq_mat_entry(a.q, i, j), v, ctx)) return false;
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

// Sparse rational input as 0-based triplets (rows, cols, values) of an m x n matrix; rhs is None or
// (k, rows, cols, values) for an m x k right-hand side. op: rank, rref, null or solve (any shape: the RREF of
// [A|B], free unknowns 0). Results are triplets (rows, cols, values) of their nonzero entries. Returns None when an
// entry is not an exact real rational (the caller keeps its generic path); throws when the dense working matrix
// would exceed max_slots entries or the result would exceed max_nnz nonzeros; MemoryBudgetExceeded when the estimated
// working copy or result exceeds max_bytes.
inline void pack_triplets(Matrix& a, nb::handle rows, nb::handle cols, nb::handle values, slong m, slong n,
                          Context*& ctx, bool& ok) {
    nb::sequence is = nb::borrow<nb::sequence>(rows), js = nb::borrow<nb::sequence>(cols),
                 vs = nb::borrow<nb::sequence>(values);
    size_t count = nb::len(vs);
    if (nb::len(is) != count || nb::len(js) != count) throw UnsupportedDomainError("sparse matrix: ragged triplets");
    fmpq_t v; fmpq_init(v);
    auto clear = scope_exit([&] { fmpq_clear(v); });
    for (size_t e = 0; e < count; ++e) {
        if ((e & 0xffff) == 0) check_deadline();
        slong i = nb::cast<slong>(is[e]), j = nb::cast<slong>(js[e]);
        if (i < 0 || i >= m || j < 0 || j >= n) throw UnsupportedDomainError("sparse matrix: index out of range");
        if (!pack_entry(v, vs[e], ctx)) { ok = false; return; }
        fmpq_add(fmpq_mat_entry(a.q, i, j), fmpq_mat_entry(a.q, i, j), v);
    }
}
// Memory estimates (bytes): an fmpq slot is two fmpz words, a large value adds its limbs; a result entry also
// costs its Python Expr, index ints and list slots (~150 bytes measured with sys.getsizeof).
constexpr long long slot_bytes = 2 * sizeof(fmpz), entry_overhead = 150;
inline long long limb_bytes(const fmpq* q) {
    return 8 * (long long)((COEFF_IS_MPZ(*fmpq_numref(q)) ? fmpz_size(fmpq_numref(q)) : 0) +
                           (COEFF_IS_MPZ(*fmpq_denref(q)) ? fmpz_size(fmpq_denref(q)) : 0));
}
inline std::string megabytes(long long b) {
    return b < 1000000 ? std::to_string(b) + " bytes" : std::to_string((b + 999999) / 1000000) + " MB";
}
struct Budget {
    const char* what;
    long long max_nnz, max_bytes;
    void nonzeros(long long count) const {
        if (count > max_nnz)
            throw UnsupportedDomainError(std::string(what) + ": the result has " + std::to_string(count) +
                                         " nonzeros, over max_nnz = " + std::to_string(max_nnz));
    }
    void bytes(long long need, const char* stage) const {
        if (need > max_bytes)
            throw MemoryBudgetExceeded(std::string(what) + ": " + stage + " needs about " + megabytes(need) +
                                       ", over max_bytes = " + megabytes(max_bytes) + "; pass a larger max_bytes=");
    }
};
inline nb::tuple triplets(const fmpq_mat_t a, slong rows, slong col0, slong cols, Context* ctx, bool transpose,
                          const Budget& budget) {
    slong count = 0;
    long long bytes = 0;
    for (slong i = 0; i < rows; ++i)
        for (slong j = 0; j < cols; ++j) {
            const fmpq* q = fmpq_mat_entry(a, i, col0 + j);
            if (fmpq_is_zero(q)) continue;
            ++count;
            bytes += entry_overhead + limb_bytes(q);
        }
    budget.nonzeros(count);
    budget.bytes(bytes, "the result");
    nb::list is, js, vs;
    fmpq_t zero; fmpq_init(zero);
    auto clear = scope_exit([&] { fmpq_clear(zero); });
    for (slong i = 0; i < rows; ++i) {
        check_deadline();
        for (slong j = 0; j < cols; ++j) {
            const fmpq* q = fmpq_mat_entry(a, i, col0 + j);
            if (fmpq_is_zero(q)) continue;
            is.append(nb::int_(transpose ? j : i));
            js.append(nb::int_(transpose ? i : j));
            vs.append(nb::cast(number(ctx, Num(q, zero))));
        }
    }
    return nb::make_tuple(is, js, vs);
}
inline nb::object sparse_dispatch(const std::string& op, slong m, slong n, nb::handle rows, nb::handle cols,
                                  nb::handle values, nb::handle rhs, slong max_slots, long long max_nnz,
                                  long long max_bytes) {
    InterruptScope interrupt;
    check_deadline();
    if (op != "rank" && op != "rref" && op != "null" && op != "solve") return nb::none();
    slong k = 0;
    if (op == "solve") {
        if (rhs.is_none()) throw UnsupportedDomainError("LinearSolve: a right-hand side is required");
        k = nb::cast<slong>(nb::borrow<nb::sequence>(rhs)[0]);
    }
    if (m <= 0 || n <= 0 || k < 0 || m > max_slots / (n + k + 1)) return nb::none();
    const Budget budget{op == "null" ? "NullSpace" : op == "rref" ? "RowReduce" : op == "rank" ? "MatrixRank"
                                                                                                : "LinearSolve",
                        max_nnz, max_bytes};
    // the input copy and the reduced copy (rank: integer and modular copies)
    const long long slots = (long long)m * (n + k);
    budget.bytes(2 * slots * slot_bytes, "the dense working copy");
    Matrix A(m, n + k);
    Context* ctx = nullptr;
    bool ok = true;
    pack_triplets(A, rows, cols, values, m, n + k, ctx, ok);
    if (ok && k) {
        nb::sequence b = nb::borrow<nb::sequence>(rhs);
        // the RHS triplets index columns 0..k-1; shift them into the augmented block
        Matrix Bm(m, k);
        pack_triplets(Bm, b[1], b[2], b[3], m, k, ctx, ok);
        for (slong i = 0; ok && i < m; ++i)
            for (slong j = 0; j < k; ++j) fmpq_set(fmpq_mat_entry(A.q, i, n + j), fmpq_mat_entry(Bm.q, i, j));
    }
    if (!ok) return nb::none();
    if (!ctx) ctx = Context::default_context();
    {
        long long input = 0;
        for (slong i = 0; i < m; ++i)
            for (slong j = 0; j < n + k; ++j) input += limb_bytes(fmpq_mat_entry(A.q, i, j));
        // a lower estimate: entries usually grow during elimination; memory_limit guards the rest
        budget.bytes(2 * (slots * slot_bytes + input), "the elimination");
    }
    nb::dict result;
    result["method"] = "flint_rational_sparse";
    if (op == "rank") {
        fmpz_mat_t Z; fmpz_mat_init(Z, m, n);
        auto cleanup = scope_exit([&] { fmpz_mat_clear(Z); });
        slong rank;
        { nb::gil_scoped_release release;
          fmpq_mat_get_fmpz_mat_rowwise(Z, nullptr, A.q);
          nmod_mat_t modular; nmod_mat_init(modular, m, n, 2147483647UL);
          auto clear_modular = scope_exit([&] { nmod_mat_clear(modular); });
          fmpz_mat_get_nmod_mat(modular, Z);
          rank = nmod_mat_rank(modular);
          if (rank != std::min(m, n)) rank = fmpz_mat_rank(Z);
          check_deadline(); }
        result["value"] = rank;
        return result;
    }
    const slong cols_all = n + k;
    Matrix R(m, cols_all);
    slong rank;
    { nb::gil_scoped_release release; rank = fmpq_mat_rref(R.q, A.q); check_deadline(); }
    std::vector<slong> pivots, free;
    for (slong j = 0, r = 0; j < cols_all; ++j) {
        if (r < rank && !fmpq_is_zero(fmpq_mat_entry(R.q, r, j))) { pivots.push_back(j); ++r; }
        else if (j < n) free.push_back(j);
    }
    result["rank"] = rank;
    if (op == "rref") {
        result["pivots"] = pivots;
        result["value"] = triplets(R.q, rank, 0, n, ctx, false, budget);
        return result;
    }
    if (op == "solve") {
        if (!pivots.empty() && pivots.back() >= n) { result["value"] = nb::none(); return result; }  // inconsistent
        // X (n x k): row pivots[r] is row r of the RHS block; free rows are zero.
        Matrix X(n, k);
        for (slong r = 0; r < rank; ++r)
            for (slong c = 0; c < k; ++c) fmpq_set(fmpq_mat_entry(X.q, pivots[r], c), fmpq_mat_entry(R.q, r, n + c));
        result["value"] = triplets(X.q, n, 0, k, ctx, false, budget);
        return result;
    }
    // null space: one row per free column, in increasing order, like the dense path
    long long nnz = 0, bytes = 0;
    for (slong f : free) {
        ++nnz;
        bytes += entry_overhead;
        for (slong r = 0; r < rank; ++r) {
            const fmpq* q = fmpq_mat_entry(R.q, r, f);
            if (fmpq_is_zero(q)) continue;
            ++nnz;
            bytes += entry_overhead + limb_bytes(q);
        }
    }
    budget.nonzeros(nnz);
    budget.bytes(bytes, "the result");
    nb::list is, js, vs;
    fmpq_t zero, t; fmpq_init(zero); fmpq_init(t);
    auto clear = scope_exit([&] { fmpq_clear(zero); fmpq_clear(t); });
    Expr one = number(ctx, Num(1L));
    for (slong i = 0; i < slong(free.size()); ++i) {
        check_deadline();
        slong f = free[i];
        std::vector<std::pair<slong, nb::object>> row;
        row.emplace_back(f, nb::cast(one));
        for (slong r = 0; r < rank; ++r) {
            const fmpq* q = fmpq_mat_entry(R.q, r, f);
            if (fmpq_is_zero(q)) continue;
            fmpq_neg(t, q);
            row.emplace_back(pivots[r], nb::cast(number(ctx, Num(t, zero))));
        }
        std::sort(row.begin(), row.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        for (auto& [j, v] : row) { is.append(nb::int_(i)); js.append(nb::int_(j)); vs.append(v); }
    }
    result["nullity"] = slong(free.size());
    result["value"] = nb::make_tuple(is, js, vs);
    return result;
}
} // namespace rational_matrices
