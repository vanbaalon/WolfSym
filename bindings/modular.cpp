// Exact linear algebra modulo a word-size prime (Mathematica's MatrixRank/NullSpace/RowReduce/LinearSolve
// with Modulus -> p) and Bernoulli numbers and polynomials (BernoulliB). Used by python/wolfsymb/mmacompat.py.
//
// Matrices arrive either dense (a list of rows) or sparse (rows, columns, values: three equal-length lists,
// 0-based). Entries are exact rationals (WolfSymb numbers or Python ints); a/b becomes a * b^-1 mod p, and a
// denominator divisible by p is an error, never a silent zero. Results are Python ints in 0..p-1.
#include <flint/arith.h>
#include <flint/fmpq_poly.h>
#include <flint/fmpz.h>
#include <flint/nmod.h>
#include <flint/nmod_mat.h>
#include <flint/ulong_extras.h>

#include <optional>
#include <string>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include "core/deadline.hpp"
#include "core/error.hpp"
#include <cstdio>
#if defined(__APPLE__)
#include <mach/mach.h>
#elif defined(__linux__)
#include <unistd.h>
#endif
#include "core/scope_exit.hpp"
#include "pylong_fmpz.hpp"
#include "expr/expr.hpp"

namespace nb = nanobind;
using namespace wolfsymb;

namespace {

constexpr slong max_entries = 60000000;   // 480 MB of words: far above the bootstrap's 9270 x 1552

ulong prime_modulus(const std::string& text) {
    fmpz_t p;
    fmpz_init(p);
    auto clear = scope_exit([&] { fmpz_clear(p); });
    if (fmpz_set_str(p, text.c_str(), 10) != 0) throw UnsupportedDomainError("Modulus: expected an integer");
    if (fmpz_cmp_ui(p, 2) < 0 || fmpz_bits(p) > 63)
        throw UnsupportedDomainError("Modulus: only primes 2 <= p < 2^63 are supported");
    ulong q = fmpz_get_ui(p);
    if (!n_is_prime(q)) throw UnsupportedDomainError("Modulus: the modulus must be prime (composite moduli are not supported)");
    return q;
}

// a Python int or an exact rational WolfSymb number as a residue mod p
ulong residue(nb::handle v, nmod_t mod) {
    if (PyLong_Check(v.ptr())) {
        int overflow = 0;
        long long x = PyLong_AsLongLongAndOverflow(v.ptr(), &overflow);
        if (!overflow) {
            ulong r = n_mod2_preinv(x < 0 ? ulong(-(x + 1)) + 1 : ulong(x), mod.n, mod.ninv);
            return x < 0 ? nmod_neg(r, mod) : r;
        }
        fmpz_t z;
        fmpz_init(z);
        auto clear = scope_exit([&] { fmpz_clear(z); });
        fmpz_set_pylong(z, v.ptr());
        return fmpz_get_nmod(z, mod);
    }
    if (nb::isinstance<Expr>(v)) {
        const Expr& e = nb::cast<const Expr&>(v);
        if (is_number(e) && num_of(e).is_real()) {
            const fmpq* q = num_of(e).re();
            ulong den = fmpz_get_nmod(fmpq_denref(q), mod);
            if (den == 0) throw UnsupportedDomainError("Modulus: a denominator is divisible by the modulus");
            return nmod_mul(fmpz_get_nmod(fmpq_numref(q), mod), n_invmod(den, mod.n), mod);
        }
    }
    throw UnsupportedDomainError("Modulus: matrix entries must be rational numbers, got " +
                                 nb::cast<std::string>(nb::str(v)));
}

struct ModMatrix {
    nmod_mat_t a;
    ModMatrix(slong m, slong n, ulong p) { nmod_mat_init(a, m, n, p); }
    ~ModMatrix() { nmod_mat_clear(a); }
    ModMatrix(const ModMatrix&) = delete;
};

void check_shape(slong m, slong n) {
    if (m < 0 || n < 0 || (n && m > max_entries / n)) throw UnsupportedDomainError("Modulus: the matrix is too large");
}

// dense rows [[...], ...] into columns [c0, c0 + n)
void fill_dense(nmod_mat_t a, nb::handle rows, slong c0) {
    slong i = 0;
    for (nb::handle row : rows) {
        check_deadline();
        slong j = 0;
        for (nb::handle v : row) {
            ulong r = residue(v, a->mod);
            if (r) nmod_mat_entry(a, i, c0 + j) = r;
            ++j;
        }
        ++i;
    }
}

nb::list to_lists(const nmod_mat_t a, slong rows, slong cols) {
    nb::list out;
    for (slong i = 0; i < rows; ++i) {
        nb::list row = nb::steal<nb::list>(PyList_New(cols));
        for (slong j = 0; j < cols; ++j)
            PyList_SET_ITEM(row.ptr(), j, PyLong_FromUnsignedLongLong(nmod_mat_entry(a, i, j)));
        out.append(row);
    }
    return out;
}

// the pivot column of each nonzero row of a matrix in reduced row echelon form
std::vector<slong> pivots(const nmod_mat_t r, slong rank, slong cols) {
    std::vector<slong> out;
    for (slong i = 0, j = 0; i < rank; ++i) {
        while (j < cols && nmod_mat_entry(r, i, j) == 0) ++j;
        out.push_back(j++);
    }
    return out;
}

// op: "rank", "rref", "null" or "solve"; data: dense rows, or (rows, cols, values) with shape (m, n).
// solve: rhs is a dense vector (list of numbers) or matrix (list of rows); the result has free unknowns 0.
nb::object mod_matrix(const std::string& op, nb::object data, slong m, slong n, const std::string& modulus,
                      std::optional<nb::object> rhs, bool rhs_vector) {
    InterruptScope interrupt;
    ulong p = prime_modulus(modulus);
    slong k = 0;
    if (op == "solve") {
        if (!rhs) throw UnsupportedDomainError("LinearSolve: a right-hand side is required");
        nb::handle b = *rhs;
        k = rhs_vector ? 1 : (nb::len(b) ? slong(nb::len(nb::handle(b[0]))) : 0);
        if (slong(nb::len(b)) != m) throw UnsupportedDomainError("LinearSolve: the right-hand side has the wrong length");
    } else if (op != "rank" && op != "rref" && op != "null" && op != "rows") {
        throw UnsupportedDomainError("mod_matrix: unknown operation " + op);
    }
    check_shape(m, n + k);
    ModMatrix A(m, n + k, p);
    if (nb::isinstance<nb::tuple>(data)) {
        nb::tuple t = nb::borrow<nb::tuple>(data);
        nb::sequence is = nb::borrow<nb::sequence>(t[0]), js = nb::borrow<nb::sequence>(t[1]),
                     vs = nb::borrow<nb::sequence>(t[2]);
        size_t count = nb::len(vs);
        if (nb::len(is) != count || nb::len(js) != count) throw UnsupportedDomainError("mod_matrix: ragged sparse data");
        for (size_t e = 0; e < count; ++e) {
            if ((e & 0xffff) == 0) check_deadline();
            slong i = nb::cast<slong>(is[e]), j = nb::cast<slong>(js[e]);
            if (i < 0 || i >= m || j < 0 || j >= n) throw UnsupportedDomainError("mod_matrix: index out of range");
            ulong r = residue(vs[e], A.a->mod);
            nmod_mat_entry(A.a, i, j) = nmod_add(nmod_mat_entry(A.a, i, j), r, A.a->mod);
        }
    } else {
        if (slong(nb::len(data)) != m) throw UnsupportedDomainError("mod_matrix: wrong number of rows");
        fill_dense(A.a, data, 0);
    }
    if (k) {
        if (rhs_vector) {
            slong i = 0;
            for (nb::handle v : *rhs) nmod_mat_entry(A.a, i++, n) = residue(v, A.a->mod);
        } else {
            fill_dense(A.a, *rhs, n);
        }
    }
    const slong cols = n + k;
    if (op == "rows") {   // the first maximal set of independent rows: the pivot columns of the transpose's RREF
        std::vector<slong> rows;
        {
            nb::gil_scoped_release release;
            ModMatrix T(cols, m, p);
            nmod_mat_transpose(T.a, A.a);
            slong r = nmod_mat_rref(T.a);
            rows = pivots(T.a, r, m);
            check_deadline();
        }
        nb::list out;
        for (slong i : rows) out.append(nb::int_(i));
        return out;
    }
    if (op == "rank") {
        slong rank;
        {
            nb::gil_scoped_release release;
            if (m > cols) {   // a tall matrix: eliminate its (wide) transpose, about 2.5x faster
                ModMatrix T(cols, m, p);
                nmod_mat_transpose(T.a, A.a);
                rank = nmod_mat_rank(T.a);
            } else {
                rank = nmod_mat_rank(A.a);
            }
            check_deadline();
        }
        return nb::int_(rank);
    }
    // R: the reduced row echelon form (its nonzero rows; the RREF is unique). For a tall matrix the independent
    // rows are found first, as the pivot columns of the transpose's RREF, and only they are reduced.
    std::optional<ModMatrix> B;
    slong rank;
    {
        nb::gil_scoped_release release;
        if (m > cols) {
            std::vector<slong> rows;
            {
                ModMatrix T(cols, m, p);
                nmod_mat_transpose(T.a, A.a);
                slong r = nmod_mat_rref(T.a);
                rows = pivots(T.a, r, m);
            }
            check_deadline();
            B.emplace(slong(rows.size()), cols, p);
            for (slong i = 0; i < slong(rows.size()); ++i)
                for (slong j = 0; j < cols; ++j) nmod_mat_entry(B->a, i, j) = nmod_mat_entry(A.a, rows[i], j);
            rank = nmod_mat_rref(B->a);
        } else {
            rank = nmod_mat_rref(A.a);
        }
        check_deadline();
    }
    const nmod_mat_struct* R = B ? B->a : A.a;
    if (op == "rref") {
        nb::list out = to_lists(R, rank, n);
        for (slong i = rank; i < m; ++i) {
            nb::list row = nb::steal<nb::list>(PyList_New(n));
            for (slong j = 0; j < n; ++j) PyList_SET_ITEM(row.ptr(), j, PyLong_FromLong(0));
            out.append(row);
        }
        return out;
    }
    std::vector<slong> piv = pivots(R, rank, cols);
    if (op == "solve") {
        if (!piv.empty() && piv.back() >= n) return nb::none();   // inconsistent
        nb::list out;
        for (slong j = 0; j < n; ++j) {
            nb::list row;
            for (slong c = 0; c < k; ++c) row.append(nb::int_(0));
            out.append(row);
        }
        for (slong r = 0; r < rank; ++r)
            for (slong c = 0; c < k; ++c)
                out[piv[r]][c] = nb::int_(nmod_mat_entry(R, r, n + c));
        if (rhs_vector) {
            nb::list flat;
            for (slong j = 0; j < n; ++j) flat.append(out[j][0]);
            return flat;
        }
        return out;
    }
    // null space: one vector per free column, last free column first (Mathematica's order)
    std::vector<char> is_pivot(n, 0);
    for (slong c : piv) is_pivot[c] = 1;
    nb::list out;
    for (slong f = n - 1; f >= 0; --f) {
        if (is_pivot[f]) continue;
        std::vector<ulong> v(n, 0);
        v[f] = 1;
        for (slong r = 0; r < rank; ++r) v[piv[r]] = nmod_neg(nmod_mat_entry(R, r, f), R->mod);
        nb::list row = nb::steal<nb::list>(PyList_New(n));
        for (slong j = 0; j < n; ++j) PyList_SET_ITEM(row.ptr(), j, PyLong_FromUnsignedLongLong(v[j]));
        out.append(row);
    }
    return out;
}

// Resident memory of this process in bytes (current, not peak), or -1 where it cannot be read.
long long resident_memory() {
#if defined(__APPLE__)
    mach_task_basic_info_data_t info;
    mach_msg_type_number_t count = MACH_TASK_BASIC_INFO_COUNT;
    if (task_info(mach_task_self(), MACH_TASK_BASIC_INFO, reinterpret_cast<task_info_t>(&info), &count) != KERN_SUCCESS)
        return -1;
    return static_cast<long long>(info.resident_size);
#elif defined(__linux__)
    long long pages = 0, resident = 0;
    FILE* f = std::fopen("/proc/self/statm", "r");
    if (!f) return -1;
    int got = std::fscanf(f, "%lld %lld", &pages, &resident);
    std::fclose(f);
    return got == 2 ? resident * static_cast<long long>(sysconf(_SC_PAGESIZE)) : -1;
#else
    return -1;
#endif
}

// BernoulliB[n] (B_1 = -1/2) and BernoulliB[n, x] as an expanded polynomial in x
Expr bernoulli_b(slong n, std::optional<Expr> x) {
    if (n < 0) throw UnsupportedDomainError("BernoulliB: the index must be a non-negative integer");
    if (n > 100000) throw UnsupportedDomainError("BernoulliB: the index is too large");
    Context* ctx = x ? x->ctx() : Context::default_context();
    if (!x) {
        fmpq_t b;
        fmpq_init(b);
        arith_bernoulli_number(b, ulong(n));
        Num value = Num::take_real(b);   // swaps: b is left holding zero
        fmpq_clear(b);
        return number(ctx, std::move(value));
    }
    fmpq_poly_t poly;
    fmpq_poly_init(poly);
    auto clear = scope_exit([&] { fmpq_poly_clear(poly); });
    arith_bernoulli_polynomial(poly, ulong(n));
    std::vector<Expr> terms;
    fmpq_t c, zero;
    fmpq_init(c);
    fmpq_init(zero);
    auto clear_c = scope_exit([&] { fmpq_clear(c); fmpq_clear(zero); });
    for (slong k = 0; k <= n; ++k) {
        check_deadline();
        fmpq_poly_get_coeff_fmpq(c, poly, k);
        if (fmpq_is_zero(c)) continue;
        Expr coeff = number(ctx, Num(c, zero));
        terms.push_back(k == 0 ? coeff : mul(coeff, pow(*x, number(ctx, Num(long(k))))));
    }
    return terms.empty() ? number(ctx, Num(0)) : add(ctx, terms);
}

}  // namespace

void bind_modular(nb::module_& m) {
    m.def("mod_matrix", &mod_matrix, nb::arg("op"), nb::arg("data"), nb::arg("rows"), nb::arg("cols"),
          nb::arg("modulus"), nb::arg("rhs") = nb::none(), nb::arg("rhs_vector") = true,
          "Exact linear algebra modulo a prime p < 2^63: op is rank, rows (indices of the first independent rows), "
          "rref, null (rows, Mathematica's order) or "
          "solve (None when inconsistent); data is dense rows or (rows, cols, values) 0-based triplets.");
    m.def("resident_memory", &resident_memory,
          "Current resident memory of this process in bytes, or -1 where the platform does not report it.");
    m.def("bernoulli_b", &bernoulli_b, nb::arg("n"), nb::arg("x") = nb::none(),
          "BernoulliB[n] (B_1 = -1/2), or the Bernoulli polynomial B_n(x) expanded in powers of x.");
}
