// Python bindings for number-field polynomial arithmetic (python/wolfsymb/numberfield.py), on FLINT's nf_elem
// (the former Antic): the monic Euclidean gcd in K[x], K = Q[t]/(h). Coordinates travel as "n/d" strings.
#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <flint/fmpq.h>
#include <flint/fmpq_poly.h>
#include <flint/nf.h>
#include <flint/nf_elem.h>

#include <memory>
#include <stdexcept>

namespace nb = nanobind;

namespace {

using Coords = std::vector<std::string>;
using Poly = std::vector<Coords>;  // coefficients low to high, each a coordinate vector in 1, t, t^2, ...

struct NF {
    nf_t nf;
    fmpq_poly_t h;
    explicit NF(const Coords& hc) {
        fmpq_poly_init(h);
        set_poly(h, hc);
        nf_init(nf, h);
    }
    ~NF() {
        nf_clear(nf);
        fmpq_poly_clear(h);
    }
    NF(const NF&) = delete;
    NF& operator=(const NF&) = delete;

    static void set_poly(fmpq_poly_t p, const Coords& c) {
        fmpq_t q;
        fmpq_init(q);
        fmpq_poly_zero(p);
        for (size_t i = 0; i < c.size(); ++i) {
            if (fmpq_set_str(q, c[i].c_str(), 10) != 0) {
                fmpq_clear(q);
                throw std::invalid_argument("bad rational");
            }
            fmpq_poly_set_coeff_fmpq(p, (slong)i, q);
        }
        fmpq_clear(q);
    }
};

struct Elem {
    const NF& F;
    nf_elem_t a;
    explicit Elem(const NF& f) : F(f) { nf_elem_init(a, F.nf); }
    Elem(const Elem&) = delete;
    ~Elem() { nf_elem_clear(a, F.nf); }
};

}  // namespace

static std::vector<std::string> to_strings(const NF& F, const nf_elem_t a, slong d) {
    fmpq_poly_t p;
    fmpq_poly_init(p);
    nf_elem_get_fmpq_poly(p, a, F.nf);
    std::vector<std::string> out;
    fmpq_t q;
    fmpq_init(q);
    for (slong i = 0; i < d; ++i) {
        fmpq_poly_get_coeff_fmpq(q, p, i);
        char* s = fmpq_get_str(nullptr, 10, q);
        out.emplace_back(s);
        flint_free(s);
    }
    fmpq_clear(q);
    fmpq_poly_clear(p);
    return out;
}

// Monic gcd of f and g in K[x] (coefficient lists low to high; the zero polynomial is empty).
static Poly nf_gcd(const Coords& h, const Poly& f, const Poly& g) {
    NF F(h);
    slong d = (slong)h.size() - 1;
    auto load = [&](const Poly& p) {
        std::vector<std::unique_ptr<Elem>> v;
        fmpq_poly_t t;
        fmpq_poly_init(t);
        for (const auto& c : p) {
            v.emplace_back(new Elem(F));
            NF::set_poly(t, c);
            nf_elem_set_fmpq_poly(v.back()->a, t, F.nf);
        }
        fmpq_poly_clear(t);
        return v;
    };
    auto trim = [&](std::vector<std::unique_ptr<Elem>>& v) {
        while (!v.empty() && nf_elem_is_zero(v.back()->a, F.nf)) v.pop_back();
    };
    auto a = load(f), b = load(g);
    trim(a);
    trim(b);
    Elem c(F), inv(F), tmp(F);
    while (!b.empty()) {
        // a := a mod b
        nf_elem_inv(inv.a, b.back()->a, F.nf);
        while (a.size() >= b.size() && !a.empty()) {
            nf_elem_mul(c.a, a.back()->a, inv.a, F.nf);
            size_t k = a.size() - b.size();
            if (!nf_elem_is_zero(c.a, F.nf)) {
                for (size_t i = 0; i < b.size(); ++i) {
                    nf_elem_mul(tmp.a, c.a, b[i]->a, F.nf);
                    nf_elem_sub(a[k + i]->a, a[k + i]->a, tmp.a, F.nf);
                }
            }
            a.pop_back();
            trim(a);
        }
        std::swap(a, b);
    }
    Poly out;
    if (a.empty()) return out;
    nf_elem_inv(inv.a, a.back()->a, F.nf);
    for (auto& e : a) {
        nf_elem_mul(tmp.a, e->a, inv.a, F.nf);
        out.push_back(to_strings(F, tmp.a, d));
    }
    return out;
}

void bind_numberfield(nb::module_& m) {
    m.def("nf_poly_gcd", [](const Coords& h, const Poly& f, const Poly& g) {
        nb::gil_scoped_release release;
        return nf_gcd(h, f, g);
    }, nb::arg("h"), nb::arg("f"), nb::arg("g"));
}
