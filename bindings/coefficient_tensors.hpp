// Batch extraction keeps polynomial expansion, exponent checks and tensor index
// construction native. The returned records are validated SparseArray payloads.
#pragma once
#include "poly/poly.hpp"
#include "poly/rational.hpp"
#include <map>

namespace coefficient_tensor_detail {
// Conservative expansion bound: use the shared FLINT polynomial converter only
// for small polynomial DAGs. General/function-valued coefficients keep the
// established coefficients() implementation and its expansion budgets.
inline size_t bound(const Expr& e, ExprSet& symbols) {
    constexpr size_t limit = 4097;
    auto times = [](size_t a, size_t b) { return std::min<size_t>(4097, a*b); };
    switch (e.kind()) {
        case Kind::Number: return 1;
        case Kind::Symbol: symbols.insert(e); return 1;
        case Kind::Add: {
            const auto& a = as<AddNode>(e); size_t total = !a.constant.is_zero();
            for (const auto& t : a.terms) { total += bound(t, symbols); if (total >= limit) return limit; }
            return total;
        }
        case Kind::Mul: {
            size_t total = 1;
            for (const auto& f : as<MulNode>(e).factors) { total = times(total, bound(f, symbols)); if (total >= limit) return limit; }
            return total;
        }
        case Kind::Pow: {
            const auto& p = as<PowNode>(e);
            if (!is_integer_number(p.exp) || !num_of(p.exp).fits_si()) return limit;
            long exponent = num_of(p.exp).get_si();
            if (exponent < 0 || exponent > 30) return limit;
            size_t base = bound(p.base, symbols), total = 1;
            while (exponent--) { total = times(total, base); if (total >= limit) return limit; }
            return total;
        }
        default: return limit;
    }
}
inline auto extract(const Expr& p, const std::vector<Expr>& vars,
                    const poly_detail::Space& space, poly_detail::RationalConverter& converter) {
    using Entry = std::pair<std::vector<long>, Expr>;
    auto rf = converter.convert(p);
    if (!rf.d.is_one()) return coefficients(p, vars);
    auto poly = space.reduce(rf.n);
    std::vector<ulong> exponents(space.nv());
    std::vector<slong> slots; std::vector<bool> selected(space.nv(), false);
    for (const auto& v : vars) { slots.push_back(space.index(v)); selected[slots.back()] = true; }
    std::map<std::vector<long>, std::vector<Expr>> groups;
    fmpq_t q; fmpq_init(q); auto clear_q = scope_exit([&] { fmpq_clear(q); });
    for (slong i = 0; i < poly.length(); ++i) {
        check_deadline();
        fmpq_mpoly_get_term_exp_ui(exponents.data(), poly.get(), i, space.ctx());
        fmpq_mpoly_get_term_coeff_fmpq(q, poly.get(), i, space.ctx());
        std::vector<long> powers; long degree = 0;
        for (auto index : slots) {
            if (exponents[index] > ulong(30-degree)) throw UnsupportedDomainError("CoefficientArrays requires total degree <=30");
            powers.push_back(exponents[index]); degree += exponents[index];
        }
        std::vector<Expr> factors{number(p.ctx(), Num::take_real(q))};
        for (slong j=0;j<space.iv();++j) if (!selected[j] && exponents[j])
            factors.push_back(pow(space.gens()[j], number(p.ctx(), Num(long(exponents[j])))));
        if (exponents[space.iv()]) factors.push_back(number(p.ctx(), Num::imaginary_unit()));
        groups[powers].push_back(mul(p.ctx(), factors));
    }
    std::vector<Entry> result;
    for (auto& [powers, terms] : groups) {
        auto c = add(p.ctx(), terms);
        if (!is_zero(c)) result.emplace_back(powers, c);
    }
    return result;
}
} // namespace coefficient_tensor_detail

inline nb::list coefficient_tensors(const std::vector<Expr>& polys, const std::vector<Expr>& vars, bool multiple) {
    InterruptScope interrupt;
    if (polys.size() > 100000 || vars.size() > 100000 || (!multiple && polys.size() != 1))
        throw UnsupportedDomainError("CoefficientArrays shape exceeds supported bounds");
    ExprSet unique;
    for (const auto& v : vars) {
        if (v.kind() != Kind::Symbol || !unique.insert(v).second)
            throw UnsupportedDomainError("CoefficientArrays variables must be distinct explicit symbols");
        if (v.ctx()->settings().characteristic) throw UnsupportedDomainError("CoefficientArrays requires characteristic zero");
    }
    using Entry = std::pair<std::vector<long>, Expr>;
    std::vector<std::vector<Entry>> tensors(1);
    std::vector<Context*> contexts(1, nullptr);
    {
        nb::gil_scoped_release release;
        ExprSet symbols(vars.begin(), vars.end());
        bool fast = !polys.empty() && !vars.empty() && vars.size() <= 128;
        size_t total_bound = 0;
        for (const auto& p : polys) {
            if (!fast) break;
            auto terms = coefficient_tensor_detail::bound(p, symbols); total_bound += terms;
            fast = terms <= 4096 && total_bound <= 200000 && symbols.size() <= 128 && p.ctx() == vars[0].ctx();
        }
        for (const auto& v : vars) if (!vars.empty() && v.ctx() != vars[0].ctx()) fast = false;
        std::unique_ptr<poly_detail::Space> space;
        std::unique_ptr<poly_detail::RationalConverter> converter;
        if (fast) {
            space = std::make_unique<poly_detail::Space>(vars[0].ctx(), symbols);
            converter = std::make_unique<poly_detail::RationalConverter>(*space);
        }
        for (size_t i = 0; i < polys.size(); ++i) {
            check_deadline();
            const auto& p = polys[i];
            if (p.ctx()->settings().characteristic) throw UnsupportedDomainError("CoefficientArrays requires characteristic zero");
            auto terms = vars.empty() ? std::vector<Entry>{{{}, p}} : fast ?
                coefficient_tensor_detail::extract(p, vars, *space, *converter) : coefficients(p, vars);
            for (auto& [powers, coefficient] : terms) {
                if (is_zero(coefficient)) continue;
                long degree = 0;
                for (long power : powers) {
                    if (power < 0 || power > 30-degree)
                        throw UnsupportedDomainError("CoefficientArrays requires polynomials of total degree <=30");
                    degree += power;
                }
                if (size_t(degree) >= tensors.size()) { tensors.resize(degree+1); contexts.resize(degree+1, nullptr); }
                if (contexts[degree] && contexts[degree] != coefficient.ctx())
                    throw UnsupportedDomainError("array entries must share one context");
                contexts[degree] = coefficient.ctx();
                std::vector<long> index;
                if (multiple) index.push_back(i);
                for (size_t j = 0; j < powers.size(); ++j) index.insert(index.end(), powers[j], j);
                tensors[degree].emplace_back(std::move(index), coefficient);
                if (tensors[degree].size() > 200000) throw UnsupportedDomainError("sparse entry budget exceeded");
            }
        }
    }
    nb::list result;
    for (size_t degree = 0; degree < tensors.size(); ++degree) {
        check_deadline();
        if (!multiple && !degree) {
            result.append(tensors[degree].empty() ? number(polys[0].ctx(), Num(0)) : tensors[degree][0].second);
            continue;
        }
        std::vector<long> shape;
        if (multiple) shape.push_back(polys.size());
        shape.insert(shape.end(), degree, vars.size());
        nb::dict entries;
        for (auto& [index, coefficient] : tensors[degree]) {
            nb::tuple key = nb::steal<nb::tuple>(PyTuple_New(index.size()));
            for (size_t j=0;j<index.size();++j) PyTuple_SET_ITEM(key.ptr(),j,PyLong_FromLong(index[j]));
            entries[key] = coefficient;
        }
        result.append(nb::make_tuple(nb::cast(shape), entries));
    }
    return result;
}
