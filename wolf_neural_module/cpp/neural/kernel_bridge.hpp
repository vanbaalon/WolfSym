#pragma once
#include <algorithm>
#include <chrono>
// The only runtime header allowed to include parent-kernel headers.
#include "core/deadline.hpp"
#include "core/sha256.hpp"
#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "io/cbor.hpp"
#include "io/lower.hpp"
#include "poly/poly.hpp"
#include "tools/tools.hpp"

namespace wolfsymb::neural {
using Expression = wolfsymb::Expr;
using ExpressionSet = wolfsymb::ExprSet;
template<class T> using ExpressionMap = wolfsymb::ExprMap<T>;

// Per-call, per-thread algebra accounting. Nested transforms (e.g. num(factor))
// count once. Metadata walks, digests, cache work and exact equality checks are
// deliberately outside this category. RAII also accounts for failed operations.
struct AlgebraProfile {
    inline static thread_local AlgebraProfile* active = nullptr;
    AlgebraProfile* previous = active;
    double seconds = 0;
    unsigned depth = 0;
    AlgebraProfile() { active=this; }
    ~AlgebraProfile() { active=previous; }
    AlgebraProfile(const AlgebraProfile&) = delete;
};
struct AlgebraTimer {
    using Clock = std::chrono::steady_clock;
    AlgebraProfile* profile = AlgebraProfile::active;
    Clock::time_point start;
    bool outer = false;
    AlgebraTimer() {
        if (profile && profile->depth++ == 0) { outer=true; start=Clock::now(); }
    }
    ~AlgebraTimer() {
        if (profile) {
            --profile->depth;
            if (outer) profile->seconds+=std::chrono::duration<double>(Clock::now()-start).count();
        }
    }
    AlgebraTimer(const AlgebraTimer&) = delete;
};

struct KernelBridge {
    static int node_kind(const Expression& e) {
        switch(e.kind()) { case Kind::Number:return 0; case Kind::Symbol:return 1;
            case Kind::Add:return 2;case Kind::Mul:return 3;case Kind::Pow:return 4;
            default:throw UnsupportedDomainError("unsupported controller node"); }
    }
    static std::pair<std::string,std::string> rational_hex(const Expression& e) {
        auto q=num_of(e).re();
        if(fmpz_bits(fmpq_numref(q))>128 || fmpz_bits(fmpq_denref(q))>128)throw std::length_error("arithmetic encoder supports at most 128-bit rational parts");
        char* n=fmpz_get_str(nullptr,16,fmpq_numref(q));
        char* d=fmpz_get_str(nullptr,16,fmpq_denref(q));
        std::pair<std::string,std::string> result{n,d};flint_free(n);flint_free(d);return result;
    }
    static std::string surface(const Expression& e) { return print_text(e,"surface"); }
    static std::string cbor(const Expression& e) { return serialize(e); }
    static std::vector<Expression> args(const Expression& e) { return args_view(e); }
    static std::string digest(const Expression& e) { return sha256_hex(serialize(e)); }
    static Stats statistics(const Expression& e) { return stats(e); }
    static bool actionable(const Expression& e) { return e.kind() == Kind::Add || e.kind() == Kind::Mul || e.kind() == Kind::Pow; }
    static bool sum(const Expression& e) { return e.kind() == Kind::Add; }
    static long power(const Expression& e) {
        if (e.kind() != Kind::Pow) return 0;
        auto x = as<PowNode>(e).exp;
        if (!is_integer_number(x) || !num_of(x).fits_si()) throw UnsupportedDomainError("only bounded integer powers are supported");
        return num_of(x).get_si();
    }
    static void validate_atom(const Expression& e) {
        if (e.ctx()->settings().characteristic != 0) throw UnsupportedDomainError("only characteristic zero is supported");
        if (e.kind() == Kind::Number) {
            if (!num_of(e).is_real()) throw UnsupportedDomainError("only real rational coefficients are supported");
        } else if (e.kind() != Kind::Symbol && !actionable(e)) {
            throw UnsupportedDomainError("unsupported rational-function node");
        }
        if (e.kind() == Kind::Pow) (void)power(e);
    }
    static Expression operation(const Expression& e, const std::string& op, long terms) {
        AlgebraTimer timing;
        if (op == "expand") { wolfsymb::Budget b; b.max_terms = terms; return expand(e, b); }
        return apply_op(e, op);
    }
    static Expression replace_all(const Expression& e, const Expression& target, const Expression& value) {
        if (target==value) return e;
        AlgebraTimer timing;
        return replace(e, target, value);
    }
    static std::vector<Expression> symbols(const Expression& e) { return free_symbols(e); }
    static Expression denominator_of(const Expression& e) { AlgebraTimer timing; return denominator(e); }
    static Expression factor_of(const Expression& e) { AlgebraTimer timing; return factor(e); }
    static std::vector<Expression> factors(const Expression& e) {
        if (e.kind()!=Kind::Mul) return {e};
        return args_view(e);
    }
    static std::vector<Expression> denominator_bases(const Expression& e) {
        std::vector<Expression> result;
        for (const auto& factor:factors(e)) {
            if (one(factor)) continue;
            result.push_back(factor.kind()==Kind::Pow ? args_view(factor).front() : factor);
        }
        return result;
    }
    static bool one(const Expression& e) { return is_one(e); }
    static Expression content_only(const Expression& e) {
        AlgebraTimer timing;
        if (e.kind()!=Kind::Add) return e;
        auto terms=args_view(e);
        fmpz_t g,l; fmpz_init(g); fmpz_init_set_ui(l,1);
        ExpressionMap<long> common; bool first=true;
        for (const auto& term:terms) {
            auto [coefficient,rest]=is_number(term)?std::make_pair(num_of(term),e.ctx()->one()):split_coeff(term);
            fmpz_gcd(g,g,fmpq_numref(coefficient.re()));
            fmpz_lcm(l,l,fmpq_denref(coefficient.re()));
            ExpressionMap<long> here;
            auto factors=rest.kind()==Kind::Mul?as<MulNode>(rest).factors:std::vector<Expression>{rest};
            for (const auto& factor:factors) {
                auto [base,exponent]=split_power(factor);
                if (base.kind()==Kind::Symbol && is_integer_number(exponent) && num_of(exponent).fits_si())
                    here[base]=num_of(exponent).get_si();
            }
            if (first) { common=here; first=false; }
            else for (auto it=common.begin();it!=common.end();) {
                auto found=here.find(it->first);
                if (found==here.end()) it=common.erase(it);
                else { it->second=std::min(it->second,found->second); ++it; }
            }
        }
        Num content=Num::rational(g,l); fmpz_clear(g); fmpz_clear(l);
        const auto& sum=as<AddNode>(e);
        if (!sum.coeffs.empty() && sum.coeffs[0].is_negative_real()) content=-content;
        std::vector<Expression> factors{number(e.ctx(),content)};
        for (const auto& [base,exponent]:common) factors.push_back(pow_si(base,exponent));
        auto divisor=mul(e.ctx(),factors);
        if (is_one(divisor)) return e;
        std::vector<Expression> inner;
        for (const auto& term:terms) inner.push_back(div(term,divisor));
        return mul(divisor,add(e.ctx(),inner));
    }
    static bool form_satisfied(const Expression& e, const std::string& form) {
        if (form.empty()) return true;
        if (form!="common_denominator_factored") throw std::invalid_argument("unsupported goal form");
        // A sum with a symbolic denominator is not a structurally represented
        // polynomial quotient. Reject it without first constructing/factoring
        // a potentially enormous common denominator. Polynomial sums still
        // require the exact normal-form check below.
        if (sum(e)) {
            ExpressionSet seen;
            std::vector<Expression> pending{e};
            while (!pending.empty()) {
                auto node=pending.back(); pending.pop_back();
                if (!seen.insert(node).second) continue;
                if (node.kind()==Kind::Pow && power(node)<0) return false;
                auto children=args(node);
                pending.insert(pending.end(),children.begin(),children.end());
            }
        }
        AlgebraTimer timing;
        return e==factor(together(e));
    }
    static Expression transform(const Expression& e,const std::string& op,const std::vector<int>& indices,
                                const Expression& variable,const std::string& inner,const std::string& coefficient,long terms) {
        AlgebraTimer timing;
        if (op=="factor_content") return content_only(e);
        if (op=="merge_terms") {
            if (inner!="together" || indices.size()<2 || !std::is_sorted(indices.begin(),indices.end())
                || std::adjacent_find(indices.begin(),indices.end())!=indices.end())
                throw std::invalid_argument("invalid subset action");
            return merge_terms(e,indices,"together");
        }
        if (op=="num" || op=="den") {
            if (inner!="factor" && inner!="cancel" && inner!="together" && inner!="expand" && inner!="factor_content")
                throw std::invalid_argument("invalid component operation");
            auto [n,d]=fraction(e);
            auto value=transform(op=="num"?n:d,inner,{},Expression(),"","",terms);
            return op=="num"?div(value,d):div(n,value);
        }
        if (op=="collect") {
            if (!variable || (coefficient!="" && coefficient!="factor" && coefficient!="together")) throw std::invalid_argument("invalid collect action");
            return collect(e,{variable},coefficient);
        }
        if (op=="apart") { if (!variable) throw std::invalid_argument("apart requires a variable"); return apart(e,variable); }
        if (op!="factor" && op!="cancel" && op!="together" && op!="expand") throw std::invalid_argument("invalid transformation");
        return operation(e,op,terms);
    }
    static bool equal(const Expression& a, const Expression& b) {
        if (a == b) return true;
        auto result = is_rational_zero(sub(a,b));
        return result && *result;
    }
    static std::optional<bool> equality_verdict(const Expression& a,const Expression& b) {
        if(a==b)return true;
        return is_rational_zero(sub(a,b));
    }
};
}
