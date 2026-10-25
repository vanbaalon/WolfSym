#pragma once
#include <algorithm>
#include <chrono>
#include <map>
// The only runtime header allowed to include parent-kernel headers.
#include "core/deadline.hpp"
#include "core/sha256.hpp"
#include "expr/expr.hpp"
#include "expr/ops.hpp"
#include "io/cbor.hpp"
#include "io/lower.hpp"
#include "poly/poly.hpp"
#include "tools/tools.hpp"
#include "tools/simplify.hpp"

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
    // The parent owns orchestration in this adapter; the optional module owns
    // its typed, checked catalogue and all-equal-occurrence executor.
    template<class Propose,class Apply,class Accept>
    static auto parent_search(const Expression& initial,double seconds,long states,long actions,long depth,
                              double growth,const std::string& measure,Propose propose,Apply apply,Accept accept) {
        wolfsymb::SimplifyStrategy strategy;bool complete=true;
        strategy.default_on_empty=false;
        strategy.tie_key=[](const Expression& e){return digest(e);};
        strategy.enumeration_complete=[&]{return complete;};
        strategy.accept=accept;
        strategy.propose=[&](const Expression& e){
            auto [raw,all]=propose(e);complete &= all;std::vector<wolfsymb::Action> result;
            for(const auto& r:raw){wolfsymb::Action a;a.source=r.source;a.target=r.target;a.op=r.operation;
                a.indices=r.subset;a.var=r.variable;a.inner_op=r.inner_op;a.coefficient_op=r.coeff_op;a.replace_all_equal=true;result.push_back(a);}
            return result;};
        strategy.apply=[&](const Expression& e,const wolfsymb::Action& a){return apply(e,a.source,a.target,a.op,a.indices,a.var,a.inner_op,a.coefficient_op);};
        wolfsymb::SimplifyOptions options;options.seconds=seconds;options.max_states=states;options.max_actions=actions;options.max_depth=depth;
        options.growth_factor=growth;options.measure=measure;options.patience=0;options.zero_seconds_is_limit=true;
        return wolfsymb::simplify(initial,strategy,options);
    }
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
    static Expression from_cbor(const std::string& bytes) { return deserialize(bytes,nullptr,16u<<20); }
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
    static long polynomial_degree(const Expression& e,const Expression& variable,long maximum,
                                  const std::vector<Expression>& nodes) {
        if (!variable || variable.kind()!=Kind::Symbol || variable.ctx()!=e.ctx())
            throw UnsupportedDomainError("Horner requires a symbol in the target context");
        ExpressionMap<long> degrees;
        for (const auto& node:nodes) {
            check_deadline();
            long degree=0;
            if (node==variable) degree=1;
            else if (node.kind()==Kind::Add) {
                for (const auto& child:args(node)) degree=std::max(degree,degrees.at(child));
            } else if (node.kind()==Kind::Mul) {
                for (const auto& child:args(node)) {
                    if (degree>maximum-degrees.at(child)) throw std::length_error("Horner degree exceeds max_power");
                    degree+=degrees.at(child);
                }
            } else if (node.kind()==Kind::Pow) {
                auto children=args(node);
                long base=degrees.at(children[0]),exponent=power(node);
                if (base && exponent<0) throw UnsupportedDomainError("Horner requires polynomial dependence on its variable");
                if (base && exponent>maximum/base) throw std::length_error("Horner degree exceeds max_power");
                degree=base*std::max(0L,exponent);
            }
            if (degree>maximum) throw std::length_error("Horner degree exceeds max_power");
            degrees[node]=degree;
        }
        return degrees.at(e);
    }
    static Expression horner(const Expression& e,const Expression& variable,long terms,long maximum,
                             const std::vector<Expression>& nodes) {
        polynomial_degree(e,variable,maximum,nodes);
        if (std::find(nodes.begin(),nodes.end(),variable)==nodes.end())
            throw std::invalid_argument("Horner variable is absent from target");
        auto expanded=operation(e,"expand",terms);
        auto summands=expanded.kind()==Kind::Add ? args(expanded) : std::vector<Expression>{expanded};
        if (summands.size()>size_t(terms)) throw std::length_error("Horner expansion exceeds max_terms");
        std::map<long,std::vector<Expression>> groups;
        for (const auto& term:summands) {
            check_deadline();
            long degree=0;
            std::vector<Expression> rest;
            for (const auto& factor:term.kind()==Kind::Mul ? args(term) : std::vector<Expression>{term}) {
                if (factor==variable) ++degree;
                else if (factor.kind()==Kind::Pow && args(factor)[0]==variable) degree+=power(factor);
                else {
                    if (depends_on(factor,variable)) throw UnsupportedDomainError("Horner expansion is not polynomial");
                    rest.push_back(factor);
                }
            }
            groups[degree].push_back(mul(e.ctx(),rest));
        }
        auto it=groups.rbegin();
        long previous=it->first;
        auto result=add(e.ctx(),it->second);
        for (++it;it!=groups.rend();++it) {
            check_deadline();
            result=add(mul(result,pow_si(variable,previous-it->first)),add(e.ctx(),it->second));
            previous=it->first;
        }
        return mul(result,pow_si(variable,previous));
    }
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
    static ExpressionSet domain_guards(const Expression& e) {
        ExpressionSet seen,guards;std::vector<Expression> pending{e};
        while(!pending.empty()){check_deadline();auto node=pending.back();pending.pop_back();if(!seen.insert(node).second)continue;
            auto children=args(node);if(node.kind()==Kind::Pow && power(node)<0 && children[0].kind()!=Kind::Number)guards.insert(children[0]);
            pending.insert(pending.end(),children.begin(),children.end());}
        return guards;
    }
    static bool domain_implied(const Expression& before,const Expression& after,const Expression& initial=Expression()) {
        auto allowed=domain_guards(before),required=domain_guards(after);
        if(std::all_of(required.begin(),required.end(),[&](const auto& guard){return allowed.count(guard);}))return true;
        if(initial){auto extra=domain_guards(initial);allowed.insert(extra.begin(),extra.end());}
        std::vector<Expression> numerators;bool prepared=false;
        for(const auto& guard:required){
            if(allowed.count(guard))continue;
            AlgebraTimer timing;
            auto remaining=fraction(cancel(guard)).first;if(is_zero(remaining))return false;
            if(!prepared){for(const auto& known:allowed)numerators.push_back(fraction(cancel(known)).first);prepared=true;}
            for(const auto& known:numerators){
                while(!is_number(remaining)){check_deadline();auto common=gcd_poly(remaining,known);if(is_number(common))break;remaining=cancel(div(remaining,common));}
                if(is_number(remaining))break;
            }
            if(!is_number(remaining) || is_zero(remaining))return false;
        }return true;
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
                                const Expression& variable,const std::string& inner,const std::string& coefficient,long terms,
                                long maximum_degree=256,const std::vector<Expression>* nodes=nullptr) {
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
        if (op=="horner") {
            if (!nodes || !inner.empty() || !coefficient.empty() || !indices.empty())
                throw std::invalid_argument("invalid Horner action");
            return horner(e,variable,terms,maximum_degree,*nodes);
        }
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
