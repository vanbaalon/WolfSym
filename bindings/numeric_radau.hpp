// Native Radau stage and dense arithmetic, preserving portable rounding order.
#pragma once
#include "numeric_dyadic.hpp"
#include <vector>

#if PY_VERSION_HEX >= 0x030D0000
namespace wolfsymb::numeric_radau {
namespace nb=nanobind;
constexpr auto rnd=ARF_RND_NEAR;
struct Values {
    std::vector<arf_struct> data;
    explicit Values(size_t n):data(n) {for(auto& x:data) arf_init(&x);}
    ~Values() {for(auto& x:data) arf_clear(&x);}
    Values(const Values&)=delete;
    arf_ptr operator[](size_t i) {return &data[i];}
    arf_srcptr operator[](size_t i) const {return &data[i];}
};
inline nb::list list(nb::handle x,size_t n) {
    if(!nb::isinstance<nb::list>(x)||nb::len(x)!=n) throw std::invalid_argument("native Radau array shape");
    return nb::borrow<nb::list>(x);
}
inline void point(arf_t out,nb::handle x) {
    dyadic::set(out,x);
    if(!arf_is_zero(out) && (arf_cmpabs_2exp_si(out,1000000)>0 || arf_cmpabs_2exp_si(out,-1000000)<0))
        throw std::invalid_argument("native Radau exponent range");
}
inline void read(Values& out,nb::handle rows,size_t n,size_t m) {
    auto a=list(rows,n);
    for(size_t i=0;i<n;++i) {check_deadline();auto row=list(a[i],m);
        for(size_t j=0;j<m;++j) point(out[i*m+j],row[j]);}
}
inline nb::list export_rows(const Values& values,size_t n,size_t m) {
    nb::list out;
    for(size_t i=0;i<n;++i) {check_deadline();nb::list row;
        for(size_t j=0;j<m;++j) row.append(dyadic::get(values[i*m+j]));out.append(row);}
    return out;
}
inline size_t dimension(size_t n,size_t s,int bits,size_t arrays) {
    if(!n||n>1024) throw std::invalid_argument("native Radau state bound");
    if(n*s*arrays*(size_t(bits)/8+64)>64*1024*1024)
        throw std::invalid_argument("native Radau storage budget");
    return n;
}
inline void sum(arf_t out,const Values& terms,int bits) {
    // mpmath fsum can discard terms at extreme exponent spreads. Stay in its
    // exact-accumulation region, otherwise let the portable implementation decide.
    slong lo=WORD_MAX,hi=WORD_MIN;
    for(const auto& v:terms.data) if(!arf_is_zero(&v)) {
        slong e=fmpz_get_si(ARF_EXPREF(&v))-arf_bits(&v);
        lo=std::min(lo,e);hi=std::max(hi,e);
    }
    if(lo!=WORD_MAX && hi-lo>2*bits) throw std::invalid_argument("native Radau sum exponent span");
    arf_sum(out,terms.data.data(),terms.data.size(),bits,rnd);
}
class Stage;
class Dense;
class Plan {
public:
    size_t s;int bits;Values A,basis;
    Plan(const nb::list& a,const nb::list& b,int precision):
        s(a.size()),bits(precision),A(checked(s,bits)*s),basis(s*(s+1)) {
        InterruptScope scope;read(A,a,s,s);read(basis,b,s,s+1);
    }
    static size_t checked(size_t s,int bits) {
        if(s<3||s>41||bits<54||bits>4000) throw std::invalid_argument("native Radau plan bounds");return s;
    }
};
class Stage {
    const Plan& plan;
    size_t n;
    Values y,z,k,scales,work,terms;
    dyadic::Arf h,rtol,atol;
    bool ready=false;
public:
    Stage(const Plan& p,const nb::list& initial,nb::handle step,nb::handle rt,nb::handle at):
        plan(p),n(dimension(initial.size(),p.s,p.bits,8)),y(n),z(n*p.s),k(n*p.s),scales(n*p.s),work(n*p.s),terms(p.s) {
        InterruptScope scope;point(h.value,step);point(rtol.value,rt);point(atol.value,at);
        if(arf_is_zero(h.value)||arf_sgn(rtol.value)<=0||arf_sgn(atol.value)<=0)
            throw std::invalid_argument("native Radau step/tolerance");
        for(size_t j=0;j<n;++j) {if(!(j%64)) check_deadline();point(y[j],initial[j]);for(size_t i=0;i<p.s;++i) arf_set(z[i*n+j],y[j]);}
    }
    nb::tuple residual(const nb::list& rhs) {
        InterruptScope scope;ready=false;read(k,rhs,plan.s,n);dyadic::Arf total,a,b,ratio,maximum;
        for(size_t i=0;i<plan.s;++i) {check_deadline();for(size_t v=0;v<n;++v) {
            for(size_t j=0;j<plan.s;++j) arf_mul(terms[j],plan.A[i*plan.s+j],k[j*n+v],plan.bits,rnd);
            sum(total.value,terms,plan.bits);
            arf_mul(total.value,h.value,total.value,plan.bits,rnd);
            arf_add(total.value,y[v],total.value,plan.bits,rnd);
            arf_sub(work[i*n+v],total.value,z[i*n+v],plan.bits,rnd);
            arf_abs(a.value,y[v]);arf_abs(b.value,z[i*n+v]);
            arf_mul(a.value,rtol.value,arf_cmp(a.value,b.value)>=0?a.value:b.value,plan.bits,rnd);
            arf_add(scales[i*n+v],atol.value,a.value,plan.bits,rnd);
            arf_abs(a.value,work[i*n+v]);arf_div(ratio.value,a.value,scales[i*n+v],plan.bits,rnd);
            if(arf_cmp(ratio.value,maximum.value)>0) arf_set(maximum.value,ratio.value);
        }}
        auto rows=export_rows(work,plan.s,n);ready=true;
        return nb::make_tuple(rows,dyadic::get(maximum.value));
    }
    nb::tuple correct(const nb::list& delta) {
        InterruptScope scope;if(!ready) throw std::invalid_argument("native Radau residual required before correction");
        read(work,delta,plan.s,n);dyadic::Arf a,ratio,maximum;
        for(size_t i=0;i<plan.s;++i) {check_deadline();for(size_t j=0;j<n;++j) {
            size_t v=i*n+j;arf_abs(a.value,work[v]);arf_div(ratio.value,a.value,scales[v],plan.bits,rnd);
            if(arf_cmp(ratio.value,maximum.value)>0) arf_set(maximum.value,ratio.value);
            arf_add(work[v],z[v],work[v],plan.bits,rnd);
        }}
        auto rows=export_rows(work,plan.s,n);auto r=dyadic::get(maximum.value);check_deadline();
        for(size_t i=0;i<n*plan.s;++i) arf_swap(z[i],work[i]);ready=false;
        return nb::make_tuple(rows,r);
    }
};
class Dense {
    size_t n,s;int bits;Values coeff;
    dyadic::Arf h;
public:
    Dense(const Plan& p,const nb::list& initial,nb::handle step,const nb::list& rhs):
        n(dimension(initial.size(),p.s+1,p.bits,3)),s(p.s),bits(p.bits),coeff(n*(s+1)) {
        InterruptScope scope;point(h.value,step);if(arf_is_zero(h.value)) throw std::invalid_argument("native Radau zero step");
        Values k(n*s),terms(s);read(k,rhs,s,n);dyadic::Arf total;
        for(size_t v=0;v<n;++v) {check_deadline();point(coeff[v*(s+1)],initial[v]);
            for(size_t degree=1;degree<=s;++degree) {
                for(size_t j=0;j<s;++j) arf_mul(terms[j],k[j*n+v],p.basis[j*(s+1)+degree],bits,rnd);
                sum(total.value,terms,bits);arf_mul(coeff[v*(s+1)+degree],h.value,total.value,bits,rnd);
            }
        }
    }
    nb::list coefficients() {InterruptScope scope;return export_rows(coeff,n,s+1);}
    nb::list evaluate(nb::handle argument,int order) {
        InterruptScope scope;if(order!=0&&order!=1) throw std::invalid_argument("native Radau derivative order");
        dyadic::Arf q,value,term;point(q.value,argument);nb::list out;
        for(size_t v=0;v<n;++v) {check_deadline();arf_zero(value.value);
            for(int degree=int(s);degree>=order;--degree) {
                arf_mul(value.value,value.value,q.value,bits,rnd);
                if(order) arf_mul_ui(term.value,coeff[v*(s+1)+degree],degree,bits,rnd);
                else arf_set(term.value,coeff[v*(s+1)+degree]);
                arf_add(value.value,value.value,term.value,bits,rnd);
            }
            if(order) arf_div(value.value,value.value,h.value,bits,rnd);
            out.append(dyadic::get(value.value));
        }
        return out;
    }
};
inline void bind(nb::module_& m) {
    if constexpr(std::endian::native==std::endian::little&&sizeof(ulong)==8) {
        nb::class_<Stage>(m,"ArfRadauStage").def("residual",&Stage::residual).def("correct",&Stage::correct);
        nb::class_<Dense>(m,"ArfRadauDense").def("evaluate",&Dense::evaluate).def("coefficients",&Dense::coefficients);
        nb::class_<Plan>(m,"ArfRadauPlan").def(nb::init<const nb::list&,const nb::list&,int>())
            .def("start",[](const Plan& p,const nb::list& y,nb::handle h,nb::handle rt,nb::handle at) {
                return new Stage(p,y,h,rt,at);
            },nb::rv_policy::take_ownership,nb::keep_alive<0,1>())
            .def("dense",[](const Plan& p,const nb::list& y,nb::handle h,const nb::list& k) {
                return new Dense(p,y,h,k);
            },nb::rv_policy::take_ownership);
    }
}
}
#endif
