#include "physics/special.hpp"
#include "expr/ops.hpp"
#include "core/deadline.hpp"
#include "core/scope_exit.hpp"
#include <flint/acb_modular.h>
#include <flint/acb_dirichlet.h>
#include <flint/acb_poly.h>
#include <flint/arith.h>
#include <array>

namespace wolfsymb::physics {
namespace {
bool small(const Expr& e,long& n){if(!is_number(e)||!num_of(e).fits_si())return false;n=num_of(e).get_si();return true;}
Expr F(Context* c,Builtin b,std::vector<Expr> a){return call(c->builtin(b),a,c);}
// Laurent expansions repeatedly reuse the same mathematical constants. Keep
// bounded, thread-local certified balls; never cache argument-dependent values.
struct StieltjesConstant {
    acb_t value;
    slong precision=0;
    StieltjesConstant(){acb_init(value);}
    ~StieltjesConstant(){acb_clear(value);}
    StieltjesConstant(const StieltjesConstant&)=delete;
};
void ordinary_stieltjes(acb_t out,long index,const fmpz_t n,slong prec){
    acb_t one;acb_init(one);acb_one(one);auto clean=scope_exit([&]{acb_clear(one);});
    if(index>32 || prec>4096){acb_dirichlet_stieltjes(out,n,one,prec);return;}
    thread_local std::array<StieltjesConstant,33> cache;
    auto& slot=cache[index];
    if(slot.precision<prec){
        check_deadline();acb_dirichlet_stieltjes(slot.value,n,one,prec+32);
        slot.precision=prec;
    }
    acb_set_round(out,slot.value,prec);
}
Expr bernoulli_polynomial(Context* c,long n,const Expr& x) {
    fmpq_t b;fmpq_init(b);auto clear=scope_exit([&]{fmpq_clear(b);});
    Num bin(1);std::vector<Expr> terms;
    for(long k=0;k<=n;++k){arith_bernoulli_number(b,k);terms.push_back(mul(number(c,bin*Num(b,num_of(c->zero()).re())),pow_si(x,n-k)));if(k<n)bin=bin*Num(n-k)/Num(k+1);}
    return add(c,terms);
}
}
bool is_special(const Head* h){auto b=(h->base?h->base:h)->builtin;return b>=Builtin::HarmonicNumber && b<=Builtin::StieltjesGamma2;}
Expr harmonic_finite(Context* c,const Expr& z,const Expr& r,long max_n) {
    long n,m;
    if(!small(z,n)||n<0||n>max_n||!small(r,m)||m < -32 || m>32)return {};
    if(m==0)return z;
    if(m==1){fmpq_t q;fmpq_init(q);auto clear=scope_exit([&]{fmpq_clear(q);});fmpq_harmonic_ui(q,n);return number(c,Num::take_real(q));}
    Num total;
    for(long k=1;k<=n;++k){if(k%256==0)check_deadline();total+=Num(k).pow_si(-m);}
    return number(c,std::move(total));
}
Expr l0(Context* c,const Head* h,const std::vector<Expr>& a) {
    const auto b=h->builtin;const Expr& z=a[0];long n;
    if(b==Builtin::HarmonicNumber || b==Builtin::HarmonicNumber2){
        Expr r=a.size()==1?c->one():a[1];
        if(is_zero(z))return c->zero();
        if(is_zero(r))return z;
        long order;
        if(small(r,order)&&order<0&&order>=-32)
            return sub(F(c,Builtin::HurwitzZeta,{r,c->one()}),F(c,Builtin::HurwitzZeta,{r,add(z,c->one())}));
        if(Expr v=harmonic_finite(c,z,r,64))return v;
        if(a.size()==2&&is_one(r))return F(c,Builtin::HarmonicNumber,{z});
    }
    if(b==Builtin::HurwitzZeta){
        if(small(z,n)&&n<=0&&n>=-32)return mul(number(c,Num(-1,1-n)),bernoulli_polynomial(c,1-n,a[1]));
        if(is_one(a[1]))return F(c,Builtin::Zeta,{z});
    }
    if(b==Builtin::BarnesG && small(z,n)){
        if(n<=0)return c->zero();
        if(n<=32){Num out(1),fac(1);for(long k=1;k<n-1;++k){fac*=Num(k);out*=fac;}return number(c,out);}
    }
    if(b==Builtin::EllipticTheta2)return F(c,Builtin::EllipticTheta,{a[0],c->zero(),a[1]});
    if(b==Builtin::EllipticTheta){
        if(!small(a[0],n)||n<1||n>4)throw UnsupportedDomainError("ellipticTheta: index must be an integer from 1 to 4");
        if(is_zero(a[2]))return n<=2?c->zero():c->one();
        if(n==1&&is_zero(a[1]))return c->zero();
    }
    if(b==Builtin::StieltjesGamma2){
        if(!small(z,n)||n<0)throw UnsupportedDomainError("stieltjesGamma: index must be a nonnegative integer");
        if(n==0)return neg(F(c,Builtin::PolyGamma,{c->zero(),a[1]}));
        if(is_one(a[1]))return F(c,Builtin::StieltjesGamma,{z});
    }
    return {};
}
Expr partial(const CallNode& c,size_t k,Context* ctx) {
    auto b=c.head->builtin;const auto& a=c.args;auto one=ctx->one();
    if(b==Builtin::HarmonicNumber)return F(ctx,Builtin::PolyGamma,{one,add(a[0],one)});
    if(b==Builtin::HarmonicNumber2 && k==0)return mul(a[1],F(ctx,Builtin::HurwitzZeta,{add(a[1],one),add(a[0],one)}));
    if(b==Builtin::HurwitzZeta && k==1)return neg(mul(a[0],F(ctx,Builtin::HurwitzZeta,{add(a[0],one),a[1]})));
    if(b==Builtin::BarnesG){
        Expr zm=sub(a[0],one),half=ctx->half();
        Expr d=add(ctx,{mul(zm,F(ctx,Builtin::PolyGamma,{ctx->zero(),a[0]})),neg(zm),mul(half,sub(F(ctx,Builtin::Log,{mul(integer(ctx,2),constant(ctx,ConstantId::Pi))}),one))});
        return mul(call(c.head,a,ctx),d);
    }
    if(b==Builtin::EllipticTheta){
        if(k==0)throw UnsupportedDomainError("diff: theta index is discrete");
        if(k==2){auto d=call(ctx->derivative(c.head,{0,2,0}),a,ctx);return neg(div(d,mul(integer(ctx,4),a[2])));}
    }
    return {};
}
bool numeric_derivative(const Head* h){return h->is_derivative() && h->base->builtin==Builtin::EllipticTheta && h->orders[0]==0 && h->orders[2]==0 && h->orders[1]<=64;}
void evaluate(acb_t out,const CallNode& c,const std::function<acb_srcptr(const Expr&)>& at,slong prec) {
    auto h=c.head;auto b=(h->base?h->base:h)->builtin;const auto& a=c.args;
    if(h->is_derivative()&&!numeric_derivative(h))throw UnsupportedDomainError("evaluate: unsupported special-function parameter derivative");
    acb_t t,u,v;acb_init(t);acb_init(u);acb_init(v);auto clear=scope_exit([&]{acb_clear(t);acb_clear(u);acb_clear(v);});
    if(b==Builtin::HarmonicNumber || b==Builtin::HarmonicNumber2){
        acb_add_ui(t,at(a[0]),1,prec);
        if(a.size()==1||acb_is_one(at(a[1]))){acb_digamma(out,t,prec);arb_const_euler(acb_realref(u),prec);acb_add(out,out,u,prec);return;}
        // Deflate both zeta values before subtraction: stable also as r -> 1.
        acb_poly_t s,p,q;acb_poly_init(s);acb_poly_init(p);acb_poly_init(q);
        auto clean=scope_exit([&]{acb_poly_clear(s);acb_poly_clear(p);acb_poly_clear(q);});
        acb_poly_set_acb(s,at(a[1]));acb_one(u);
        acb_poly_zeta_series(p,s,u,1,1,prec);acb_poly_zeta_series(q,s,t,1,1,prec);
        acb_poly_get_coeff_acb(out,p,0);acb_poly_get_coeff_acb(u,q,0);acb_sub(out,out,u,prec);return;
    }
    if(b==Builtin::HurwitzZeta){acb_hurwitz_zeta(out,at(a[0]),at(a[1]),prec);return;}
    if(b==Builtin::BarnesG){acb_barnes_g(out,at(a[0]),prec);return;}
    if(b==Builtin::StieltjesGamma2){
        long n;if(!small(a[0],n)||n<0)throw UnsupportedDomainError("stieltjesGamma: invalid index");
        fmpz_t k;fmpz_init_set_ui(k,n);auto clean=scope_exit([&]{fmpz_clear(k);});
        long shift;
        if(n<=32 && small(a[1],shift) && shift>=2 && shift<=32){
            // gamma_n(a+1)=gamma_n(a)-Log(a)^n/a. The a=1 routine
            // reuses FLINT's efficient ordinary Stieltjes constants.
            ordinary_stieltjes(out,n,k,prec);
            for(long j=1;j<shift;++j){
                acb_set_ui(t,j);acb_log(u,t,prec);acb_pow_ui(u,u,n,prec);
                acb_div_ui(u,u,j,prec);acb_sub(out,out,u,prec);
            }
        }else acb_dirichlet_stieltjes(out,k,at(a[1]),prec);
        return;
    }
    if(b==Builtin::EllipticTheta){
        long j;if(!small(a[0],j)||j<1||j>4)throw UnsupportedDomainError("ellipticTheta: invalid index");
        acb_abs(acb_realref(u),at(a[2]),prec);arb_one(acb_realref(v));
        if(!arb_lt(acb_realref(u),acb_realref(v)))throw UnsupportedDomainError("ellipticTheta requires abs(q) < 1");
        if(acb_is_zero(at(a[2]))){if(h->is_derivative())acb_zero(out);else acb_set_ui(out,j>=3);return;}
        acb_const_pi(u,prec);acb_div(t,at(a[1]),u,prec);
        acb_log(v,at(a[2]),prec);acb_div(v,v,u,prec);acb_div_onei(v,v); // tau=Log(q)/(i pi), z_Arb=z/pi
        long n=h->is_derivative()?h->orders[1]:0,len=n+1;
        acb_ptr jets=_acb_vec_init(4*len);auto clean=scope_exit([&]{_acb_vec_clear(jets,4*len);});
        acb_modular_theta_jet(jets,jets+len,jets+2*len,jets+3*len,t,v,len,prec);
        acb_set(out,jets+(j-1)*len+n);
        for(long k=1;k<=n;++k){acb_mul_ui(out,out,k,prec);acb_div(out,out,u,prec);}
        return;
    }
    throw UnsupportedDomainError("evaluate: unsupported physics special function");
}
}
