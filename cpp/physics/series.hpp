#pragma once
#include "series/engine.hpp"
#include "physics/special.hpp"
namespace wolfsymb::series_detail {
template<class R> typename Engine<R>::NodeP physics_series(Engine<R>& E,const Expr& e) {
    using T=typename R::T;using NodeP=typename Engine<R>::NodeP;
    auto& c=as<CallNode>(e);auto h=c.head;auto ctx=E.ctx;const auto& a=c.args;
    if(h->is_derivative()||!physics::is_special(h))return nullptr;
    auto F=[&](Builtin b,std::vector<Expr> xs){return call(ctx->builtin(b),xs,ctx);};
    auto small=[](const Expr& x,long& n){if(!is_number(x)||!num_of(x).fits_si())return false;n=num_of(x).get_si();return true;};
    if(h->builtin==Builtin::HarmonicNumber)
        return E.build(add(F(Builtin::PolyGamma,{ctx->zero(),add(a[0],ctx->one())}),wolfsymb::constant(ctx,ConstantId::EulerGamma)));
    if(h->builtin==Builtin::HarmonicNumber2){
        if(!E.depends(a[1]))return E.build(sub(F(Builtin::Zeta,{a[1]}),F(Builtin::HurwitzZeta,{a[1],add(a[0],ctx->one())})));
        long n;
        if(small(a[0],n)&&n>=0&&n<=1000){std::vector<Expr> terms;for(long k=1;k<=n;++k)terms.push_back(pow(integer(ctx,k),neg(a[1])));return E.build(add(ctx,terms));}
        if(!E.depends(a[0])){
            NodeP s=E.build(a[1]);Expr s0=E.r.to_expr(E.regular_constant(s,"harmonic order"));
            if(is_one(s0)){NodeP delta=E.add_const(s,E.r.from_num(Num(-1)));Expr z=add(a[0],ctx->one());
                return E.compose(delta,[ctx,z](long k){return mul(number(ctx,(k%2?Num(-1):Num(1))/factorial(k)),sub(call(ctx->builtin(Builtin::StieltjesGamma),{integer(ctx,k)},ctx),call(ctx->builtin(Builtin::StieltjesGamma2),{integer(ctx,k),z},ctx)));});}
        }
    }
    if(h->builtin==Builtin::HurwitzZeta){
        if(E.depends(a[0])&&!E.depends(a[1])){
            NodeP s=E.build(a[0]);Expr s0=E.r.to_expr(E.regular_constant(s,"Hurwitz zeta order"));
            if(is_one(s0)){NodeP delta=E.add_const(s,E.r.from_num(Num(-1)));Expr z=a[1];
                NodeP reg=E.compose(delta,[ctx,z](long k){return mul(number(ctx,(k%2?Num(-1):Num(1))/factorial(k)),call(ctx->builtin(Builtin::StieltjesGamma2),{integer(ctx,k),z},ctx));});
                return E.template make<SumNode<R>>(std::vector<std::pair<NodeP,T>>{{E.inverse(delta),E.r.one()},{reg,E.r.one()}},E.r.zero());}
        }
        if(E.depends(a[1])){auto q=E.build(a[1]);Expr z0=E.r.to_expr(E.regular_constant(q,"Hurwitz zeta shift"));long n;
            if(small(z0,n)&&n<=0)throw UnsupportedDomainError("series: Hurwitz zeta at a singular shift is outside the supported domain");}
    }
    if(h->builtin==Builtin::BarnesG){
        auto z=E.build(a[0]);Expr z0=E.r.to_expr(E.regular_constant(z,"Barnes G"));long n;
        if(small(z0,n)&&n<=0&&n>=-32){Expr f=F(Builtin::BarnesG,{add(a[0],integer(ctx,1-n))});for(long j=0;j<=-n;++j)f=div(f,F(Builtin::Gamma,{add(a[0],integer(ctx,j))}));return E.build(f);}
    }
    if(h->builtin==Builtin::EllipticTheta && E.depends(a[2])){
        if(E.depends(a[1]))throw UnsupportedDomainError("series: simultaneous theta argument and nome expansion is unsupported");
        auto q=E.build(a[2]);Expr q0=E.r.to_expr(E.regular_constant(q,"theta nome"));
        if(is_zero(q0)){
            long index=num_of(a[0]).get_si(),v=q->valuation();
            if(v<=0||q->pre!=ctx->one())throw UnsupportedDomainError("series: theta nome needs a positive valuation");
            long bound=std::max<long>(0,E.target+E.den);std::vector<Expr> terms;
            if(index>=3)terms.push_back(ctx->one());
            for(long k=index<=2?0:1;k<=bound+2;++k){
                long four_power=index<=2?(2*k+1)*(2*k+1):4*k*k;
                if(four_power*v>4*bound)break;
                auto freq=integer(ctx,index<=2?2*k+1:2*k);
                auto trig=F(index==1?Builtin::Sin:Builtin::Cos,{mul(freq,a[1])});
                long sign=((index==1||index==4)&&(k%2))?-2:2;
                terms.push_back(mul(ctx,{integer(ctx,sign),pow(a[2],number(ctx,Num(four_power,4))),trig}));
            }
            return E.build(add(ctx,terms));
        }
    }
    return nullptr;
}
}
