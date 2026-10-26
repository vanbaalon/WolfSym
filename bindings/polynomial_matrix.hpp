// Small univariate polynomial matrices: one native fraction-free factorization
// for all RHS. Unsupported coefficients and singular cases retain the general
// Q(i)(parameters) solver and its specialization/consistency handling.
#pragma once
#include <flint/fmpz_poly.h>
#include <flint/fmpz_poly_mat.h>
#include "poly/rational.hpp"

namespace polynomial_matrices {
struct Poly {
    fmpz_poly_t p;
    Poly(){fmpz_poly_init(p);} ~Poly(){fmpz_poly_clear(p);}
    Poly(const Poly&)=delete;
};
struct Mat {
    fmpz_poly_mat_t p;
    Mat(slong m,slong n){fmpz_poly_mat_init(p,m,n);} ~Mat(){fmpz_poly_mat_clear(p);}
};
inline bool admit(const Expr& e,ExprSet& symbols,size_t& budget) {
    if (!budget--) return false;
    switch(e.kind()) {
        case Kind::Number:return num_of(e).is_integer();
        case Kind::Symbol:symbols.insert(e);return symbols.size()<=1;
        case Kind::Add:{auto& a=as<AddNode>(e);if(!a.constant.is_integer()) return false;
            for(size_t i=0;i<a.terms.size();++i) if(!a.coeffs[i].is_integer()||!admit(a.terms[i],symbols,budget))return false;return true;}
        case Kind::Mul:{auto& a=as<MulNode>(e);if(!a.coeff.is_integer())return false;
            for(auto& f:a.factors)if(!admit(f,symbols,budget))return false;return true;}
        case Kind::Pow:{auto& p=as<PowNode>(e);return is_integer_number(p.exp)&&num_of(p.exp).fits_si()&&num_of(p.exp).get_si()>=0&&num_of(p.exp).get_si()<=16&&admit(p.base,symbols,budget);}
        default:return false;
    }
}
inline bool convert(fmpz_poly_t out,const Expr& e) {
    switch(e.kind()) {
        case Kind::Number:fmpz_poly_set_fmpz(out,fmpq_numref(num_of(e).re()));break;
        case Kind::Symbol:fmpz_poly_set_coeff_si(out,1,1);break;
        case Kind::Add:{auto& a=as<AddNode>(e);fmpz_poly_set_fmpz(out,fmpq_numref(a.constant.re()));
            for(size_t i=0;i<a.terms.size();++i){Poly t;if(!convert(t.p,a.terms[i]))return false;fmpz_poly_scalar_mul_fmpz(t.p,t.p,fmpq_numref(a.coeffs[i].re()));fmpz_poly_add(out,out,t.p);}break;}
        case Kind::Mul:{auto& a=as<MulNode>(e);fmpz_poly_set_fmpz(out,fmpq_numref(a.coeff.re()));
            for(auto& f:a.factors){Poly t;if(!convert(t.p,f))return false;fmpz_poly_mul(out,out,t.p);if(fmpz_poly_degree(out)>32)return false;}break;}
        case Kind::Pow:{auto& p=as<PowNode>(e);Poly t;if(!convert(t.p,p.base))return false;
            if(fmpz_poly_degree(t.p)*num_of(p.exp).get_si()>32)return false;fmpz_poly_pow(out,t.p,num_of(p.exp).get_si());break;}
        default:return false;
    }
    return fmpz_poly_degree(out)<=32;
}
inline Expr expression(const fmpz_poly_t p,const Expr& x) {
    std::vector<Expr> terms;
    for(slong i=0;i<fmpz_poly_length(p);++i) {
        auto c=fmpz_poly_get_coeff_ptr(p,i);if(fmpz_is_zero(c))continue;
        Expr v=number(x.ctx(),Num(c));if(i)v=mul(v,pow_si(x,i));terms.push_back(std::move(v));
    }
    return add(x.ctx(),terms);
}
inline nb::object solve(nb::handle left,nb::handle right) {
    InterruptScope interrupt;
    using namespace rational_matrices;
    Shape a,b;
    if(!shape(left,a,false)||a.m!=a.n||a.n>16||!shape(right,b,true)||b.m!=a.m||b.n>16)return nb::none();
    Context* ctx=nullptr;ExprSet symbols;size_t budget=8192;
    auto entries=[&](nb::handle h,Shape s,std::vector<Expr>& out){
        nb::sequence rows=nb::borrow<nb::sequence>(h);
        for(slong i=0;i<s.m;++i)for(slong j=0;j<s.n;++j){
            nb::object v=s.vector?nb::borrow<nb::object>(rows[i]):nb::borrow<nb::object>(nb::borrow<nb::sequence>(rows[i])[j]);
            auto e=scalar_of(v,Context::default_context());if(!e||e->ctx()->settings().characteristic||!admit(*e,symbols,budget))return false;
            if(!is_zero(*e)){if(ctx&&ctx!=e->ctx())return false;ctx=e->ctx();}out.push_back(*e);
        }return true;
    };
    std::vector<Expr> av,bv;
    if(!entries(left,a,av)||!entries(right,b,bv)||symbols.size()!=1)return nb::none();
    Mat A(a.m,a.n),B(b.m,b.n),X(a.n,b.n);Poly denominator;
    std::vector<Expr> values;Expr determinant;
    {check_deadline();
     for(slong i=0;i<a.m;++i)for(slong j=0;j<a.n;++j)if(!convert(fmpz_poly_mat_entry(A.p,i,j),av[i*a.n+j]))return nb::none();
     for(slong i=0;i<b.m;++i)for(slong j=0;j<b.n;++j)if(!convert(fmpz_poly_mat_entry(B.p,i,j),bv[i*b.n+j]))return nb::none();
     if(!fmpz_poly_mat_solve_fflu(X.p,denominator.p,A.p,B.p))return nb::none();
     const Expr& x=*symbols.begin();determinant=expression(denominator.p,x);
     for(slong i=0;i<a.n;++i)for(slong j=0;j<b.n;++j){
         auto numerator=fmpz_poly_mat_entry(X.p,i,j);Poly gcd,num,den;
         fmpz_poly_gcd(gcd.p,numerator,denominator.p);
         fmpz_poly_divexact(num.p,numerator,gcd.p);fmpz_poly_divexact(den.p,denominator.p,gcd.p);
         if(fmpz_sgn(fmpz_poly_lead(den.p))<0){fmpz_poly_neg(num.p,num.p);fmpz_poly_neg(den.p,den.p);}
         values.push_back(div(expression(num.p,x),expression(den.p,x)));
     }check_deadline();}
    nb::list out;
    for(slong i=0;i<a.n;++i){if(b.vector)out.append(values[i]);else{nb::list row;for(slong j=0;j<b.n;++j)row.append(values[i*b.n+j]);out.append(row);}}
    nb::dict result;result["value"]=out;result["determinant"]=determinant;result["rank"]=a.n;
    result["unconstrained_polynomial"]=as<SymbolNode>(*symbols.begin()).assumptions==0 && fmpz_poly_degree(denominator.p)>0;
    return result;
}
} // namespace polynomial_matrices
