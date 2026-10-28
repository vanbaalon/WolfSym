// Guarded collocation construction from represented Radau nodes.
#pragma once
#if PY_VERSION_HEX >= 0x030D0000
namespace wolfsymb::numeric_radau {
inline nb::tuple tableau(const nb::list& input,int bits) {
    InterruptScope scope;check_deadline();size_t s=Plan::checked(input.size(),bits);
    if(bits<=int(4*s+32)) throw std::invalid_argument("native Radau tableau precision margin");
    int work=bits+int(4*s)+64;
    Values nodes(s),poly(s+1),q(s),basis(s*(s+1)),a(s*s),terms(s),powers(s);
    dyadic::Arf temp,den,value,total,target,error,bound,maximum,one;
    arf_one(one.value);
    for(size_t i=0;i<s;++i) {
        point(nodes[i],input[i]);
        if(arf_sgn(nodes[i])<=0 || arf_cmp(nodes[i],one.value)>0 || (i&&arf_cmp(nodes[i-1],nodes[i])>=0))
            throw std::invalid_argument("native Radau nodes must be ordered in (0,1]");
    }
    if(!arf_equal(nodes[s-1],one.value)) throw std::invalid_argument("native Radau right endpoint");
    // One nodal polynomial, then synthetic division: O(s^2) basis arithmetic.
    arf_one(poly[0]);
    for(size_t j=0;j<s;++j) {
        check_deadline();arf_set(poly[j+1],poly[j]);
        for(size_t k=j;k>0;--k) {
            arf_mul(temp.value,nodes[j],poly[k],work,rnd);
            arf_sub(poly[k],poly[k-1],temp.value,work,rnd);
        }
        arf_mul(poly[0],poly[0],nodes[j],work,rnd);arf_neg(poly[0],poly[0]);
    }
    for(size_t j=0;j<s;++j) {
        check_deadline();arf_set(q[s-1],poly[s]);
        for(int k=int(s)-2;k>=0;--k) {
            arf_mul(temp.value,nodes[j],q[k+1],work,rnd);arf_add(q[k],poly[k+1],temp.value,work,rnd);
        }
        arf_one(den.value);
        for(size_t k=0;k<s;++k) if(k!=j) {
            arf_sub(temp.value,nodes[j],nodes[k],work,rnd);arf_mul(den.value,den.value,temp.value,work,rnd);
        }
        if(arf_is_zero(den.value)) throw std::invalid_argument("native Radau singular nodal basis");
        for(size_t k=0;k<s;++k) {
            arf_div(temp.value,q[k],den.value,work,rnd);arf_div_ui(temp.value,temp.value,k+1,work,rnd);
            arf_set_round(basis[j*(s+1)+k+1],temp.value,bits,rnd);
        }
        // Evaluate the represented exported basis, with guarded Horner arithmetic.
        for(size_t i=0;i<s;++i) {
            arf_zero(value.value);
            for(int k=int(s);k>=0;--k) {
                arf_mul(value.value,value.value,nodes[i],work,rnd);
                arf_add(value.value,value.value,basis[j*(s+1)+k],work,rnd);
            }
            arf_set_round(a[i*s+j],value.value,bits,rnd);
        }
    }
    // Check every collocation moment plus Radau quadrature moments, against
    // represented nodes. This is a numerical sanity gate, not a certificate.
    arf_one(bound.value);for(size_t j=0;j<s;++j) arf_mul_ui(bound.value,bound.value,10,work,rnd);
    arf_mul_2exp_si(bound.value,bound.value,8-bits);
    for(size_t j=0;j<s;++j) arf_one(powers[j]);
    for(size_t degree=0;degree<2*s-1;++degree) {
        check_deadline();
        for(size_t i=(degree<s?0:s-1);i<s;++i) {
            for(size_t j=0;j<s;++j) arf_mul(terms[j],a[i*s+j],powers[j],work,rnd);
            arf_sum(total.value,terms.data.data(),s,work,rnd);
            if(degree<s) arf_mul(target.value,powers[i],nodes[i],work,rnd);
            else arf_one(target.value);
            arf_div_ui(target.value,target.value,degree+1,work,rnd);
            arf_sub(error.value,total.value,target.value,work,rnd);arf_abs(error.value,error.value);
            if(arf_cmp(error.value,maximum.value)>0) arf_set(maximum.value,error.value);
            if(arf_cmp(error.value,bound.value)>0) throw std::invalid_argument("native Radau tableau moment check failed");
        }
        for(size_t j=0;j<s;++j) arf_mul(powers[j],powers[j],nodes[j],work,rnd);
    }
    return nb::make_tuple(export_rows(a,s,s),export_rows(basis,s,s+1));
}
}
#endif
