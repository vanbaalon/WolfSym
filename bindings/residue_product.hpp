// Fixed-prime exact multiplication on reusable residue planes. Each plane uses
// integer-exact binary64 GEMM; deterministic CRT reconstructs the full product.
// This is an original implementation of established residue arithmetic, inspired
// by compile-time-prime specialization and convert-once workspace strategies.
#pragma once
namespace rational_matrices {
using Wide = unsigned __int128;
constexpr ulong primes[] = {65521,65519,65497,65479,65449,65447,65437,65423};
inline unsigned ceil_log2(ulong n) { unsigned b=0;for(ulong v=n-1;v;v>>=1)++b;return b; }
inline unsigned integer_bits(const Packed& a) {
    if(a.bounded) {return a.maximum==0?0:unsigned(std::ilogb(a.maximum)+1);}
    unsigned bits=0;
    for(slong i=0;i<a.m;++i)for(slong j=0;j<a.n;++j){
        auto q=fmpq_mat_entry(a.q->q,i,j);
        if(!fmpz_is_one(fmpq_denref(q)))return 1000;
        bits=std::max(bits,unsigned(fmpz_bits(fmpq_numref(q))));
    }
    return bits;
}
template<ulong P> inline void plane(const Packed& a,std::vector<double>& out) {
    out.resize(a.m*a.n);
    for(slong i=0;i<a.m;++i){check_deadline();for(slong j=0;j<a.n;++j){
        // Only <=60-bit integers enter this path; no conversion through double
        // for large fmpz inputs. A compile-time modulus removes integer division.
        slong v=a.bounded?slong(a.integers[i*a.n+j]):fmpz_get_si(fmpq_numref(fmpq_mat_entry(a.q->q,i,j)));
        slong r=v%slong(P);out[i*a.n+j]=double(r<0?r+P:r);
    }}
}
inline void planes(const Packed& a) {
    std::call_once(a.residue_once,[&]{
        a.residues.resize(8);
        plane<65521>(a,a.residues[0]);plane<65519>(a,a.residues[1]);
        plane<65497>(a,a.residues[2]);plane<65479>(a,a.residues[3]);
        plane<65449>(a,a.residues[4]);plane<65447>(a,a.residues[5]);
        plane<65437>(a,a.residues[6]);plane<65423>(a,a.residues[7]);
    });
}
template<ulong P> inline void crt_step(std::vector<Wide>& x,const std::vector<double>& c,Wide modulus) {
    ulong inverse=n_invmod(ulong(modulus%P),P);
    for(size_t j=0;j<x.size();++j){
        ulong residue=ulong(c[j])%P;
        ulong difference=(residue+P-ulong(x[j]%P))%P;
        x[j]+=modulus*((difference*inverse)%P);
    }
}
inline bool residue_product(Packed& out,const Packed& a,const Packed& b) {
#ifndef WOLFSYMB_ACCELERATE
    return false;
#else
    if(std::min({a.m,a.n,b.n})<16)return false;
    unsigned ab=integer_bits(a),bb=integer_bits(b);
    unsigned bits=ab+bb+ceil_log2(a.n)+1;
    if(ab>60||bb>60||bits>120)return false;
    // The strict signed bound is 2^(bits-1). Stop only once M > 2^bits,
    // proving unique signed reconstruction even for catastrophic cancellation.
    Wide modulus=1,need=Wide(1)<<bits;size_t count=0;
    while(modulus<=need && count<8)modulus*=primes[count++];
    if(modulus<=need)return false;
    planes(a);planes(b);
    std::vector<Wide> values(a.m*b.n,0);std::vector<double> product;modulus=1;
    for(size_t p=0;p<count;++p){
        check_deadline();
        if(!exact_gemm(a.m,a.n,b.n,a.residues[p],b.residues[p],primes[p]-1,primes[p]-1,product))return false;
        switch(p){
            case 0:crt_step<65521>(values,product,modulus);break;
            case 1:crt_step<65519>(values,product,modulus);break;
            case 2:crt_step<65497>(values,product,modulus);break;
            case 3:crt_step<65479>(values,product,modulus);break;
            case 4:crt_step<65449>(values,product,modulus);break;
            case 5:crt_step<65447>(values,product,modulus);break;
            case 6:crt_step<65437>(values,product,modulus);break;
            case 7:crt_step<65423>(values,product,modulus);break;
        }modulus*=primes[p];
    }
    out.q=std::make_unique<Matrix>(out.m,out.n);
    for(slong i=0;i<out.m;++i){check_deadline();for(slong j=0;j<out.n;++j){
        Wide value=values[i*out.n+j];bool negative=value>modulus/2;
        if(negative)value=modulus-value;
        ulong limbs[]={ulong(value),ulong(value>>64)};
        auto q=fmpq_mat_entry(out.q->q,i,j);
        fmpz_set_ui_array(fmpq_numref(q),limbs,2);
        if(negative)fmpz_neg(fmpq_numref(q),fmpq_numref(q));
    }}
    out.backend="fixed_prime_crt_gemm";return true;
#endif
}
} // namespace rational_matrices
