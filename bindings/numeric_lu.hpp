// Prepared MP Radau assembly, LU and checked solves. Approximate, not certified.
#pragma once
#include "numeric_dyadic.hpp"
#include <flint/gr_mat.h>
#include <memory>

#if defined(NFLOAT_H) && PY_VERSION_HEX >= 0x030D0000
namespace wolfsymb::numeric_lu {
namespace nb=nanobind;
inline void check(int status) {
    if (status!=GR_SUCCESS) throw std::invalid_argument("native MP LU arithmetic unavailable");
}
struct Context {
    gr_ctx_t value;
    Context(int bits) {check(nfloat_ctx_init(value,bits+96,0));}
    ~Context() {gr_ctx_clear(value);}
    Context(const Context&)=delete;
};
struct Matrix {
    gr_mat_t value;gr_ctx_struct* ctx;
    Matrix(size_t rows,size_t cols,gr_ctx_struct* c):ctx(c) {gr_mat_init(value,rows,cols,ctx);}
    ~Matrix() {gr_mat_clear(value,ctx);}
    Matrix(const Matrix&)=delete;
};
inline nb::list list(nb::handle value,size_t size) {
    if (!nb::isinstance<nb::list>(value) || nb::len(value)!=size)
        throw std::invalid_argument("native Radau matrix layout");
    return nb::borrow<nb::list>(value);
}
class Factor {
    std::unique_ptr<Context> context;
    std::unique_ptr<Matrix> original,lu;
    std::vector<slong> piv;
    std::vector<ulong> norm;
    size_t n,stride;
    int bits;
    nb::tuple metrics;
    void initialize(size_t dimension,int precision) {
        n=dimension;bits=precision;
        if (!n || n>256 || bits<54 || bits>4000) throw std::invalid_argument("native MP LU bounds");
        context=std::make_unique<Context>(bits);auto& ctx=context->value;
        stride=NFLOAT_CTX_DATA_NLIMBS(ctx);
        // Five simultaneous dense matrices for preparation; retain original + LU.
        if (n*n>64*1024*1024/sizeof(ulong)/stride/5)
            throw std::invalid_argument("native MP LU storage limit");
        original=std::make_unique<Matrix>(n,n,ctx);lu=std::make_unique<Matrix>(n,n,ctx);
        piv.resize(n);norm.resize(stride);_nfloat_vec_init(norm.data(),1,ctx);
    }
    void prepare() {
        auto& ctx=context->value;slong rank;
        check_deadline();check(nfloat_mat_lu(&rank,piv.data(),lu->value,original->value,1,ctx));
        if (rank!=slong(n)) throw std::invalid_argument("singular native MP LU");
        Matrix identity(n,n,ctx),inverse(n,n,ctx),product(n,n,ctx);
        check_deadline();check(gr_mat_one(identity.value,ctx));
        check(gr_mat_nonsingular_solve_lu_precomp(inverse.value,piv.data(),lu->value,identity.value,ctx));
        check_deadline();check(nfloat_mat_mul(product.value,original->value,inverse.value,ctx));
        check(gr_mat_sub(product.value,identity.value,product.value,ctx));
        std::vector<ulong> scratch(4*stride);_nfloat_vec_init(scratch.data(),4,ctx);
        auto invnorm=scratch.data();auto condition=invnorm+stride;
        auto residual=condition+stride;auto bound=residual+stride;
        check(gr_mat_norm_inf(norm.data(),original->value,ctx));check(gr_mat_norm_inf(invnorm,inverse.value,ctx));
        check(nfloat_mul(condition,norm.data(),invnorm,ctx));check(gr_mat_norm_inf(residual,product.value,ctx));
        // Leave at least 32 extra bits after the estimated conditioning loss.
        check(nfloat_one(bound,ctx));
        check(nfloat_mul_2exp_si(bound,bound,slong((stride-NFLOAT_HEADER_LIMBS)*FLINT_BITS)-bits-32,ctx));
        if (_nfloat_cmp(condition,bound,ctx)>0) throw std::invalid_argument("native MP LU conditioning limit");
        check(nfloat_one(bound,ctx));check(nfloat_mul_2exp_si(bound,bound,-bits,ctx));
        if (_nfloat_cmp(residual,bound,ctx)>0) throw std::invalid_argument("native MP LU inverse residual failed");
        dyadic::Arf point;check(nfloat_get_arf(point.value,condition,ctx));auto c=dyadic::get(point.value);
        check(nfloat_get_arf(point.value,residual,ctx));metrics=nb::make_tuple(c,dyadic::get(point.value));
        check_deadline();
    }
public:
    Factor(const nb::list& rows,int precision) {
        InterruptScope scope;initialize(rows.size(),precision);auto& ctx=context->value;dyadic::Arf point;
        for (size_t i=0;i<n;++i) {
            check_deadline();auto row=list(rows[i],n);
            for (size_t j=0;j<n;++j) {
                dyadic::set(point.value,row[j]);check(nfloat_set_arf(gr_mat_entry_ptr(original->value,i,j,ctx),point.value,ctx));
            }
        }
        prepare();
    }
    Factor(const nb::list& A,nb::handle J,nb::handle h,bool diagonal,bool dependent,int precision) {
        InterruptScope scope;size_t s=A.size();
        if (s<3 || s>41) throw std::invalid_argument("native Radau stage count");
        size_t dimension=1;
        nb::list stages;
        if (dependent) stages=list(J,s);
        if (!diagonal) {
            nb::handle first=dependent ? stages[0] : J;
            if (!nb::isinstance<nb::list>(first)) throw std::invalid_argument("native Radau Jacobian layout");
            dimension=nb::len(first);
            if (!dimension || dimension>256/s) throw std::invalid_argument("native Radau block bound");
        }
        initialize(s*dimension,precision);auto& ctx=context->value;
        // Exact arf operations rounded at the original context precision reproduce
        // the Python matrix's h*A, then *J, then identity-minus evaluation order.
        std::vector<std::unique_ptr<dyadic::Arf>> jac;
        for (size_t q=0;q<(dependent?s:1);++q) {
            nb::handle block=dependent?stages[q]:J;
            nb::list rows;
            if (!diagonal) rows=list(block,dimension);
            for (size_t k=0;k<dimension;++k) {
                nb::list row;if (!diagonal) row=list(rows[k],dimension);
                for (size_t l=0;l<dimension;++l) {
                    auto value=std::make_unique<dyadic::Arf>();dyadic::set(value->value,diagonal?block:row[l]);
                    jac.push_back(std::move(value));
                }
            }
        }
        dyadic::Arf step,a,ha,product,identity;
        dyadic::set(step.value,h);
        for (size_t i=0;i<s;++i) {
            check_deadline();auto row=list(A[i],s);
            for (size_t j=0;j<s;++j) {
                dyadic::set(a.value,row[j]);arf_mul(ha.value,step.value,a.value,bits,ARF_RND_NEAR);
                for (size_t k=0;k<dimension;++k) for (size_t l=0;l<dimension;++l) {
                    auto& value=jac[((dependent?j:0)*dimension+k)*dimension+l];
                    arf_mul(product.value,ha.value,value->value,bits,ARF_RND_NEAR);
                    if (i==j && k==l) arf_one(identity.value);else arf_zero(identity.value);
                    arf_sub(product.value,identity.value,product.value,bits,ARF_RND_NEAR);
                    check(nfloat_set_arf(gr_mat_entry_ptr(original->value,i*dimension+k,j*dimension+l,ctx),product.value,ctx));
                }
            }
        }
        prepare();
    }
    nb::tuple diagnostics() const {return metrics;}
    nb::tuple solve_checked(const nb::list& values) {
        InterruptScope scope;
        if (values.size()!=n) throw std::invalid_argument("native MP LU right-hand side length");
        auto& ctx=context->value;Matrix b(n,1,ctx),x(n,1,ctx);dyadic::Arf point;
        for (size_t i=0;i<n;++i) {
            if (!(i%64)) check_deadline();
            dyadic::set(point.value,values[i]);check(nfloat_set_arf(gr_mat_entry_ptr(b.value,i,0,ctx),point.value,ctx));
        }
        check(gr_mat_nonsingular_solve_lu_precomp(x.value,piv.data(),lu->value,b.value,ctx));
        check_deadline();nb::list out;
        for (size_t i=0;i<n;++i) {
            auto entry=gr_mat_entry_ptr(x.value,i,0,ctx);
            check(nfloat_get_arf(point.value,entry,ctx));arf_set_round(point.value,point.value,bits,ARF_RND_NEAR);
            check(nfloat_set_arf(entry,point.value,ctx));out.append(dyadic::get(point.value));
        }
        // Audit the actual rounded correction against the represented input matrix.
        std::vector<ulong> scratch(7*stride);_nfloat_vec_init(scratch.data(),7,ctx);
        auto residual=scratch.data();auto temp=residual+stride;auto ratio=temp+stride;
        auto denominator=ratio+stride;auto bnorm=denominator+stride;auto xnorm=bnorm+stride;auto bound=xnorm+stride;
        for (size_t i=0;i<n;++i) {
            if (!(i%16)) check_deadline();
            check(_nfloat_vec_dot(temp,gr_mat_entry_srcptr(b.value,i,0,ctx),1,
                gr_mat_entry_srcptr(original->value,i,0,ctx),gr_mat_entry_srcptr(x.value,0,0,ctx),n,ctx));
            check(nfloat_abs(temp,temp,ctx));if (_nfloat_cmp(temp,residual,ctx)>0) check(nfloat_set(residual,temp,ctx));
        }
        check(gr_mat_norm_inf(bnorm,b.value,ctx));check(gr_mat_norm_inf(xnorm,x.value,ctx));
        check(nfloat_mul(denominator,norm.data(),xnorm,ctx));check(nfloat_add(denominator,denominator,bnorm,ctx));
        check(nfloat_one(bound,ctx));check(nfloat_add(denominator,denominator,bound,ctx));check(nfloat_div(ratio,residual,denominator,ctx));
        check(nfloat_set_ui(bound,1000*n,ctx));check(nfloat_mul_2exp_si(bound,bound,1-bits,ctx));
        if (_nfloat_cmp(ratio,bound,ctx)>0) throw std::invalid_argument("native MP LU correction residual failed");
        check(nfloat_get_arf(point.value,ratio,ctx));check_deadline();return nb::make_tuple(out,dyadic::get(point.value));
    }
    nb::list matrix() {
        // Explicit validation/debug export; normal solves never materialize this in Python.
        InterruptScope scope;auto& ctx=context->value;dyadic::Arf value;nb::list out;
        for (size_t i=0;i<n;++i) {check_deadline();nb::list row;
            for (size_t j=0;j<n;++j) {check(nfloat_get_arf(value.value,gr_mat_entry_srcptr(original->value,i,j,ctx),ctx));row.append(dyadic::get(value.value));}
            out.append(row);
        }
        return out;
    }
};
inline void bind(nb::module_& m) {
    if constexpr (std::endian::native==std::endian::little && sizeof(ulong)==8)
        nb::class_<Factor>(m,"NFloatLUFactor").def(nb::init<const nb::list&,int>())
            .def_static("radau",[](const nb::list& A,nb::handle J,nb::handle h,bool diagonal,bool dependent,int bits) {
                return new Factor(A,J,h,diagonal,dependent,bits);
            },nb::rv_policy::take_ownership)
            .def("solve_checked",&Factor::solve_checked).def("diagnostics",&Factor::diagnostics).def("matrix",&Factor::matrix);
}
}
#endif
