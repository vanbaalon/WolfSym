// FLINT/Arb simple-spectrum validation and matrix exponential. No eigenvector
// certification is inferred from the approximate QR routine alone.
#include <nanobind/nanobind.h>
#include <nanobind/stl/vector.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/string.h>
#include <flint/acb_mat.h>
#include "expr/expr.hpp"
#include "numeric/eval.hpp"
#include "core/deadline.hpp"
namespace nb=nanobind;
using namespace wolfsymb;
namespace {
using Row=std::vector<Expr>;
using BallTuple=std::tuple<std::string,std::string,double,double,double,bool,std::string>;
struct Matrix {
    acb_mat_t v;
    explicit Matrix(slong n) {acb_mat_init(v,n,n);}
    ~Matrix() {acb_mat_clear(v);}
};
struct Vector {
    acb_ptr v; slong n;
    explicit Vector(slong n):v(_acb_vec_init(n)),n(n) {}
    ~Vector() {_acb_vec_clear(v,n);}
};
BallTuple tuple_of(const acb_t z,long digits) {
    auto r=ball_result(z,digits);
    return {r.real,r.imag,r.real_d,r.imag_d,r.radius,r.certified,r.radius_exact};
}
slong validate(const std::vector<Row>& rows,long digits) {
    if(digits<2 || digits>1200 || rows.empty())throw UnsupportedDomainError("spectra: digits must be 2..1200 and matrix nonempty");
    for(const auto& r:rows)if(r.size()!=rows.size())throw UnsupportedDomainError("spectra: expected square matrix");
    return slong(rows.size());
}
void fill(Matrix& a,const std::vector<Row>& rows,slong prec) {
    for(slong i=0;i<slong(rows.size());++i) {
        check_deadline();
        for(slong j=0;j<slong(rows.size());++j)evaluate_acb_at(rows[i][j],acb_mat_entry(a.v,i,j),prec);
    }
    if(!acb_mat_is_finite(a.v))throw UnsupportedDomainError("spectra: matrix entries must be finite closed expressions");
}
}
void bind_numeric_spectra(nb::module_& m) {
    using Release=nb::call_guard<InterruptScope,nb::gil_scoped_release>;
    m.def("matrix_spectrum_arb",[](const std::vector<Row>& rows,long digits,long maxiter,bool certify) {
        slong n=validate(rows,digits),want=slong(std::ceil(digits*3.3219280948873623));
        if(maxiter<1)throw UnsupportedDomainError("spectra: positive iteration budget required");
        Matrix a(n),approx(n),vectors(n);Vector e0(n),e(n);
        for(slong prec=want+64;prec<=4*(want+64);prec*=2) {
            check_deadline();fill(a,rows,prec);
            if(!acb_mat_approx_eig_qr(e0.v,nullptr,approx.v,a.v,nullptr,maxiter,prec))continue;
            check_deadline();
            if(certify) {
                if(!acb_mat_eig_simple(e.v,nullptr,vectors.v,a.v,e0.v,approx.v,prec))continue;
            } else {
                _acb_vec_set(e.v,e0.v,n);acb_mat_set(vectors.v,approx.v);
            }
            bool ok=true;
            for(slong i=0;i<n;++i)ok=ok && ball_accurate(e.v+i,want);
            for(slong i=0;i<n;++i)for(slong j=0;j<n;++j)ok=ok && ball_accurate(acb_mat_entry(vectors.v,i,j),want);
            if(!ok)continue;
            std::vector<BallTuple> values;std::vector<std::vector<BallTuple>> right(n);
            for(slong j=0;j<n;++j)values.push_back(tuple_of(e.v+j,digits));
            for(slong i=0;i<n;++i)for(slong j=0;j<n;++j)right[i].push_back(tuple_of(acb_mat_entry(vectors.v,i,j),digits+10));
            if(!certify) {
                for(auto& x:values)std::get<5>(x)=false;
                for(auto& row:right)for(auto& x:row)std::get<5>(x)=false;
            }
            check_deadline();return std::make_tuple(values,right);
        }
        throw NumericalPrecisionError("Arb could not validate a simple eigensystem within the precision/iteration budget; repeated or defective spectra require a different backend");
    },nb::arg("rows"),nb::arg("digits"),nb::arg("maxiter"),nb::arg("certify")=true,Release());
    m.def("matrix_exp_arb",[](const std::vector<Row>& rows,long digits) {
        slong n=validate(rows,digits),want=slong(std::ceil(digits*3.3219280948873623));
        Matrix a(n),out(n);
        for(slong prec=want+64;prec<=8*(want+64);prec*=2) {
            check_deadline();fill(a,rows,prec);acb_mat_exp(out.v,a.v,prec);check_deadline();
            bool ok=true;
            for(slong i=0;i<n;++i)for(slong j=0;j<n;++j)ok=ok && ball_accurate(acb_mat_entry(out.v,i,j),want);
            if(!ok)continue;
            std::vector<std::vector<BallTuple>> result(n);
            for(slong i=0;i<n;++i)for(slong j=0;j<n;++j)result[i].push_back(tuple_of(acb_mat_entry(out.v,i,j),digits));
            return result;
        }
        throw NumericalPrecisionError("Arb matrix exponential did not reach requested precision");
    },nb::arg("rows"),nb::arg("digits"),Release());
}
