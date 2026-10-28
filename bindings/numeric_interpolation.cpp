// Prepared piecewise polynomials. Approximate point arithmetic, never an enclosure.
// nfloat keeps every coefficient in one contiguous fixed-precision allocation.
#include <nanobind/nanobind.h>
#include <nanobind/stl/vector.h>
#include <nanobind/stl/string.h>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>
#include <flint/arf.h>
#include <flint/gr.h>
#include "core/deadline.hpp"
#include "numeric_dyadic.hpp"
#if __has_include(<flint/nfloat.h>)
#include <flint/nfloat.h>
#endif

#include "numeric_taylor.hpp"

namespace nb = nanobind;
namespace {
struct DoubleInterpolant {
    std::vector<double> knots, coefficients;
    size_t width, degree;
    bool extrapolate;
    DoubleInterpolant(std::vector<double> x, std::vector<double> c, size_t w, size_t d, bool ext)
        : knots(std::move(x)), coefficients(std::move(c)), width(w), degree(d), extrapolate(ext) {
        if (knots.size()<2 || degree>3 || width==0 || width>coefficients.size() || coefficients.size()!=(knots.size()-1)*width*(degree+1))
            throw std::invalid_argument("invalid interpolation layout");
        for (size_t i=0;i<knots.size();++i)
            if (!std::isfinite(knots[i]) || (i && knots[i]<=knots[i-1]))
                throw std::invalid_argument("knots collapse at working precision");
        for (double v:coefficients) if (!std::isfinite(v)) throw std::invalid_argument("nonfinite coefficient");
    }
    std::vector<double> evaluate(const std::vector<double>& points) const {
        std::vector<double> out; out.reserve(points.size()*width);
        for (double x:points) {
            if (!std::isfinite(x)) throw std::invalid_argument("interpolation argument must be finite");
            if (!extrapolate && (x<knots.front() || x>knots.back())) throw std::out_of_range("interpolation point outside domain");
            auto upper=std::upper_bound(knots.begin(),knots.end(),x)-knots.begin();
            size_t i=std::min(size_t(upper ? upper-1 : 0),knots.size()-2);
            double t=x-knots[i];
            for (size_t k=0;k<width;++k) {
                auto c=&coefficients[(i*width+k)*(degree+1)]; double y=c[degree];
                for (size_t j=degree;j>0;--j) y=y*t+c[j-1];
                if (!std::isfinite(y)) throw std::overflow_error("nonfinite interpolation result");
                out.push_back(y);
            }
        }
        return out;
    }
};

#ifdef NFLOAT_H
class NFloatInterpolant {
    gr_ctx_t ctx;
    size_t stride, count, width, degree;
    int digits;
    bool extrapolate;
    std::vector<ulong> data;
    void* at(size_t i) { return data.data()+i*stride; }
    void check(int status) const {
        if (status!=GR_SUCCESS) throw std::invalid_argument("nfloat interpolation arithmetic failed");
    }
public:
    NFloatInterpolant(const std::vector<std::string>& x, const std::vector<std::string>& c,
                      size_t w, size_t d, int dg, bool ext)
        : count(x.size()), width(w), degree(d), digits(dg), extrapolate(ext) {
        if (count<2 || degree>512 || !width || width>c.size() || c.size()!=(count-1)*width*(degree+1) || digits<2 || digits>1200)
            throw std::invalid_argument("invalid nfloat interpolation layout or precision");
        check(nfloat_ctx_init(ctx,slong(std::ceil((digits+20)*std::log2(10.0))),0));
        stride=NFLOAT_CTX_DATA_NLIMBS(ctx);
        try {
            data.resize((x.size()+c.size())*stride);
            _nfloat_vec_init(data.data(),x.size()+c.size(),ctx);
            for (size_t i=0;i<x.size();++i) {
                check(nfloat_set_str(at(i),x[i].c_str(),ctx));
                if (i && _nfloat_cmp(at(i),at(i-1),ctx)<=0) throw std::invalid_argument("knots collapse at working precision");
            }
            for (size_t i=0;i<c.size();++i) check(nfloat_set_str(at(count+i),c[i].c_str(),ctx));
        } catch (...) { gr_ctx_clear(ctx); throw; }
    }
#if PY_VERSION_HEX >= 0x030D0000
    NFloatInterpolant(const nb::list& x, const nb::list& c,
                      size_t w, size_t d, int dg, bool ext)
        : count(x.size()), width(w), degree(d), digits(dg), extrapolate(ext) {
        wolfsymb::InterruptScope scope;
        if (count<2 || degree>512 || !width || width>c.size() ||
            count-1>c.size()/width/(degree+1) || c.size()!=(count-1)*width*(degree+1) || digits<2 || digits>1200)
            throw std::invalid_argument("invalid dyadic interpolation layout or precision");
        check(nfloat_ctx_init(ctx,slong(std::ceil((digits+20)*std::log2(10.0))),0));
        stride=NFLOAT_CTX_DATA_NLIMBS(ctx);
        try {
            constexpr size_t limit=64*1024*1024;
            if (count>limit/sizeof(ulong)/stride || c.size()>limit/sizeof(ulong)/stride-count)
                throw std::invalid_argument("dyadic interpolation storage limit");
            data.resize((count+c.size())*stride);
            _nfloat_vec_init(data.data(),count+c.size(),ctx);
            wolfsymb::dyadic::Arf point;
            for (size_t i=0;i<count+c.size();++i) {
                if (!(i%64)) wolfsymb::check_deadline();
                wolfsymb::dyadic::set(point.value,i<count ? x[i] : c[i-count]);
                check(nfloat_set_arf(at(i),point.value,ctx));
                if (i && i<count && _nfloat_cmp(at(i),at(i-1),ctx)<=0)
                    throw std::invalid_argument("knots collapse at working precision");
            }
        } catch (...) { gr_ctx_clear(ctx); throw; }
    }
    nb::list evaluate_mpf(const nb::list& points) {
        wolfsymb::InterruptScope scope;
        if (points.size()>100000/width) throw std::invalid_argument("dyadic output entry limit");
        std::vector<ulong> scratch(3*stride);
        _nfloat_vec_init(scratch.data(),3,ctx);
        void* x=scratch.data();void* t=scratch.data()+stride;void* y=scratch.data()+2*stride;
        nb::list out;wolfsymb::dyadic::Arf point;
        for (nb::handle value:points) {
            wolfsymb::check_deadline();
            wolfsymb::dyadic::set(point.value,value);
            check(nfloat_set_arf(x,point.value,ctx));
            if (!extrapolate && (_nfloat_cmp(x,at(0),ctx)<0 || _nfloat_cmp(x,at(count-1),ctx)>0))
                throw std::out_of_range("interpolation point outside domain");
            size_t lo=0,hi=count;
            while (lo<hi) { size_t mid=(lo+hi)/2;if (_nfloat_cmp(at(mid),x,ctx)<=0) lo=mid+1;else hi=mid; }
            size_t i=std::min(lo ? lo-1 : 0,count-2);
            check(nfloat_sub(t,x,at(i),ctx));
            for (size_t k=0;k<width;++k) {
                if (!(k%64)) wolfsymb::check_deadline();
                size_t base=count+(i*width+k)*(degree+1);
                check(nfloat_set(y,at(base+degree),ctx));
                for (size_t j=degree;j>0;--j) {
                    check(nfloat_mul(y,y,t,ctx));check(nfloat_add(y,y,at(base+j-1),ctx));
                }
                check(nfloat_get_arf(point.value,y,ctx));
                out.append(wolfsymb::dyadic::get(point.value));
            }
        }
        return out;
    }
#endif
    ~NFloatInterpolant() { gr_ctx_clear(ctx); }
    NFloatInterpolant(const NFloatInterpolant&)=delete;
    std::vector<std::string> evaluate(const std::vector<std::string>& points) {
        std::vector<std::string> out; out.reserve(points.size()*width);
        // Per-call scratch, so the prepared coefficient table stays immutable.
        std::vector<ulong> scratch(3*stride);
        _nfloat_vec_init(scratch.data(),3,ctx);
        void* x=scratch.data(); void* t=scratch.data()+stride; void* y=scratch.data()+2*stride;
        arf_t a; arf_init(a);
        try {
            for (const auto& point:points) {
                check(nfloat_set_str(x,point.c_str(),ctx));
                if (!extrapolate && (_nfloat_cmp(x,at(0),ctx)<0 || _nfloat_cmp(x,at(count-1),ctx)>0))
                    throw std::out_of_range("interpolation point outside domain");
                size_t lo=0,hi=count;
                while(lo<hi) { size_t mid=(lo+hi)/2; if (_nfloat_cmp(at(mid),x,ctx)<=0) lo=mid+1; else hi=mid; }
                size_t i=std::min(lo ? lo-1 : 0,count-2);
                check(nfloat_sub(t,x,at(i),ctx));
                for(size_t k=0;k<width;++k) {
                    size_t base=count+(i*width+k)*(degree+1);
                    check(nfloat_set(y,at(base+degree),ctx));
                    for(size_t j=degree;j>0;--j) {
                        check(nfloat_mul(y,y,t,ctx)); check(nfloat_add(y,y,at(base+j-1),ctx));
                    }
                    check(nfloat_get_arf(a,y,ctx));
                    char* s=arf_get_str(a,digits); out.emplace_back(s); flint_free(s);
                }
            }
        } catch (...) { arf_clear(a); throw; }
        arf_clear(a); return out;
    }
};
#endif
}

void bind_numeric_interpolation(nb::module_& m) {
    m.attr("DENSE_POLYNOMIAL_MAX_DEGREE") = 512;
#if defined(NFLOAT_H) && PY_VERSION_HEX >= 0x030D0000
    wolfsymb::taylor::bind(m);
#endif
    nb::class_<DoubleInterpolant>(m,"DoubleInterpolant")
        .def(nb::init<std::vector<double>,std::vector<double>,size_t,size_t,bool>())
        .def("evaluate",&DoubleInterpolant::evaluate);
#ifdef NFLOAT_H
    auto native=nb::class_<NFloatInterpolant>(m,"NFloatInterpolant")
        .def(nb::init<const std::vector<std::string>&,const std::vector<std::string>&,size_t,size_t,int,bool>())
        .def("evaluate",&NFloatInterpolant::evaluate);
#if PY_VERSION_HEX >= 0x030D0000
    if constexpr (std::endian::native==std::endian::little && sizeof(ulong)==8) {
        native.def_static("from_mpf",[](const nb::list& x,const nb::list& c,size_t w,size_t d,int dg,bool ext) {
            return new NFloatInterpolant(x,c,w,d,dg,ext);
        },nb::rv_policy::take_ownership).def("evaluate_mpf",&NFloatInterpolant::evaluate_mpf);
    }
#endif
#endif
}
