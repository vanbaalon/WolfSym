// Exact transfer of mpmath dyadic points, followed by native nfloat residuals.
#include <nanobind/nanobind.h>
#include <nanobind/stl/vector.h>
#include <nanobind/stl/string.h>
#include <flint/arf.h>
#include <flint/gr.h>
#include "core/deadline.hpp"
#include <vector>
#include <array>
#include <bit>
#include <string>
#include <cmath>
#include <stdexcept>
#if __has_include(<flint/nfloat.h>)
#include <flint/nfloat.h>
#include "numeric_lu.hpp"
#include "numeric_radau.hpp"
#include "numeric_radau_tableau.hpp"
#include "numeric_ode_program.hpp"
namespace nb=nanobind;
namespace {
class ResidualMatrix {
    gr_ctx_t ctx;
    size_t n,stride;
    int digits;
    std::vector<ulong> matrix,rhs;
    std::vector<std::vector<double>> machine;
    std::vector<std::string> norm_strings;
    static void check(int s) {if(s!=GR_SUCCESS)throw std::domain_error("nfloat residual arithmetic failed");}
    // No decimal rounding: sign * integer_mantissa * 2^exponent is transferred exactly.
    double set_point(void* out,nb::handle value) {
        if(!nb::hasattr(value,"_mpf_")) throw std::invalid_argument("native residual requires real mpmath points");
        nb::object parts=value.attr("_mpf_");
        if(!nb::isinstance<nb::tuple>(parts))throw std::invalid_argument("invalid mpmath point representation");
        auto tuple=nb::borrow<nb::tuple>(parts);
        if(tuple.size()!=4 || nb::cast<long>(tuple[3])<0) throw std::invalid_argument("nonfinite mpmath point");
        bool negative=nb::cast<int>(tuple[0])!=0;long exponent=nb::cast<long>(tuple[2]);
#if PY_VERSION_HEX >= 0x030D0000
        if constexpr (std::endian::native==std::endian::little) {
            std::array<ulong,NFLOAT_MAX_LIMBS> limbs{};
            auto bytes=PyLong_AsNativeBytes(tuple[1].ptr(),limbs.data(),sizeof(limbs),
                Py_ASNATIVEBYTES_LITTLE_ENDIAN|Py_ASNATIVEBYTES_UNSIGNED_BUFFER|Py_ASNATIVEBYTES_REJECT_NEGATIVE);
            if(bytes<0)throw nb::python_error();
            if(size_t(bytes)<=sizeof(limbs)) {
                size_t length=(bytes+sizeof(ulong)-1)/sizeof(ulong);
                while(length && limbs[length-1]==0)--length;
                arf_t a;arf_init(a);
                if(length)arf_set_mpn(a,limbs.data(),length,negative);else arf_zero(a);
                arf_mul_2exp_si(a,a,exponent);
                double d=arf_get_d(a,ARF_RND_NEAR);int status=nfloat_set_arf(out,a,ctx);
                arf_clear(a);check(status);return d;
            }
        }
#endif
        fmpz_t mantissa;arf_t a;fmpz_init(mantissa);arf_init(a);
        // str(integer) is exact; unlike mpf decimal formatting it does not round.
        nb::str integer_text{nb::handle(tuple[1])};
        const char* s=PyUnicode_AsUTF8(integer_text.ptr());
        if(!s) throw nb::python_error();
        if(fmpz_set_str(mantissa,s,10)!=0) {fmpz_clear(mantissa);arf_clear(a);throw std::invalid_argument("invalid mantissa");}
        arf_set_fmpz(a,mantissa);if(negative) arf_neg(a,a);arf_mul_2exp_si(a,a,exponent);
        double d=arf_get_d(a,ARF_RND_NEAR);int status=nfloat_set_arf(out,a,ctx);
        fmpz_clear(mantissa);arf_clear(a);check(status);return d;
    }
    std::string text(const void* value) {
        arf_t a;arf_init(a);check(nfloat_get_arf(a,value,ctx));char* s=arf_get_str(a,digits);
        std::string out(s);flint_free(s);arf_clear(a);return out;
    }
public:
    ResidualMatrix(const nb::list& rows,const nb::list& b,int bits):n(rows.size()) {
        wolfsymb::InterruptScope scope;
        if(!n || b.size()!=n || bits<2 || bits>4096)throw std::invalid_argument("invalid residual matrix shape or precision");
        check(nfloat_ctx_init(ctx,bits,0));stride=NFLOAT_CTX_DATA_NLIMBS(ctx);digits=int(std::ceil(bits*std::log10(2.0)))+5;
        try {
            if(n>matrix.max_size()/n/stride)throw std::invalid_argument("residual matrix is too large");
            matrix.resize(n*n*stride);rhs.resize(n*stride);machine.resize(n);
            _nfloat_vec_init(matrix.data(),n*n,ctx);_nfloat_vec_init(rhs.data(),n,ctx);
            std::vector<ulong> scratch(4*stride);_nfloat_vec_init(scratch.data(),4,ctx);
            void* sum=scratch.data();void* av=scratch.data()+stride;void* anorm=scratch.data()+2*stride;void* bnorm=scratch.data()+3*stride;
            for(size_t i=0;i<n;++i) {
                wolfsymb::check_deadline();
                if(!nb::isinstance<nb::list>(rows[i]))throw std::invalid_argument("residual matrix requires list rows");
                auto row=nb::borrow<nb::list>(rows[i]);
                if(row.size()!=n)throw std::invalid_argument("residual matrix must be square");
                machine[i].reserve(n);nfloat_zero(sum,ctx);
                for(size_t k=0;k<n;++k) {
                    void* entry=matrix.data()+(i*n+k)*stride;
                    machine[i].push_back(set_point(entry,row[k]));
                    check(nfloat_abs(av,entry,ctx));check(nfloat_add(sum,sum,av,ctx));
                }
                if(_nfloat_cmp(sum,anorm,ctx)>0)check(nfloat_set(anorm,sum,ctx));
                set_point(rhs.data()+i*stride,b[i]);check(nfloat_abs(av,rhs.data()+i*stride,ctx));
                if(_nfloat_cmp(av,bnorm,ctx)>0)check(nfloat_set(bnorm,av,ctx));
            }
            norm_strings={text(anorm),text(bnorm)};
        } catch(...) {gr_ctx_clear(ctx);throw;}
    }
    ~ResidualMatrix() {gr_ctx_clear(ctx);}
    ResidualMatrix(const ResidualMatrix&)=delete;
    const std::vector<std::vector<double>>& machine_matrix() const {return machine;}
    const std::vector<std::string>& norms() const {return norm_strings;}
    std::vector<std::string> residual(const nb::list& values) {
        wolfsymb::InterruptScope scope;
        if(values.size()!=n)throw std::invalid_argument("wrong residual vector dimension");
        std::vector<ulong> scratch((n+1)*stride);_nfloat_vec_init(scratch.data(),n+1,ctx);
        void* r=scratch.data()+n*stride;
        for(size_t i=0;i<n;++i)set_point(scratch.data()+i*stride,values[i]);
        std::vector<std::string> out;out.reserve(n);
        for(size_t i=0;i<n;++i) {
            wolfsymb::check_deadline();
            check(_nfloat_vec_dot(r,rhs.data()+i*stride,1,matrix.data()+i*n*stride,scratch.data(),n,ctx));
            out.push_back(text(r));
        }
        return out;
    }
};
}
#endif
void bind_numeric_linear(nanobind::module_& m) {
#ifdef NFLOAT_H
#if PY_VERSION_HEX >= 0x030D0000
    wolfsymb::numeric_lu::bind(m);
    wolfsymb::numeric_radau::bind(m);
    wolfsymb::numeric_ode::bind(m);
    if constexpr(std::endian::native==std::endian::little && sizeof(ulong)==8)
        m.def("radau_tableau",&wolfsymb::numeric_radau::tableau);
#endif
    nanobind::class_<ResidualMatrix>(m,"NFloatResidualMatrix")
      .def(nanobind::init<const nanobind::list&,const nanobind::list&,int>())
      .def("machine_matrix",&ResidualMatrix::machine_matrix)
      .def("norms",&ResidualMatrix::norms)
      .def("residual",&ResidualMatrix::residual);
#endif
}
