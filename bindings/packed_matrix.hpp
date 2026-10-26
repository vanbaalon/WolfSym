// Exact resident dense storage. No result memoization: each product is computed.
#pragma once
#include <cmath>
#include <chrono>
#include <flint/ulong_extras.h>
#ifdef WOLFSYMB_ACCELERATE
#include <Accelerate/Accelerate.h>
#endif

namespace rational_matrices {
inline bool small_integers(const Matrix& a, std::vector<double>& values, double& maximum) {
    values.resize(a.q->r * a.q->c); maximum = 0;
    for (slong i=0;i<a.q->r;++i) for (slong j=0;j<a.q->c;++j) {
        auto q = fmpq_mat_entry(a.q,i,j);
        if (!fmpz_is_one(fmpq_denref(q)) || fmpz_bits(fmpq_numref(q)) > 52) { values.clear(); return false; }
        double v = fmpz_get_d(fmpq_numref(q));
        values[i*a.q->c+j] = v; maximum = std::max(maximum,std::abs(v));
    }
    return true;
}
// For integer operands, all products and all partial sums are integers. This
// conservative bound makes every multiply/add exact in binary64, irrespective
// of the conventional GEMM blocking/reduction order. No approximate rounding,
// tolerances, randomized verification or conversion of arbitrary rationals.
inline bool exact_gemm(slong m, slong k, slong n, const std::vector<double>& a,
                       const std::vector<double>& b, double am, double bm,
                       std::vector<double>& out) {
#ifdef WOLFSYMB_ACCELERATE
    if (static_cast<long double>(k)*am*bm > 0x1p52L) return false;
    out.resize(m*n);
    cblas_dgemm(CblasRowMajor,CblasNoTrans,CblasNoTrans,int(m),int(n),int(k),
                1.,a.data(),int(k),b.data(),int(n),0.,out.data(),int(n));
    return true;
#else
    return false;
#endif
}
inline void set_integers(Matrix& a, const std::vector<double>& data) {
    for (slong i=0;i<a.q->r;++i) for (slong j=0;j<a.q->c;++j)
        fmpq_set_si(fmpq_mat_entry(a.q,i,j),slong(data[i*a.q->c+j]),1);
}
inline const char* multiply(Matrix& out, const Matrix& a, const Matrix& b) {
    std::vector<double> av,bv,cv; double am,bm;
    if (small_integers(a,av,am) && small_integers(b,bv,bm) &&
        exact_gemm(a.q->r,a.q->c,b.q->c,av,bv,am,bm,cv)) {
        set_integers(out,cv); return "bounded_integer_gemm";
    }
    fmpq_mat_mul(out.q,a.q,b.q); return "flint_rational";
}
struct Packed {
    slong m,n;
    Context* ctx;
    std::unique_ptr<Matrix> q;
    std::vector<double> integers;
    double maximum=0;
    bool bounded=false;
    bool context_neutral=false;
    mutable std::once_flag residue_once;
    mutable std::vector<std::vector<double>> residues;
    std::string backend="packed";
    Packed(slong rows,slong cols,Context* context):m(rows),n(cols),ctx(context) {}
    std::unique_ptr<Matrix> rational() const {
        auto out=std::make_unique<Matrix>(m,n);
        if (bounded) set_integers(*out,integers); else fmpq_mat_set(out->q,q->q);
        return out;
    }
};
inline std::shared_ptr<Packed> try_packed(nb::handle rows,Shape s) {
    auto out=std::make_shared<Packed>(s.m,s.n,Context::default_context());
    out->integers.resize(s.m*s.n);Context* ctx=nullptr;Context* checked_ctx=nullptr;bool small=true;
    auto expr_type=reinterpret_cast<PyTypeObject*>(nb::type<Expr>().ptr());
    auto item=[](nb::handle seq,slong k){return nb::handle(PyList_Check(seq.ptr())?PyList_GET_ITEM(seq.ptr(),k):PyTuple_GET_ITEM(seq.ptr(),k));};
    for(slong i=0;i<s.m&&small;++i){check_deadline();for(slong j=0;j<s.n;++j){
        auto v=item(item(rows,i),j);double d;Context* here=Context::default_context();
        if(Py_TYPE(v.ptr())==expr_type || nb::isinstance<Expr>(v)) {
            const Expr& e=*nb::inst_ptr<Expr>(v);
            if(!is_integer_number(e)){small=false;break;}
            here=e.ctx();
            if(here!=checked_ctx){if(here->settings().characteristic){small=false;break;}checked_ctx=here;}
            fmpz raw=*fmpq_numref(num_of(e).re());
            if(COEFF_IS_MPZ(raw)||raw>4503599627370495L||raw<-4503599627370495L){small=false;break;}
            d=double(raw);
        } else if(PyLong_Check(v.ptr())&&!PyBool_Check(v.ptr())) {
            int overflow=0;long n=PyLong_AsLongAndOverflow(v.ptr(),&overflow);
            if(overflow||n>4503599627370495L||n<-4503599627370495L){small=false;break;}d=double(n);
        } else {small=false;break;}
        if(d!=0){if(ctx&&ctx!=here)return nullptr;ctx=here;}
        out->integers[i*s.n+j]=d;out->maximum=std::max(out->maximum,std::abs(d));
    }}
    if(small){out->bounded=true;out->ctx=ctx?ctx:Context::default_context();out->context_neutral=!ctx;return out;}
    out->integers.clear();out->maximum=0;ctx=nullptr;
    out->q=std::make_unique<Matrix>(s.m,s.n);
    if(!pack(*out->q,rows,s,ctx))return nullptr;
    out->ctx=ctx?ctx:Context::default_context();out->context_neutral=!ctx;return out;
}
inline std::shared_ptr<Packed> packed(nb::handle rows) {
    InterruptScope interrupt;Shape s;
    if(!shape(rows,s,false))throw UnsupportedDomainError("PackedMatrix requires a nonempty rectangular matrix within the dense allocation budget");
    auto out=try_packed(rows,s);
    if(!out)throw UnsupportedDomainError("PackedMatrix requires exact rational entries in one characteristic-zero context");
    return out;
}
inline nb::object packed_item(const Packed& a,long i,long j) {
    if(i<0)i+=a.m;if(j<0)j+=a.n;
    if(i<0||i>=a.m||j<0||j>=a.n)throw nb::index_error("packed index outside shape");
    if(a.bounded)return nb::cast(integer(a.ctx,slong(a.integers[i*a.n+j])));
    fmpq_t q;fmpq_init(q);fmpq_set(q,fmpq_mat_entry(a.q->q,i,j));
    auto clear=scope_exit([&]{fmpq_clear(q);});return nb::cast(number(a.ctx,Num::take_real(q)));
}
inline bool packed_equal(const Packed& a,const Packed& b) {
    if(a.ctx!=b.ctx||a.m!=b.m||a.n!=b.n)return false;
    if(a.bounded&&b.bounded)return a.integers==b.integers;
    auto aq=a.rational(),bq=b.rational();return fmpq_mat_equal(aq->q,bq->q);
}
} // namespace rational_matrices
#include "residue_product.hpp"
namespace rational_matrices {
inline std::shared_ptr<Packed> packed_dot(const Packed& a,const Packed& b) {
    InterruptScope interrupt;
    if (a.n!=b.m) throw UnsupportedDomainError("Dot: incompatible contracted dimensions");
    if (a.ctx!=b.ctx && !a.context_neutral && !b.context_neutral) throw UnsupportedDomainError("PackedMatrix operands must share a context");
    if (a.m*(b.n+1)>dense_slots || a.m*a.n*b.n>product_macs) throw UnsupportedDomainError("packed product exceeds dense allocation/operation budget");
    auto out=std::make_shared<Packed>(a.m,b.n,a.context_neutral?b.ctx:a.ctx);
    out->context_neutral=a.context_neutral&&b.context_neutral;
    { nb::gil_scoped_release release;
      check_deadline();
      out->bounded=a.bounded && b.bounded && exact_gemm(a.m,a.n,b.n,a.integers,b.integers,a.maximum,b.maximum,out->integers);
      if (out->bounded) {
          for (double v:out->integers) out->maximum=std::max(out->maximum,std::abs(v));
          out->backend="bounded_integer_gemm";
      } else if (!residue_product(*out,a,b)) {
          auto aq=a.rational(), bq=b.rational(); out->q=std::make_unique<Matrix>(a.m,b.n);
          out->backend=multiply(*out->q,*aq,*bq);
      }
      check_deadline(); }
    return out;
}
inline nb::object packed_normal(const Packed& a,long limit) {
    InterruptScope interrupt;
    if (limit<0 || a.m*(a.n+1)>limit) throw UnsupportedDomainError("packed normal exceeds max_elements");
    return materialize(a.m,a.n,a.ctx,false,[&](slong i,slong j) {
        return a.bounded?MaterializedScalar{nullptr,slong(a.integers[i*a.n+j]),true,false}:
                         scalar_view(fmpq_mat_entry(a.q->q,i,j),false);
    });
}
// Benchmark-only phase accounting, including allocation in each phase.
inline nb::object profile_dot(nb::handle left,nb::handle right) {
    using Clock=std::chrono::steady_clock;
    InterruptScope interrupt;auto start=Clock::now();Shape a,b;Context* ctx=nullptr;
    if(!shape(left,a,false)||!shape(right,b,true)||a.n!=b.m||a.m*(b.n+1)>dense_slots||a.m*a.n*b.n>product_macs)return nb::none();
    Matrix A(a.m,a.n),B(b.m,b.n);
    if(!pack(A,left,a,ctx)||!pack(B,right,b,ctx))return nb::none();
    auto packed_at=Clock::now();Matrix C(a.m,b.n);const char* backend;
    {nb::gil_scoped_release release;backend=multiply(C,A,B);}
    auto computed_at=Clock::now();auto value=unpack(C,ctx?ctx:Context::default_context(),b.vector);auto end=Clock::now();
    nb::dict out;out["value"]=value;out["backend"]=backend;
    out["packing_seconds"]=std::chrono::duration<double>(packed_at-start).count();
    out["arithmetic_seconds"]=std::chrono::duration<double>(computed_at-packed_at).count();
    out["materialize_seconds"]=std::chrono::duration<double>(end-computed_at).count();return out;
}
inline void bind_packed(nb::module_& m) {
    nb::class_<Packed>(m,"PackedRationalMatrix")
        .def_prop_ro("shape",[](const Packed& a){return nb::make_tuple(a.m,a.n);})
        .def_prop_ro("backend",[](const Packed& a){return a.backend;})
        .def("item",&packed_item)
        .def("equal",&packed_equal)
        .def("dot",&packed_dot)
        .def("normal",&packed_normal,nb::arg("max_elements")=dense_slots);
    m.def("packed_matrix",&packed);
    m.def("matrix_dot_profile",&profile_dot);
}
} // namespace rational_matrices
