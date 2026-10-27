// Real scalar expression programs and bracket solvers in fixed-precision FLINT arithmetic.
#include <nanobind/nanobind.h>
#include <nanobind/stl/vector.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/tuple.h>
#include <flint/arf.h>
#include <flint/gr.h>
#include "core/deadline.hpp"
#include <array>
#include <cmath>
#include <stdexcept>
#include <algorithm>
#if __has_include(<flint/nfloat.h>)
#include <flint/nfloat.h>
namespace {
void checked(int s) { if(s!=GR_SUCCESS) throw std::domain_error("native real arithmetic outside its domain"); }
struct Real {
    gr_ctx_struct* ctx;
    std::array<ulong,NFLOAT_MAX_ALLOC> v{};
    explicit Real(gr_ctx_struct* c):ctx(c) { nfloat_init(v.data(),ctx); }
    Real(gr_ctx_struct* c,const std::string& s):Real(c) { checked(nfloat_set_str(v.data(),s.c_str(),ctx)); }
    bool zero() const { return NFLOAT_IS_ZERO(v.data()); }
    std::string str(int d) const {
        arf_t a;arf_init(a);checked(nfloat_get_arf(a,v.data(),ctx));
        char* s=arf_get_str(a,d);std::string out(s);flint_free(s);arf_clear(a);return out;
    }
};
#define BINOP(OP,FN) Real operator OP(const Real& a,const Real& b) { Real r(a.ctx);checked(FN(r.v.data(),a.v.data(),b.v.data(),a.ctx));return r; }
BINOP(+,nfloat_add) BINOP(-,nfloat_sub) BINOP(*,nfloat_mul) BINOP(/,nfloat_div)
#undef BINOP
Real operator-(const Real& a) { Real r(a.ctx);checked(nfloat_neg(r.v.data(),a.v.data(),a.ctx));return r; }
Real abs(const Real& a) { Real r(a.ctx);checked(nfloat_abs(r.v.data(),a.v.data(),a.ctx));return r; }
Real scale(const Real& a,long e) { Real r(a.ctx);checked(nfloat_mul_2exp_si(r.v.data(),a.v.data(),e,a.ctx));return r; }
bool operator<(const Real& a,const Real& b) { return _nfloat_cmp(a.v.data(),b.v.data(),a.ctx)<0; }
bool operator<=(const Real& a,const Real& b) { return _nfloat_cmp(a.v.data(),b.v.data(),a.ctx)<=0; }
bool same(const Real& a,const Real& b) { return _nfloat_cmp(a.v.data(),b.v.data(),a.ctx)==0; }
bool same_sign(const Real& a,const Real& b) { return NFLOAT_SGNBIT(a.v.data())==NFLOAT_SGNBIT(b.v.data()); }
Real ipow(const Real& a,int n) { Real r(a.ctx);checked(gr_pow_si(r.v.data(),a.v.data(),n,a.ctx));return r; }
Real unary(const Real& a,int op) {
    Real r(a.ctx);int status;
    switch(op) {
    case 5:status=nfloat_sin(r.v.data(),a.v.data(),a.ctx);break;
    case 6:status=nfloat_cos(r.v.data(),a.v.data(),a.ctx);break;
    case 7:status=nfloat_exp(r.v.data(),a.v.data(),a.ctx);break;
    case 8:status=nfloat_log(r.v.data(),a.v.data(),a.ctx);break;
    case 9:status=nfloat_sqrt(r.v.data(),a.v.data(),a.ctx);break;
    case 10:status=nfloat_tan(r.v.data(),a.v.data(),a.ctx);break;
    case 11:status=nfloat_sinh(r.v.data(),a.v.data(),a.ctx);break;
    case 12:status=nfloat_cosh(r.v.data(),a.v.data(),a.ctx);break;
    case 13:status=nfloat_tanh(r.v.data(),a.v.data(),a.ctx);break;
    default:throw std::invalid_argument("unsupported native opcode");
    }
    checked(status);return r;
}
struct EvalLimit {};
class RealProgram {
    gr_ctx_t ctx;
    std::vector<int> ops,exponents;
    std::vector<std::vector<size_t>> deps;
    std::vector<Real> constants;
    int digits;
public:
    RealProgram(std::vector<int> o,std::vector<std::vector<size_t>> a,const std::vector<std::string>& literals,int d)
        :ops(std::move(o)),deps(std::move(a)),digits(d) {
        if(d<2 || d>1200 || ops.empty() || ops.size()!=deps.size() || ops.size()!=literals.size())
            throw std::invalid_argument("invalid native program layout or precision");
        checked(nfloat_ctx_init(ctx,slong(std::ceil((digits+20)*std::log2(10.0))),0));
        try {
            for(size_t i=0;i<ops.size();++i) {
                int op=ops[i];
                if(op<0 || op>14 || (op>=4 && op<=13 && deps[i].size()!=1) || (op==14 && deps[i].size()!=2) ||
                   ((op==0 || op==1) && !deps[i].empty()) || ((op==2 || op==3) && deps[i].empty()))
                    throw std::invalid_argument("invalid native opcode operands");
                for(size_t j:deps[i]) if(j>=i) throw std::invalid_argument("native program must be topologically ordered");
                constants.emplace_back(ctx,op==1 ? literals[i] : "0");
                int n=op==4 ? std::stoi(literals[i]) : 0;
                if(std::abs(n)>1024) throw std::invalid_argument("native integer power too large");
                exponents.push_back(n);
            }
        } catch(...) { gr_ctx_clear(ctx);throw; }
    }
    ~RealProgram() { gr_ctx_clear(ctx); }
    RealProgram(const RealProgram&)=delete;
    Real evaluate(const Real& x) {
        std::vector<Real> values;values.reserve(ops.size());
        for(size_t i=0;i<ops.size();++i) {
            if((i&255)==0) wolfsymb::check_deadline();
            int op=ops[i];auto& a=deps[i];
            if(op==0) values.push_back(x);
            else if(op==1) values.push_back(constants[i]);
            else if(op==2 || op==3) {
                Real v=values[a[0]];
                for(size_t j=1;j<a.size();++j) v=op==2 ? v+values[a[j]] : v*values[a[j]];
                values.push_back(v);
            } else if(op==4) values.push_back(ipow(values[a[0]],exponents[i]));
            else if(op==14) { Real v(ctx);checked(nfloat_pow(v.v.data(),values[a[0]].v.data(),values[a[1]].v.data(),ctx));values.push_back(v); }
            else values.push_back(unary(values[a[0]],op));
        }
        return values.back();
    }
    // root, lo, hi, step, residual, threshold, reason, iterations, evaluations
    std::tuple<std::string,std::string,std::string,std::string,std::string,std::string,std::string,int,int>
    bracket(const std::vector<std::string>& args,int maxiter,int maxeval,const std::string& method) {
        wolfsymb::InterruptScope scope;
        if(args.size()!=7 || maxiter<1 || maxeval<1 || (method!="itp" && method!="bisect")) throw std::invalid_argument("invalid bracket options");
        Real lo(ctx,args[0]),hi(ctx,args[1]),at(ctx,args[2]),rt(ctx,args[3]),ft(ctx,args[4]),fr(ctx,args[5]),zero(ctx,"0"),one(ctx,"1");
        if(!(lo<hi) || at<zero || rt<zero || ft<zero || fr<zero || (at.zero()&&rt.zero()) || (ft.zero()&&fr.zero()))
            throw std::invalid_argument("invalid bracket or tolerances");
        Real x=scale(lo+hi,-1),f(ctx),step=hi-lo,threshold=ft;
        if(!args[6].empty()) { Real initial(ctx,args[6]);if(initial<lo || hi<initial) throw std::invalid_argument("initial point is outside the bracket"); }
        std::string reason="iteration_limit";int count=0,iteration=0;
        auto eval=[&](const Real& v) { if(count>=maxeval) throw EvalLimit();++count;wolfsymb::check_deadline();return evaluate(v); };
        try {
            Real flo=eval(lo),fhi=eval(hi);
            threshold=ft+fr*std::max(abs(flo),abs(fhi));
            if(flo.zero() || fhi.zero()) { x=flo.zero()?lo:hi;f=zero;step=zero;reason="endpoint_root"; }
            else {
                if(same_sign(flo,fhi)) throw std::invalid_argument("bracket endpoints must have opposite signs");
                Real initial_width=hi-lo,kappa=Real(ctx,"0.2")/initial_width;
                // A fixed conservative absolute epsilon gives the ITP projection budget.
                Real minabs=same_sign(lo,hi)?std::min(abs(lo),abs(hi)):zero;
                Real eps=scale(at+rt*minabs,-1);
                if(eps.zero()) eps=scale(std::max(one,std::max(abs(lo),abs(hi))),-NFLOAT_CTX_PREC(ctx)+8);
                Real radius_base=eps;
                while(scale(radius_base,1)<initial_width) radius_base=scale(radius_base,1);
                radius_base=scale(radius_base,1); // n0=1
                x=abs(flo)<abs(fhi)?lo:hi;f=abs(flo)<abs(fhi)?flo:fhi;
                for(iteration=1;iteration<=maxiter;++iteration) {
                    Real width=hi-lo,mid=scale(lo+hi,-1),candidate=mid;
                    if(method=="itp") {
                        Real secant=(lo*fhi-hi*flo)/(fhi-flo);
                        Real displacement=mid-secant;
                        Real truncation=kappa*width*width;
                        Real truncated=abs(displacement)<=truncation ? mid : (displacement<zero ? secant-truncation : secant+truncation);
                        Real radius=std::max(zero,radius_base-scale(width,-1));
                        Real distance=mid-truncated;
                        candidate=abs(distance)<=radius ? truncated : (distance<zero ? mid+radius : mid-radius);
                    }
                    if(!(lo<candidate && candidate<hi)) candidate=mid;
                    if(same(candidate,lo) || same(candidate,hi)) { reason="stagnation";break; }
                    step=abs(candidate-x);x=candidate;f=eval(x);
                    if(f.zero()) { lo=hi=x;step=zero;reason="residual_and_bracket";break; }
                    if(same_sign(f,flo)) {lo=x;flo=f;} else {hi=x;fhi=f;}
                    if(abs(f)<=threshold && (hi-lo)<=at+rt*abs(x)) { reason="residual_and_bracket";step=hi-lo;break; }
                    radius_base=scale(radius_base,-1);
                }
                if(iteration>maxiter) iteration=maxiter;
            }
        } catch(const EvalLimit&) {reason="evaluation_limit";}
          catch(const std::domain_error&) {reason="nonfinite_bracket";}
        std::string output=x.str(digits);
        if(reason=="endpoint_root" || reason=="residual_and_bracket") {
            try {
                Real rounded(ctx,output),shift=abs(rounded-x);f=eval(rounded);
                if(threshold<abs(f) || at+rt*abs(rounded)<shift) reason="output_precision_limit";
                step=std::max(step,shift);
            } catch(const EvalLimit&) {reason="evaluation_limit";}
              catch(const std::domain_error&) {reason="output_precision_limit";}
        }
        std::string residual=(reason=="evaluation_limit" || reason=="nonfinite_bracket") ? "inf" : abs(f).str(digits);
        return {output,lo.str(digits),hi.str(digits),step.str(digits),residual,threshold.str(digits),reason,iteration,count};
    }
};
}
#endif
void bind_numeric_roots(nanobind::module_& m) {
#ifdef NFLOAT_H
    nanobind::class_<RealProgram>(m,"RealRootProgram")
      .def(nanobind::init<std::vector<int>,std::vector<std::vector<size_t>>,const std::vector<std::string>&,int>())
      .def("bracket",&RealProgram::bracket,nanobind::call_guard<nanobind::gil_scoped_release>());
#endif
}
