// Prepared real polynomial/rational Taylor recurrence; approximate point arithmetic.
// Authored adapter around FLINT nfloat, reusing N5a dyadic point transport.
#pragma once
#include <memory>
#include <limits>
#include <nanobind/stl/pair.h>

#if defined(NFLOAT_H) && PY_VERSION_HEX >= 0x030D0000
namespace wolfsymb::taylor {
namespace nb = nanobind;
using Instruction = std::pair<int,std::vector<size_t>>;
inline void checked(int status) {
    if (status!=GR_SUCCESS) throw std::invalid_argument("native Taylor arithmetic unavailable");
}
struct Plan {
    gr_ctx_t ctx;
    std::vector<Instruction> nodes;
    std::vector<size_t> outputs;
    std::vector<ulong> constants;
    size_t n, stride;
    slong cancellation_bits;
    Plan(std::vector<Instruction> instructions, std::vector<size_t> result,
         const nb::list& values, size_t dimension, int bits)
        : nodes(std::move(instructions)),outputs(std::move(result)),n(dimension) {
        InterruptScope scope;
        if (!n || n>512 || nodes.empty() || nodes.size()>4096 || outputs.size()!=n ||
            values.size()!=nodes.size() || bits<54 || bits>4000)
            throw std::invalid_argument("native Taylor program bounds");
        for (size_t j=0;j<nodes.size();++j) {
            const auto& [op,args]=nodes[j];
            if (op<0 || op>5 || (op==0 && (args.size()!=1 || args[0]>n)) ||
                (op==1 && !args.empty()) || (op==2 && (args.empty() || args.size()>1024)) ||
                ((op==3 || op==5) && args.size()!=1) || (op==4 && args.size()!=2))
                throw std::invalid_argument("invalid native Taylor instruction");
            if (op>=2) for (size_t i:args) if (i>=j)
                throw std::invalid_argument("native Taylor instructions must be topological");
        }
        for (size_t i:outputs) if (i>=nodes.size()) throw std::invalid_argument("invalid native Taylor output");
        checked(nfloat_ctx_init(ctx,bits+96,0));stride=NFLOAT_CTX_DATA_NLIMBS(ctx);
        cancellation_bits=slong((stride-NFLOAT_HEADER_LIMBS)*FLINT_BITS)-bits-32;
        try {
            constants.resize(nodes.size()*stride);_nfloat_vec_init(constants.data(),nodes.size(),ctx);
            dyadic::Arf point;
            for (size_t j=0;j<nodes.size();++j) {
                if (!(j%64)) check_deadline();
                if (nodes[j].first==1 || nodes[j].first==3) {
                    dyadic::set(point.value,values[j]);checked(nfloat_set_arf(constants.data()+j*stride,point.value,ctx));
                }
            }
        } catch (...) { gr_ctx_clear(ctx);throw; }
    }
    ~Plan() { gr_ctx_clear(ctx); }
    Plan(const Plan&)=delete;
};
class Jet {
    std::shared_ptr<Plan> plan;
    size_t degree, order=0, columns;
    bool failed=false;
    std::vector<ulong> data;
    ulong* row(size_t j) { return data.data()+j*columns*plan->stride; }
    ulong* at(size_t j,size_t k) { return row(j)+k*plan->stride; }
    ulong* state(size_t j,size_t k) { return at(plan->nodes.size()+j,k); }
    void cancellation(nfloat_srcptr result, slong largest) {
        if (largest!=WORD_MIN && (NFLOAT_IS_ZERO(result) || largest-NFLOAT_EXP(result)>plan->cancellation_bits))
            throw std::invalid_argument("native Taylor cancellation requires portable recurrence");
    }
    void convolution(nfloat_ptr out,nfloat_srcptr a,nfloat_srcptr b,size_t length,int subtract=0) {
        slong largest=WORD_MIN;
        for (size_t i=0;i<length;++i) {
            auto x=static_cast<const ulong*>(a)+i*plan->stride;
            auto y=static_cast<const ulong*>(b)+(length-i-1)*plan->stride;
            if (!NFLOAT_IS_ZERO(x) && !NFLOAT_IS_ZERO(y)) largest=std::max(largest,NFLOAT_EXP(x)+NFLOAT_EXP(y));
        }
        checked(_nfloat_vec_dot_rev(out,nullptr,subtract,a,b,length,plan->ctx));
        cancellation(out,largest);
    }
public:
    Jet(std::shared_ptr<Plan> p,nb::handle t,const nb::list& y,size_t max_degree)
        : plan(std::move(p)),degree(max_degree),columns(degree+1) {
        InterruptScope scope;
        if (!degree || degree>512 || y.size()!=plan->n || plan->n>100000/columns)
            throw std::invalid_argument("native Taylor jet bounds");
        size_t rows=plan->nodes.size()+plan->n+1;
        constexpr size_t budget=64*1024*1024;
        if (rows>budget/sizeof(ulong)/plan->stride/columns)
            throw std::invalid_argument("native Taylor jet storage limit");
        data.resize(rows*columns*plan->stride);_nfloat_vec_init(data.data(),rows*columns,plan->ctx);
        dyadic::Arf point;
        dyadic::set(point.value,t);checked(nfloat_set_arf(at(rows-1,0),point.value,plan->ctx));
        for (size_t i=0;i<plan->n;++i) {
            if (!(i%64)) check_deadline();
            dyadic::set(point.value,y[i]);checked(nfloat_set_arf(state(i,0),point.value,plan->ctx));
        }
    }
    nb::list extend(size_t target) {
        InterruptScope scope;
        if (failed || target<=order || target>degree) throw std::invalid_argument("native Taylor extension order");
        auto& ctx=plan->ctx;
        try {
            for (;order<target;++order) {
                check_deadline();size_t k=order;
                for (size_t j=0;j<plan->nodes.size();++j) {
                    if (!(j%64)) check_deadline();
                    auto out=at(j,k);const auto& [op,args]=plan->nodes[j];
                    if (op==0) {
                        if (args[0]) checked(nfloat_set(out,state(args[0]-1,k),ctx));
                        else if (k==0) checked(nfloat_set(out,at(plan->nodes.size()+plan->n,0),ctx));
                        else if (k==1) checked(nfloat_one(out,ctx));
                    } else if (op==1) {
                        if (!k) checked(nfloat_set(out,plan->constants.data()+j*plan->stride,ctx));
                    } else if (op==2) {
                        slong largest=WORD_MIN;
                        for (size_t i:args) {
                            auto a=at(i,k);if (!NFLOAT_IS_ZERO(a)) largest=std::max(largest,NFLOAT_EXP(a));
                            checked(nfloat_add(out,out,a,ctx));
                        }
                        cancellation(out,largest);
                    } else if (op==3) checked(nfloat_mul(out,plan->constants.data()+j*plan->stride,at(args[0],k),ctx));
                    else if (op==4) convolution(out,row(args[0]),row(args[1]),k+1);
                    else if (!k) checked(nfloat_inv(out,at(args[0],0),ctx));
                    else {
                        convolution(out,at(args[0],1),row(j),k,1);
                        checked(nfloat_div(out,out,at(args[0],0),ctx));
                    }
                }
                for (size_t i=0;i<plan->n;++i) checked(nfloat_div_ui(state(i,k+1),at(plan->outputs[i],k),k+1,ctx));
            }
            nb::list result;dyadic::Arf point;
            for (size_t i=0;i<plan->n;++i) {
                check_deadline();nb::list values;
                for (size_t k=0;k<=target;++k) {
                    checked(nfloat_get_arf(point.value,state(i,k),ctx));values.append(dyadic::get(point.value));
                }
                result.append(values);
            }
            return result;
        } catch (...) { failed=true;throw; }
    }
};
class Program {
    std::shared_ptr<Plan> plan;
public:
    Program(std::vector<Instruction> nodes,std::vector<size_t> outputs,const nb::list& constants,size_t n,int bits)
        : plan(std::make_shared<Plan>(std::move(nodes),std::move(outputs),constants,n,bits)) {}
    Jet* start(nb::handle t,const nb::list& y,size_t degree) { return new Jet(plan,t,y,degree); }
};
inline void bind(nb::module_& m) {
    if constexpr (std::endian::native==std::endian::little && sizeof(ulong)==8) {
        nb::class_<Jet>(m,"NFloatTaylorJet").def("extend",&Jet::extend);
        nb::class_<Program>(m,"NFloatTaylorProgram")
            .def(nb::init<std::vector<Instruction>,std::vector<size_t>,const nb::list&,size_t,int>())
            .def("start",&Program::start,nb::rv_policy::take_ownership);
    }
}
}
#endif
