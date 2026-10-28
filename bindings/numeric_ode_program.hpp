// Bounded ordered real arithmetic for prepared ODE expressions.
#pragma once
#include <nanobind/stl/pair.h>
#if PY_VERSION_HEX >= 0x030D0000
namespace wolfsymb::numeric_ode {
namespace nb=nanobind;
using numeric_radau::Values;
using Instruction=std::pair<int,std::vector<size_t>>;
class Program {
    std::vector<Instruction> code;
    std::vector<size_t> outputs;
    size_t inputs;
    int bits;
    Values constants;
    static size_t checked(size_t n,size_t inputs,int bits) {
        if(!n || n>8192 || !inputs || inputs>1025 || bits<54 || bits>4000)
            throw std::invalid_argument("native ODE program bounds");
        return n;
    }
    static void range(arf_srcptr v) {
        if(!arf_is_finite(v) || (!arf_is_zero(v) && (arf_cmpabs_2exp_si(v,1000000)>0 || arf_cmpabs_2exp_si(v,-1000000)<0)))
            throw std::invalid_argument("native ODE arithmetic range");
    }
public:
    Program(std::vector<Instruction> nodes,std::vector<size_t> result,const nb::list& values,size_t n,int precision):
        code(std::move(nodes)),outputs(std::move(result)),inputs(n),bits(precision),constants(checked(code.size(),n,precision)) {
        InterruptScope scope;check_deadline();
        if(values.size()!=code.size() || outputs.empty() || outputs.size()>4096)
            throw std::invalid_argument("native ODE output/constant bounds");
        size_t edges=0;
        for(size_t i=0;i<code.size();++i) {
            if(!(i%64)) check_deadline();auto& [op,args]=code[i];
            if(args.size()>65536-edges) throw std::invalid_argument("native ODE edge budget");
            edges+=args.size();
            if(op<0 || op>5 || (op==0 && (args.size()!=1 || args[0]>=inputs)) ||
               (op==1 && !args.empty()) || ((op==2 || op==3) && args.empty()) ||
               ((op==4 || op==5) && args.size()!=1))
                throw std::invalid_argument("native ODE instruction");
            if(op>=2) for(size_t k:args) if(k>=i) throw std::invalid_argument("native ODE instruction order");
            if(op==1) numeric_radau::point(constants[i],values[i]);
        }
        for(size_t k:outputs) if(k>=code.size()) throw std::invalid_argument("native ODE output index");
    }
    nb::list evaluate(const nb::list& xs) const {
        InterruptScope scope;check_deadline();
        if(xs.size()!=inputs) throw std::invalid_argument("native ODE input dimension");
        Values input(inputs),v(code.size());
        for(size_t i=0;i<inputs;++i) {if(!(i%64)) check_deadline();numeric_radau::point(input[i],xs[i]);}
        for(size_t i=0;i<code.size();++i) {
            if(!(i%64)) check_deadline();const auto& [op,args]=code[i];
            if(op==0) arf_set(v[i],input[args[0]]);
            else if(op==1) arf_set(v[i],constants[i]);
            else if(op==2 || op==3) {
                arf_set(v[i],v[args[0]]);
                for(size_t j=1;j<args.size();++j) {
                    if(!(j%64)) check_deadline();
                    if(op==2) arf_add(v[i],v[i],v[args[j]],bits,ARF_RND_NEAR);
                    else arf_mul(v[i],v[i],v[args[j]],bits,ARF_RND_NEAR);
                    range(v[i]);
                }
            } else if(op==4) arf_mul(v[i],v[args[0]],v[args[0]],bits,ARF_RND_NEAR);
            else {
                if(arf_is_zero(v[args[0]])) throw std::invalid_argument("native ODE division by zero");
                arf_ui_div(v[i],1,v[args[0]],bits,ARF_RND_NEAR);
            }
            range(v[i]);
        }
        nb::list out;for(size_t k:outputs) out.append(dyadic::get(v[k]));check_deadline();return out;
    }
};
inline void bind(nb::module_& m) {
    if constexpr(std::endian::native==std::endian::little && sizeof(ulong)==8)
        nb::class_<Program>(m,"ArfODEProgram")
          .def(nb::init<std::vector<Instruction>,std::vector<size_t>,const nb::list&,size_t,int>())
          .def("evaluate",&Program::evaluate);
}
}
#endif
