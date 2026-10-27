// Bounded machine arithmetic tape. Preparation receives already rounded constants
// and ordered operands from the portable lowering; no algebraic reassociation.
#pragma once
#include <nanobind/nanobind.h>
#include <nanobind/stl/vector.h>
#include <nanobind/stl/optional.h>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <vector>
#include "core/deadline.hpp"

namespace wolfsymb::numeric {
class MachineArithmeticProgram {
    struct Instruction { int op; size_t begin, end; double value; };
    std::vector<Instruction> code;
    std::vector<size_t> operands;
    size_t input_count;
public:
    MachineArithmeticProgram(const std::vector<int>& ops,
                             const std::vector<std::vector<size_t>>& args,
                             const std::vector<double>& constants, size_t inputs)
        : input_count(inputs) {
        if (ops.empty() || ops.size()>32768 || ops.size()!=args.size() || ops.size()!=constants.size() || inputs>250000)
            throw std::invalid_argument("invalid machine arithmetic program dimensions");
        size_t edges=0;
        for (const auto& a:args) {
            if (a.size()>250000-edges) throw std::invalid_argument("machine arithmetic operand limit exceeded");
            edges+=a.size();
        }
        code.reserve(ops.size());operands.reserve(edges);
        for (size_t i=0;i<ops.size();++i) {
            if ((i&1023)==0) check_deadline();
            int op=ops[i];const auto& a=args[i];
            if (op<0 || op>4 || (op==0 && a.size()!=1) || (op==1 && !a.empty()) ||
                ((op==2 || op==3) && a.empty()) || (op==4 && a.size()!=2))
                throw std::invalid_argument("invalid machine arithmetic operands");
            if (op==0) {
                if (a[0]>=inputs) throw std::invalid_argument("machine arithmetic input index out of range");
            } else for (size_t k:a) if (k>=i)
                throw std::invalid_argument("machine arithmetic operands must precede their instruction");
            double value=constants[i];
            if (!std::isfinite(value)) throw std::invalid_argument("machine arithmetic constants must be finite");
            if (op==4) {
                value=constants[a[1]];
                if (ops[a[1]]!=1 || std::abs(value)>1024 || value!=std::trunc(value))
                    throw std::invalid_argument("machine arithmetic powers require bounded integer exponents");
            }
            size_t begin=operands.size();operands.insert(operands.end(),a.begin(),a.end());
            code.push_back({op,begin,operands.size(),value});
        }
    }
    std::optional<double> evaluate(const std::vector<double>& xs) const {
        check_deadline();
        if (xs.size()!=input_count) throw std::invalid_argument("wrong machine arithmetic input dimension");
        for (double x:xs) if (!std::isfinite(x)) return std::nullopt;
        // Evaluation state is private to each call, including concurrent callers.
        std::vector<double> values(code.size());
        for (size_t i=0;i<code.size();++i) {
            if ((i&1023)==0) check_deadline();
            const auto& c=code[i];double v;
            switch(c.op) {
                case 0:v=xs[operands[c.begin]];break;
                case 1:v=c.value;break;
                case 2:
                    v=values[operands[c.begin]];
                    for (size_t j=c.begin+1;j<c.end;++j) v=v+values[operands[j]];
                    break;
                case 3:
                    v=values[operands[c.begin]];
                    for (size_t j=c.begin+1;j<c.end;++j) v=v*values[operands[j]];
                    break;
                default:v=std::pow(values[operands[c.begin]],c.value);break;
            }
            if (!std::isfinite(v)) return std::nullopt;
            values[i]=v;
        }
        return values.back();
    }
    size_t storage_bytes() const {
        return sizeof(*this)+code.capacity()*sizeof(Instruction)+operands.capacity()*sizeof(size_t);
    }
};
inline void bind_machine_arithmetic(nanobind::module_& m) {
    nanobind::class_<MachineArithmeticProgram>(m,"MachineArithmeticProgram")
        .def(nanobind::init<const std::vector<int>&,const std::vector<std::vector<size_t>>&,const std::vector<double>&,size_t>())
        .def("__call__",&MachineArithmeticProgram::evaluate,nanobind::call_guard<nanobind::gil_scoped_release>())
        .def_prop_ro("storage_bytes",&MachineArithmeticProgram::storage_bytes);
}
}  // namespace wolfsymb::numeric
