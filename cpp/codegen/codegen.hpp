// Code generation for batch numerical evaluation (V1 §5.8, milestone M4).
//
// The expressions become one straight-line program over their shared DAG:
// every node is computed once (common subexpressions come from hash
// consing), integer powers are multiplication chains, and the program runs
// over a batch of points. Targets: C (double or double complex) and CUDA
// (one thread per point).
#pragma once

#include <string>
#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb {

struct CodegenOptions {
    std::string name = "ws_eval";
    std::string target = "c";  // "c" or "cuda"
    bool complex = false;      // double complex arithmetic (inputs and outputs interleaved re, im)
};

// void name(const double* in, double* out, long n): point k reads
// in[k*nin .. ] and writes out[k*nout .. ] (twice as many doubles when complex).
std::string generate_code(const std::vector<Expr>& outputs, const std::vector<Expr>& inputs,
                          const CodegenOptions& options);

// Number of DAG operations in the generated program (for reporting).
size_t codegen_operation_count(const std::vector<Expr>& outputs, const std::vector<Expr>& inputs);

}  // namespace wolfsymb
