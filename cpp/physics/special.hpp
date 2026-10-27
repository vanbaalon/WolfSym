#pragma once
#include "expr/expr.hpp"
#include <flint/acb.h>
#include <functional>
namespace wolfsymb::physics {
bool is_special(const Head* h);
Expr l0(Context*,const Head*,const std::vector<Expr>&);
Expr partial(const CallNode&,size_t,Context*);
Expr harmonic_finite(Context*,const Expr&,const Expr&,long max_n=100000);
void evaluate(acb_t,const CallNode&,const std::function<acb_srcptr(const Expr&)>&,slong);
bool numeric_derivative(const Head*);
}
