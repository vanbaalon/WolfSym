// The module layer: wires the domain modules' rules for the reserved heads into the
// expression core's registry (expr/traits.hpp).
#include "expr/traits.hpp"

namespace wolfsymb {

void register_eta_head_traits();      // cpp/eta/traits.cpp: eta and mzv
void register_polylog_head_traits();  // cpp/polylog/rules.cpp: hpl and mpl
void register_hypergeom_head_traits();  // cpp/hypergeom/heads.cpp: hypergeometricPFQ[Regularized]
void register_svhpl_head_traits();     // cpp/polylog/svhpl.cpp: svhpl, svmpl and zSum
void register_ssum_head_traits();      // cpp/polylog/ssum.cpp: sSum, sSumEven and sSumOdd

void register_builtin_head_traits() {
    register_eta_head_traits();
    register_polylog_head_traits();
    register_hypergeom_head_traits();
    register_svhpl_head_traits();
    register_ssum_head_traits();
}

}  // namespace wolfsymb
