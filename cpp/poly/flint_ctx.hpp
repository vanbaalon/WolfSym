// Internal: shared FLINT polynomial contexts (W8-1).
//
// An fmpq_mpoly context depends only on the number of variables and the monomial ordering, and FLINT never
// writes to it after fmpq_mpoly_ctx_init. Creating one (mpoly_ctx_init) costs about as much as a whole
// operation on a tiny polynomial, so the kernels take an immortal, process-wide context per (nvars, ordering)
// instead of making and clearing one per call. Read-only sharing between threads is safe.
#pragma once

#include <flint/fmpq_mpoly.h>

namespace wolfsymb::poly_detail {

// The shared context for nv variables in ordering ord (ORD_LEX, ORD_DEGLEX or ORD_DEGREVLEX), or nullptr when
// nv is outside the cached range (1..kSharedCtxMaxVars): the caller then owns a context of its own.
constexpr long kSharedCtxMaxVars = 64;
const fmpq_mpoly_ctx_struct* shared_fmpq_ctx(long nv, ordering_t ord);

}  // namespace wolfsymb::poly_detail
