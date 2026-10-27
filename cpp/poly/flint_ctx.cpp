#include "poly/flint_ctx.hpp"

#include <atomic>
#include <mutex>

namespace wolfsymb::poly_detail {

const fmpq_mpoly_ctx_struct* shared_fmpq_ctx(long nv, ordering_t ord) {
    if (nv < 1 || nv > kSharedCtxMaxVars) return nullptr;
    int o = ord == ORD_LEX ? 0 : ord == ORD_DEGLEX ? 1 : ord == ORD_DEGREVLEX ? 2 : -1;
    if (o < 0) return nullptr;
    // Immortal: polynomials may still be cleared against them while static destructors run.
    static std::atomic<fmpq_mpoly_ctx_struct*> table[3][kSharedCtxMaxVars + 1];
    fmpq_mpoly_ctx_struct* c = table[o][nv].load(std::memory_order_acquire);
    if (c) return c;
    static std::mutex& mu = *new std::mutex;
    std::lock_guard<std::mutex> lock(mu);
    c = table[o][nv].load(std::memory_order_relaxed);
    if (!c) {
        c = new fmpq_mpoly_ctx_struct;
        fmpq_mpoly_ctx_init(c, nv, ord);
        table[o][nv].store(c, std::memory_order_release);
    }
    return c;
}

}  // namespace wolfsymb::poly_detail
