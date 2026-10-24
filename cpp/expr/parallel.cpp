#include "expr/parallel.hpp"

#include <exception>
#include <thread>
#include <vector>

#include "core/deadline.hpp"
#include "core/pool.hpp"
#include "core/threads.hpp"

namespace wolfsymb {

Expr map_sum_parallel(const Expr& e, const std::function<Expr(const Expr&)>& f, size_t min_terms) {
    if (e.kind() != Kind::Add) return Expr();
    auto& a = as<AddNode>(e);
    size_t workers = std::min<size_t>((size_t)get_threads(), a.terms.size() / 16);
    if (a.terms.size() < min_terms || workers <= 1) return Expr();
    Context* ctx = e.ctx();
    std::vector<Expr> parts(workers);
    parallel_for((int)workers, [&](int w) {
        std::vector<Expr> chunk;
        if (w == 0 && !a.constant.is_zero()) chunk.push_back(number(ctx, a.constant));
        for (size_t i = (size_t)w; i < a.terms.size(); i += workers) chunk.push_back(scale(a.coeffs[i], a.terms[i]));
        parts[w] = f(add(ctx, chunk));
    });
    return add(ctx, parts);
}

}  // namespace wolfsymb
