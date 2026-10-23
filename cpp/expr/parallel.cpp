#include "expr/parallel.hpp"

#include <exception>
#include <thread>
#include <vector>

#include "core/deadline.hpp"
#include "core/threads.hpp"

namespace wolfsymb {

Expr map_sum_parallel(const Expr& e, const std::function<Expr(const Expr&)>& f, size_t min_terms) {
    if (e.kind() != Kind::Add) return Expr();
    auto& a = as<AddNode>(e);
    size_t workers = std::min<size_t>((size_t)get_threads(), a.terms.size() / 16);
    if (a.terms.size() < min_terms || workers <= 1) return Expr();
    Context* ctx = e.ctx();
    std::vector<Expr> parts(workers);
    std::vector<std::exception_ptr> errors(workers);
    std::vector<std::thread> ts;
    double budget = deadline_remaining();
    for (size_t w = 0; w < workers; ++w)
        ts.emplace_back([&, w] {
            try {
                if (budget > 0) set_deadline(budget);
                std::vector<Expr> chunk;
                if (w == 0 && !a.constant.is_zero()) chunk.push_back(number(ctx, a.constant));
                for (size_t i = w; i < a.terms.size(); i += workers) chunk.push_back(scale(a.coeffs[i], a.terms[i]));
                parts[w] = f(add(ctx, chunk));
            } catch (...) {
                errors[w] = std::current_exception();
            }
        });
    for (auto& t : ts) t.join();
    for (auto& err : errors)
        if (err) std::rethrow_exception(err);
    return add(ctx, parts);
}

}  // namespace wolfsymb
