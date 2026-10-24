// A process-wide worker pool (audit A10). parallel_for(n, body) runs body(0..n-1) on the
// calling thread (worker 0) and n-1 pool workers, which inherit the caller's deadline and
// interrupt scope (CancelToken). Calls made from inside a pool worker run inline, so
// nested use cannot deadlock. The first exception thrown by a worker is rethrown in the
// caller after all workers have finished.
#pragma once

#include <functional>

namespace wolfsymb {

void parallel_for(int nthreads, const std::function<void(int worker)>& body);

// Hardware threads, capped (the default width of parallel kernels).
int pool_width(int cap = 8);

}  // namespace wolfsymb
