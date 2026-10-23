#include "core/threads.hpp"

#include <flint/thread_support.h>

#include "core/error.hpp"

namespace wolfsymb {

void set_threads(int n) {
    if (n < 1 || n > 1024) throw UnsupportedDomainError("set_threads: n must be between 1 and 1024");
    flint_set_num_threads(n);
}

int get_threads() { return flint_get_num_threads(); }

}  // namespace wolfsymb
