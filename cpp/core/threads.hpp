// Worker threads for FLINT's parallel kernels (multiplication, powers).
// Results are identical for every thread count; only speed changes.
#pragma once

namespace wolfsymb {

void set_threads(int n);  // n >= 1
int get_threads();

}  // namespace wolfsymb
