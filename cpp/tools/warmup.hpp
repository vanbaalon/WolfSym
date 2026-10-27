// Internal: one-time warm-up of kernel code paths (W6-7), run when the Python module is imported.
#pragma once

namespace wolfsymb {

// Runs differentiation, the FLINT series and the apart and factor fast paths once on small expressions in a
// private context, so that the first user call does not pay one-time costs (code pages of the module and of
// libflint, allocator state). No result is cached and no node of the default context is created. Never throws.
void warm_up_kernel_paths();

}  // namespace wolfsymb
