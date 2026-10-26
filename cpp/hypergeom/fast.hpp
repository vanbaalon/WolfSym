// HG6: the fast double-precision path for the hypergeometric heads (2F1, 1F1, U, 0F1, pFq) on batches of
// complex double inputs, for plotting and batch evaluation. A polyalgorithm per point (power series, the
// 2F1 transformation graph chosen by region and degeneracy, Taylor transport of the Gauss ODE where every
// transformation converges slowly -- near e^(+-i pi/3) and at integer parameter differences --, large-|z|
// asymptotics for 1F1/U/0F1, Taylor transport of Kummer's equation for U between the small- and large-|z|
// regions, inward for Re z >= 0 and outward for Re z < 0) with a running error estimate per point; points whose
// estimated relative error exceeds the tolerance are recomputed with Arb (acb_hypgeom at escalating precision) or flagged. Never silently
// wrong: every value carries its status and an error estimate (an Arb radius for the fallback points).
//
// Branches are those of the heads (docs/hypergeom-contract.md): 2F1/q+1Fq cut (1, inf) continuous from below,
// U cut (-inf, 0] continuous from above. Doubles are taken at their exact binary values.
#pragma once

#include <complex>
#include <cstddef>
#include <cstdint>
#include <string>

namespace wolfsymb::hypergeom::fast {

using cd = std::complex<double>;

enum Kind : int { k0F1 = 0, k1F1 = 1, kU = 2, k2F1 = 3, kPFQ = 4 };

// Status per point.
enum Status : int8_t {
    kFast = 0,         // fast path, estimated relative error <= tol (estimate, not a proof)
    kArb = 1,          // recomputed by Arb: a certified ball with relative radius <= tol (midpoint rounded)
    kInexact = 2,      // no route reached tol (the error estimate / Arb radius says how far off)
    kNonfinite = 3,    // a pole or singular point (Arb's ball stays infinite)
    kUnsupported = 4,  // no numerical method (e.g. q+1Fq with |z| >= 1 outside Arb's domain, divergent p > q+1)
};

enum Method : int8_t {
    mExact = 0,          // z = 0
    mDirect = 1,         // power series at 0
    mPfaff = 2,          // z/(z-1)
    mOneMinusZ = 3,      // 1 - z connection (DLMF 15.8.4)
    mInvZ = 4,           // 1/z connection (DLMF 15.8.2)
    mInvOneMinusZ = 5,   // 1/(1 - z) connection (DLMF 15.8.3)
    mOneMinusInvZ = 6,   // 1 - 1/z connection (A&S 15.3.9)
    mODE = 7,            // Taylor transport of the Gauss ODE (2F1), of Kummer's equation (U) or of the q+1Fq equation
    mAsymptotic = 8,     // large-|z| expansion (DLMF 13.7.2, 13.7.3, 10.40.5)
    mKummer = 9,         // Kummer's transformation M(a,b,z) = e^z M(b-a,b,-z)
    mConnection = 10,    // U through two M's (DLMF 13.2.42)
    mTerminating = 11,   // terminating series (polynomial)
    mArb = 12,           // Arb fallback / reference
    mNone = 13,
};

struct Options {
    double tol = 1e-12;     // relative tolerance of the estimate
    int fallback = 1;       // 0: flag only; 1: Arb fallback; 2: Arb only (reference values)
    bool regularized = false;
    long max_prec = 2048;   // Arb precision cap (bits)
    int threads = 1;        // worker threads (0: automatic)
    int force_method = -1;  // 2F1 only: force a route (testing / benchmarks); -1 automatic
};

// Evaluate one kind on n points. params: param_rows rows of (p + q) complex parameters (upper then lower;
// U: a, b; 0F1: b); param_rows == 1 broadcasts. Outputs: values, error estimates (absolute), status, method.
void eval_batch(Kind kind, int p, int q, const cd* params, size_t param_rows, const cd* z, size_t n,
                const Options& opt, cd* values, double* err, int8_t* status, int8_t* method);

Kind kind_from_name(const std::string& name);  // "0f1", "1f1", "u", "2f1", "pfq"

}  // namespace wolfsymb::hypergeom::fast
