// Shared helpers of the zero-test / sign-oracle library (cpp/zerotest, core plan wave 10, W10-2).
//
// The library is a port of python/wolfsymb/zerotest.py, the decision core of assumptions.py, the trigonometric identity
// test of trig.py and simpsearch.cancel_sums. It must give the same verdicts as the Python reference, so the helpers
// here reproduce the Python views of an expression exactly: `args` (tools::args_view: a sum lists its constant and its
// terms with their coefficients, a product its coefficient and factors), head names, and the exception classes the
// Python code catches.
#pragma once

#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

#include "core/error.hpp"
#include "expr/expr.hpp"
#include "tools/tools.hpp"

namespace wolfsymb::zt {

// A case the C++ port does not reproduce (the Python reference raises a Python-only exception there, or the input is
// outside the ported fragment: characteristic p, another context). The bindings catch it and run the Python reference.
struct Fallback : std::runtime_error {
    explicit Fallback(const std::string& why) : std::runtime_error("zerotest fallback: " + why) {}
};

// Three-valued answers: True, False, None (unknown).
enum class Tri : int8_t { False = 0, True = 1, None = -1 };

inline std::vector<Expr> pargs(const Expr& e) { return args_view(e); }

inline bool is_call(const Expr& e) { return e.kind() == Kind::Call; }
inline const std::string& head_name(const Expr& e) { return as<CallNode>(e).head->name; }
inline bool is_call_named(const Expr& e, const char* name) { return is_call(e) && head_name(e) == name; }
inline bool has_args(const Expr& e) {
    switch (e.kind()) {
        case Kind::Add: case Kind::Mul: case Kind::Pow: return true;
        case Kind::Call: return !as<CallNode>(e).args.empty();
        default: return false;
    }
}
// x.kind in ("add", "mul", "pow", "call")
inline bool inner_kind(const Expr& e) {
    Kind k = e.kind();
    return k == Kind::Add || k == Kind::Mul || k == Kind::Pow || k == Kind::Call;
}
inline bool is_zero_expr(const Expr& e) { return is_number(e) && num_of(e).is_zero(); }
// The rational value of a number node (Python's Fraction(e.to_python())), or false for a non-real one.
inline bool real_number(const Expr& e) { return is_number(e) && num_of(e).is_real(); }

// Python's `except WolfSymbError`: every kernel error except OperationAborted (a KeyboardInterrupt in Python).
#define ZT_CATCH_WS(...)                    \
    catch (const ::wolfsymb::OperationAborted&) { throw; } \
    catch (const ::wolfsymb::Error&) { __VA_ARGS__; }
// Python's `except Exception`: everything except OperationAborted.
#define ZT_CATCH_ALL(...)                   \
    catch (const ::wolfsymb::OperationAborted&) { throw; } \
    catch (...) { __VA_ARGS__; }
// Python's `except (WolfSymbError, ValueError)` around a kernel call: nanobind turns std::invalid_argument,
// std::domain_error, std::length_error and std::range_error into ValueError.
#define ZT_CATCH_WS_VALUE(...)              \
    catch (const ::wolfsymb::OperationAborted&) { throw; } \
    catch (const ::wolfsymb::Error&) { __VA_ARGS__; } \
    catch (const std::invalid_argument&) { __VA_ARGS__; } \
    catch (const std::domain_error&) { __VA_ARGS__; } \
    catch (const std::length_error&) { __VA_ARGS__; } \
    catch (const std::range_error&) { __VA_ARGS__; }

// Visits every distinct node of e (children, not the args view) until fn(node) returns true; returns whether it did.
// Small DAGs are tracked in a vector, so the common case allocates once.
template <class F>
bool any_node(const Expr& e, F&& fn) {
    std::vector<const Node*> stack{e.get()}, seen;
    while (!stack.empty()) {
        const Node* x = stack.back();
        stack.pop_back();
        bool dup = false;
        for (const Node* y : seen)
            if (y == x) { dup = true; break; }
        if (dup) continue;
        seen.push_back(x);
        if (fn(x)) return true;
        switch (x->kind) {
            case Kind::Add: for (auto& t : static_cast<const AddNode*>(x)->terms) stack.push_back(t.get()); break;
            case Kind::Mul: for (auto& f : static_cast<const MulNode*>(x)->factors) stack.push_back(f.get()); break;
            case Kind::Pow:
                stack.push_back(static_cast<const PowNode*>(x)->base.get());
                stack.push_back(static_cast<const PowNode*>(x)->exp.get());
                break;
            case Kind::Call: for (auto& a : static_cast<const CallNode*>(x)->args) stack.push_back(a.get()); break;
            default: break;
        }
    }
    return false;
}

// CPython's random.Random (MT19937 seeded by init_by_array, getrandbits, _randbelow_with_getrandbits), so that the
// witness points of api._witness are the same points.
// MT19937: M. Matsumoto and T. Nishimura, "Mersenne twister: a 623-dimensionally equidistributed uniform
// pseudo-random number generator", ACM TOMACS 8 (1998) 3-30 (reimplemented from the paper and CPython's documented
// seeding; no code copied).
class PyRandom {
public:
    explicit PyRandom(uint64_t seed);
    uint32_t genrand();
    uint64_t getrandbits(int k);           // 1 <= k <= 32
    uint64_t randbelow(uint64_t n);        // n >= 1
    long randint(long a, long b) { return a + (long)randbelow((uint64_t)(b - a + 1)); }

private:
    uint32_t mt_[624];
    int mti_ = 625;
};

}  // namespace wolfsymb::zt
