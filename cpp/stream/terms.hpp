// Term streams (open-items plan, track A, step A2; V1 §5.7, PLAN-V4 C10/M4).
//
// A large sum as a flat list of terms: a coefficient in Q(i) and a sparse monomial, the (atom id, exponent) pairs of
// the atoms the term actually has, packed one per 64-bit word and sorted by atom. Atoms are what expand() treats as
// generators (symbols, constants, calls, radicals and other non-integer powers, 1/(sum)); exponents are integers,
// negative ones allowed. The dense FLINT representation stores an exponent for every generator in every term, so
// a product over thousands of atoms costs kilobytes per term; here a term costs its own atoms only (FORM's layout).
//
// Equal monomials are merged through a hash table while terms are produced (multiplication, powers, sums), so the
// working set is the result plus one operand. The result is converted back to an expression in L0 form, identical to
// expand()'s (checked by digests in tests/unit/test_term_streams.py and tests/benchmarks/b10_terms.py).
#pragma once

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb::stream {

struct Terms {
    std::vector<Num> coeff;        // one per term
    std::vector<uint32_t> off;     // term t's monomial is words[off[t], off[t + 1])
    std::vector<uint64_t> words;   // (atom id << 32) | uint32(exponent), sorted by atom id
    Terms() { off.push_back(0); }
    size_t size() const { return coeff.size(); }
    size_t bytes() const;          // memory held by the term storage (coefficient limbs approximated)
};

struct StreamStats {
    size_t atoms = 0, terms = 0, peak_terms = 0, products = 0, bytes = 0;
    double seconds_streams = 0, seconds_output = 0;   // building the terms, converting them to an expression
};

// Expands an expression through term streams. The same result as expand() (L0 form) for every input.
class Expander {
public:
    explicit Expander(Context* ctx) : ctx_(ctx) {}
    Terms from_expr(const Expr& e);
    Terms mul(const Terms& a, const Terms& b);
    Terms pow(const Terms& a, unsigned long k);
    Terms add(std::vector<Terms> parts);
    Expr to_expr(const Terms& t) const;
    const StreamStats& stats() const { return stats_; }
    const std::vector<Expr>& atoms() const { return atoms_; }
    uint32_t atom(const Expr& a);

private:
    Terms single(const Num& c, uint32_t atom_id, long exp) const;
    Expr to_expr_direct(const Terms& t) const;
    Terms number(const Num& c) const;
    Context* ctx_;
    std::vector<Expr> atoms_;
    std::unordered_map<const Node*, uint32_t> ids_;
    StreamStats stats_;
};

// expand() through term streams; stats (if given) receives the counts and the peak term storage.
Expr stream_expand(const Expr& e, StreamStats* stats = nullptr);

// A4: the expansion written to a file, one term per line ("text": FacetIR surface; "mathematica": InputForm),
// holding at most about memory_limit bytes of result terms in memory: past it, the terms collected so far are
// sorted and written to a run file in spill_dir, and the runs are merged (equal monomials added) into the output.
// The final multiplication of the expression (or each summand of a top-level sum) is the one streamed; its
// factors are expanded in memory first.
struct SpillResult {
    size_t terms = 0, runs = 0, spilled_terms = 0, peak_bytes = 0, atoms = 0;
};
SpillResult expand_to_file(const Expr& e, const std::string& path, size_t memory_limit, const std::string& spill_dir,
                           const std::string& format = "text");

}  // namespace wolfsymb::stream
