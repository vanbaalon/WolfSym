// FacetIR projections (https://github.com/vanbaalon/facet-ir, docs/spec.md).
//
// WolfSymb's text syntax is FacetIR: a generic tree of atoms (Sym, Int, Rat,
// Real, Str) and compounds (head, args, sorted attributes), with Surface,
// Strict, Core and Object projections that read and write it, plus LaTeX
// (write-only). This file implements those projections for the generic tree;
// io/lower.hpp maps between the tree and WolfSymb expressions.
//
// Implemented from the published specification, not from FacetIR's source.
#pragma once

#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace wolfsymb::facet {

enum class Tag { Sym, Int, Rat, Real, Str, Compound };

struct Node;
using Ref = std::shared_ptr<const Node>;

struct Node {
    Tag tag = Tag::Sym;
    std::string text;  // atom value, or the head of a compound
    std::vector<Ref> args;
    std::vector<std::pair<std::string, Ref>> attrs;  // sorted by key, unique

    bool is_compound() const { return tag == Tag::Compound; }
    bool is(const char* head) const { return tag == Tag::Compound && text == head; }
};

Ref sym(std::string name);
Ref integer(std::string value);  // optional leading '-'
Ref rat(std::string value);      // "n/d" with d > 0
Ref real(std::string value);
Ref str(std::string value);
Ref compound(std::string head, std::vector<Ref> args = {},
             std::vector<std::pair<std::string, Ref>> attrs = {});

bool same_tree(const Ref& a, const Ref& b);

// Readers throw ParseError with a position on malformed input.
Ref read_surface(const std::string& input);
Ref read_strict(const std::string& input);
Ref read_core(const std::string& input);
Ref read_object(const std::string& input);

std::string print_surface(const Ref& r);
std::string print_strict(const Ref& r);
std::string print_core(const Ref& r);
std::string print_object(const Ref& r);
std::string print_latex(const Ref& r);

// Algebraic-number objects root(k, c0, ..., cn) (integer arguments only) print as root(x^5 - x + 1, 1): the
// polynomial in a placeholder variable, then the index. The placeholder is the first of x, y, z, t, u, v, w, x1, ...
// that is not a symbol anywhere in the printed tree.
bool is_root_call(const Ref& r);
std::string root_placeholder(const Ref& tree);
std::string root_poly_text(const Ref& call, const std::string& var, bool latex = false);

}  // namespace wolfsymb::facet
