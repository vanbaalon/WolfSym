// Deterministic, schema-versioned binary serialisation (catalogue 097/098).
//
// Layout (CBOR, RFC 8949, definite lengths, canonical key order):
//   {"format": "wolfsymb", "schema": 1,
//    "context": {"characteristic": 0, "conventions": {...}},
//    "nodes": [node...], "root": index}
// Nodes are listed in post-order, so every child index is smaller than its
// parent's: sharing is preserved and decoding needs no recursion.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "expr/expr.hpp"

namespace wolfsymb {

constexpr int kSchemaVersion = 1;

std::string serialize(const Expr& e);
// Validates everything, re-applies L0 through the builders and never executes
// code. `ctx` overrides the stored context when non-null.
Expr deserialize(const std::string& bytes, Context* ctx = nullptr, size_t max_bytes = 256u << 20);

}  // namespace wolfsymb
