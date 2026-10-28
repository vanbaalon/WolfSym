// The simplification rule database driven from C++ (port of simprules.apply_rules and simpsearch.rule_moves, core
// plan §9j, W10-1).
//
// The rules stay data: their text lives in python/wolfsymb/simprules_data.py and the head index in the generated
// simprules_index.py. The database is filled from them at run time (RuleIndex at construction, each rule's parsed
// sides through a loader on first use), so rules added to the data flow in without code changes. A rule compiles to
// the same engine rule as simprules._build (pattern_from_expr over its variables, a `rest` sequence for sum and
// product left sides), with its right side, leaf-count budget and side conditions evaluated natively; the
// conditions are decided by the active Oracle (simprules.holds), the variable types too.
#pragma once

#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <tuple>
#include <vector>

#include "expr/expr.hpp"
#include "rewrite/pattern.hpp"
#include "simplify/oracle.hpp"
#include "simplify/profile.hpp"

namespace wolfsymb::simp {

// One database entry as simprules parses it (_parse_rule): the left side, the variables, the types, the cost, the
// right side (an expression, or a function name "fn:...") and the side condition (alternatives of predicates).
struct RuleText {
    std::string name;
    Expr lhs;
    std::vector<std::string> vars;      // the pattern variables (spec["vars"])
    std::vector<std::string> sub_vars;  // the variables substituted into rhs/when (the parsed rule's spec["vars"])
    std::vector<std::pair<std::string, std::string>> types;  // var -> real|integer|positive|...|even|literalinteger
    long cost = 0;
    std::string fn;                     // "minusOneShift", ... (spec rhs "fn:name"); empty: rhs is an expression
    bool has_when = false;
    // filled by the second loader call (the reference parses them on the first match)
    bool full = false;
    Expr rhs;
    std::vector<std::vector<Expr>> when;
};

// The static index (simprules_index / simprules.rule_table_data).
struct RuleIndex {
    std::vector<std::string> triggers;
    // per list (0 RULES, 1 EXPANDING): left-side heads and right-side heads of each rule
    std::vector<std::pair<std::vector<std::string>, std::vector<std::string>>> heads[2];
    size_t n_moves = 0;
    std::vector<std::string> table_names;  // table index k (RULES, EXPANDING, MOVES) -> rule name
    std::map<std::string, std::vector<int>> by_head;
    std::map<std::string, std::vector<int>> by_kind;
    std::vector<std::tuple<int, std::vector<std::string>, std::vector<std::string>>> sat;
};

// loader(which, i, full): which 0 RULES, 1 EXPANDING, 2 MOVES; full=false fills name/lhs/vars/types/cost/fn/has_when,
// full=true also rhs/when (into the same object).
using RuleLoader = std::function<void(int which, int i, bool full, RuleText& out)>;

class RuleDb {
public:
    RuleDb(RuleIndex ix, RuleLoader loader);

    // The compiled engine rule of entry i of list `which` (expanding: no leaf-count test), built on first use.
    const rw::Rule* rule(int which, int i);
    // Table index k over RULES, EXPANDING, MOVES.
    const rw::Rule* table_rule(int k);
    const std::string& table_name(int k) const { return ix_.table_names.at(k); }
    size_t size(int which) const { return which == 2 ? ix_.n_moves : ix_.heads[which].size(); }

    // _relevant(e): a trigger head, a power of a power, (-1)^..., or a square root of a sum or product.
    bool relevant(const Expr& e);
    // _indexed_raw(e, which, heads): the rules of `which` whose left heads are available (closure over produced
    // heads), in database order.
    const std::vector<const rw::Rule*>& indexed(int which, const HeadSet* heads);
    // simpsearch._sat_rules / _site_rules over the table.
    const std::vector<const rw::Rule*>& sat_rules(const HeadSet* heads);
    const std::vector<int>& site_rules(Kind kind, const HeadSet* heads);

    const HeadSet* triggers() const { return triggers_; }

private:
    rw::Rule build(int which, int i);

    RuleIndex ix_;
    RuleLoader loader_;
    const HeadSet* triggers_;
    std::vector<std::pair<const HeadSet*, const HeadSet*>> heads_[2];
    std::vector<std::tuple<int, const HeadSet*, const HeadSet*>> sat_;
    std::map<uint32_t, std::vector<int>> by_head_;   // name id -> table indices
    std::map<int, std::vector<int>> by_kind_;        // (int)Kind -> table indices
    std::vector<std::unique_ptr<rw::Rule>> compiled_[3];
    std::vector<std::shared_ptr<RuleText>> texts_[3];
    std::map<std::pair<int, const HeadSet*>, std::vector<const rw::Rule*>> indexed_;
    std::map<const HeadSet*, std::vector<const rw::Rule*>> sat_subsets_;
    std::map<std::pair<int, const HeadSet*>, std::vector<int>> sites_;
    std::recursive_mutex mu_;
};

// The process-wide database (set by the bindings from the Python data; replaced when the data changes size).
void set_rule_db(std::shared_ptr<RuleDb> db);
std::shared_ptr<RuleDb> rule_db();  // throws std::logic_error when none is set

// simprules.apply_rules(e, facts) with the oracle bound: shift_reduce (hook), the ordinary rules to a fixpoint, the
// atan folding, the expanding rules kept when the whole shrinks, and the contiguous relations (hook).
Expr apply_rules(const Expr& e, Oracle& oracle);

// simprules._atan_linear: sums of integer multiples of arctangents of rationals that add up to a multiple of pi/4.
Expr atan_linear(const Expr& e);

// simpsearch.rule_moves(e, facts, lim): successor expressions by one rule at one subexpression, in a fixed order.
std::vector<std::pair<std::string, Expr>> rule_moves(const Expr& e, Oracle& oracle, long max_moves);

}  // namespace wolfsymb::simp
