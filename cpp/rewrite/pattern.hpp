// Patterns, matching and rewriting on the hash-consed DAG (core plan C9, PLAN-V4 catalogue 080-088).
//
// Design (also the contract for the e-graph matcher of C9 part 2)
//  * A Pat is an immutable tree: Lit (an Expr, compared by pointer), Blank (one expression, with an optional
//    Constraint: structural kind, call head, numeric/sign type, or a callback), Seq (a run of arguments, min 0
//    or 1), Call (head + argument patterns, ordered, Seq allowed), Add and Mul (orderless and flat: the
//    arguments are matched against the "term view" of the subject), Pow, and Cond (a callback on the bindings
//    made so far). Variables are names; a Pattern interns them into slots. A name used twice must bind
//    structurally equal values (pointer equality on the DAG). The empty name binds nothing.
//  * The term view of a sum is its constant (if nonzero) followed by coeff*term for each term; of a product its
//    coefficient (if not 1) followed by its factors; so `2*x_` matches 2*sin(y) as coeff 2, factor sin(y).
//    In an Add/Mul pattern the non-Seq arguments are assigned to distinct terms in every possible way
//    (increasing term index, deterministic), the leftover terms go to the Seq variables (all distributions),
//    and when the pattern has no Seq its last Blank argument (the arguments are orderless) absorbs the leftover (at least one term) as
//    their sum or product. Otherwise the leftover must be empty (write `rest___` for "and other terms").
//  * Matching is continuation-passing: for_each_match calls a visitor with the Bindings for every match in a
//    fixed order and stops as soon as the visitor returns false. Nothing is materialised, so "first match" and
//    "first match satisfying a condition" cost what they need (lazy and deterministic).
//  * The matcher touches the subject only through five operations: kind/head test, argument list, term view,
//    equality (pointer equality), constraint tests. An e-graph matcher reuses Pat, Pattern, Bindings, Rule and
//    instantiate() unchanged and replaces the subject type Expr by an e-class id: "argument list" and "term
//    view" become one choice point over the e-nodes of the class (each e-node of the right kind yields its
//    children as candidate e-classes), equality becomes find(a) == find(b), and a binding stores an e-class.
//    The continuation structure is already a search over choice points, so only the leaf operations change.
//  * Rewriting: rewrite() is ReplaceAll (outermost first, first rule in list order whose first satisfying
//    match fires, the result is not searched again); rewrite_fixpoint() is ReplaceRepeated with a seen-set of
//    DAG nodes for cycle detection and a step budget; both raise ReplacementLimitError (E_REPLACE_LIMIT).
//    Results are memoised per hash-consed node, valid because rules and callbacks must be pure.
#pragma once

#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "core/error.hpp"
#include "expr/expr.hpp"

namespace wolfsymb {

// Repeated replacement did not reach a fixed point (a cycle, or the step budget was exhausted).
struct ReplacementLimitError : Error {
    explicit ReplacementLimitError(const std::string& msg) : Error("ReplacementLimitError", "E_REPLACE_LIMIT", msg) {}
};

namespace rw {

enum class PKind : uint8_t { Lit, Blank, Seq, Call, Add, Mul, Pow, Cond };

// Numeric or sign type of a blank, decided by exact predicates on the subject.
enum class Type : uint8_t {
    Any, Integer, Rational /* real rational number */, Real /* known real (is_known_real) */, Number, Positive,
    Negative, Nonnegative, Nonzero, Symbol, Atom /* number, constant or symbol */, NonNumber
};
const char* type_name(Type t);
std::optional<Type> type_from_name(const std::string& s);  // "integer", "rational", "positive", ...

struct Constraint {
    Type type = Type::Any;
    std::optional<Kind> kind;                  // structural kind of the subject
    const Head* head = nullptr;                // the subject is a call of this head
    std::string head_name;                     // ... or a call of any arity with this name
    std::function<bool(const Expr&)> test;     // extra callback (must be pure)
    bool trivial() const { return type == Type::Any && !kind && !head && head_name.empty() && !test; }
};
bool satisfies(const Constraint& c, const Expr& e);

class Bindings;
using CondFn = std::function<bool(const Bindings&)>;

struct Pat;
using PatPtr = std::shared_ptr<const Pat>;

struct Pat {
    PKind kind = PKind::Lit;
    Expr lit;                    // Lit
    std::string name;            // Blank, Seq ("" binds nothing)
    int slot = -1;               // set by Pattern
    Constraint con;              // Blank; Seq: applies to every element
    int min_len = 1;             // Seq: 0 or 1
    const Head* head = nullptr;  // Call: this head, or (head null) any non-derivative head named head_name
    std::string head_name;
    std::vector<PatPtr> args;    // Call, Add, Mul, Pow (2), Cond (1)
    CondFn cond;                 // Cond
    // Add, Mul (set by Pattern): indices into args of the fixed arguments, the sequences, and the blank that
    // absorbs the leftover terms (-1: none). Precomputed so a match allocates nothing for them.
    std::vector<int> ac_fixed, ac_seqs;
    int ac_absorber = -1;
};

// Builders.
PatPtr p_lit(const Expr& e);
PatPtr p_blank(const std::string& name, Constraint c = {});
PatPtr p_seq(const std::string& name, int min_len = 1, Constraint c = {});
PatPtr p_call(const Head* head, std::vector<PatPtr> args);
// A call whose head is given by name only (any arity); needed when the arguments include sequences.
PatPtr p_call_named(const std::string& head_name, std::vector<PatPtr> args);
PatPtr p_add(std::vector<PatPtr> args);
PatPtr p_mul(std::vector<PatPtr> args);
PatPtr p_pow(PatPtr base, PatPtr exp);
PatPtr p_cond(PatPtr p, CondFn cond);

// What a variable symbol of an expression stands for in pattern_from_expr.
struct VarSpec {
    bool is_seq = false;
    int min_len = 1;
    Constraint con;
};
// Convert an expression to a pattern: the symbols in `vars` (by name) become blanks or sequences, everything
// else is literal; sums, products, powers and calls keep their structure.
PatPtr pattern_from_expr(const Expr& e, const std::vector<std::pair<std::string, VarSpec>>& vars);

// The arguments of a sum or product as the matcher sees them (see the module comment).
std::vector<Expr> term_view(const Expr& e);

// A value bound to a variable: one expression, or a sequence (a run of call arguments, or the terms of a sum
// or product taken by a sequence variable; `ac` says which, so a sequence used where one expression is
// needed becomes that sum or product).
struct Binding {
    bool bound = false;
    bool is_seq = false;
    std::optional<Kind> ac;
    Expr one;
    std::vector<Expr> items;
};

class Pattern;

class Bindings {
public:
    Bindings() = default;
    explicit Bindings(std::shared_ptr<const std::vector<std::string>> names)
        : names_(std::move(names)), slots_(names_->size()) {}
    size_t size() const { return slots_.size(); }
    const std::vector<std::string>& names() const { return *names_; }
    const Binding& slot(size_t i) const { return slots_[i]; }
    Binding& slot(size_t i) { return slots_[i]; }
    const Binding* find(const std::string& name) const;
    // The single expression a variable stands for (a sequence is combined as sum or product); throws if unbound.
    Expr value(const std::string& name, Context* ctx) const;
    // The list of expressions (one-element for a single value).
    std::vector<Expr> values(const std::string& name) const;

private:
    std::shared_ptr<const std::vector<std::string>> names_;
    std::vector<Binding> slots_;
};

// A compiled pattern: the tree with variable slots.
class Pattern {
public:
    Pattern() = default;
    explicit Pattern(const PatPtr& root);  // throws std::invalid_argument for a misplaced sequence
    // A template compiled against the variables of `scope` (unknown names throw std::invalid_argument).
    static Pattern in_scope(const PatPtr& root, const Pattern& scope);
    const PatPtr& root() const { return root_; }
    const std::vector<std::string>& names() const { return *names_; }
    std::shared_ptr<const std::vector<std::string>> names_ptr() const { return names_; }

private:
    PatPtr root_;
    std::shared_ptr<const std::vector<std::string>> names_;
};

// Visit every match of `p` against `e` in a fixed order; stop when the visitor returns false. Returns false
// when stopped by the visitor, true when the enumeration was exhausted.
bool for_each_match(const Pattern& p, const Expr& e, const std::function<bool(const Bindings&)>& visit);
std::optional<Bindings> first_match(const Pattern& p, const Expr& e);
std::vector<Bindings> all_matches(const Pattern& p, const Expr& e, size_t limit = 0);

// Build the expression a template stands for (L0 applied by the builders); a sequence variable in an argument
// list of a call, sum or product is spliced. Template variables must occur in `lhs`.
Expr instantiate(const Pattern& tmpl, const Bindings& b, Context* ctx);

// ---------------------------------------------------------------- rules and rewriting

using RhsFn = std::function<Expr(const Bindings&, Context*)>;

struct Rule {
    Pattern lhs;
    Pattern rhs;       // a template over lhs's variables (used when fn is empty)
    RhsFn fn;          // computed right-hand side (must be pure)
    CondFn cond;       // evaluated on each match; a false result tries the next match
    std::string name;
};

// rhs variables are resolved against lhs's variable table (unknown names throw std::invalid_argument).
Rule make_rule(const PatPtr& lhs, const PatPtr& rhs, CondFn cond = {}, const std::string& name = "");
Rule make_rule_fn(const PatPtr& lhs, RhsFn fn, CondFn cond = {}, const std::string& name = "");

struct RewriteStats {
    size_t steps = 0;         // passes over the expression
    size_t applications = 0;  // rule firings
};

// ReplaceAll: outermost first, rules tried in list order at each node (the first whose first condition-
// satisfying match exists fires), a replaced node is not searched again. Sums and products are visited
// through their term views (so 2*x inside a sum is a node) and rebuilt with the L0 builders.
Expr rewrite(const Expr& e, const std::vector<Rule>& rules, RewriteStats* stats = nullptr);

// ReplaceRepeated: rewrite until the result is unchanged. Throws ReplacementLimitError on a cycle (the
// message gives its length) and when max_steps passes did not reach a fixed point.
Expr rewrite_fixpoint(const Expr& e, const std::vector<Rule>& rules, size_t max_steps = 65536,
                      RewriteStats* stats = nullptr);

// The same over an array of rules (no copies; the rules must outlive the call). Only the rules whose left-hand side
// root can match a node (its kind, its call head) are tried there, in list order: the result is that of trying all.
Expr rewrite(const Rule* const* rules, size_t n, const Expr& e, RewriteStats* stats = nullptr);
Expr rewrite_fixpoint(const Rule* const* rules, size_t n, const Expr& e, size_t max_steps = 65536,
                      RewriteStats* stats = nullptr);

}  // namespace rw
}  // namespace wolfsymb
