// Noncommutative algebras with relations (V1 §5.5).
//
// Elements are finite sums  c_w * w  of words w in the generators with
// coefficients c_w on the left: exact numbers in Q(i) (or F_p), or canonical
// rational functions of parameters. Relations become rewrite rules oriented
// by the degree-lexicographic word order:
//   - word rules  lhs -> rhs  on concrete generators (from relations), found
//     with an Aho-Corasick automaton;
//   - exchange templates for indexed families such as Virasoro modes L(m):
//     X Y -> lambda(X, Y) * Y X + R(X, Y) whenever X > Y (and X X -> ... for
//     anticommuting generators), instantiated on demand and cached;
//   - Ore generators that act on coefficients: x c = sigma(c) x + delta(c),
//     with sigma a shift of one parameter (S f(u) = f(u + i) S) and delta
//     zero or d/du.
// Reduction always rewrites the largest pending word first, so each word is
// reduced once. Confluence (uniqueness of normal forms) is checked on all
// critical overlaps up to a degree bound and, for families, on a window of
// labels; a bounded Knuth-Bendix completion can add the missing rules.
#pragma once

#include <map>
#include <memory>
#include <array>
#include <atomic>
#include <mutex>
#include <shared_mutex>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "expr/expr.hpp"
#include "io/facet.hpp"

namespace wolfsymb {

using Word = std::vector<uint32_t>;

// A coefficient: numeric (expr empty) or a canonical rational function.
struct Coef {
    Num num;
    Expr expr;
    Coef() : num(0) {}
    explicit Coef(Num n) : num(std::move(n)) {}
    bool symbolic() const { return (bool)expr; }
};

using Terms = std::vector<std::pair<Word, Coef>>;  // sorted by decreasing word, nonzero coefficients

// A letter of a template word: a family and label expressions (pattern
// variables allowed).
struct TLetter {
    int family;
    std::vector<Expr> labels;
};
struct TTerm {
    Expr coeff;
    std::vector<TLetter> word;
};
using TElem = std::vector<TTerm>;

struct NCFailure {
    Word word;
    Terms first, second;  // two different normal forms of `word`
};

class QuotientRing;

struct ConfluenceReport {
    bool confluent = true;
    long checked = 0;                // critical words examined
    std::vector<NCFailure> failures; // up to a limit
    std::vector<std::pair<Word, Terms>> added;  // rules added by completion
    bool complete = true;            // false when bounds cut the check short
};

class NCAlgebra {
public:
    struct Family {
        std::string name;
        int nlabels = 0;  // 0: a single named generator
    };

    NCAlgebra(Context* ctx, std::vector<Family> families, long characteristic = 0);
    ~NCAlgebra();
    NCAlgebra(const NCAlgebra&) = delete;
    NCAlgebra& operator=(const NCAlgebra&) = delete;

    Context* ctx() const { return ctx_; }
    long characteristic() const { return p_; }
    const std::vector<Family>& families() const { return families_; }
    int family_index(const std::string& name) const;  // -1 if unknown

    // ---- generators
    uint32_t gen(int family, const std::vector<long>& labels) const;
    Expr atom(uint32_t g) const;
    int family_of(uint32_t g) const;
    std::vector<long> labels_of(uint32_t g) const;
    int compare_gen(uint32_t a, uint32_t b) const;
    int compare_words(const Word& a, const Word& b) const;  // degree-lexicographic

    // ---- relations (set up before elements are used)
    // Parse relation text (FacetIR surface, or Mathematica with **):
    //   comm(X, Y) = R,  anticomm(X, Y) = R,  X*Y = lambda*Y*X + R
    // (exchange relations; X, Y generators, possibly with pattern labels such
    // as L(m)), or any  lhs = rhs  /  expr  on concrete generators.
    void add_relation_text(const std::string& text, const std::string& dialect = "surface");
    void add_relation(const Terms& rel);  // rel = 0, oriented by its leading word
    void add_exchange(int fx, std::vector<Expr> vx, int fy, std::vector<Expr> vy, Expr lambda, TElem rest);
    // Ore data for a family: x c = sigma(c) x + delta(c) with sigma: var -> var + shift
    // (shift may be empty: identity) and delta = d/dvar when `derivation`.
    void set_ore(int family, Expr var, Expr shift, bool derivation);
    bool has_ore() const { return !ore_.empty(); }
    // Coefficients reduced modulo a commutative quotient ring (for example
    // Zhukovsky variables as coefficients of shift operators).
    void set_coefficient_ring(std::shared_ptr<const class QuotientRing> ring);

    // Bounded confluence check, optionally with completion (adds word rules).
    ConfluenceReport check_confluence(int max_degree, long label_range, bool complete, int max_new_rules);

    // The exchange templates, for symbolic analysis: per (family of X, family of Y), in
    // matching order, X(vx) Y(vy) = lambda Y X + rest (labels and coefficients as expressions).
    struct ExchangeView {
        int fx, fy;
        std::vector<Expr> vx, vy;
        Expr lambda;
        std::vector<std::pair<Expr, std::vector<std::pair<int, std::vector<Expr>>>>> rest;
    };
    std::vector<ExchangeView> exchange_templates() const;
    size_t word_rule_count() const { return rules_.size(); }

    // ---- arithmetic (results are normal forms)
    Terms reduce(Terms t) const;
    Terms add(const Terms& a, const Terms& b) const;
    Terms neg(const Terms& a) const;
    Terms scale(const Coef& c, const Terms& a) const;     // c * a (c on the left)
    Terms mul(const Terms& a, const Terms& b) const;
    Terms pow(const Terms& a, long k) const;
    Terms commutator(const Terms& a, const Terms& b) const;
    Terms generator(uint32_t g) const;
    Terms scalar(const Expr& c) const;

    // ---- conversion
    Expr to_expr(const Terms& t) const;            // sum of coefficient * ncmul(atoms)
    Terms from_expr(const Expr& e) const;
    Terms parse(const std::string& text, const std::string& dialect = "surface") const;
    std::string to_text(const Terms& t, const std::string& dialect = "surface") const;

    // ---- coefficients
    Coef coef(const Expr& e) const;
    Expr coef_expr(const Coef& c) const;
    bool coef_zero(const Coef& c) const;
    Coef cadd(const Coef& a, const Coef& b) const;
    Coef cmul(const Coef& a, const Coef& b) const;
    Coef cneg(const Coef& a) const;
    Coef cinv(const Coef& a) const;

    size_t rule_count() const { return rules_.size(); }
    std::vector<std::pair<Word, Terms>> rules() const;

private:
    struct WordRule {
        Word lhs;
        Terms rhs;
    };
    struct Exchange {
        std::vector<Expr> vx, vy;  // pattern variables bound to X's and Y's labels
        Expr lambda;               // X Y = lambda Y X + rest
        TElem rest;
    };
    struct Ore {
        Expr var, shift;
        bool derivation = false;
    };
    struct Match {
        size_t pos = 0, len = 0;
        const Terms* rhs = nullptr;
    };

    // Generator registry (mutable: family generators are created on demand).
    struct GenInfo {
        int family;
        std::vector<long> labels;
        Expr atom;
    };

    std::optional<Match> find_match(const Word& w) const;
    std::vector<Match> all_matches(const Word& w) const;
    const Terms* exchange_rhs(uint32_t x, uint32_t y) const;  // nullptr if no rule applies
    Terms rewrite(const Word& w, const Coef& c, const Match& m) const;
    // w * c as a sum of coefficient-left terms (Ore generators act on c).
    Terms commute(const Word& w, const Coef& c) const;
    bool central(const Coef& c) const;
    void refresh_ring_dependents();
    Expr ring_dependent(const Expr& e, const Expr& var) const;
    void check_ring_free(const Expr& e, const Expr& var) const;
    Coef sigma(const Ore& o, const Coef& c) const;
    Coef delta(const Ore& o, const Coef& c) const;
    Terms instantiate(const TElem& t, const ExprMap<Expr>& binding) const;
    Terms free_mul(const Terms& a, const Terms& b) const;  // concatenation, no rules
    void rebuild_automaton();
    TElem parse_tree(const facet::Ref& r, bool allow_patterns) const;
    Terms combine(std::map<Word, Coef, std::function<bool(const Word&, const Word&)>>& m) const;
    Terms reduce_serial(const Terms& t) const;
    Coef reduce_mod(const Num& n) const;

    Context* ctx_;
    std::vector<Family> families_;
    std::unordered_map<std::string, int> family_index_;
    long p_ = 0;

    // Generators: records are created under mu_ and never move, so they are
    // read without locking (chunks of 1024, published before their id).
    static constexpr size_t kChunk = 1024, kChunks = 4096;
    const GenInfo& info(uint32_t g) const { return chunks_[g / kChunk].load(std::memory_order_acquire)[g % kChunk]; }
    mutable std::mutex mu_;
    mutable std::array<std::atomic<GenInfo*>, kChunks> chunks_{};
    mutable std::atomic<uint32_t> ngens_{0};
    mutable std::map<std::pair<int, std::vector<long>>, uint32_t> gen_index_;
    mutable std::shared_mutex cache_mu_;
    std::atomic<uint64_t> cache_generation_{0};
    uint64_t instance_id_ = 0;  // unique per algebra (addresses can be reused)  // bumped when rules change (thread-local caches check it)

    std::vector<WordRule> rules_;
    std::map<std::pair<int, int>, std::vector<Exchange>> exchanges_;  // first matching wins
    mutable std::unordered_map<uint64_t, std::optional<Terms>> exchange_cache_;
    std::unordered_map<int, Ore> ore_;
    std::shared_ptr<const class QuotientRing> coeff_ring_;
    // Per Ore variable: the coefficient-ring generators that are algebraic functions of it.
    ExprMap<std::vector<Expr>> ring_dependents_;

    // Aho-Corasick automaton over word-rule left-hand sides.
    struct ACNode {
        std::map<uint32_t, int> next;
        int fail = 0;
        std::vector<int> out;  // rule indices ending here
    };
    std::vector<ACNode> ac_;
};

}  // namespace wolfsymb
