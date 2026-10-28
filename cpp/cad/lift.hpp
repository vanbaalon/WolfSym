// Lifting phase of cylindrical algebraic decomposition (core plan C5b; python/wolfsymb/cad.py builds the projection
// and formats the output). The sample points follow A. Strzebonski, "Cylindrical algebraic decomposition using
// validated numerics", J. Symbolic Comput. 41 (2006): a coordinate is a rational number, an exact real algebraic
// number (FLINT qqbar), or a *validated numeric* root: an Arb ball that provably isolates the given real root of the
// stack polynomial and that is refined on demand by recomputing the stack at a higher precision.
//
// Over a sample with rational coordinates a stack is exact (integer factorisation, certified real-root isolation).
// Over an algebraic sample the stack polynomials have ball coefficients; their real roots are isolated by
// acb_poly_find_roots with the Newton inclusion test and a conjugate-symmetry test for reality, and every decision
// that numerics cannot prove is taken from exact knowledge carried by the projection: a projection factor vanishes
// at a sample point exactly when its key is in the sample's zero set (a section records every polynomial that
// vanishes there). So the discriminant of p tells whether p has a multiple root and the resultant of p and q whether
// they share one. A unique double root, or a unique common root, is located from the first subresultant S_1, whose
// leading coefficient is proved nonzero by ball arithmetic (gcd of degree one; such a root is real). Other
// degenerate stacks go to an exact callback (python: Trager norms over qqbar).
#pragma once

#include <flint/arb.h>
#include <flint/fmpq.h>
#include <flint/fmpz.h>
#include <flint/qqbar.h>

#include <deque>
#include <functional>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "core/error.hpp"

namespace wolfsymb::cad {

struct Fz {
    fmpz_t v;
    Fz() { fmpz_init(v); }
    Fz(const Fz& o) { fmpz_init(v); fmpz_set(v, o.v); }
    Fz& operator=(const Fz& o) { fmpz_set(v, o.v); return *this; }
    ~Fz() { fmpz_clear(v); }
};
struct Fq {
    fmpq_t v;
    Fq() { fmpq_init(v); }
    Fq(const Fq& o) { fmpq_init(v); fmpq_set(v, o.v); }
    Fq& operator=(const Fq& o) { fmpq_set(v, o.v); return *this; }
    ~Fq() { fmpq_clear(v); }
};
struct Ab {
    arb_t v;
    Ab() { arb_init(v); }
    Ab(const Ab& o) { arb_init(v); arb_set(v, o.v); }
    Ab& operator=(const Ab& o) { arb_set(v, o.v); return *this; }
    ~Ab() { arb_clear(v); }
};
struct Qb {
    qqbar_t v;
    Qb() { qqbar_init(v); }
    Qb(const Qb& o) { qqbar_init(v); qqbar_set(v, o.v); }
    Qb& operator=(const Qb& o) { qqbar_set(v, o.v); return *this; }
    ~Qb() { qqbar_clear(v); }
};

// A projection polynomial of level k (it involves x_k), given by the coefficients of x_k^j (j = 0..deg) as term lists
// over x_1..x_{k-1}. `cz[j]` lists the projection polynomials whose product (up to a constant) is coefficient j when
// that is known (the coefficient chain), `disc` the factors of the discriminant in x_k. `lifted` is false for the
// polynomials of the last level that an equational constraint leaves out of the lifting.
struct PolyInput {
    int level = 0;
    std::vector<std::vector<std::pair<std::vector<int>, std::string>>> coef;
    std::vector<std::optional<std::vector<int>>> cz;
    std::optional<std::vector<int>> disc;
    bool lifted = true;
};

// sign * prod factor^exponent  op  0, op: 0 <, 1 <=, 2 >, 3 >=, 4 ==, 5 !=.
struct AtomInput {
    int sign = 1;
    std::vector<std::pair<int, int>> factors;
    int op = 0;
};
// Formula tree node: type 0 and, 1 or (args: child nodes), 2 atom (args[0]), 3 constant (args[0] = 0 or 1).
struct TreeInput {
    int type = 3;
    std::vector<int> args;
};

// Exact roots of the stack polynomials over a node (for each polynomial: nullopt when it vanishes identically,
// else its real roots with multiplicities).
using ExactStackFn =
    std::function<std::vector<std::optional<std::vector<std::pair<Qb, int>>>>(int node, const std::vector<int>& polys)>;
using ExactSignFn = std::function<int(int node, int poly)>;
// The Lazard residue of a polynomial that vanishes identically over a node (D. Lazard, "An improved projection for
// cylindrical algebraic decomposition", 1994; S. McCallum and H. Hong, "On Lazard's valuation and CAD construction",
// arXiv 1501.06563): d^v1/dx_1^v1 ... d^v(k-1)/dx_(k-1)^v(k-1) of the polynomial, v the lex-least valuation at the
// sample, as terms over x_1..x_k with integer coefficients. At the sample it is the Lazard evaluation up to a
// constant factor; over a cell where the polynomial is Lazard delineable v is constant (S. McCallum, A. Parusinski
// and L. Paunescu, "Validity proof of Lazard's method for CAD construction", J. Symbolic Comput. 92, 2019), so its
// real roots describe the sections over the whole cell.
using LazardFn = std::function<std::vector<std::pair<std::vector<int>, std::string>>(int node, int poly)>;

// Thrown when the equational constraint vanishes identically over a cell of positive dimension (a curtain: the
// reduced projection is then not complete); the caller retries without the equational constraint.
struct NotWellOriented : UnsupportedDomainError {
    int poly;
    explicit NotWellOriented(int p) : UnsupportedDomainError("cad: not well oriented"), poly(p) {}
};

class Engine {
public:
    enum CoordKind { RAT = 0, EXACT = 1, NUM = 2 };

    struct Node {
        int parent = -1, level = 0;
        bool section = false;
        int ck = RAT;
        Fq q;
        Qb a;
        Ab ball;
        slong prec = 0;
        std::vector<std::pair<int, int>> refs;  // section: (poly, root number with multiplicity, from 1)
        std::vector<uint64_t> zeros;            // projection polynomials vanishing at the sample (cumulative)
        std::vector<std::pair<int, int>> subst; // stack polynomials nullified here -> their Lazard residues
        bool force_full = false;                // the equational constraint vanishes here: lift every polynomial
        int child0 = -1, nchild = -1;           // children (a stack) are consecutive; -1 = not lifted
        int truth = -1;
        bool rational = true;                   // every coordinate rational
        bool full = false;                      // the parent stack lifted every polynomial of this level
        int dim = 0;
        int method = -1;                        // how the children were computed (refinement recomputes them)
        slong stack_prec = 0;
        int nexact = 0, nnum = 0;               // coordinates that are exact irrational / validated numeric
    };

    Engine(int n, const std::vector<PolyInput>& polys, const std::vector<std::tuple<int, int, std::vector<int>>>& res,
           const std::vector<AtomInput>& atoms, const std::vector<TreeInput>& tree, const std::vector<int>& quant);

    ExactStackFn exact_stack;
    ExactSignFn exact_sign;
    LazardFn lazard;

    // every stack up to level m (with early: not above cells where the lower atoms decide the formula); leaves:
    // truth of the quantified rest
    void build(int m, bool early = true);
    bool decide_root();                        // no free variables
    std::vector<int> search(int want);         // true leaves, sectors first (lazy)
    std::vector<Fq> more_points(int leaf, int count);  // further rationals in the sector of a leaf (level n)
    int coef_sign(int node, int poly, int j);  // sign of coefficient j of poly at the sample of node
    int poly_sign(int node, int poly);         // sign of a projection polynomial at the sample of node
    bool make_exact(int node);                 // turn a validated numeric coordinate into an exact one
    int num_polys() const { return (int)polys_.size(); }
    // (level, terms over x_1..x_n) of polynomial i (Lazard residues are added during the lifting)
    std::pair<int, std::vector<std::pair<std::vector<int>, std::string>>> poly_terms(int i) const;

    int size() const { return (int)nodes_.size(); }
    const Node& node(int i) const { return nodes_.at(i); }
    long stat_numeric = 0, stat_nf = 0, stat_exact = 0, stat_rational = 0, stat_refine = 0, stat_callback_sign = 0,
         stat_lazard = 0;

private:
    struct Coef {
        std::vector<int> e;  // exponents, (level - 1) per term
        std::vector<Fz> c;
    };
    struct Poly {
        int level = 0, deg = 0;
        std::vector<Coef> coef;
        std::vector<char> czk;
        std::vector<std::vector<int>> cz;
        bool disck = false;
        std::vector<int> disc;
        bool lifted = true;
    };
    struct Entry {  // a real root of one stack polynomial
        Ab ball;
        int poly, mult;
    };
    struct Group {
        Ab ball;
        std::vector<std::pair<int, int>> members;  // (poly, multiplicity)
    };
    enum Status { OK, MORE, FALLBACK };
    enum Method { M_RATIONAL = 0, M_NUMERIC = 1, M_NF = 2, M_EXACT = 3 };

    int n_;
    std::deque<Poly> polys_;                   // a deque: Lazard residues are appended while references are held
    std::map<std::string, int> residues_;
    std::map<std::pair<int, int>, std::vector<int>> res_;
    std::vector<AtomInput> atoms_;
    std::vector<TreeInput> tree_;
    std::vector<int> quant_;
    std::vector<std::vector<int>> by_level_;
    int words_ = 1;
    std::deque<Node> nodes_;
    unsigned truth_calls_ = 0;

    bool is_zero_at(const Node& nd, int poly) const;
    bool any_zero(const Node& nd, const std::vector<int>& fs) const;
    void set_zero(Node& nd, int poly);
    std::vector<int> path(int id) const;
    void ensure_prec(int id, slong prec);
    void coord_ball(int id, slong prec);
    void eval_coef_q(fmpq_t out, const Coef& cf, const std::vector<int>& pth, int nv);
    void eval_coef_arb(arb_t out, const Coef& cf, const std::vector<int>& pth, int nv, slong prec);
    int coef_state(const Poly& p, int j, const Node& nd) const;  // 1 known zero, 0 known nonzero, -1 unknown
    std::vector<int> stack_polys(int id, bool& full);
    int lazard_residue(int id, int poly);
    void lift(int id);
    int compute_stack(int id, const std::vector<int>& ps, std::vector<Group>& groups, std::vector<int>& nullified,
                      std::vector<Qb>& vals, slong& prec);
    void rational_stack(int id, const std::vector<int>& ps, std::vector<Qb>& vals, std::vector<Group>& out,
                        std::vector<int>& nullified);
    Status numeric_stack(int id, const std::vector<int>& ps, slong prec, std::vector<Group>& out,
                         std::vector<int>& nullified, bool quick);
    struct Field;
    bool field_setup(int id, Field& fd);
    bool field_level(Field& fd, int l);
    bool field_levels(Field& fd);
    std::vector<const arb_struct*> field_balls(const Field& fd);
    void field_coef(const Field& fd, const std::vector<int>& pth, const Coef& cf, int nv, void* out);
    void field_split(Field& fd, slong prec);
    Status field_stack(int id, const std::vector<int>& ps, slong prec, std::vector<Group>& out,
                       std::vector<int>& nullified);
    int field_common_root(int a, int f);
    bool coef_balls(int poly, int node, slong prec, std::vector<Ab>& out, bool& fulldeg);
    int common_root_test(int a, int f);
    void exact_stack_groups(int id, const std::vector<int>& ps, std::vector<Qb>& vals, std::vector<Group>& out,
                            std::vector<int>& nullified);
    void make_children(int id, std::vector<Group>& groups, const std::vector<Qb>* exact,
                       const std::vector<int>& nullified, int method, slong prec, bool full);
    void refine_stack(int id, slong prec);
    void sector_sample(fmpq_t out, const Group* lo, const Group* hi);
    int truth_at(int id);
    int atom_sign(int id, const AtomInput& a);
    bool eval_tree(int id, int t, std::vector<int>& cache);
    bool decide(int id);
    int partial_truth(int id);
    void search_rec(int id, int want, std::vector<int>& out);
};

}  // namespace wolfsymb::cad
