#include "simplify/profile.hpp"

#include <algorithm>
#include <mutex>
#include <set>
#include <unordered_map>

#include "tools/tools.hpp"

namespace wolfsymb::simp {

// ---------------------------------------------------------------- head names and sets

namespace {

struct NameTable {
    std::mutex mu;
    std::unordered_map<std::string, uint32_t> ids;
    std::vector<const std::string*> names;
};
NameTable& name_table() {
    static NameTable* t = new NameTable();  // immortal (used from thread-local memos at exit)
    return *t;
}

struct SetLess {
    bool operator()(const HeadSet* a, const HeadSet* b) const { return a->ids < b->ids; }
};
struct SetTable {
    std::mutex mu;
    std::set<const HeadSet*, SetLess> sets;
};
SetTable& set_table() {
    static SetTable* t = new SetTable();
    return *t;
}

}  // namespace

uint32_t name_id(const std::string& name) {
    NameTable& t = name_table();
    std::lock_guard<std::mutex> lock(t.mu);
    auto it = t.ids.find(name);
    if (it != t.ids.end()) return it->second;
    uint32_t id = (uint32_t)t.names.size();
    auto ins = t.ids.emplace(name, id).first;
    t.names.push_back(&ins->first);
    return id;
}

const std::string& name_of(uint32_t id) {
    NameTable& t = name_table();
    std::lock_guard<std::mutex> lock(t.mu);
    return *t.names.at(id);
}

bool HeadSet::contains(uint32_t id) const { return std::binary_search(ids.begin(), ids.end(), id); }

bool HeadSet::disjoint(const HeadSet& o) const {
    auto a = ids.begin(), b = o.ids.begin();
    while (a != ids.end() && b != o.ids.end()) {
        if (*a == *b) return false;
        if (*a < *b) ++a;
        else ++b;
    }
    return true;
}

bool HeadSet::subset_of(const HeadSet& o) const { return std::includes(o.ids.begin(), o.ids.end(), ids.begin(), ids.end()); }

const HeadSet* intern_heads(std::vector<uint32_t> ids) {
    std::sort(ids.begin(), ids.end());
    ids.erase(std::unique(ids.begin(), ids.end()), ids.end());
    HeadSet probe{std::move(ids)};
    SetTable& t = set_table();
    std::lock_guard<std::mutex> lock(t.mu);
    auto it = t.sets.find(&probe);
    if (it != t.sets.end()) return *it;
    const HeadSet* s = new HeadSet(std::move(probe));  // immortal
    t.sets.insert(s);
    return s;
}

const HeadSet* heads_of_names(std::initializer_list<const char*> names) {
    std::vector<uint32_t> ids;
    for (const char* n : names) ids.push_back(name_id(n));
    return intern_heads(std::move(ids));
}

const HeadSet* heads_of_names(const std::vector<std::string>& names) {
    std::vector<uint32_t> ids;
    for (const std::string& n : names) ids.push_back(name_id(n));
    return intern_heads(std::move(ids));
}

const HeadSet* empty_heads() {
    static const HeadSet* e = intern_heads({});
    return e;
}

const HeadSet* union_heads(const HeadSet* a, const HeadSet* b) {
    if (a == b || b->empty()) return a;
    if (a->empty()) return b;
    std::vector<uint32_t> ids;
    std::set_union(a->ids.begin(), a->ids.end(), b->ids.begin(), b->ids.end(), std::back_inserter(ids));
    return intern_heads(std::move(ids));
}

// ---------------------------------------------------------------- small helpers

bool is_pi(const Expr& e) { return e.kind() == Kind::Constant && as<ConstantNode>(e).id == ConstantId::Pi; }

std::optional<Num> real_number(const Expr& e) {
    if (e.kind() != Kind::Number) return std::nullopt;
    const Num& v = num_of(e);
    if (!v.is_real()) return std::nullopt;
    return v;
}

bool is_half(const Num& q) {
    return q.is_real() && fmpz_is_one(fmpq_numref(q.re())) && fmpz_cmp_ui(fmpq_denref(q.re()), 2) == 0;
}

const std::string& call_name(const Expr& e) {
    static const std::string none;
    return e.kind() == Kind::Call ? as<CallNode>(e).head->name : none;
}

uint32_t call_name_id(const Expr& e) {
    if (e.kind() != Kind::Call) return UINT32_MAX;
    // the head's name id, kept per head (heads are immortal)
    thread_local std::unordered_map<const Head*, uint32_t>* cache = new std::unordered_map<const Head*, uint32_t>();
    const Head* h = as<CallNode>(e).head;
    auto it = cache->find(h);
    if (it != cache->end()) return it->second;
    uint32_t id = name_id(h->name);
    cache->emplace(h, id);
    return id;
}

// ---------------------------------------------------------------- per-call memos

namespace {

struct Memos {
    ExprMap<Profile> prof;
    ExprMap<std::vector<Expr>> args;
    ExprMap<std::pair<uint32_t, bool>> exp_flags;  // exponent -> (flags, has a real value)
};
Memos& memos() {
    thread_local Memos* m = new Memos();  // immortal: no destruction order at exit
    return *m;
}

bool is_atom(Kind k) { return k == Kind::Number || k == Kind::Symbol || k == Kind::Constant; }
bool is_inner(Kind k) { return k == Kind::Add || k == Kind::Mul || k == Kind::Pow || k == Kind::Call; }

bool is_minus_one(const Expr& e) { return e.kind() == Kind::Number && num_of(e).is_minus_one(); }

// (flags of a power with this exponent, its real value) (simprules._exp_flags_of)
uint32_t exp_flags(const Expr& ex, std::optional<Num>* value) {
    if (ex.kind() != Kind::Number) {
        if (value) value->reset();
        return F_NONINT_EXP;
    }
    const Num& v = num_of(ex);
    if (!v.is_real()) {
        if (value) value->reset();
        return F_NONINT_EXP | F_CPLX_EXP;
    }
    if (value) *value = v;
    return v.is_integer() ? 0u : (F_FRAC_EXP | F_NONINT_EXP);
}

}  // namespace

const std::vector<Expr>& args(const Expr& e) {
    Memos& m = memos();
    auto it = m.args.find(e);
    if (it != m.args.end()) return it->second;
    return m.args.emplace(e, args_view(e)).first->second;
}

namespace {
thread_local int g_stage_depth = 0;
}

StageScope::StageScope() {
    if (g_stage_depth++ == 0) {
        Memos& m = memos();
        if (m.args.size() > 50000 || m.prof.size() > 50000) {
            m.prof.clear();
            m.args.clear();
            m.exp_flags.clear();
        }
    }
}

StageScope::~StageScope() { --g_stage_depth; }

void clear_call_caches() {
    if (g_stage_depth > 0) return;   // a stage is running (a nested top-level call): keep what it refers to
    Memos& m = memos();
    m.prof.clear();
    m.args.clear();
    m.exp_flags.clear();
}

std::optional<Profile> profile(const Expr& e) {
    Memos& m = memos();
    {
        auto it = m.prof.find(e);
        if (it != m.prof.end()) return it->second;
    }
    const Kind k = e.kind();
    if (is_atom(k)) return Profile{empty_heads(), is_pi(e) ? (uint32_t)F_PI : 0u};
    if (!is_inner(k)) return std::nullopt;
    struct Frame {
        Expr x;
        bool expanded;
    };
    std::vector<Frame> stack;
    stack.push_back({e, false});
    while (!stack.empty()) {
        Frame f = std::move(stack.back());
        stack.pop_back();
        if (!f.expanded) {
            if (m.prof.count(f.x)) continue;
            stack.push_back({f.x, true});
            for (const Expr& a : args(f.x)) {
                const Kind ka = a.kind();
                if (is_inner(ka)) {
                    if (!m.prof.count(a)) stack.push_back({a, false});
                } else if (!is_atom(ka)) {
                    return std::nullopt;
                }
            }
            continue;
        }
        const Expr& x = f.x;
        const std::vector<Expr>& xs = args(x);
        uint32_t flags = 0;
        const HeadSet* hs = empty_heads();
        for (const Expr& a : xs) {
            auto it = m.prof.find(a);
            if (it != m.prof.end()) {
                hs = union_heads(hs, it->second.heads);
                flags |= it->second.flags;
            } else if (is_pi(a)) {
                flags |= F_PI;
            }
        }
        const Kind kx = x.kind();
        if (kx == Kind::Pow) {
            const Expr& b = xs[0];
            std::optional<Num> q;
            flags |= exp_flags(xs[1], &q);
            const Kind bk = b.kind();
            const bool half = q && is_half(*q);
            if (bk == Kind::Pow) {
                flags |= F_POW_BASE_POW;
                if (half) flags |= F_HALF_OF_POW;
            } else if (bk == Kind::Mul) {
                flags |= F_POW_BASE_MUL;
                if (half) flags |= F_HALF_OF_SUM;
            } else if (bk == Kind::Add) {
                if (half) flags |= F_HALF_OF_SUM;
            } else if (is_minus_one(b)) {
                flags |= F_POW_BASE_NEG1;
            }
        } else if (kx == Kind::Mul) {
            int npow = 0;
            for (const Expr& a : xs) {
                if (a.kind() != Kind::Pow) continue;
                ++npow;
                std::optional<Num> q;
                exp_flags(args(a)[1], &q);
                if (q && fmpz_cmp_ui(fmpq_denref(q->re()), 2) == 0) flags |= F_MUL_HALF_POW;
            }
            if (npow >= 2) flags |= F_MUL_TWO_POWS;
        }
        if (kx == Kind::Call) hs = union_heads(hs, intern_heads({call_name_id(x)}));
        m.prof[x] = Profile{hs, flags};
    }
    return m.prof.at(e);
}

const HeadSet* heads(const Expr& e) {
    auto p = profile(e);
    return p ? p->heads : nullptr;
}

bool has_heads_traversal(const Expr& e, const HeadSet* names) {
    std::vector<Expr> stack{e};
    ExprSet seen;
    while (!stack.empty()) {
        Expr x = std::move(stack.back());
        stack.pop_back();
        if (!seen.insert(x).second) continue;
        const Kind k = x.kind();
        if (k == Kind::Call && names->contains(call_name_id(x))) return true;
        if (is_inner(k))
            for (const Expr& a : args(x)) stack.push_back(a);
    }
    return false;
}

bool has_heads(const Expr& e, const HeadSet* names) {
    const HeadSet* h = heads(e);
    return h ? !h->disjoint(*names) : has_heads_traversal(e, names);
}

const HeadSet* heads_of(const Expr& e) {
    const HeadSet* h = heads(e);
    if (h) return h;
    // _calls_of: every call head of every node (all kinds are descended)
    std::vector<uint32_t> ids;
    std::vector<Expr> stack{e};
    ExprSet seen;
    while (!stack.empty()) {
        Expr x = std::move(stack.back());
        stack.pop_back();
        if (!seen.insert(x).second) continue;
        if (x.kind() == Kind::Call) ids.push_back(call_name_id(x));
        for (const Expr& a : args(x)) stack.push_back(a);
    }
    return intern_heads(std::move(ids));
}

}  // namespace wolfsymb::simp
