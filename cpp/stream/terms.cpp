// Term streams: see terms.hpp.
#include "stream/terms.hpp"

#include <algorithm>
#include <chrono>
#include <functional>
#include <cstring>
#include <unordered_set>

#include "core/deadline.hpp"
#include "core/error.hpp"
#include "core/pool.hpp"
#include "core/progress.hpp"
#include "core/threads.hpp"

namespace wolfsymb::stream {

namespace {

inline uint64_t pack(uint32_t atom, long exp) { return ((uint64_t)atom << 32) | (uint32_t)(int32_t)exp; }
inline uint32_t atom_of(uint64_t w) { return (uint32_t)(w >> 32); }
inline long exp_of(uint64_t w) { return (long)(int32_t)(uint32_t)(w & 0xFFFFFFFFu); }

inline uint64_t hash_words(const uint64_t* w, size_t n) {
    uint64_t h = 0x9E3779B97F4A7C15ull ^ (n * 0xC2B2AE3D27D4EB4Full);
    for (size_t i = 0; i < n; ++i) {
        h ^= w[i] * 0x9E3779B97F4A7C15ull;
        h = (h << 27) | (h >> 37);
        h *= 0x94D049BB133111EBull;
    }
    return h ^ (h >> 31);
}

// Collects terms, merging equal monomials as they arrive (open addressing over term indices).
class Accumulator {
public:
    explicit Accumulator(size_t expect = 16) {
        size_t cap = 16;
        while (cap < 2 * expect) cap <<= 1;
        slots_.assign(cap, 0);
        out_.coeff.reserve(expect);
        hashes_.reserve(expect);
    }
    void add(const uint64_t* w, size_t n, Num c) { add_hashed(w, n, std::move(c), hash_words(w, n)); }
    void add_hashed(const uint64_t* w, size_t n, Num c, uint64_t h) {
        if (c.is_zero()) return;
        size_t mask = slots_.size() - 1, i = h & mask;
        while (uint32_t s = slots_[i]) {
            size_t t = s - 1;
            if (hashes_[t] == h && (size_t)(out_.off[t + 1] - out_.off[t]) == n &&
                std::memcmp(&out_.words[out_.off[t]], w, n * sizeof(uint64_t)) == 0) {
                out_.coeff[t] += c;
                return;
            }
            i = (i + 1) & mask;
        }
        out_.words.insert(out_.words.end(), w, w + n);
        out_.off.push_back((uint32_t)out_.words.size());
        out_.coeff.push_back(std::move(c));
        hashes_.push_back(h);
        slots_[i] = (uint32_t)out_.coeff.size();
        if (2 * out_.coeff.size() > slots_.size()) grow();
    }
    // Merge another accumulator's terms (with their hashes) into this one.
    void absorb(Accumulator& o) {
        for (size_t t = 0; t < o.out_.coeff.size(); ++t)
            add_hashed(&o.out_.words[o.out_.off[t]], o.out_.off[t + 1] - o.out_.off[t], std::move(o.out_.coeff[t]),
                       o.hashes_[t]);
    }
    size_t bytes_estimate() const {
        return out_.coeff.size() * (sizeof(Num) + 8 + 4) + out_.words.size() * 8 + slots_.size() * 4;
    }
    Terms take() {  // drop the terms whose coefficients cancelled
        size_t n = out_.coeff.size(), z = 0;
        for (auto& c : out_.coeff) z += c.is_zero();
        if (z == 0) return std::move(out_);
        Terms r;
        r.coeff.reserve(n - z);
        for (size_t t = 0; t < n; ++t) {
            if (out_.coeff[t].is_zero()) continue;
            r.words.insert(r.words.end(), out_.words.begin() + out_.off[t], out_.words.begin() + out_.off[t + 1]);
            r.off.push_back((uint32_t)r.words.size());
            r.coeff.push_back(std::move(out_.coeff[t]));
        }
        return r;
    }

private:
    void grow() {
        std::vector<uint32_t> s(slots_.size() * 2, 0);
        size_t mask = s.size() - 1;
        for (size_t t = 0; t < hashes_.size(); ++t) {
            size_t i = hashes_[t] & mask;
            while (s[i]) i = (i + 1) & mask;
            s[i] = (uint32_t)(t + 1);
        }
        slots_.swap(s);
    }
    Terms out_;
    std::vector<uint64_t> hashes_;
    std::vector<uint32_t> slots_;
};

}  // namespace

size_t Terms::bytes() const {
    return coeff.capacity() * sizeof(Num) + off.capacity() * sizeof(uint32_t) + words.capacity() * sizeof(uint64_t);
}

uint32_t Expander::atom(const Expr& a) {
    auto it = ids_.find(a.get());
    if (it != ids_.end()) return it->second;
    uint32_t id = (uint32_t)atoms_.size();
    atoms_.push_back(a);
    ids_.emplace(a.get(), id);
    stats_.atoms = atoms_.size();
    return id;
}

Terms Expander::number(const Num& c) const {
    Terms t;
    if (!c.is_zero()) {
        t.coeff.push_back(c);
        t.off.push_back(0);
    }
    return t;
}

Terms Expander::single(const Num& c, uint32_t id, long exp) const {
    Terms t;
    if (c.is_zero()) return t;
    if (exp != 0) t.words.push_back(pack(id, exp));
    t.off.push_back((uint32_t)t.words.size());
    t.coeff.push_back(c);
    return t;
}

Terms Expander::add(std::vector<Terms> parts) {
    size_t n = 0;
    for (auto& p : parts) n += p.size();
    if (parts.size() == 1) return std::move(parts[0]);
    Accumulator acc(n);
    for (auto& p : parts)
        for (size_t t = 0; t < p.size(); ++t) {
            check_deadline();
            acc.add(&p.words[p.off[t]], p.off[t + 1] - p.off[t], p.coeff[t]);
        }
    Terms r = acc.take();
    stats_.peak_terms = std::max(stats_.peak_terms, r.size());
    return r;
}

namespace {

// The monomial of term i of x times term j of y, into buf.
inline void merge_monomials(const Terms& x, size_t i, const Terms& y, size_t j, std::vector<uint64_t>& buf) {
    const uint64_t* xw = &x.words[x.off[i]];
    size_t xn = x.off[i + 1] - x.off[i];
    const uint64_t* yw = &y.words[y.off[j]];
    size_t yn = y.off[j + 1] - y.off[j];
    buf.clear();
    size_t p = 0, q = 0;
    while (p < xn && q < yn) {
        uint32_t ax = atom_of(xw[p]), ay = atom_of(yw[q]);
        if (ax < ay) buf.push_back(xw[p++]);
        else if (ay < ax) buf.push_back(yw[q++]);
        else {
            long e = exp_of(xw[p++]) + exp_of(yw[q++]);
            if (e > INT32_MAX || e < INT32_MIN) throw UnsupportedDomainError("term stream: exponent overflow");
            if (e) buf.push_back(pack(ax, e));
        }
    }
    while (p < xn) buf.push_back(xw[p++]);
    while (q < yn) buf.push_back(yw[q++]);
}

}  // namespace

Terms Expander::mul(const Terms& a, const Terms& b) {
    if (a.size() == 0 || b.size() == 0) return Terms();
    const Terms& x = a.size() >= b.size() ? a : b;   // the outer loop over the larger operand
    const Terms& y = a.size() >= b.size() ? b : a;
    size_t pairs = x.size() * y.size();
    progress::add_total(pairs);
    int nt = std::min(get_threads(), pool_width());
    if (nt > 1 && pairs >= (size_t(1) << 15) && x.size() >= (size_t)nt) {
        // A3: two-phase hash aggregation. Phase 1: worker w multiplies rows w, w + nt, ... and files each product in
        // shard hash % nt. Phase 2: worker s merges shard s of every worker. Shards hold disjoint monomials, so their
        // concatenation is the product; the order depends on nt, the L0 result (to_expr) does not.
        size_t expect = std::min<size_t>(pairs / ((size_t)nt * nt) + 16, size_t(1) << 22);
        std::vector<std::vector<Accumulator>> local(nt);
        parallel_for(nt, [&](int w) {
            local[w].reserve(nt);
            for (int s = 0; s < nt; ++s) local[w].emplace_back(expect);
            std::vector<uint64_t> buf;
            for (size_t i = (size_t)w; i < x.size(); i += (size_t)nt) {
                if ((i & 63) == (size_t)w % 64) check_deadline();
                for (size_t j = 0; j < y.size(); ++j) {
                    merge_monomials(x, i, y, j, buf);
                    uint64_t h = hash_words(buf.data(), buf.size());
                    local[w][(h >> 7) % (uint64_t)nt].add_hashed(buf.data(), buf.size(), x.coeff[i] * y.coeff[j], h);
                }
                progress::advance(y.size());
            }
        });
        std::vector<Terms> shards(nt);
        parallel_for(nt, [&](int s) {
            Accumulator merged(expect * nt);
            for (int w = 0; w < nt; ++w) merged.absorb(local[w][s]);
            for (int w = 0; w < nt; ++w) local[w][s] = Accumulator(1);   // free as we go
            shards[s] = merged.take();
        });
        Terms r;
        size_t nterms = 0, nwords = 0;
        for (auto& sh : shards) { nterms += sh.size(); nwords += sh.words.size(); }
        r.coeff.reserve(nterms);
        r.words.reserve(nwords);
        r.off.reserve(nterms + 1);
        for (auto& sh : shards) {
            for (size_t t = 0; t < sh.size(); ++t) {
                r.words.insert(r.words.end(), sh.words.begin() + sh.off[t], sh.words.begin() + sh.off[t + 1]);
                r.off.push_back((uint32_t)r.words.size());
                r.coeff.push_back(std::move(sh.coeff[t]));
            }
            sh = Terms();
        }
        stats_.products += pairs;
        progress::partial(r.size());
        stats_.peak_terms = std::max(stats_.peak_terms, r.size());
        stats_.bytes = std::max(stats_.bytes, r.bytes() + x.bytes() + y.bytes());
        return r;
    }
    size_t expect = std::min<size_t>(pairs, size_t(1) << 24);
    Accumulator acc(expect);
    std::vector<uint64_t> buf;
    for (size_t i = 0; i < x.size(); ++i) {
        if ((i & 63) == 0) check_deadline();
        for (size_t j = 0; j < y.size(); ++j) {
            merge_monomials(x, i, y, j, buf);
            acc.add(buf.data(), buf.size(), x.coeff[i] * y.coeff[j]);
        }
        stats_.products += y.size();
        progress::advance(y.size());
    }
    Terms r = acc.take();
    progress::partial(r.size());
    stats_.peak_terms = std::max(stats_.peak_terms, r.size());
    stats_.bytes = std::max(stats_.bytes, r.bytes() + x.bytes() + y.bytes());
    return r;
}

Terms Expander::pow(const Terms& a, unsigned long k) {
    if (k == 0) return number(Num(1));
    if (a.size() == 1) {   // a monomial: coefficient^k, exponents times k
        Terms r;
        fmpz_t kk;
        fmpz_init_set_ui(kk, k);
        r.coeff.push_back(a.coeff[0].pow(kk));
        fmpz_clear(kk);
        for (uint32_t w = a.off[0]; w < a.off[1]; ++w) {
            long e = exp_of(a.words[w]) * (long)k;
            if (e > INT32_MAX || e < INT32_MIN) throw UnsupportedDomainError("term stream: exponent overflow");
            r.words.push_back(pack(atom_of(a.words[w]), e));
        }
        r.off.push_back((uint32_t)r.words.size());
        return r;
    }
    Terms r = a;   // repeated multiplication by the small operand keeps every product small x large
    for (unsigned long i = 1; i < k; ++i) r = mul(r, a);
    return r;
}

Terms Expander::from_expr(const Expr& e) {
    switch (e.kind()) {
        case Kind::Number:
            return number(num_of(e));
        case Kind::Add: {
            auto& a = as<AddNode>(e);
            std::vector<Terms> parts;
            parts.reserve(a.terms.size() + 1);
            if (!a.constant.is_zero()) parts.push_back(number(a.constant));
            for (size_t i = 0; i < a.terms.size(); ++i) {
                Terms t = from_expr(a.terms[i]);
                if (!a.coeffs[i].is_one())
                    for (auto& c : t.coeff) c = c * a.coeffs[i];
                parts.push_back(std::move(t));
            }
            return add(std::move(parts));
        }
        case Kind::Mul: {
            auto& m = as<MulNode>(e);
            // the sums first and largest last, so each product multiplies the growing result by one factor
            std::vector<Terms> fs;
            fs.reserve(m.factors.size());
            for (auto& f : m.factors) fs.push_back(from_expr(f));
            std::sort(fs.begin(), fs.end(), [](const Terms& p, const Terms& q) { return p.size() < q.size(); });
            Terms r = number(m.coeff);
            for (auto& f : fs) r = mul(r, f);
            return r;
        }
        case Kind::Pow: {
            auto& p = as<PowNode>(e);
            if (!is_integer_number(p.exp) || is_number(p.base) || !num_of(p.exp).fits_si())
                return single(Num(1), atom(e), 1);           // radicals, symbolic and fractional powers
            long k = num_of(p.exp).get_si();
            if (p.base.kind() == Kind::Add) {
                if (k > 0) return pow(from_expr(p.base), (unsigned long)k);
                return single(Num(1), atom(wolfsymb::pow(p.base, ctx_->minus_one())), -k);   // 1/(sum) is an atom
            }
            Terms b = from_expr(p.base);
            if (b.size() == 1) {
                if (k >= 0) return pow(b, (unsigned long)k);
                Terms r;   // a monomial to a negative power: coefficient^k, exponents times k
                r.coeff.push_back(b.coeff[0].pow_si(k));
                for (uint32_t w = b.off[0]; w < b.off[1]; ++w)
                    r.words.push_back(pack(atom_of(b.words[w]), exp_of(b.words[w]) * k));
                r.off.push_back((uint32_t)r.words.size());
                return r;
            }
            if (k > 0) return pow(b, (unsigned long)k);
            return single(Num(1), atom(e), 1);
        }
        default:   // symbols, constants, calls
            return single(Num(1), atom(e), 1);
    }
}

Expr Expander::to_expr(const Terms& t) const {
    if (Expr r = to_expr_direct(t)) return r;
    std::vector<Expr> terms;
    terms.reserve(t.size());
    std::vector<Expr> fs;
    for (size_t i = 0; i < t.size(); ++i) {
        if ((i & 1023) == 0) check_deadline();
        fs.clear();
        for (uint32_t w = t.off[i]; w < t.off[i + 1]; ++w) {
            const Expr& a = atoms_[atom_of(t.words[w])];
            long e = exp_of(t.words[w]);
            fs.push_back(e == 1 ? a : wolfsymb::pow(a, wolfsymb::number(ctx_, Num(e))));
        }
        Expr m = fs.empty() ? ctx_->one() : fs.size() == 1 ? fs[0] : wolfsymb::mul(ctx_, fs);
        terms.push_back(t.coeff[i].is_one() ? m : scale(t.coeff[i], m));
    }
    if (terms.empty()) return ctx_->zero();
    return wolfsymb::add(ctx_, terms);
}

// The L0 sum built directly: valid when no two atoms share a base and no base is a number, so that the general
// builder would neither merge powers (E^x E^y, x x^(1/2)) nor radicals (sqrt(2) sqrt(3)) inside a term. Then a term
// is its factors pow(atom, k) sorted by compare_factors, and the sum is the terms sorted by compare_terms: exactly what
// add(mul(...)) gives. Terms are built and sorted in parallel; an empty Expr means "use the general path".
Expr Expander::to_expr_direct(const Terms& t) const {
    size_t n = t.size();
    if (n < 4096) return Expr();
    {
        std::unordered_set<const Node*> bases;
        for (auto& a : atoms_) {
            Expr b = split_power(a).first;
            if (is_number(b) || !bases.insert(b.get()).second) return Expr();
        }
    }
    int nt = std::max(1, std::min(get_threads(), pool_width()));
    std::vector<Expr> rests(n);
    std::vector<char> bad(nt, 0);
    std::vector<Num> constant_parts(nt);
    std::vector<char> has_constant(nt, 0);
    parallel_for(nt, [&](int w) {
        std::vector<Expr> fs;
        for (size_t i = (size_t)w; i < n; i += (size_t)nt) {
            if ((i & 4095) == (size_t)w) check_deadline();
            fs.clear();
            for (uint32_t k = t.off[i]; k < t.off[i + 1]; ++k) {
                const Expr& a = atoms_[atom_of(t.words[k])];
                long e = exp_of(t.words[k]);
                Expr f = e == 1 ? a : wolfsymb::pow(a, wolfsymb::number(ctx_, Num(e)));
                Kind fk = f.kind();
                if (fk == Kind::Number || fk == Kind::Mul || fk == Kind::Add) { bad[w] = 1; return; }
                fs.push_back(std::move(f));
            }
            if (fs.empty()) { constant_parts[w] += t.coeff[i]; has_constant[w] = 1; continue; }
            std::sort(fs.begin(), fs.end(), [](const Expr& x, const Expr& y) { return compare_factors(x, y) < 0; });
            rests[i] = fs.size() == 1 ? fs[0] : make_mul_l0(ctx_, Num(1), fs);
        }
    });
    for (char b : bad)
        if (b) return Expr();
    Num constant;
    for (int w = 0; w < nt; ++w)
        if (has_constant[w]) constant += constant_parts[w];
    std::vector<size_t> order;
    order.reserve(n);
    for (size_t i = 0; i < n; ++i)
        if (rests[i]) order.push_back(i);
    auto less = [&](size_t i, size_t j) { return compare_terms(rests[i], rests[j]) < 0; };
    // parallel sort: nt sorted chunks, then pairwise merges
    size_t m = order.size(), chunk = (m + nt - 1) / nt;
    parallel_for(nt, [&](int w) {
        size_t lo = std::min(m, (size_t)w * chunk), hi = std::min(m, lo + chunk);
        std::sort(order.begin() + (long)lo, order.begin() + (long)hi, less);
    });
    for (size_t width = chunk; width < m; width *= 2) {
        size_t pairs = (m + 2 * width - 1) / (2 * width);
        parallel_for((int)std::min<size_t>(pairs, (size_t)nt), [&](int w) {
            for (size_t p = (size_t)w; p < pairs; p += (size_t)nt) {
                size_t lo = p * 2 * width, mid = std::min(m, lo + width), hi = std::min(m, lo + 2 * width);
                if (mid < hi) std::inplace_merge(order.begin() + (long)lo, order.begin() + (long)mid,
                                                 order.begin() + (long)hi, less);
            }
        });
    }
    std::vector<Num> coeffs;
    std::vector<Expr> terms;
    coeffs.reserve(m);
    terms.reserve(m);
    for (size_t i : order) {
        coeffs.push_back(t.coeff[i]);
        terms.push_back(std::move(rests[i]));
    }
    if (terms.empty()) return wolfsymb::number(ctx_, constant);
    if (terms.size() == 1 && constant.is_zero()) return coeffs[0].is_one() ? terms[0] : scale(coeffs[0], terms[0]);
    return make_add_l0(ctx_, std::move(constant), std::move(coeffs), std::move(terms));
}

Expr stream_expand(const Expr& e, StreamStats* stats) {
    using clock = std::chrono::steady_clock;
    auto t0 = clock::now();
    Expander x(e.ctx());
    progress::begin("stream_expand", "products", 0);
    struct End { ~End() { progress::end(); } } end_progress;
    Terms t = x.from_expr(e);
    auto t1 = clock::now();
    Expr r = x.to_expr(t);
    auto t2 = clock::now();
    if (stats) {
        *stats = x.stats();
        stats->terms = t.size();
        stats->seconds_streams = std::chrono::duration<double>(t1 - t0).count();
        stats->seconds_output = std::chrono::duration<double>(t2 - t1).count();
    }
    return r;
}

}  // namespace wolfsymb::stream

// ---------------------------------------------------------------- A4: spilling to disk

#include <cstdio>
#include <filesystem>
#include <fstream>
#include <queue>

#include <flint/fmpq.h>

#include "io/lower.hpp"

namespace wolfsymb::stream {

namespace {

// A run file: records (uint32 n, n uint64 words, uint32 len, re "p/q", uint32 len, im "p/q"), sorted by words.
void write_num(std::FILE* f, const fmpq* q) {
    char* s = fmpq_get_str(nullptr, 10, q);
    uint32_t n = (uint32_t)std::strlen(s);
    std::fwrite(&n, 4, 1, f);
    std::fwrite(s, 1, n, f);
    flint_free(s);
}

bool read_num(std::FILE* f, fmpq_t q, std::string& buf) {
    uint32_t n;
    if (std::fread(&n, 4, 1, f) != 1) return false;
    buf.resize(n);
    if (n && std::fread(buf.data(), 1, n, f) != n) return false;
    fmpq_set_str(q, buf.c_str(), 10);
    return true;
}

struct Run {
    std::FILE* f = nullptr;
    std::vector<uint64_t> words;
    Num coeff;
    bool live = false;
    std::string buf;
    bool next() {
        uint32_t n;
        if (std::fread(&n, 4, 1, f) != 1) return live = false;
        words.resize(n);
        if (n && std::fread(words.data(), 8, n, f) != n) return live = false;
        fmpq_t re, im;
        fmpq_init(re);
        fmpq_init(im);
        bool ok = read_num(f, re, buf) && read_num(f, im, buf);
        coeff = Num(re, im);
        fmpq_clear(re);
        fmpq_clear(im);
        return live = ok;
    }
};

}  // namespace

// The streaming side of A4: terms go into a hash accumulator; past the memory limit it is sorted and spilled.
class Spiller {
public:
    Spiller(size_t limit, std::string dir) : limit_(limit), dir_(std::move(dir)) {}
    ~Spiller() {
        for (auto& p : files_) {
            std::error_code ec;
            std::filesystem::remove(p, ec);
        }
    }
    void add(const uint64_t* w, size_t n, Num c) {
        acc_.add(w, n, std::move(c));
        if (++since_ >= 64) {
            since_ = 0;
            size_t b = acc_bytes();
            peak_ = std::max(peak_, b);
            if (b > limit_) spill();
        }
    }
    // Merge the runs (and what is in memory) into the sink, in monomial order, equal monomials added.
    template <class Sink>
    void finish(Sink&& sink) {
        if (files_.empty()) {   // everything fitted
            Terms t = acc_.take();
            peak_ = std::max(peak_, t.bytes());
            std::vector<size_t> order(t.size());
            for (size_t i = 0; i < order.size(); ++i) order[i] = i;
            sort_terms(t, order);
            for (size_t i : order) sink(&t.words[t.off[i]], t.off[i + 1] - t.off[i], t.coeff[i]);
            return;
        }
        spill();
        std::vector<Run> runs(files_.size());
        for (size_t i = 0; i < runs.size(); ++i) {
            runs[i].f = std::fopen(files_[i].c_str(), "rb");
            if (!runs[i].f) throw UnsupportedDomainError("expand_to_file: cannot read the spill file " + files_[i]);
            runs[i].next();
        }
        auto greater = [&](size_t a, size_t b) { return runs[a].words > runs[b].words; };
        std::priority_queue<size_t, std::vector<size_t>, decltype(greater)> heap(greater);
        for (size_t i = 0; i < runs.size(); ++i)
            if (runs[i].live) heap.push(i);
        std::vector<uint64_t> cur;
        Num sum;
        bool have = false;
        size_t count = 0;
        while (!heap.empty()) {
            size_t i = heap.top();
            heap.pop();
            if (have && runs[i].words == cur) {
                sum += runs[i].coeff;
            } else {
                if (have && !sum.is_zero()) sink(cur.data(), cur.size(), sum);
                cur = runs[i].words;
                sum = runs[i].coeff;
                have = true;
            }
            if (++count % 65536 == 0) check_deadline();
            if (runs[i].next()) heap.push(i);
        }
        if (have && !sum.is_zero()) sink(cur.data(), cur.size(), sum);
        for (auto& r : runs) std::fclose(r.f);
    }
    size_t runs() const { return files_.size(); }
    size_t spilled() const { return spilled_; }
    size_t peak() const { return peak_; }

private:
    size_t acc_bytes() { return acc_.bytes_estimate(); }
    static void sort_terms(const Terms& t, std::vector<size_t>& order) {
        std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
            return std::lexicographical_compare(t.words.begin() + t.off[a], t.words.begin() + t.off[a + 1],
                                                t.words.begin() + t.off[b], t.words.begin() + t.off[b + 1]);
        });
    }
    void spill() {
        Terms t = acc_.take();
        acc_ = Accumulator(1024);
        if (t.size() == 0) return;
        std::vector<size_t> order(t.size());
        for (size_t i = 0; i < order.size(); ++i) order[i] = i;
        sort_terms(t, order);
        std::string path = (std::filesystem::path(dir_) /
                            ("wolfsymb-run-" + std::to_string((uintptr_t)this) + "-" + std::to_string(files_.size())))
                               .string();
        std::FILE* f = std::fopen(path.c_str(), "wb");
        if (!f) throw UnsupportedDomainError("expand_to_file: cannot write the spill file " + path);
        files_.push_back(path);
        for (size_t i : order) {
            uint32_t n = t.off[i + 1] - t.off[i];
            std::fwrite(&n, 4, 1, f);
            std::fwrite(&t.words[t.off[i]], 8, n, f);
            write_num(f, t.coeff[i].re());
            write_num(f, t.coeff[i].im());
        }
        if (std::fclose(f) != 0) throw UnsupportedDomainError("expand_to_file: writing " + path + " failed (disk full?)");
        spilled_ += t.size();
    }
    Accumulator acc_{1024};
    size_t limit_, since_ = 0, peak_ = 0, spilled_ = 0;
    std::string dir_;
    std::vector<std::string> files_;
};

SpillResult expand_to_file(const Expr& e, const std::string& path, size_t memory_limit, const std::string& spill_dir,
                           const std::string& format) {
    Context* ctx = e.ctx();
    Expander x(ctx);
    Spiller sp(memory_limit, spill_dir);
    std::vector<uint64_t> buf;
    auto stream_product = [&](const Terms& a, const Terms& b) {
        const Terms& p = a.size() >= b.size() ? a : b;
        const Terms& q = a.size() >= b.size() ? b : a;
        for (size_t i = 0; i < p.size(); ++i) {
            if ((i & 63) == 0) check_deadline();
            for (size_t j = 0; j < q.size(); ++j) {
                merge_monomials(p, i, q, j, buf);
                sp.add(buf.data(), buf.size(), p.coeff[i] * q.coeff[j]);
            }
        }
    };
    auto stream_terms = [&](const Terms& t) {
        for (size_t i = 0; i < t.size(); ++i) sp.add(&t.words[t.off[i]], t.off[i + 1] - t.off[i], t.coeff[i]);
    };
    // the last multiplication is the streamed one
    std::function<void(const Expr&, const Num&)> emit = [&](const Expr& s, const Num& scale_by) {
        Terms one;
        one.coeff.push_back(scale_by);
        one.off.push_back(0);
        if (s.kind() == Kind::Mul) {
            auto& m = as<MulNode>(s);
            std::vector<Terms> fs;
            for (auto& f : m.factors) fs.push_back(x.from_expr(f));
            std::sort(fs.begin(), fs.end(), [](const Terms& p, const Terms& q) { return p.size() < q.size(); });
            Terms left = x.mul(one, x.from_expr(number(ctx, m.coeff)));
            for (size_t k = 0; k + 1 < fs.size(); ++k) left = x.mul(left, fs[k]);
            if (fs.empty()) stream_terms(left);
            else stream_product(left, fs.back());
        } else if (s.kind() == Kind::Pow && as<PowNode>(s).base.kind() == Kind::Add && is_integer_number(as<PowNode>(s).exp) &&
                   num_of(as<PowNode>(s).exp).fits_si() && num_of(as<PowNode>(s).exp).get_si() > 1) {
            long k = num_of(as<PowNode>(s).exp).get_si();
            Terms b = x.from_expr(as<PowNode>(s).base);
            Terms left = x.mul(one, x.pow(b, (unsigned long)(k - 1)));
            stream_product(left, b);
        } else {
            stream_terms(x.mul(one, x.from_expr(s)));
        }
    };
    if (e.kind() == Kind::Add) {
        auto& a = as<AddNode>(e);
        if (!a.constant.is_zero()) emit(number(ctx, a.constant), Num(1));
        for (size_t i = 0; i < a.terms.size(); ++i) emit(a.terms[i], a.coeffs[i]);
    } else {
        emit(e, Num(1));
    }
    std::string tmp = path + ".part";
    std::ofstream out(tmp, std::ios::binary);
    if (!out) throw UnsupportedDomainError("expand_to_file: cannot write " + path);
    SpillResult res;
    std::vector<Expr> fs;
    auto& atoms = x.atoms();
    sp.finish([&](const uint64_t* w, size_t n, const Num& c) {
        fs.clear();
        for (size_t k = 0; k < n; ++k) {
            const Expr& at = atoms[atom_of(w[k])];
            long ex = exp_of(w[k]);
            fs.push_back(ex == 1 ? at : wolfsymb::pow(at, number(ctx, Num(ex))));
        }
        Expr m = fs.empty() ? ctx->one() : fs.size() == 1 ? fs[0] : wolfsymb::mul(ctx, fs);
        Expr term = c.is_one() ? m : scale(c, m);
        out << (format == "mathematica" ? to_mathematica(term) : print_text(term, "surface")) << '\n';
        ++res.terms;
    });
    out.close();
    if (!out) throw UnsupportedDomainError("expand_to_file: writing " + path + " failed (disk full?)");
    std::filesystem::rename(tmp, path);
    res.runs = sp.runs();
    res.spilled_terms = sp.spilled();
    res.peak_bytes = sp.peak();
    res.atoms = atoms.size();
    return res;
}

}  // namespace wolfsymb::stream
