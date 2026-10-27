// Open-addressing set of node pointers for the interning shards (linear probing, backward-shift deletion).
// Replaces std::unordered_set<const Node*>, which allocated and freed one hash node per interned node; the
// interface is the subset of the standard one that Context uses (find/end/erase/insert/size/bucket_*).
// Linear probing with deletion by backward shift: D. E. Knuth, The Art of Computer Programming vol. 3, section 6.4
// (Algorithm R).
#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

namespace wolfsymb {

template <class Node, class Hash, class Eq>
class NodeSet {
public:
    using iterator = const Node* const*;

    iterator end() const { return nullptr; }
    size_t size() const { return n_; }
    size_t bucket_count() const { return slots_.size(); }
    size_t bucket_size(size_t b) const { return slots_[b] ? 1 : 0; }

    iterator find(const Node* probe) const {
        if (slots_.empty()) return nullptr;
        size_t h = spread(Hash()(probe)) & mask_;
        while (const Node* s = slots_[h]) {
            if (s == probe || Eq()(s, probe)) return &slots_[h];
            h = (h + 1) & mask_;
        }
        return nullptr;
    }

    void insert(const Node* n) {
        if ((n_ + 1) * 2 > slots_.size()) grow();
        place(n);
        ++n_;
    }

    // Removes the entry `it` points to (an iterator obtained from find on this set, not invalidated since).
    void erase(iterator it) {
        size_t i = (size_t)(it - slots_.data());
        for (size_t j = (i + 1) & mask_;; j = (j + 1) & mask_) {
            const Node* s = slots_[j];
            if (!s) break;
            size_t home = spread(Hash()(s)) & mask_;
            // s may move into the hole at i when its home is not cyclically inside (i, j]
            if (((j - home) & mask_) >= ((j - i) & mask_)) {
                slots_[i] = s;
                i = j;
            }
        }
        slots_[i] = nullptr;
        --n_;
    }

private:
    static size_t spread(uint64_t h) { return (size_t)(h ^ (h >> 31)); }
    void place(const Node* n) {
        size_t h = spread(Hash()(n)) & mask_;
        while (slots_[h]) h = (h + 1) & mask_;
        slots_[h] = n;
    }
    void grow() {
        std::vector<const Node*> old = std::move(slots_);
        slots_.assign(old.empty() ? 64 : old.size() * 2, nullptr);
        mask_ = slots_.size() - 1;
        for (const Node* s : old)
            if (s) place(s);
    }
    std::vector<const Node*> slots_;
    size_t mask_ = 0, n_ = 0;
};

}  // namespace wolfsymb
