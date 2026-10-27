// Open-addressing set of node pointers for the interning shards (linear probing, backward-shift deletion).
// Replaces std::unordered_set<const Node*>, which allocated and freed one hash node per interned node. Each slot
// keeps the node's hash next to the pointer, so probing past other entries, deleting and growing never read the
// nodes themselves (on a first call they are not in the cache): a node is only read when its hash matches.
// Lookups take the hash and a predicate, so a key can be looked up before any node exists (Context::make_*).
// Linear probing with deletion by backward shift: D. E. Knuth, The Art of Computer Programming vol. 3, section 6.4
// (Algorithm R).
#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

namespace wolfsymb {

template <class Node>
class NodeSet {
public:
    struct Slot {
        const Node* node = nullptr;
        uint64_t hash = 0;
    };
    using iterator = Slot*;

    iterator end() const { return nullptr; }
    size_t size() const { return n_; }
    size_t bucket_count() const { return slots_.size(); }
    size_t bucket_size(size_t b) const { return slots_[b].node ? 1 : 0; }

    // The slot of an entry with this hash for which match(node) holds, or end().
    template <class Match>
    iterator find(uint64_t hash, Match&& match) {
        if (slots_.empty()) return nullptr;
        for (size_t h = spread(hash) & mask_; slots_[h].node; h = (h + 1) & mask_)
            if (slots_[h].hash == hash && match(slots_[h].node)) return &slots_[h];
        return nullptr;
    }
    // The slot holding exactly this node (pointer identity), or end().
    iterator find_node(const Node* n, uint64_t hash) {
        return find(hash, [n](const Node* s) { return s == n; });
    }

    void insert(const Node* n, uint64_t hash) {
        if ((n_ + 1) * 2 > slots_.size()) grow();
        place(n, hash);
        ++n_;
    }

    // Removes the entry `it` points to (an iterator obtained from find on this set, not invalidated since).
    void erase(iterator it) {
        size_t i = (size_t)(it - slots_.data());
        for (size_t j = (i + 1) & mask_;; j = (j + 1) & mask_) {
            const Slot& s = slots_[j];
            if (!s.node) break;
            size_t home = spread(s.hash) & mask_;
            // s may move into the hole at i when its home is not cyclically inside (i, j]
            if (((j - home) & mask_) >= ((j - i) & mask_)) {
                slots_[i] = s;
                i = j;
            }
        }
        slots_[i] = Slot{};
        --n_;
    }

private:
    static size_t spread(uint64_t h) { return (size_t)(h ^ (h >> 31)); }
    void place(const Node* n, uint64_t hash) {
        size_t h = spread(hash) & mask_;
        while (slots_[h].node) h = (h + 1) & mask_;
        slots_[h] = Slot{n, hash};
    }
    void grow() {
        std::vector<Slot> old = std::move(slots_);
        slots_.assign(old.empty() ? 64 : old.size() * 2, Slot{});
        mask_ = slots_.size() - 1;
        for (const Slot& s : old)
            if (s.node) place(s.node, s.hash);
    }
    std::vector<Slot> slots_;
    size_t mask_ = 0, n_ = 0;
};

}  // namespace wolfsymb
