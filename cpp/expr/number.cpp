// Allocation-free lookup for already interned numeric atoms: the value is hashed and looked up first, and a node
// is created (from the shard's free blocks) only on a miss.
#include "expr/expr.hpp"
#include "core/hash.hpp"

namespace wolfsymb {
Expr Context::intern_number(Num value) {
    const uint64_t hash = hash_combine(hash_combine(kHashSeed, uint64_t(Kind::Number)), value.hash());
    const size_t i = hash % kShards;
    Shard& shard = shards_[i];
    std::lock_guard<ShardLock> lock(shard.mu);
    auto make = [&]() {
        Node* node = new (pools_[i].allocate(sizeof(NumberNode))) NumberNode(std::move(value));
        node->ctx = this;
        node->hash = hash;
        return node;
    };
    if(value.is_integer() && !COEFF_IS_MPZ(*fmpq_numref(value.re()))) {
        int64_t key=*fmpq_numref(value.re());
        if(const Node* existing=shard.integers.find(key)) {
            uint32_t count=existing->rc.load(std::memory_order_relaxed);
            while(count!=0) {
                if(existing->rc.compare_exchange_weak(count,count+1,std::memory_order_acq_rel))
                    return Expr::adopt(existing);
            }
            shard.integers.erase(key,existing);
        }
        Node* node=make();
        shard.integers.insert(key,node);
        return Expr::adopt(node);
    }
    auto it = shard.table.find(hash, [&](const Node* s) {
        return s->kind == Kind::Number && static_cast<const NumberNode*>(s)->value == value;
    });
    if (it) {
        const Node* existing = it->node;
        uint32_t count = existing->rc.load(std::memory_order_relaxed);
        while (count != 0) {
            if (existing->rc.compare_exchange_weak(count, count + 1, std::memory_order_acq_rel))
                return Expr::adopt(existing);
        }
        // Exactly the same dying-node protocol as Context::intern: its
        // disposer later checks pointer identity before removing the entry.
        shard.table.erase(it);
    }
    Node* node = make();
    shard.table.insert(node, hash);
    return Expr::adopt(node);
}
Context::InternStats Context::interning_stats() const {
    InternStats out;
    for(size_t i=0;i<kShards;++i) {
        std::lock_guard<ShardLock> lock(shards_[i].mu);
        const auto& table=shards_[i].table;
        out.nodes+=table.size()+shards_[i].integers.size();out.buckets+=table.bucket_count();
        out.integer_nodes+=shards_[i].integers.size();out.integer_slots+=shards_[i].integers.capacity();
        out.integer_max_probe=std::max(out.integer_max_probe,shards_[i].integers.max_probe());
        for(size_t b=0;b<table.bucket_count();++b) {
            size_t length=table.bucket_size(b);
            out.used+=length!=0;out.max_chain=std::max(out.max_chain,length);
        }
    }
    return out;
}
} // namespace wolfsymb
