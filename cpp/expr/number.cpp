// Allocation-free lookup for already interned numeric atoms. NumberNode has no
// Expr children, so a stack probe can safely own its Num during the lookup.
#include "expr/expr.hpp"
#include "core/hash.hpp"

namespace wolfsymb {
Expr Context::intern_number(Num value) {
    NumberNode probe(std::move(value));
    probe.ctx = this;
    probe.hash = hash_combine(hash_combine(kHashSeed, uint64_t(Kind::Number)), probe.value.hash());
    Shard& shard = shards_[probe.hash % kShards];
    {
        std::lock_guard<std::mutex> lock(shard.mu);
        if(probe.value.is_integer() && !COEFF_IS_MPZ(*fmpq_numref(probe.value.re()))) {
            int64_t key=*fmpq_numref(probe.value.re());
            if(const Node* existing=shard.integers.find(key)) {
                uint32_t count=existing->rc.load(std::memory_order_relaxed);
                while(count!=0) {
                    if(existing->rc.compare_exchange_weak(count,count+1,std::memory_order_acq_rel))
                        return Expr::adopt(existing);
                }
                shard.integers.erase(key,existing);
            }
            auto node=std::make_unique<NumberNode>(std::move(probe.value));
            node->ctx=this;node->hash=probe.hash;
            shard.integers.insert(key,node.get());
            return Expr::adopt(node.release());
        }
        auto it = shard.table.find(&probe);
        if (it != shard.table.end()) {
            const Node* existing = *it;
            uint32_t count = existing->rc.load(std::memory_order_relaxed);
            while (count != 0) {
                if (existing->rc.compare_exchange_weak(count, count + 1, std::memory_order_acq_rel))
                    return Expr::adopt(existing);
            }
            // Exactly the same dying-node protocol as Context::intern: its
            // disposer later checks pointer identity before removing the entry.
            shard.table.erase(it);
        }
        auto node = std::make_unique<NumberNode>(std::move(probe.value));
        node->ctx = this;
        node->hash = probe.hash;
        shard.table.insert(node.get());
        return Expr::adopt(node.release());
    }
}
Context::InternStats Context::interning_stats() const {
    InternStats out;
    for(size_t i=0;i<kShards;++i) {
        std::lock_guard<std::mutex> lock(shards_[i].mu);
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
