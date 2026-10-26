// A compact weak index for machine-integer atoms. The owning Context shard
// mutex protects every access. Node lifetime remains governed by Expr refcounts.
#pragma once
#include <algorithm>
#include <cstdint>
#include <vector>
#include "core/hash.hpp"

namespace wolfsymb {
struct Node;
class IntegerInternTable {
    struct Entry { int64_t key=0; const Node* node=nullptr; };
    std::vector<Entry> entries_;
    size_t size_=0;
    size_t home(int64_t key) const { return mix64(uint64_t(key)) & (entries_.size()-1); }
    void insert_unchecked(int64_t key,const Node* node) {
        size_t slot=home(key);
        while(entries_[slot].node)slot=(slot+1)&(entries_.size()-1);
        entries_[slot]={key,node};++size_;
    }
public:
    size_t size() const { return size_; }
    size_t capacity() const { return entries_.size(); }
    const Node* find(int64_t key) const {
        if(entries_.empty())return nullptr;
        size_t slot=home(key);
        while(entries_[slot].node) {
            if(entries_[slot].key==key)return entries_[slot].node;
            slot=(slot+1)&(entries_.size()-1);
        }
        return nullptr;
    }
    void insert(int64_t key,const Node* node) {
        if((size_+1)*4>entries_.size()*3) {
            std::vector<Entry> grown(std::max<size_t>(8,entries_.size()*2));
            grown.swap(entries_);size_=0;
            for(const auto& entry:grown)if(entry.node)insert_unchecked(entry.key,entry.node);
        }
        insert_unchecked(key,node);
    }
    // Backward-shift deletion keeps probes correct across wrapping clusters
    // without tombstones, and refuses to remove a newer replacement node.
    bool erase(int64_t key,const Node* node) {
        if(entries_.empty())return false;
        size_t mask=entries_.size()-1,hole=home(key);
        while(entries_[hole].node && entries_[hole].key!=key)hole=(hole+1)&mask;
        if(entries_[hole].node!=node)return false;
        size_t next=(hole+1)&mask;
        while(entries_[next].node) {
            size_t origin=home(entries_[next].key);
            if(((next-origin)&mask)>=((next-hole)&mask)) {
                entries_[hole]=entries_[next];hole=next;
            }
            next=(next+1)&mask;
        }
        entries_[hole]={};--size_;return true;
    }
    size_t max_probe() const {
        size_t result=0;
        for(size_t i=0;i<entries_.size();++i)if(entries_[i].node)
            result=std::max(result,((i-home(entries_[i].key))&(entries_.size()-1))+1);
        return result;
    }
};
} // namespace wolfsymb
