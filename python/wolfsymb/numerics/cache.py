"""Thread-local, weighted LRU caches for numerical preparation (never solutions).

Budgets account for retained program/layout storage, not total Python/native RSS.
Entries larger than a whole budget are evaluated without admission. A failed or
cancelled build is never inserted; eviction removes one least-recent entry at a time.
"""
from collections import OrderedDict
from threading import local

_MISSING=object()
_STATE=local()
PROGRAM_BUDGET=16*1024*1024
PREPARATION_BUDGET=8*1024*1024


class WeightedLRU:
    def __init__(self,budget,max_entries=4096):
        self.budget=budget;self.max_entries=max_entries
        self.entries=OrderedDict();self.weight=0
        self.hits=self.misses=self.evictions=self.bypasses=0

    def get(self,key):
        entry=self.entries.get(key,_MISSING)
        if entry is _MISSING:
            self.misses+=1;return _MISSING
        self.hits+=1;self.entries.move_to_end(key)
        return entry[0]

    def put(self,key,value,weight):
        weight=max(1,int(weight))
        if weight>self.budget or self.max_entries<1:
            self.bypasses+=1;return value
        old=self.entries.pop(key,None)
        if old is not None:self.weight-=old[1]
        while self.entries and (self.weight+weight>self.budget or len(self.entries)>=self.max_entries):
            _,(_,removed)=self.entries.popitem(last=False);self.weight-=removed;self.evictions+=1
        self.entries[key]=(value,weight);self.weight+=weight
        return value

    def clear(self):
        self.entries.clear();self.weight=0
        self.hits=self.misses=self.evictions=self.bypasses=0

    def info(self):
        return dict(entries=len(self.entries),accounted_bytes=self.weight,budget_bytes=self.budget,
                    hits=self.hits,misses=self.misses,evictions=self.evictions,bypasses=self.bypasses)


def caches():
    if not hasattr(_STATE,'programs'):
        _STATE.programs=WeightedLRU(PROGRAM_BUDGET)
        _STATE.prepared=WeightedLRU(PREPARATION_BUDGET,32)
    return _STATE.programs,_STATE.prepared


def clear_caches():
    """Internal diagnostic hook: clear only the calling thread's caches."""
    for cache in caches():cache.clear()


def context_key(ctx):
    # MP programs close over context-bound functions and constants: retain the
    # actual object (not a recyclable id). Machine wrappers are interchangeable.
    return ('machine',ctx.prec) if ctx.dps<=15 else ('mpmath',ctx,ctx.prec)


def assumption_key():
    from ..assumptions import current_assumptions
    return current_assumptions().fingerprint
