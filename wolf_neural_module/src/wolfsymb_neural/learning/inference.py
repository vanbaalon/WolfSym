"""Resident NumPy policy with bounded owning, context-bearing score memoization."""
from collections import OrderedDict
from dataclasses import asdict
from ..serialization import digest_json
from .checkpoint import load
from .features import prepare_features,batch,trim_batch
from .model import forward,ranking,context,softmax,VALUE_BINS
import numpy as np


class NeuralPolicy:
    def __init__(self,directory,*,cache_entries=128):
        if type(cache_entries) is not int or not 0<=cache_entries<=4096:raise ValueError('invalid policy cache bound')
        self._parameters,self.manifest,self.shape=load(directory)
        for value in self._parameters.values():value.flags.writeable=False
        self.cache_entries=cache_entries;self._scores=OrderedDict();self._contexts=OrderedDict()

    def clear(self):self._scores.clear();self._contexts.clear()

    def _prepare(self,expr,*,goal,budget,conditions,deadline=None):
        key=(expr,goal.digest,digest_json(asdict(budget)),digest_json(conditions),self.manifest['id'])
        if key in self._contexts:
            self._contexts.move_to_end(key);return self._contexts[key]
        if deadline:deadline()
        prepared=prepare_features(expr,shape=self.shape,goal=goal,budget=budget,conditions=conditions)
        inputs=trim_batch(batch([prepared.encode(())]))
        encoded=context(self._parameters,inputs)
        result=prepared,encoded
        if self.cache_entries:
            self._contexts[key]=result
            while len(self._contexts)>min(64,self.cache_entries):self._contexts.popitem(last=False)
        return result

    def rank(self,expr,actions,*,goal,budget,conditions,deadline=None):
        # Expr keys retain owning handles. No raw addresses survive their owner.
        key=(expr,tuple(a.id for a in actions),goal.digest,digest_json(asdict(budget)),digest_json(conditions),self.manifest['id'])
        if key in self._scores:
            self._scores.move_to_end(key);return self._scores[key]
        if len(actions)>16384:raise ValueError('candidate catalogue exceeds inference bound')
        prepared,encoded=self._prepare(expr,goal=goal,budget=budget,conditions=conditions,deadline=deadline)
        scores=[]
        for start in range(0,len(actions),self.shape.actions):
            if deadline:deadline()
            panel=actions[start:start+self.shape.actions]
            inputs=trim_batch(batch([prepared.encode(panel)]))
            output=forward(self._parameters,inputs,encoded=encoded)
            scores.extend(output['policy'][0,:len(panel)])
        order=ranking(np.asarray(scores,np.float32),actions)
        result=tuple(actions[i] for i in order)
        if self.cache_entries:
            self._scores[key]=result
            while len(self._scores)>self.cache_entries:self._scores.popitem(last=False)
        return result

    def estimate(self,expr,cost,*,goal,budget,conditions,deadline=None):
        prepared,encoded=self._prepare(expr,goal=goal,budget=budget,conditions=conditions,deadline=deadline)
        inputs=trim_batch(batch([prepared.encode(())]))
        output=forward(self._parameters,inputs,encoded=encoded)
        if not np.isfinite(output['value']).all():raise ValueError('non-finite value scores')
        ratio=float(softmax(output['value'][0],np)@(2.**VALUE_BINS))
        return float(cost)*min(1.,ratio)
