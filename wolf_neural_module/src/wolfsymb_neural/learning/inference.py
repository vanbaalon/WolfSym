"""Resident NumPy policy with bounded owning, context-bearing score memoization."""
from collections import OrderedDict
from dataclasses import asdict
from ..serialization import digest_json
from .checkpoint import load
from .features import encode,batch,trim_batch
from .model import forward,ranking


class NeuralPolicy:
    def __init__(self,directory,*,cache_entries=128):
        if type(cache_entries) is not int or not 0<=cache_entries<=4096:raise ValueError('invalid policy cache bound')
        self._parameters,self.manifest,self.shape=load(directory)
        for value in self._parameters.values():value.flags.writeable=False
        self.cache_entries=cache_entries;self._scores=OrderedDict()

    def clear(self):self._scores.clear()

    def rank(self,expr,actions,*,goal,budget,conditions):
        # Expr keys retain owning handles. No raw addresses survive their owner.
        key=(expr,tuple(a.id for a in actions),goal.digest,digest_json(asdict(budget)),digest_json(conditions),self.manifest['id'])
        if key in self._scores:
            self._scores.move_to_end(key);return self._scores[key]
        inputs=encode(expr,actions,shape=self.shape,goal=goal,budget=budget,conditions=conditions)
        output=forward(self._parameters,trim_batch(batch([inputs])))
        order=ranking(output['policy'][0,:len(actions)],actions)
        result=tuple(actions[i] for i in order)
        if self.cache_entries:
            self._scores[key]=result
            while len(self._scores)>self.cache_entries:self._scores.popitem(last=False)
        return result
