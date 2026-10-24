"""Versioned cheap arithmetic/relational features; no algebraic normalization.

Integers up to 128 bits are encoded in full as base-16 digits. Oversize values
fail explicitly. Aggregated candidate vectors are deliberately lossy; the sparse
ablation additionally retains every node's digits and incidence relations.
"""
from collections import OrderedDict
from dataclasses import dataclass
import math
import numpy as np
from .. import kernel
from ..contracts import Budget, Goal, OPERATIONS_V2, ACTION_V3
from ..errors import ResourceLimit

VERSION = 'arithmetic-relations/4'
VERSION_V3 = 'arithmetic-relations/5'
NODE_DIM, DIM, DIM_V3, MAX_BITS = 96, 412, 413, 128

def contract(catalogue):
    if catalogue not in ('v2','v3'):raise ValueError('controller catalogue must be v2 or v3')
    return (VERSION_V3,DIM_V3) if catalogue=='v3' else (VERSION,DIM)
PRIMES = (7, 11, 13, 17)


def number_features(q):
    if max(abs(q.numerator).bit_length(), q.denominator.bit_length()) > MAX_BITS:
        raise ResourceLimit('arithmetic encoder supports at most 128-bit rational parts')
    out = np.zeros(72, np.float32)
    for offset, value in ((0, abs(q.numerator)), (32, q.denominator)):
        for i in range(32): out[offset+i] = ((value >> (4*i)) & 15)/15
    for i, p in enumerate(PRIMES):
        out[64+i] = (q.numerator % p)/p
        out[68+i] = (q.denominator % p)/p
    return out


@dataclass
class Node:
    vector: object
    symbols: frozenset
    leaves: int
    depth: int
    numbers: int
    numeric_sum: object
    negative: int
    triangles: int
    variable_log_counts: dict


class Encoder:
    """Bounded owning cache, local vectors independent of goal/model/budget."""
    def __init__(self, entries=4096):
        if type(entries) is not int or not 0 <= entries <= 65536: raise ValueError('invalid encoder cache bound')
        self.entries=entries; self.cache=OrderedDict()

    def clear(self): self.cache.clear()

    def prepare(self, expr, *, budget=None):
        budget=budget or Budget(); nodes=kernel.validate(expr,budget)
        variables=kernel.symbols(expr)
        if len(variables)>32: raise ResourceLimit('arithmetic encoder variable bound')
        local={}
        for node in nodes:
            if node in self.cache:
                self.cache.move_to_end(node); local[node]=self.cache[node]; continue
            children=[local[c] for c in node.args]
            symbols=frozenset([node]) if node.kind=='symbol' else frozenset().union(*(c.symbols for c in children))
            depth=0 if not children else 1+max(c.depth for c in children)
            leaves=(3 if node.kind=='number' and kernel.rational_value(node).denominator!=1 else 1) if not children else 1+sum(c.leaves for c in children)
            numbers=sum(c.numbers for c in children); numeric=sum((c.numeric_sum for c in children),np.zeros(72,np.float64))
            negative=sum(c.negative for c in children)
            variable_logs={node:0.} if node.kind=='symbol' else {}
            for child in children:
                for symbol,value in child.variable_log_counts.items():
                    old=variable_logs.get(symbol)
                    variable_logs[symbol]=value if old is None else max(old,value)+math.log1p(math.exp(-abs(old-value)))
            if node.kind=='pow':
                exponent=abs(int(kernel.rational_value(node.args[1])))
                variable_logs={symbol:value+math.log(exponent) for symbol,value in children[0].variable_log_counts.items()} if exponent else {}
            f=np.zeros(NODE_DIM,np.float32); f[('number','symbol','add','mul','pow').index(node.kind)]=1
            f[5:10]=[math.log1p(len(children)),math.log1p(leaves),depth/16,math.log1p(len(symbols)),math.log1p(sum(len(c.symbols) for c in children))]
            if node.kind=='number':
                q=kernel.rational_value(node); numbers=1; numeric=number_features(q).astype(np.float64)
                f[12:15]=[(q>0)-(q<0),math.log1p(abs(q.numerator).bit_length()),math.log1p(q.denominator.bit_length())]
            if node.kind=='pow':
                exponent=int(kernel.rational_value(node.args[1])); f[10]=math.tanh(exponent/8); f[11]=exponent<0
                negative+=int(exponent<0)
            f[15]=math.log1p(numbers); f[16:88]=numeric/max(1,numbers)
            # Co-occurrence among complete additive terms (a hypergraph view).
            terms=node.args if node.kind=='add' else (node,)
            incidence=[local[t].symbols if t!=node else symbols for t in terms]
            ordered=list(symbols); matrix=np.zeros((len(ordered),len(ordered)),np.int32)
            for group in incidence:
                selected=[i for i,s in enumerate(ordered) if s in group]
                for i in selected:
                    for j in selected:
                        if i!=j: matrix[i,j]+=1
            binary=(matrix>0).astype(np.int64); degree=binary.sum(axis=1)
            triangles=int(np.trace(binary@binary@binary)//6)+sum(c.triangles for c in children)
            f[88:]=[math.log1p(len(symbols)),math.log1p(matrix.sum()/2),math.log1p(triangles),
                    math.log1p(max(degree,default=0)),math.log1p(sum(degree*degree)),math.log1p(negative),
                    math.log1p(sum(len(g) for g in incidence)),math.log1p(numbers)]
            result=Node(f,symbols,leaves,depth,numbers,numeric,negative,triangles,variable_logs); local[node]=result
            if self.entries:
                self.cache[node]=result
                while len(self.cache)>self.entries:self.cache.popitem(last=False)
        return Prepared(expr,nodes,local,variables)


class Prepared:
    def __init__(self,expr,nodes,local,variables):
        self.expr,self.nodes,self.local,self.variables=expr,nodes,local,variables
        self.by_digest={kernel.digest(n):n for n in nodes}
        self.source=kernel.digest(expr)

    def actions(self,actions,*,goal=None,budget=None,conditions=()):
        actions = tuple(actions)
        goal,budget=goal or Goal(),budget or Budget(catalogue='v3' if any(a.version==ACTION_V3 for a in actions) else 'v2')
        _,dimension=contract(budget.catalogue)
        if any((a.version==ACTION_V3)!=(budget.catalogue=='v3') for a in actions):raise ValueError('action/feature catalogue mismatch')
        result=[]
        for action in actions:
            if action.source!=self.source or action.target not in self.by_digest:raise ValueError('stale arithmetic candidate')
            target=self.by_digest[action.target]; a=action.arguments
            if a.subset and (target.kind!='add' or max(a.subset)>=len(target.args)):raise ValueError('stale subset')
            subset=[target.args[i] for i in a.subset] if a.subset else []
            complement=[t for i,t in enumerate(target.args) if i not in a.subset] if a.subset else []
            if a.variable:
                variable=next((v for v in self.local[target].symbols if kernel.digest(v)==a.variable),None)
                if variable is None:raise ValueError('absent action variable')
                subset=[t for t in target.args if variable in self.local[t].symbols]
                complement=[t for t in target.args if variable not in self.local[t].symbols]
            pooled=lambda terms:np.mean([self.local[t].vector for t in terms],axis=0) if terms else np.zeros(NODE_DIM,np.float32)
            f=np.zeros(dimension,np.float32); f[:96]=self.local[self.expr].vector;f[96:192]=self.local[target].vector
            f[192:288]=pooled(subset);f[288:384]=pooled(complement);f[412 if action.operation=='horner' and budget.catalogue=='v3' else 384+OPERATIONS_V2.index(action.operation)]=1
            inner=('','factor','cancel','together','expand','factor_content');f[394+inner.index(a.inner_op)]=1
            f[400+('','factor','together').index(a.coeff_op)]=1
            selected=set().union(*(self.local[t].symbols for t in subset));other=set().union(*(self.local[t].symbols for t in complement))
            f[403:406]=[math.log1p(len(a.subset)),math.log1p(len(selected&other)),0]
            if a.variable:
                value=self.local[target].variable_log_counts[variable]
                f[405]=max(value,0)+math.log1p(math.exp(-abs(value)))
            # Resource conditioning belongs to the scheduler, not the benefit head.
            f[406:412]=[goal.required_form is not None,*[goal.measure==m for m in ('leaf_count','dag_size','term_count','depth')],1]
            if a.variable and a.variable not in {kernel.digest(v) for v in self.local[target].symbols}:raise ValueError('absent action variable')
            result.append(f)
        return np.asarray(result,np.float32).reshape(-1,dimension)

    def sparse(self):
        index={n:i for i,n in enumerate(self.nodes)}; variables={s:i for i,s in enumerate(self.variables)}
        edges=[(index[n],index[c]) for n in self.nodes for c in n.args]
        incidence=np.zeros((len(self.nodes),len(variables)),np.float32)
        for n in self.nodes:
            for v in self.local[n].symbols:incidence[index[n],variables[v]]=1
        pair=np.zeros((len(variables),len(variables)),np.float32)
        terms=self.expr.args if self.expr.kind=='add' else (self.expr,)
        for t in terms:
            x=incidence[index[t]];pair+=x[:,None]*x[None,:]
        np.fill_diagonal(pair,0)
        return {'node':np.stack([self.local[n].vector for n in self.nodes]),'edges':np.asarray(edges,np.int32).reshape(-1,2),
                'level':np.array([self.local[n].depth for n in self.nodes],np.int32),'incidence':incidence,'pair':pair,
                'root':index[self.expr]}
