"""Name-free, bounded DAG/action features. Oversize graphs fail explicitly.

No algebra is performed. This initial encoder unfolds the supported DAG; large
polynomial-block compression is a later increment, not a silent truncation.
"""
from collections import Counter
from dataclasses import asdict, dataclass
import math
import numpy as np

from .. import kernel
from ..contracts import Budget, Goal, OPERATIONS_V2, ACTION_V3
from ..errors import ResourceLimit

VERSION = 'invariant-dag/1'
NODE_DIM, VARIABLE_DIM, ARG_DIM, GOAL_DIM = 20, 8, 10, 10


@dataclass(frozen=True)
class Shape:
    nodes: int = 96
    actions: int = 32
    variables: int = 8

    def __post_init__(self):
        for key, maximum in (('nodes', 512), ('actions', 256), ('variables', 32)):
            if type(getattr(self,key)) is not int or not 1 <= getattr(self,key) <= maximum:
                raise ValueError('unsupported feature bounds')


def encode(expr, actions, *, shape=None, goal=None, budget=None, conditions=(), designated=None):
    shape, goal, budget = shape or Shape(), goal or Goal(), budget or Budget()
    if budget.catalogue == 'v3':
        raise ValueError('graph feature/checkpoint contract does not support catalogue v3')
    nodes = kernel.validate(expr, budget)
    variables = kernel.symbols(expr)
    if len(nodes)>shape.nodes or len(actions)>shape.actions or len(variables)>shape.variables:
        raise ResourceLimit('network feature bounds exceeded')
    index = {n:i for i,n in enumerate(nodes)}
    by_digest = {kernel.digest(n):i for i,n in enumerate(nodes)}
    var_index = {kernel.digest(v):i for i,v in enumerate(variables)}
    n,a,v = shape.nodes,shape.actions,shape.variables
    out = {'node':np.zeros((n,NODE_DIM),np.float32), 'adj':np.zeros((n,n),np.float32),
           'node_mask':np.zeros(n,np.float32),'level':np.zeros(n,np.int32),
           'variable':np.zeros((v,VARIABLE_DIM),np.float32),'variable_mask':np.zeros(v,np.float32),
           'goal':np.zeros(GOAL_DIM,np.float32),'root':np.array(index[expr],np.int32),
           'target':np.zeros(a,np.int32),'operation':np.zeros(a,np.int32),
           'action_variable':np.zeros(a,np.int32),'has_variable':np.zeros(a,np.float32),
           'subset':np.zeros((a,n),np.float32),'arguments':np.zeros((a,ARG_DIM),np.float32),
           'action_mask':np.zeros(a,np.float32)}
    counts,depths,leaves = {},{},{}
    positive,negative=Counter(),Counter()
    for node in nodes:
        if node.kind=='pow' and node.args[0].kind=='symbol':
            power=int(kernel.rational_value(node.args[1]))
            dest=positive if power>=0 else negative
            dest[node.args[0]]=max(dest[node.args[0]],abs(power))
    for node in nodes:
        i=index[node]; children=node.args
        counter=Counter()
        if node.kind=='symbol': counter[node]=1
        for child in children:
            counter.update(counts[child]); out['adj'][i,index[child]]+=1
        counts[node]=counter
        depths[node]=0 if not children else 1+max(depths[c] for c in children)
        leaves[node]=(1 if node.kind!='number' or kernel.rational_value(node).denominator==1 else 3) if not children else 1+sum(leaves[c] for c in children)
        f=out['node'][i];f[('number','symbol','add','mul','pow').index(node.kind)]=1
        f[5]=math.log1p(len(children));f[6]=math.log1p(leaves[node]);f[7]=depths[node]/16
        f[8]=math.log1p(len(counter))
        vals=list(counter.values())
        f[9]=math.log1p(max(vals,default=0));f[10]=math.log1p(sum(vals)/max(1,len(vals)))
        f[11]=math.log1p(sum(vals))
        if node.kind=='number':
            q=kernel.rational_value(node);f[12]=(q>0)-(q<0)
            f[13]=math.log1p(abs(q.numerator).bit_length());f[14]=math.log1p(q.denominator.bit_length())
        if node.kind=='pow':f[15]=math.tanh(int(kernel.rational_value(node.args[1]))/8)
        f[16]=node.kind=='pow' and kernel.rational_value(node.args[1])<0
        # Local variable statistics: no root-dependent features in Stage A.
        f[17]=math.log1p(sum(c*c for c in vals));f[18]=bool(counter)
        f[19]=node.kind=='symbol' and bool(node.assumptions)
        out['level'][i]=depths[node];out['node_mask'][i]=1
    for j,symbol in enumerate(variables):
        out['variable_mask'][j]=1
        out['variable'][j]=[math.log1p(counts[expr][symbol]),math.log1p(positive[symbol]),
                           math.log1p(negative[symbol]),float(designated is not None and symbol==designated),
                           float(bool(symbol.assumptions)),0,0,1]
    out['goal'][('leaf_count','dag_size','term_count','depth').index(goal.measure)]=1
    out['goal'][4:]=[goal.required_form is not None,math.log1p(budget.seconds)/10,
                    math.log1p(budget.max_actions)/10,budget.max_depth/16,
                    math.log1p(len(conditions)),1]
    return PreparedFeatures(expr, nodes, index, by_digest, var_index, shape, out).encode(actions)


class PreparedFeatures:
    """Owning state features reused across independent candidate panels."""
    def __init__(self, expr, nodes, index, by_digest, var_index, shape, arrays):
        self.expr,self.nodes,self.index=expr,nodes,index
        self.by_digest,self.var_index,self.shape=by_digest,var_index,shape
        self.arrays=arrays

    def encode(self, actions):
        if any(a.version == ACTION_V3 for a in actions):
            raise ValueError('graph feature/checkpoint contract does not support catalogue v3')
        if len(actions)>self.shape.actions:raise ResourceLimit('network candidate panel exceeds bound')
        expr,nodes,index=self.expr,self.nodes,self.index
        by_digest,var_index=self.by_digest,self.var_index
        out=dict(self.arrays)
        for key in ('target','operation','action_variable','has_variable','subset','arguments','action_mask'):
            out[key]=np.zeros_like(out[key])
        source=kernel.digest(expr)
        inner=('factor','cancel','together','expand','factor_content')
        for j,action in enumerate(actions):
            if action.source!=source or action.target not in by_digest:raise ValueError('stale or absent neural candidate')
            out['target'][j]=by_digest[action.target];out['operation'][j]=OPERATIONS_V2.index(action.operation)
            args=action.arguments
            if args.variable:
                if args.variable not in var_index:raise ValueError('candidate variable absent')
                out['action_variable'][j]=var_index[args.variable];out['has_variable'][j]=1
            if args.inner_op:out['arguments'][j,inner.index(args.inner_op)]=1
            out['arguments'][j,5+('','factor','together').index(args.coeff_op)]=1
            out['arguments'][j,8]=math.log1p(len(args.subset));out['arguments'][j,9]=bool(args.variable)
            if args.subset:
                target=nodes[by_digest[action.target]]
                if target.kind!='add' or max(args.subset)>=len(target.args):raise ValueError('stale subset')
                for k in args.subset:out['subset'][j,index[target.args[k]]]+=1/len(args.subset)
            out['action_mask'][j]=1
        return out


def prepare_features(expr, *, shape=None, goal=None, budget=None, conditions=(), designated=None):
    shape=shape or Shape()
    arrays=encode(expr,(),shape=shape,goal=goal,budget=budget,conditions=conditions,designated=designated)
    nodes=kernel.validate(expr,budget or Budget())
    return PreparedFeatures(expr,nodes,{node:i for i,node in enumerate(nodes)},
                            {kernel.digest(node):i for i,node in enumerate(nodes)},
                            {kernel.digest(v):i for i,v in enumerate(kernel.symbols(expr))},shape,arrays)


def batch(rows):
    return {key:np.stack([r[key] for r in rows]) for key in rows[0]}


def trim_batch(rows):
    """Remove only the unused padded node suffix, preserving every DAG node."""
    used=np.flatnonzero(np.any(rows['node_mask']>0,axis=0))
    if not len(used):raise ValueError('empty feature graph')
    n=int(used[-1])+1
    out=dict(rows)
    for key in ('node','node_mask','level'):out[key]=rows[key][:,:n]
    out['adj']=rows['adj'][:,:n,:n]
    out['subset']=rows['subset'][:,:,:n]
    return out
