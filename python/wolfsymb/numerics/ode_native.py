"""Per-solve native real expression programs; unsupported graphs remain portable.

Uses the existing ordered DAG lowering, without reassociation or source copying.
Only sums, products, squares and reciprocals are admitted in this first boundary.
"""
from .. import api
from ..errors import UnsupportedDomainError
from .functions import _walk_many,_lower_instructions


class Evaluator:
    def __init__(self,fn,c,stats,label,*,automatic=False):
        self.c=c;self.bits=c.prec;self.stats=stats;self.label=label;self.program=None
        native=getattr(api._core,'ArfODEProgram',None)
        if (native is None or fn._expressions is None or not 54<=c.prec<=4000 or
                c._prec_rounding[1]!='n' or fn.dimension>1025 or len(fn._expressions)>4096):return
        nodes=_walk_many(fn._expressions,max_nodes=8192,max_edges=65536)
        if nodes is None:return
        if automatic and len(nodes)<32:return
        try:lowered=_lower_instructions(nodes,fn.variables,c)
        except (UnsupportedDomainError,ValueError,OverflowError):return
        if lowered is None:return
        # Small/affine RHS tapes do not reliably amortize the native boundary.
        if automatic and not any(op=='pow' for op,args in lowered):return
        code=[];constants=[]
        for op,args in lowered:
            api.check_abort();value=c.zero
            if op=='input':item=(0,[args])
            elif op=='constant':
                if c.im(args) or not c.isfinite(args):return
                item=(1,[]);value=c.re(args)
            elif op in ('add','mul'):item=(2 if op=='add' else 3,args)
            elif op=='pow':
                exponent=lowered[args[1]]
                if exponent[0]!='constant':return
                if exponent[1]==2:item=(4,[args[0]])
                elif exponent[1]==-1:item=(5,[args[0]])
                else:return
            else:return
            code.append(item);constants.append(value)
        positions={e:i for i,e in enumerate(nodes)}
        try:self.program=native(code,[positions[e] for e in fn._expressions],constants,fn.dimension,c.prec)
        except (ValueError,OverflowError):return
        stats[label+'_prepared']=True

    def __call__(self,xs):
        api.check_abort();c=self.c
        if self.program is None:return None
        if c.prec!=self.bits or c._prec_rounding[1]!='n' or any(c.im(v) for v in xs):
            self.stats[self.label+'_fallbacks']+=1;return None
        try:raw=self.program.evaluate(xs)
        except (ValueError,OverflowError):
            self.stats[self.label+'_fallbacks']+=1;return None
        self.stats[self.label+'_evaluations']+=1
        return [c.make_mpf(v) for v in raw]


def statistics():
    return {f'{label}_{field}':False if field=='prepared' else 0
            for label in ('rhs','jacobian') for field in ('prepared','evaluations','fallbacks')}


def state_jacobian(system,c,stats):
    """Prepare only structurally present state derivatives; never a time column."""
    if (system.rhs is None or not 4<=system.dimension<=256 or
            getattr(api._core,'ArfODEProgram',None) is None):return None
    positions=[];exprs=[]
    for i,(e,row) in enumerate(zip(system.rhs,system.jacobian_sparsity)):
        for j,present in enumerate(row):
            if present:
                if len(exprs)>=4096:return None
                api.check_abort();positions.append((i,j));exprs.append(api.diff(e,system.states[j]))
    if not exprs:return None
    from .functions import NumericFunction
    evaluator=Evaluator(NumericFunction(exprs,(system.time,*system.states)),c,stats,'jacobian')
    if evaluator.program is None:return None
    return evaluator,positions
