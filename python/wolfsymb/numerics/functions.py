"""Shape, domain and precision contracts for scalar/vector numerical functions."""
from dataclasses import dataclass
import sys
from .cache import caches, context_key, assumption_key, _MISSING
from fractions import Fraction
from .. import api
from ..errors import UnsupportedDomainError
from .values import NumericValue, NumericArray, context, scalar, input_precision, from_point, flatten, _MachineContext


_VECTOR_MAX_OUTPUTS=4096
_VECTOR_MAX_NODES=20000
_VECTOR_MAX_EDGES=250000
_INSPECTION_MIN_NODES=4096
_INSPECTION_MAX_BYTES=2*1024*1024
_INSPECTION_MAX_EDGES=250000
_MACHINE_PROGRAM_MIN_NODES=256


@dataclass(frozen=True)
class JacobianEstimate:
    values: tuple
    method: str
    error_estimate: object = None
    certified: bool = False


def _point_expr(v,ctx):
    # mpmath mantissas are exact dyadics; carry the represented point into Arb exactly.
    def real(x):
        if hasattr(x,'_mpf_'):
            sign,man,ex,_=x._mpf_
            f=Fraction((-1 if sign else 1)*man)*Fraction(2)**ex
        else:
            f=Fraction(float(x))
        return api.number(f,ctx)
    if getattr(v,'imag',0):
        return real(v.real)+api.import_(api.I,ctx)*real(v.imag)
    return real(v.real if hasattr(v,'real') else v)


class NumericFunction:
    """Callbacks use f(*coordinates); arbitrary-precision callbacks must accept ctx=.

    A callback's precision contract is checked at the return boundary. It is never
    certified without a separately validated interval extension (not supplied here).
    """
    def __init__(self, function, variables=None, *, dimension=1, shape=(), precision='machine',
                 jacobian=None, domain=None, holomorphic=False):
        self.domain=tuple(domain) if domain is not None else None
        self.holomorphic=holomorphic
        self._jac_callback=jacobian
        self._expressions=None
        self._compiled=None
        self._inspection=None
        self._inspection_bytes=0
        if isinstance(function,api.Expr) or isinstance(function,(list,tuple)):
            self.shape,exprs=flatten(function)
            if len(self.shape)>1:raise ValueError('NumericFunction outputs must be scalar or a vector')
            self._expressions=tuple(api._as_expr(e) for e in exprs)
            variables=[variables] if isinstance(variables,api.Expr) else variables
            self.variables=tuple(variables or sorted(set().union(*(api.free_symbols(e) for e in self._expressions)),key=str))
            if any(v.kind!='symbol' for v in self.variables) or len(set(self.variables))!=len(self.variables):
                raise ValueError('variables must be distinct symbols')
            if any(api.free_symbols(e)-set(self.variables) for e in self._expressions):
                raise ValueError('expression has unbound variables')
            self.dimension=len(self.variables);self.precision_limit=None
            stats={};nodes=_walk_many(self._expressions,stats=stats)
            self.holomorphic=all(n.head.is_builtin and n.name not in ('abs','re','im','conjugate','arg','piecewise','floor','ceil','sign','min','max')
                                 for n in nodes if n.kind=='call')
            # Reuse structural inspection only; numerical constants/programs are
            # still prepared independently for each precision and assumption key.
            weight=256+64*len(nodes)+8*len(self._expressions)
            if (len(nodes)>=_INSPECTION_MIN_NODES and weight<=_INSPECTION_MAX_BYTES and stats['edges']<=_INSPECTION_MAX_EDGES
                    and len(self._expressions)<=_VECTOR_MAX_OUTPUTS):
                self._inspection=(self._expressions,tuple(nodes),stats['edges'])
                self._inspection_bytes=weight
            self._derivatives=None
        else:
            from ..codegen import CompiledFunction
            if isinstance(function,CompiledFunction):
                self._compiled=function;dimension=function.nin;shape=() if function.nout==1 else (function.nout,)
                precision='machine'
            if not callable(function):raise TypeError('a numeric function needs expressions or a callable')
            self.dimension=dimension;self.shape=tuple(shape)
            self.precision_limit=15 if precision=='machine' else (None if precision=='arbitrary' else int(precision))
            self._callback=function
        if self.dimension<1 or len(self.shape)>1 or any(n<1 for n in self.shape):
            raise ValueError('positive input dimension and scalar/vector output shape required')
        if self.domain is not None and len(self.domain)!=self.dimension:
            raise ValueError('domain must have one interval per input')

    @property
    def derivative_method(self):
        return 'symbolic' if self._expressions is not None else ('supplied' if self._jac_callback is not None or self._compiled and self._compiled.jacobian else 'central difference (estimated error)')

    def _check(self,xs,digits,ctx):
        if len(xs)!=self.dimension:raise ValueError('wrong number of function inputs')
        if self.precision_limit is not None and digits>self.precision_limit:
            raise UnsupportedDomainError(f'function supports at most {self.precision_limit} digits; requested {digits}')
        if self.domain is not None:
            for x,(lo,hi) in zip(xs,self.domain):
                if ctx.im(x) or (lo is not None and x<scalar(lo,ctx)) or (hi is not None and x>scalar(hi,ctx)):
                    raise UnsupportedDomainError('point outside numeric function domain')

    def _values(self,xs,ctx,digits):
        self._check(xs,digits,ctx)
        if self._expressions is not None:
            vals=self._eval_vector(xs,ctx,digits) if len(self._expressions)>1 else [self._eval_expr(self._expressions[0],xs,ctx,digits)]
        elif self._compiled is not None:
            result=self._compiled([complex(x) if self._compiled.complex else float(x) for x in xs])
            vals=list(result[0] if self._compiled.jacobian else result)
        else:
            result=self._callback(*xs,ctx=ctx) if self.precision_limit is None else self._callback(*xs)
            shape,vals=flatten(result)
            if shape!=self.shape:raise ValueError(f'callback returned shape {shape}; expected {self.shape}')
            self._check_return(vals,digits)
        vals=[scalar(v,ctx) for v in vals]
        if any(not ctx.isfinite(v) for v in vals):raise UnsupportedDomainError('numeric function returned a nonfinite value')
        return vals

    def _check_return(self,vals,digits):
        for v in vals:
            if hasattr(v,'_mpf_') or hasattr(v,'_mpc_'):
                if v.context.dps<digits:raise UnsupportedDomainError('callback used a lower-precision mpmath context')
            else:
                p=input_precision(v)
                if p is not None and p<digits:raise UnsupportedDomainError('callback returned insufficient-precision data')

    def _eval_expr(self,e,xs,ctx,digits,*,portable=False):
        # A prepared DAG program avoids repeated lowering or rebuilding substitutions
        # during each nonlinear iteration. Unsupported heads use the Arb engine.
        api.check_abort()
        key=(e.context,e,self.variables,context_key(ctx),assumption_key())
        if portable:key=('portable',)+key
        cache=caches()[0];program=cache.get(key)
        if program is _MISSING:
            inspected=self._inspection
            nodes=inspected[1] if inspected is not None and inspected[0]==(e,) else _walk(e)
            instructions=_lower_instructions(nodes,self.variables,ctx)
            program=None
            if instructions is not None:
                if not portable:program=_machine_program(instructions,self.variables,ctx)
                if program is None:program=_compile_program(instructions,ctx)
            weight=_program_weight(program,nodes,self.variables)
            api.check_abort()
            cache.put(key,program,weight)
        if program is None:
            subs={v:_point_expr(x,e.context) for v,x in zip(self.variables,xs)}
            b=api.evaluate(e,subs,backend='arb',digits=digits)
            return scalar(b,ctx)
        native=getattr(api._core,'MachineArithmeticProgram',None)
        if native is not None and isinstance(program,native):
            if isinstance(ctx,_MachineContext) and all(isinstance(x,(float,int)) for x in xs):
                value=program(xs)
                if value is not None:return value
            # Complex points and exceptional intermediate arithmetic retain the
            # original Python behavior, in a separately accounted cache entry.
            return self._eval_expr(e,xs,ctx,digits,portable=True)
        return program(xs)

    def _eval_vector(self,xs,ctx,digits):
        """Share a single DAG/program across outputs, with bounded preparation."""
        api.check_abort()
        expressions=self._expressions
        key=('vector',tuple(dict.fromkeys(e.context for e in expressions)),expressions,
             self.variables,context_key(ctx),assumption_key())
        cache=caches()[0];program=cache.get(key)
        if program is _MISSING:
            inspected=self._inspection
            if len(expressions)>_VECTOR_MAX_OUTPUTS:nodes=None
            elif inspected is not None and inspected[0]==expressions:
                nodes=inspected[1] if len(inspected[1])<=_VECTOR_MAX_NODES and inspected[2]<=_VECTOR_MAX_EDGES else None
            else:nodes=_walk_many(expressions,max_nodes=_VECTOR_MAX_NODES,max_edges=_VECTOR_MAX_EDGES)
            # Large/unsupported vectors use the existing per-output evaluator.
            # Retain only a small negative entry, never a huge rejected program.
            instructions=None if nodes is None else _lower_instructions(nodes,self.variables,ctx)
            if instructions is None:
                program=None;weight=512+8*(len(expressions)+len(self.variables))
            else:
                positions={n:i for i,n in enumerate(nodes)}
                outputs=tuple(positions[e] for e in expressions)
                program=_compile_program(instructions,ctx,outputs)
                weight=_program_weight(program,nodes,self.variables)+8*len(expressions)
                if weight>cache.budget:
                    program=None;weight=512+8*(len(expressions)+len(self.variables))
            api.check_abort()
            cache.put(key,program,weight)
        if program is None:return [self._eval_expr(e,xs,ctx,digits) for e in expressions]
        return program(xs)

    def __call__(self,*xs,digits=15):
        for x in xs:
            p=input_precision(x)
            if p is not None and digits>p:raise UnsupportedDomainError('input accuracy is below requested precision')
        ctx=context(digits,shared=self._expressions is not None);values=self._values([scalar(x,ctx) for x in xs],ctx,digits)
        converted=tuple(from_point(v,digits,ctx,source='function evaluation (not certified)') for v in values)
        return converted[0] if not self.shape else NumericArray(self.shape,converted)

    def _jacobian(self,xs,ctx,digits,*,evaluate=None,sparse=False):
        self._check(xs,digits,ctx)
        if sparse:
            try:import scipy.sparse
            except ImportError:sparse=False
        if self._expressions is not None:
            try:
                if sparse and digits<=15:
                    if not hasattr(self,'_sparse_derivatives'):
                        positions={v:k for k,v in enumerate(self.variables)}
                        entries=[]
                        for i,e in enumerate(self._expressions):
                            for v in api.free_symbols(e):
                                derivative=api.diff(e,v)
                                if derivative!=api.number(0,e.context):entries.append((i,positions[v],derivative))
                        self._sparse_derivatives=entries
                    if len(self._sparse_derivatives)<=self.dimension*len(self._expressions)//5:
                        import scipy.sparse as sp
                        entries=self._sparse_derivatives
                        values=[self._eval_expr(e,xs,ctx,digits) for _,_,e in entries]
                        if any(not ctx.isfinite(v) for v in values):raise UnsupportedDomainError('nonfinite symbolic Jacobian')
                        matrix=sp.csc_matrix((values,([i for i,_,_ in entries],[k for _,k,_ in entries])),shape=(len(self._expressions),self.dimension))
                        return JacobianEstimate(matrix,'symbolic sparse')
                if self._derivatives is None:
                    self._derivatives=[[api.diff(e,v) for v in self.variables] for e in self._expressions]
                return JacobianEstimate(tuple(tuple(self._eval_expr(e,xs,ctx,digits) for e in row) for row in self._derivatives),'symbolic')
            except UnsupportedDomainError:
                pass  # declared derivatives without evaluators use explicit finite differences below
        if self._compiled is not None and self._compiled.jacobian:
            _,j=self._compiled(xs)
            return JacobianEstimate(tuple(tuple(scalar(v,ctx) for v in row) for row in j),'compiled symbolic')
        if self._jac_callback is not None:
            j=self._jac_callback(*xs,ctx=ctx) if self.precision_limit is None else self._jac_callback(*xs)
            if hasattr(j,'dtype') and getattr(j.dtype,'kind',None) in ('f','c','i','u'):
                import numpy as np
                if isinstance(j,np.ndarray):
                    expected=(1,self.dimension) if not self.shape else (self.shape[0],self.dimension)
                    if j.shape!=expected:raise ValueError(f'Jacobian shape {j.shape} differs from {expected}')
                    if digits<=15:
                        if j.dtype.kind in ('f','c') and np.finfo(j.dtype).precision<digits:
                            raise UnsupportedDomainError('Jacobian returned insufficient-precision data')
                        if not np.all(np.isfinite(j)):raise UnsupportedDomainError('nonfinite dense Jacobian')
                        return JacobianEstimate(j.copy(),'supplied dense')
            if hasattr(j,'tocsc'):
                import scipy.sparse as sp
                import numpy as np
                if sp.issparse(j):
                    expected=(1,self.dimension) if not self.shape else (self.shape[0],self.dimension)
                    if j.shape!=expected:raise ValueError(f'Jacobian shape {j.shape} differs from {expected}')
                    if digits>15:raise UnsupportedDomainError('sparse Jacobians currently support machine precision only')
                    self._check_return(j.data,digits)
                    if not np.all(np.isfinite(j.data)):raise UnsupportedDomainError('nonfinite sparse Jacobian')
                    return JacobianEstimate(j.tocsc(copy=True),'supplied sparse')
            shape,vals=flatten(j)
            expected=(1,self.dimension) if not self.shape else (self.shape[0],self.dimension)
            if shape==() and expected==(1,1):j=[[j]]
            elif shape!=expected:raise ValueError(f'Jacobian shape {shape} differs from {expected}')
            self._check_return(vals,digits)
            return JacobianEstimate(tuple(tuple(scalar(v,ctx) for v in row) for row in j),'supplied')
        rows=1 if not self.shape else self.shape[0];j=[[0]*self.dimension for _ in range(rows)];error=ctx.mpf(0)
        for k,x in enumerate(xs):
            h=ctx.eps**(ctx.mpf(1)/3)*max(1,abs(x));est=[]
            for step in (h,h/2):
                plus=list(xs);minus=list(xs);plus[k]+=step;minus[k]-=step
                a=evaluate(plus) if evaluate else self._values(plus,ctx,digits)
                b=evaluate(minus) if evaluate else self._values(minus,ctx,digits)
                est.append([(u-v)/(2*step) for u,v in zip(a,b)])
            for i in range(rows):
                j[i][k]=est[1][i];error=max(error,abs(est[1][i]-est[0][i]))
        return JacobianEstimate(tuple(map(tuple,j)),'central difference',error)

    def jacobian(self,*xs,digits=15):
        for x in xs:
            p=input_precision(x)
            if p is not None and digits>p:raise UnsupportedDomainError("input accuracy is below requested precision")
        ctx=context(digits)
        return self._jacobian([scalar(x,ctx) for x in xs],ctx,digits)

    def enclose(self,*xs,digits=30):
        """Certified Arb point evaluation for exact expression inputs; callbacks are not interval extensions."""
        if self._expressions is None:
            raise UnsupportedDomainError('callbacks and compiled machine functions have no certified interval extension')
        if len(xs)!=self.dimension or any(input_precision(x) is not None for x in xs):
            raise UnsupportedDomainError('enclose requires exact point inputs; uncertain data need interval propagation')
        ctx=context(digits);self._check([scalar(x,ctx) for x in xs],digits,ctx)
        out=[api.evaluate(e,dict(zip(self.variables,xs)),backend='arb',digits=digits) for e in self._expressions]
        return out[0] if not self.shape else tuple(out)

    def compose(self,inner):
        if self.dimension!=1 or inner.shape:raise ValueError('composition currently requires a scalar inner function and one outer input')
        limit=min([p for p in (self.precision_limit,inner.precision_limit) if p is not None],default=None)
        def f(*xs,ctx):return _unflatten(self._values(inner._values(xs,ctx,ctx.dps),ctx,ctx.dps),self.shape)
        if limit is None:return NumericFunction(f,dimension=inner.dimension,shape=self.shape,precision='arbitrary',domain=inner.domain,holomorphic=self.holomorphic and inner.holomorphic)
        return NumericFunction(lambda *xs:f(*xs,ctx=context(limit)),dimension=inner.dimension,shape=self.shape,precision=limit,domain=inner.domain)

    def __repr__(self):
        return f'NumericFunction({self.dimension} inputs, shape={self.shape}, precision={self.precision_limit or "arbitrary"}, derivative={self.derivative_method})'


def _unflatten(values,shape):return values[0] if not shape else values


def _walk_many(expressions,*,max_nodes=None,max_edges=None,stats=None,initial=None):
    # Iterative postorder preserves each scalar expression's arithmetic order.
    # An optional complete postorder can seed an accounting traversal. Its
    # argument-edge count is retained, so limits still include the whole graph.
    out=list(initial[0]) if initial is not None else []
    edges=initial[1] if initial is not None else 0
    seen=set(out)
    api.check_abort()
    if (max_nodes is not None and len(seen)>max_nodes or
            max_edges is not None and edges>max_edges):return None
    for e in expressions:
        stack=[(e,False)]
        while stack:
            n,ready=stack.pop()
            if ready:out.append(n);continue
            if n in seen:continue
            seen.add(n);args=n.args;edges+=len(args)
            if len(seen)%1024==0:api.check_abort()
            if (max_nodes is not None and len(seen)>max_nodes or
                    max_edges is not None and edges>max_edges):return None
            stack.append((n,True));stack.extend((a,False) for a in reversed(args) if a not in seen)
        api.check_abort()
    if stats is not None:stats['edges']=edges
    return out


def _walk(e):return _walk_many((e,))


def _lower_instructions(nodes,variables,ctx):
    positions={n:i for i,n in enumerate(nodes)};instructions=[]
    inputs={v:i for i,v in enumerate(variables)}
    names={'Gamma':'gamma','polygamma':'polygamma','zeta':'zeta','hurwitzZeta':'zeta',
           'barnesG':'barnesg','harmonicNumber':'harmonic','conjugate':'conj','abs':'fabs'}
    for n in nodes:
        api.check_abort()
        if n in inputs:instructions.append(('input',inputs[n]));continue
        if not api.free_symbols(n):instructions.append(('constant',scalar(n,ctx)));continue
        args=[positions[a] for a in n.args]
        if n.kind in ('add','mul','pow'):instructions.append((n.kind,args));continue
        name=names.get(n.name,n.name)
        fn=getattr(ctx,name,None) if n.kind=='call' and n.head.is_builtin and not n.head.orders else None
        if n.name=='harmonicNumber' and len(n.args)==2:fn=None
        if fn is None:return None
        instructions.append(('call',(fn,args)))
    return instructions


def _program_weight(program,nodes,variables):
    # Include retained key/DAG references, bytecode, constants and call slots.
    weight=512+96*len(nodes)+8*len(variables)
    if hasattr(program,'storage_bytes'):return weight+program.storage_bytes
    if program is not None:
        weight+=sys.getsizeof(program.__code__)+len(program.__code__.co_code)
        weight+=sum(sys.getsizeof(v)+sys.getsizeof(getattr(v,'_mpf_',())) for v in program.__globals__['constants'])
        weight+=8*len(program.__globals__['calls'])
    return weight


def numeric_function(function,variables=None,**kwargs):
    if hasattr(function,'as_numeric_function'):
        return function.as_numeric_function()
    return function if isinstance(function,NumericFunction) else NumericFunction(function,variables,**kwargs)


def _machine_program(instructions,variables,ctx):
    """Bounded scalar real arithmetic; no compiler subprocess or rounded-state reuse."""
    native=getattr(api._core,'MachineArithmeticProgram',None)
    if (native is None or not isinstance(ctx,_MachineContext) or
            not _MACHINE_PROGRAM_MIN_NODES<=len(instructions)<=32768 or len(variables)>250000):return None
    ops=[];args=[];constants=[];edges=0
    for kind,a in instructions:
        api.check_abort()
        value=0.0
        if kind=='input':op=0;indices=[a]
        elif kind=='constant':
            if ctx.im(a) or not ctx.isfinite(a):return None
            op=1;indices=[];value=float(ctx.re(a))
        elif kind in ('add','mul'):op=2 if kind=='add' else 3;indices=a
        elif kind=='pow':
            exponent=instructions[a[1]]
            if (exponent[0]!='constant' or ctx.im(exponent[1]) or not ctx.isfinite(exponent[1]) or
                    abs(exponent[1])>1024 or exponent[1]!=int(exponent[1])):return None
            op=4;indices=a
        else:return None
        edges+=len(indices)
        if edges>250000:return None
        ops.append(op);args.append(indices);constants.append(value)
    return native(ops,args,constants,len(variables))


def _compile_program(program,ctx,outputs=None):
    """Lower trusted DAG opcodes to straight-line Python; no expression text is executed."""
    constants=[];calls=[];lines=['def evaluate(xs):']
    for i,(kind,a) in enumerate(program):
        if kind=='input':rhs=f'xs[{a}]'
        elif kind=='constant':
            constants.append(a);rhs=f'constants[{len(constants)-1}]'
        elif kind in ('add','mul'):
            rhs=(' + ' if kind=='add' else ' * ').join(f'v{k}' for k in a)
        elif kind=='pow':
            exponent=program[a[1]]
            if exponent[0]=='constant' and not ctx.im(exponent[1]) and abs(exponent[1])<=1024 and exponent[1]==int(exponent[1]):
                rhs=f'v{a[0]} ** {int(exponent[1])}'
            else:rhs=f'power(v{a[0]},v{a[1]})'
        else:
            fn,ids=a;calls.append(fn);rhs=f'calls[{len(calls)-1}]('+','.join(f'v{k}' for k in ids)+')'
        lines.append(f'    v{i} = {rhs}')
    result=f'v{len(program)-1}' if outputs is None else '('+','.join(f'v{i}' for i in outputs)+',)'
    lines.append('    return '+result)
    env={'constants':tuple(constants),'calls':tuple(calls),'power':ctx.power,'__builtins__':{}}
    exec(compile('\n'.join(lines),'<numeric expression DAG>','exec'),env)
    return env['evaluate']
