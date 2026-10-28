"""Truncated power-series recurrence for analytic symbolic ODE right-hand sides.

Coefficients are computed sequentially along the expression DAG. This avoids
mpmath's extremely high precision finite-difference construction. Unsupported
heads fall back to mpmath; no unsupported series is silently approximated.
"""
from .. import api
from ..errors import UnsupportedDomainError
from .values import scalar


class TaylorProgram:
    def __init__(self,system,c):
        self.c=c;self.n=system.dimension;self.nodes=[];memo={};symbols={system.time:0,**{x:i+1 for i,x in enumerate(system.states)}}
        def add(op,args):self.nodes.append((op,args));return len(self.nodes)-1
        def product(ids):
            out=ids[0]
            for j in ids[1:]:
                # A constant series has only its zeroth coefficient. Avoid a
                # full convolution with known zero higher coefficients.
                if self.nodes[out][0]=='constant':out=add('scale',(self.nodes[out][1],j))
                elif self.nodes[j][0]=='constant':out=add('scale',(self.nodes[j][1],out))
                else:out=add('mul',(out,j))
            return out
        def power(i,p):
            if p==0:return add('constant',c.one)
            if p==1:return i
            if p<0:return add('inverse',power(i,-p))
            half=power(i,p//2);out=add('mul',(half,half))
            return add('mul',(out,i)) if p%2 else out
        def visit(e):
            if e in memo:return memo[e]
            if e in symbols:out=add('input',symbols[e])
            elif not api.free_symbols(e):out=add('constant',scalar(e,c))
            elif e.kind=='add':out=add('add',tuple(visit(x) for x in e.args))
            elif e.kind=='mul':out=product([visit(x) for x in e.args])
            elif e.kind=='pow':
                base,p=e.args
                if api.free_symbols(p):raise UnsupportedDomainError('variable Taylor exponent')
                pp=scalar(p,c);i=visit(base)
                out=power(i,int(pp)) if c.im(pp)==0 and int(pp)==pp and abs(pp)<=64 else add('power',(i,pp))
            elif e.kind=='call' and e.head.is_builtin and e.name in ('exp','log','sin','cos','conjugate','re','im'):
                out=add(e.name,visit(e.args[0]))
            else:raise UnsupportedDomainError('unsupported symbolic Taylor head')
            memo[e]=out;return out
        self.outputs=[visit(e) for e in system.rhs]
        self._native=None;self._native_prec=None

    def _prepare_native(self):
        c=self.c
        if self._native_prec==c.prec:return
        self._native_prec=c.prec;self._native=None
        cls=getattr(api._core,'NFloatTaylorProgram',None)
        codes={'input':0,'constant':1,'add':2,'scale':3,'mul':4,'inverse':5}
        if cls is None or not 15<c.dps<=1195 or self.n>512 or len(self.nodes)>4096:return
        if any(op not in codes for op,args in self.nodes):return
        # Affine graphs do not amortize point transfer reliably; retain the
        # portable recurrence unless coefficient convolutions are needed.
        if not any(op in ('mul','inverse') for op,args in self.nodes):return
        instructions=[];constants=[]
        for op,args in self.nodes:
            value=args if op=='constant' else args[0] if op=='scale' else c.zero
            if c.im(value):return
            constants.append(c.re(value))
            refs=[] if op=='constant' else [args[1]] if op=='scale' else [args] if op in ('input','inverse') else list(args)
            instructions.append((codes[op],refs))
        try:self._native=cls(instructions,self.outputs,constants,self.n,c.prec)
        except (ValueError,OverflowError):pass


    def coefficients(self,t,y,degree):
        return next(self.coefficient_orders(t,y,[degree]))

    def coefficient_orders(self,t,y,degrees):
        """Extend one local jet through increasing orders; never cache trajectories.

        Returned prefixes are independent snapshots. Dropping the iterator frees
        all scratch arrays; a different step/state/context starts a fresh jet.
        """
        degrees=list(degrees)
        if not degrees or any(not isinstance(d,int) or d<1 for d in degrees) or degrees!=sorted(set(degrees)):
            raise ValueError('Taylor trial orders must be positive and strictly increasing')
        if degrees[-1]<=512:
            self._prepare_native()
            if self._native is not None and all(self.c.im(v)==0 for v in (t,*y)):
                yielded=0;jet=None;precision=self.c.prec
                try:
                    jet=self._native.start(self.c.re(t),[self.c.re(v) for v in y],degrees[-1])
                    for degree in degrees:
                        if self.c.prec!=precision:raise ValueError('Taylor context changed')
                        raw=jet.extend(degree)
                        values=[[self.c.mpf(v) for v in row] for row in raw]
                        yielded+=1
                        yield values
                    return
                except (ValueError,OverflowError):
                    # Recompute from the original state on representation/cancellation
                    # failure. Previously yielded snapshots remain owned by the caller.
                    jet=None
                    for i,values in enumerate(self._portable_orders(t,y,degrees)):
                        if i>=yielded:yield values
                    return
        yield from self._portable_orders(t,y,degrees)

    def _portable_orders(self,t,y,degrees):
        degree=degrees[-1];wanted=iter(degrees);next_order=next(wanted)
        c=self.c;data=[[c.zero]*(degree+1) for _ in self.nodes];aux={}
        states=[[v]+[c.zero]*degree for v in y]
        for k in range(degree):
            api.check_abort()
            for j,(op,args) in enumerate(self.nodes):
                row=data[j]
                if op=='input':row[k]=(t if k==0 else c.one if k==1 else c.zero) if args==0 else states[args-1][k]
                elif op=='constant':row[k]=args if k==0 else c.zero
                elif op=='add':row[k]=sum(data[i][k] for i in args)
                elif op=='scale':row[k]=args[0]*data[args[1]][k]
                elif op=='mul':
                    a,b=[data[i] for i in args];row[k]=c.fsum(a[l]*b[k-l] for l in range(k+1))
                elif op=='inverse':
                    a=data[args];row[k]=1/a[0] if k==0 else -c.fsum(a[l]*row[k-l] for l in range(1,k+1))/a[0]
                elif op=='power':
                    i,p=args;a=data[i]
                    row[k]=a[0]**p if k==0 else c.fsum(((p+1)*l/k-1)*a[l]*row[k-l] for l in range(1,k+1))/a[0]
                elif op=='exp':
                    a=data[args];row[k]=c.exp(a[0]) if k==0 else c.fsum(l*a[l]*row[k-l] for l in range(1,k+1))/k
                elif op=='log':
                    a=data[args];row[k]=c.log(a[0]) if k==0 else (a[k]-c.fsum(l*row[l]*a[k-l] for l in range(1,k))/k)/a[0]
                elif op in ('sin','cos'):
                    a=data[args]
                    if j not in aux:aux[j]=[c.zero]*(degree+1)
                    other=aux[j]
                    if k==0:row[k]=getattr(c,op)(a[0]);other[k]=c.cos(a[0]) if op=='sin' else c.sin(a[0])
                    else:
                        row[k]=(1 if op=='sin' else -1)*c.fsum(l*a[l]*other[k-l] for l in range(1,k+1))/k
                        other[k]=(-1 if op=='sin' else 1)*c.fsum(l*a[l]*row[k-l] for l in range(1,k+1))/k
                elif op in ('conjugate','re','im'):row[k]=getattr(c,'conj' if op=='conjugate' else op)(data[args][k])
                if not c.isfinite(row[k]):raise UnsupportedDomainError('nonfinite Taylor coefficient; branch/singular point')
            for i,j in enumerate(self.outputs):states[i][k+1]=data[j][k]/(k+1)
            if k+1==next_order:
                yield [row[:next_order+1] for row in states]
                next_order=next(wanted,None)
