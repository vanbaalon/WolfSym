"""Optional native real expression programs; unsupported heads retain the portable path."""
from .. import api
from .values import context,scalar
from .functions import _walk


def real_program(fn,digits):
    if digits>1200 or fn.dimension!=1 or fn.shape or fn._expressions is None or not hasattr(api._core,'RealRootProgram'):
        return None
    cache=getattr(fn,'_native_real_cache',None)
    if cache is None:cache={};fn._native_real_cache=cache
    if digits in cache:return cache[digits]
    if len(cache)>=8:cache.clear()
    ctx=context(digits+20,shared=True)
    nodes=_walk(fn._expressions[0]);positions={n:i for i,n in enumerate(nodes)}
    ops=[];deps=[];literals=[]
    names={'sin':5,'cos':6,'exp':7,'log':8,'sqrt':9,'tan':10,'sinh':11,'cosh':12,'tanh':13}
    for n in nodes:
        args=[positions[a] for a in n.args];literal='0'
        if n==fn.variables[0]:op=0;args=[]
        elif not api.free_symbols(n):
            value=scalar(n,ctx)
            if ctx.im(value):break
            op=1;args=[];literal=ctx.nstr(value,ctx.dps)
        elif n.kind=='add':op=2
        elif n.kind=='mul':op=3
        elif n.kind=='pow':
            op=14
            if not api.free_symbols(n.args[1]):
                power=scalar(n.args[1],ctx)
                if not ctx.im(power) and power==int(power) and abs(power)<=1024:
                    op=4;args=args[:1];literal=str(int(power))
        elif n.kind=='call' and n.head.is_builtin and not n.head.orders and n.name in names and len(args)==1:
            op=names[n.name]
        else:break
        ops.append(op);deps.append(args);literals.append(literal)
    else:
        cache[digits]=api._core.RealRootProgram(ops,deps,literals,digits)
        return cache[digits]
    cache[digits]=None
    return None


def itp_bracket(evaluate,ctx,lo,hi,at,rt,ft,fr,max_iterations,method):
    """Portable ITP (k1=.2/initial width, k2=2, n0=1), also a bisection control."""
    flo=evaluate([lo])[0];fhi=evaluate([hi])[0]
    threshold=ft+fr*max(abs(flo),abs(fhi))
    if flo==0 or fhi==0:
        return lo if flo==0 else hi,lo,hi,0,0,threshold,'endpoint_root',0
    if (flo>0)==(fhi>0):raise ValueError('bracket endpoints must have opposite signs')
    initial_width=hi-lo;kappa=ctx.mpf('0.2')/initial_width
    minabs=min(abs(lo),abs(hi)) if (lo>0)==(hi>0) else 0
    eps=(at+rt*minabs)/2
    if eps==0:eps=ctx.eps*max(1,abs(lo),abs(hi))*128
    radius_base=eps
    while 2*radius_base<initial_width:radius_base*=2
    radius_base*=2
    x,f=(lo,flo) if abs(flo)<abs(fhi) else (hi,fhi)
    step=initial_width;reason='iteration_limit'
    for iteration in range(1,max_iterations+1):
        width=hi-lo;mid=(lo+hi)/2;candidate=mid
        if method=='itp':
            secant=(lo*fhi-hi*flo)/(fhi-flo);displacement=mid-secant;truncation=kappa*width*width
            truncated=mid if abs(displacement)<=truncation else secant+(truncation if displacement>0 else -truncation)
            radius=max(0,radius_base-width/2);distance=mid-truncated
            candidate=truncated if abs(distance)<=radius else mid+(radius if distance<0 else -radius)
        if not lo<candidate<hi:candidate=mid
        if candidate in (lo,hi):reason='stagnation';break
        step=abs(candidate-x);x=candidate;f=evaluate([x])[0]
        if f==0:lo=hi=x;step=0;reason='residual_and_bracket';break
        if (f>0)==(flo>0):lo,flo=x,f
        else:hi,fhi=x,f
        if abs(f)<=threshold and hi-lo<=at+rt*abs(x):
            reason='residual_and_bracket';step=hi-lo;break
        radius_base/=2
    return x,lo,hi,step,abs(f),threshold,reason,iteration
