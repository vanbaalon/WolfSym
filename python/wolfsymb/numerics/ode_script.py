"""Bounded NDSolve adapters and reusable rule-style numerical substitutions."""
from .. import api
from ..errors import UnsupportedDomainError, NumericalPrecisionError
from .ode import ODEEvent, ODEComponent
from .ode_equations import ndsolve, _nodes
from .functions import NumericFunction
from .values import scalar,from_point,context,input_precision


class ODEExpression:
    def __init__(self,expr,components,bindings=None):
        self.expr=expr;self.components=components;self.bindings=dict(bindings or {})
        self.error_info={"source_error":None,"interpolation_error":None,"global_ode_error":"unproved"}
        self.variables=tuple(sorted(api.free_symbols(expr)-set(self.bindings),key=str))
        self.digits=min(v.solution.working_digits for v in components.values())
    def __call__(self,*values,digits=None):
        digits=self.digits if digits is None else digits
        if digits>self.digits:raise UnsupportedDomainError('cannot promote ODE solution precision')
        if len(values)!=len(self.variables):raise ValueError('one argument per remaining ODE-expression variable')
        bindings=dict(self.bindings);bindings.update(zip(self.variables,values));c=context(digits)
        for v in bindings.values():
            p=input_precision(v)
            if p is not None and p<digits:raise UnsupportedDomainError('insufficient argument precision')
        expr=self.expr;temps=[];points=[]
        for node in list(_nodes(expr)):
            if node.kind!='call' or not any(key[0]==node.name for key in self.components):continue
            if len(node.args)!=1:raise UnsupportedDomainError('ODE functions have one argument')
            arg=node.args[0];free=sorted(api.free_symbols(arg),key=str)
            if set(free)-set(bindings):raise ValueError('unbound ODE argument')
            x=NumericFunction(arg,free)._values([scalar(bindings[v],c) for v in free],c,digits)[0] if free else scalar(arg,c)
            order=sum(node.head.orders)
            key=(node.name,order)
            if key in self.components:component=self.components[key];order=0
            elif (node.name,0) in self.components:component=self.components[(node.name,0)]
            else:raise UnsupportedDomainError('no rule for this ODE derivative')
            value=component._value(x,order)
            temp=api.symbol(f'odeResult{len(temps)}')
            while temp in api.free_symbols(expr):temp=api.symbol(str(temp)+'x')
            expr=api.replace(expr,node,temp);temps.append(temp);points.append(value)
        free=sorted(api.free_symbols(expr)-set(temps),key=str)
        if free:
            points.extend(scalar(bindings[v],c) for v in free);temps.extend(free)
        if not temps:return from_point(scalar(expr,c),digits,c)
        value=NumericFunction(expr,temps)._values(points,c,digits)[0]
        return from_point(value,digits,c,source='ODE rule substitution; global error unproved')
    def bind(self,rules):
        bindings=dict(self.bindings)
        for k,v in rules:
            if not isinstance(k,api.Expr) or k.kind!='symbol':raise UnsupportedDomainError('ODE expression substitution requires symbol rules')
            bindings[k]=v
        out=ODEExpression(self.expr,self.components,bindings)
        return out if out.variables else out()
    def as_numeric_function(self):
        if len(self.variables)!=1:raise UnsupportedDomainError('ODE expression adaptation needs one remaining variable')
        variable=self.variables[0]
        nodes=[node for node in _nodes(self.expr) if node.kind=='call' and any(key[0]==node.name for key in self.components)]
        domain=None
        if all(list(node.args)==[variable] for node in nodes):
            domains=[component.solution.domain for component in self.components.values()]
            c=context(self.digits)
            domain=((max((d[0] for d in domains),key=lambda v:scalar(v,c)),min((d[1] for d in domains),key=lambda v:scalar(v,c))),)
        def argument(x):return from_point(x,self.digits,context(self.digits),source='optimizer/function evaluation point')
        derivative=None
        try:
            expr=ODEExpression(api.diff(self.expr,variable),self.components,self.bindings)
            available=True
            for node in _nodes(expr.expr):
                if node.kind!='call':continue
                matches=[(k,comp) for k,comp in self.components.items() if k[0]==node.name and k[1]<=sum(node.head.orders)]
                if matches:
                    key,comp=max(matches,key=lambda pair:pair[0][1]);order=sum(node.head.orders)-key[1]+comp.order
                    if order>(1 if comp.expression is not None else len(comp.jet_indices)):available=False
            if available:derivative=lambda x:[[expr(argument(x)) if expr.variables else expr()]]
        except UnsupportedDomainError:pass
        f=NumericFunction(lambda x:self(argument(x)),precision=self.digits,jacobian=derivative,domain=domain)
        f.error_info={'source_error':None,'interpolation_error':None,'global_ode_error':'unproved'}
        return f


def substitute_ode(expr,rules):
    if isinstance(expr,ODEExpression):return expr.bind(rules)
    if isinstance(expr,list):return [substitute_ode(x,rules) for x in expr]
    if isinstance(expr,api.Expr) and expr.kind=='symbol':
        for lhs,rhs in rules:
            if lhs==expr:return rhs
    components={}
    for lhs,rhs in rules:
        if not isinstance(rhs,ODEComponent):raise UnsupportedDomainError('mixed ODE/non-ODE rules are unsupported')
        components[(lhs.name,sum(lhs.head.orders)) if lhs.kind=='call' else (str(lhs),0)]=rhs
    result=ODEExpression(api._as_expr(expr),components)
    return result if result.variables else result()


def script_ndsolve(equations,functions,interval,*opts,value=False):
    from ..script import Rule
    fs=functions if isinstance(functions,list) else [functions]
    fs=[api.function(str(f),1)(interval[0]) if isinstance(f,api.Expr) and f.kind=='symbol' else f for f in fs]
    options={};events=[];eqs=[]
    for e in equations:
        if isinstance(e,ODEEvent):events.append(e)
        else:eqs.append(e)
    names={'WorkingPrecision':'digits','AccuracyGoal':'atol','PrecisionGoal':'rtol','MaxSteps':'max_steps','MaxStepSize':'max_step','Method':'method'}
    for rule in opts:
        if not isinstance(rule,tuple) or len(rule)!=2 or str(rule[0]) not in names:raise UnsupportedDomainError('unsupported NDSolve option')
        key=names[str(rule[0])]
        if key in options:raise ValueError('duplicate NDSolve option')
        v=rule[1]
        if key in ('atol','rtol'):v=api.rational(1,10**int(str(v)))
        elif key in ('digits','max_steps'):v=int(str(v))
        elif key=='method':
            v={'ExplicitRungeKutta':'DOP853','StiffnessSwitching':'BDF'}.get(v,v)
            if v not in ('DOP853','Radau','BDF','Taylor','Exponential','auto'):raise UnsupportedDomainError('unsupported NDSolve Method; EventLocator actions require explicit ODEEvent/WhenEvent subset')
        options[key]=v
    sol=ndsolve(eqs,fs,interval,events=events,**options)
    if not sol.complete:raise NumericalPrecisionError('NDSolve: '+sol.reason)
    components=list(sol.outputs)
    if value:return components if isinstance(functions,list) else components[0]
    return [[Rule((f if any(f.head.orders) else api.symbol(f.name),component)) for f,component in zip(fs,components)]]


SCRIPT_FUNCTIONS={
 'ndsolve':script_ndsolve,
 'ndsolveValue':lambda e,f,i,*o:script_ndsolve(e,f,i,*o,value=True),
 'odeEvent':lambda e,d=0:ODEEvent(e,True,int(str(d))),
}
