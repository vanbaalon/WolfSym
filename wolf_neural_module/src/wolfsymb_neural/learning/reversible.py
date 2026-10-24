"""Original computation seeds for checked graph supervision, without answer labels.

Construction groups, including their representation variants, stay in one split.
The held groups are a small engineering validation set, not a headline benchmark.
No notebook, textbook expression or external solver answer is used.
"""
from .. import kernel
from ..serialization import digest_json

VERSION='original-computation-graphs/1'


def seeds(per_family=12):
    if type(per_family) is not int or not 1<=per_family<=256:raise ValueError('seed count bound')
    for family in range(12):
        for index in range(per_family):
            x,y,z=kernel.ws.symbols('x y z');a=2+index;b=3+index%7;n=3+index%4
            # Twelve recipes are grouped by six generating mechanisms. Related
            # representations are never split across training and validation.
            group=family//2
            p=sum((a+(i*i+3*i+family)%11)*x**i for i in range(n+1))
            q=x+b; r=y+a
            if group==0:expr=kernel.ws.expand(p*(y+b))+(z+a)*p
            elif group==1:expr=kernel.ws.expand((x+a)**n-y**n)/(x+a-y)+p/(z+b)
            elif group==2:expr=sum((a+i)/(x+i+b) for i in range(n))+p/(y+a)
            elif group==3:expr=kernel.ws.expand((x+a)*(y+b)*(x+y+z))+(z+b)*kernel.ws.expand((x+a)*(y+b))
            elif group==4:expr=kernel.ws.expand(p*q)/(q*(y+b))+sum((b+i)*y**i for i in range(n+1))
            else:expr=kernel.ws.expand((x+a)**n+(y+b)**n)+(x+y+a)*kernel.ws.expand((x+a)**(n-1))
            if family%2:expr=expr/(z+a)+(x+y)/(z+b)
            ident=digest_json([VERSION,family,index])
            yield {'id':ident,'expression_cbor':kernel.encode(expr),'component':f'{VERSION}/mechanism-{group}',
                'split':'train' if group<4 else 'validation',
                'provenance':{'source':'original_constructor','constructor_version':VERSION,'family':family,'index':index,
                    'ancestry':f'mechanism-{group}','external_expression_used':False}}


def regenerate(provenance):
    return next(r for r in seeds(provenance['index']+1)
                if r['provenance']['family']==provenance['family'] and r['provenance']['index']==provenance['index'])
