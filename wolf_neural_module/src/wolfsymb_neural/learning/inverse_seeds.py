"""Original, deliberately easy factor/expand controls with a checked inverse.

Fifty coefficient instances are ONE construction mechanism, not fifty families.
These controls are separate from natural computation intermediates.
"""
from .. import kernel
from ..serialization import digest_json
from ..data.authored_extra_families import E,V,mul

VERSION='owned-inverse-scramble/1'


def seeds(count=50):
    if type(count) is not int or not 1<=count<=256:raise ValueError('inverse seed bound')
    for index in range(count):
        x,y=V('x y');a=index+3;n=4+index%2
        compact=mul(x+(j+1)*y+a+j*j for j in range(n))
        source=kernel.ws.expand(compact)
        # These are construction invariants, not supplied simplification labels.
        if kernel.ws.factor(source)!=compact or kernel.ws.expand(compact)!=source:
            raise ValueError('factor/expand inverse construction unavailable')
        yield {'id':digest_json([VERSION,index]),'expression_cbor':kernel.encode(source),'conditions':(),
            'split':'train','component':VERSION+'/factor-expand',
            'provenance':{'source':'original_constructor','constructor_version':VERSION,'index':index,
                'external_expression_used':False,'control':'verified_inverse_scramble','construction':'expand original product of monic linear factors'}}


def regenerate(provenance):
    return next(r for r in seeds(provenance['index']+1) if r['provenance']['index']==provenance['index'])
