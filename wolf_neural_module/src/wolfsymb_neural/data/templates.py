"""Thirty construction templates; whole templates, not coefficient rows, split."""
import random
from dataclasses import dataclass

from .. import kernel
from ..serialization import digest_json

GROUPS = (
    ("shared_mass", "mixed_mass", "weighted_numerators", "repeated_propagator", "coupled_channels"),
    ("telescoping_chain", "finite_difference", "cross_cancel", "fraction_product_identity", "barycentric_sum"),
    ("nested_horner", "block_collected", "content_monomial", "sparse_variable_order", "product_sum_switch"),
    ("derivative_rational", "mixed_derivative", "jacobian_entry", "hessian_entry", "series_parameter"),
    ("nested_fraction", "symmetric_pair", "repeated_irreducible", "coprime_denominator_mix", "resolvent_identity"),
    ("disguised_zero", "separated_pair_cancel", "determinant_zero", "reciprocal_relation", "nested_disguised_one"),
)
TEMPLATES = {name: {"id":name,"group":i,"split":"train" if j<3 else "validation" if j==3 else "test"}
             for i,group in enumerate(GROUPS) for j,name in enumerate(group)}


def expression(template, seed):
    if template not in TEMPLATES: raise ValueError("unknown template")
    rng=random.Random(seed); a,b,c,d=(rng.randint(1,19) for _ in range(4))
    x,y,z,t=kernel.ws.symbols("x y z t")
    A=x+a*z+b; B=y+c*z+d; C=x+y+t+a
    f=x+a*y+b; g=x-c*y+d
    expand=lambda e:kernel.ws.expand(e,max_terms=10000)
    functions={
      "shared_mass":lambda:a/(z*z-x)+b/(z*z-y)+c/((z*z-x)*(z*z-y))+d/(x+3*y+2*z*z),
      "mixed_mass":lambda:a/(z*z-x)+b/(t*t-y)+c/((z*z-x)*(t*t-y)),
      "weighted_numerators":lambda:(x+a*y)/A+(b*x-z)/B+(c+t*x)/(A*B),
      "repeated_propagator":lambda:a/A+b/A**2+c/(A*B)+d/B,
      "coupled_channels":lambda:(a*x+b*y)/(A*C)+(c*z+d)/(B*C)+1/(A*B),
      "telescoping_chain":lambda:sum(1/((x+i*y+a*z)*(x+(i+1)*y+a*z)) for i in range(1,5)),
      "finite_difference":lambda:1/A-3/(A+y)+3/(A+2*y)-1/(A+3*y),
      "cross_cancel":lambda:expand(f*g)/A-(x*f)/A+(c*y-d)*f/A+1/B,
      "fraction_product_identity":lambda:1/(A*B)+(1/B-1/A)/(A-B)+1/C,
      "barycentric_sum":lambda:sum(1/((x+i*z+a)*(x+(i+1)*z+a)*(x+(i+2)*z+a)) for i in range(1,4))+y,
      "nested_horner":lambda:expand(((a*x+b)*x+c)*x+y*z+d),
      "block_collected":lambda:expand((y+a*z+b)*x*x+(y*y+c*z)*x+d*y),
      "content_monomial":lambda:expand(a*x*x*y*(b*x+c*y+d*z)),
      "sparse_variable_order":lambda:expand((a*x**4+b*y*y)*z*z+(c*x*x+d*y**3)*z+x*y),
      "product_sum_switch":lambda:expand((x+y)*(a*x+b*z))+(x+y)*(c*x+d*z),
      "derivative_rational":lambda:kernel.differentiate(f**3/A,x),
      "mixed_derivative":lambda:kernel.differentiate(kernel.differentiate(f**3/(A*B),x),y),
      "jacobian_entry":lambda:kernel.jacobian_entry((f*g)/(A+B),x),
      "hessian_entry":lambda:kernel.differentiate(f**3/B,y,2),
      "series_parameter":lambda:kernel.series_coefficient(1/(a+x*(y+b)+x*x*(z+c)),x,3),
      "nested_fraction":lambda:1/(a/A+b/B)+c/C,
      "symmetric_pair":lambda:a/(x+y+z)+a/(x-y+z)+b/((x+z)**2-y*y),
      "repeated_irreducible":lambda:a/(x*x+y*y+b)**2+c/(x*x+y*y+b)+z,
      "coprime_denominator_mix":lambda:(x+a)/(x*x+y*y+b)+(x+c)/(x*x+z*z+d),
      "resolvent_identity":lambda:1/A-1/(A+B)-B/(A*(A+B))+1/C,
      "disguised_zero":lambda:expand(f*g)-f*g+1/(A*B)+a/C,
      "separated_pair_cancel":lambda:expand(f*g)/A-f*g/A+1/B+a/C,
      "determinant_zero":lambda:expand((x+a*y)*(z+b*t))-x*z-b*x*t-a*y*z-a*b*y*t+1/C,
      "reciprocal_relation":lambda:1/A+1/B-(A+B)/(A*B)+1/C,
      "nested_disguised_one":lambda:(expand(f*g)-f*g+A)/A+1/B+z,
    }
    result=functions[template]()
    if not isinstance(result,kernel.ws.Expr): result=kernel.ws.number(result)
    return result


def template_seed(index,master_seed=20261023,split=None):
    candidates=[name for name,info in TEMPLATES.items() if split is None or info["split"]==split]
    name=candidates[index%len(candidates)]
    key=digest_json({"version":"scalar-templates/1","template":name,"index":index,"seed":master_seed})
    return {"id":key,"template":name,"split":TEMPLATES[name]["split"],"seed":int(key[:16],16),"index":index,"master_seed":master_seed}


def registry_manifest():
    return {"schema":"template-registry/1","status":"draft_unfrozen","equivalence_audit":"pending",
            "size_strata":"pending","templates":list(TEMPLATES.values()),"split_counts":{"train":18,"validation":6,"test":6}}
