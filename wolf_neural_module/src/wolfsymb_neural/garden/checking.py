"""Independent arithmetic for admitted endpoints and sampled graph edges."""
import random
from fractions import Fraction

from .. import kernel
from ..check import evaluate_fraction
from ..contracts import Budget
from ..errors import VerificationError


class EndpointChecker:
    def __init__(self, source, budget=None):
        self.source, self.budget = source, budget or Budget()
        self.variables = kernel.symbols(source)
        rng = random.Random(int(kernel.digest(source),16))
        self.points = []
        nodes = kernel.validate(source,self.budget)
        for _ in range(128):
            point = {s:Fraction(rng.randint(-127,127),rng.randint(1,7)) for s in self.variables}
            try:
                value = evaluate_fraction(source,point,budget=self.budget,nodes=nodes)
            except ZeroDivisionError:
                continue
            self.points.append((point,value))
            if len(self.points)==32: break
        if len(self.points)<8:
            raise VerificationError("not enough defined independent source points")

    def check(self, expression):
        if set(kernel.symbols(expression))-set(self.variables):
            raise VerificationError("transformation introduced a new symbol")
        nodes = kernel.validate(expression,self.budget)
        passed = 0
        for point,expected in self.points:
            try:
                actual=evaluate_fraction(expression,point,budget=self.budget,nodes=nodes)
            except ZeroDivisionError:
                continue
            if actual!=expected:
                raise VerificationError("independent garden endpoint disagrees")
            passed+=1
            if passed==8:
                return {"checker":"fraction-endpoint/2","status":"passed","points":8}
        raise VerificationError("insufficient defined endpoint points")


def evaluate_modular(expression, point, prime, budget, nodes=None):
    values = {}
    for node in kernel.validate(expression,budget) if nodes is None else nodes:
        if node.kind=="number":
            q=kernel.rational_value(node)
            values[node]=(q.numerator%prime)*pow(q.denominator%prime,-1,prime)%prime
        elif node.kind=="symbol": values[node]=point[node]
        elif node.kind=="add": values[node]=sum(values[a] for a in node.args)%prime
        elif node.kind=="mul":
            value=1
            for arg in node.args: value=value*values[arg]%prime
            values[node]=value
        else:
            base,exp=node.args
            values[node]=pow(values[base],int(kernel.rational_value(exp)),prime)
    return values[expression]


def check_modular(before,after,edge_id,budget):
    if int(edge_id[:16],16)%20:
        return {"checker":"independent-modular/1","status":"not_sampled","points":0}
    primes=(2147483647,2147483629)
    variables=sorted(set(kernel.symbols(before))|set(kernel.symbols(after)),key=lambda s:(s.name,s.assumptions))
    left_nodes,right_nodes=kernel.validate(before,budget),kernel.validate(after,budget)
    rng=random.Random(int(edge_id,16)); passed=0
    for prime in primes:
        count=0
        for _ in range(128):
            point={s:rng.randrange(1,prime) for s in variables}
            try:
                left=evaluate_modular(before,point,prime,budget,left_nodes)
                right=evaluate_modular(after,point,prime,budget,right_nodes)
            except ValueError: continue  # a denominator is zero modulo p
            if left!=right: raise VerificationError("modular garden edge disagrees")
            count+=1; passed+=1
            if count==8: break
        if count<8: raise VerificationError("modular edge check inconclusive")
    return {"checker":"independent-modular/1","status":"passed","points":passed,"primes":list(primes)}
