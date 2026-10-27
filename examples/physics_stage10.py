"""Certified matrix-system and logarithmic-basis example (python examples/physics_stage10.py)."""
from fractions import Fraction
from wolfsymb import RationalLinearSystem, symbol
from wolfsymb.hypergeom import ContinuationPath
x=symbol('x')
oscillator=RationalLinearSystem.from_scalar([1,0,1],x)
solution=oscillator.solve([1,0],point=0)
print('Oscillator at 1/3:',solution(Fraction(1,3),digits=30))
conditioned=oscillator.boundary_solution([(0,[1,0],0),(1,[1,0],1)],basepoint=0)
print('Boundary-selected solution at 1/2:',conditioned(Fraction(1,2),digits=30))
jordan=RationalLinearSystem([[0,1/x],[0,0]],x)
basis=jordan.local_basis(0)
print('Exact logarithmic basis:',basis.series_exact(4))
loop=ContinuationPath.circle(centre=0,radius=Fraction(1,4))
print('Monodromy in this basis:',jordan.monodromy(loop,basis=basis,digits=30).matrix)
