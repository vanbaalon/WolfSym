"""Authored normalized Dirichlet mode: y''=-lambda*y, integral(y^2)=1."""
from fractions import Fraction as F
import wolfsymb as w


def solve(mode='sensitivity'):
    def factory(p,ctx):
        return w.ODESystem(lambda t,y,ctx:[y[1],-p[0]*y[0],y[0]**2],dimension=3,precision='arbitrary',
                          jacobian=lambda t,y,ctx:[[0,1,0],[-p[0],0,0],[2*y[0],0,0]])
    extra={} if mode=='difference' else dict(
        sensitivity_rhs=lambda t,y,p,ctx:[[0,0],[-y[0],0],[0,0]],
        initial_jacobian=lambda p,ctx:[[0,0],[0,1],[0,0]],
        boundary_jacobian=lambda a,b,p,ctx:([[0,0,0],[0,0,0]],[[1,0,0],[0,0,1]],[[0,0],[0,0]]))
    return w.shooting_solve(factory,lambda p,ctx:[0,p[1],0],lambda a,b,p,ctx:[b[0],b[2]-1],(0,1),[9,4],
        residual_tolerance=F(1,10**9),ode_options={'rtol':F(1,10**11),'atol':F(1,10**13)},**extra)
