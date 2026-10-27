"""Normalized first eigenmode of -u'' = lambda u on [0,1]. No UI is launched."""
import numpy as np
from wolfsymb import solve_bvp


def solve_mode(nodes=40):
    x=np.linspace(0,1,nodes)
    # Third state integrates u^2; its endpoint condition fixes normalization.
    guess=np.vstack((np.sqrt(2)*np.sin(np.pi*x),np.sqrt(2)*np.pi*np.cos(np.pi*x),
                     x-np.sin(2*np.pi*x)/(2*np.pi)))
    def rhs(x,y,p):return np.vstack((y[1],-p[0]*y[0],y[0]**2))
    def boundary(a,b,p):return np.array([a[0],b[0],a[2],b[2]-1])
    return solve_bvp(rhs,boundary,x,guess,parameters=[9.5],
                     tolerance=1e-7,max_nodes=3000,branch_label='first positive mode guess')


if __name__=='__main__':
    result=solve_mode()
    print('Converged:',result.converged,result.reason)
    if result.converged:
        print('Eigenvalue:',result.parameters.values[0],'(analytic:',np.pi**2,')')
        print('Boundary residual:',result.boundary_residual)
        print('Sampled scaled defect:',result.max_scaled_defect)
        print('u(1/2):',result(.5).values[0])
