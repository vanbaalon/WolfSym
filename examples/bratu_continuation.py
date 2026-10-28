"""Follow the real Bratu family through its parameter turning point."""
import numpy as np
from wolfsymb import solve_bvp, continue_bvp


def rhs(x,y,p):return np.vstack((y[1],-p*np.exp(y[0])))
def boundary(a,b,p):return np.array([a[0],b[0]])
def rhs_jacobian(x,y,p):
    e=np.exp(y[0]);j=np.zeros((2,2,x.size));j[0,1]=1;j[1,0]=-p*e
    return j,np.vstack((np.zeros(x.size),-e))
def boundary_jacobian(a,b,p):
    return np.array([[1.,0],[0,0]]),np.array([[0.,0],[1,0]]),np.zeros(2)


def seeds(nodes=40,tolerance=1e-7):
    x=np.linspace(0,1,nodes)
    result=[]
    for p in (0.,.1):
        s=solve_bvp(lambda x,y:rhs(x,y,p),lambda a,b:boundary(a,b,p),x,np.zeros((2,nodes)),
            rhs_jacobian=lambda x,y:rhs_jacobian(x,y,p)[0],
            boundary_jacobian=lambda a,b:boundary_jacobian(a,b,p)[:2],
            tolerance=tolerance,max_nodes=1000)
        result.append((p,s))
    return result


def trace(nodes=40,steps=40,**options):
    return continue_bvp(rhs,boundary,*seeds(nodes),steps=steps,
        rhs_jacobian=rhs_jacobian,boundary_jacobian=boundary_jacobian,
        branch_id='bratu-positive',**options)


if __name__=='__main__':
    branch=trace()
    print('Completed:',branch.completed,branch.reason)
    print('Accepted points:',len(branch.points),'turning intervals:',branch.turning_intervals)
    for point in branch.points[::5]:
        print(point.index, 'lambda=',round(point.parameter,7), 'u(1/2)=',round(float(point.solution.sample(.5)[0]),7))
