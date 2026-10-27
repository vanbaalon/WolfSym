"""Small authored collocation fixtures with analytic independent controls."""
import numpy as np


def normalized_mode(nodes=20):
    x=np.linspace(0,1,nodes)
    y=np.vstack((np.sqrt(2)*np.sin(np.pi*x),np.sqrt(2)*np.pi*np.cos(np.pi*x),x-np.sin(2*np.pi*x)/(2*np.pi)))
    def rhs(x,y,p):return np.vstack((y[1],-p[0]*y[0],y[0]**2))
    def boundary(a,b,p):return np.array([a[0],b[0],a[2],b[2]-1])
    def jac(x,y,p):
        j=np.zeros((3,3,x.size));j[0,1]=1;j[1,0]=-p[0];j[2,0]=2*y[0]
        dp=np.zeros((3,1,x.size));dp[1,0]=-y[0]
        return j,dp
    def bcjac(a,b,p):
        ja=np.zeros((4,3));jb=np.zeros((4,3));ja[0,0]=1;jb[1,0]=1;ja[2,2]=1;jb[3,2]=1
        return ja,jb,np.zeros((4,1))
    return dict(rhs=rhs,boundary=boundary,mesh=x,guess=y,parameters=[9.5],
                rhs_jacobian=jac,boundary_jacobian=bcjac,branch_label='first positive eigenmode')


def layer(nodes=20,epsilon=.01):
    x=np.linspace(0,1,nodes);y=np.vstack((x,np.ones(nodes)))
    def rhs(x,y):return np.vstack((y[1],y[1]/epsilon))
    def jac(x,y):
        j=np.zeros((2,2,x.size));j[0,1]=1;j[1,1]=1/epsilon;return j
    return dict(rhs=rhs,boundary=lambda a,b:np.array([a[0],b[0]-1]),mesh=x,guess=y,rhs_jacobian=jac,
                boundary_jacobian=lambda a,b:(np.array([[1.,0],[0,0]]),np.array([[0.,0],[1,0]])))


def unstable(nodes=20,rate=20.):
    x=np.linspace(0,1,nodes)
    def rhs(x,y):return np.vstack((y[1],rate**2*(y[0]-np.sin(x))-np.sin(x)))
    def jac(x,y):
        j=np.zeros((2,2,x.size));j[0,1]=1;j[1,0]=rate**2;return j
    return dict(rhs=rhs,boundary=lambda a,b:np.array([a[0],b[0]-np.sin(1.)]),
                mesh=x,guess=np.zeros((2,nodes)),rhs_jacobian=jac)


def parameters(count=1,nodes=20):
    x=np.linspace(0,1,nodes);target=np.arange(1.,count+1)
    def rhs(x,y,p):return np.broadcast_to(p[:,None],y.shape)
    def bc(a,b,p):return np.concatenate((a,b-target))
    def jac(x,y,p):return np.zeros((count,count,x.size)),np.broadcast_to(np.eye(count)[:,:,None],(count,count,x.size)).copy()
    def bcjac(a,b,p):return np.vstack((np.eye(count),np.zeros((count,count)))),np.vstack((np.zeros((count,count)),np.eye(count))),np.zeros((2*count,count))
    return dict(rhs=rhs,boundary=bc,mesh=x,guess=np.zeros((count,nodes)),parameters=np.zeros(count),rhs_jacobian=jac,boundary_jacobian=bcjac)


def bratu(nodes=20,upper=False):
    x=np.linspace(0,1,nodes);y=np.zeros((2,nodes))
    if upper:y[0]=3.
    def rhs(x,y):return np.vstack((y[1],-np.exp(y[0])))
    def jac(x,y):
        j=np.zeros((2,2,x.size));j[0,1]=1;j[1,0]=-np.exp(y[0]);return j
    return dict(rhs=rhs,boundary=lambda a,b:np.array([a[0],b[0]]),mesh=x,guess=y,rhs_jacobian=jac,
                branch_label='upper guess' if upper else 'lower guess')
