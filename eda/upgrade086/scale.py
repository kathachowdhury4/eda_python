"""Matrix-free 3D Dirichlet Poisson + fast sine transform preconditioner.
Independent manufactured multimode solution; no assembled 7-point CSR.
"""
from typing import Any as _EDAAny
import time
import numpy as np
from scipy.fft import dstn,idstn
from scipy.sparse.linalg import LinearOperator,cg
from ..spec import require

def large_poisson(shape: 'list[_EDAAny]',contrast: 'float'=0.,tolerance: 'float'=1e-9) -> 'dict[_EDAAny, _EDAAny]':
    require(type(shape) is list and len(shape)==3 and all(type(n) is int and 4<=n<=160 for n in shape) and np.prod(shape)<=2500000,"3D scale grid budget")
    require(0<=contrast<=.9 and 1e-12<=tolerance<=1e-4,"Poisson solver parameters")
    start=time.monotonic();shape=tuple(shape);N=int(np.prod(shape));h=np.array([1/(n+1) for n in shape]);axes=[(np.arange(n)+1)*h[i] for i,n in enumerate(shape)]
    x,y,z=np.meshgrid(*axes,indexing='ij',sparse=True)
    exact=np.sin(np.pi*x)*np.sin(2*np.pi*y)*np.sin(3*np.pi*z)+.2*np.sin(5*np.pi*x)*np.sin(np.pi*y)*np.sin(2*np.pi*z)+.15*np.sin(2*np.pi*x)*np.sin(4*np.pi*y)*np.sin(np.pi*z)
    # Spatial reaction coefficient produces additional modes, avoids a one-step
    # pure eigenvector solve. For contrast=0 it reduces to pure Poisson.
    reaction=contrast*100*(1+.5*np.cos(np.pi*x)*np.cos(np.pi*y)*np.cos(np.pi*z))
    ev=sum((4/h[i]**2)*np.sin(np.pi*(np.arange(n)+1)/(2*(n+1))) .reshape(tuple(n if j==i else 1 for j in range(3)))**2 for i,n in enumerate(shape))
    def mv(v: '_EDAAny') -> '_EDAAny':
        a=v.reshape(shape);p=np.pad(a,1);u=(2*np.sum(1/h**2)+reaction)*a
        for i in range(3):
            lo=[slice(1,-1)]*3;hi=lo.copy();lo[i]=slice(0,-2);hi[i]=slice(2,None);u=u-(p[tuple(lo)]+p[tuple(hi)])/h[i]**2
        return u.ravel()
    b=mv(exact.ravel());A=LinearOperator((N,N),matvec=mv,dtype=float)
    def pre(v: '_EDAAny') -> '_EDAAny':return idstn(dstn(v.reshape(shape),type=1,norm='ortho')/ev,type=1,norm='ortho').ravel()
    M=LinearOperator((N,N),matvec=pre,dtype=float);iterations=0
    def step(v: '_EDAAny') -> None:
        nonlocal iterations
        iterations+=1
    sol,info=cg(A,b,M=M,rtol=tolerance,atol=0,maxiter=100,callback=step)
    residual=float(np.linalg.norm(mv(sol)-b)/np.linalg.norm(b));error=float(np.linalg.norm(sol-exact.ravel())/np.linalg.norm(exact))
    require(info==0 and residual<=2*tolerance and error<1e-6,"Large Poisson convergence")
    return dict(dofs=N,iterations=iterations,relative_residual=residual,relative_error=error,grade=100*(1-error),seconds=time.monotonic()-start,method="matrix-free preconditioned CG / DST constant coefficient inverse",scope="structured unit-box Dirichlet Poisson-reaction, manufactured discrete reference")
