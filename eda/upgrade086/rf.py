"""Adaptive Nedelec Maxwell manufactured solution: real mesh refinement, error,
power balance and independent analytic field reference. Existing edge element
engine reused rather than pretending a separate solver formulation.
"""
from typing import Any as _EDAAny
import math
import numpy as np
from ..spec import require
from ..upgrade083.emfem import EdgeFEM,C0,MU0
from ..reuse_cfd.fv3d.mesh import box_tets
from ..upgrade082.geometry import refine
def adaptive_cavity(initial: 'int'=3,rounds: 'int'=3,fraction: 'float'=.3,high_order: 'bool'=False) -> 'dict[_EDAAny, _EDAAny]':
    require(type(initial) is int and 2<=initial<=8 and type(rounds) is int and 1<=rounds<=5 and 0<fraction<=1,"Adaptive Maxwell budget")
    L=np.array([1.,.8,.7]);x,t=box_tets((initial,)*3,tuple(L));freq=2e8;w=2*math.pi*freq;er=2.;sig=.03
    eigen=(math.pi/L[0])**2+(math.pi/L[2])**2
    def exact(p: '_EDAAny') -> '_EDAAny':
        z=np.zeros(p.shape,complex);z[...,1]=np.sin(math.pi*p[...,0]/L[0])*np.sin(math.pi*p[...,2]/L[2]);return z
    def source(p: '_EDAAny') -> '_EDAAny':return (eigen-(w/C0)**2*er-1j*w*MU0*sig)/(1j*w*MU0)*exact(p)
    history=[]
    for i in range(rounds):
        f=EdgeFEM(x,t);r=f.solve(freq,er,sig,source)
        reference=exact(f.points);eta=np.sum(abs(r['E_quad']-reference)**2,axis=(1,2))*f.V/4
        total=np.sum(np.sum(abs(reference)**2,axis=(1,2))*f.V/4);error=math.sqrt(float(eta.sum()/total))
        history.append(dict(cells=len(t),dofs=r['dofs'],error=error,grade=100*(1-error),power_balance=abs(r['source_power_W']-r['loss_W'])/r['loss_W'],linear_residual=r['residual']))
        if i+1<rounds:x,t,_=refine(x,t,eta,fraction,max_cells=30000)
    if high_order:
        from ..upgrade083.higher_edge import EdgeFEM2,W
        require(len(t)<=3000,"Second-order adaptive mesh budget")
        f=EdgeFEM2(x,t);r=f.solve(freq,er,sig,source);reference=exact(f.points)
        norm=lambda a:np.einsum("eq,q,e->",np.sum(abs(a)**2,axis=2),W,f.V)
        error=math.sqrt(float(norm(r['E_quad']-reference)/norm(reference)))
        history.append(dict(cells=len(t),dofs=r['dofs'],error=error,grade=100*(1-error),power_balance=abs(r['source_power_W']-r['loss_W'])/r['loss_W'],linear_residual=r['residual'],order=2))
    return dict(history=history,scope="manufactured-reference-driven adaptive PEC edge FEM; reference-assisted estimator, not arbitrary CAD industrial convergence")
