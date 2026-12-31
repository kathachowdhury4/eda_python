"""Monolithic nonlinear 3D DC electrical/thermal finite-element Newton solve.

Temperature-dependent conductivity, exact cross-Jacobian blocks,
residual line search and energy balance. SI units.
"""
from typing import Any as _EDAAny
import numpy as np
from scipy.sparse import bmat
from scipy.sparse.linalg import spsolve
from ..spec import require
from ..upgrade086.fem import Tetra

def solve(nodes: '_EDAAny',tets: '_EDAAny',sigma: '_EDAAny',alpha: '_EDAAny',thermal_k: '_EDAAny',ambient: '_EDAAny',electric_fixed: '_EDAAny',electric_values: '_EDAAny',thermal_fixed: '_EDAAny',thermal_values: '_EDAAny',tol: 'float'=1e-9,max_iter: 'int'=50) -> 'dict[_EDAAny, _EDAAny]':
    m=Tetra(nodes,tets);require(sigma>0 and thermal_k>0 and ambient>0 and 0<tol<=1e-5 and 1<=max_iter<=100,"Coupled material and controls")
    e=np.asarray(electric_fixed);h=np.asarray(thermal_fixed);ev=np.asarray(electric_values,float);hv=np.asarray(thermal_values,float)
    for fixed,values in [(e,ev),(h,hv)]:
        require(fixed.dtype.kind in 'iu' and fixed.ndim==1 and len(fixed)>0 and len(set(fixed))==len(fixed) and fixed.min()>=0 and fixed.max()<m.n and values.shape==fixed.shape and np.isfinite(values).all(),"Coupled Dirichlet data")
    require(np.min(hv)>0,"Absolute temperature")
    ef=np.setdiff1d(np.arange(m.n),e);hf=np.setdiff1d(np.arange(m.n),h);require(len(ef)>0 and len(hf)>0,"Free electrical and thermal degrees")
    K=m.stiffness(thermal_k);phi,_=m.solve(m.stiffness(sigma),np.zeros(m.n),e,ev);T,_=m.solve(K,m.load(sigma*np.sum(m.field(phi)**2,axis=1)),h,hv)
    sigprime=sigma*alpha
    def residual(phi: '_EDAAny',T: '_EDAAny',jac: 'bool'=False) -> 'tuple[_EDAAny, ...]':
        s=sigma+sigprime*(T[m.t].mean(1)-ambient);require(np.all(s>0) and np.min(T)>0,"Nonphysical coupled state")
        G=m.stiffness(s);grad=m.field(phi);g2=np.sum(grad*grad,axis=1);q=s*g2;b=m.load(q);r1=G@phi;r2=K@T-b
        r=np.r_[r1[ef],r2[hf]]
        if not jac:return r,G,b,s,q
        dot=np.einsum('eic,ec->ei',m.grad,grad)
        dVT=m.assembly(np.broadcast_to((sigprime*m.vol/4)[:,None,None]*dot[:,:,None],(len(m.t),4,4)))
        dTV=m.assembly(np.broadcast_to((-s*m.vol/2)[:,None,None]*dot[:,None,:],(len(m.t),4,4)))
        dTT=K-m.assembly(np.broadcast_to((sigprime*m.vol*g2/16)[:,None,None],(len(m.t),4,4)))
        J=bmat([[G[ef][:,ef],dVT[ef][:,hf]],[dTV[hf][:,ef],dTT[hf][:,hf]]],format='csr')
        return r,J
    initial,*_=residual(phi,T);scale=max(float(np.linalg.norm(initial)),1.);history=[]
    for i in range(max_iter):
        r,J=residual(phi,T,True);norm=float(np.linalg.norm(r));history.append(norm/scale)
        if norm/scale<=tol:break
        step=spsolve(J,-r);require(np.isfinite(step).all(),"Newton linear solve")
        a=1.
        for _ in range(24):
            pp=phi.copy();tt=T.copy();pp[ef]+=a*step[:len(ef)];tt[hf]+=a*step[len(ef):]
            try:rn=residual(pp,tt)[0];good=np.linalg.norm(rn)<norm*(1-1e-4*a)
            except ValueError:good=False
            if good:phi,T=pp,tt;break
            a*=.5
        else:raise ValueError("Coupled Newton line search failed")
    else:raise ValueError("Monolithic Newton iteration budget")
    r,G,b,s,q=residual(phi,T);joule=float(q@m.vol);electrical=float(phi@(G@phi));thermal=float(-(K@T-b)[h].sum())
    require(abs(joule-electrical)<=1e-7*max(1,joule) and abs(joule-thermal)<=1e-7*max(1,joule),"Monolithic energy balance")
    return dict(voltage=phi.tolist(),temperature=T.tolist(),conductivity=s.tolist(),joule_W=joule,electric_W=electrical,thermal_out_W=thermal,residual_history=history,iterations=len(history),scope="monolithic DC Joule-thermal P1 tetra Newton; not full-wave RF or moving mesh")
