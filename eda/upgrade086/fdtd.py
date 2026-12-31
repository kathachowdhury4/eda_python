"""Three-dimensional periodic Yee FDTD with staggered forward/backward curls,
CFL guard, dielectric and conductive loss. Normalized electromagnetic units.
No PML or dispersive material claim.
"""
from typing import Any as _EDAAny
import numpy as np
from ..spec import require

def diff(a: '_EDAAny',axis: '_EDAAny',h: '_EDAAny',forward: '_EDAAny') -> '_EDAAny':
    return (np.roll(a,-1,axis=axis)-a)/h if forward else (a-np.roll(a,1,axis=axis))/h
def curl(F: '_EDAAny',h: '_EDAAny',forward: '_EDAAny') -> '_EDAAny':
    return np.stack([diff(F[2],1,h[1],forward)-diff(F[1],2,h[2],forward),diff(F[0],2,h[2],forward)-diff(F[2],0,h[0],forward),diff(F[1],0,h[0],forward)-diff(F[0],1,h[1],forward)])
def divergence(F: '_EDAAny',h: '_EDAAny',forward: '_EDAAny') -> '_EDAAny':
    return sum(diff(F[i],i,h[i],forward) for i in range(3))
def run(shape: 'list[_EDAAny]',spacing: '_EDAAny',dt: '_EDAAny',steps: 'int',epsilon: 'float'=1.,mu: 'float'=1.,sigma: 'float'=0.,mode: 'int'=1,frames: 'int'=10) -> 'dict[_EDAAny, _EDAAny]':
    require(type(shape) is list and len(shape)==3 and all(type(n) is int and 4<=n<=128 for n in shape) and np.prod(shape)<=400000,"FDTD grid")
    h=np.asarray(spacing,float);require(h.shape==(3,) and np.all(h>0) and np.isfinite(h).all(),"Yee spacing")
    require(type(steps) is int and 1<=steps<=10000 and type(frames) is int and 1<=frames<=100 and 1<=mode<shape[0]//2,"FDTD time and mode")
    require(epsilon>0 and mu>0 and sigma>=0 and 0<dt<=np.sqrt(epsilon*mu)/np.linalg.norm(1/h),"FDTD CFL")
    E=np.zeros((3,*shape));H=np.zeros_like(E)
    E[1]=np.sin(2*np.pi*mode*np.arange(shape[0])/shape[0])[:,None,None]
    a=(epsilon-.5*dt*sigma)/(epsilon+.5*dt*sigma);b=dt/(epsilon+.5*dt*sigma)
    energy0=.5*epsilon*np.sum(E*E)*np.prod(h);trace=[]
    for step in range(steps):
        H-=dt/mu*curl(E,h,True)
        before=E.copy();E=a*E+b*curl(H,h,False)
        if step==0 or (step+1)%max(1,steps//frames)==0 or step==steps-1:
            # Modified staggered leapfrog invariant for lossless case.
            centeredH=H-.5*dt/mu*curl(E,h,True)
            energy=.5*np.prod(h)*(epsilon*np.sum(E*E)+mu*np.sum(H*(2*centeredH-H)))
            trace.append([step+1,float(E[1,shape[0]//4,0,0]),float(energy)])
    ed=float(np.max(abs(divergence(E,h,False))));hd=float(np.max(abs(divergence(H,h,True))))
    require(np.isfinite(E).all() and np.isfinite(H).all() and ed<1e-8 and hd<1e-8,"FDTD divergence gate")
    return dict(trace=trace,initial_energy=float(energy0),electric_divergence=ed,magnetic_divergence=hd,electric_field=E.tolist(),magnetic_field=H.tolist(),scope="periodic staggered 3D Yee grid with scalar loss")
