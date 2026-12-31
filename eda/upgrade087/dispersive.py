"""3D periodic staggered Maxwell–Debye ADE, trapezoidal polarization and
conductivity. Normalized units. Passive single-pole material, no PML claim."""
from typing import Any as _EDAAny
import math
import numpy as np
from ..spec import require
from ..upgrade086.fdtd import curl,divergence

def solve(shape: 'list[_EDAAny]',spacing: '_EDAAny',dt: '_EDAAny',steps: 'int',epsilon_inf: '_EDAAny',delta_epsilon: '_EDAAny',tau: '_EDAAny',mu: 'float'=1.,sigma: 'float'=0.,initial: 'str'='wave',mode: 'int'=1) -> 'dict[_EDAAny, _EDAAny]':
    require(type(shape) is list and len(shape)==3 and all(type(i) is int and 4<=i<=100 for i in shape) and np.prod(shape)<=250000,"ADE grid budget")
    h=np.asarray(spacing,float);require(h.shape==(3,) and np.all(h>0) and np.isfinite(h).all() and epsilon_inf>0 and delta_epsilon>0 and tau>0 and mu>0 and sigma>=0,"ADE materials and spacing")
    require(0<dt<=math.sqrt(epsilon_inf*mu)/np.linalg.norm(1/h) and type(steps) is int and 1<=steps<=20000 and initial in ('wave','relaxation') and 1<=mode<shape[0]//2,"ADE CFL/time")
    E=np.zeros((3,*shape));H=np.zeros_like(E);P=np.zeros_like(E)
    if initial=='wave':E[1]=np.sin(2*np.pi*mode*np.arange(shape[0])/shape[0])[:,None,None]
    else:P[1]=1. # uniform displacement preserved at sigma=0
    a=(2*tau-dt)/(2*tau+dt);b=delta_epsilon*dt/(2*tau+dt)
    denom=epsilon_inf+b+sigma*dt/2;trace=[];vol=float(np.prod(h))
    def energy() -> '_EDAAny':return .5*vol*float(epsilon_inf*np.sum(E*E)+mu*np.sum(H*H)+np.sum(P*P)/delta_epsilon)
    trace.append([0,float(E[1,0,0,0]),float(P[1,0,0,0]),energy()])
    for i in range(steps):
        H-=dt/mu*curl(E,h,True)
        En=((epsilon_inf-b-sigma*dt/2)*E+(1-a)*P+dt*curl(H,h,False))/denom
        P=a*P+b*(En+E);E=En
        if i<200 or i==steps-1:trace.append([i+1,float(E[1,0,0,0]),float(P[1,0,0,0]),energy()])
    D=epsilon_inf*E+P;ed=float(np.max(abs(divergence(D,h,False))));hd=float(np.max(abs(divergence(H,h,True))))
    require(np.isfinite(E).all() and np.isfinite(P).all() and np.isfinite(H).all() and ed<1e-7 and hd<1e-7,"ADE numerical gate")
    return dict(trace=trace,electric_field=E.tolist(),polarization=P.tolist(),magnetic_field=H.tolist(),displacement_divergence=ed,magnetic_divergence=hd,scope="3D periodic Yee single-pole Debye ADE, passive dielectric")
