"""Steady nonlinear electrothermal FV with conservative Joule power transfer.
Temperature-dependent electrical and thermal conductivity, damped Picard,
two independently converged SPD solves, conservative face-to-cell dissipation.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import math
import numpy as np
from ..spec import require
from ..upgrade091.fv3d import solve,FACES

def joule(v: '_EDAAny',sigma: '_EDAAny',size: '_EDAAny',boundary: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    sh=np.array(v.shape);h=np.asarray(size)/sh;volume=float(np.prod(h));q=np.zeros_like(v)
    terminal_power=0.
    for ax in range(3):
        lo=[slice(None)]*3;hi=lo.copy();lo[ax]=slice(None,-1);hi[ax]=slice(1,None);lo,hi=tuple(lo),tuple(hi)
        g=(volume/h[ax])/(h[ax]/(2*sigma[lo])+h[ax]/(2*sigma[hi]))
        power=g*(v[hi]-v[lo])**2;q[lo]+=power/2;q[hi]+=power/2
        for side in (0,1):
            face=boundary[FACES[2*ax+side]];idx=[slice(None)]*3;idx[ax]=0 if side==0 else -1;idx=tuple(idx)
            if face['kind']=='dirichlet':
                g=2*(volume/h[ax])*sigma[idx]/h[ax];delta=face['value']-v[idx]
                q[idx]+=g*delta**2;terminal_power+=float(np.sum(face['value']*g*delta))
            else:require(face['kind']=='neumann' and face['value']==0,"Electrical insulated or voltage boundary only")
    return q/volume,terminal_power

@_eda_instrument("upgrade092.coupled.solve_coupled")
def solve_coupled(shape: 'list[_EDAAny]',size: '_EDAAny',sigma0: '_EDAAny',k0: '_EDAAny',alpha_sigma: '_EDAAny',alpha_k: '_EDAAny',reference_K: '_EDAAny',electrical_boundary: '_EDAAny',thermal_boundary: '_EDAAny',memory_bytes: 'int'=300_000_000,tolerance: 'float'=1e-7,max_outer: 'int'=80,damping: 'float'=.7) -> 'dict[_EDAAny, _EDAAny]':
    require(type(shape) is list and len(shape)==3 and all(type(x) is int and x>=2 for x in shape) and math.prod(shape)<=125000,"Coupled mesh budget")
    require(type(memory_bytes) is int and memory_bytes>=math.prod(shape)*8*65+2_000_000,"Coupled memory policy")
    require(all(type(x) in (int,float) and math.isfinite(x) for x in (reference_K,alpha_sigma,alpha_k,tolerance,damping)) and reference_K>0 and 0<tolerance<.01 and 0<damping<=1 and type(max_outer) is int and 1<=max_outer<=300,"Coupled iteration parameters")
    def field(x: '_EDAAny') -> '_EDAAny':
        a=np.broadcast_to(np.asarray(x,float),shape);require(np.isfinite(a).all() and (a>0).all(),"Positive material coefficient");return a
    s0=field(sigma0);kbase=field(k0);T=np.full(shape,reference_K,float);history=[]
    def sub(k: '_EDAAny',source: '_EDAAny',bound: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        r=solve(shape,size,k,source,bound,memory_bytes,tolerance=min(1e-10,tolerance*.01),preconditioner='spectral')
        return np.array(r['field']),r['history'][0]
    for it in range(1,max_outer+1):
        ds=1+alpha_sigma*(T-reference_K);dk=1+alpha_k*(T-reference_K)
        require((ds>0).all() and (dk>0).all(),"Constitutive law left positive domain")
        sigma=s0/ds;k=kbase*dk
        V,em=sub(sigma,0.,electrical_boundary);Q,power=joule(V,sigma,size,electrical_boundary)
        diss=float(Q.sum()*np.prod(np.asarray(size)/shape));imbalance=abs(diss-power)/max(abs(power),diss,1e-30)
        require(imbalance<1e-6,"Electrical power balance")
        candidate,th=sub(k,Q,thermal_boundary)
        defect=float(np.max(abs(candidate-T)));scale=max(float(np.max(abs(candidate-reference_K))),1.)
        history.append(dict(iteration=it,fixed_point_relative_defect=defect/scale,joule_W=diss,terminal_W=power,power_balance=imbalance,thermal_balance=th['relative_balance']))
        if defect<=tolerance*scale:
            return dict(cells=math.prod(shape),temperature_K=T.tolist(),potential_V=V.tolist(),joule_W_m3=Q.tolist(),history=history,scope="Steady positive scalar constitutive electrothermal FV; no semiconductor drift-diffusion or general nonlinear multiphysics qualification")
        T+=damping*(candidate-T)
    raise ValueError("Nonlinear electrothermal convergence not reached")
