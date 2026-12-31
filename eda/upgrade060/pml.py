"""3D split-field Berenger absorbing layers for homogeneous isotropic media.
Matched electric/magnetic damping on every enabled coordinate. Tangential
PEC termination outside the absorber; inactive axes retain periodic boundary.
This is not convolutional PML, dispersive PML, or a calibrated EM product.
"""
from typing import Any as _EDAAny
import math
import numpy as np
from ..spec import require
from ..upgrade058.yee import _geometry,_field,_diff,C0,Z0,EPS0

def solve(shape: '_EDAAny',spacing: '_EDAAny',epsilon_r: 'float | int',mu_r: 'float | int',courant: '_EDAAny',steps: '_EDAAny',thickness: '_EDAAny',target_reflection: '_EDAAny',initial_e: '_EDAAny',initial_h_a_m: '_EDAAny',order: 'int'=3,store_every: 'int'=0) -> 'dict[_EDAAny, _EDAAny]':
    shape,h=_geometry(shape,spacing,courant,steps);require(type(epsilon_r) in (int,float) and type(mu_r) in (int,float) and epsilon_r>0 and mu_r>0,'Homogeneous positive material')
    require(len(thickness)==3 and all(type(t)is int and (t==0 or 3<=t<=n//3) for t,n in zip(thickness,shape)) and 0<target_reflection<1 and type(order)is int and 2<=order<=6,'PML geometry and grading')
    require(type(store_every)is int and 0<=store_every<=steps and (not store_every or math.prod(shape)*(steps//store_every)<=5_000_000),'Frame budget')
    dt=courant*math.sqrt(epsilon_r*mu_r)/(C0*math.sqrt(sum(1/x**2 for x in h)));velocity=C0/math.sqrt(epsilon_r*mu_r)
    E=_field(initial_e,shape);H=_field(initial_h_a_m,shape)*Z0
    Em=np.stack((E/2,E/2),axis=1);Hm=np.stack((H/2,H/2),axis=1)
    dampE=[];dampH=[];interior=tuple(slice(t,n-t) if t else slice(None) for n,t in zip(shape,thickness));pec_masks=[]
    for a,(n,t,dx) in enumerate(zip(shape,thickness,h)):
        def damping(offset: '_EDAAny') -> '_EDAAny':
            if not t:return np.zeros([1,1,1])
            x=np.arange(n)+offset;depth=np.maximum(0,np.maximum(t-x,x-(n-t)))/t
            D=-(order+1)*velocity*math.log(target_reflection)/(2*t*dx)*depth**order
            sh=[1,1,1];sh[a]=n;return D.reshape(sh)
        dampE.append(damping(0.));dampH.append(damping(.5))
    for c in range(3):
        mask=np.ones(shape,bool)
        for a,t in enumerate(thickness):
            if a!=c and t:
                s=[slice(None)]*3;s[a]=0;mask[tuple(s)]=False
        pec_masks.append(mask)
    for c in range(3):Em[c]*=pec_masks[c]
    # Matched normalized damping coefficients for each split axis.
    Ae=[(1-d*dt/2)/(1+d*dt/2) for d in dampE];Be=[dt*C0/(epsilon_r*(1+d*dt/2)) for d in dampE]
    Ah=[(1-d*dt/2)/(1+d*dt/2) for d in dampH];Bh=[dt*C0/(mu_r*(1+d*dt/2)) for d in dampH]
    energies=[];frames=[];volume=math.prod(h)
    def energy(E: '_EDAAny',H: '_EDAAny',sl: '_EDAAny') -> '_EDAAny':
        return .5*EPS0*volume*float(np.sum(epsilon_r*E[(slice(None),*sl)]**2+mu_r*H[(slice(None),*sl)]**2))
    allslice=(slice(None),)*3
    for it in range(steps+1):
        E=Em.sum(axis=1);H=Hm.sum(axis=1);energies.append([energy(E,H,allslice),energy(E,H,interior)])
        if it==steps:break
        for c,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
            Hm[c,0]=Ah[j]*Hm[c,0]-Bh[j]*_diff(E[k],j,h[j],True)
            Hm[c,1]=Ah[k]*Hm[c,1]+Bh[k]*_diff(E[j],k,h[k],True)
        H=Hm.sum(axis=1)
        for c,j,k in [(0,1,2),(1,2,0),(2,0,1)]:
            Em[c,0]=(Ae[j]*Em[c,0]+Be[j]*_diff(H[k],j,h[j],False))*pec_masks[c]
            Em[c,1]=(Ae[k]*Em[c,1]-Be[k]*_diff(H[j],k,h[k],False))*pec_masks[c]
        if store_every and (it+1)%store_every==0:frames.append(dict(step=it+1,time_s=(it+1)*dt,electric_norm=np.linalg.norm(Em.sum(axis=1),axis=0).tolist()))
    require(np.isfinite(E).all() and np.isfinite(H).all() and max(e[0] for e in energies)<=100*max(energies[0][0],1e-300),'PML transient instability')
    return dict(scope='3D split-field matched absorbing layer, homogeneous isotropic medium, PEC terminated active axes, periodic inactive axes',shape=list(shape),spacing_m=list(h),dt_s=dt,steps=steps,electric_v_m=E.tolist(),magnetic_a_m=(H/Z0).tolist(),electric_time_s=steps*dt,magnetic_time_s=(steps-.5)*dt,thickness_cells=list(thickness),target_reflection_amplitude=target_reflection,total_energy_j=[v[0] for v in energies],interior_energy_j=[v[1] for v in energies],frames=frames)
