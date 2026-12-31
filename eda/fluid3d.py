"""Periodic fully three-dimensional incompressible Navier–Stokes reference solver.
Fourier pseudospectral differentiation, 2/3 dealiasing, Helmholtz projection,
explicit RK2, adaptive CFL/diffusive step control. Periodic cube only.
"""
from typing import Any as _EDAAny
import math
import numpy as np
from .spec import require,positive,result
from .geometry import mesh,geo

def navier_stokes_3d(n: 'int'=12,viscosity: 'float'=.05,duration: 'float'=.08,dt: 'float'=.01,amplitude: 'float'=.2,flow: 'str'="abc") -> 'dict[str, _EDAAny]':
    require(type(n)is int and 8<=n<=18 and n%2==0,"Even grid size 8–18")
    positive(viscosity=viscosity,duration=duration,dt=dt,amplitude=amplitude)
    require(flow in ("abc","taylor_green") and duration<=10 and dt<=duration,"Flow or time bound")
    L=2*math.pi;x=np.arange(n)*L/n
    X,Y,Z=np.meshgrid(x,x,x,indexing="ij")
    if flow=="abc":
        u0=amplitude*np.stack([np.sin(Z)+np.cos(Y),np.sin(X)+np.cos(Z),np.sin(Y)+np.cos(X)])
    else:
        u0=amplitude*np.stack([np.sin(X)*np.cos(Y)*np.cos(Z),-np.cos(X)*np.sin(Y)*np.cos(Z),np.zeros_like(X)])
    k=np.fft.fftfreq(n)*n;K=np.stack(np.meshgrid(k,k,k,indexing="ij"));K2=np.sum(K*K,axis=0)
    allowed=np.all(np.abs(K)<=n//3,axis=0);den=np.where(K2==0,1,K2)
    fft=lambda u:np.fft.fftn(u,axes=(1,2,3))
    ifft=lambda u:np.fft.ifftn(u,axes=(1,2,3)).real
    def project(U: '_EDAAny') -> '_EDAAny':
        return (U-K*np.sum(K*U,axis=0)/den)*allowed
    def rhs(U: '_EDAAny') -> '_EDAAny':
        u=ifft(U);adv=np.zeros_like(u)
        for axis in range(3):adv+=u[axis][None,...]*ifft(1j*K[axis][None,...]*U)
        return -project(fft(adv))-viscosity*K2*U
    U=project(fft(u0));time=0.;steps=0;energy0=float(np.mean(np.sum(u0*u0,axis=0))*.5)
    while time<duration-1e-15:
        u=ifft(U);speed=float(np.max(np.sum(np.abs(u),axis=0)))
        step=min(dt,duration-time,.25*(L/n)/max(speed,1e-12),.2/(viscosity*max(K2.max(),1)))
        require(step>1e-10 and steps<10000,"3D flow timestep budget")
        a=rhs(U);U=project(U+step*rhs(project(U+.5*step*a)));time+=step;steps+=1
    u=ifft(U);div=np.fft.ifftn(1j*np.sum(K*U,axis=0)).real;energy=float(np.mean(np.sum(u*u,axis=0))*.5)
    require(np.isfinite(u).all() and np.max(np.abs(div))<1e-8 and energy<=energy0*(1+1e-6),"Divergence, energy or finite-value check failed")
    err=float(np.linalg.norm(u-u0*np.exp(-viscosity*duration))/np.linalg.norm(u0)) if flow=="abc" else None
    # Pressure recovered from unprojected nonlinear advective term, zero-mean gauge.
    adv=np.zeros_like(u)
    for axis in range(3):adv+=u[axis][None,...]*ifft(1j*K[axis][None,...]*U)
    pressure_hat=1j*np.sum(K*fft(adv),axis=0)/den;pressure_hat[0,0,0]=0;pressure=np.fft.ifftn(pressure_hat).real
    # Periodic seam duplicates vertices for a watertight visual volume mesh.
    v,t,_,_,_,_=mesh(L,L,[{"name":"periodic fluid","thickness":L,"conductivity":1.}],n,n,n)
    idx=np.rint(v/(L/n)).astype(int)%n
    uv=u[:,idx[:,0],idx[:,1],idx[:,2]].T
    pv=pressure[idx[:,0],idx[:,1],idx[:,2]]
    return result(dict(steps=steps,initial_energy=energy0,final_energy=energy,divergence_linf=np.max(np.abs(div)),abc_relative_error=err,max_speed=np.linalg.norm(uv,axis=1).max()),geometry=geo(v,t),field={"name":"3D flow speed","unit":"normalized","nodal_values":np.linalg.norm(uv,axis=1),"velocity":uv,"pressure":pv},scope="Fully 3D periodic incompressible DNS reference; normalized domain, no wall or turbulence closure.")
