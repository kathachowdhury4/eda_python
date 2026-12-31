"""Staggered 3D Yee PEC cavity with physical CFL and dispersion evidence."""
from __future__ import annotations
from typing import Any
import numpy as np
from eda.spec import require
from eda.observability import instrument

EPS=8.8541878128e-12
MU=1.25663706212e-6

@instrument("upgrade096.maxwell.cavity")
def cavity(shape: list[int], lengths: list[float], steps: int=100, cfl: float=.9,
           eps_r: float=1., sigma: float=0.) -> dict[str,Any]:
    require(len(shape)==len(lengths)==3 and all(type(n) is int and 4<=n<=128 for n in shape),"Yee grid")
    require(all(np.isfinite(x) and x>0 for x in lengths) and 0<cfl<1 and 0<eps_r<1e6 and 0<=sigma<1e9 and type(steps) is int and 2<=steps<=10000 and np.prod(shape)*steps<=300000000,"Yee controls")
    nx,ny,nz=shape;dx,dy,dz=np.array(lengths)/shape
    ep=EPS*eps_r;c=1/np.sqrt(MU*ep)
    dt=cfl/(c*np.sqrt(dx**-2+dy**-2+dz**-2))
    ex=np.zeros((nx,ny+1,nz+1));ey=np.zeros((nx+1,ny,nz+1))
    ez=np.zeros((nx+1,ny+1,nz))
    hx=np.zeros((nx+1,ny,nz));hy=np.zeros((nx,ny+1,nz));hz=np.zeros((nx,ny,nz+1))
    ez[1:-1,1:-1,:]=(np.sin(np.pi*np.arange(1,nx)/nx)[:,None]*np.sin(np.pi*np.arange(1,ny)/ny)[None,:])[:,:,None]
    initial=ez.copy();norm=np.sum(initial**2)
    a=(1-sigma*dt/(2*ep))/(1+sigma*dt/(2*ep))
    b=(dt/ep)/(1+sigma*dt/(2*ep))
    signal=[1.];energy=[float(ep*norm/2*dx*dy*dz)]
    for _ in range(steps):
        hx-=dt/MU*(np.diff(ez,axis=1)/dy-np.diff(ey,axis=2)/dz)
        hy-=dt/MU*(np.diff(ex,axis=2)/dz-np.diff(ez,axis=0)/dx)
        hz-=dt/MU*(np.diff(ey,axis=0)/dx-np.diff(ex,axis=1)/dy)
        ex[:,1:-1,1:-1]=a*ex[:,1:-1,1:-1]+b*((hz[:,1:,1:-1]-hz[:,:-1,1:-1])/dy-(hy[:,1:-1,1:]-hy[:,1:-1,:-1])/dz)
        ey[1:-1,:,1:-1]=a*ey[1:-1,:,1:-1]+b*((hx[1:-1,:,1:]-hx[1:-1,:,:-1])/dz-(hz[1:,:,1:-1]-hz[:-1,:,1:-1])/dx)
        ez[1:-1,1:-1,:]=a*ez[1:-1,1:-1,:]+b*((hy[1:,1:-1,:]-hy[:-1,1:-1,:])/dx-(hx[1:-1,1:,:]-hx[1:-1,:-1,:])/dy)
        signal.append(float(np.sum(ez*initial)/norm))
        energy.append(float(dx*dy*dz/2*(ep*sum(np.sum(f*f) for f in (ex,ey,ez))+MU*sum(np.sum(f*f) for f in (hx,hy,hz)))))
    theta=2*np.arcsin(c*dt*np.sqrt((np.sin(np.pi/(2*nx))/dx)**2+(np.sin(np.pi/(2*ny))/dy)**2))
    reference=np.cos((np.arange(steps+1)+.5)*theta)/np.cos(theta/2)
    freq=float(theta/(2*np.pi*dt));analytic=float(c/2*np.sqrt(lengths[0]**-2+lengths[1]**-2))
    discrete_error=float(np.max(abs(np.array(signal)-reference))) if sigma==0 else None
    require(np.isfinite(signal).all() and np.isfinite(energy).all(),"Unstable electromagnetic state")
    return {"status":"PASS","shape":shape,"dt_s":float(dt),"signal":signal,"energy_j":energy,
            "discrete_frequency_hz":freq,"continuum_frequency_hz":analytic,
            "dispersion_relative_error":abs(freq-analytic)/analytic,
            "discrete_mode_max_error":discrete_error,"scope":"PEC rectangular cavity mode; no arbitrary ports or PML"}
