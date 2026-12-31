"""Driven, heterogeneous SI Yee FDTD with PEC boundaries and discrete energy audit."""
from __future__ import annotations
from dataclasses import dataclass
from typing import Any
import numpy as np
from eda.spec import require
from eda.observability import instrument
from eda.errors import NumericalError
from eda.upgrade096.maxwell import EPS,MU

@dataclass
class Fields:
    e: tuple[np.ndarray,np.ndarray,np.ndarray]
    h: tuple[np.ndarray,np.ndarray,np.ndarray]
    spacing: tuple[float,float,float]

    @classmethod
    def allocate(cls: type[Fields],shape: tuple[int,int,int],spacing: tuple[float,float,float]) -> Fields:
        nx,ny,nz=shape
        e=(np.zeros((nx,ny+1,nz+1)),np.zeros((nx+1,ny,nz+1)),np.zeros((nx+1,ny+1,nz)))
        h=(np.zeros((nx+1,ny,nz)),np.zeros((nx,ny+1,nz)),np.zeros((nx,ny,nz+1)))
        return cls(e,h,spacing)

    def curl_e(self: Fields) -> tuple[np.ndarray,np.ndarray,np.ndarray]:
        ex,ey,ez=self.e;dx,dy,dz=self.spacing
        return (np.diff(ez,axis=1)/dy-np.diff(ey,axis=2)/dz,
                np.diff(ex,axis=2)/dz-np.diff(ez,axis=0)/dx,
                np.diff(ey,axis=0)/dx-np.diff(ex,axis=1)/dy)

    def curl_h(self: Fields) -> tuple[np.ndarray,np.ndarray,np.ndarray]:
        hx,hy,hz=self.h;dx,dy,dz=self.spacing
        return ((hz[:,1:,1:-1]-hz[:,:-1,1:-1])/dy-(hy[:,1:-1,1:]-hy[:,1:-1,:-1])/dz,
                (hx[1:-1,:,1:]-hx[1:-1,:,:-1])/dz-(hz[1:,:,1:-1]-hz[:-1,:,1:-1])/dx,
                (hy[1:,1:-1,:]-hy[:-1,1:-1,:])/dx-(hx[1:-1,1:,:]-hx[1:-1,:-1,:])/dy)

    def interior(self: Fields) -> tuple[np.ndarray,np.ndarray,np.ndarray]:
        ex,ey,ez=self.e
        return ex[:,1:-1,1:-1],ey[1:-1,:,1:-1],ez[1:-1,1:-1,:]

def _cell_properties(value: float|list[Any],shape: tuple[int,int,int],minimum: float) -> np.ndarray:
    x=np.asarray(value,dtype=float)
    if x.ndim==0:
        x=np.full(shape,float(x))
    require(x.shape==shape and np.isfinite(x).all() and np.min(x)>=minimum,"Invalid Yee material map")
    return x

def _averages(x: np.ndarray) -> tuple[np.ndarray,np.ndarray,np.ndarray]:
    return ((x[:,1:,1:]+x[:,:-1,1:]+x[:,1:,:-1]+x[:,:-1,:-1])/4,
            (x[1:,:,1:]+x[:-1,:,1:]+x[1:,:,:-1]+x[:-1,:,:-1])/4,
            (x[1:,1:,:]+x[:-1,1:,:]+x[1:,:-1,:]+x[:-1,:-1,:])/4)

def _energy(f: Fields,eps: tuple[np.ndarray,...],dt: float,volume: float) -> float:
    electric=sum(np.sum(a*x*x) for a,x in zip(eps,f.interior()))
    magnetic=sum(np.sum(h*(h-dt/MU*curl)) for h,curl in zip(f.h,f.curl_e()))
    return float(.5*volume*(electric+MU*magnetic))

def _terminals(rows: list[dict[str,Any]],fields: tuple[np.ndarray,...],source: bool) -> list[tuple[int,tuple[int,int,int],float]]:
    out=[]
    for r in rows:
        require(set(r)==({"axis","index","amplitude"} if source else {"axis","index"}),"Yee source/probe schema")
        axis=r["axis"];index=tuple(r["index"])
        require(type(axis) is int and 0<=axis<=2 and len(index)==3 and all(type(i) is int and 0<=i<n for i,n in zip(index,fields[axis].shape)),"Yee source/probe coordinate")
        amplitude=float(r.get("amplitude",0.))
        require(np.isfinite(amplitude),"Finite source amplitude")
        out.append((axis,index,amplitude))
    return out

@instrument("upgrade097.em.driven")
def driven(shape: list[int],spacing: list[float],steps: int,sources: list[dict[str,Any]],
           probes: list[dict[str,Any]],pulse_center_s: float,pulse_width_s: float,
           epsilon_r: float|list[Any]=1.,sigma: float|list[Any]=0.,cfl: float=.8,
           return_fields: bool=False) -> dict[str,Any]:
    require(len(shape)==len(spacing)==3 and all(type(n) is int and 4<=n<=128 for n in shape)
            and all(np.isfinite(s) and s>0 for s in spacing) and 2<=steps<=10000
            and np.prod(shape)*steps<=200000000 and 0<cfl<1,"Driven Yee grid controls")
    require(np.isfinite(pulse_center_s) and pulse_center_s>=0 and np.isfinite(pulse_width_s) and pulse_width_s>0
            and 0<len(sources)<=100 and 0<len(probes)<=100,"Waveform controls")
    dims=tuple(shape);f=Fields.allocate(dims,tuple(spacing))
    er=_cell_properties(epsilon_r,dims,1.);loss=_cell_properties(sigma,dims,0.)
    eps=tuple(a*EPS for a in _averages(er));sig=_averages(loss)
    dt=float(cfl*np.sqrt(EPS*MU*np.min(er))/np.linalg.norm(1/np.array(spacing)))
    vol=float(np.prod(spacing));interior=f.interior()
    source_defs=_terminals(sources,interior,True);probe_defs=_terminals(probes,interior,False)
    coefficient=tuple((e-.5*dt*s)/(e+.5*dt*s) for e,s in zip(eps,sig))
    gain=tuple(dt/(e+.5*dt*s) for e,s in zip(eps,sig))
    external=0.;dissipated=0.;trace=[];max_error=0.
    for k in range(steps):
        for h,curl in zip(f.h,f.curl_e()):
            h-=dt/MU*curl
        time=(k+.5)*dt;pulse=np.exp(-.5*((time-pulse_center_s)/pulse_width_s)**2)
        currents=tuple(np.zeros_like(e) for e in interior)
        for axis,index,amplitude in source_defs:
            currents[axis][index]+=amplitude*pulse
        for e,c,j,a,b,s in zip(interior,f.curl_h(),currents,coefficient,gain,sig):
            before=e.copy()
            e[:]=a*e+b*(c-j)
            midpoint=(before+e)/2
            external-=float(dt*vol*np.sum(j*midpoint))
            dissipated+=float(dt*vol*np.sum(s*midpoint**2))
        stored=_energy(f,eps,dt,vol)
        if not all(np.isfinite(v) for v in (stored,external,dissipated)):
            raise NumericalError("Nonfinite driven Maxwell state")
        residual=abs(stored+dissipated-external)/max(abs(external),dissipated,abs(stored),1e-300)
        max_error=max(max_error,residual)
        trace.append({"time_s":(k+1)*dt,"probes_v_m":[float(interior[a][i]) for a,i,_ in probe_defs],
                      "stored_energy_j":stored,"work_j":external,"dissipated_energy_j":dissipated})
    if not np.isfinite(max_error) or max_error>1e-7:
        raise NumericalError("Driven Maxwell discrete energy conservation")
    return {"status":"PASS","dt_s":dt,"steps":steps,"energy_relative_error":max_error,"trace":trace,
            "electric_fields":[e.tolist() for e in f.e] if return_fields else None,
            "scope":"PEC boundary; isotropic nondispersive voxel materials; soft Gaussian current; not arbitrary ports or PML"}
