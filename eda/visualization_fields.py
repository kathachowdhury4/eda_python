"""Data-only visualization adapter for scalar, vector, trace and time fields.
Streamlines integrate a frozen, interpolated velocity field, not particle histories.
"""
from typing import Any as _EDAAny
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from .spec import require

def traces(vertices: '_EDAAny', vectors: '_EDAAny', limit: 'int'=28) -> 'list[_EDAAny]':
    v=np.asarray(vertices,float); u=np.asarray(vectors,float)
    axes=[np.unique(v[:,a]) for a in range(3)]
    if min(map(len,axes))<2 or np.prod([len(a) for a in axes])>300000:return []
    ids=tuple(np.searchsorted(axes[a],v[:,a]) for a in range(3))
    grid=np.full(tuple(map(len,axes))+(3,),np.nan);grid[ids]=u
    interp=RegularGridInterpolator(axes,grid,bounds_error=False,fill_value=np.nan)
    extent=np.ptp(v,axis=0).max();h=min(np.min(np.diff(a)) for a in axes)*.55
    out=[];lo=v.min(0);hi=v.max(0)
    for i in np.linspace(0,len(v)-1,min(limit*4,len(v)),dtype=int):
        p=v[i].copy()
        if np.any(p<=lo) or np.any(p>=hi):continue
        path=[p.tolist()]
        for _ in range(80):
            a=interp(p[None,:])[0];n=np.linalg.norm(a)
            if not np.isfinite(n) or n<1e-14:break
            mid=p+.5*h*a/n;b=interp(mid[None,:])[0];m=np.linalg.norm(b)
            if not np.isfinite(m) or m<1e-14:break
            q=p+h*b/m
            if np.any(q<lo) or np.any(q>hi) or np.linalg.norm(q-p)<extent*1e-8:break
            if not np.isfinite(interp(q[None,:])).all():break
            p=q;path.append(p.tolist())
        if len(path)>=5:out.append(path)
        if len(out)>=limit:break
    return out

def extend_fields(v: '_EDAAny',tets: '_EDAAny',f: '_EDAAny',out: '_EDAAny',fields: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    vectors=[];streamlines=[]
    if not f:return vectors,streamlines,[]
    n=len(v)
    sc=(("pressure","Pressure",f.get("pressure_unit","normalized")),("temperature_c","Temperature","°C"),("electric_potential_v","Electric potential","V"))
    for key,name,unit in sc:
        if key in f:
            a=np.asarray(f[key],float);require(a.shape==(n,) and np.isfinite(a).all(),"Invalid secondary scalar field")
            fields.append(dict(name=name,unit=unit,values=a.tolist()))
    for key,name,unit in (("velocity","Velocity",f.get("velocity_unit","normalized")),("displacements_m","Displacement","m"),("mass_normalized_mode","Mass-normalized vibration mode","normalized"),("cell_heat_flux_w_m2","Cell heat flux","W/m²"),("cell_current_density_a_m2","Cell current density","A/m²")):
        if key not in f:continue
        u=np.asarray(f[key],float);cell=key.startswith("cell_");count=len(tets) if cell else n
        require(u.shape==(count,3) and np.isfinite(u).all(),"Invalid vector field")
        p=np.asarray(v,float)[np.asarray(tets,int)].mean(1) if cell else np.asarray(v,float)
        ids=np.linspace(0,count-1,min(190,count),dtype=int)
        vectors.append(dict(name=name,unit=unit,association="cell centres" if cell else "display samples",points=p[ids].tolist(),values=u[ids].tolist()))
        if key=="velocity":streamlines=traces(v,u)
    frames=out.get("frames",[])
    require(len(frames)<=100,"Viewer frame limit")
    for frame in frames:
        a=np.asarray(frame["values"],float)
        require(a.shape==(n,) and np.isfinite(a).all() and np.isfinite(frame["time_s"]),"Bad transient frame")
    return vectors,streamlines,frames
