"""Nonlinear transient electrothermal P1 tetrahedral FEM with energy audit."""
from __future__ import annotations
from typing import Any
import numpy as np
from scipy.sparse import diags
from scipy.sparse.csgraph import connected_components
from eda.mesh_solver import tetra_data, assemble, constraints, coeffs
from eda.spec import require
from eda.errors import NumericalError
from eda.observability import instrument

def _fixed(rows: list[list[float]],n: int) -> dict[int,float]:
    require(all(len(r)==2 and type(r[0]) is int and 0<=r[0]<n and np.isfinite(r[1]) for r in rows),"Boundary node/value")
    result={int(i):float(v) for i,v in rows}
    require(len(result)==len(rows),"Duplicate boundary node")
    return result

def _electrical(t: np.ndarray,vol: np.ndarray,g: np.ndarray,base: np.ndarray,
                temp: np.ndarray,ambient: float,sigma: np.ndarray,alpha: np.ndarray,
                fixed: dict[int,float]) -> tuple[np.ndarray,np.ndarray,float,float]:
    factor=1+alpha*(temp[t].mean(axis=1)-ambient)
    require(np.min(factor)>0,"Invalid temperature-dependent conductivity")
    s=sigma/factor
    k=assemble(t,base*s[:,None,None],len(temp))
    v,reaction,_=constraints(k,np.zeros(len(temp)),fixed)
    gradient=np.einsum("tij,ti->tj",g,v[t])
    power=s*np.sum(gradient**2,axis=1)*vol
    load=np.zeros(len(temp));np.add.at(load,t.ravel(),np.repeat(power/4,4))
    return v,load,float(power.sum()),float(v@reaction)

@instrument("upgrade096.electrothermal.transient")
def transient(vertices: list[list[float]], tetrahedra: list[list[int]], voltage_bc: list[list[float]],
              thermal_bc: list[list[float]], sigma: float|list[float], conductivity: float|list[float], capacity: float|list[float],
              ambient: float=300., alpha: float|list[float]=.003, dt: float=.1, steps: int=10,
              tolerance: float=1e-8, max_iterations: int=70) -> dict[str,Any]:
    require(all(np.isfinite(x) and x>0 for x in (ambient,dt,tolerance)) and type(steps) is int and 1<=steps<=1000 and 1<=max_iterations<=500,"Electrothermal controls")
    v,t,vol,g,_=tetra_data(vertices,tetrahedra);n=len(v)
    sigma=coeffs(sigma,len(t));conductivity=coeffs(conductivity,len(t));capacity=coeffs(capacity,len(t))
    alpha=coeffs(alpha,len(t),False);require(np.min(alpha)>=0,"Nonnegative temperature coefficient")
    eb=_fixed(voltage_bc,n);tb=_fixed(thermal_bc,n)
    require(eb and tb and all(x>0 for x in tb.values()),"Electrical and thermal anchors required")
    base=np.einsum("tij,tkj->tik",g,g)*vol[:,None,None]
    k=assemble(t,base*conductivity[:,None,None],n)
    count,labels=connected_components(k,directed=False)
    require(set(labels[list(eb)])==set(range(count)) and set(labels[list(tb)])==set(range(count)),"Unanchored mesh")
    mass=np.zeros(n);np.add.at(mass,t.ravel(),np.repeat(capacity*vol/4,4))
    system=k+diags(mass/dt)
    temp=np.full(n,ambient);temp[list(tb)]=list(tb.values())
    history=[]
    for step in range(steps):
        prev=temp.copy();guess=prev.copy()
        for iteration in range(max_iterations):
            voltage,load,power,terminal=_electrical(t,vol,g,base,guess,ambient,sigma,alpha,eb)
            candidate,reaction,_=constraints(system,mass/dt*prev+load,tb)
            change=float(np.max(abs(candidate-guess)))
            guess=candidate if change<=tolerance else .5*(guess+candidate)
            if change<=tolerance:
                break
        else:
            raise NumericalError("Electrothermal nonlinear iteration did not converge")
        temp=guess
        voltage,load,power,terminal=_electrical(t,vol,g,base,temp,ambient,sigma,alpha,eb)
        residual=system@temp-mass/dt*prev-load
        storage=float(np.sum(mass*(temp-prev)/dt))
        extraction=-float(np.sum(residual[list(tb)]))
        mismatch=abs(storage+extraction-power)/max(abs(power),1e-12)
        electric_error=abs(power-terminal)/max(abs(power),1e-12)
        require(mismatch<1e-5 and electric_error<1e-7,"Electrothermal conservation")
        history.append({"time_s":(step+1)*dt,"max_temperature_k":float(temp.max()),
                        "joule_power_w":power,"storage_w":storage,"boundary_heat_w":extraction,
                        "power_relative_error":electric_error,"energy_relative_error":mismatch,"iterations":iteration+1})
    return {"status":"PASS","nodes":n,"cells":len(t),"temperature_k":temp.tolist(),
            "voltage_v":voltage.tolist(),"history":history,"vertices":v.tolist(),"tetrahedra":t.tolist()}
