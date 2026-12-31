"""Nonlinear steady 3D electrothermal conduction with gray diffuse radiation
to a prescribed large ambient, not surface-to-surface radiosity or view factors.
P1 tetrahedral conduction, lumped boundary radiation and Newton line search.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import math
import numpy as np
from scipy.constants import Stefan_Boltzmann
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve
from .simulation_project import prepare_project,number
from .mesh_solver import tetra_data,assemble,scalar_fem
from .spec import require,clean,result
from .geometry import geo
@_eda_instrument("radiation_thermal_project.solve")
def solve(p: '_EDAAny',d: '_EDAAny') -> '_EDAAny':
    c=prepare_project(p,True);v,t,mat,vol,props=(c[k] for k in ("v","t","mat","vol","props"));n=len(v)
    require(set(d)=={"radiation","initial_temperature_k","relative_tolerance","max_iterations"},"Radiation controls")
    rad=d["radiation"];tol=number(d["relative_tolerance"]);maxit=d["max_iterations"];initial=number(d["initial_temperature_k"])
    require(isinstance(rad,dict) and rad and set(rad)<=set(c["face_sets"]) and 1e-10<=tol<=1e-5 and type(maxit)is int and 2<=maxit<=80 and initial>0,"Radiation definition")
    require(not set(rad)&(set(p["temperature_k"])|set(p["heat_flux_w_m2"])),"Radiation may overlap convection but not fixed temperature or flux")
    _,_,_,V,er,eerr,eg,_=scalar_fem(v,t,props["sigma_s_m"],0.,c["electric"])
    q=props["sigma_s_m"]*np.sum(eg**2,axis=1)+props["heat_w_m3"]
    electric_power=float(vol@(q-props["heat_w_m3"]));external_power=sum(a*er[i] for i,a in c["electric"]);require(abs(electric_power-external_power)<=1e-7*max(abs(electric_power),abs(external_power))+1e-12,"Electrical balance")
    _,_,_,g,_=tetra_data(v,t);K=assemble(t,np.einsum("tij,tkj->tik",g,g)*(props["k_w_mk"]*vol)[:,None,None],n)
    f=np.zeros(n);np.add.at(f,t.ravel(),np.repeat(q*vol/4,4));inward=0.
    def area(ids: '_EDAAny') -> '_EDAAny':
        a,b,c=v[ids];return np.linalg.norm(np.cross(b-a,c-a))/2
    for r in c["robin"]:
        ids=np.asarray(r["face"]);A=area(ids);h=r["h"];K+=assemble(ids[None,:],(h*A/12*(np.ones((3,3))+np.eye(3)))[None,:,:],n);f[ids]+=h*A*r["ambient"]/3
    for r in c["neumann"]:
        ids=np.asarray(r["face"]);power=area(ids)*r["inward_flux"];f[ids]+=power/3;inward+=power
    a=np.zeros(n);ambient=np.zeros(n)
    for name,r in rad.items():
        require(isinstance(r,dict) and set(r)=={"emissivity","ambient_k"},"Radiation face schema")
        eps,T=number(r["emissivity"]),number(r["ambient_k"]);require(0<eps<=1 and T>0,"Physical emissivity and ambient Kelvin")
        for ids in c["face_sets"][name]:
            w=eps*Stefan_Boltzmann*area(ids)/3;a[ids]+=w;ambient[ids]+=w*T**4
    fixed={i:x for i,x in c["thermal"]};ix=np.array(sorted(fixed),int);free=np.setdiff1d(np.arange(n),ix);T=np.full(n,initial);T[ix]=[fixed[i] for i in ix]
    from scipy.sparse.csgraph import connected_components
    count,labels=connected_components(K,directed=False);anchors=set(ix)|set(np.flatnonzero(a))|{i for r in c["robin"] for i in r["face"]}
    require(set(labels[list(anchors)])==set(range(count)),"Every thermal component needs anchor")
    hist=[]
    for i in range(1,maxit+1):
        radout=a*T**4-ambient;r=K@T-f+radout;err=float(np.max(np.abs(r[free]))) if len(free) else 0.
        scale=max(float(np.max(np.abs(f))),float(np.max(np.abs(radout))),float(np.max(np.abs(K@T))),1e-12)
        hist.append(dict(iteration=i,residual_w=err,maximum_temperature_k=float(T.max())))
        if err<=tol*scale+1e-12:break
        J=K+diags(4*a*T**3);inc=spsolve(J[free][:,free],-r[free]);require(np.isfinite(inc).all(),"Singular radiation Newton tangent")
        for j in range(24):
            trial=T.copy();trial[free]+=.5**j*inc
            if np.min(trial)<=0 or not np.isfinite(trial).all():continue
            rr=K@trial-f+a*trial**4-ambient
            if np.max(np.abs(rr[free]))<(1-1e-4*.5**j)*err:T=trial;break
        else:raise ValueError("Radiation Newton line search failed")
    else:raise ValueError("Radiation Newton convergence failure")
    conv=sum(row["h"]*area(row["face"])*(np.mean(T[row["face"]])-row["ambient"]) for row in c["robin"])
    source=float(q@vol);radiation=float(radout.sum());dirichlet=float(r[ix].sum());balance=abs(source+inward+dirichlet-conv-radiation)
    require(balance<=1e-6*max(abs(source),abs(inward),abs(dirichlet),abs(conv),abs(radiation),1e-12)+1e-10,"Global heat balance")
    grad=np.einsum("tij,ti->tj",g,T[t]);metrics=dict(nodes=n,tetrahedra=len(t),source_w=source,electrical_power_w=electric_power,radiation_out_w=radiation,convection_out_w=conv,heat_balance_w=balance,max_temperature_k=float(T.max()),iterations=i)
    return clean(dict(metrics=metrics,history=hist,field=result(metrics,geometry=geo(v,t,material_ids=mat),field={"name":"Temperature","unit":"K","nodal_values":T,"cell_heat_flux_w_m2":-props["k_w_mk"][:,None]*grad}),qualification="not_industry_qualified"))
