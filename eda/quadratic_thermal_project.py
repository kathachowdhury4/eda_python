"""Conforming 10-node straight-sided tetrahedral scalar conduction.
Positive isotropic piecewise-constant conductivity, volume source and assigned
planar Dirichlet faces. Four-point exact integration of degree-two integrands.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from itertools import combinations
import math
import numpy as np
from .simulation_project import prepare_project
from .mesh_solver import tetra_data,assemble,constraints
from .geometry import geo
from .spec import require,clean,result
EDGES=tuple(combinations(range(4),2))
SUB=np.array([[0,4,5,6],[1,4,7,8],[2,5,7,9],[3,6,8,9],[4,5,6,9],[4,6,8,9],[4,8,7,9],[4,7,5,9]],int)
def elevate(v: '_EDAAny',t: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    edge=np.sort(np.stack([t[:,[i,j]] for i,j in EDGES],axis=1).reshape(-1,2),axis=1)
    unique,idx=np.unique(edge,axis=0,return_inverse=True)
    V=np.vstack([v,v[unique].mean(axis=1)]);T=np.column_stack([t,idx.reshape(-1,6)+len(v)])
    return V,T,{tuple(pair):len(v)+i for i,pair in enumerate(unique)}
def basis(l: '_EDAAny',g: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    N=np.array([*(l*(2*l-1)),*(4*l[i]*l[j] for i,j in EDGES)])
    G=np.stack([*((4*l[i]-1)*g[:,i] for i in range(4)),*(4*(l[i]*g[:,j]+l[j]*g[:,i]) for i,j in EDGES)],axis=1)
    return N,G
@_eda_instrument("quadratic_thermal_project.solve")
def solve(p: '_EDAAny',d: '_EDAAny') -> '_EDAAny':
    c=prepare_project(p,True);v,t,vol,g,_=tetra_data(c["v"],c["t"]);k=c["props"]["k_w_mk"];q=c["props"]["heat_w_m3"]
    require(set(d)=={"analytic_reference"} and type(d["analytic_reference"]) is bool,"Quadratic thermal controls")
    require(not c["conv"] and not c["flux"] and bool(c["thermal"]) and len(t)<=5000,"Dirichlet/insulated boundaries; 5000 parent-cell limit")
    V,T,edge=elevate(v,t);require(len(V)<=25000,"Quadratic node budget")
    Kloc=np.zeros((len(t),10,10));Floc=np.zeros((len(t),10));a=(5+3*math.sqrt(5))/20;b=(5-math.sqrt(5))/20
    for j in range(4):
        l=np.full(4,b);l[j]=a;N,G=basis(l,g)
        Kloc+=np.einsum("eij,ekj,e->eik",G,G,vol*k/4)
        Floc+=vol[:,None]*q[:,None]*N[None,:]/4
    K=assemble(T,Kloc,len(V));F=np.zeros(len(V));np.add.at(F,T.ravel(),Floc.ravel())
    fixed={}
    for name,temp in p["temperature_k"].items():
        for face in c["face_sets"][name]:
            ns=set(face)|{edge[tuple(sorted(pair))] for pair in combinations(face,2)}
            for i in ns:
                require(i not in fixed or fixed[i]==temp,"Conflicting quadratic boundary values")
                fixed[int(i)]=float(temp)
    U,R,err=constraints(K,F,fixed);require(min(U)>0,"Nonpositive nodal Kelvin")
    total=float(vol@q);balance=abs(float(R.sum())+total);require(balance<1e-7*max(abs(total),max(abs(R)),1e-10)+1e-10,"Quadratic thermal energy balance")
    refs={}
    if d["analytic_reference"]:
        require(not c["is_import"] and len(c["ls"])==1 and set(p["temperature_k"])=={"x_min","x_max"},"Homogeneous rectangular slab reference")
        L=c["extent"][0];x=V[:,0];lo=p["temperature_k"]["x_min"];hi=p["temperature_k"]["x_max"]
        exact=lo+(hi-lo)*x/L+q[0]*x*(L-x)/(2*k[0])
        e=float(max(abs(U-exact)));scale=max(float(np.ptp(exact)),abs(float(max(exact))-lo));grade=None if scale==0 else 100*max(0.,1-e/scale)
        require(e<1e-8 if grade is None else grade>=95,"Independent quadratic slab temperature reference")
        refs=dict(grade=grade,max_abs_error_k=e,reference_max_k=float(max(exact)))
    # Eight conforming linear display sub-tetrahedra per quadratic parent.
    tt=T[:,SUB].reshape(-1,4).copy();det=np.linalg.det(V[tt[:,1:]]-V[tt[:,0:1]]);neg=det<0
    tt[neg,2],tt[neg,3]=tt[neg,3].copy(),tt[neg,2].copy()
    require(np.all(abs(det)>0) and math.isclose(float(sum(abs(det))/6),float(sum(vol)),rel_tol=1e-9),"Display tessellation integrity")
    _,G=basis(np.full(4,.25),g);grad=np.einsum("eij,ei->ej",G,U[T]);metrics=dict(nodes=len(V),quadratic_cells=len(T),display_cells=len(tt),maximum_temperature_k=float(max(U)),heat_generation_w=total,energy_balance_error_w=balance,free_residual_w=err)
    return clean(dict(metrics=metrics,analytic_references=refs,field=result(metrics,geometry=geo(V,tt,material_ids=np.repeat(c["mat"],8)),field={"name":"Quadratic tetrahedral temperature","unit":"K","nodal_values":U,"quadratic_connectivity":T,"parent_center_heat_flux_w_m2":-k[:,None]*grad}),qualification="not_industry_qualified"))
