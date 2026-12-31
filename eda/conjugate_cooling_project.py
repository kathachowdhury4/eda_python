"""3D conjugate conduction/advection with prescribed plug flow per axial layer.
Conforming P1 mesh, continuous interface temperature and weak flux continuity.
Low-element-Peclet Galerkin method; no coupled momentum or turbulent wall models.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import math
import numpy as np
from .simulation_project import prepare_project,number
from .mesh_solver import tetra_data,assemble,constraints
from .geometry import geo
from .spec import require,clean,result
@_eda_instrument("conjugate_cooling_project.solve")
def solve(p: '_EDAAny',d: '_EDAAny') -> '_EDAAny':
    c=prepare_project(p,True);v,t,vol,mat,ls,props=(c[k] for k in ("v","t","vol","mat","ls","props"))
    require(not c["is_import"] and not c["conv"] and not c["flux"] and set(p["temperature_k"])=={"x_min"},"Stacked rectangular project, inlet prescribed; all other diffusive boundaries insulated")
    require(set(d)=={"velocity_x_m_s","volumetric_heat_capacity_j_m3k","analytic_plug_reference"} and type(d["analytic_plug_reference"]) is bool,"Conjugate controls")
    arrays=[]
    for name in ("velocity_x_m_s","volumetric_heat_capacity_j_m3k"):
        require(isinstance(d[name],dict) and set(d[name])=={l["name"] for l in ls},"Properties by material")
        arrays.append(np.array([number(d[name][l["name"]]) for l in ls])[mat])
    u,cp=arrays;require(min(u)>=0 and min(cp)>0,"Nonnegative axial plug flow and positive heat capacity")
    k=props["k_w_mk"];q=props["heat_w_m3"];require(np.min(q)>=0,"Nonnegative heat generation")
    _,_,_,g,_=tetra_data(v,t);b=u*cp
    dx=np.ptp(v[t,0],axis=1);pe=b*dx/(2*k);require(max(pe)<=1.,"Cell Peclet > 1: refine mesh or reduce speed")
    diffusion=np.einsum("eij,ekj,e->eik",g,g,k*vol)
    adv=(b*vol/4)[:,None,None]*np.broadcast_to(g[:,None,:,0],(len(t),4,4))
    A=assemble(t,diffusion+adv,len(v));f=np.zeros(len(v));np.add.at(f,t.ravel(),np.repeat(q*vol/4,4))
    fixed={int(i):float(x) for i,x in c["thermal"]};T,r,err=constraints(A,f,fixed);require(min(T)>0,"Positive Kelvin")
    grad=np.einsum("eij,ei->ej",g,T[t]);adv_p=float(vol@(b*grad[:,0]));source=float(vol@q);inlet=float(sum(r[i] for i in fixed));balance=abs(adv_p-inlet-source)
    require(balance<=1e-7*max(abs(source),abs(adv_p),abs(inlet),1e-10)+1e-10,"Energy conservation")
    # Local weak thermal contributions must cancel at shared, unconstrained interface nodes.
    cell_r=np.einsum("eij,ej->ei",diffusion+adv,T[t])-(q*vol/4)[:,None]
    per=np.zeros((len(ls),len(v)));incidence=np.zeros_like(per,dtype=int)
    for j in range(len(ls)):
        mask=mat==j;np.add.at(per[j],t[mask].ravel(),cell_r[mask].ravel());np.add.at(incidence[j],t[mask].ravel(),1)
    shared=(np.sum(incidence>0,axis=0)>1);shared[list(fixed)]=False
    mismatch=float(max(abs(per[:,shared].sum(axis=0)),default=0.));require(mismatch<=1e-7*max(source,abs(inlet),abs(adv_p),1e-10)+1e-10,"Weak interface flux balance")
    refs={}
    if d["analytic_plug_reference"]:
        require(len(ls)==1,"Homogeneous plug-flow benchmark only");L=p["width_m"];x=v[:,0];T0=p["temperature_k"]["x_min"];B=b[0]
        if B==0:expected=T0+q[0]*(2*L*x-x*x)/(2*k[0])
        else:expected=T0+q[0]/B*(x-k[0]/B*(np.exp(B*(x-L)/k[0])-math.exp(-B*L/k[0])))
        scale=max(abs(expected-T0));error=max(abs(T-expected));grade=None if scale==0 else 100*max(0.,1-error/scale);require(error<=1e-9 if grade is None else grade>=95,"Independent plug-flow temperature reference")
        refs=dict(max_abs_error_k=error,reference_rise_k=scale,grade=grade)
    metrics=dict(nodes=len(v),tetrahedra=len(t),maximum_temperature_k=float(max(T)),max_cell_peclet=float(max(pe)),heat_generation_w=source,advective_heat_removal_w=adv_p,inlet_diffusive_reaction_w=inlet,energy_balance_error_w=balance,interface_residual_w=mismatch,free_residual_w=err)
    return clean(dict(metrics=metrics,analytic_references=refs,field=result(metrics,geometry=geo(v,t,material_ids=mat),field={"name":"Conjugate temperature","unit":"K","nodal_values":T,"cell_heat_flux_w_m2":-k[:,None]*grad}),qualification="not_industry_qualified"))
