"""Sparse 3D elastic natural-frequency and mass-normalized mode extraction.
Shift-invert eigensolve for the lowest constrained modes, with independent bar reference.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import math
import numpy as np
from scipy.sparse.linalg import eigsh
from .simulation_project import prepare_project,number
from .structural_operators import operators
from .spec import require,clean,result
from .geometry import geo
@_eda_instrument("modal_project.solve")
def solve(p: '_EDAAny',d: '_EDAAny') -> '_EDAAny':
    c=prepare_project(p,True);v,t,vol,mat,ls,props=(c[k] for k in ("v","t","vol","mat","ls","props"))
    require(set(d)=={"density_kg_m3","mode_count","analytic_axial_reference"} and type(d["analytic_axial_reference"]) is bool,"Modal controls")
    require(not p["traction_pa"] and isinstance(d["density_kg_m3"],dict) and set(d["density_kg_m3"])=={l["name"] for l in ls},"Unforced modal analysis, density per material")
    rho=np.array([number(d["density_kg_m3"][l["name"]]) for l in ls])[mat];require(np.min(rho)>0,"Positive density")
    K,M,free=operators(c,rho);count=d["mode_count"];require(type(count) is int and 1<=count<=24 and count<len(free)<=30000,"Modal DOF or mode budget")
    k=K[free][:,free];m=M[free][:,free]
    values,vec=eigsh(k,k=count,M=m,sigma=0.,which="LM",tol=1e-10,v0=np.linspace(.5,1.5,len(free)))
    order=np.argsort(values);values=values[order];vec=vec[:,order];require(np.min(values)>0 and np.isfinite(values).all(),"Positive finite eigenvalues")
    q=k@vec;modes=m@vec;res=np.linalg.norm(q-modes*values[None,:],axis=0)/np.maximum(np.linalg.norm(q,axis=0),1e-20)
    orth=np.max(abs(vec.T@modes-np.eye(count)));require(max(res)<1e-6 and orth<1e-7,"Modal residual and orthogonality")
    freq=np.sqrt(values)/(2*math.pi);full=np.zeros((3*len(v),count));full[free]=vec
    shapes=full.T.reshape(count,len(v),3);peak=np.max(np.linalg.norm(shapes,axis=2),axis=1)
    normed=shapes/peak[:,None,None];refs={}
    if d["analytic_axial_reference"]:
        require(not c["is_import"] and len(ls)==1 and ls[0]["poisson"]==0 and c["clamp"]==["z_min"],"Homogeneous zero-Poisson clamped axial reference only")
        length=c["extent"][2];exact=math.sqrt(ls[0]["young_pa"]/rho[0])/(4*length)
        analytic=np.zeros_like(v);analytic[:,2]=np.sin(math.pi*v[:,2]/(2*length));u=analytic.ravel()[free];mu=m@u
        mac=(vec.T@mu)**2/(u@mu)
        j=int(np.argmax(mac));grade=100*max(0.,1-abs(freq[j]/exact-1));require(mac[j]>=.90 and grade>=95,"Analytical axial mode absent or below grade")
        refs=dict(axial_mode_index=j+1,analytical_frequency_hz=exact,computed_frequency_hz=freq[j],modal_assurance=float(mac[j]),grade=grade)
    metrics=dict(nodes=len(v),tetrahedra=len(t),free_dofs=len(free),mode_count=count,first_frequency_hz=float(freq[0]),max_relative_eigen_residual=float(max(res)),mass_orthogonality_error=float(orth))
    return clean(dict(metrics=metrics,frequency_hz=freq,relative_eigen_residual=res,mass_normalized_modes=shapes,analytic_references=refs,field=result(metrics,geometry=geo(v,t,material_ids=mat),field={"name":"First mode relative amplitude","unit":"normalized","nodal_values":np.linalg.norm(normed[0],axis=1),"mass_normalized_mode":normed[0]}),qualification="not_industry_qualified"))
