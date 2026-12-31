"""Small-strain elastic solid against a rigid planar stop via active-set contact.
Contact is frictionless and unilateral; no deformable/deformable or sliding geometry.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import numpy as np
from scipy.sparse.linalg import spsolve
from .simulation_project import prepare_project,number
from .structural_operators import operators
from .geometry import geo
from .spec import require,clean,result,ValidationError
@_eda_instrument("frictionless_contact_project.solve")
def solve(p: '_EDAAny',d: '_EDAAny') -> '_EDAAny':
    c=prepare_project(p,True);v,t,vol,mat,ls,props=(c[k] for k in ("v","t","vol","mat","ls","props"))
    require(set(d)=={"contact_face","gap_m","direction","max_iterations","relative_tolerance","analytic_axial_reference"} and type(d["analytic_axial_reference"]) is bool,"Contact controls")
    face=d["contact_face"];dr=d["direction"];require(face in c["face_sets"] and face not in c["clamp"] and isinstance(dr,list) and len(dr)==3 and sum(abs(x) for x in dr)==1 and all(type(x) is int and x in (-1,0,1) for x in dr),"Axis-aligned rigid contact direction/face")
    axis=int(np.argmax(abs(np.array(dr))));sign=dr[axis];gap=number(d["gap_m"]);tol=number(d["relative_tolerance"]);maxit=d["max_iterations"]
    require(gap>=0 and 1e-10<=tol<=1e-5 and type(maxit) is int and 2<=maxit<=100,"Contact iteration bounds")
    nodes=np.array(sorted({i for f in c["face_sets"][face] for i in f}),int);require(len(nodes)>0 and np.ptp(v[nodes,axis])<1e-12*max(c["extent"]),"Planar contact face, normal aligned")
    nd=3*nodes+axis;K,_,free0=operators(c,np.ones(len(t)));require(np.isin(nd,free0).all(),"Contact DOFs not clamped")
    n=len(v);f=np.zeros((n,3))
    for row in c["traction"]:
        ids=row["face"];a,b,cc=v[ids];A=np.linalg.norm(np.cross(b-a,cc-a))/2;f[ids]+=np.array(row["traction"])*A/3
    f=f.ravel();length=float(np.ptp(v,axis=0).max());force_scale=max(np.linalg.norm(f),1e-12);utol=tol*max(length,gap)*1e-2;ftol=tol*force_scale+1e-12
    active=set();history=[];seen=set()
    for it in range(1,maxit+1):
        key=tuple(sorted(active));require(key not in seen,"Active set cycling");seen.add(key)
        ix=np.array(sorted(active),int);free=np.setdiff1d(free0,ix);u=np.zeros(3*n);u[ix]=-sign*gap
        if len(free):u[free]=spsolve(K[free][:,free],f[free]-K[free][:,ix]@u[ix])
        require(np.isfinite(u).all(),"Contact linear solve failed")
        r=K@u-f;clearance=gap+sign*u[nd];reaction=sign*r[nd]
        release={int(k) for k,q in zip(nd,reaction) if k in active and q< -ftol};add={int(k) for k,q in zip(nd,clearance) if k not in active and q< -utol}
        error=float(np.linalg.norm(r[free])) if len(free) else 0.
        history.append(dict(iteration=it,active_nodes=len(active),minimum_clearance_m=float(clearance.min()),minimum_contact_reaction_n=float(reaction.min()),free_residual_n=error))
        if not add and not release:break
        active=(active-release)|add
    else:raise ValidationError("Contact active set did not converge")
    contact=np.array([q if k in active else 0. for k,q in zip(nd,reaction)]);require(min(clearance)>=-utol and min(contact)>=-ftol and error<=1e-7*force_scale+1e-10,"Contact KKT feasibility")
    require(max(abs(clearance*contact))<=max(utol*max(force_scale,abs(contact).max()),1e-18),"Contact complementarity")
    clamped=np.setdiff1d(np.arange(3*n),free0);balance=(r+f).reshape(n,3).sum(axis=0);require(np.linalg.norm(balance)<=1e-7*max(force_scale,np.linalg.norm(r),1e-12)+1e-10,"Global equilibrium")
    uv=u.reshape(n,3);metrics=dict(nodes=n,tetrahedra=len(t),active_contact_nodes=len(active),contact_nodes=len(nodes),contact_force_n=float(contact.sum()),min_clearance_m=float(clearance.min()),max_displacement_m=float(np.linalg.norm(uv,axis=1).max()),free_residual_n=error,global_force_imbalance_n=float(np.linalg.norm(balance)),reaction_at_clamp_n=np.bincount(clamped%3,weights=r[clamped],minlength=3))
    refs={}
    if d["analytic_axial_reference"]:
        require(not c["is_import"] and len(ls)==1 and ls[0]["poisson"]==0 and c["clamp"]==["z_min"] and face=="z_max" and dr==[0,0,1] and set(p["traction_pa"])=={"z_max"} and p["traction_pa"]["z_max"][:2]==[0.,0.] and p["traction_pa"]["z_max"][2]<=0,"Axial contact reference only")
        pressure=-p["traction_pa"]["z_max"][2];H=c["extent"][2];area=p["width_m"]*p["depth_m"];E=ls[0]["young_pa"]
        displacement=min(gap,pressure*H/E);force=max(0.,pressure-E*gap/H)*area
        de=float(np.max(abs(uv[nodes,2]+displacement)));fe=abs(metrics["contact_force_n"]-force)
        dg=None if displacement==0 else 100*max(0.,1-de/displacement);fg=None if force==0 else 100*max(0.,1-fe/force)
        require((de<=utol if dg is None else dg>=95) and (fe<=ftol if fg is None else fg>=95),"Independent unilateral axial benchmark")
        refs=dict(expected_displacement_m=displacement,expected_contact_force_n=force,displacement_grade=dg,force_grade=fg)
    return clean(dict(metrics=metrics,history=history,analytic_references=refs,contact_node_ids=nodes,clearance_m=clearance,contact_reaction_n=contact,field=result(metrics,geometry=geo(v,t,material_ids=mat),field={"name":"Displacement magnitude","unit":"m","nodal_values":np.linalg.norm(uv,axis=1),"displacements_m":uv}),qualification="not_industry_qualified"))
