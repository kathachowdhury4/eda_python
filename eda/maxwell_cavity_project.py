"""3D PEC cavity eigenmodes using first-order Nedelec tetrahedral edge elements.
Discrete curl-curl / dielectric mass, gradient-nullspace separation, SI frequency.
Bounded dense generalized eigensolver; no driven ports, open boundaries, losses or RF signoff.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import math
from collections import defaultdict
import numpy as np
from scipy.constants import c as light_speed
from scipy.linalg import eigh
from .simulation_project import prepare_project,number
from .mesh_solver import tetra_data,assemble
from .geometry import geo
from .spec import require,clean,result
LOCAL=((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))
def matrices(v: '_EDAAny',t: '_EDAAny',vol: '_EDAAny',g: '_EDAAny',epsilon_r: '_EDAAny',mu_r: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    index={};dofs=[];sign=[]
    for tet in t:
        row=[];sg=[]
        for i,j in LOCAL:
            a,b=int(tet[i]),int(tet[j]);key=tuple(sorted((a,b)))
            if key not in index:index[key]=len(index)
            row.append(index[key]);sg.append(1 if a<b else -1)
        dofs.append(row);sign.append(sg)
    dofs=np.asarray(dofs);sign=np.asarray(sign);n=len(t);local_k=np.zeros((n,6,6));local_m=np.zeros((n,6,6))
    curls=np.stack([2*np.cross(g[:,i],g[:,j]) for i,j in LOCAL],axis=1)*sign[:,:,None]
    local_k=np.einsum("eix,ejx,e->eij",curls,curls,vol/mu_r)
    def dot(i: '_EDAAny',j: '_EDAAny') -> '_EDAAny':return np.sum(g[:,i]*g[:,j],axis=1)
    def ll(i: '_EDAAny',j: '_EDAAny') -> 'float':return 2. if i==j else 1.
    for a,(i,j) in enumerate(LOCAL):
        for b,(k,l) in enumerate(LOCAL):
            local_m[:,a,b]=(ll(i,k)*dot(j,l)-ll(i,l)*dot(j,k)-ll(j,k)*dot(i,l)+ll(j,l)*dot(i,k))*vol*epsilon_r/20*sign[:,a]*sign[:,b]
    K=assemble(dofs,local_k,len(index));M=assemble(dofs,local_m,len(index))
    return index,dofs,sign,K,M
@_eda_instrument("maxwell_cavity_project.solve")
def solve(p: '_EDAAny',d: '_EDAAny') -> '_EDAAny':
    C=prepare_project(p,True);v,t,vol,g,surface=tetra_data(C["v"],C["t"]);mat=C["mat"];ls=C["ls"]
    require(set(d)=={"epsilon_r","mu_r","mode_count","analytic_rectangular_reference"},"Maxwell cavity controls")
    require(type(d["mode_count"]) is int and 1<=d["mode_count"]<=8 and type(d["analytic_rectangular_reference"]) is bool,"Mode count/reference flag")
    arrays=[]
    for key in ("epsilon_r","mu_r"):
        require(isinstance(d[key],dict) and set(d[key])=={l["name"] for l in ls},"Material EM coefficients")
        x=np.array([number(d[key][l["name"]]) for l in ls])[mat];require(np.all(x>0),"Positive electromagnetic material");arrays.append(x)
    er,mur=arrays
    index,edofs,sign,K,M=matrices(v,t,vol,g,er,mur)
    be={tuple(sorted((f[i],f[j]))) for f in surface for i,j in ((0,1),(0,2),(1,2))}
    fixed={index[e] for e in be};free=np.array(sorted(set(range(len(index)))-fixed))
    require(d["mode_count"]<len(free)<=1500,"Cavity edge DOF budget; refine or select a smaller mesh")
    k=K[free][:,free].toarray();m=M[free][:,free].toarray()
    lam,U=eigh(k,m,check_finite=True,driver="gvd")
    scale=max(abs(float(lam[-1])),1.);floor=1e-9*scale
    require(lam[0]>=-floor,"Nonphysical negative curl energy")
    nz=np.flatnonzero(lam>floor);require(len(nz)>=d["mode_count"],"Insufficient physical modes")
    sel=nz[:d["mode_count"]];vals=lam[sel];u=U[:,sel]
    residual=[]
    for j,w in enumerate(vals):
        a=k@u[:,j];b=w*(m@u[:,j]);residual.append(float(np.linalg.norm(a-b)/max(np.linalg.norm(a),np.linalg.norm(b),1e-30)))
    orth=float(np.max(np.abs(u.T@m@u-np.eye(len(sel)))))
    require(max(residual)<=1e-6 and orth<=1e-7,"Maxwell eigen residual or orthogonality failure")
    frequency=np.sqrt(vals)*light_speed/(2*math.pi)
    # Reconstruct first mode at cell centroid; nodal display is volume-weighted cell magnitude.
    full=np.zeros(len(index));full[free]=u[:,0];basis=np.stack([.25*(g[:,j]-g[:,i]) for i,j in LOCAL],axis=1)*sign[:,:,None]
    E=np.einsum("eix,ei->ex",basis,full[edofs]);mag=np.linalg.norm(E,axis=1);weights=np.zeros(len(v));nodal=np.zeros(len(v))
    np.add.at(weights,t.ravel(),np.repeat(vol/4,4));np.add.at(nodal,t.ravel(),np.repeat(mag*vol/4,4));nodal/=weights
    ref={}
    if d["analytic_rectangular_reference"]:
        require(not C["is_import"] and len(ls)==1,"Rectangular homogeneous cavity only")
        L=sorted([p["width_m"],p["depth_m"],p["layers"][0]["thickness_m"]]);exact=light_speed/(2*math.sqrt(float(er[0]*mur[0])))*math.sqrt(1/L[-1]**2+1/L[-2]**2)
        grade=100*max(0.,1-abs(frequency[0]/exact-1));require(grade>=95,f"95-grade cavity frequency failed: {grade}")
        ref={"first_frequency_hz":dict(reference_hz=exact,computed_hz=float(frequency[0]),grade=grade)}
    metrics=dict(nodes=len(v),tetrahedra=len(t),edges=len(index),free_edge_dofs=len(free),gradient_null_modes=int(np.count_nonzero(lam<=floor)),first_frequency_hz=float(frequency[0]),max_relative_eigen_residual=max(residual),mass_orthogonality_error=orth)
    return clean(dict(metrics=metrics,frequency_hz=frequency,relative_eigen_residual=residual,analytic_references=ref,field=result(metrics,geometry=geo(v,t,material_ids=mat),field={"name":"First cavity mode (relative amplitude)","unit":"normalized","nodal_values":nodal/max(nodal),"cell_eigenvector":E}),qualification="not_industry_qualified"))
