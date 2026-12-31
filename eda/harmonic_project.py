"""Frequency-domain linear 3D structural response with Rayleigh damping.
Uniform or heterogeneous linear solids, clamped boundary and harmonic traction.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import math,cmath
import numpy as np
from scipy.sparse.linalg import spsolve
from .simulation_project import prepare_project,number
from .mesh_solver import tetra_data,assemble
from .spec import require,clean,result
from .geometry import geo
@_eda_instrument("harmonic_project.solve")
def solve(p: '_EDAAny',d: '_EDAAny') -> '_EDAAny':
    c=prepare_project(p,True);v,t,vol,mat,ls,props=(c[k] for k in ("v","t","vol","mat","ls","props"))
    require(set(d)=={"density_kg_m3","frequency_hz","mass_damping_per_s","stiffness_damping_s","analytic_axial_reference"},"Harmonic control schema")
    require(type(d["analytic_axial_reference"]) is bool and isinstance(d["density_kg_m3"],dict) and set(d["density_kg_m3"])=={l["name"] for l in ls},"Material density/reference flag")
    rho=np.array([number(d["density_kg_m3"][l["name"]]) for l in ls])[mat]
    freq=d["frequency_hz"];require(isinstance(freq,list) and 1<=len(freq)<=100 and len(t)*len(freq)<=300000,"Frequency sweep budget")
    freq=np.array([number(x) for x in freq]);a=number(d["mass_damping_per_s"]);b=number(d["stiffness_damping_s"])
    require(min(rho)>0 and min(freq)>=0 and np.all(np.diff(freq)>0) and min(a,b)>=0 and (max(freq)==0 or a+b>0),"Positive density, increasing frequencies and damping for nonzero harmonic frequency")
    _,_,_,g,_=tetra_data(v,t);E=props["young_pa"];nu=props["poisson"];lam=E*nu/((1+nu)*(1-2*nu));mu=E/(2*(1+nu))
    n=len(v);nt=len(t);D=np.zeros((nt,6,6));D[:,:3,:3]=lam[:,None,None];D[:,range(3),range(3)]+=2*mu[:,None];D[:,range(3,6),range(3,6)]=mu[:,None]
    B=np.zeros((nt,6,12))
    for i in range(4):
        x,y,z=g[:,i,:].T;j=3*i
        B[:,0,j]=x;B[:,1,j+1]=y;B[:,2,j+2]=z;B[:,3,j]=y;B[:,3,j+1]=x;B[:,4,j+1]=z;B[:,4,j+2]=y;B[:,5,j]=z;B[:,5,j+2]=x
    dofs=(3*t[:,:,None]+np.arange(3)[None,None,:]).reshape(nt,12)
    K=assemble(dofs,np.einsum("tji,tjk,tkl->til",B,D,B)*vol[:,None,None],3*n)
    M=assemble(dofs,(rho*vol)[:,None,None]*np.kron((np.ones((4,4))+np.eye(4))/20,np.eye(3)),3*n)
    ix=np.array([3*i+j for i in c["fixed_nodes"] for j in range(3)]);free=np.setdiff1d(np.arange(3*n),ix);require(len(free)>0,"Free DOF")
    rigid=np.zeros((3*n,6));L=np.ptp(v,axis=0).max()
    for i,(x,y,z) in enumerate((v-v.mean(axis=0))/L):rigid[3*i:3*i+3,:3]=np.eye(3);rigid[3*i:3*i+3,3:]=[[0,z,-y],[-z,0,x],[y,-x,0]]
    require(np.linalg.matrix_rank(rigid[ix])==6,"Rigid body constraints")
    k=K[free][:,free];m=M[free][:,free];C=a*m+b*k
    f=np.zeros((n,3))
    for row in c["traction"]:
        ids=row["face"];x,y,z=v[ids];A=np.linalg.norm(np.cross(y-x,z-x))/2;f[ids]+=np.array(row["traction"])*A/3
    f=f.ravel()[free];history=[];frames=[]
    for hz in freq:
        w=2*math.pi*hz;A=k-w*w*m+1j*w*C;u=spsolve(A.tocsc(),f)
        require(np.isfinite(u).all(),"Singular harmonic response")
        res=np.linalg.norm(A@u-f);require(res<=1e-7*max(np.linalg.norm(f),1e-15)+1e-11,"Harmonic residual")
        pin=.5*float(np.real(np.vdot(f,1j*w*u)));pd=.5*w*w*float(np.real(np.vdot(u,C@u)))
        require(abs(pin-pd)<=1e-7*max(abs(pin),abs(pd),1e-20)+1e-13 and pd>=-1e-14,"Harmonic power balance")
        full=np.zeros(3*n,complex);full[free]=u;uv=full.reshape(n,3);mag=np.sqrt(np.sum(abs(uv)**2,axis=1))
        row=dict(frequency_hz=float(hz),peak_displacement_m=float(mag.max()),input_power_w=pin,dissipation_w=pd,free_residual_n=float(res))
        if d["analytic_axial_reference"]:
            require(not c["is_import"] and len(ls)==1 and ls[0]["poisson"]==0 and c["clamp"]==["z_min"] and set(p["traction_pa"])=={"z_max"} and p["traction_pa"]["z_max"][:2]==[0.,0.],"Axial reference requires homogeneous zero-Poisson rectangular bar and axial end traction")
            traction=p["traction_pa"]["z_max"][2];length=c["extent"][2];eff=E[0]*(1+1j*w*b);wave=cmath.sqrt((w*w-1j*w*a)*rho[0]/eff)
            exact=traction*length/eff if hz==0 else traction*cmath.tan(wave*length)/(eff*wave)
            top=v[:,2]==length;err=float(np.max(abs(uv[top,2]-exact)));grade=None if abs(exact)==0 else 100*max(0.,1-err/abs(exact));require(err<=1e-14 if grade is None else grade>=95,"Independent axial harmonic reference")
            row.update(reference_tip_real_m=float(exact.real),reference_tip_imag_m=float(exact.imag),reference_grade=grade)
        history.append(row);frames.append({"frequency_hz":float(hz),"values":mag.copy()})
    metrics=dict(nodes=n,tetrahedra=len(t),mass_kg=float(rho@vol),**history[-1])
    return clean(dict(metrics=metrics,history=history,field=result(metrics,geometry=geo(v,t,material_ids=mat),field={"name":"Harmonic displacement amplitude","unit":"m","nodal_values":mag,"displacement_real_m":uv.real,"displacement_imag_m":uv.imag}),frequency_frames=frames,qualification="not_industry_qualified"))
