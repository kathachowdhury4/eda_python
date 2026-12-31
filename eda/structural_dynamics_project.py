"""Linear tetrahedral transient structural dynamics, Newmark average acceleration.
Consistent mass, Rayleigh damping, harmonic or arbitrary tabulated traction scale.
Conservation and residual checks. Fixed mesh and linear small strain.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import math
import numpy as np
from scipy.sparse.linalg import factorized
from .simulation_project import prepare_project,number
from .mesh_solver import tetra_data,assemble
from .spec import require,clean,result
from .geometry import geo
@_eda_instrument("structural_dynamics_project.solve")
def solve(p: '_EDAAny',d: '_EDAAny') -> '_EDAAny':
    c=prepare_project(p,True);v,t,vol,mat,ls,props=(c[k] for k in ("v","t","vol","mat","ls","props"))
    require(set(d)=={"density_kg_m3","dt_s","load_scale","mass_damping_per_s","stiffness_damping_s","initial_displacement_m","initial_velocity_m_s"},"Dynamic controls")
    require(isinstance(d["density_kg_m3"],dict) and set(d["density_kg_m3"])=={l["name"] for l in ls},"Density per material")
    rho=np.array([number(d["density_kg_m3"][l["name"]]) for l in ls])[mat];dt=number(d["dt_s"]);a=number(d["mass_damping_per_s"]);b=number(d["stiffness_damping_s"])
    require(min(rho)>0 and dt>0 and min(a,b)>=0,"Positive mass/time and nonnegative damping")
    scales=d["load_scale"];require(isinstance(scales,list) and 2<=len(scales)<=2001 and len(t)*len(scales)<=5_000_000,"Time history work budget");scales=np.array([number(x) for x in scales])
    _,_,_,g,_=tetra_data(v,t);E=props["young_pa"];nu=props["poisson"];lam=E*nu/((1+nu)*(1-2*nu));mu=E/(2*(1+nu))
    n=len(v);nt=len(t);D=np.zeros((nt,6,6));D[:,:3,:3]=lam[:,None,None];D[:,range(3),range(3)]+=2*mu[:,None];D[:,range(3,6),range(3,6)]=mu[:,None]
    B=np.zeros((nt,6,12))
    for i in range(4):
        x,y,z=g[:,i,:].T;j=3*i
        B[:,0,j]=x;B[:,1,j+1]=y;B[:,2,j+2]=z;B[:,3,j]=y;B[:,3,j+1]=x;B[:,4,j+1]=z;B[:,4,j+2]=y;B[:,5,j]=z;B[:,5,j+2]=x
    dofs=(3*t[:,:,None]+np.arange(3)[None,None,:]).reshape(nt,12)
    K=assemble(dofs,np.einsum("tji,tjk,tkl->til",B,D,B)*vol[:,None,None],3*n)
    m0=np.kron((np.ones((4,4))+np.eye(4))/20,np.eye(3));M=assemble(dofs,(rho*vol)[:,None,None]*m0,3*n)
    ix=np.array([3*i+j for i in c["fixed_nodes"] for j in range(3)]);free=np.setdiff1d(np.arange(3*n),ix)
    require(len(free)>0,"At least one free DOF")
    rigid=np.zeros((3*n,6));L=np.ptp(v,axis=0).max()
    for i,(x,y,z) in enumerate((v-v.mean(axis=0))/L):
        rigid[3*i:3*i+3,:3]=np.eye(3);rigid[3*i:3*i+3,3:]=[[0,z,-y],[-z,0,x],[y,-x,0]]
    require(np.linalg.matrix_rank(rigid[ix])==6,"Rigid body constraints")
    k=K[free][:,free];m=M[free][:,free];damp=a*m+b*k
    f=np.zeros((n,3))
    for row in c["traction"]:
        ids=row["face"];x,y,z=v[ids];A=np.linalg.norm(np.cross(y-x,z-x))/2
        f[ids]+=np.array(row["traction"])*A/3
    f=f.ravel()[free]
    def initial(key: '_EDAAny') -> '_EDAAny':
        x=np.asarray(d[key],float);require(x.shape==(n,3) and np.isfinite(x).all() and np.all(x.ravel()[ix]==0),"Initial nodal field must satisfy clamp");return x.ravel()[free]
    u=initial("initial_displacement_m");w=initial("initial_velocity_m_s")
    acc=factorized(m.tocsc())(scales[0]*f-k@u-damp@w)
    inv=factorized((m+dt/2*damp+dt*dt/4*k).tocsc());history=[];frames=[];work=0.;diss=0.
    def energy(u: '_EDAAny',w: '_EDAAny') -> 'float':return float(.5*(u@(k@u)+w@(m@w)))
    e0=energy(u,w);stride=max(1,math.ceil((len(scales)-1)/49))
    for j,s in enumerate(scales):
        if j:
            up=u+dt*w+dt*dt/4*acc;wp=w+dt/2*acc
            an=inv(s*f-k@up-damp@wp);un=up+dt*dt/4*an;wn=wp+dt/2*an
            mid=(w+wn)/2;work+=float((s+scales[j-1])/2*f@(un-u));diss+=float(dt*mid@(damp@mid));u,w,acc=un,wn,an
        res=m@acc+damp@w+k@u-s*f;scale=max(np.linalg.norm(m@acc),np.linalg.norm(k@u),np.linalg.norm(s*f),1e-15)
        require(np.linalg.norm(res)<=1e-7*scale+1e-11,"Dynamic residual")
        e=energy(u,w);balance=abs(e-e0-work+diss);require(balance<=1e-6*max(abs(e0),abs(e),abs(work),abs(diss),1e-16)+1e-14,"Dynamic energy balance")
        full=np.zeros(3*n);full[free]=u;uv=full.reshape(n,3);mag=np.linalg.norm(uv,axis=1)
        history.append(dict(time_s=j*dt,energy_j=e,external_work_j=work,dissipation_j=diss,balance_error_j=balance,peak_displacement_m=float(mag.max()),residual_n=float(np.linalg.norm(res))))
        if j%stride==0 or j==len(scales)-1:frames.append(dict(time_s=j*dt,values=mag.copy()))
    metrics=dict(nodes=n,tetrahedra=len(t),mass_kg=float(rho@vol),initial_energy_j=e0,**history[-1])
    return clean(dict(metrics=metrics,history=history,field=result(metrics,geometry=geo(v,t),field={"name":"Displacement magnitude","unit":"m","nodal_values":mag,"displacements_m":uv},frames=frames),qualification="not_industry_qualified"))
