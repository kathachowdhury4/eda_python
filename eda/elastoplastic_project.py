"""Incremental 3D small-strain J2 elastoplasticity with isotropic linear hardening.
Tetrahedral displacement FEM and consistent Mandel tangent; prescribed cyclic loading.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import math
import numpy as np
from scipy.sparse.linalg import spsolve
from .simulation_project import prepare_project,number
from .mesh_solver import tetra_data,assemble
from .spec import require,clean,result,ValidationError
from .geometry import geo
I=np.array([1.,1.,1.,0.,0.,0.]);P=np.eye(6)-np.outer(I,I)/3.;SQ=math.sqrt(2.)
def return_map(e: '_EDAAny',ep: '_EDAAny',kappa: '_EDAAny',G: '_EDAAny',K: '_EDAAny',y: '_EDAAny',H: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    """Orthogonal Mandel notation, rate-independent associative radial return."""
    s=2*G[:,None]*((e-ep)@P);q=np.sqrt(1.5*np.sum(s*s,axis=1));old=y+H*kappa
    dg=np.maximum(q-old,0)/(3*G+H);plastic=dg>0
    ratio=np.ones_like(q);ratio[plastic]=1-3*G[plastic]*dg[plastic]/q[plastic]
    direction=np.zeros_like(s);direction[plastic]=1.5*s[plastic]/q[plastic,None]
    epn=ep+dg[:,None]*direction;kn=kappa+dg
    stress=K[:,None]*np.sum(e[:,:3],axis=1)[:,None]*I+ratio[:,None]*s
    tangent=K[:,None,None]*np.outer(I,I)+2*(G*ratio)[:,None,None]*P
    correction=np.zeros_like(q);correction[plastic]=-3*G[plastic]/(3*G[plastic]+H[plastic])*old[plastic]/q[plastic]**2
    tangent+=2*(G*correction)[:,None,None]*np.einsum("ei,ej->eij",s,direction)
    require(np.max(abs(np.sum(epn[:,:3],axis=1)))<1e-9,"Plastic incompressibility")
    require(np.all(np.sqrt(1.5*np.sum((stress@P)**2,axis=1))<=y+H*kn+1e-7*np.maximum(y,1.)),"Yield surface consistency")
    return stress,tangent,epn,kn,dg
@_eda_instrument("elastoplastic_project.solve")
def solve(p: '_EDAAny',d: '_EDAAny') -> '_EDAAny':
    c=prepare_project(p,True);v,t,vol,ls,mat,props=(c[k] for k in ("v","t","vol","ls","mat","props"))
    require(set(d)=={"yield_pa","hardening_pa","prescribed_displacement_m","load_factors","max_iterations","relative_tolerance","analytic_confined_reference"},"Plastic project controls")
    require(not p["traction_pa"] and type(d["analytic_confined_reference"]) is bool,"Displacement-controlled plasticity only")
    arrays=[]
    for key in ("yield_pa","hardening_pa"):
        require(isinstance(d[key],dict) and set(d[key])=={l["name"] for l in ls},"Per-material plastic properties")
        arrays.append(np.array([number(d[key][l["name"]]) for l in ls])[mat])
    y,H=arrays;require(min(y)>0 and min(H)>0,"Positive yield and hardening")
    factors=d["load_factors"];require(isinstance(factors,list) and 2<=len(factors)<=80,"Load path length");factors=[number(x) for x in factors];require(factors[0]==0,"Start unloaded")
    maxit=d["max_iterations"];tol=number(d["relative_tolerance"]);require(type(maxit) is int and 2<=maxit<=50 and 1e-10<=tol<=1e-5 and len(t)*len(factors)*maxit<=3_000_000,"Newton work budget")
    n=len(v);nt=len(t);_,_,_,g,_=tetra_data(v,t);E=props["young_pa"];nu=props["poisson"]
    G=E/(2*(1+nu));K=E/(3*(1-2*nu));B=np.zeros((nt,6,12))
    for i in range(4):
        x,yy,z=g[:,i,:].T;j=3*i
        B[:,0,j]=x;B[:,1,j+1]=yy;B[:,2,j+2]=z;B[:,3,j]=yy/SQ;B[:,3,j+1]=x/SQ;B[:,4,j+1]=z/SQ;B[:,4,j+2]=yy/SQ;B[:,5,j]=z/SQ;B[:,5,j+2]=x/SQ
    dofs=(3*t[:,:,None]+np.arange(3)[None,None,:]).reshape(nt,12)
    fixed={3*i+j:0. for i in c["fixed_nodes"] for j in range(3)};bc=d["prescribed_displacement_m"];require(isinstance(bc,dict) and set(bc)<=set(c["face_sets"]),"Displacement faces")
    for name,vec in bc.items():
        require(isinstance(vec,list) and len(vec)==3,"Displacement axis controls")
        for j,x in enumerate(vec):
            if x is None:continue
            x=number(x)
            for i in {i for f in c["face_sets"][name] for i in f}:
                k=3*i+j;require(k not in fixed or fixed[k]==x,"Conflicting displacement");fixed[k]=x
    ix=np.array(sorted(fixed),int);target=np.array([fixed[i] for i in ix]);free=np.setdiff1d(np.arange(3*n),ix);require(len(free)>0 and np.max(abs(target))*max(abs(x) for x in factors)/np.ptp(v,axis=0).min()<=.05,"Small-strain displacement bound")
    u=np.zeros(3*n);ep=np.zeros((nt,6));kappa=np.zeros(nt);history=[];diss=0.;ref_ep=0.;ref_k=0.
    def state(u: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        e=np.einsum("eti,ei->et",B,u[dofs]);require(np.max(abs(e))<=.08,"Small strain scope exceeded")
        s,D,en,kn,dg=return_map(e,ep,kappa,G,K,y,H)
        r=np.zeros(3*n);np.add.at(r,dofs.ravel(),np.einsum("eti,et,e->ei",B,s,vol).ravel())
        return e,s,D,en,kn,dg,r
    for factor in factors:
        u[ix]=factor*target
        for it in range(1,maxit+1):
            e,s,D,en,kn,dg,r=state(u);error=float(np.linalg.norm(r[free]));scale=max(np.linalg.norm(r[ix]),float(np.max(y))*np.ptp(v,axis=0).min()**2,1e-12)
            if error<=tol*scale+1e-10:break
            stiff=assemble(dofs,np.einsum("eji,ejk,ekl,e->eil",B,D,B,vol,optimize=True),3*n)
            du=spsolve(stiff[free][:,free],-r[free]);require(np.isfinite(du).all(),"Invalid plastic Newton increment")
            accepted=False
            for j in range(15):
                trial=u.copy();trial[free]+=du*2.**(-j)
                try:err=np.linalg.norm(state(trial)[-1][free])
                except ValidationError:continue
                if err<error:u=trial;accepted=True;break
            require(accepted,"Plastic Newton line search failed")
        else:raise ValidationError("Plastic Newton limit")
        require(np.linalg.norm(r.reshape(n,3).sum(axis=0))<=1e-7*scale+1e-10,"Mechanical global equilibrium")
        diss+=float(vol@(y*dg));ep=en;kappa=kn
        vm=np.sqrt(1.5*np.sum((s@P)**2,axis=1));row=dict(load_factor=factor,iterations=it,free_residual_n=error,max_equivalent_plastic_strain=float(kappa.max()),max_von_mises_pa=float(vm.max()),plastic_dissipation_j=diss)
        if d["analytic_confined_reference"]:
            Ht=p["layers"][0]["thickness_m"];require(not c["is_import"] and len(ls)==1 and p["clamp_faces"]==["z_min"] and set(bc)=={"x_min","x_max","y_min","y_max","z_max"} and all(bc[z]==[0.,None,None] for z in ("x_min","x_max")) and all(bc[z]==[None,0.,None] for z in ("y_min","y_max")) and bc["z_max"][:2]==[None,None],"Confined homogeneous axial reference")
            eps=factor*bc["z_max"][2]/Ht;trial=2*G[0]*(eps-ref_ep);yield0=y[0]+H[0]*ref_k
            inc=max(abs(trial)-yield0,0)/(3*G[0]+H[0]);ref_ep+=math.copysign(1.5*inc,trial);ref_k+=inc
            qref=abs(2*G[0]*(eps-ref_ep));sref=K[0]*eps+2*G[0]*(2*eps/3-2*ref_ep/3)
            dif=max(abs(s[:,2]-sref));grade=100*max(0.,1-dif/max(abs(sref),y[0]));require(grade>=95 and max(abs(kappa-ref_k))<=1e-8,"Independent confined J2 reference");row.update(reference_axial_stress_pa=float(sref),reference_von_mises_pa=float(qref),reference_kappa=float(ref_k),reference_grade=float(grade))
        history.append(row)
    uv=u.reshape(n,3);metrics=dict(nodes=n,tetrahedra=nt,**history[-1]);mag=np.linalg.norm(uv,axis=1)
    return clean(dict(metrics=metrics,history=history,cell_equivalent_plastic_strain=kappa,cell_stress_mandel_pa=s,field=result(metrics,geometry=geo(v,t,material_ids=mat),field={"name":"Plastic displacement magnitude","unit":"m","nodal_values":mag,"displacements_m":uv}),qualification="not_industry_qualified"))
