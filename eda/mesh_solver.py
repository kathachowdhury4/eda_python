"""General P1 tetrahedral heat/electrical FEM and one-way linear thermoelasticity.
Supports imported conforming meshes, heterogeneous materials, mixed boundaries,
Joule heating, volume loads, traction, reactions and conforming edge refinement.
Small-strain steady problems; no nonlinear plasticity, contact or arbitrary CFD.
"""
from typing import Any as _EDAAny
from collections import Counter
import math
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from .spec import require,positive,nonnegative,result,finite_tree,ValidationError
from .geometry import mesh,geo

def tetra_data(vertices: '_EDAAny',tetrahedra: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    v=np.asarray(vertices,float);t=np.asarray(tetrahedra)
    require(v.ndim==2 and v.shape[1]==3 and 4<=len(v)<=30000 and np.isfinite(v).all(),"Mesh vertices")
    require(t.ndim==2 and t.shape[1]==4 and np.issubdtype(t.dtype,np.integer) and 1<=len(t)<=100000,"Integer tetrahedra")
    require(t.min()>=0 and t.max()<len(v) and len({tuple(sorted(x)) for x in t})==len(t) and len(np.unique(t))==len(v),"Invalid/duplicate cells or orphan node")
    edges=v[t[:,1:]]-v[t[:,0:1]];det=np.linalg.det(edges)
    length=np.linalg.norm(edges,axis=2).max(axis=1);require(np.all(det>1e-12*length**3),"Non-positive or degenerate tetrahedron")
    inv=np.linalg.inv(edges.transpose(0,2,1));gr=np.concatenate([-inv.sum(axis=1)[:,None,:],inv],axis=1) # rows: grad N0..N3
    faces=Counter(tuple(sorted(q[i] for i in face)) for q in t for face in ((0,1,2),(0,1,3),(0,2,3),(1,2,3)))
    require(max(faces.values())<=2,"Non-manifold mesh face")
    return v,t,det/6,gr,{f for f,n in faces.items() if n==1}

def coeffs(x: '_EDAAny',n: '_EDAAny',positive_only: 'bool'=True) -> '_EDAAny':
    a=np.asarray(x,float);a=np.full(n,float(a)) if a.ndim==0 else a
    require(a.shape==(n,) and np.isfinite(a).all() and (not positive_only or min(a)>0),"Material/source cell array")
    return a

def assemble(t: '_EDAAny',local: '_EDAAny',n: '_EDAAny') -> '_EDAAny':
    m=t.shape[1];return coo_matrix((local.ravel(),(np.repeat(t,m,axis=1).ravel(),np.tile(t,(1,m)).ravel())),shape=(n,n)).tocsr()

def constraints(K: '_EDAAny',f: '_EDAAny',fixed: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    nodes=np.array(sorted(fixed),dtype=int);require(len(nodes)>0 and nodes.min()>=0 and nodes.max()<len(f),"Dirichlet constraints required")
    y=np.zeros(len(f));y[nodes]=[fixed[int(i)] for i in nodes];require(np.isfinite(y).all(),"Finite prescribed value")
    free=np.setdiff1d(np.arange(len(f)),nodes)
    if len(free):y[free]=spsolve(K[free][:,free],f[free]-K[free][:,nodes]@y[nodes])
    require(np.isfinite(y).all(),"Singular or invalid system")
    r=K@y-f;err=float(np.max(np.abs(r[free]))) if len(free) else 0.
    scale=max(np.max(np.abs(K@y)),np.max(np.abs(f)),1e-20);require(err<=1e-7*scale+1e-12,"Free DOF residual failure")
    return y,r,err

def scalar_fem(vertices: '_EDAAny',tetrahedra: '_EDAAny',conductivity: '_EDAAny',source: '_EDAAny',dirichlet: '_EDAAny',robin: '_EDAAny'=None,flux: '_EDAAny'=None) -> 'tuple[_EDAAny, ...]':
    v,t,vol,g,boundary=tetra_data(vertices,tetrahedra);k=coeffs(conductivity,len(t));q=coeffs(source,len(t),False)
    local=np.einsum("tij,tkj->tik",g,g)*(k*vol)[:,None,None];K=assemble(t,local,len(v));f=np.zeros(len(v));np.add.at(f,t.ravel(),np.repeat(q*vol/4,4))
    fixed={}
    for item in dirichlet:
        require(len(item)==2 and type(item[0]) is int and item[0] not in fixed,"Unique Dirichlet node/value");fixed[item[0]]=float(item[1])
    used=set()
    for row in robin or []:
        face=tuple(sorted(row["face"]));h=float(row["h"]);ambient=float(row["ambient"]);positive(h=h);require(face in boundary and face not in used and math.isfinite(ambient),"Valid unique Robin boundary face");used.add(face)
        ids=np.array(face);a,b,c=v[ids];area=np.linalg.norm(np.cross(b-a,c-a))/2
        M=h*area/12*(np.ones((3,3))+np.eye(3));K+=assemble(ids[None,:],M[None,:,:],len(v));f[ids]+=h*area*ambient/3
    for row in flux or []:
        face=tuple(sorted(row["face"]));qf=float(row["inward_flux"]);require(face in boundary and face not in used and math.isfinite(qf),"Valid unique Neumann face");used.add(face)
        ids=np.array(face);a,b,c=v[ids];f[ids]+=qf*np.linalg.norm(np.cross(b-a,c-a))/6
    # Every connected component must have a Dirichlet or Robin anchor; constraints()
    # requires Dirichlet at least on one node and checks numerical residual.
    from scipy.sparse.csgraph import connected_components
    count,labels=connected_components(K,directed=False);anchors=set(fixed)|{i for row in robin or [] for i in row["face"]}
    require(set(labels[list(anchors)])==set(range(count)) if anchors and all(0<=j<len(v) for j in anchors) else False,"Unanchored connected mesh component")
    y,r,err=constraints(K,f,fixed);gradient=np.einsum("tij,ti->tj",g,y[t]);return v,t,vol,y,r,err,gradient,boundary

def scalar_result(vertices: '_EDAAny',tetrahedra: '_EDAAny',conductivity: '_EDAAny',source: '_EDAAny',dirichlet: '_EDAAny',robin: '_EDAAny'=None,flux: '_EDAAny'=None) -> 'dict[str, _EDAAny]':
    v,t,vol,y,r,err,grad,boundary=scalar_fem(vertices,tetrahedra,conductivity,source,dirichlet,robin,flux)
    return result(dict(nodes=len(v),cells=len(t),minimum=float(y.min()),maximum=float(y.max()),volume_m3=vol.sum(),free_residual=err,dirichlet_reaction=r.sum()),geometry=geo(v,t),field={"name":"Temperature","unit":"K","nodal_values":y,"cell_heat_flux_w_m2":-coeffs(conductivity,len(t))[:,None]*grad})

def elasticity(vertices: '_EDAAny',tetrahedra: '_EDAAny',young: '_EDAAny',poisson: '_EDAAny',delta_t: '_EDAAny',alpha: '_EDAAny',dirichlet: '_EDAAny',tractions: '_EDAAny'=None,body_force: '_EDAAny'=None) -> 'dict[str, _EDAAny]':
    v,t,vol,g,boundary=tetra_data(vertices,tetrahedra);n=len(t);E=coeffs(young,n);nu=coeffs(poisson,n,False);a=coeffs(alpha,n,False);dt=coeffs(delta_t,n,False)
    require(np.all((-1<nu)&(nu<.5)),"Elastic Poisson ratio")
    lam=E*nu/((1+nu)*(1-2*nu));mu=E/(2*(1+nu));D=np.zeros((n,6,6));D[:,:3,:3]=lam[:,None,None];D[:,range(3),range(3)]+=2*mu[:,None];D[:,range(3,6),range(3,6)]=mu[:,None]
    B=np.zeros((n,6,12))
    for i in range(4):
        x,y,z=g[:,i,:].T;j=3*i
        B[:,0,j]=x;B[:,1,j+1]=y;B[:,2,j+2]=z;B[:,3,j]=y;B[:,3,j+1]=x;B[:,4,j+1]=z;B[:,4,j+2]=y;B[:,5,j]=z;B[:,5,j+2]=x
    et=np.zeros((n,6));et[:,:3]=(a*dt)[:,None];dofs=(3*t[:,:,None]+np.arange(3)[None,None,:]).reshape(n,12)
    local=np.einsum("tji,tjk,tkl->til",B,D,B)*vol[:,None,None]
    K=assemble(dofs,local,3*len(v));f=np.zeros(3*len(v));load=np.einsum("tji,tjk,tk->ti",B,D,et)*vol[:,None]
    if body_force is not None:
        bf=np.asarray(body_force,float);require(bf.shape==(3,) and np.isfinite(bf).all(),"Body force");load+=np.tile(bf,4)[None,:]*vol[:,None]/4
    np.add.at(f,dofs.ravel(),load.ravel())
    for row in tractions or []:
        face=tuple(sorted(row["face"]));force=np.asarray(row["traction"],float);require(face in boundary and force.shape==(3,) and np.isfinite(force).all(),"Traction boundary")
        a0,b,c=v[list(face)];load=force*np.linalg.norm(np.cross(b-a0,c-a0))/6
        for i in face:f[3*i:3*i+3]+=load
    fixed={}
    for node,axis,val in dirichlet:
        require(type(node)is int and 0<=node<len(v) and type(axis)is int and 0<=axis<3 and 3*node+axis not in fixed,"Fixed DOF");fixed[3*node+axis]=float(val)
    from scipy.sparse.csgraph import connected_components
    adjacency=assemble(t,np.ones((n,4,4)),len(v));require(connected_components(adjacency,directed=False,return_labels=False)==1,"Disconnected elasticity meshes must be solved as separate bodies")
    # Rigid-body constraint rank (translation+rotation) for the connected solid.
    R=np.zeros((3*len(v),6));scale=np.ptp(v,axis=0).max();center=v.mean(axis=0)
    for i,(x,y,z) in enumerate((v-center)/scale):
        R[3*i:3*i+3,:3]=np.eye(3);R[3*i:3*i+3,3:]=[[0,z,-y],[-z,0,x],[y,-x,0]]
    require(len(fixed)>=6 and np.linalg.matrix_rank(R[list(fixed)])==6,"Rigid motion not constrained")
    u,r,err=constraints(K,f,fixed);uv=u.reshape(-1,3);strain=np.einsum("tij,tj->ti",B,u[dofs]);stress=np.einsum("tij,tj->ti",D,strain-et)
    x,y,z,xy,yz,zx=stress.T;vm=np.sqrt(.5*((x-y)**2+(y-z)**2+(z-x)**2)+3*(xy**2+yz**2+zx**2))
    return result(dict(max_displacement_m=np.linalg.norm(uv,axis=1).max(),max_von_mises_pa=vm.max(),free_residual_n=err,reaction_n=r.reshape(-1,3).sum(axis=0)),geometry=geo(v,t),field={"name":"Displacement magnitude","unit":"m","nodal_values":np.linalg.norm(uv,axis=1),"displacements_m":uv,"cell_stress_pa":stress,"cell_von_mises_pa":vm})

def refine_edge(vertices: '_EDAAny',tetrahedra: '_EDAAny',cell_values: '_EDAAny',marked: '_EDAAny') -> 'dict[str, _EDAAny]':
    """Conforming bisection of every tetra incident to chosen longest edge.
    Returns parent map and interpolation for caller-controlled materials/BC transfer.
    """
    v,t,vol,_,_=tetra_data(vertices,tetrahedra);require(0<=marked<len(t),"Marked tetrahedron");vals=np.asarray(cell_values,float);require(vals.shape==(len(t),),"Cell values")
    ends=max(itertools_pairs(t[marked]),key=lambda e:np.linalg.norm(v[e[0]]-v[e[1]]));a,b=ends;j=len(v);nv=np.vstack([v,(v[a]+v[b])/2]);new=[];parent=[]
    for i,q in enumerate(t):
        if a in q and b in q:
            for replace in (a,b):
                child=[j if x==replace else int(x) for x in q]
                if np.linalg.det(nv[child[1:]]-nv[child[0]])<0:child[2],child[3]=child[3],child[2]
                new.append(child);parent.append(i)
        else:new.append(q.tolist());parent.append(i)
    _,nt,nvol,_,_=tetra_data(nv,new);require(math.isclose(nvol.sum(),vol.sum(),rel_tol=1e-10),"Refinement volume mismatch")
    return result(dict(original_cells=len(t),refined_cells=len(nt),volume_m3=nvol.sum(),edge=[int(a),int(b)]),geometry=geo(nv,nt),parent_cells=parent,cell_values=vals[parent],new_node=j)
def itertools_pairs(q: '_EDAAny') -> 'list[_EDAAny]':
    from itertools import combinations
    return list(combinations(q,2))

def electrothermal_demo(n: 'int'=5,voltage: 'float'=1.,sigma: 'float'=2e4,k: 'float'=20.,alpha: 'float'=2e-6,young: 'float'=1e11,ambient: 'float'=300.) -> 'dict[str, _EDAAny]':
    """3D coupled conduction and Joule heating followed by mechanical deformation.
    All geometry and constitutive assumptions are synthetic, no PDK claims."""
    require(type(n)is int and 2<=n<=14,"Structured cube mesh size");positive(voltage=voltage,sigma=sigma,k=k,young=young,ambient=ambient)
    side=.003
    v,t,_,vol,_,_=mesh(side,side,[{"name":"conductive die","thickness":side,"conductivity":k}],n,n,n)
    vv=v.tolist();tt=t.tolist();left=np.where(v[:,0]==0)[0];right=np.where(v[:,0]==side)[0]
    bc=[[int(i),0.] for i in left]+[[int(i),voltage] for i in right]
    _,_,vol,V,R,er,g,bnd=scalar_fem(vv,tt,sigma,0.,bc);Q=sigma*np.sum(g*g,axis=1)
    # Temperature anchors at z=0; Robin cooling on upper z face.
    low=np.where(v[:,2]==0)[0];face_bc=[{"face":list(f),"h":5000.,"ambient":ambient} for f in sorted(bnd) if np.all(v[list(f),2]==side)]
    _,_,_,T,react,te,tgrad,_=scalar_fem(vv,tt,k,Q,[[int(i),ambient] for i in low],face_bc)
    # Clamp the full bottom face, otherwise mechanically free.
    disp=elasticity(vv,tt,young,.27,T[t].mean(axis=1)-ambient,alpha,[[int(i),j,0.] for i in low for j in range(3)])
    power=float(np.dot(Q,vol));current=float(R[right].sum());require(math.isclose(power,current*voltage,rel_tol=1e-8),"Joule power conservation")
    ggeo=geo(v,t);temp=result(dict(max_temperature_k=T.max(),joule_power_w=power,electric_current_a=current,temperature_residual_w=te,electrical_residual_a=er),geometry=ggeo,field={"name":"Temperature","unit":"K","nodal_values":T,"cell_heat_flux_w_m2":-k*tgrad})
    electric=result(dict(joule_power_w=power,current_a=current,voltage_v=voltage,residual_a=er),geometry=ggeo,field={"name":"Electric potential","unit":"V","nodal_values":V,"cell_current_density_a_m2":-sigma*g})
    return {"electric":electric,"thermal":temp,"mechanical":disp,"power_balance_error_w":abs(power-current*voltage),"scope":"Steady one-way 3D electrothermal and linear thermoelastic coupling, synthetic materials"}

from .fluid3d import navier_stokes_3d
MESH_OPERATIONS={"fluid3d":navier_stokes_3d,"thermal":scalar_result,"elasticity":elasticity,"refine":refine_edge,"electrothermal":electrothermal_demo}
from .observability import instrument
@instrument("mesh_operation")
def run_mesh_operation(operation: '_EDAAny',parameters: '_EDAAny') -> 'dict[str, _EDAAny]':
    from .catalog import hash_value
    from . import __version__
    from .enterprise_fem import transient_heat,nonlinear_electrothermal,structural_modes,adaptive_heat
    from .tensor_thermal import tensor_thermal
    operations={"tensor_thermal":tensor_thermal,**MESH_OPERATIONS,"transient_heat":transient_heat,"nonlinear_electrothermal":nonlinear_electrothermal,"structural_modes":structural_modes,"adaptive_heat":adaptive_heat}
    require(operation in operations and isinstance(parameters,dict),"Unknown mesh operation or invalid parameters")
    finite_tree(parameters)
    fn=operations[operation]
    import inspect
    try:inspect.signature(fn).bind(**parameters)
    except TypeError as e:raise ValidationError("Mesh operation parameter mismatch") from e
    out=fn(**parameters)
    return {"operation":operation,"input_hash":hash_value(parameters),"output_hash":hash_value(out),"solver_revision":__version__,"result":out,"qualification":"not_qualified"}
