"""Advanced 3D engineering solvers, bounded research implementation.
Sparse P1 FEM transient heat, temperature-dependent electrothermal Picard,
structural eigenmodes and goal-specific conforming adaptive heat mesh.
"""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import factorized,eigsh
from .spec import require,positive,result,ValidationError
from .mesh_solver import tetra_data,assemble,coeffs,scalar_fem,refine_edge,elasticity
from .geometry import mesh,geo

def transient_heat(vertices: '_EDAAny',tetrahedra: '_EDAAny',conductivity: '_EDAAny',capacity: '_EDAAny',source: '_EDAAny',initial: '_EDAAny',dirichlet: '_EDAAny',dt: 'float'=.01,steps: 'int'=10,store_frames: 'bool'=False) -> 'dict[str, _EDAAny]':
    """Implicit backward Euler with consistent tetra stiffness and lumped capacity.
    Fixed Dirichlet values; insulated unspecified faces; source per unit volume.
    Factorization reused; discrete energy and free residual checked every step.
    """
    positive(dt=dt);require(type(steps)is int and 1<=steps<=1000,"Time-step budget")
    v,t,vol,g,_=tetra_data(vertices,tetrahedra);n=len(v)
    k=coeffs(conductivity,len(t));cap=coeffs(capacity,len(t));q=coeffs(source,len(t),False)
    K=assemble(t,np.einsum("tij,tkj->tik",g,g)*(k*vol)[:,None,None],n)
    M=np.zeros(n);f=np.zeros(n);np.add.at(M,t.ravel(),np.repeat(cap*vol/4,4));np.add.at(f,t.ravel(),np.repeat(q*vol/4,4))
    y=np.asarray(initial,float);y=np.full(n,float(y)) if y.ndim==0 else y.copy()
    require(y.shape==(n,) and np.isfinite(y).all() and min(y)>0,"Positive Kelvin initial temperature")
    fixed={}
    for j,value in dirichlet:
        require(type(j)is int and 0<=j<n and j not in fixed,"Prescribed node");positive(value=value);fixed[j]=value
    ix=np.array(sorted(fixed),int);free=np.setdiff1d(np.arange(n),ix);require(len(free)>0,"No free thermal degrees")
    fixed_value=np.array([fixed[j] for j in ix]);y[ix]=fixed_value;energy=[float(M@y)];temps=[float(y.max())];max_res=0.;max_balance=0.
    A=K+diags(M/dt);solve=factorized(A[free][:,free].tocsc());coupling=A[free][:,ix]@fixed_value
    snapshots=[{"time_s":0.,"values":y.copy()}] if store_frames else []
    stride=max(1,math.ceil(steps/50))
    for iteration in range(steps):
        old=y.copy();rhs=f+M*old/dt;y[free]=solve(rhs[free]-coupling)
        residual=A@y-rhs;err=float(np.max(np.abs(residual[free])));balance=abs(float(M@(y-old)/dt-f.sum()-residual[ix].sum()))
        scale=max(1.,float(np.max(np.abs(rhs))),abs(f.sum()))
        require(np.isfinite(y).all() and min(y)>0 and err<1e-8*scale and balance<1e-7*scale,"Transient heat or energy failure")
        max_res=max(max_res,err);max_balance=max(max_balance,balance);energy.append(float(M@y));temps.append(float(y.max()))
        if store_frames and ((iteration+1)%stride==0 or iteration+1==steps):snapshots.append({"time_s":(iteration+1)*dt,"values":y.copy()})
    return result(dict(max_temperature_k=y.max(),min_temperature_k=y.min(),thermal_energy_change_j=energy[-1]-energy[0],max_free_residual_w=max_res,max_balance_error_w=max_balance,steps=steps),series={"time_s":np.arange(steps+1)*dt,"thermal_energy_j":energy,"max_temperature_k":temps},geometry=geo(v,t),field={"name":"Transient temperature","unit":"K","nodal_values":y},**({"frames":snapshots} if store_frames else {}))

def nonlinear_electrothermal(n: 'int'=4,side: 'float'=.003,voltage: 'float'=.2,sigma0: 'float'=2e4,tcr: 'float'=.003,k: 'float'=20.,ambient: 'float'=300.,relaxation: 'float'=.6,tol: 'float'=1e-7,max_iter: 'int'=100) -> 'dict[str, _EDAAny]':
    """Two-way material feedback: sigma(T)=sigma0/(1+tcr*(T-Tref)).
    Coupled electrical conduction/thermal PDEs, damped fixed point,
    conserved Joule power, nonlinear residual history and nonconvergence rejection.
    """
    positive(side=side,voltage=voltage,sigma0=sigma0,k=k,ambient=ambient,tol=tol)
    require(type(n)is int and 2<=n<=10 and 0<relaxation<=1 and 1<=max_iter<=300 and tcr>=0,"Nonlinear controls")
    v,t,_,vol,_,_=mesh(side,side,[{"name":"die","thickness":side,"conductivity":k}],n,n,n)
    vv=v.tolist();tt=t.tolist();T=np.full(len(v),ambient);history=[]
    left=np.where(v[:,0]==0)[0];right=np.where(v[:,0]==side)[0];low=np.where(v[:,2]==0)[0]
    vb=[[int(i),0.] for i in left]+[[int(i),voltage] for i in right];tb=[[int(i),ambient] for i in low]
    for iteration in range(max_iter):
        sigma=sigma0/(1+tcr*(T[t].mean(axis=1)-ambient))
        _,_,vol,V,R,er,g,bnd=scalar_fem(vv,tt,sigma,0.,vb)
        Q=sigma*np.sum(g*g,axis=1)
        _,_,_,Tnext,rt,te,tgrad,_=scalar_fem(vv,tt,k,Q,tb)
        residual=float(np.max(np.abs(Tnext-T)));power=float(vol@Q);current=float(R[right].sum())
        require(math.isclose(power,voltage*current,rel_tol=1e-8),"Electrical power imbalance")
        history.append(residual)
        if residual<=tol*max(1.,float(np.max(np.abs(Tnext-ambient)))):T=Tnext;break
        T+=relaxation*(Tnext-T)
    else:raise ValidationError("Electrothermal fixed point not converged within budget")
    return result(dict(max_temperature_k=T.max(),current_a=current,joule_power_w=power,iterations=len(history),coupling_residual_k=residual,power_balance_w=abs(power-current*voltage)),series={"iteration":list(range(1,len(history)+1)),"residual_k":history},geometry=geo(v,t),field={"name":"Nonlinear electrothermal temperature","unit":"K","nodal_values":T,"electric_potential_v":V,"cell_conductivity_s_m":sigma})

def structural_modes(vertices: '_EDAAny',tetrahedra: '_EDAAny',young: '_EDAAny',poisson: '_EDAAny',density: '_EDAAny',fixed_dofs: '_EDAAny',modes: 'int'=5) -> 'dict[str, _EDAAny]':
    """General 3D linear elastic generalized eigensystem K u = omega² M u.
    Lumped positive mass, sparse shift-invert Lanczos, residual and mode normalization.
    """
    v,t,vol,g,_=tetra_data(vertices,tetrahedra);n=len(t);E=coeffs(young,n);nu=coeffs(poisson,n,False);rho=coeffs(density,n)
    require(np.all((-1<nu)&(nu<.5)),"Poisson ratio")
    lam=E*nu/((1+nu)*(1-2*nu));mu=E/(2*(1+nu));D=np.zeros((n,6,6));D[:,:3,:3]=lam[:,None,None];D[:,range(3),range(3)]+=2*mu[:,None];D[:,range(3,6),range(3,6)]=mu[:,None]
    B=np.zeros((n,6,12))
    for i in range(4):
        x,y,z=g[:,i,:].T;j=3*i
        B[:,0,j]=x;B[:,1,j+1]=y;B[:,2,j+2]=z;B[:,3,j]=y;B[:,3,j+1]=x;B[:,4,j+1]=z;B[:,4,j+2]=y;B[:,5,j]=z;B[:,5,j+2]=x
    dofs=(3*t[:,:,None]+np.arange(3)[None,None,:]).reshape(n,12)
    K=assemble(dofs,np.einsum("tji,tjk,tkl->til",B,D,B)*vol[:,None,None],3*len(v))
    M=np.zeros(3*len(v));np.add.at(M,dofs.ravel(),np.repeat(rho*vol/4,12))
    fixed=[3*j+i for j,i in fixed_dofs];require(len(set(fixed))==len(fixed) and all(0<=x<len(M) for x in fixed) and len(fixed)>=6,"Clamped constraint DOFs")
    free=np.setdiff1d(np.arange(len(M)),fixed);require(type(modes)is int and 1<=modes<=16 and modes<len(free),"Eigenmode budget")
    k=K[free][:,free];mass=diags(M[free]);vals,U=eigsh(k,k=modes,M=mass,sigma=0.,which="LM",v0=np.ones(len(free)))
    order=np.argsort(vals);vals=vals[order];U=U[:,order];require(np.all(vals>0),"Unconstrained rigid body or negative mode")
    residuals=[]
    for j,w in enumerate(vals):
        a=k@U[:,j];b=w*(mass@U[:,j]);residuals.append(float(np.linalg.norm(a-b)/max(np.linalg.norm(a),1e-20)))
    require(max(residuals)<1e-6 and np.max(np.abs(U.T@(mass@U)-np.eye(modes)))<1e-6,"Eigenmode verification failed")
    full=np.zeros((len(M),modes));full[free]=U;first=full[:,0].reshape(-1,3);norm=np.linalg.norm(first,axis=1);norm/=max(norm)
    frequencies=np.sqrt(vals)/(2*math.pi)
    return result(dict(first_frequency_hz=frequencies[0],mode_count=modes,max_relative_residual=max(residuals)),series={"mode":list(range(1,modes+1)),"frequency_hz":frequencies,"relative_residual":residuals},geometry=geo(v,t),field={"name":"First mode relative amplitude","unit":"normalized","nodal_values":norm,"mass_normalized_mode":first})

def adaptive_heat(vertices: '_EDAAny',tetrahedra: '_EDAAny',conductivity: '_EDAAny',source: '_EDAAny',dirichlet: '_EDAAny',refinement_steps: 'int'=2) -> 'dict[str, _EDAAny]':
    """Conforming local thermal refinement using element residual + flux jumps.
    Dirichlet interpolation on split boundary edge; insulated remaining boundaries.
    Source/conductivity inherited by parent mapping; reports estimator, not certified error.
    """
    require(type(refinement_steps)is int and 0<=refinement_steps<=20,"Adaptive refinement budget")
    v,t,vol,g,bnd=tetra_data(vertices,tetrahedra);k=coeffs(conductivity,len(t));q=coeffs(source,len(t),False);bc={int(i):float(x) for i,x in dirichlet};history=[]
    for i in range(refinement_steps+1):
        v,t,vol,y,r,err,grad,bnd=scalar_fem(v,t,k,q,[[j,x] for j,x in bc.items()])
        h=np.cbrt(vol);eta=(q*vol)**2*h*h;faces={}
        flux=-k[:,None]*grad
        for j,cell in enumerate(t):
            for face in ((0,1,2),(0,1,3),(0,2,3),(1,2,3)):
                f=tuple(sorted(int(cell[a]) for a in face))
                if f in faces:
                    other=faces[f];a,b,c=v[list(f)];normal=np.cross(b-a,c-a);area=np.linalg.norm(normal)/2;normal/=2*area
                    jump=float((flux[j]-flux[other])@normal);val=jump*jump*area*math.sqrt(area)
                    eta[j]+=val/2;eta[other]+=val/2
                else:faces[f]=j
        history.append({"cells":len(t),"estimator":float(np.sqrt(eta.sum())),"free_residual":err})
        if i==refinement_steps:break
        a=refine_edge(v,t,k,int(eta.argmax()));parents=np.array(a["parent_cells"]);edge=a["metrics"]["edge"];j=a["new_node"]
        # only interpolate when split edge is on boundary face AND both endpoints fixed
        if all(x in bc for x in edge) and any(set(edge)<=set(face) for face in bnd):bc[j]=(bc[edge[0]]+bc[edge[1]])/2
        v=np.array(a["geometry"]["vertices_m"]);t=np.array(a["geometry"]["tetrahedra"]);k=k[parents];q=q[parents]
    return result(dict(cells=len(t),nodes=len(v),max_temperature_k=y.max(),free_residual_w=err),geometry=geo(v,t),field={"name":"Adaptively refined heat field","unit":"K","nodal_values":y,"cell_heat_flux_w_m2":flux},refinement_history=history)
