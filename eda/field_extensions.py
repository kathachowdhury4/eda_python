"""3D nodal tetrahedral heat/electrostatics and 1D staggered Maxwell FDTD."""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve, factorized
from .geometry import mesh,geo,STACK
from .spec import alternate_model as model,result,require,positive,nonnegative
EPS0=8.8541878128e-12
MU0=1.25663706212e-6

def matrices(v: '_EDAAny',t: '_EDAAny',vol: '_EDAAny',conductivities: '_EDAAny',capacity: '_EDAAny'=None) -> 'tuple[_EDAAny, ...]':
    X=np.concatenate([np.ones((len(t),4,1)),v[t]],axis=2);grad=np.linalg.inv(X)[:,1:,:]
    local=np.einsum('tki,tkl,tlj->tij',grad,conductivities,grad)*vol[:,None,None]
    ii=np.repeat(t,4,axis=1).ravel();jj=np.tile(t,(1,4)).ravel();K=coo_matrix((local.ravel(),(ii,jj)),shape=(len(v),len(v))).tocsr()
    M=None
    if capacity is not None:
        ml=vol[:,None,None]*capacity[:,None,None]*(np.ones((4,4))+np.eye(4))/20
        M=coo_matrix((ml.ravel(),(ii,jj)),shape=K.shape).tocsr()
    return K,M,grad

def dirichlet(v: '_EDAAny',z: '_EDAAny',cold: '_EDAAny',hot: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    bottom=np.flatnonzero(v[:,2]==z[0]);top=np.flatnonzero(v[:,2]==z[-1]);fixed=np.r_[bottom,top];free=np.setdiff1d(np.arange(len(v)),fixed);u=np.zeros(len(v));u[bottom]=cold;u[top]=hot;return fixed,free,u,bottom,top

@model('D15-F02','3D transient heat FEM','Consistent mass P1 tetrahedra, backward Euler; isotropic layers, constant volumetric capacity, fixed z-face temperatures, insulated sides; uniform initial interior','SI',dict(**STACK,cold=300.,hot=300.,initial=300.,capacity=2e6,heat=0.,dt=.01,steps=5),dict(final_mean_k=300.,final_max_k=300.),atol=1e-7)
def transient(width: '_EDAAny',depth: '_EDAAny',layers: '_EDAAny',nx: '_EDAAny',ny: '_EDAAny',nz_per_layer: '_EDAAny',cold: 'float',hot: 'float',initial: 'float',capacity: 'float',heat: 'float',dt: 'float',steps: 'int') -> 'dict[str, _EDAAny]':
    positive(cold=cold,hot=hot,initial=initial,capacity=capacity,dt=dt);nonnegative(heat=heat);require(1<=steps<=500,'Transient step limit');v,t,mat,vol,h,z=mesh(width,depth,layers,nx,ny,nz_per_layer);require(len(v)<=6000,'Transient node budget')
    k=np.array([l['conductivity'] for l in layers])[mat];K,M,grad=matrices(v,t,vol,k[:,None,None]*np.eye(3)[None,:,:],np.full(len(t),capacity));fixed,free,T,bottom,top=dirichlet(v,z,cold,hot);T[free]=initial
    f=np.zeros(len(v));np.add.at(f,t.ravel(),np.repeat(heat*vol/4,4));A=M/dt+K;solve=factorized(A[free][:,free].tocsc()) if len(free) else None
    times=[0.];means=[float((M@T).sum()/M.sum())];err=0.
    for step in range(steps):
        old=T.copy();rhs=M@old/dt+f
        if len(free):T[free]=solve(rhs[free]-A[free][:,fixed]@T[fixed])
        residual=M@(T-old)/dt+K@T-f;balance=abs(float((M@(T-old)/dt).sum()-f.sum()-residual[fixed].sum()));scale=max(1.,abs(float(f.sum())),float(np.linalg.norm(residual[fixed],1)))
        require(balance<=1e-7*scale and (not len(free) or np.linalg.norm(residual[free],np.inf)<=1e-7*scale),'Transient energy balance failed');err=max(err,balance);times.append((step+1)*dt);means.append(float((M@T).sum()/M.sum()))
    require(np.min(T)>0,'Nonphysical nonpositive temperature');return result(dict(final_mean_k=means[-1],final_max_k=T.max(),max_balance_error_w=err),series=dict(time_s=times,mean_temperature_k=means),geometry=geo(v,t,material_ids=mat),field=dict(name='Temperature',unit='K',nodal_values=T))

@model('D15-F03','3D anisotropic thermal FEM','Homogeneous orthotropic diagonal conductivity, P1 tetrahedra, fixed z-face temperatures, insulated sides, no source','SI',dict(width=.01,depth=.01,height=.002,nx=3,ny=3,nz=4,k=[10.,20.,30.],cold=300.,hot=340.),dict(heat_w=60.),atol=1e-7)
def anisotropic(width: 'float',depth: 'float',height: 'float',nx: 'int',ny: 'int',nz: 'int',k: 'list[_EDAAny]',cold: 'float',hot: 'float') -> 'dict[str, _EDAAny]':
    positive(cold=cold,hot=hot);require(len(k)==3 and all(type(x) in (float,int) and x>0 for x in k),'Three positive conductivities required');v,t,mat,vol,h,z=mesh(width,depth,[dict(name='solid',thickness=height,conductivity=1.)],nx,ny,nz);K,M,grad=matrices(v,t,vol,np.broadcast_to(np.diag(k),(len(t),3,3)));fixed,free,T,bottom,top=dirichlet(v,z,cold,hot)
    if len(free):T[free]=spsolve(K[free][:,free],-K[free][:,fixed]@T[fixed]);r=K@T
    else:r=K@T
    require(abs(r.sum())<1e-7*max(1.,abs(r[top].sum())),'Heat balance failed');q=-np.einsum('ij,tj->ti',np.diag(k),np.einsum('tki,ti->tk',grad,T[t]));return result(dict(heat_w=r[top].sum()),geometry=geo(v,t),field=dict(name='Temperature',unit='K',nodal_values=T,cell_heat_flux_w_m2=q))

@model('D14-F13','3D quasi-static electrostatic FEM','Homogeneous dielectric, P1 tetrahedral Laplace solve with parallel plate Dirichlet and insulating side faces; no fringing outside box','SI',dict(width=.01,depth=.01,height=.001,nx=3,ny=3,nz=3,er=4.,voltage=2.),dict(capacitance_f=EPS0*4*.01*.01/.001),rtol=1e-8,atol=0.)
def electrostatic(width: 'float',depth: 'float',height: 'float',nx: 'int',ny: 'int',nz: 'int',er: 'float',voltage: 'float') -> 'dict[str, _EDAAny]':
    positive(er=er);require(voltage!=0,'Nonzero voltage required for capacitance');v,t,mat,vol,h,z=mesh(width,depth,[dict(name='dielectric',thickness=height,conductivity=1.)],nx,ny,nz);K,M,grad=matrices(v,t,vol,np.broadcast_to(EPS0*er*np.eye(3),(len(t),3,3)));fixed,free,u,bottom,top=dirichlet(v,z,0.,voltage)
    if len(free):u[free]=spsolve(K[free][:,free],-K[free][:,fixed]@u[fixed])
    r=K@u;charge=r[top].sum();energy=.5*u@(K@u);require(abs(r.sum())<=1e-8*abs(charge) and math.isclose(energy,.5*charge*voltage,rel_tol=1e-8),'Electrostatic charge or energy inconsistency');E=-np.einsum('tki,ti->tk',grad,u[t]);return result(dict(capacitance_f=charge/voltage,stored_energy_j=energy,top_charge_c=charge),geometry=geo(v,t),field=dict(name='Potential',unit='V',nodal_values=u,cell_electric_field_v_m=E))

@model('D14-F02','1D Maxwell Yee FDTD','Lossless homogeneous 1D transverse electromagnetic standing wave, PEC end walls; staggered E/H leapfrog with Courant bound; not general 3D FDTD','SI',dict(length=1.,cells=100,courant=.5,steps=200,er=1.,mode=1),dict(electric_midpoint=-1.),rtol=.002,atol=1e-8)
def fdtd(length: 'float',cells: 'int',courant: 'float',steps: 'int',er: 'float',mode: 'int') -> 'dict[str, _EDAAny]':
    positive(length=length,er=er);require(10<=cells<=2000 and 1<=steps<=10000 and cells*steps<=5_000_000 and 0<courant<=1 and 1<=mode<cells//4,'FDTD grid/Courant/mode bound');eps=EPS0*er;c=1/math.sqrt(eps*MU0);dx=length/cells;dt=courant*dx/c;x=np.linspace(0,length,cells+1);E=np.sin(mode*math.pi*x/length);E[[0,-1]]=0.
    # E at t=0, H at t=-dt/2: exact discrete eigenmode time staggering.
    omega_dt=2*math.asin(courant*math.sin(mode*math.pi/(2*cells)));H=math.sqrt(eps/MU0)*np.cos(mode*math.pi*(np.arange(cells)+.5)/cells)*math.sin(omega_dt/2)
    for _ in range(steps):H-=dt/(MU0*dx)*np.diff(E);E[1:-1]-=dt/(eps*dx)*np.diff(H)
    return result(dict(electric_midpoint=E[cells//2],time_s=steps*dt,discrete_omega_rad_s=omega_dt/dt),series=dict(x_m=x,electric_v_m=E,magnetic_a_m=H))

@model('D15-F20','Conservative field transfer','1D cell-average overlap remapping of intensive field, identical source/target extents; integral conserved','SI',dict(source_edges=[0.,1.,2.],target_edges=[0.,.5,1.5,2.],values=[2.,4.]),dict(source_integral=6.,target_integral=6.,middle_value=3.))
def transfer(source_edges: 'list[_EDAAny]',target_edges: 'list[_EDAAny]',values: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    a,b,c=[np.asarray(x,float) for x in (source_edges,target_edges,values)];require(a.ndim==b.ndim==c.ndim==1 and 2<=len(a)<=2001 and 2<=len(b)<=2001 and len(c)==len(a)-1 and np.all(np.diff(a)>0) and np.all(np.diff(b)>0) and a[0]==b[0] and a[-1]==b[-1],'Strictly increasing common-domain grids required');out=np.zeros(len(b)-1);i=j=0
    while i<len(c) and j<len(out):
        overlap=max(0.,min(a[i+1],b[j+1])-max(a[i],b[j]));out[j]+=overlap*c[i]
        if a[i+1]<=b[j+1]:i+=1
        else:j+=1
    out/=np.diff(b);s=float(c@np.diff(a));t=float(out@np.diff(b));require(abs(s-t)<=1e-10*max(1.,float(abs(c)@np.diff(a))),'Transfer conservation failed');return result(dict(source_integral=s,target_integral=t,middle_value=out[len(out)//2]),series=dict(target_edges=b,values=out))
