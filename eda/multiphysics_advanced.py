"""3D finite elements, conservative transfer and electromagnetics reference models."""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import spsolve,factorized
from .geometry import mesh,geo,STACK
from .spec import model,result,require,positive,nonnegative,ValidationError
def matrices(width: '_EDAAny',depth: '_EDAAny',layers: '_EDAAny',nx: '_EDAAny',ny: '_EDAAny',nz_per_layer: '_EDAAny',anisotropy: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    v,t,mat,vol,h,z=mesh(width,depth,layers,nx,ny,nz_per_layer)
    grad=np.linalg.inv(np.concatenate([np.ones((len(t),4,1)),v[t]],axis=2))[:,1:,:]
    k=np.array([l["conductivity"] for l in layers])[mat];A=np.array(anisotropy,float)
    require(A.shape==(3,) and np.all(A>0),"Positive directional conductivity factors required")
    local=np.einsum("tki,k,tkj->tij",grad,A,grad)*(k*vol)[:,None,None]
    ii=np.repeat(t,4,axis=1).ravel();jj=np.tile(t,(1,4)).ravel()
    K=coo_matrix((local.ravel(),(ii,jj)),shape=(len(v),len(v))).tocsr()
    bottom=np.flatnonzero(v[:,2]==z[0]);top=np.flatnonzero(v[:,2]==z[-1]);fixed=np.r_[bottom,top];free=np.setdiff1d(np.arange(len(v)),fixed)
    return v,t,mat,vol,z,K,grad,k,fixed,free,bottom,top
@model("D15-F03","Anisotropic 3D Fourier FEM","Layer conductivities multiplied by global positive principal-axis factors; z Dirichlet, insulated other faces","SI",dict(**STACK,factors=[1.,1.,2.],cold=300.,hot=340.),dict(hot_face_input_w=53.3333333333,interface_temperature_k=326.6666666667),rtol=1e-7,atol=1e-8)
def anisotropic(width: '_EDAAny',depth: '_EDAAny',layers: '_EDAAny',nx: '_EDAAny',ny: '_EDAAny',nz_per_layer: '_EDAAny',factors: 'list[_EDAAny]',cold: 'float',hot: 'float') -> 'dict[str, _EDAAny]':
    positive(cold=cold,hot=hot)
    v,t,mat,vol,z,K,grad,k,fixed,free,bottom,top=matrices(width,depth,layers,nx,ny,nz_per_layer,factors)
    T=np.zeros(len(v));T[bottom]=cold;T[top]=hot
    if len(free):T[free]=spsolve(K[free][:,free],-K[free][:,fixed]@T[fixed])
    r=K@T;q=-k[:,None]*np.array(factors)*np.einsum("tki,ti->tk",grad,T[t]);interface=T[np.isclose(v[:,2],z[nz_per_layer],rtol=1e-10,atol=1e-15)].mean()
    require(abs(r[fixed].sum())<1e-7*max(1,abs(r[top].sum())),"Heat balance failure")
    return result({"hot_face_input_w":r[top].sum(),"interface_temperature_k":interface,"max_temperature_k":T.max(),"energy_balance_w":abs(r[fixed].sum())},geometry=geo(v,t,material_ids=mat),field={"name":"Temperature","unit":"K","nodal_values":T,"cell_heat_flux_w_m2":q})
@model("D15-F02","Transient 3D heat equation","P1 tetrahedra with lumped heat capacity and backward Euler, prescribed z-face temperatures; constant isotropic conductivity","SI",dict(**STACK,capacity=2e6,initial=300.,cold=300.,hot=300.,heat=0.,dt=.001,steps=10),dict(final_max_k=300.,final_min_k=300.),atol=1e-7)
def transient_heat(width: '_EDAAny',depth: '_EDAAny',layers: '_EDAAny',nx: '_EDAAny',ny: '_EDAAny',nz_per_layer: '_EDAAny',capacity: 'float',initial: 'float',cold: 'float',hot: 'float',heat: 'float',dt: 'float',steps: 'int') -> 'dict[str, _EDAAny]':
    positive(capacity=capacity,initial=initial,cold=cold,hot=hot,dt=dt);nonnegative(heat=heat);require(1<=steps<=500,"Time step limit")
    v,t,mat,vol,z,K,grad,k,fixed,free,bottom,top=matrices(width,depth,layers,nx,ny,nz_per_layer,[1.,1.,1.])
    M=np.zeros(len(v));load=np.zeros(len(v));np.add.at(M,t.ravel(),np.repeat(capacity*vol/4,4));np.add.at(load,t.ravel(),np.repeat(heat*vol/4,4))
    T=np.full(len(v),initial);T[bottom]=cold;T[top]=hot
    A=K+diags(M/dt);solve=factorized(A[free][:,free].tocsc()) if len(free) else None
    maxes=[T.max()];mins=[T.min()];bal=0.
    for _ in range(steps):
        old=T.copy()
        if len(free):T[free]=solve(load[free]+M[free]*old[free]/dt-A[free][:,fixed]@T[fixed])
        r=K@T+M*(T-old)/dt-load;balance=abs(float(r[fixed].sum()-np.dot(M,T-old)/dt+load.sum()))
        bal=max(bal,balance);maxes.append(T.max());mins.append(T.min())
    require(np.all(np.isfinite(T)) and bal<1e-6*max(1.,abs(load.sum()),np.dot(M,abs(T-initial))/dt),"Transient energy balance failure")
    return result({"final_max_k":T.max(),"final_min_k":T.min(),"max_balance_error_w":bal},{"time_s":np.arange(steps+1)*dt,"max_temperature_k":maxes,"min_temperature_k":mins},geometry=geo(v,t,material_ids=mat),field={"name":"Temperature","unit":"K","nodal_values":T})
@model("D15-F14","3D isotropic thermoelastic FEM","Small-strain P1 tetrahedra, uniform thermal strain; affine displacement prescribed on exterior; homogeneous elastic constants","SI",dict(width=.01,depth=.01,height=.01,n=2,young=1e11,poisson=.25,alpha=1e-5,delta_t=10.,boundary_strain=[0.,0.,0.]),dict(mean_stress_x_pa=-2e7,max_displacement_m=0.),rtol=1e-6,atol=1e-7)
def thermoelastic(width: 'float',depth: 'float',height: 'float',n: 'int',young: 'float',poisson: 'float',alpha: 'float',delta_t: 'float',boundary_strain: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    positive(width=width,depth=depth,height=height,young=young);require(-.99<poisson<.499 and 1<=n<=6 and len(boundary_strain)==3,"Elastic parameter bounds")
    v,t,mat,vol,h,z=mesh(width,depth,[{"name":"Solid","thickness":height,"conductivity":1.}],n,n,n)
    grad=np.linalg.inv(np.concatenate([np.ones((len(t),4,1)),v[t]],axis=2))[:,1:,:]
    mu=young/(2*(1+poisson));lam=young*poisson/((1+poisson)*(1-2*poisson));D=np.zeros((6,6));D[:3,:3]=lam;D[:3,:3]+=2*mu*np.eye(3);D[3:,3:]=mu*np.eye(3)
    B=np.zeros((len(t),6,12))
    for i in range(4):
        x,y,z=grad[:,:,i].T;s=3*i
        B[:,0,s]=x;B[:,1,s+1]=y;B[:,2,s+2]=z;B[:,3,s]=y;B[:,3,s+1]=x;B[:,4,s+1]=z;B[:,4,s+2]=y;B[:,5,s]=z;B[:,5,s+2]=x
    et=np.array([1,1,1,0,0,0])*alpha*delta_t
    local=np.einsum("tki,kl,tlj->tij",B,D,B)*vol[:,None,None];f=np.einsum("tki,k->ti",B,D@et)*vol[:,None]
    dofs=(3*t[:,:,None]+np.arange(3)).reshape(len(t),12);ii=np.repeat(dofs,12,axis=1).ravel();jj=np.tile(dofs,(1,12)).ravel()
    K=coo_matrix((local.ravel(),(ii,jj)),shape=(3*len(v),3*len(v))).tocsr();F=np.zeros(3*len(v));np.add.at(F,dofs.ravel(),f.ravel())
    bd=np.flatnonzero(np.any(np.isclose(v,0,rtol=0,atol=1e-12)|np.isclose(v,[width,depth,height],rtol=1e-10,atol=1e-12),axis=1));fixed=(3*bd[:,None]+np.arange(3)).ravel();free=np.setdiff1d(np.arange(3*len(v)),fixed)
    u=np.zeros(3*len(v));u[fixed]=(v[bd]*np.asarray(boundary_strain)).ravel()
    if len(free):u[free]=spsolve(K[free][:,free],F[free]-K[free][:,fixed]@u[fixed])
    eps=np.einsum("tki,ti->tk",B,u[dofs]);stress=(eps-et)@D.T;sx,sy,sz,txy,tyz,tzx=stress.T
    vm=np.sqrt(.5*((sx-sy)**2+(sy-sz)**2+(sz-sx)**2)+3*(txy*txy+tyz*tyz+tzx*tzx))
    disp=np.linalg.norm(u.reshape(-1,3),axis=1);res=K@u-F
    require(np.isfinite(u).all() and (not len(free) or np.max(abs(res[free]))<=1e-7*max(1,np.max(abs(F)))),"Mechanical solve residual failure")
    return result({"mean_stress_x_pa":np.average(sx,weights=vol),"max_displacement_m":disp.max(),"max_von_mises_pa":vm.max()},geometry=geo(v,t),field={"name":"Displacement magnitude","unit":"m","nodal_values":disp},cell_stress_pa=stress,displacement_m=u.reshape(-1,3))
@model("D15-F12","Thermal interface layer equivalent resistance","Uniform bulk and contact resistance in series","SI",dict(thickness=.001,k=2.,area=.01,contact_r_area=.0001),dict(resistance_k_w=.06))
def tim(thickness: 'float',k: 'float',area: 'float',contact_r_area: 'float') -> 'dict[str, _EDAAny]':
    positive(thickness=thickness,k=k,area=area);nonnegative(contact_r_area=contact_r_area);return result({"resistance_k_w":(thickness/k+contact_r_area)/area})
@model("D15-F20","Conservative field transfer","Exact overlap of one-dimensional source and destination finite-volume cells; transfer cell averages over matching domain","SI",dict(source_edges=[0.,1.,2.],source_values=[2.,4.],target_edges=[0.,.5,1.5,2.]),dict(integral=6.,conservation_error=0.))
def field_map(source_edges: 'list[_EDAAny]',source_values: 'list[_EDAAny]',target_edges: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(2<=len(source_edges)<=1000 and 2<=len(target_edges)<=1000 and len(source_values)==len(source_edges)-1,"Mesh shape")
    require(all(b>a for a,b in zip(source_edges,source_edges[1:])) and all(b>a for a,b in zip(target_edges,target_edges[1:])) and source_edges[0]==target_edges[0] and source_edges[-1]==target_edges[-1],"Matching monotone domains required")
    target=[]
    for a,b in zip(target_edges,target_edges[1:]):target.append(sum(max(0,min(b,d)-max(a,c))*u for c,d,u in zip(source_edges,source_edges[1:],source_values))/(b-a))
    integral=sum((b-a)*v for a,b,v in zip(target_edges,target_edges[1:],target));source=sum((b-a)*v for a,b,v in zip(source_edges,source_edges[1:],source_values))
    return result({"integral":integral,"conservation_error":abs(integral-source)},target_values=target)
@model("D15-F10","Fully-developed laminar microchannel","Newtonian circular equivalent microchannel; Hagen–Poiseuille pressure drop and constant-wall-temperature Nu=3.66","SI",dict(radius=5e-5,length=.01,viscosity=.001,flow=1e-9,conductivity=.6,density=1000.),dict(pressure_drop_pa=8*.001*.01*1e-9/(math.pi*(5e-5)**4)))
def microchannel(radius: 'float',length: 'float',viscosity: 'float',flow: 'float',conductivity: 'float',density: 'float') -> 'dict[str, _EDAAny]':
    positive(radius=radius,length=length,viscosity=viscosity,conductivity=conductivity,density=density);nonnegative(flow=flow)
    vel=flow/(math.pi*radius**2);re=density*vel*2*radius/viscosity;require(re<2000,"Outside laminar scope")
    return result({"pressure_drop_pa":8*viscosity*length*flow/(math.pi*radius**4),"reynolds":re,"heat_transfer_w_m2k":3.66*conductivity/(2*radius)})
@model("D15-F16","Maxwell viscoelastic relaxation","One-dimensional linear Maxwell element, step strain","SI",dict(young=1e9,viscosity=1e9,strain=.01,time=1.),dict(stress_pa=1e7/math.e))
def visco(young: 'float',viscosity: 'float',strain: 'float',time: 'float') -> 'dict[str, _EDAAny]':
    positive(young=young,viscosity=viscosity);nonnegative(time=time);return result({"stress_pa":young*strain*math.exp(-young*time/viscosity)})
@model("D15-F17","Norton power-law creep","Uniaxial steady-state rate, constant stress and temperature, calibrated coefficient","SI",dict(a=1e-20,stress=1e6,n=2.,time=100.),dict(creep_strain=1e-6),atol=1e-12)
def creep(a: 'float',stress: 'float',n: 'float',time: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(a=a,stress=stress,time=time);positive(n=n);rate=a*stress**n;return result({"creep_rate_s":rate,"creep_strain":rate*time})
@model("D14-F02","1D periodic Maxwell Yee FDTD","Homogeneous lossless normalized TEM field, staggered-grid E/H, periodic boundaries and CFL <=1","normalized SI",dict(cells=64,courant=1.,steps=8,mode=1),dict(phase_shift_cells=8,relative_error=0.),atol=1e-8)
def fdtd(cells: 'int',courant: 'float',steps: 'int',mode: 'int') -> 'dict[str, _EDAAny]':
    require(8<=cells<=2048 and 0<courant<=1 and 1<=steps<=5000 and 1<=mode<cells//2,"CFL/grid/mode bounds")
    # initialize right-traveling discrete eigenmode with numerical angular frequency
    k=2*np.pi*mode/cells;omega=2*math.asin(courant*math.sin(k/2));x=np.arange(cells);E=np.sin(k*x)
    # H(x+dx/2,t-dt/2) for right-traveling wave and update signs below.
    H=np.sin(k*(x+.5)+omega/2)
    for _ in range(steps):
        H-=courant*(np.roll(E,-1)-E)
        E-=courant*(H-np.roll(H,1))
    exact=np.sin(k*x-omega*steps);err=np.linalg.norm(E-exact)/np.linalg.norm(exact)
    return result({"relative_error":err,"phase_shift_cells":omega*steps/k},{"cell":x,"electric":E,"discrete_reference":exact})
@model("D14-F09","Periodic Floquet boundary","Complex Bloch phase evaluated for provided wavevector and translation","SI",dict(k=[math.pi,0.,0.],translation=[1.,0.,0.]),dict(real=-1.,imag=0.),atol=1e-10)
def floquet(k: 'list[_EDAAny]',translation: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(len(k)==len(translation)==3,"3-vector required");phase=float(np.dot(k,translation));return result({"real":math.cos(phase),"imag":math.sin(phase)})
@model("D14-F14","Good-conductor surface impedance","Classical high-frequency semi-infinite good conductor approximation","SI",dict(frequency=1e9,mu=4e-7*math.pi,conductivity=5.8e7),dict(resistance_ohm=math.sqrt(math.pi*1e9*4e-7*math.pi/5.8e7)))
def impedance(frequency: 'float',mu: '_EDAAny',conductivity: 'float') -> 'dict[str, _EDAAny]':
    positive(frequency=frequency,mu=mu,conductivity=conductivity);r=math.sqrt(math.pi*frequency*mu/conductivity);return result({"resistance_ohm":r,"reactance_ohm":r})
@model("D14-F19","Two-mode lossless photonic coupling","Directional two identical waveguides, constant coupling, single input mode","SI",dict(kappa=math.pi/2,length=1.),dict(coupled_power=1.,through_power=0.),atol=1e-10)
def coupled_mode(kappa: '_EDAAny',length: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(kappa=kappa,length=length);q=math.sin(kappa*length)**2;return result({"coupled_power":q,"through_power":1-q})
