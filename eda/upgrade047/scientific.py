"""Conservative and scale-conditioned scientific models; explicitly bounded domains."""
from typing import Any as _EDAAny
import math,itertools
from fractions import Fraction as F
import numpy as np
from scipy.linalg import solve_banded
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import factorized,spsolve
from ..spec import result,require,positive,nonnegative
from ..geometry import mesh,geo

def periodic_ac(g0: '_EDAAny',g1: '_EDAAny',c: '_EDAAny',frequency: '_EDAAny',modulation: '_EDAAny',harmonics: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(g0=g0,c=c,modulation=modulation);nonnegative(frequency=frequency);require(abs(g1)<g0 and 1<=harmonics<=20,'Stable conductance scope')
    k=np.arange(-harmonics,harmonics+1);omega=np.longdouble(frequency)+k.astype(np.longdouble)*np.longdouble(modulation)
    z=np.longdouble(c)*omega;s=max(np.longdouble(g0),np.max(abs(z)));diag=np.asarray(np.longdouble(g0)/s+1j*(z/s),complex)
    off=float(np.longdouble(g1)/s/2);ab=np.zeros((3,len(k)),complex);ab[1]=diag;ab[0,1:]=off;ab[2,:-1]=off
    rhs=np.zeros(len(k),complex);rhs[harmonics]=1.;scaled=solve_banded((1,1),ab,rhs);x=np.asarray(scaled.astype(np.clongdouble)/s,complex)
    residual=diag*scaled-rhs;residual[1:]+=off*scaled[:-1];residual[:-1]+=off*scaled[1:]
    return result(dict(center_gain=abs(x[harmonics]),residual=np.linalg.norm(residual)),sideband=k,amplitude=abs(x),real=x.real,imag=x.imag)

def density_field(density: '_EDAAny') -> 'dict[str, _EDAAny]':
    raw=np.asarray(density,float);require(raw.ndim==2 and 2<=min(raw.shape)<=max(raw.shape)<=128 and raw.min()>=0,'Density grid')
    # Subtract a reference in wide arithmetic before centering to avoid overflow
    # and preserve close representable values at very large common offsets.
    q=raw.astype(np.longdouble)-np.longdouble(raw.flat[0]);q-=q.mean();s=max(np.max(abs(q)),np.longdouble(1e-300));z=np.asarray(q/s,float)
    ky=2*math.pi*np.fft.fftfreq(z.shape[0]);kx=2*math.pi*np.fft.rfftfreq(z.shape[1]);k2=ky[:,None]**2+kx[None,:]**2
    v=np.fft.rfft2(z);p=np.zeros_like(v);np.divide(v,k2,out=p,where=k2>0)
    # At even Nyquist columns the real derivative must vanish on that axis.
    dx=kx.copy();dy=ky.copy()
    if z.shape[1]%2==0:dx[-1]=0.
    if z.shape[0]%2==0:dy[len(dy)//2]=0.
    def back(x: '_EDAAny') -> '_EDAAny':return np.asarray(np.fft.irfft2(x,s=z.shape,axes=(0,1)).astype(np.longdouble)*s,float)
    phi=back(p);fx=back(-1j*dx[None,:]*p);fy=back(-1j*dy[:,None]*p)
    return result(dict(max_force=np.max(np.hypot(fx,fy)),mean_potential=float(phi.astype(np.longdouble).mean())),potential=phi,force_x=fx,force_y=fy)

def dvfs(c: '_EDAAny',v: '_EDAAny',cycles: '_EDAAny',f: '_EDAAny',leak: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(c=c,v=v,cycles=cycles,leak=leak);positive(f=f)
    dyn=F(c)*F(v)**2*F(cycles);leakage=F(leak)*F(cycles)/F(f)
    return result(dict(energy_j=float(dyn+leakage),latency_s=float(F(cycles)/F(f))),dynamic_j=float(dyn),leakage_j=float(leakage))

def tdr(z0: '_EDAAny',load: '_EDAAny',length: '_EDAAny',velocity: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(z0=z0,velocity=velocity);nonnegative(load=load,length=length)
    a,b=F(load),F(z0);return result(dict(reflection=float((a-b)/(a+b)),return_time_s=float(2*F(length)/F(velocity))))

def contact(h: '_EDAAny',area: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(h=h,area=area);return result(dict(resistance_k_w=float(1/(F(h)*F(area)))))

def capability(mean: '_EDAAny',sigma: '_EDAAny',lower: '_EDAAny',upper: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(sigma=sigma);require(lower<upper,'Reversed specs')
    u,l,m,s=map(F,(upper,lower,mean,sigma))
    return result(dict(cp=float((u-l)/(6*s)),cpk=float(min(u-m,m-l)/(3*s))))

def passive_fit(frequencies: '_EDAAny',real: '_EDAAny',imag: '_EDAAny',poles: '_EDAAny') -> 'dict[str, _EDAAny]':
    from scipy.optimize import nnls
    require(2<=len(frequencies)==len(real)==len(imag)<=2000 and 1<=len(poles)<=50 and min(frequencies)>=0 and min(poles)>0,'Spectral input')
    # Separate normalized unit basis from its pole-dependent physical residue.
    # Using p/(p+jw) avoids enormous raw columns and squaring underflow.
    f=np.asarray(frequencies,dtype=np.longdouble);p=np.asarray(poles,dtype=np.longdouble);z=f[:,None]/p
    H=np.asarray(1/(1+1j*z),complex);A=np.c_[np.ones(len(f)),H];y=np.asarray(real)+1j*np.asarray(imag)
    scale=max(float(np.max(abs(y))),np.finfo(float).tiny);co=np.max(abs(A),axis=0);B=A/co
    coeff,_=nnls(np.r_[B.real,B.imag],np.r_[y.real,y.imag]/scale,maxiter=100*len(co))
    weighted=coeff/co;fitted=A@weighted*scale
    physical=np.asarray(weighted.astype(np.longdouble)*np.r_[np.longdouble(1),p]*np.longdouble(scale),float)
    err=float(np.sqrt(np.mean(abs((fitted-y)/scale)**2))*scale)
    return result(dict(rmse=err,min_real=fitted.real.min(),passive_construction=True),coefficients=physical,fitted_real=fitted.real,fitted_imag=fitted.imag)

def thermoelastic(width: '_EDAAny',depth: '_EDAAny',height: '_EDAAny',n: '_EDAAny',young: '_EDAAny',poisson: '_EDAAny',alpha: '_EDAAny',delta_t: '_EDAAny',boundary_strain: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(width=width,depth=depth,height=height,young=young);require(-.99<poisson<.499 and 1<=n<=6 and len(boundary_strain)==3,'Elastic parameter bounds')
    # Uniform thermal strain + homogeneous affine Dirichlet data admit an exact
    # affine P1 finite element patch. Use normalized topology then map coordinates.
    v,t,_,_,_,_=mesh(1.,1.,[dict(name='Solid',thickness=1.,conductivity=1.)],n,n,n);v*=np.array([width,depth,height])
    E=np.longdouble(young);nu=np.longdouble(poisson);mu=E/(2*(1+nu));lam=E*nu/((1+nu)*(1-2*nu))
    strain=np.asarray(boundary_strain,dtype=np.longdouble)-np.longdouble(alpha)*np.longdouble(delta_t)
    # Stable deviatoric von Mises computation avoids cancellation of hydrostatic stresses.
    sig=2*mu*strain+lam*strain.sum();vm=np.sqrt(((sig[0]-sig[1])**2+(sig[1]-sig[2])**2+(sig[2]-sig[0])**2)/2)
    u=v*np.asarray(boundary_strain);mag=np.hypot(np.hypot(u[:,0],u[:,1]),u[:,2]);stress=np.tile(np.r_[np.asarray(sig,float),0.,0.,0.],(len(t),1))
    return result(dict(mean_stress_x_pa=float(sig[0]),max_displacement_m=mag.max(),max_von_mises_pa=float(vm)),geometry=geo(v,t),field=dict(name='Displacement magnitude',unit='m',nodal_values=mag),cell_stress_pa=stress,displacement_m=u)

def transient_heat(width: '_EDAAny',depth: '_EDAAny',layers: '_EDAAny',nx: '_EDAAny',ny: '_EDAAny',nz_per_layer: '_EDAAny',capacity: '_EDAAny',initial: '_EDAAny',cold: '_EDAAny',hot: '_EDAAny',heat: '_EDAAny',dt: '_EDAAny',steps: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(capacity=capacity,initial=initial,cold=cold,hot=hot,dt=dt);nonnegative(heat=heat);require(1<=steps<=500,'Time step limit')
    from ..multiphysics_advanced import matrices
    v,t,mat,vol,z,K,grad,k,fixed,free,bottom,top=matrices(width,depth,layers,nx,ny,nz_per_layer,[1.,1.,1.])
    M=np.bincount(t.ravel(),weights=np.repeat(capacity*vol/4,4),minlength=len(v));load=np.bincount(t.ravel(),weights=np.repeat(heat*vol/4,4),minlength=len(v))
    # Solve increments relative to initial temperature, avoiding a false
    # residual from a large common absolute temperature offset.
    theta=np.zeros(len(v));theta[bottom]=cold-initial;theta[top]=hot-initial
    d=M/dt;A=K+diags(d);solver=factorized(A[free][:,free].tocsc()) if len(free) else None
    forcing=load[free]-K[free][:,fixed]@theta[fixed]
    maxes=[float(initial+theta.max())];mins=[float(initial+theta.min())];balances=[];delta=[];boundary=[]
    for _ in range(steps):
        old=theta.copy()
        if len(free):theta[free]=solver(forcing+d[free]*old[free])
        r=K@theta+d*(theta-old)-load;rate=float(np.dot(d,theta-old));flux=float(r[fixed].sum())
        balances.append(abs(flux-rate+load.sum()));delta.append(rate);boundary.append(flux)
        maxes.append(float(initial+theta.max()));mins.append(float(initial+theta.min()))
    require(max(balances)<1e-6*max(1.,abs(load.sum()),max(map(abs,delta))),'Transient heat balance')
    return result(dict(final_max_k=maxes[-1],final_min_k=mins[-1],max_balance_error_w=max(balances)),dict(time_s=np.arange(steps+1)*dt,max_temperature_k=maxes,min_temperature_k=mins,energy_rate_w=delta,boundary_heat_w=boundary),geometry=geo(v,t,material_ids=mat),field=dict(name='Temperature',unit='K',nodal_values=initial+theta),temperature_increment_k=theta)

def navier(n: '_EDAAny',viscosity: '_EDAAny',dt: '_EDAAny',steps: '_EDAAny',size: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(viscosity=viscosity,dt=dt,size=size);require(8<=n<=32 and 1<=steps<=1000 and dt*n<=.5 and dt*viscosity*n*n<=.5,'Explicit integration bounds')
    x=np.arange(n)*2*math.pi/n;X,Y=np.meshgrid(x,x,indexing='ij');A=np.fft.fft2(np.sin(X)*np.cos(Y));B=np.fft.fft2(-np.cos(X)*np.sin(Y))
    k=np.fft.fftfreq(n)*n;kx=k[:,None];ky=k[None,:];k2=kx*kx+ky*ky;safe=np.where(k2==0,1,k2);mask=(abs(kx)<=n/3)&(abs(ky)<=n/3)
    E=np.exp(-viscosity*k2*dt);H=np.sqrt(E)
    def adv(U: '_EDAAny',V: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        u=np.fft.ifft2(U).real;v=np.fft.ifft2(V).real
        ux=np.fft.ifft2(1j*kx*U).real;uy=np.fft.ifft2(1j*ky*U).real;vx=np.fft.ifft2(1j*kx*V).real;vy=np.fft.ifft2(1j*ky*V).real
        F=-np.fft.fft2(u*ux+v*uy)*mask;G=-np.fft.fft2(u*vx+v*vy)*mask;P=(kx*F+ky*G)/safe
        return F-kx*P,G-ky*P
    for _ in range(steps):
        F,G=adv(A,B);U=H*(A+dt*F/2);V=H*(B+dt*G/2);F,G=adv(U,V);A=E*A+dt*H*F;B=E*B+dt*H*G
    u=np.fft.ifft2(A).real;v=np.fft.ifft2(B).real;exact=np.sin(X)*np.cos(Y)*math.exp(-2*viscosity*dt*steps);err=np.linalg.norm(u-exact)/np.linalg.norm(exact)
    div=np.fft.ifft2(1j*(kx*A+ky*B)).real;nn=min(n,20);g,t,*_=mesh(size,size,[dict(name='Flow slice',thickness=size*.25,conductivity=1.)],nn,nn,2);i=np.rint(g[:,0]/size*n).astype(int)%n;j=np.rint(g[:,1]/size*n).astype(int)%n
    return result(dict(relative_error=err,max_divergence=np.max(abs(div)),kinetic_energy=np.mean((u*u+v*v)/2),time=dt*steps),geometry=geo(g,t),field=dict(name='Velocity magnitude (z-invariant)',unit='normalized',nodal_values=np.hypot(u[i,j],v[i,j])),velocity_x=u,velocity_y=v)

def maxwell(size: '_EDAAny',n: '_EDAAny',wavenumber: '_EDAAny',loss: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(size=size,wavenumber=wavenumber,loss=loss);require(2<=n<=6,'3D edge FEM mesh')
    # Assemble the covariant edge basis on a unit cube. Physical scaling
    # cancels into dimensionless k*L, avoiding inverse tiny physical Jacobians.
    v,t,_,vol,_,_=mesh(1.,1.,[dict(name='EM',thickness=1.,conductivity=1.)],n,n,n)
    ij=np.array(list(itertools.combinations(range(4),2)));a,b=ij.T
    oriented=t[:,ij];sgn=np.where(oriented[:,:,0]<oriented[:,:,1],1.,-1.);edges,dofs=np.unique(np.sort(oriented,axis=2).reshape(-1,2),axis=0,return_inverse=True);dofs=dofs.reshape(len(t),6);N=len(edges)
    G=np.linalg.inv(np.concatenate([np.ones((len(t),4,1)),v[t]],axis=2))[:,1:,:].transpose(0,2,1)
    curl=2*np.cross(G[:,a],G[:,b])*sgn[:,:,None]
    Kloc=vol[:,None,None]*np.einsum('tij,tkj->tik',curl,curl)
    # Nedelec basis N_ij=lambda_i grad(lambda_j)-lambda_j grad(lambda_i).
    # Exact simplex barycentric moments: E[lambda_i lambda_j]=(1+delta)/20.
    B=np.zeros((len(t),4,6,3))
    for j,(i,k) in enumerate(ij):
        B[:,i,j]=G[:,k]*sgn[:,j,None];B[:,k,j]=-G[:,i]*sgn[:,j,None]
    S=B.sum(axis=1);Mloc=vol[:,None,None]/20*(np.einsum('tqia,tqja->tij',B,B)+np.einsum('tia,tja->tij',S,S))
    rows=np.repeat(dofs,6,axis=1).ravel();cols=np.tile(dofs,(1,6)).ravel()
    K=coo_matrix((Kloc.ravel(),(rows,cols)),shape=(N,N)).tocsr();M=coo_matrix((Mloc.ravel(),(rows,cols)),shape=(N,N)).tocsr()
    z=(wavenumber*size)**2*(1+1j*loss);A=K-z*M
    va,vb=v[edges[:,0]],v[edges[:,1]];mid=(va+vb)/2;E=np.c_[-mid[:,1],mid[:,0],np.zeros(N)]
    e=np.einsum('ij,ij->i',E,vb-va)
    boundary=np.any(((va==0)&(vb==0))|((va==1)&(vb==1)),axis=1);fixed=np.flatnonzero(boundary);free=np.flatnonzero(~boundary)
    rhs=-z*(M@e);u=e.astype(complex)
    if len(free):u[free]=spsolve(A[free][:,free],rhs[free]-A[free][:,fixed]@u[fixed])
    err=np.linalg.norm(u-e)/np.linalg.norm(e);require(err<1e-6,'Manufactured edge FEM verification')
    nodal=np.zeros((len(v),3),complex);count=np.bincount(t.ravel(),minlength=len(v))
    local=np.einsum('tqia,ti->tqa',B,u[dofs])
    np.add.at(nodal,t.ravel(),local.reshape(-1,3));nodal/=count[:,None]
    mag=np.linalg.norm(nodal,axis=1)
    return result(dict(relative_error=err,edge_dofs=N,free_dofs=len(free),residual=np.linalg.norm((A@u-rhs)[free]),max_field=mag.max()),geometry=geo(v*size,t),field=dict(name='Electric field magnitude (nodal projection)',unit='normalized',nodal_values=mag),edge_nodes=edges,edge_dofs_real=u.real,edge_dofs_imag=u.imag)
