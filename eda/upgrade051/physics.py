"""Scale-conditioned electrostatic and electromagnetic/constitutive solvers."""
from typing import Any as _EDAAny
import math
import numpy as np
from ..geometry import mesh,geo
from ..spec import require,positive,result

def density_field(density: '_EDAAny') -> 'dict[str, _EDAAny]':
    X=np.asarray(density,float);require(X.ndim==2 and 2<=min(X.shape)<=max(X.shape)<=128 and X.min()>=0,'Density grid')
    q=X.astype(np.longdouble)-np.longdouble(X.flat[0]);q-=q.mean();scale=max(np.max(abs(q)),np.longdouble(1e-300));z=np.array(q/scale,float)
    ny,nx=z.shape;ky=2*np.pi*np.fft.fftfreq(ny);kx=2*np.pi*np.fft.rfftfreq(nx);k2=ky[:,None]**2+kx[None,:]**2;Q=np.fft.rfft2(z);Q[0,0]=0
    Phi=np.zeros_like(Q);np.divide(Q,k2,out=Phi,where=k2>0)
    dx=kx.copy();dy=ky.copy()
    if nx%2==0:dx[-1]=0.
    if ny%2==0:dy[ny//2]=0.
    def inv(v: '_EDAAny') -> '_EDAAny':return np.fft.irfft2(v,s=z.shape,axes=(0,1))
    phi0=inv(Phi);fx0=inv(-1j*dx[None,:]*Phi);fy0=inv(-1j*dy[:,None]*Phi)
    phi,fx,fy=[np.asarray(v.astype(np.longdouble)*scale,float) for v in (phi0,fx0,fy0)]
    residual=np.max(abs(inv(k2*Phi-Q)));energy0=np.sum(z.astype(np.longdouble)*phi0.astype(np.longdouble))/2
    energy=float(energy0*scale**2)
    return result(dict(max_force=np.max(np.hypot(fx,fy)),mean_potential=float(phi.astype(np.longdouble).mean()),electrostatic_energy=energy,normalized_poisson_residual=float(residual)),potential=phi,force_x=fx,force_y=fy,zero_mean_charge=np.asarray(q,float))

def _nnls_active(A: '_EDAAny',b: '_EDAAny') -> 'tuple[_EDAAny, ...] | None':
    m=A.shape[1];x=np.zeros(m);active=np.zeros(m,bool);tol=1e-12*max(1.,np.linalg.norm(A,ord='fro')*np.linalg.norm(b));count=0
    while count<50*m+20:
        grad=A.T@(b-A@x);w=np.where(active,-np.inf,grad)
        if np.max(w)<=tol:return x,count
        active[int(np.argmax(w))]=True
        while count<50*m+20:
            count+=1;z=np.zeros(m);z[active]=np.linalg.lstsq(A[:,active],b,rcond=None)[0]
            if np.all(z[active]>tol*1e-3):x=z;break
            bad=active&(z<=tol*1e-3)
            ratios=np.divide(x[bad],x[bad]-z[bad],out=np.zeros_like(x[bad]),where=(x[bad]-z[bad])>0)
            alpha=min(1.,float(ratios.min()));x+=alpha*(z-x);remove=active&(x<=tol*1e-3);x[remove]=0;active[remove]=False
            if not active.any():break
    require(False,'Active-set NNLS convergence budget')

def passive_fit(frequencies: '_EDAAny',real: '_EDAAny',imag: '_EDAAny',poles: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(2<=len(frequencies)==len(real)==len(imag)<=2000 and 1<=len(poles)<=50 and min(frequencies)>=0 and min(poles)>0,'Spectral input')
    w=np.asarray(frequencies,dtype=np.longdouble);p=np.asarray(poles,dtype=np.longdouble);H=1/(1+1j*w[:,None]/p)
    A=np.c_[np.ones(len(w),dtype=np.longdouble),H];col=np.max(abs(A),axis=0);require(np.min(col)>0,'Unobservable pole basis');B=np.asarray(A/col,complex)
    y=np.asarray(real)+1j*np.asarray(imag);scale=max(float(np.max(abs(y))),np.finfo(float).tiny);ys=y/scale
    x,it=_nnls_active(np.r_[B.real,B.imag],np.r_[ys.real,ys.imag])
    coef=np.asarray(x.astype(np.longdouble)*np.r_[np.longdouble(1),p]*np.longdouble(scale)/col,float);fit=B@x*scale
    e=(fit-y)/scale;grad=np.real(B.conj().T@e);active=x>1e-9
    kkt=max(0.,float(-grad.min()),float(np.max(abs(grad[active]),initial=0.)))
    require(kkt<1e-7*max(1,len(w)),'NNLS KKT check')
    dc=np.longdouble(coef[0])+np.sum(coef[1:].astype(np.longdouble)/p)
    return result(dict(rmse=float(np.sqrt(np.mean(abs(e)**2))*scale),min_real=fit.real.min(),passive_construction=True),coefficients=coef,fitted_real=fit.real,fitted_imag=fit.imag,positive_real_certificate=dict(series_resistance=coef[0],stable_poles=[-float(v) for v in p],nonnegative_residues=coef[1:],dc_impedance=float(dc),normalized_kkt_residual=kkt,active_set_iterations=it))

def orthotropic(size: '_EDAAny',young: '_EDAAny',shear: '_EDAAny',poisson: '_EDAAny',alpha: '_EDAAny',delta_t: '_EDAAny',strain: '_EDAAny',angle: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(size=size);require(len(young)==len(shear)==len(poisson)==len(alpha)==len(strain)==3 and min(young+shear)>0,'Material arrays')
    E=np.asarray(young,float);f=np.sqrt(E);S=np.eye(3)
    for (i,j),nu in zip(((0,1),(1,2),(0,2)),poisson):S[i,j]=S[j,i]=-nu*f[j]/f[i]
    np.linalg.cholesky(S);D0=(f[:,None]*np.linalg.solve(S,np.eye(3)))*f[None,:];D=np.zeros((6,6));D[:3,:3]=D0;D[3:,3:]=np.diag(shear)
    # Engineering Voigt order: xx,yy,zz,xy,yz,zx. Rotation about global z.
    th=math.radians(angle%360.);cs=math.cos(th);sn=math.sin(th);R=np.array([[cs,-sn,0.],[sn,cs,0.],[0.,0.,1.]])
    def strain_tensor(v: '_EDAAny') -> '_EDAAny':
        x,y,z,xy,yz,zx=v;return np.array([[x,xy/2,zx/2],[xy/2,y,yz/2],[zx/2,yz/2,z]])
    def strain_vector(A: '_EDAAny') -> '_EDAAny':return np.array([A[0,0],A[1,1],A[2,2],2*A[0,1],2*A[1,2],2*A[2,0]])
    def stress_tensor(v: '_EDAAny') -> '_EDAAny':
        x,y,z,xy,yz,zx=v;return np.array([[x,xy,zx],[xy,y,yz],[zx,yz,z]])
    def stress_vector(A: '_EDAAny') -> '_EDAAny':return np.array([A[0,0],A[1,1],A[2,2],A[0,1],A[1,2],A[2,0]])
    tangent=np.column_stack([stress_vector(R@stress_tensor(D@strain_vector(R.T@strain_tensor(v)@R))@R.T) for v in np.eye(6)])
    eps=np.asarray(strain,dtype=np.longdouble)-np.asarray(alpha,dtype=np.longdouble)*np.longdouble(delta_t);local=np.asarray(D0.astype(np.longdouble)@eps,float);stress=R@np.diag(local)@R.T;energy=float(np.dot(eps,local.astype(np.longdouble))/2)
    v,t,*_=mesh(1.,1.,[dict(name='Orthotropic',thickness=1.,conductivity=1.)],3,3,3);v*=size;U=v@(R@np.diag(strain)@R.T);mag=np.linalg.norm(U,axis=1)
    return result(dict(stress_x_pa=stress[0,0],stress_y_pa=stress[1,1],stress_z_pa=stress[2,2],strain_energy_density_j_m3=energy),geometry=geo(v,t),field=dict(name='Affine displacement magnitude',unit='m',nodal_values=mag),stress_tensor=stress,material_stiffness_voigt=D,global_stiffness_voigt=tangent,principal_stresses_pa=sorted(local.tolist()),displacement_m=U)

def differential(width: '_EDAAny',height: '_EDAAny',gap: '_EDAAny',er: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(width=width,height=height,gap=gap);require(er>=1 and .1<=width/height<=10 and .1<=gap/height<=10,'Approximation range')
    u=width/height;g=gap/height;A=1+12/u;s=math.sqrt(A);ee=(er+1)/2+(er-1)/(2*s);deedu=3*(er-1)/(u*u*A**1.5);deede=.5*(1+1/s)
    if u<=1:
        t=8/u+.25*u;Z=60/math.sqrt(ee)*math.log(t);dZdu=60/math.sqrt(ee)*(-8/(u*u)+.25)/t-Z*deedu/(2*ee)
    else:
        t=u+1.393+.667*math.log(u+1.444);Z=120*math.pi/(math.sqrt(ee)*t);dZdu=-Z*(deedu/(2*ee)+(1+.667/(u+1.444))/t)
    x=math.exp(-.96*g);factor=2*(1-.48*x);df=2*.48*.96*x;Zd=Z*factor
    def safe(value: '_EDAAny',den: '_EDAAny') -> 'float | None':
        y=np.longdouble(value)/np.longdouble(den)
        return float(y) if abs(y)<=np.finfo(float).max else None
    deriv=dict(width_ohm_m=safe(factor*dZdu,height),gap_ohm_m=safe(Z*df,height),height_ohm_m=safe(-u*factor*dZdu-g*Z*df,height),permittivity_ohm=-factor*Z*deede/(2*ee))
    return result(dict(positive_impedance=Zd>0,differential_ohm=Zd,single_ended_ohm=Z,odd_mode_ohm=Zd/2,effective_permittivity=ee,quasistatic_velocity_m_s=299792458/math.sqrt(ee)),sensitivity=deriv,derivative_convention='Left branch at width/height = 1')
