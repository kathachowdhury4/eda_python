"""Bounded conservative semiconductor and fabrication transport kernels (SI)."""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.sparse import diags, coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.special import expit
from scipy.integrate import quad
from .spec import alternate_model as model,result,require,positive,nonnegative
Q=1.602176634e-19
KB=1.380649e-23

@model('D01-F02','Continuity equation, uniform cell','Exact uniform excess electron-hole pair balance with constant generation and first-order recombination; no spatial current','SI',dict(initial=1e20,generation=2e26,lifetime=1e-6,time=1e-6),dict(excess_m3=2e20-1e20/math.e),atol=0.)
def continuity(initial: 'float',generation: 'float',lifetime: 'float',time: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(initial=initial,generation=generation,time=time);positive(lifetime=lifetime)
    equilibrium=generation*lifetime
    excess=initial+(equilibrium-initial)*(-math.expm1(-time/lifetime))
    return result(dict(excess_m3=excess,recombination_m3_s=excess/lifetime,net_generation_m3_s=generation-excess/lifetime))

def bernoulli(x: '_EDAAny') -> '_EDAAny':
    x=np.asarray(x,float);out=np.empty_like(x);small=abs(x)<1e-5
    out[small]=1-x[small]/2+x[small]**2/12
    out[~small]=x[~small]/np.expm1(x[~small]);return out

@model('D01-F03','Scharfetter-Gummel steady electron transport','1D conservative electron particle flux J=-D dn/dx+mu*n*dphi/dx, prescribed potential and Dirichlet density; no self-consistent Poisson or holes','SI',dict(length=1e-6,potential=[0.,0.,0.,0.,0.],left=2e20,right=1e20,mobility=.1,temperature=300.),dict(flux_m2_s=.1*KB*300/Q*1e26),rtol=1e-8,atol=0.)
def drift(length: 'float',potential: 'list[_EDAAny]',left: 'float',right: 'float',mobility: 'float',temperature: 'float') -> 'dict[str, _EDAAny]':
    positive(length=length,mobility=mobility,temperature=temperature);nonnegative(left=left,right=right)
    require(3<=len(potential)<=1001,'Potential grid limit');p=np.asarray(potential,float);require(p.ndim==1,'1D potential required')
    vt=KB*temperature/Q;d=np.diff(p)/vt;require(np.max(abs(d))<=100,'Cell potential jump exceeds bounded range')
    dx=length/(len(p)-1);D=mobility*vt; a=bernoulli(-d);b=bernoulli(d)
    # equal face flux: -a[i-1]*n[i-1]+(b[i-1]+a[i])*n[i]-b[i]*n[i+1]=0
    rhs=np.zeros(len(p)-2);rhs[0]+=a[0]*left;rhs[-1]+=b[-1]*right
    n=np.r_[left,spsolve(diags([-a[1:-1],b[:-1]+a[1:],-b[1:-1]],[-1,0,1],format='csc'),rhs),right] if len(p)>3 else np.r_[left,rhs/(b[:-1]+a[1:]),right]
    require(np.min(n)>=-1e-12*max(left,right,1.),'Negative carrier density');flux=D/dx*(a*n[:-1]-b*n[1:]);scale=D/dx*max(float(max(n)),1.)
    require(np.ptp(flux)<1e-8*scale,'Flux conservation failure')
    return result(dict(flux_m2_s=float(flux.mean()),flux_spread_m2_s=float(np.ptp(flux)),electron_current_a_m2=-Q*float(flux.mean())),series=dict(x_m=np.linspace(0,length,len(p)),density_m3=n,face_flux_m2_s=flux))

@model('D01-F18','Fermi-Dirac carrier statistics','Normalized complete Fermi-Dirac integral F_1/2(eta) by quadrature for parabolic band','dimensionless',dict(eta=0.),dict(f_half=.765147024625408),rtol=1e-8)
def fermi(eta: 'float') -> 'dict[str, _EDAAny]':
    require(-100<=eta<=100,'Reduced Fermi energy range');v,err=quad(lambda x:math.sqrt(x)*expit(eta-x),0,max(80.,eta+80),epsabs=1e-14,epsrel=1e-10)
    return result(dict(f_half=2/math.sqrt(math.pi)*v,quadrature_error=2/math.sqrt(math.pi)*err))

@model('D01-F15','Local impact ionization','Chynoweth exponential coefficient and local generation from supplied electron/hole current magnitudes; no avalanche feedback','SI',dict(field=1e7,a_n=1e6,b_n=1e7,a_p=2e6,b_p=2e7,j_n=1.,j_p=0.),dict(alpha_n_m_inv=1e6/math.e,generation_m3_s=1e6/math.e/Q),atol=0.)
def ionization(field: 'float',a_n: 'float',b_n: 'float',a_p: 'float',b_p: 'float',j_n: 'float',j_p: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(field=field,a_n=a_n,a_p=a_p,j_n=j_n,j_p=j_p);positive(b_n=b_n,b_p=b_p)
    an=a_n*math.exp(-b_n/field) if field else 0.;ap=a_p*math.exp(-b_p/field) if field else 0.
    return result(dict(alpha_n_m_inv=an,alpha_p_m_inv=ap,generation_m3_s=(an*j_n+ap*j_p)/Q))

@model('D02-F02','Conservative concentration-dependent diffusion','1D finite volume no-flux boundaries, D=D0*(1+beta*C/Cref), explicit positivity-limited update; uniform mesh','SI',dict(initial=[0.,1.,0.],length=3.,d0=1.,beta=0.,cref=1.,dt=.1,steps=1),dict(center=.8,total_inventory=1.))
def diffusion(initial: 'list[_EDAAny]',length: 'float',d0: 'float',beta: 'float',cref: 'float',dt: 'float',steps: 'int') -> 'dict[str, _EDAAny]':
    positive(length=length,d0=d0,cref=cref,dt=dt);nonnegative(beta=beta);require(3<=len(initial)<=1001 and 1<=steps<=5000 and len(initial)*steps<=2_000_000,'Diffusion budget');c=np.asarray(initial,float);require(c.ndim==1 and min(c)>=0,'Nonnegative scalar concentrations required')
    dx=length/len(c);require(dt*d0*(1+beta*max(c)/cref)/dx**2<=.5,'Explicit diffusion CFL violation');total=c.sum()*dx
    for _ in range(steps):
        D=d0*(1+beta*(c[:-1]+c[1:])/(2*cref));flux=np.r_[0.,-D*np.diff(c)/dx,0.];c=c-dt/dx*np.diff(flux)
    require(min(c)>=-1e-12*max(1.,max(initial)) and math.isclose(c.sum()*dx,total,rel_tol=1e-10,abs_tol=1e-12),'Diffusion conservation/positivity failure')
    return result(dict(center=c[len(c)//2],total_inventory=c.sum()*dx,min_concentration=c.min()),series=dict(x_m=(np.arange(len(c))+.5)*dx,concentration=c))

@model('D02-F11','First-order dopant activation','Isothermal first-order activation of inactive dopant toward specified saturation, no clustering','SI',dict(total=1e24,active_initial=0.,fraction_max=.8,rate=100.,time=.01),dict(active_m3=.8e24*(1-1/math.e)),atol=0.)
def activation(total: 'float',active_initial: 'float',fraction_max: 'float',rate: 'float',time: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(total=total,active_initial=active_initial,rate=rate,time=time);require(0<=fraction_max<=1 and active_initial<=total*fraction_max,'Activation bounds');active=active_initial+(total*fraction_max-active_initial)*(-math.expm1(-rate*time));return result(dict(active_m3=active,inactive_m3=total-active))

@model('D02-F17','CVD surface reaction and mass-transfer kinetics','Steady first-order surface reaction in series with gas-film transport; constant molar volume','SI',dict(bulk=1.,surface_rate=.01,mass_transfer=.02,molar_volume=1e-5,time=100.),dict(thickness_m=1e-5*100/(100+50)),atol=1e-15)
def cvd(bulk: 'float',surface_rate: 'float',mass_transfer: 'float',molar_volume: 'float',time: 'float') -> 'dict[str, _EDAAny]':
    positive(surface_rate=surface_rate,mass_transfer=mass_transfer,molar_volume=molar_volume);nonnegative(bulk=bulk,time=time);flux=bulk/(1/surface_rate+1/mass_transfer)
    return result(dict(thickness_m=flux*molar_volume*time,flux_mol_m2_s=flux,surface_concentration=flux/surface_rate))
