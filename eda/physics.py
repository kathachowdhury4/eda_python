"""D01-D03: illustrative semiconductor, fabrication and compact-device equations."""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.linalg import solve_banded
from .spec import model, require, positive, nonnegative, result
K=8.617333262145e-5 # eV/K
EPS0=8.8541878128e-12

@model("D01-F01","1D Poisson slab","Uniform permittivity and charge, Dirichlet contacts; finite differences","SI",dict(length=1e-6,epsilon=1e-10,rho=100.,v0=0.,v1=1.,n=51),dict(midpoint_v=.625),atol=1e-8)
def poisson(length: 'float',epsilon: 'float',rho: 'float',v0: 'float',v1: 'float',n: 'int') -> 'dict[str, _EDAAny]':
    positive(length=length,epsilon=epsilon); require(3<=n<=2001,"n must be 3–2001")
    dx=length/(n-1); ab=np.zeros((3,n-2)); ab[0,1:]=-1;ab[1]=2;ab[2,:-1]=-1
    rhs=np.full(n-2,rho*dx*dx/epsilon);rhs[0]+=v0;rhs[-1]+=v1
    phi=np.r_[v0, solve_banded((1,1),ab,rhs),v1];x=np.linspace(0,length,n)
    return result({"midpoint_v":float(np.interp(length/2,x,phi)),"max_v":float(phi.max())},{"x":x,"potential_v":phi,"electric_field_v_m":-np.gradient(phi,dx)})
@model("D01-F11","Shockley–Read–Hall","Uniform nondegenerate, single trap; rate only","SI",dict(n=2e16,p=2e16,ni=1e16,n1=1e16,p1=1e16,tau_n=1e-6,tau_p=1e-6),dict(rate_m3_s=5e21))
def srh(n: 'float',p: 'float',ni: 'float',n1: 'float',p1: 'float',tau_n: 'float',tau_p: 'float') -> 'dict[str, _EDAAny]':
    positive(tau_n=tau_n,tau_p=tau_p);nonnegative(n=n,p=p,ni=ni,n1=n1,p1=p1)
    den=tau_p*(n+n1)+tau_n*(p+p1);positive(den=den)
    return result({"rate_m3_s":(n*p-ni*ni)/den})
@model("D01-F12","Auger recombination","Uniform bulk electron/hole Auger coefficients","SI",dict(n=2e16,p=2e16,ni=1e16,cn=1e-43,cp=1e-43),dict(rate_m3_s=1.2e6))
def auger(n: 'float',p: 'float',ni: 'float',cn: 'float',cp: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(n=n,p=p,ni=ni,cn=cn,cp=cp);return result({"rate_m3_s":(cn*n+cp*p)*(n*p-ni*ni)})
@model("D01-F13","Radiative recombination","Uniform bulk radiative rate","SI",dict(n=2e16,p=2e16,ni=1e16,b=1e-16),dict(rate_m3_s=3e16))
def radiative(n: 'float',p: 'float',ni: 'float',b: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(n=n,p=p,ni=ni,b=b);return result({"rate_m3_s":b*(n*p-ni*ni)})
@model("D01-F14","Optical generation","Beer–Lambert absorption, unit quantum efficiency","SI",dict(alpha=10000.,flux=1e20,depth=.0001,n=51),dict(surface_rate=1e24))
def optical(alpha: 'float',flux: 'float',depth: 'float',n: 'int') -> 'dict[str, _EDAAny]':
    nonnegative(alpha=alpha,flux=flux);positive(depth=depth);require(2<=n<=2001,"n out of range")
    x=np.linspace(0,depth,n);return result({"surface_rate":alpha*flux,"absorbed_flux":flux*(-math.expm1(-alpha*depth))},{"depth_m":x,"generation_m3_s":alpha*flux*np.exp(-alpha*x)})
@model("D01-F19","Caughey–Thomas mobility","Empirical low-field concentration dependence","SI",dict(mu_min=.01,mu_max=.1,n=1e22,nref=1e22,alpha=1.),dict(mobility_m2_vs=.055))
def mobility(mu_min: 'float',mu_max: 'float',n: 'float',nref: 'float',alpha: 'float') -> 'dict[str, _EDAAny]':
    positive(mu_min=mu_min,mu_max=mu_max,nref=nref,alpha=alpha);nonnegative(n=n);require(mu_max>=mu_min,"Mobility bounds reversed")
    return result({"mobility_m2_vs":mu_min+(mu_max-mu_min)/(1+(n/nref)**alpha)})
@model("D01-F21","Velocity saturation","Empirical field-dependent drift velocity","SI",dict(mu=.1,field=1e6,vsat=1e5,beta=1.),dict(velocity_m_s=50000.))
def velocity(mu: 'float',field: 'float',vsat: 'float',beta: 'float') -> 'dict[str, _EDAAny]':
    positive(mu=mu,vsat=vsat,beta=beta);return result({"velocity_m_s":mu*field/(1+abs(mu*field/vsat)**beta)**(1/beta)})

@model("D02-F01","Fick diffusion","Infinite-domain constant-D Gaussian fundamental solution","SI",dict(d=1e-14,t=10.,dose=1e12,span=2e-6,n=201),dict(sigma_m=math.sqrt(2e-13)))
def diffusion(d: 'float',t: 'float',dose: 'float',span: 'float',n: 'int') -> 'dict[str, _EDAAny]':
    positive(d=d,t=t,span=span);nonnegative(dose=dose);require(3<=n<=2001,"n out of range")
    sigma=math.sqrt(2*d*t);x=np.linspace(-span,span,n);c=dose/(math.sqrt(2*math.pi)*sigma)*np.exp(-.5*(x/sigma)**2)
    return result({"sigma_m":sigma,"peak_m3":dose/(math.sqrt(2*math.pi)*sigma)},{"depth_m":x,"concentration_m3":c})
@model("D02-F04","Gaussian implant","Gaussian projected range, mathematically infinite domain; no channeling","SI",dict(dose=1e15,rp=1e-7,sigma=2e-8,depth=2e-7,n=101),dict(peak_m3=1.9947114020071635e22))
def implant(dose: 'float',rp: 'float',sigma: 'float',depth: 'float',n: 'int') -> 'dict[str, _EDAAny]':
    nonnegative(dose=dose,rp=rp);positive(sigma=sigma,depth=depth);require(2<=n<=2001,"n out of range")
    x=np.linspace(0,depth,n);peak=dose/(math.sqrt(2*math.pi)*sigma)
    return result({"peak_m3":peak},{"depth_m":x,"concentration_m3":peak*np.exp(-.5*((x-rp)/sigma)**2)})
@model("D02-F08","Deal–Grove oxidation","Planar isothermal law x²+Ax=Bt+x0²+Ax0","SI",dict(a=2e-7,b=3e-14,t=1.,x0=0.),dict(thickness_m=1e-7))
def oxidation(a: 'float',b: 'float',t: 'float',x0: 'float') -> 'dict[str, _EDAAny]':
    positive(a=a,b=b);nonnegative(t=t,x0=x0);c=b*t+x0*x0+a*x0;return result({"thickness_m":2*c/(math.sqrt(a*a+4*c)+a)})
@model("D02-F10","Arrhenius thermal budget","Piecewise isothermal equivalent diffusion time relative to Tref","s, K, eV",dict(temperatures=[1000.,1000.],durations=[2.,3.],tref=1000.,ea=1.),dict(equivalent_seconds=5.))
def budget(temperatures: 'list[_EDAAny]',durations: 'list[_EDAAny]',tref: 'float',ea: 'float') -> 'dict[str, _EDAAny]':
    positive(tref=tref,ea=ea);require(len(temperatures)==len(durations)>0,"Mismatched schedule")
    total=0.
    for t,dt in zip(temperatures,durations):positive(t=t);nonnegative(dt=dt);total+=dt*math.exp(ea/K*(1/tref-1/t))
    return result({"equivalent_seconds":total})
@model("D02-F18","Atomic layer deposition","Ideal constant growth per cycle","m",dict(cycles=50,growth=1e-10),dict(thickness_m=5e-9),atol=1e-15)
def ald(cycles: 'int',growth: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(cycles=cycles,growth=growth);return result({"thickness_m":cycles*growth})
@model("D02-F23","CMP Preston removal","Uniform pressure and relative speed","SI",dict(k=1e-13,pressure=1e4,speed=1.,time=100.,initial=2e-7),dict(remaining_m=1e-7),atol=1e-14)
def cmp(k: 'float',pressure: 'float',speed: 'float',time: 'float',initial: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(k=k,pressure=pressure,speed=speed,time=time,initial=initial);return result({"remaining_m":max(0,initial-k*pressure*speed*time)})

@model("D03-F01","Shockley diode","Isothermal ideal diode; no series resistance or breakdown","A,V,K",dict(isat=1e-12,v=.025851999786435,n=1.,temperature=300.),dict(current_a=1.718281828459045e-12),atol=1e-17)
def diode(isat: 'float',v: 'float',n: 'float',temperature: 'float') -> 'dict[str, _EDAAny]':
    positive(isat=isat,n=n,temperature=temperature);q=v/(n*K*temperature);require(q<100,"Outside numerical/physical demo bound")
    return result({"current_a":isat*math.expm1(q)})
@model("D03-F03","Ebers–Moll BJT","Ideal static forward/reverse junction transport; no Early effect","A,V,K",dict(ies=1e-12,ics=2e-12,alpha_f=.99,alpha_r=.495,vbe=.025851999786435,vbc=0.,temperature=300.),dict(collector_a=.99*1e-12*math.expm1(1)),atol=1e-17)
def bjt(ies: 'float',ics: 'float',alpha_f: 'float',alpha_r: 'float',vbe: 'float',vbc: 'float',temperature: 'float') -> 'dict[str, _EDAAny]':
    positive(ies=ies,ics=ics,temperature=temperature);require(0<alpha_f<1 and 0<alpha_r<1,"Alpha out of range")
    require(math.isclose(alpha_f*ies,alpha_r*ics,rel_tol=1e-6),"Reciprocity violation")
    require(max(vbe,vbc)/(K*temperature)<100,"Bias out of demo bound")
    e=ies*math.expm1(vbe/(K*temperature));c=ics*math.expm1(vbc/(K*temperature));ic=alpha_f*e-c;ie=e-alpha_r*c
    return result({"collector_a":ic,"emitter_a":ie,"base_a":ie-ic})
@model("D03-F08","Shichman–Hodges MOS1","Long-channel enhancement NMOS, nonnegative drain bias, body fixed","A,V",dict(beta=.002,vgs=2.,vds=2.,vt=1.,lam=0.),dict(drain_a=.001))
def mos(beta: 'float',vgs: 'float',vds: 'float',vt: 'float',lam: 'float') -> 'dict[str, _EDAAny]':
    positive(beta=beta);nonnegative(vds=vds,lam=lam);over=max(vgs-vt,0.)
    cur=beta*(over*vds-.5*vds*vds) if vds<over else .5*beta*over*over
    return result({"drain_a":cur*(1+lam*vds),"region":"cutoff" if over==0 else "linear" if vds<over else "saturation"})
@model("D03-F20","Shichman-Hodges JFET","Ideal n-channel square-law saturation/linear characteristic","A,V",dict(idss=.004,vp=-2.,vgs=-1.,vds=2.),dict(drain_a=.001))
def jfet(idss: 'float',vp: 'float',vgs: 'float',vds: 'float') -> 'dict[str, _EDAAny]':
    positive(idss=idss);require(vp<0 and vp<=vgs<=0 and vds>=0,"JFET bias outside demo scope")
    over=vgs-vp;beta=idss/(vp*vp);return result({"drain_a":beta*(2*over*vds-vds*vds) if vds<over else beta*over*over})
