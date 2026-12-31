"""D14/D17: ideal electromagnetic and reliability reference equations."""
from typing import Any as _EDAAny
import math
import numpy as np
from .spec import model,result,require,positive,nonnegative
C=299792458.; K=8.617333262145e-5
@model("D14-F06","Rectangular waveguide modes","Analytic cutoff for vacuum PEC rectangular guide, TE mode","SI",dict(a=.02,b=.01,m=1,n=0,er=1.),dict(cutoff_hz=C/.04))
def waveguide(a: 'float',b: 'float',m: 'int',n: 'int',er: 'float') -> 'dict[str, _EDAAny]':
    positive(a=a,b=b,er=er);require(m>=0 and n>=0 and m+n>0,"Invalid TE mode")
    return result({"cutoff_hz":C/(2*math.sqrt(er))*math.hypot(m/a,n/b)})
@model("D14-F07","Cavity resonance","Analytic ideal rectangular PEC cavity, valid nonzero indices (at least two nonzero)","SI",dict(a=.02,b=.02,d=.02,m=1,n=1,p=0,er=1.),dict(frequency_hz=C/.04*math.sqrt(2)))
def cavity(a: 'float',b: 'float',d: 'float',m: 'int',n: 'int',p: 'int',er: 'float') -> 'dict[str, _EDAAny]':
    positive(a=a,b=b,d=d,er=er);require(min(m,n,p)>=0 and sum(x>0 for x in (m,n,p))>=2,"Invalid cavity mode indices")
    return result({"frequency_hz":C/(2*math.sqrt(er))*math.sqrt((m/a)**2+(n/b)**2+(p/d)**2)})
@model("D14-F15","Debye dielectric","Single relaxation relative permittivity, exp(+jωt) convention","SI",dict(es=5.,einf=2.,tau=1e-9,f=159154943.09189535),dict(real_epsilon=3.5,imag_epsilon=-1.5))
def debye(es: 'float',einf: 'float',tau: 'float',f: 'float') -> 'dict[str, _EDAAny]':
    positive(es=es,einf=einf,tau=tau,f=f);require(es>=einf,"Passive relaxation requires es>=einf")
    e=einf+(es-einf)/(1+2j*math.pi*f*tau);return result({"real_epsilon":e.real,"imag_epsilon":e.imag})
@model("D14-F16","Drude material","Single free-carrier pole, exp(+jωt) convention","SI",dict(einf=2.,wp=2.,gamma=0.,omega=2.),dict(real_epsilon=1.))
def drude(einf: 'float',wp: 'float',gamma: 'float',omega: 'float') -> 'dict[str, _EDAAny]':
    positive(einf=einf,wp=wp,omega=omega);nonnegative(gamma=gamma);e=einf-wp**2/(omega**2-1j*gamma*omega)
    return result({"real_epsilon":e.real,"imag_epsilon":e.imag})
@model("D14-F17","Lorentz oscillator","One passive Lorentz oscillator, exp(+jωt) convention","SI",dict(einf=2.,strength=1.,w0=2.,gamma=1.,omega=2.),dict(real_epsilon=2.,imag_epsilon=-2.))
def lorentz(einf: 'float',strength: 'float',w0: 'float',gamma: 'float',omega: 'float') -> 'dict[str, _EDAAny]':
    positive(einf=einf,w0=w0,gamma=gamma,omega=omega);nonnegative(strength=strength)
    e=einf+strength*w0*w0/(w0*w0-omega*omega+1j*gamma*omega);return result({"real_epsilon":e.real,"imag_epsilon":e.imag})
@model("D17-F01","Black electromigration acceleration","Relative MTTF versus reference, no process-specific calibration","SI",dict(j=2e9,jref=1e9,t=350.,tref=350.,ea=.7,n=2.),dict(lifetime_ratio=.25))
def black(j: 'float',jref: 'float',t: 'float',tref: 'float',ea: 'float',n: 'float') -> 'dict[str, _EDAAny]':
    positive(j=j,jref=jref,t=t,tref=tref,ea=ea,n=n);return result({"lifetime_ratio":(jref/j)**n*math.exp(ea/K*(1/t-1/tref))})
@model("D17-F02","Current-density stress","Uniform conductor cross-section and current; no crowding","SI",dict(current=.01,area=1e-10),dict(current_density_a_m2=1e8))
def stress(current: 'float',area: 'float') -> 'dict[str, _EDAAny]':
    positive(area=area);return result({"current_density_a_m2":abs(current)/area})
@model("D17-F06","Weibull reliability","Two-parameter survival distribution","time units",dict(t=100.,scale=100.,shape=2.),dict(survival=math.exp(-1)))
def weibull(t: 'float',scale: 'float',shape: 'float') -> 'dict[str, _EDAAny]':
    positive(scale=scale,shape=shape);nonnegative(t=t);return result({"survival":math.exp(-(t/scale)**shape)})
@model("D17-F07","Lognormal lifetime","Lognormal with median and log-space sigma","time units",dict(t=100.,median=100.,sigma=.5),dict(survival=.5))
def lognormal(t: 'float',median: 'float',sigma: 'float') -> 'dict[str, _EDAAny]':
    positive(t=t,median=median,sigma=sigma);return result({"survival":.5*math.erfc(math.log(t/median)/(sigma*math.sqrt(2)))})
@model("D17-F08","Arrhenius lifetime ratio","Temperature acceleration relative to reference","K,eV",dict(t=350.,tref=350.,ea=.7),dict(lifetime_ratio=1.))
def arrhenius(t: 'float',tref: 'float',ea: 'float') -> 'dict[str, _EDAAny]':
    positive(t=t,tref=tref,ea=ea);return result({"lifetime_ratio":math.exp(ea/K*(1/t-1/tref))})
@model("D17-F12","Miner fatigue accumulation","Linear cumulative cycle damage, supplied allowable cycles","dimensionless",dict(cycles=[100.,200.],allowable=[1000.,1000.]),dict(damage=.3))
def miner(cycles: 'list[_EDAAny]',allowable: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(len(cycles)==len(allowable)>0,"Fatigue vector mismatch")
    for n,N in zip(cycles,allowable):nonnegative(cycles=n);positive(allowable=N)
    d=sum(n/N for n,N in zip(cycles,allowable));return result({"damage":d,"criterion_reached":d>=1})
@model("D17-F13","Poisson defect yield","Independent randomly distributed defects","SI",dict(area=1e-4,density=10000.),dict(yield_fraction=math.exp(-1)))
def yield_poisson(area: 'float',density: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(area=area,density=density);return result({"yield_fraction":math.exp(-area*density)})
@model("D17-F14","Murphy yield","Triangular defect-density distribution assumption","SI",dict(area=1e-4,density=10000.),dict(yield_fraction=(1-math.exp(-1))**2))
def murphy(area: 'float',density: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(area=area,density=density);x=area*density;return result({"yield_fraction":1. if x==0 else (-math.expm1(-x)/x)**2})
@model("D17-F15","Clustered yield","Negative binomial defect yield, supplied clustering parameter","SI",dict(area=1e-4,density=10000.,alpha=2.),dict(yield_fraction=4/9))
def clustered(area: 'float',density: 'float',alpha: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(area=area,density=density);positive(alpha=alpha);return result({"yield_fraction":(1+area*density/alpha)**(-alpha)})
@model("D17-F16","Pelgrom mismatch","Independent random mismatch parameter, no systematic gradient","SI",dict(a=1e-6,width=1e-6,length=1e-6),dict(sigma=1.))
def mismatch(a: 'float',width: 'float',length: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(a=a);positive(width=width,length=length);return result({"sigma":a/math.sqrt(width*length)})
@model("D17-F17","Monte Carlo yield","Seeded normal process variation, two-sided limits; normal approximation CI","dimensionless",dict(mean=0.,sigma=1.,lower=-1e6,upper=1e6,samples=1000,seed=42),dict(yield_fraction=1.))
def monte(mean: 'float',sigma: 'float',lower: 'float',upper: 'float',samples: 'int',seed: 'int') -> 'dict[str, _EDAAny]':
    positive(sigma=sigma);require(lower<upper and 1<=samples<=100000 and 0<=seed<=2**32-1,"Invalid sampling plan")
    x=np.random.default_rng(seed).normal(mean,sigma,samples);p=float(np.mean((x>=lower)&(x<=upper)))
    # Wilson interval retains non-zero width even when all pass.
    z=1.95996398454;den=1+z*z/samples;mid=(p+z*z/(2*samples))/den;radius=z*math.sqrt(p*(1-p)/samples+z*z/(4*samples*samples))/den
    return result({"yield_fraction":p,"ci_low":max(0.,mid-radius),"ci_high":min(1.,mid+radius),"samples":samples})
@model("D17-F20","Process capability","Normal stable process Cp, Cpk; supplied specification and sigma","dimensionless",dict(mean=5.,sigma=1.,lower=2.,upper=8.),dict(cp=1.,cpk=1.))
def capability(mean: 'float',sigma: 'float',lower: 'float',upper: 'float') -> 'dict[str, _EDAAny]':
    positive(sigma=sigma);require(lower<upper,"Reversed specs");return result({"cp":(upper-lower)/(6*sigma),"cpk":min(upper-mean,mean-lower)/(3*sigma)})
