"""Independent bounded numerical implementations: stable products, conservative flux,
tail probabilities and exact rigid transforms. No calls to baseline solvers."""
from typing import Any as _EDAAny
import math
from fractions import Fraction
import numpy as np
from scipy.special import erfc
from ..spec import require,positive,nonnegative,result
from ..upgrade038.numeric import product
from ..physics import K as KE
from ..wave4_physics import K as KB
from ..fields import C

def optical(alpha: '_EDAAny',flux: '_EDAAny',depth: '_EDAAny',n: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(alpha=alpha,flux=flux);positive(depth=depth);require(2<=n<=2001,'grid bounds')
    x=np.linspace(0,depth,n);s=alpha*flux
    g=np.exp(np.log(np.longdouble(s))-np.longdouble(alpha)*x).astype(float) if s else np.zeros(n)
    return result(dict(surface_rate=s,absorbed_flux=flux*(-math.expm1(-alpha*depth))),dict(depth_m=x,generation_m3_s=g))

def diffusion(initial: '_EDAAny',dx: '_EDAAny',d0: '_EDAAny',beta: '_EDAAny',dt: '_EDAAny',steps: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(dx=dx,d0=d0,dt=dt);nonnegative(beta=beta);require(2<=len(initial)<=2000 and min(initial)>=0 and 1<=steps<=10000,'grid bounds')
    a=np.array(initial,dtype=np.longdouble);dxw=np.longdouble(dx)
    for _ in range(steps):
        r=np.longdouble(d0)*(1+np.longdouble(beta)*a)*np.longdouble(dt)/dxw**2
        require(max(r)<=.49,'CFL limit');lo=np.minimum(r[:-1],r[1:]);hi=np.maximum(r[:-1],r[1:])
        face=2*lo/(1+lo/hi);f=face*np.diff(a);a+=np.diff(np.r_[0,f,0])
        require(min(a)>=0,'negative concentration')
    a=a.astype(float)
    return result(dict(total_dose=math.fsum(a)*dx,min_concentration=min(a),max_concentration=max(a)),dict(cell=list(range(len(a))),concentration=a))

def implant(dose: '_EDAAny',rp: '_EDAAny',sigma: '_EDAAny',depth: '_EDAAny',n: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(dose=dose,rp=rp);positive(sigma=sigma,depth=depth);require(2<=n<=2001,'grid bounds')
    x=np.linspace(0,depth,n);peak=product([dose],[math.sqrt(2*math.pi),sigma])
    if dose:
        z=(x.astype(np.longdouble)-rp)/np.longdouble(sigma)
        concentration=np.exp(np.log(np.longdouble(peak))-z*z/2).astype(float)
    else:concentration=np.zeros(n)
    return result(dict(peak_m3=peak),dict(depth_m=x,concentration_m3=concentration))

def cd_yield(mean: '_EDAAny',sigma: '_EDAAny',lower: '_EDAAny',upper: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(mean=mean,sigma=sigma);require(0<lower<upper,'bounds')
    a=(lower-mean)/sigma/math.sqrt(2);b=(upper-mean)/sigma/math.sqrt(2)
    if a>=0:q=(erfc(a)-erfc(b))/2
    elif b<=0:q=(erfc(-b)-erfc(-a))/2
    else:q=(math.erf(b)-math.erf(a))/2
    return result(dict(yield_fraction=q))

def diode(isat: '_EDAAny',v: '_EDAAny',n: '_EDAAny',temperature: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(isat=isat,n=n,temperature=temperature);q=product([v],[n,KE,temperature]);require(q<100,'bias bound')
    return result(dict(current_a=product([isat,math.expm1(q)])))

def mos(beta: '_EDAAny',vgs: '_EDAAny',vds: '_EDAAny',vt: '_EDAAny',lam: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(beta=beta);nonnegative(vds=vds,lam=lam);over=max(vgs-vt,0.)
    a,b=(vds,over-vds*.5) if vds<over else (over,over*.5)
    return result(dict(drain_a=product([beta,a,b,1+lam*vds]),region='cutoff' if over==0 else 'linear' if vds<over else 'saturation'))

def jfet(idss: '_EDAAny',vp: '_EDAAny',vgs: '_EDAAny',vds: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(idss=idss);require(vp<0 and vp<=vgs<=0 and vds>=0,'bias bound');o=vgs-vp
    a,b=(vds,2*o-vds) if vds<o else (o,o)
    return result(dict(drain_a=product([idss,a,b],[-vp,-vp])))

def noise(resistance: '_EDAAny',capacitance: '_EDAAny',temperature: '_EDAAny',time: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(resistance=resistance,capacitance=capacitance,temperature=temperature);nonnegative(time=time)
    r=np.longdouble(2)*time/np.longdouble(resistance)/np.longdouble(capacitance)
    return result(dict(variance_v2=float(np.longdouble(KB)*temperature/capacitance*(-np.expm1(-r)))))

def pwl(times: '_EDAAny',values: '_EDAAny',sample: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(times)==len(values)>=2 and len(sample)>0 and all(b>a for a,b in zip(times,times[1:])),'PWL bounds')
    t=np.asarray(times,dtype=np.longdouble);v=np.asarray(values,dtype=np.longdouble);s=np.asarray(sample,dtype=np.longdouble);i=np.clip(np.searchsorted(t,s)-1,0,len(t)-2)
    w=np.clip((s-t[i])/(t[i+1]-t[i]),0,1);y=((1-w)*v[i]+w*v[i+1]).astype(float)
    return result(dict(first=y[0]),dict(time_s=sample,value=y))

def mm1(arrival: '_EDAAny',service: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(arrival=arrival);positive(service=service);require(arrival<service,'unstable queue');delta=service-arrival
    return result(dict(mean_system_time_s=1/delta,utilization=arrival/service,mean_queue_length=product([arrival,arrival],[service,delta])))

def inductance(length: '_EDAAny',radius: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(length=length,radius=radius);require(length/radius>=10,'thin conductor')
    return result(dict(inductance_h=product([2e-7,length,math.log(length)-math.log(radius)+math.log(2)-1])))

def waveguide(a: '_EDAAny',b: '_EDAAny',m: '_EDAAny',n: '_EDAAny',er: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(a=a,b=b,er=er);require(m>=0 and n>=0 and m+n>0,'mode indices')
    return result(dict(cutoff_hz=math.hypot(product([C,m],[2,math.sqrt(er),a]),product([C,n],[2,math.sqrt(er),b]))))

def cavity(a: '_EDAAny',b: '_EDAAny',d: '_EDAAny',m: '_EDAAny',n: '_EDAAny',p: '_EDAAny',er: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(a=a,b=b,d=d,er=er);require(min(m,n,p)>=0 and sum(x>0 for x in (m,n,p))>=2,'mode indices')
    return result(dict(frequency_hz=math.hypot(*(product([C,j],[2,math.sqrt(er),s]) for j,s in zip((m,n,p),(a,b,d))))))

def floquet(k: '_EDAAny',translation: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(k)==len(translation)==3,'3-vector')
    phase=float(sum((Fraction(x)*Fraction(y) for x,y in zip(k,translation)),Fraction(0)))
    return result(dict(real=math.cos(phase),imag=math.sin(phase)))

def modal(inductance: '_EDAAny',capacitance: '_EDAAny') -> 'dict[str, _EDAAny]':
    L=np.array(inductance,float);C0=np.array(capacitance,float)
    require(L.ndim==2 and L.shape==C0.shape and 1<=L.shape[0]==L.shape[1]<=40 and np.allclose(L,L.T,rtol=1e-10,atol=0) and np.allclose(C0,C0.T,rtol=1e-10,atol=0),'SPD scope')
    l=np.max(abs(L));c=np.max(abs(C0));positive(l=l,c=c);L=L/l;C0=C0/c
    require(np.min(np.linalg.eigvalsh(L))>0 and np.min(np.linalg.eigvalsh(C0))>0,'SPD')
    R=np.linalg.cholesky(L);e=np.linalg.eigvalsh(R.T@C0@R);v=np.array([product([1.],[math.sqrt(l),math.sqrt(c),math.sqrt(z)]) for z in e])
    return result(dict(min_velocity=v.min(),max_velocity=v.max()),velocities=v)

def microchannel(radius: '_EDAAny',length: '_EDAAny',viscosity: '_EDAAny',flow: '_EDAAny',conductivity: '_EDAAny',density: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(radius=radius,length=length,viscosity=viscosity,conductivity=conductivity,density=density);nonnegative(flow=flow)
    re=product([2,density,flow],[math.pi,radius,viscosity]);require(re<2000,'laminar scope')
    return result(dict(pressure_drop_pa=product([8,viscosity,length,flow],[math.pi,radius,radius,radius,radius]),reynolds=re,heat_transfer_w_m2k=product([3.66,conductivity],[2,radius])))

def warpage(curvature: '_EDAAny',length: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(length=length);require(abs(curvature*length)<=.1,'small slope')
    return result(dict(edge_deflection_m=product([curvature,length,length],[8])))

def transform(point: '_EDAAny',translation: '_EDAAny',angle: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(point)==len(translation)==3,'3-vector');a=angle%360
    if a in (0,90,180,270):c,s={0:(1.,0.),90:(0.,1.),180:(-1.,0.),270:(0.,-1.)}[a]
    else:c,s=math.cos(math.radians(a)),math.sin(math.radians(a))
    x,y,z=point;u,v,w=translation
    return result(dict(x=math.fsum([c*x,-s*y,u]),y=math.fsum([s*x,c*y,v]),z=math.fsum([z,w])))
