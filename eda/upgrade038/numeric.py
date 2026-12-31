"""Numerically robust independent kernels: scaled arithmetic, conservative quadrature,
analytic laminar transfer, electromagnetic dispersion and timing. SI unless stated."""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import expit
from ..spec import positive,nonnegative,require,result
from ..circuits import EPS0
from ..wave5_physics import HBAR,M0,Q
from ..transport_advanced import KB_EV

def product(nums: '_EDAAny',dens: 'tuple[_EDAAny, ...]'=()) -> '_EDAAny':
    """Exponent accumulation: no intermediate floating-point under/overflow."""
    if any(x==0 for x in nums):return 0.
    m=1.;e=0
    for seq,sign in ((nums,1),(dens,-1)):
        for x in seq:
            f,k=math.frexp(x);require(f!=0,'Zero denominator')
            m=m*f if sign==1 else m/f;e+=sign*k
            m,k=math.frexp(m);e+=k
    return math.ldexp(m,e)

def tat(capture: '_EDAAny',emission: '_EDAAny',barrier_ev: '_EDAAny',distance: '_EDAAny',mass_ratio: '_EDAAny',traps_m2: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(capture=capture,emission=emission,mass_ratio=mass_ratio);nonnegative(barrier_ev=barrier_ev,distance=distance,traps_m2=traps_m2)
    exponent=2*distance*math.sqrt(2)*math.sqrt(mass_ratio)*math.sqrt(M0)*math.sqrt(Q)*math.sqrt(barrier_ev)/HBAR
    logratio=math.log(capture)-math.log(emission)-exponent
    occ=float(expit(logratio))
    # Even if occupancy rounds to zero, current can remain representable.
    logocc=-float(np.logaddexp(0.,-logratio))
    j=math.exp(math.log(Q)+math.log(traps_m2)+math.log(emission)+logocc) if traps_m2 else 0.
    return result(dict(current_a_m2=j,occupancy=occ))

def mobility(bulk: '_EDAAny',acoustic: '_EDAAny',roughness: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(bulk=bulk,acoustic=acoustic,roughness=roughness)
    m=min(bulk,acoustic,roughness)
    return result(dict(mobility_m2_vs=m/math.fsum(m/x for x in (bulk,acoustic,roughness))))

def ionized(nd: '_EDAAny',donor_energy: '_EDAAny',fermi: '_EDAAny',temperature: '_EDAAny',degeneracy: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(nd=nd);positive(temperature=temperature,degeneracy=degeneracy)
    x=math.log(degeneracy)+product([fermi-donor_energy],[KB_EV,temperature])
    f=float(expit(-x));n=math.exp(math.log(nd)-float(np.logaddexp(0.,x))) if nd else 0.
    return result(dict(ionized_m3=n,ionized_fraction=f))

def diffusion(d: '_EDAAny',t: '_EDAAny',dose: '_EDAAny',span: '_EDAAny',n: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(d=d,t=t,span=span);nonnegative(dose=dose);require(3<=n<=2001,'Grid bounds')
    sigma=math.sqrt(2)*math.sqrt(d)*math.sqrt(t);x=np.linspace(-span,span,n)
    peak=product([dose],[math.sqrt(2*math.pi),sigma])
    with np.errstate(over='ignore',under='ignore'):c=peak*np.exp(-.5*(x/sigma)**2)
    return result(dict(sigma_m=sigma,peak_m3=peak),dict(depth_m=x,concentration_m3=c))

def oxidation(a: '_EDAAny',b: '_EDAAny',t: '_EDAAny',x0: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(a=a,b=b);nonnegative(t=t,x0=x0)
    # Solve for incremental oxide using scaled radicand and rationalized root.
    A=np.longdouble(a)+2*np.longdouble(x0);C=np.longdouble(b)*t
    delta=2*C/(np.sqrt(A*A+4*C)+A)
    return result(dict(thickness_m=float(np.longdouble(x0)+delta)))

def thin_oxide(a: '_EDAAny',b: '_EDAAny',enhancement: '_EDAAny',scale: '_EDAAny',initial: '_EDAAny',time: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(a=a,b=b,scale=scale);nonnegative(enhancement=enhancement,initial=initial,time=time)
    if not time:return result(dict(thickness_m=initial))
    # Integrate inverse front speed; solve monotone time-of-flight in growth coordinates.
    A=a+2*initial;C=np.longdouble(b)*time*(1+enhancement)
    upper=float(2*C/(np.sqrt(np.longdouble(A)**2+4*C)+A))
    if upper==0:return result(dict(thickness_m=initial))
    def travel(s: '_EDAAny') -> '_EDAAny':
        return quad(lambda u:(A+2*upper*u)/(1+enhancement*math.exp(-(initial+upper*u)/scale)),0,s,epsabs=1e-12,epsrel=1e-11)[0]*upper/b
    z=1. if travel(1.)<=time else brentq(lambda z:travel(z)/time-1,0,1,xtol=1e-14)
    return result(dict(thickness_m=initial+upper*z))

def segreg(volume1: '_EDAAny',volume2: '_EDAAny',total_atoms: '_EDAAny',partition: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(volume1=volume1,volume2=volume2,partition=partition);nonnegative(total_atoms=total_atoms)
    v1,v2,p,T=map(np.longdouble,(volume1,volume2,partition,total_atoms));den=v1+p*v2;c1=float(T/den);c2=float(T*p/den)
    return result(dict(c1=c1,c2=c2,mass_error=abs(float(np.longdouble(c1)*v1+np.longdouble(c2)*v2-T))))

def cvd(k_surface: '_EDAAny',k_mass: '_EDAAny',bulk_concentration: '_EDAAny',time: '_EDAAny',volume_per_molecule: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(k_surface=k_surface,k_mass=k_mass,volume_per_molecule=volume_per_molecule);nonnegative(bulk_concentration=bulk_concentration,time=time)
    lo,hi=sorted((k_surface,k_mass));ke=lo/(1+lo/hi)
    return result(dict(flux_m2_s=product([bulk_concentration,ke]),thickness_m=product([bulk_concentration,lo,time,volume_per_molecule],[1+lo/hi])))

def ion_etch(chemical_rate: '_EDAAny',ion_flux: '_EDAAny',yield_atoms: '_EDAAny',atomic_volume: '_EDAAny',time: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(chemical_rate=chemical_rate,ion_flux=ion_flux,yield_atoms=yield_atoms,atomic_volume=atomic_volume,time=time)
    return result(dict(depth_m=math.fsum([product([chemical_rate,time]),product([ion_flux,yield_atoms,atomic_volume,time])])))

def dynamic(alpha: '_EDAAny',c: '_EDAAny',v: '_EDAAny',f: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(0<=alpha<=1,'activity range');nonnegative(c=c,v=v,f=f)
    return result(dict(power_w=product([alpha,c,v,v,f])))

def short_power(peak_current: '_EDAAny',voltage: '_EDAAny',duration: '_EDAAny',rate: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(peak_current=peak_current,voltage=voltage,duration=duration,rate=rate)
    return result(dict(power_w=product([.5,peak_current,voltage,duration,rate])))

def gate_leak(a: '_EDAAny',b: '_EDAAny',field: '_EDAAny',area: '_EDAAny',voltage: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(a=a,b=b,field=field,area=area,voltage=voltage)
    return result(dict(power_w=math.exp(math.fsum([math.log(a),math.log(area),math.log(voltage),2*math.log(field),-b/field])) if min(a,area,voltage,field)>0 else 0.))

def sheet(sheet: '_EDAAny',length: '_EDAAny',width: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(sheet=sheet,length=length,width=width);return result(dict(resistance_ohm=product([sheet,length],[width])))

def via(rho: '_EDAAny',length: '_EDAAny',radius: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(rho=rho,length=length,radius=radius);return result(dict(resistance_ohm=product([rho,length],[math.pi,radius,radius])))

def capacitor(er: '_EDAAny',area: '_EDAAny',gap: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(er=er,area=area,gap=gap);return result(dict(capacitance_f=product([EPS0,er,area],[gap])))

def fringe(epsilon: '_EDAAny',area: '_EDAAny',gap: '_EDAAny',perimeter: '_EDAAny',edge_per_m: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(epsilon=epsilon,area=area,gap=gap);nonnegative(perimeter=perimeter,edge_per_m=edge_per_m)
    return result(dict(capacitance_f=math.fsum([product([epsilon,area],[gap]),product([perimeter,edge_per_m])])))

def skin(rho: '_EDAAny',mu: '_EDAAny',f: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(rho=rho,mu=mu,f=f);return result(dict(depth_m=product([math.sqrt(rho)],[math.sqrt(math.pi),math.sqrt(f),math.sqrt(mu)])))

def debye_values(es: '_EDAAny',ei: '_EDAAny',x: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    # Reciprocal branch ensures the loss tail remains nonzero at high frequency.
    if x<=1:return ei+(es-ei)/(1+x*x),(es-ei)*x/(1+x*x)
    r=1/x;return ei+(es-ei)*r*r/(1+r*r),(es-ei)*r/(1+r*r)

def debye(eps_static: '_EDAAny',eps_infinity: '_EDAAny',tau: '_EDAAny',omega: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(eps_infinity=eps_infinity,tau=tau);nonnegative(omega=omega);require(eps_static>=eps_infinity,'Passive Debye bounds')
    r,i=debye_values(eps_static,eps_infinity,np.longdouble(tau)*omega)
    return result(dict(real=float(r),loss=float(i)))

def debye_hz(es: '_EDAAny',einf: '_EDAAny',tau: '_EDAAny',f: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(es=es,einf=einf,tau=tau,f=f);require(es>=einf,'Passive relaxation')
    r,i=debye_values(es,einf,np.longdouble(2*math.pi)*tau*f)
    return result(dict(real_epsilon=float(r),imag_epsilon=-float(i)))

def xtalk(c_mutual: '_EDAAny',c_ground: '_EDAAny',aggressor_step: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(c_ground=c_ground);nonnegative(c_mutual=c_mutual)
    c=np.longdouble(c_mutual);g=np.longdouble(c_ground)
    return result(dict(victim_step_v=float(np.longdouble(aggressor_step)*c/(g+c))))

def tdr(z0: '_EDAAny',load: '_EDAAny',length: '_EDAAny',velocity: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(z0=z0,velocity=velocity);nonnegative(load=load,length=length)
    return result(dict(reflection=float((np.longdouble(load)-z0)/(np.longdouble(load)+z0)),return_time_s=product([2,length],[velocity])))

def green(k: '_EDAAny',distance: '_EDAAny',epsilon: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(k=k,epsilon=epsilon);nonnegative(distance=distance)
    return result(dict(green=math.exp(-k*distance-math.log(2)-math.log(epsilon)-math.log(k))))

def impedance(frequency: '_EDAAny',mu: '_EDAAny',conductivity: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(frequency=frequency,mu=mu,conductivity=conductivity)
    r=product([math.sqrt(math.pi),math.sqrt(frequency),math.sqrt(mu)],[math.sqrt(conductivity)])
    return result(dict(resistance_ohm=r,reactance_ohm=r))

def contact(h: '_EDAAny',area: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(h=h,area=area);return result(dict(resistance_k_w=product([1.],[h,area])))

def convection(h: '_EDAAny',area: '_EDAAny',surface: '_EDAAny',ambient: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(h=h,area=area);positive(surface=surface,ambient=ambient)
    return result(dict(heat_w=product([h,area,surface-ambient])))

def conjugate(thickness: '_EDAAny',k: '_EDAAny',h: '_EDAAny',area: '_EDAAny',wall_temperature: '_EDAAny',fluid_temperature: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(thickness=thickness,k=k,h=h,area=area)
    # Series films per area; use wide arithmetic to preserve small flux.
    x=np.longdouble(thickness)*h/k;delta=np.longdouble(wall_temperature)-fluid_temperature
    q=delta*np.longdouble(h)*area/(1+x)
    return result(dict(heat_w=float(q),interface_k=float(fluid_temperature+delta/(1+x))))

def tim(thickness: '_EDAAny',k: '_EDAAny',area: '_EDAAny',contact_r_area: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(thickness=thickness,k=k,area=area);nonnegative(contact_r_area=contact_r_area)
    return result(dict(resistance_k_w=math.fsum([product([thickness],[k,area]),product([contact_r_area],[area])])))

def setup(period: '_EDAAny',arrival: '_EDAAny',setup: '_EDAAny',uncertainty: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(period=period);nonnegative(arrival=arrival,setup=setup,uncertainty=uncertainty)
    s=math.fsum([period,-arrival,-setup,-uncertainty]);return result(dict(slack_ns=s,passes=s>=0))

def hold(arrival: '_EDAAny',hold: '_EDAAny',uncertainty: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(arrival=arrival,hold=hold,uncertainty=uncertainty)
    s=math.fsum([arrival,-hold,-uncertainty]);return result(dict(slack_ns=s,passes=s>=0))

def bti(coefficient: '_EDAAny',time: '_EDAAny',exponent: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(coefficient=coefficient,time=time);positive(exponent=exponent)
    return result(dict(delta_v=math.exp(math.log(coefficient)+exponent*math.log(time)) if coefficient and time else 0.))

def response_surface(x: '_EDAAny',y: '_EDAAny',query: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(3<=len(x)==len(y)<=10000 and len(set(x))>=3 and min(x)<=query<=max(x),'DOE data')
    center=(np.longdouble(min(x))+max(x))/2;scale=(np.longdouble(max(x))-min(x))/2
    z=np.asarray((np.asarray(x,dtype=np.longdouble)-center)/scale,float);q=float((np.longdouble(query)-center)/scale)
    A=np.column_stack([np.ones(len(z)),z,z*z]);w,_,rank,_=np.linalg.lstsq(A,y,rcond=None);require(rank==3,'Identifiability')
    return result(dict(prediction=float(w@[1,q,q*q]),rmse=float(np.linalg.norm(A@w-y)/math.sqrt(len(z)))))
