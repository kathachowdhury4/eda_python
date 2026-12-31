"""Independent numerical upgrades with stable electronic, optical and reliability laws."""
from typing import Any as _EDAAny
import math
from decimal import Decimal, localcontext
import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr
from ..spec import require,positive,nonnegative,result
from . import mesh
from ..wave5_physics import HBAR,M0,Q
from ..fields import K

def density_gradient(density: '_EDAAny',spacing: '_EDAAny',mass_ratio: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(spacing=spacing,mass_ratio=mass_ratio)
    n=np.asarray(density,dtype=float);require(3<=len(n)<=10000 and min(n)>0,'Density bounds')
    def delta(z: '_EDAAny') -> '_EDAAny': 
        # Rationalized sqrt ratio avoids loss at near-equal adjacent densities.
        return ((z-n)/n)/(np.sqrt(z/n)+1)
    left=delta(np.roll(n,1));right=delta(np.roll(n,-1));lap=left+right
    # Near cancellation, resolve the second difference in decimal arithmetic.
    mask=(np.abs(lap)<=1e-5*np.maximum(np.abs(left),np.abs(right))) & ((left!=0)|(right!=0))
    if np.any(mask):
        with localcontext() as ctx:
            ctx.prec=100
            for i in np.flatnonzero(mask):
                a,b,c=(Decimal.from_float(float(n[j])) for j in ((i-1)%len(n),i,(i+1)%len(n)))
                lap[i]=float((a.sqrt()+c.sqrt()-2*b.sqrt())/b.sqrt())
    v=-(HBAR**2/(2*M0*Q*mass_ratio))/spacing**2*lap
    return result(dict(max_abs_ev=np.max(abs(v))),quantum_potential_ev=v)

def negf(energy: '_EDAAny',level: '_EDAAny',left_gamma: '_EDAAny',right_gamma: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(left_gamma=left_gamma,right_gamma=right_gamma)
    d=energy-level;s=max(abs(d),left_gamma,right_gamma)
    a,b,x=left_gamma/s,right_gamma/s,d/s
    return result(dict(transmission=(a*b)/(x*x+((a+b)/2)**2)))

def diode_sweep(supply: '_EDAAny',resistance: '_EDAAny',isat: '_EDAAny',thermal_voltage: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(resistance=resistance,isat=isat,thermal_voltage=thermal_voltage)
    require(1<=len(supply)<=200,'Sweep bound')
    ri=resistance*isat
    def solve(v: '_EDAAny') -> '_EDAAny':
        if v==0:return 0.
        # Monotone current equation. Positive bias uses logarithmic residual
        # to avoid evaluating unbounded exponential at the supply endpoint.
        if v>0:
            def f(x: '_EDAAny') -> '_EDAAny':return x/thermal_voltage-math.log1p((v-x)/ri)
            return brentq(f,0.,v,xtol=5e-324,rtol=1e-15,maxiter=300)
        def f(x: '_EDAAny') -> '_EDAAny':return (x-v)+ri*math.expm1(x/thermal_voltage)
        return brentq(f,v,0.,xtol=5e-324,rtol=1e-15,maxiter=300)
    y=[solve(v) for v in supply]
    return result(dict(final_probe_v=y[-1]),dict(supply_v=supply,probe_v=y))

def volterra(amplitude: '_EDAAny',linear: '_EDAAny',cubic: '_EDAAny') -> 'dict[str, _EDAAny]':
    with localcontext() as ctx:
        ctx.prec=100
        a,l,c=map(Decimal.from_float,map(float,(amplitude,linear,cubic)))
        z=c*a**3
        return result(dict(fundamental=float(l*a+Decimal('.75')*z),third=float(-z/4)))

def mixed(events: '_EDAAny',initial: '_EDAAny',tau: '_EDAAny',threshold: '_EDAAny',end: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(tau=tau,end=end)
    require(1<=len(events)<=1000 and all(len(e)==2 for e in events) and events[0][0]==0 and all(a[0]<b[0] for a,b in zip(events,events[1:])) and events[-1][0]<end,'Event order')
    v=initial;hits=[]
    for (t,u),(next_t,_) in zip(events,events[1:]+[[end,0]]):
        dt=next_t-t;z=v+(u-v)*(-math.expm1(-dt/tau))
        if (v<threshold<=z) or (v>threshold>=z):
            q=(threshold-v)/(u-v)
            require(0<=q<1,'Threshold calculation')
            hits.append(t-tau*math.log1p(-q))
        v=z
    return result(dict(crossings=len(hits),first_crossing=hits[0] if hits else None,final_voltage=v),crossing_times=hits)

def propagation(r: '_EDAAny',l: '_EDAAny',g: '_EDAAny',c: '_EDAAny',f: '_EDAAny',length: '_EDAAny',key: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(r=r,g=g,length=length);positive(l=l,c=c,f=f)
    # Products of square roots avoid overflowing complex intermediate z*y.
    z=complex(r,2*math.pi*f*l);y=complex(g,2*math.pi*f*c)
    az,ay=abs(z),abs(y);theta=(math.atan2(z.imag,z.real)+math.atan2(y.imag,y.real))/2
    # Attenuation angle measured from imaginary axis avoids loss at tiny losses.
    delta=(math.atan2(r,z.imag)+math.atan2(g,y.imag))/2
    mag=math.sqrt(az)*math.sqrt(ay)*length
    return result({key:math.sqrt(az)/math.sqrt(ay),'attenuation_np':mag*math.sin(delta),'phase_rad':mag*math.sin(theta)})

def rlgc(r: '_EDAAny',l: '_EDAAny',g: '_EDAAny',c: '_EDAAny',frequency: '_EDAAny',length: '_EDAAny') -> '_EDAAny':
    positive(length=length)
    return propagation(r,l,g,c,frequency,length,'z_magnitude')

def tline(r: '_EDAAny',l: '_EDAAny',g: '_EDAAny',c: '_EDAAny',f: '_EDAAny',length: '_EDAAny') -> '_EDAAny':return propagation(r,l,g,c,f,length,'z0_magnitude')

def drude(einf: '_EDAAny',wp: '_EDAAny',gamma: '_EDAAny',omega: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(einf=einf,wp=wp,omega=omega);nonnegative(gamma=gamma)
    with localcontext() as ctx:
        ctx.prec=100
        e,p,g,w=map(Decimal.from_float,map(float,(einf,wp,gamma,omega)))
        denom=w*w+g*g;re=p*p/denom
        return result(dict(real_epsilon=float(e-re),imag_epsilon=float(-re*g/w)))

def lorentz(einf: '_EDAAny',strength: '_EDAAny',w0: '_EDAAny',gamma: '_EDAAny',omega: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(einf=einf,w0=w0,gamma=gamma,omega=omega);nonnegative(strength=strength)
    # Factor resonance difference before multiplication.
    with localcontext() as ctx:
        ctx.prec=100
        e,s,w,g,o=map(Decimal.from_float,map(float,(einf,strength,w0,gamma,omega)))
        a=(w-o)*(w+o);b=g*o;d=a*a+b*b;f=s*w*w/d
        return result(dict(real_epsilon=float(e+f*a),imag_epsilon=float(-f*b)))

def lognormal(t: '_EDAAny',median: '_EDAAny',sigma: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(t=t,median=median,sigma=sigma)
    x=math.log1p((t-median)/median) if .5*median<t<2*median else math.log(t)-math.log(median)
    return result(dict(survival=float(ndtr(-x/sigma))))

def arrhenius(t: '_EDAAny',tref: '_EDAAny',ea: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(t=t,tref=tref,ea=ea)
    return result(dict(lifetime_ratio=math.exp(ea/K*((tref-t)/t/tref))))

def coffin(strain_amplitude: '_EDAAny',ductility: '_EDAAny',exponent: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(strain_amplitude=strain_amplitude,ductility=ductility);require(exponent<0,'Fatigue exponent')
    return result(dict(cycles=math.exp(-math.log(2)+(math.log(strain_amplitude)-math.log(ductility))/exponent)))

def darveaux(energy: '_EDAAny',a: '_EDAAny',b: '_EDAAny',c: '_EDAAny',d: '_EDAAny',crack_length: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(energy=energy,a=a,c=c,crack_length=crack_length)
    x=math.log(energy)
    return result(dict(cycles=math.exp(math.log(a)+b*x)+math.exp(math.log(crack_length)-math.log(c)-d*x)))

def tsv(radius: '_EDAAny',length: '_EDAAny',resistivity: '_EDAAny',conductivity: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(radius=radius,length=length,resistivity=resistivity,conductivity=conductivity)
    z=math.log(math.pi)+2*math.log(radius)-math.log(length)
    return result(dict(resistance_ohm=math.exp(math.log(resistivity)-z),thermal_conductance_w_k=math.exp(math.log(conductivity)+z)))

def bond(sigma: '_EDAAny',tolerance: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(sigma=sigma,tolerance=tolerance)
    z=math.log(tolerance)-math.log(sigma)
    return result(dict(yield_fraction=1. if z>4 else -math.expm1(-.5*math.exp(2*z))))
