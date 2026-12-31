"""New independent EDA numerical methods; no original solver is called."""
from typing import Any as _EDAAny
import math
from decimal import Decimal,localcontext
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply
from scipy.special import log_ndtr
from ..spec import positive,nonnegative,require,result

Q=1.602176634e-19;K=1.380649e-23;KE=8.617333262145e-5

def energy(field: '_EDAAny',mobility: '_EDAAny',tau: '_EDAAny',lattice: '_EDAAny',initial: '_EDAAny',time: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(mobility=mobility,tau=tau,lattice=lattice,initial=initial);nonnegative(time=time)
    steady=lattice+2*Q*mobility*field**2*tau/(3*K)
    return result(dict(temperature_k=initial+(steady-initial)*(-math.expm1(-time/tau)),steady_k=steady))

def momentum(field: '_EDAAny',charge_mass: '_EDAAny',tau: '_EDAAny',velocity: '_EDAAny',time: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(charge_mass=charge_mass,tau=tau);nonnegative(time=time)
    s=charge_mass*field*tau
    return result(dict(velocity_m_s=velocity+(s-velocity)*(-math.expm1(-time/tau))))

def bte(forward: '_EDAAny',backward: '_EDAAny',speed: '_EDAAny',dx: '_EDAAny',dt: '_EDAAny',tau: '_EDAAny',steps: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(speed=speed,dx=dx,dt=dt,tau=tau);require(len(forward)==len(backward) and 2<=len(forward)<=1000 and min(forward+backward)>=0 and 1<=steps<=10000 and speed*dt/dx<=1,'transport bounds')
    # Conservative semidiscrete upwind generator, exact local collisions and transport together.
    from scipy.sparse import bmat,eye,csr_matrix
    n=len(forward);I=eye(n,format='csr');P=csr_matrix((np.ones(n),(np.arange(n),(np.arange(n)-1)%n)),shape=(n,n))
    q=speed/dx;h=1/(2*tau)
    A=bmat([[q*(P-I)-h*I,h*I],[h*I,q*(P.T-I)-h*I]],format='csr')
    x=expm_multiply(A*(dt*steps),np.r_[forward,backward]);a,b=x[:n],x[n:]
    require(np.min(x)>=-1e-12*max(1.,np.max(x)),'negative transport')
    return result(dict(total=float(a.sum()+b.sum()),forward_mean=float(a.mean())),dict(forward=a,backward=b))

def diffusion(concentration: '_EDAAny',defects: '_EDAAny',d0: '_EDAAny',scale: '_EDAAny',dx: '_EDAAny',dt: '_EDAAny',steps: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(d0=d0,dx=dx,dt=dt);nonnegative(scale=scale);require(2<=len(concentration)==len(defects)<=1000 and min(concentration+defects)>=0 and 1<=steps<=10000,'mesh bounds')
    D=d0*(1+scale*np.array(defects));require(dt*max(D)/dx**2<=.49,'CFL comparison scope')
    f=2/(1/D[:-1]+1/D[1:])/dx**2
    A=diags([f,-np.r_[f,0.]-np.r_[0.,f],f],[-1,0,1],format='csr')
    y=expm_multiply(A*(dt*steps),np.asarray(concentration,float));require(np.min(y)>=-1e-12,'negative concentration')
    return result(dict(total_dose=math.fsum(y)*dx,minimum=float(y.min())),dict(concentration=y))

def collision(mass_ion: '_EDAAny',mass_target: '_EDAAny',energy: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(mass_ion=mass_ion,mass_target=mass_target,energy=energy)
    r=min(mass_ion,mass_target)/max(mass_ion,mass_target);target=energy*(4*r/(1+r)**2)
    ion=energy*((mass_ion-mass_target)/max(mass_ion,mass_target)/(1+r))**2
    return result(dict(target_energy_ev=target,ion_energy_ev=ion,energy_error_ev=abs(math.fsum([target,ion,-energy]))))

def cluster(initial: '_EDAAny',rate: '_EDAAny',time: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(initial=initial,rate=rate,time=time);x=2*rate*initial*time
    active=initial/(1+x);cluster=(initial*.5)*(x/(1+x)) if math.isfinite(x) else initial*.5
    return result(dict(active_m3=active,cluster_m3=cluster,conserved_atoms_m3=initial))

def conformal(width: '_EDAAny',depth: '_EDAAny',height: '_EDAAny',thickness: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(width=width,depth=depth,height=height);nonnegative(thickness=thickness)
    # Direct Steiner shell volume, avoiding subtraction of full solid volumes.
    v=math.fsum([2*thickness*width*depth,2*thickness*width*height,2*thickness*depth*height,math.pi*(width+depth+height)*thickness**2,4*math.pi*thickness**3/3])
    return result(dict(outer_width_m=width+2*thickness,coating_volume_m3=v,outer_depth_m=depth+2*thickness,outer_height_m=height+2*thickness))

def directional(rate: '_EDAAny',time: '_EDAAny',angle_deg: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(rate=rate,time=time);require(0<=angle_deg<=180,'angle bounds')
    return result(dict(thickness_m=rate*time*max(0.,math.sin(math.radians(90-angle_deg)))))

def sputter(normal_rate: '_EDAAny',time: '_EDAAny',angle_deg: '_EDAAny',exponent: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(normal_rate=normal_rate,time=time);positive(exponent=exponent);require(0<=angle_deg<=180,'angle bounds')
    return result(dict(thickness_m=normal_rate*time*max(0.,math.sin(math.radians(90-angle_deg)))**exponent))

def remaining(initial: '_EDAAny',*factors: '_EDAAny') -> 'float':
    # Extended precision multiply-subtract, exact binary64 inputs.
    with localcontext() as c:
        c.prec=100;d=Decimal(1)
        for x in factors:d*=Decimal(x)
        return float(max(Decimal(0),Decimal(initial)-d))

def wet_etch(rate: '_EDAAny',time: '_EDAAny',initial: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(rate=rate,time=time,initial=initial)
    return result(dict(remaining_m=remaining(initial,rate,time),undercut_m=rate*time))

def plasma_etch(vertical_rate: '_EDAAny',lateral_rate: '_EDAAny',time: '_EDAAny',initial: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(vertical_rate=vertical_rate,lateral_rate=lateral_rate,time=time,initial=initial)
    return result(dict(remaining_m=remaining(initial,vertical_rate,time),undercut_m=lateral_rate*time))

def cmp(k: '_EDAAny',pressure: '_EDAAny',speed: '_EDAAny',time: '_EDAAny',initial: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(k=k,pressure=pressure,speed=speed,time=time,initial=initial)
    return result(dict(remaining_m=remaining(initial,k,pressure,speed,time)))

def interval_normal(lo: '_EDAAny',hi: '_EDAAny') -> '_EDAAny':
    require(lo<hi,'interval bounds')
    if lo>0:lo,hi=-hi,-lo
    if hi<=0:
        a,b=float(log_ndtr(hi)),float(log_ndtr(lo));return math.exp(a)*(-math.expm1(b-a))
    from scipy.special import ndtr
    return float(ndtr(hi)-ndtr(lo))

def cd_yield(mean: '_EDAAny',sigma: '_EDAAny',lower: '_EDAAny',upper: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(mean=mean,sigma=sigma);require(0<lower<upper,'spec bounds')
    return result(dict(yield_fraction=interval_normal((lower-mean)/sigma,(upper-mean)/sigma)))

def schottky(area: '_EDAAny',richardson: '_EDAAny',barrier_ev: '_EDAAny',temperature: '_EDAAny',ideality: '_EDAAny',voltage: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(area=area,richardson=richardson,barrier_ev=barrier_ev,temperature=temperature,ideality=ideality)
    vt=KE*temperature;v=voltage/(ideality*vt);require(v<100,'bias bounds')
    log_sat=math.fsum([math.log(area),math.log(richardson),2*math.log(temperature),-barrier_ev/vt])
    sat=math.exp(log_sat);u=math.expm1(v)
    cur=math.copysign(math.exp(log_sat+math.log(abs(u))),u) if u else 0.
    return result(dict(current_a=cur,saturation_a=sat))

def weighted_wire(points: '_EDAAny',gamma: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(gamma=gamma);a=np.asarray(points,float);require(a.ndim==2 and a.shape[1]==2 and 1<=len(a)<=10000,'pin bounds')
    a=a-a[0];p=np.exp((a-a.max(axis=0))/gamma);m=np.exp((a.min(axis=0)-a)/gamma)
    return result(dict(smooth_wirelength=float(np.sum((a*p).sum(axis=0)/p.sum(axis=0)-(a*m).sum(axis=0)/m.sum(axis=0)))))

def uncertainty(sigmas: '_EDAAny',deterministic: '_EDAAny',multiplier: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(deterministic=deterministic,multiplier=multiplier);require(1<=len(sigmas)<=1000 and min(sigmas)>=0,'jitter bounds')
    return result(dict(uncertainty_ns=deterministic+multiplier*math.hypot(*sigmas)))

def elmore(resistances: '_EDAAny',capacitances: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(resistances)==len(capacitances)<=10000 and min(resistances+capacitances)>=0,'ladder bounds')
    # O(n) reverse accumulation, with compensated accumulation.
    c=0.;err=0.;terms=[]
    for r,z in zip(reversed(resistances),reversed(capacitances)):
        y=z-err;t=c+y;err=(t-c)-y;c=t;terms.append(r*c)
    return result(dict(delay_s=math.fsum(terms)))

def sta_rc(resistances: '_EDAAny',capacitances: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(resistances)==len(capacitances)<=10000 and min(resistances+capacitances)>=0,'ladder bounds')
    # Independent forward Elmore coefficient assembly: each capacitor sees the upstream R sum.
    prefix=np.cumsum(np.asarray(resistances,dtype=np.longdouble));d=np.sum(prefix*np.asarray(capacitances,dtype=np.longdouble),dtype=np.longdouble)
    return result(dict(delay_s=float(d)))

def ocv(delays: '_EDAAny',early: '_EDAAny',late: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(early=early,late=late);require(early<=late and 1<=len(delays)<=10000 and min(delays)>=0,'derating bounds')
    return result(dict(early_ns=early*math.fsum(delays),late_ns=late*math.fsum(delays)))

def ssta(means: '_EDAAny',sigmas: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(means)==len(sigmas)>0 and min(sigmas)>=0,'path bound')
    return result(dict(mean_ns=math.fsum(means),sigma_ns=math.hypot(*sigmas)))

def clock_gating(capacitance: '_EDAAny',overhead_cap: '_EDAAny',voltage: '_EDAAny',frequency: '_EDAAny',active_fraction: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(capacitance=capacitance,overhead_cap=overhead_cap,voltage=voltage,frequency=frequency);require(0<=active_fraction<=1,'duty fraction')
    with localcontext() as c:
        c.prec=80;net=(Decimal(capacitance)*(1-Decimal(active_fraction))-Decimal(overhead_cap))*Decimal(voltage)**2*Decimal(frequency)
    original=capacitance*voltage**2*frequency;gated=(capacitance*active_fraction+overhead_cap)*voltage**2*frequency
    return result(dict(saved_w=float(net),original_w=original,gated_w=gated))

def mutual(c1: '_EDAAny',c2: '_EDAAny',mutual: '_EDAAny',v1: '_EDAAny',v2: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(c1=c1,c2=c2,mutual=mutual)
    # Branch-energy decomposition rather than quadratic-form cancellation.
    d=v1-v2;C=np.array([[c1+mutual,-mutual],[-mutual,c2+mutual]]);charge=[math.fsum([c1*v1,mutual*d]),math.fsum([c2*v2,-mutual*d])]
    return result(dict(energy_j=.5*math.fsum([c1*v1*v1,c2*v2*v2,mutual*d*d])),matrix=C,charge=charge)

def coupled_mode(kappa: '_EDAAny',length: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(kappa=kappa,length=length);z=kappa*length
    return result(dict(coupled_power=math.sin(z)**2,through_power=math.cos(z)**2))

def thermal_rc(r: '_EDAAny',c: '_EDAAny',power: '_EDAAny',ambient: '_EDAAny',time: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(r=r,c=c,ambient=ambient);nonnegative(power=power,time=time)
    return result(dict(temperature_k=ambient+power*r*(-math.expm1(-time/(r*c)))))

def miner(cycles: '_EDAAny',lives: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(cycles)==len(lives)<=10000 and min(cycles)>=0 and min(lives)>0,'fatigue bins')
    from fractions import Fraction
    d=sum((Fraction(a)/Fraction(b) for a,b in zip(cycles,lives)),Fraction(0));return result(dict(damage=float(d),failed=d>=1))

def miner2(cycles: '_EDAAny',allowable: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(cycles)==len(allowable)<=10000 and min(cycles)>=0 and min(allowable)>0,'fatigue bins')
    # Extended precision dot against inverse fatigue life, independent vector reduction.
    with localcontext() as ctx:
        ctx.prec=90;d=sum((Decimal(a)/Decimal(b) for a,b in zip(cycles,allowable)),Decimal(0))
        # exact rational classification extremely near the decision boundary
        if abs(d-1)<Decimal('1e-70'):
            from fractions import Fraction
            criterion=sum((Fraction(a)/Fraction(b) for a,b in zip(cycles,allowable)),Fraction(0))>=1
        else:criterion=d>=1
    return result(dict(damage=float(d),criterion_reached=criterion))

def sdf(point: '_EDAAny',half_extent: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(point)==len(half_extent)==3 and min(half_extent)>0,'box bounds')
    q=[abs(p)-h for p,h in zip(point,half_extent)]
    return result(dict(distance_m=math.hypot(*(max(v,0.) for v in q))+min(max(q),0.)))

def stack_dielectric(thicknesses: '_EDAAny',epsilon_r: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(thicknesses)==len(epsilon_r)<=100 and min(thicknesses)>0 and min(epsilon_r)>0,'layer bounds')
    scale=max(thicknesses);weights=[x/scale for x in thicknesses]
    return result(dict(effective_epsilon=math.fsum(weights)/math.fsum(t/e for t,e in zip(weights,epsilon_r))))

def composite(thicknesses: '_EDAAny',conductivities: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(thicknesses)==len(conductivities)>0 and min(thicknesses+conductivities)>0,'layer bounds')
    scale=max(thicknesses);w=[x/scale for x in thicknesses];t=math.fsum(w);return result(dict(k_through=t/math.fsum(a/b for a,b in zip(w,conductivities)),k_in_plane=math.fsum(a*b for a,b in zip(w,conductivities))/t))
