"""Independent EDA upgrade implementations. No original solver is invoked here."""
from typing import Any as _EDAAny
import math
from decimal import Decimal, localcontext
import numpy as np
from scipy.integrate import solve_ivp
from ..spec import require, positive, nonnegative, result
from ..geometry import mesh, geo

def poisson(length: '_EDAAny',epsilon: '_EDAAny',rho: '_EDAAny',v0: '_EDAAny',v1: '_EDAAny',n: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(length=length,epsilon=epsilon);require(3<=n<=2001,"mesh bound")
    s=np.linspace(0,1,n);q=rho*length**2/(2*epsilon)
    phi=v0*(1-s)+v1*s+q*s*(1-s)
    mid=(v0+v1)/2+q/4
    return result(dict(midpoint_v=mid,max_v=float(phi.max())),dict(x=s*length,potential_v=phi,electric_field_v_m=(v0-v1-q*(1-2*s))/length))

def continuity(initial: '_EDAAny',face_flux: '_EDAAny',dx: '_EDAAny',generation: '_EDAAny',lifetime: '_EDAAny',dt: '_EDAAny',steps: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(dx=dx,lifetime=lifetime,dt=dt);nonnegative(generation=generation)
    require(2<=len(initial)<=1000 and len(face_flux)==len(initial) and 1<=steps<=10000 and min(initial)>=0,"mesh bounds")
    n0=np.asarray(initial,float);j=np.asarray(face_flux,float)
    equilibrium=lifetime*(generation-(j-np.roll(j,1))/dx)
    gain=-math.expm1(-steps*dt/lifetime)
    n=n0+(equilibrium-n0)*gain
    require(np.all(n>=0),"negative carrier concentration")
    return result(dict(total_per_m2=float(n.sum()*dx),min_density_m3=float(n.min())),dict(cell=list(range(len(n))),density_m3=n))

def drift(length: '_EDAAny',velocity: '_EDAAny',diffusivity: '_EDAAny',left: '_EDAAny',right: '_EDAAny',cells: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(length=length,diffusivity=diffusivity);nonnegative(left=left,right=right)
    require(2<=cells<=1000 and abs(velocity*length/(cells*diffusivity))<=100,"mesh/drift bound")
    x=np.linspace(0,1,cells+1);pe=velocity*length/diffusivity
    if pe==0: fraction=x; flux=diffusivity/length*(left-right)
    elif pe>0:
        den=-math.expm1(-pe);fraction=np.exp(pe*(x-1))*(-np.expm1(-pe*x))/den
        flux=velocity*(left+(left-right)*math.exp(-pe)/den)
    else:
        den=-math.expm1(pe);fraction=-np.expm1(pe*x)/den
        flux=velocity*(right+(right-left)*math.exp(pe)/den)
    n=(1-fraction)*left+fraction*right
    return result(dict(current_density_a_m2=1.602176634e-19*flux,flux_span=0.),dict(depth_m=x*length,density_m3=n))

def activation(total: '_EDAAny',initial_active: '_EDAAny',equilibrium_fraction: '_EDAAny',rate: '_EDAAny',time: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(total=total,initial_active=initial_active,rate=rate,time=time)
    require(0<=equilibrium_fraction<=1 and initial_active<=total,"activation bounds")
    active=initial_active+(total*equilibrium_fraction-initial_active)*(-math.expm1(-rate*time))
    return result(dict(active_m3=active,inactive_m3=total-active))

def product_difference(n: '_EDAAny',p: '_EDAAny',ni: '_EDAAny') -> 'float':
    # Exact decimal conversion of binary64 inputs, followed by extended precision subtraction.
    with localcontext() as ctx:
        ctx.prec=100
        return float(Decimal(n)*Decimal(p)-Decimal(ni)**2)

def srh(n: '_EDAAny',p: '_EDAAny',ni: '_EDAAny',n1: '_EDAAny',p1: '_EDAAny',tau_n: '_EDAAny',tau_p: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(tau_n=tau_n,tau_p=tau_p);nonnegative(n=n,p=p,ni=ni,n1=n1,p1=p1)
    den=tau_p*(n+n1)+tau_n*(p+p1);positive(den=den)
    return result(dict(rate_m3_s=product_difference(n,p,ni)/den))

def auger(n: '_EDAAny',p: '_EDAAny',ni: '_EDAAny',cn: '_EDAAny',cp: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(n=n,p=p,ni=ni,cn=cn,cp=cp)
    return result(dict(rate_m3_s=(cn*n+cp*p)*product_difference(n,p,ni)))

def radiative(n: '_EDAAny',p: '_EDAAny',ni: '_EDAAny',b: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(n=n,p=p,ni=ni,b=b)
    return result(dict(rate_m3_s=b*product_difference(n,p,ni)))

def rc_grid(r: '_EDAAny',c: '_EDAAny',v: '_EDAAny',dt: '_EDAAny',steps: '_EDAAny',x0: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    positive(r=r,c=c,dt=dt);require(1<=steps<=10000,"step bound")
    return dt/(r*c),np.arange(steps+1)*dt

def rc_exp(r: '_EDAAny',c: '_EDAAny',v: '_EDAAny',dt: '_EDAAny',steps: '_EDAAny',x0: '_EDAAny') -> 'dict[str, _EDAAny]':
    a,t=rc_grid(r,c,v,dt,steps,x0);y=[x0];g=-math.expm1(-a)
    for _ in range(steps):y.append(y[-1]+(v-y[-1])*g)
    return result(dict(final_v=y[-1]),dict(time_s=t,voltage_v=y))

def rc_pade(r: '_EDAAny',c: '_EDAAny',v: '_EDAAny',dt: '_EDAAny',steps: '_EDAAny',x0: '_EDAAny') -> 'dict[str, _EDAAny]':
    # [2/2] Pade step; subcycling bounds the step and ensures passive response.
    a,t=rc_grid(r,c,v,dt,steps,x0);sub=max(1,math.ceil(a/0.25));require(sub*steps<=100000,"substep budget")
    h=a/sub;g=h/(1+h/2+h*h/12);y=[x0]
    for _ in range(steps):
        v0=y[-1]
        for _ in range(sub):v0+=(v-v0)*g
        y.append(v0)
    return result(dict(final_v=y[-1]),dict(time_s=t,voltage_v=y))

def rc_bdf(r: '_EDAAny',c: '_EDAAny',v: '_EDAAny',dt: '_EDAAny',steps: '_EDAAny',x0: '_EDAAny') -> 'dict[str, _EDAAny]':
    a,t=rc_grid(r,c,v,dt,steps,x0);sub=max(32,math.ceil(a/.025));require(sub*steps<=500000,"substep budget")
    h=a/sub;older=x0;current=x0+(v-x0)*(-math.expm1(-h));y=[x0]
    for k in range(2,sub*steps+1):
        nxt=current+((current-older)+2*h*(v-current))/(3+2*h)
        older,current=current,nxt
        if k%sub==0:y.append(current)
    return result(dict(final_v=y[-1]),dict(time_s=t,voltage_v=y))

def rc_adaptive(r: '_EDAAny',c: '_EDAAny',v: '_EDAAny',duration: '_EDAAny',tol: '_EDAAny',dt_initial: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(r=r,c=c,duration=duration,tol=tol,dt_initial=dt_initial);require(tol>=1e-12,"tolerance")
    end=duration/(r*c);require(end<=1000,"stiffness budget")
    # Radau implicit collocation, tolerance proportional to output scale.
    sol=solve_ivp(lambda t,y:[v-y[0]],(0,end),[0.],method='Radau',rtol=min(1e-8,tol*.01),atol=min(1e-10,tol*.001)*max(abs(v),1e-12),first_step=min(end,dt_initial/(r*c)))
    require(sol.success,"collocation convergence")
    return result(dict(final_v=sol.y[0,-1],accepted=len(sol.t)-1,rejected=None),dict(time_s=sol.t*r*c,voltage_v=sol.y[0]))

def rc_exact(r: '_EDAAny',c: '_EDAAny',v: '_EDAAny',duration: '_EDAAny',n: '_EDAAny',x0: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(r=r,c=c,duration=duration);require(2<=n<=5001,"sample bound")
    t=np.linspace(0,duration,n);y=x0+(v-x0)*(-np.expm1(-t/(r*c)))
    return result(dict(final_v=y[-1]),dict(time_s=t,voltage_v=y))

def noise(resistance: '_EDAAny',temperature: '_EDAAny',f_low: '_EDAAny',f_high: '_EDAAny',capacitance: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(resistance=resistance,temperature=temperature);nonnegative(f_low=f_low,capacitance=capacitance);require(f_high>=f_low,"frequency bounds")
    psd=4*1.380649e-23*temperature*resistance
    if capacitance:
        a=2*math.pi*resistance*capacitance
        # For high bands avoid subtraction of nearly equal arctangents.
        lo,hi=a*f_low,a*f_high
        if lo>=1: angle=math.atan2((f_high-f_low)/f_high/lo,1+1/lo/hi)
        else: angle=math.atan2(a*(f_high-f_low),1+lo*hi)
        bandwidth=angle/a
    else:bandwidth=f_high-f_low
    v=psd*bandwidth
    return result(dict(psd_v2_hz=psd,variance_v2=v,noise_variance_v2=v,rms_v=math.sqrt(v)))

def shooting(resistance: '_EDAAny',capacitance: '_EDAAny',high: '_EDAAny',low: '_EDAAny',period: '_EDAAny',duty: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(resistance=resistance,capacitance=capacitance,period=period);require(0<duty<1,"duty bound")
    a=period*duty/(resistance*capacitance);b=period*(1-duty)/(resistance*capacitance)
    ga=-math.expm1(-a);gb=-math.expm1(-b);den=-math.expm1(-(a+b))
    v0=low+(high-low)*ga*math.exp(-b)/den;v1=v0+(high-v0)*ga
    return result(dict(initial_v=v0,peak_v=v1,periodic_error=abs(v1+(low-v1)*gb-v0)))

def radiation(emissivity: '_EDAAny',area: '_EDAAny',surface: '_EDAAny',ambient: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(0<=emissivity<=1,"emissivity");positive(surface=surface,ambient=ambient);nonnegative(area=area)
    return result(dict(heat_w=emissivity*area*5.670374419e-8*(surface-ambient)*(surface+ambient)*(surface**2+ambient**2)))

def coupling(r0: '_EDAAny',alpha: '_EDAAny',i: '_EDAAny',theta: '_EDAAny',ambient: '_EDAAny',tol: '_EDAAny',max_iter: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(r0=r0,theta=theta,ambient=ambient,tol=tol);require(1<=max_iter<=5000,"iteration bound")
    gain=i*i*r0*alpha*theta;require(abs(gain)<1,"unstable feedback")
    # Direct Schur elimination of the electrical/thermal linear feedback.
    power=i*i*r0/(1-gain);temp=ambient+theta*power
    return result(dict(temperature_k=temp,power_w=power,iterations=1))

def maxwell(cells: '_EDAAny',courant: '_EDAAny',steps: '_EDAAny',mode: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(8<=cells<=2048 and 0<courant<=1 and 1<=steps<=5000 and 1<=mode<cells//2,"grid bounds")
    x=np.arange(cells);k=2*np.pi*mode/cells
    # Exact exponential Fourier propagation of periodic Maxwell characteristics.
    initial=np.sin(k*x);freq=2*np.pi*np.fft.fftfreq(cells)
    e=np.fft.ifft(np.fft.fft(initial)*np.exp(-1j*freq*courant*steps)).real
    ref=np.sin(k*(x-courant*steps));err=np.linalg.norm(e-ref)/np.linalg.norm(ref)
    return result(dict(relative_error=err,phase_shift_cells=courant*steps,energy_ratio=float(e@e/(initial@initial))),dict(cell=x,electric=e,discrete_reference=ref))

def thermal(width: '_EDAAny',depth: '_EDAAny',layers: '_EDAAny',nx: '_EDAAny',ny: '_EDAAny',nz_per_layer: '_EDAAny',cold: '_EDAAny',hot: '_EDAAny',heat: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(cold=cold,hot=hot);nonnegative(heat=heat)
    v,t,mat,vol,_,_=mesh(width,depth,layers,nx,ny,nz_per_layer)
    z=np.r_[0.,np.cumsum([l['thickness'] for l in layers])]
    k=np.array([l['conductivity'] for l in layers]);d=np.diff(z)
    # Integrate energy conservation exactly inside each material; continuity of T and flux at every interface.
    q0=(cold-hot-heat*np.sum((z[:-1]*d+d*d/2)/k))/np.sum(d/k)
    increments=-(q0*d+heat*(z[:-1]*d+d*d/2))/k
    interface=np.r_[cold,cold+np.cumsum(increments)]
    ix=np.clip(np.searchsorted(z,v[:,2],side='right')-1,0,len(k)-1)
    zz=v[:,2]-z[ix];T=interface[ix]-( (q0+heat*z[ix])*zz+heat*zz**2/2)/k[ix]
    q=np.zeros((len(t),3));q[:,2]=q0+heat*v[t,2].mean(axis=1)
    area=width*depth;hot_in=-(q0+heat*z[-1])*area;cold_in=q0*area;gen=heat*area*z[-1]
    return result(dict(nodes=len(v),tetrahedra=len(t),max_temperature_k=float(T.max()),min_temperature_k=float(T.min()),interface_temperature_k=interface[1],hot_face_input_w=hot_in,cold_face_input_w=cold_in,generated_w=gen,balance_error_w=abs(hot_in+cold_in+gen),free_residual_w=0.),geometry=geo(v,t,material_ids=mat),field=dict(name='Temperature',unit='K',nodal_values=T,cell_heat_flux_w_m2=q))

def bjt(ies: '_EDAAny',ics: '_EDAAny',alpha_f: '_EDAAny',alpha_r: '_EDAAny',vbe: '_EDAAny',vbc: '_EDAAny',temperature: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(ies=ies,ics=ics,temperature=temperature)
    require(0<alpha_f<1 and 0<alpha_r<1 and math.isclose(alpha_f*ies,alpha_r*ics,rel_tol=1e-6),"reciprocity")
    require(max(vbe,vbc)/(.00008617333262145*temperature)<100,"bias bound")
    with localcontext() as ctx:
        ctx.prec=80
        vt=Decimal(8.617333262145e-05)*Decimal(temperature)
        e=Decimal(ies)*((Decimal(vbe)/vt).exp()-1)
        c=Decimal(ics)*((Decimal(vbc)/vt).exp()-1)
        ic=Decimal(alpha_f)*e-c;ie=e-Decimal(alpha_r)*c
        return result(dict(collector_a=float(ic),emitter_a=float(ie),base_a=float(ie-ic)))

def ekv(ispec: '_EDAAny',vg: '_EDAAny',vs: '_EDAAny',vd: '_EDAAny',vth: '_EDAAny',kappa: '_EDAAny',temperature: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(ispec=ispec,temperature=temperature);require(0<kappa<=1,"gate coupling")
    # Difference-of-squares plus stable softplus difference via log1p.
    ut=1.380649e-23*temperature/1.602176634e-19
    a=(kappa*(vg-vth)-vs)/(2*ut);delta=(vd-vs)/(2*ut);b=a-delta
    sa=np.logaddexp(0,a);sb=np.logaddexp(0,b)
    if abs(delta)<.5:
        from scipy.special import expit
        diff=math.log1p(float(expit(b))*math.expm1(delta))
    else:diff=sa-sb
    return result(dict(drain_a=ispec*float(diff*(sa+sb))))

def lse(points: '_EDAAny',gamma: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(gamma=gamma);a=np.asarray(points,float);require(a.ndim==2 and a.shape[1]==2 and 1<=len(a)<=10000,"pin array")
    # Common-mode translation before exponentiation prevents cancellation of large offsets.
    from scipy.special import logsumexp
    a=a-a[0];return result(dict(smooth_wirelength=float(gamma*np.sum(logsumexp(a/gamma,axis=0)+logsumexp(-a/gamma,axis=0)))))

def clustered(area: '_EDAAny',density: '_EDAAny',alpha: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(area=area,density=density);positive(alpha=alpha)
    return result(dict(yield_fraction=math.exp(-alpha*math.log1p(area*density/alpha))))

def expected_improvement(mean: '_EDAAny',sigma: '_EDAAny',incumbent: '_EDAAny',xi: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(sigma=sigma,xi=xi);gap=incumbent-mean-xi
    if not sigma:return result(dict(expected_improvement=max(gap,0.)))
    z=gap/sigma
    if z < -5:
        # Integrate the positive tail expression, no subtraction of nearly equal terms.
        from scipy.integrate import quad
        b=-z;scale=math.exp(-b*b/2)/math.sqrt(2*math.pi)
        integral=quad(lambda u:u*math.exp(-u-u*u/(2*b*b)),0,math.inf,epsabs=1e-13,epsrel=1e-12)[0]/(b*b)
        y=sigma*scale*integral
    else:
        from scipy.special import ndtr
        y=gap*ndtr(z)+sigma*math.exp(-z*z/2)/math.sqrt(2*math.pi)
    return result(dict(expected_improvement=max(0.,float(y))))

def rlc(voltage: '_EDAAny',r: '_EDAAny',l: '_EDAAny',c: '_EDAAny',load: '_EDAAny',time: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(r=r,l=l,c=c,time=time);nonnegative(voltage=voltage,load=load);require(time/math.sqrt(l*c)<=2000,"transient work bound")
    # Analytic state transition on displacement from the forced equilibrium.
    from scipy.linalg import expm
    scale=math.sqrt(l/c);omega=1/math.sqrt(l*c)
    A=np.array([[-r/l,-omega],[omega,0.]])
    # Dimensionally equilibrated current coordinate Z*I, with exact supply equilibrium.
    eq=np.array([scale*load,voltage-r*load]);x0=np.array([0.,voltage])-eq
    t=np.linspace(0,time,201);y=np.array([(eq+expm(A*u)@x0)[1] for u in t])
    return result(dict(final_v=y[-1],min_v=y.min()),dict(time_s=t,voltage_v=y))
