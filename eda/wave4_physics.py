"""Bounded physical kernels; coefficients are inputs, not calibrated process data."""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.special import expit
from .spec import model, require, positive, nonnegative, result
Q=1.602176634e-19
K=1.380649e-23
@model("D01-F04","Lumped carrier energy balance","Uniform carrier gas, constant electric heating and energy relaxation","SI",dict(field=0.,mobility=.1,tau=1e-12,lattice=300.,initial=600.,time=1e-12),dict(temperature_k=300+300/math.e))
def energy(field: 'float',mobility: 'float',tau: 'float',lattice: 'float',initial: 'float',time: 'float') -> 'dict[str, _EDAAny]':
    positive(mobility=mobility,tau=tau,lattice=lattice,initial=initial);nonnegative(time=time)
    steady=lattice+2*Q*mobility*field**2*tau/(3*K)
    return result(dict(temperature_k=steady+(initial-steady)*math.exp(-time/tau),steady_k=steady))
@model("D01-F05","Uniform hydrodynamic momentum relaxation","Spatially uniform carrier momentum ODE, no pressure gradient or full coupled energy PDE","SI",dict(field=0.,charge_mass=1e11,tau=1e-12,velocity=1000.,time=1e-12),dict(velocity_m_s=1000/math.e))
def momentum(field: 'float',charge_mass: 'float',tau: 'float',velocity: 'float',time: 'float') -> 'dict[str, _EDAAny]':
    positive(charge_mass=charge_mass,tau=tau);nonnegative(time=time)
    steady=charge_mass*field*tau
    return result(dict(velocity_m_s=steady+(velocity-steady)*math.exp(-time/tau)))
@model("D01-F06","Discrete-velocity relaxation BTE","Two velocity states in periodic 1D domain, conservative upwind transport and exact local collision relaxation","SI",dict(forward=[2.,2.,2.],backward=[0.,0.,0.],speed=1.,dx=1.,dt=.1,tau=.2,steps=2),dict(total=6.,forward_mean=1+math.exp(-1)))
def bte(forward: 'list[_EDAAny]',backward: 'list[_EDAAny]',speed: 'float',dx: 'float',dt: 'float',tau: 'float',steps: 'int') -> 'dict[str, _EDAAny]':
    positive(speed=speed,dx=dx,dt=dt,tau=tau);require(len(forward)==len(backward) and 2<=len(forward)<=1000 and min(forward+backward)>=0 and 1<=steps<=10000,"BTE grid");c=speed*dt/dx;require(c<=1,"CFL limit")
    a,b=np.array(forward),np.array(backward)
    for i in range(steps):
        a,b=(1-c)*a+c*np.roll(a,1),(1-c)*b+c*np.roll(b,-1)
        mean=(a+b)/2;delta=(a-b)/2*math.exp(-dt/tau);a,b=mean+delta,mean-delta
    return result(dict(total=sum(a+b),forward_mean=np.mean(a)),dict(forward=a,backward=b))
@model("D01-F07","Monte Carlo free-flight transport","Seeded ballistic flights with exponential scattering time; zero-field mean displacement is checked, no scattering table","SI",dict(particles=10000,tau=1e-12,speed=0.,seed=11),dict(mean_displacement_m=0.))
def free_flight(particles: 'int',tau: 'float',speed: 'float',seed: 'int') -> 'dict[str, _EDAAny]':
    positive(tau=tau);nonnegative(speed=speed);require(1<=particles<=100000,"Particle bound")
    t=np.random.default_rng(seed).exponential(tau,particles);return result(dict(mean_displacement_m=np.mean(t*speed),mean_time_s=np.mean(t),standard_error_m=np.std(t*speed)/math.sqrt(particles)))
@model("D01-F10","Single-level coherent NEGF","Wide-band single resonant level, analytical retarded Green function and two-terminal transmission","eV",dict(energy=0.,level=0.,left_gamma=.1,right_gamma=.1),dict(transmission=1.))
def negf(energy: 'float',level: 'float',left_gamma: 'float',right_gamma: 'float') -> 'dict[str, _EDAAny]':
    positive(left_gamma=left_gamma,right_gamma=right_gamma)
    return result(dict(transmission=left_gamma*right_gamma/((energy-level)**2+(left_gamma+right_gamma)**2/4)))
@model("D01-F16","Local band-to-band tunneling rate","Parameterized Kane-type field power law; no nonlocal tunneling or calibration","SI",dict(a=2.,b=1.,power=2.,field=1.),dict(rate=2/math.e))
def btbt(a: 'float',b: 'float',power: 'float',field: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(a=a,b=b);positive(power=power);e=abs(field)
    return result(dict(rate=a*e**power*math.exp(-b/e) if e else 0.))
@model("D01-F23","Logarithmic empirical bandgap narrowing","Supplied log-density interpolation; not a calibrated material deck","eV",dict(doping=1e24,reference_density=1e23,coefficient=.01),dict(delta_gap_ev=.01*math.log(10)))
def bgn(doping: 'float',reference_density: 'float',coefficient: 'float') -> 'dict[str, _EDAAny]':
    positive(reference_density=reference_density);nonnegative(doping=doping,coefficient=coefficient)
    return result(dict(delta_gap_ev=coefficient*math.log(max(doping/reference_density,1.))))
@model("D01-F25","Uniform avalanche multiplication","Single-carrier constant ionization coefficient, neglects feedback and field redistribution","SI",dict(alpha=2e5,length=5e-6,initial=1e-6),dict(current_a=1e-6*math.e))
def avalanche(alpha: 'float',length: 'float',initial: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(alpha=alpha,length=length,initial=initial);require(alpha*length<100,"Multiplication range")
    return result(dict(current_a=initial*math.exp(alpha*length),multiplication=math.exp(alpha*length)))
@model("D02-F03","Defect-assisted diffusion","1D no-flux finite volume diffusion with supplied fixed defect enhancement","SI",dict(concentration=[2.,3.,1.],defects=[1.,2.,1.],d0=.1,scale=.2,dx=1.,dt=.1,steps=10),dict(total_dose=6.))
def defect_diffusion(concentration: 'list[_EDAAny]',defects: 'list[_EDAAny]',d0: 'float',scale: 'float',dx: 'float',dt: 'float',steps: 'int') -> 'dict[str, _EDAAny]':
    positive(d0=d0,dx=dx,dt=dt);nonnegative(scale=scale);require(2<=len(concentration)==len(defects)<=1000 and min(concentration+defects)>=0 and 1<=steps<=10000,"Diffusion inputs")
    c=np.array(concentration);d=d0*(1+scale*np.array(defects));require(dt*max(d)/dx**2<=.49,"CFL");faces=2*d[:-1]*d[1:]/(d[:-1]+d[1:]);c=c.astype(float)
    for _ in range(steps):c+=dt*np.diff(np.r_[0.,faces*np.diff(c)/dx,0.])/dx
    return result(dict(total_dose=sum(c)*dx,minimum=min(c)),dict(concentration=c))
@model("D02-F09","Thin oxide growth correction","Deal-Grove with exponentially enhanced initial surface reaction, integrate one planar interface","SI",dict(a=1.,b=2.,enhancement=0.,scale=1.,initial=0.,time=1.),dict(thickness_m=1.))
def thin_oxide(a: 'float',b: 'float',enhancement: 'float',scale: 'float',initial: 'float',time: 'float') -> 'dict[str, _EDAAny]':
    positive(a=a,b=b,scale=scale);nonnegative(enhancement=enhancement,initial=initial,time=time)
    if not time:return result(dict(thickness_m=initial))
    y=solve_ivp(lambda t,x:[b*(1+enhancement*math.exp(-x[0]/scale))/(2*x[0]+a)],[0,time],[initial],rtol=1e-10,atol=1e-12)
    require(y.success,"Oxide solver failed");return result(dict(thickness_m=y.y[0,-1]))
@model("D02-F14","Conformal planar coating offset","Exact outward coating of rectangular box on all faces; rounded corners, no deposition shadowing","SI",dict(width=1.,depth=1.,height=1.,thickness=.1),dict(outer_width_m=1.2))
def conformal(width: 'float',depth: 'float',height: 'float',thickness: 'float') -> 'dict[str, _EDAAny]':
    positive(width=width,depth=depth,height=height);nonnegative(thickness=thickness)
    volume=width*depth*height+2*(width*depth+width*height+depth*height)*thickness+math.pi*(width+depth+height)*thickness**2+4*math.pi*thickness**3/3
    return result(dict(outer_width_m=width+2*thickness,coating_volume_m3=volume-width*depth*height,outer_depth_m=depth+2*thickness,outer_height_m=height+2*thickness))
@model("D02-F15","Directional planar deposition","Cosine projection on a single exposed planar facet","SI",dict(rate=1e-9,time=10.,angle_deg=60.),dict(thickness_m=5e-9),atol=1e-14)
def directional(rate: 'float',time: 'float',angle_deg: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(rate=rate,time=time);require(0<=angle_deg<=180,"Facet angle")
    return result(dict(thickness_m=rate*time*max(0.,math.cos(math.radians(angle_deg)))))
@model("D02-F16","Sputter angular flux","Cosine-power angular distribution incident on a planar facet","SI",dict(normal_rate=1e-9,time=10.,angle_deg=60.,exponent=2.),dict(thickness_m=2.5e-9),atol=1e-14)
def sputter(normal_rate: 'float',time: 'float',angle_deg: 'float',exponent: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(normal_rate=normal_rate,time=time);positive(exponent=exponent);require(0<=angle_deg<=180,"Facet angle")
    return result(dict(thickness_m=normal_rate*time*max(0.,math.cos(math.radians(angle_deg)))**exponent))
@model("D02-F21","Ion-enhanced planar etch","Additive chemical and ion-flux driven recession","SI",dict(chemical_rate=1e-9,ion_flux=1e20,yield_atoms=2.,atomic_volume=1e-29,time=10.),dict(depth_m=3e-8),atol=1e-14)
def ion_etch(chemical_rate: 'float',ion_flux: 'float',yield_atoms: 'float',atomic_volume: 'float',time: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(chemical_rate=chemical_rate,ion_flux=ion_flux,yield_atoms=yield_atoms,atomic_volume=atomic_volume,time=time)
    return result(dict(depth_m=(chemical_rate+ion_flux*yield_atoms*atomic_volume)*time))
@model("D02-F22","Level set planar interface","Exact level-set advection for constant normal velocity; one-dimensional interface","SI",dict(points=[-1.,0.,1.],initial=0.,velocity=.5,time=2.),dict(interface_m=1.))
def levelset(points: 'list[_EDAAny]',initial: 'float',velocity: 'float',time: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(time=time);require(2<=len(points)<=10000 and all(a<b for a,b in zip(points,points[1:])),"Grid order")
    x=initial+velocity*time;return result(dict(interface_m=x),dict(points=points,phi=np.array(points)-x))
@model("D03-F17","EKV symmetric charge-based core","Ideal long-channel weak-to-strong inversion current, no calibrated EKV process parameters or short-channel corrections","SI",dict(ispec=1e-6,vg=1.,vs=0.,vd=0.,vth=.5,kappa=.7,temperature=300.),dict(drain_a=0.))
def ekv(ispec: 'float',vg: 'float',vs: 'float',vd: 'float',vth: 'float',kappa: 'float',temperature: 'float') -> 'dict[str, _EDAAny]':
    positive(ispec=ispec,temperature=temperature);require(0<kappa<=1,"Gate coupling");ut=K*temperature/Q
    f=lambda v:np.logaddexp(0,(kappa*(vg-vth)-v)/(2*ut))**2
    return result(dict(drain_a=ispec*(f(vs)-f(vd))))
@model("D04-F13","Periodic steady-state shooting of linear RC","Solve one-period alternating constant-input RC map with exact segment propagation","SI",dict(resistance=1e3,capacitance=1e-6,high=1.,low=0.,period=.002,duty=.5),dict(initial_v=1/(math.e+1)))
def shooting(resistance: 'float',capacitance: 'float',high: 'float',low: 'float',period: 'float',duty: 'float') -> 'dict[str, _EDAAny]':
    positive(resistance=resistance,capacitance=capacitance,period=period);require(0<duty<1,"Duty cycle");a=math.exp(-period*duty/(resistance*capacitance));b=math.exp(-period*(1-duty)/(resistance*capacitance));den=-math.expm1(-period/(resistance*capacitance));v0=(low*(1-b)+high*(1-a)*b)/den;v1=high+(v0-high)*a
    return result(dict(initial_v=v0,peak_v=v1,periodic_error=abs(low+(v1-low)*b-v0)))
@model("D04-F14","Linear spectral harmonic balance","Independent complex harmonic response of linear RC for provided Fourier drive","SI",dict(resistance=1.,capacitance=1.,omega=1.,amplitudes=[0.,1.]),dict(first_harmonic=1/math.sqrt(2)))
def harmonic(resistance: 'float',capacitance: 'float',omega: 'float',amplitudes: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    positive(resistance=resistance,capacitance=capacitance,omega=omega);require(2<=len(amplitudes)<=1000,"Harmonics")
    h=np.array(amplitudes)/(1+1j*np.arange(len(amplitudes))*omega*resistance*capacitance)
    return result(dict(first_harmonic=abs(h[1])),dict(real=h.real,imag=h.imag))
@model("D04-F18","Transient RC thermal noise","Exact variance growth from zero initial condition, single linear RC","SI",dict(resistance=1000.,capacitance=1e-6,temperature=300.,time=.001),dict(variance_v2=K*300/1e-6*(1-math.exp(-2))),atol=1e-20)
def transient_noise(resistance: 'float',capacitance: 'float',temperature: 'float',time: 'float') -> 'dict[str, _EDAAny]':
    positive(resistance=resistance,capacitance=capacitance,temperature=temperature);nonnegative(time=time)
    return result(dict(variance_v2=K*temperature/capacitance*(-math.expm1(-2*time/(resistance*capacitance)))))
@model("D04-F19","Cubic memoryless Volterra distortion","Analytic Fourier coefficients of a cubic static nonlinearity driven by a single sinusoid","SI",dict(amplitude=2.,linear=1.,cubic=.5),dict(fundamental=5.,third=-1.))
def volterra(amplitude: 'float',linear: 'float',cubic: 'float') -> 'dict[str, _EDAAny]':
    return result(dict(fundamental=linear*amplitude+.75*cubic*amplitude**3,third=-.25*cubic*amplitude**3))
@model("D04-F25","Linear resistor parameter fitting","Least-squares through-origin resistance estimation from paired DC samples","SI",dict(currents=[1.,2.,3.],voltages=[2.,4.,6.]),dict(resistance_ohm=2.,rmse_v=0.))
def fit_r(currents: 'list[_EDAAny]',voltages: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(2<=len(currents)==len(voltages)<=10000,"Sample pairs");i=np.array(currents);v=np.array(voltages);require(i@i>0,"Unidentifiable resistance");r=i@v/(i@i);require(r>0,"Nonphysical fit")
    return result(dict(resistance_ohm=r,rmse_v=np.sqrt(np.mean((v-r*i)**2))))
