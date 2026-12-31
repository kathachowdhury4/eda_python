"""Timing, power, interconnect, reliability and geometry reference kernels."""
from typing import Any as _EDAAny
import math,itertools
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import ndtr
from scipy.stats import norm
from .spec import model, result, require, positive, nonnegative
@model("D11-F07","RSS slew propagation","Independent RC transition spread combined in quadrature; no characterized library","s",dict(input_slew=3.,rc_slew=4.),dict(slew=5.))
def slew(input_slew: 'float',rc_slew: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(input_slew=input_slew,rc_slew=rc_slew);return result(dict(slew=math.hypot(input_slew,rc_slew)))
@model("D11-F09","Piecewise current-source timing","Integrate supplied piecewise-linear current into pure capacitance; no CCS library parser","SI",dict(times=[0.,1.,2.],currents=[1.,1.,1.],capacitance=2.,threshold=.5),dict(crossing_s=1.))
def ccs(times: 'list[_EDAAny]',currents: 'list[_EDAAny]',capacitance: 'float',threshold: 'float') -> 'dict[str, _EDAAny]':
    positive(capacitance=capacitance,threshold=threshold);require(2<=len(times)==len(currents)<=10000 and min(currents)>=0 and all(a<b for a,b in zip(times,times[1:])),"Waveform")
    v=0.;cross=None
    for a,b,i,j in zip(times,times[1:],currents,currents[1:]):
        dt=b-a;delta=(i+j)*dt/(2*capacitance)
        if cross is None and v+delta>=threshold:
            lo=0.;hi=dt
            for _ in range(50):
                m=(lo+hi)/2;value=v+(i*m+(j-i)*m*m/(2*dt))/capacitance
                if value>=threshold:hi=m
                else:lo=m
            cross=a+(lo+hi)/2
        v+=delta
    require(cross is not None,"No threshold crossing");return result(dict(crossing_s=cross,final_v=v))
@model("D11-F11","Effective capacitive load","Charge-equivalent capacitance from sampled terminal voltage and total charge","SI",dict(charge=2e-12,voltage_change=1.),dict(capacitance_f=2e-12),atol=1e-18)
def ceff(charge: 'float',voltage_change: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(charge=charge);positive(voltage_change=voltage_change);return result(dict(capacitance_f=charge/voltage_change))
@model("D11-F12","MMMC timing envelope","Aggregate precomputed path arrival and required times across named scenarios; no library characterization","s",dict(scenarios=[{"name":"slow","arrival":8.,"required":10.},{"name":"fast","arrival":5.,"required":6.}]),dict(worst_slack=1.,all_pass=True))
def mmmc(scenarios: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=len(scenarios)<=1000 and len({x["name"] for x in scenarios})==len(scenarios),"Scenario list");slack=[x["required"]-x["arrival"] for x in scenarios];return result(dict(worst_slack=min(slack),all_pass=min(slack)>=0),slacks=slack)
@model("D11-F14","Depth-distance OCV interpolation","Caller-supplied depth and distance derates, independent product with linear interpolation","abstract",dict(depths=[1.,3.],depth_derates=[1.2,1.],distances=[0.,2.],distance_derates=[1.,1.1],depth=2.,distance=1.,delay=10.),dict(derated_delay=11.55))
def aocv(depths: 'list[_EDAAny]',depth_derates: 'list[_EDAAny]',distances: 'list[_EDAAny]',distance_derates: 'list[_EDAAny]',depth: 'float',distance: 'float',delay: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(delay=delay)
    def interp(x: '_EDAAny',y: '_EDAAny',z: '_EDAAny') -> '_EDAAny':
        require(2<=len(x)==len(y)<=1000 and all(a<b for a,b in zip(x,x[1:])) and min(y)>0 and x[0]<=z<=x[-1],"Derate table");return np.interp(z,x,y)
    return result(dict(derated_delay=delay*interp(depths,depth_derates,depth)*interp(distances,distance_derates,distance)))
@model("D12-F02","CMOS short-circuit switching energy","Triangular supplied short-circuit current pulse per transition","SI",dict(peak_current=2e-3,voltage=1.,duration=1e-9,rate=1e8),dict(power_w=1e-4))
def short_power(peak_current: 'float',voltage: 'float',duration: 'float',rate: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(peak_current=peak_current,voltage=voltage,duration=duration,rate=rate);return result(dict(power_w=.5*peak_current*voltage*duration*rate))
@model("D12-F03","Subthreshold leakage power","Specified weak-inversion exponential slope and saturated drain approximation","SI",dict(i0=1e-9,vgs=0.,vth=0.,slope_v=.06,vdd=1.),dict(power_w=1e-9),atol=1e-15)
def leakage(i0: 'float',vgs: 'float',vth: 'float',slope_v: 'float',vdd: 'float') -> 'dict[str, _EDAAny]':
    positive(slope_v=slope_v);nonnegative(i0=i0,vdd=vdd);x=(vgs-vth)/slope_v;require(x<=50,"Subthreshold range");return result(dict(power_w=vdd*i0*math.exp(x)))
@model("D12-F04","Gate leakage power","Supplied Fowler-Nordheim field coefficients and gate area, no process deck","SI",dict(a=1.,b=1.,field=1.,area=1.,voltage=1.),dict(power_w=1/math.e))
def gate_leak(a: 'float',b: 'float',field: 'float',area: 'float',voltage: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(a=a,b=b,field=field,area=area,voltage=voltage);return result(dict(power_w=a*area*voltage*field**2*math.exp(-b/field) if field else 0.))
@model("D12-F08","Glitch power from transition trace","Energy per observed rising transition of a capacitive node; no event timing prediction","SI",dict(trace=[0,1,0,1,1],capacitance=1e-12,voltage=1.,duration=1e-6),dict(rises=2,power_w=2e-6))
def glitch(trace: 'list[_EDAAny]',capacitance: 'float',voltage: 'float',duration: 'float') -> 'dict[str, _EDAAny]':
    positive(duration=duration);nonnegative(capacitance=capacitance,voltage=voltage);require(2<=len(trace)<=10000 and all(x in (0,1) for x in trace),"Binary trace");n=sum(a==0 and b==1 for a,b in zip(trace,trace[1:]));return result(dict(rises=n,power_w=n*capacitance*voltage**2/duration))
@model("D12-F09","Internal library power lookup","1D linear interpolation of characterized switching energy at supplied slew, no extrapolation","SI",dict(slew=[1.,3.],energy=[2.,4.],query=2.,rate=1.),dict(power_w=3.))
def internal_power(slew: 'list[_EDAAny]',energy: 'list[_EDAAny]',query: 'float',rate: 'float') -> 'dict[str, _EDAAny]':
    require(2<=len(slew)==len(energy)<=1000 and all(a<b for a,b in zip(slew,slew[1:])) and min(energy)>=0 and slew[0]<=query<=slew[-1],"Table range");nonnegative(rate=rate);return result(dict(power_w=rate*np.interp(query,slew,energy)))
@model("D12-F10","Power domain state audit","Finite OFF/RETENTION/ON sequence, require retention before off when preserving state","abstract",dict(states=["ON","RETENTION","OFF","ON"],preserve=True),dict(legal=True))
def power_states(states: 'list[_EDAAny]',preserve: 'bool') -> 'dict[str, _EDAAny]':
    require(1<=len(states)<=10000 and set(states)<={"ON","OFF","RETENTION"},"Power state");return result(dict(legal=not preserve or all((a,b)!=("ON","OFF") for a,b in zip(states,states[1:]))))
@model("D12-F15","RLC supply transient","Series RL supply with shunt C and fixed current step, numerical ODE","SI",dict(voltage=1.,r=.1,l=1e-9,c=1e-8,load=0.,time=1e-7),dict(final_v=1.))
def rlc(voltage: 'float',r: 'float',l: 'float',c: 'float',load: 'float',time: 'float') -> 'dict[str, _EDAAny]':
    positive(r=r,l=l,c=c,time=time);nonnegative(voltage=voltage,load=load);require(time/math.sqrt(l*c)<=2000,"Transient work bound")
    y=solve_ivp(lambda t,y:[(voltage-r*y[0]-y[1])/l,(y[0]-load)/c],[0,time],[0.,voltage],rtol=1e-8,atol=1e-12,t_eval=np.linspace(0,time,201));require(y.success,"Integration failed");return result(dict(final_v=y.y[1,-1],min_v=min(y.y[1])),dict(time_s=y.t,voltage_v=y.y[1]))
@model("D13-F04","Parallel plate edge capacitance","Explicit additive empirical edge capacitance per perimeter length","SI",dict(epsilon=1e-11,area=1e-6,gap=1e-6,perimeter=.004,edge_per_m=1e-10),dict(capacitance_f=1.04e-11),atol=1e-17)
def fringe(epsilon: 'float',area: 'float',gap: 'float',perimeter: 'float',edge_per_m: 'float') -> 'dict[str, _EDAAny]':
    positive(epsilon=epsilon,area=area,gap=gap);nonnegative(perimeter=perimeter,edge_per_m=edge_per_m);return result(dict(capacitance_f=epsilon*area/gap+perimeter*edge_per_m))
@model("D13-F05","Mutual capacitance matrix","Assemble reciprocal two-node Maxwell capacitance matrix and energy","SI",dict(c1=1.,c2=2.,mutual=.5,v1=1.,v2=0.),dict(energy_j=.75))
def mutual(c1: 'float',c2: 'float',mutual: 'float',v1: 'float',v2: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(c1=c1,c2=c2,mutual=mutual);C=np.array([[c1+mutual,-mutual],[-mutual,c2+mutual]]);v=np.array([v1,v2]);return result(dict(energy_j=.5*v@C@v),matrix=C,charge=C@v)
@model("D13-F06","Straight-wire partial inductance","Long thin isolated straight conductor, approximate external inductance","SI",dict(length=.1,radius=.001),dict(inductance_h=2e-8*(math.log(200)-1)),atol=1e-14)
def partial_l(length: 'float',radius: 'float') -> 'dict[str, _EDAAny]':
    positive(length=length,radius=radius);require(length/radius>=10,"Thin conductor approximation");return result(dict(inductance_h=2e-7*length*(math.log(2*length/radius)-1)))
@model("D13-F07","Uniform distributed RLGC line","Telegrapher propagation constant and characteristic impedance","SI",dict(r=0.,l=1e-7,g=0.,c=1e-10,frequency=1e9,length=.1),dict(attenuation_np=0.,z_magnitude=math.sqrt(1000)))
def rlgc(r: 'float',l: 'float',g: 'float',c: 'float',frequency: 'float',length: 'float') -> 'dict[str, _EDAAny]':
    positive(l=l,c=c,frequency=frequency,length=length);nonnegative(r=r,g=g);w=2*math.pi*frequency;z=r+1j*w*l;y=g+1j*w*c;gamma=np.sqrt(z*y);z0=np.sqrt(z/y)
    return result(dict(attenuation_np=gamma.real*length,phase_rad=gamma.imag*length,z_magnitude=abs(z0)))
@model("D13-F10","Single-pole Debye dispersion","Complex relative permittivity with one dielectric relaxation","SI",dict(eps_static=4.,eps_infinity=2.,tau=1.,omega=1.),dict(real=3.,loss=1.))
def debye(eps_static: 'float',eps_infinity: 'float',tau: 'float',omega: 'float') -> 'dict[str, _EDAAny]':
    positive(eps_infinity=eps_infinity,tau=tau);nonnegative(omega=omega);require(eps_static>=eps_infinity,"Passive Debye bounds");v=eps_infinity+(eps_static-eps_infinity)/(1+1j*omega*tau);return result(dict(real=v.real,loss=-v.imag))
@model("D13-F12","Matched two-port cascade","Cascade matched unilateral networks using supplied real transmission magnitudes","abstract",dict(transmissions=[.5,.8]),dict(s21=.4))
def cascade(transmissions: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=len(transmissions)<=1000 and all(0<=t<=1 for t in transmissions),"Passive matched network");return result(dict(s21=math.prod(transmissions)))
@model("D13-F14","Gaussian statistical eye","Symmetric Gaussian vertical noise, optimal midpoint threshold under equal symbols","SI",dict(high=1.,low=0.,sigma=.1),dict(ber=float(ndtr(-5.))),atol=1e-12)
def eye(high: 'float',low: 'float',sigma: 'float') -> 'dict[str, _EDAAny]':
    positive(sigma=sigma);require(high>low,"Eye levels");return result(dict(ber=ndtr(-(high-low)/(2*sigma)),six_sigma_opening=high-low-6*sigma))
@model("D14-F08","Matched absorbing layer envelope","1D prescribed matched lossy propagation, not implementation of multidimensional PML","SI",dict(attenuation=2.,thickness=.5),dict(transmission=math.exp(-1)))
def absorber(attenuation: 'float',thickness: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(attenuation=attenuation,thickness=thickness);return result(dict(transmission=math.exp(-attenuation*thickness)))
@model("D14-F20","Linear array far-field factor","Far-field coherent sum for uniformly spaced isotropic sources","SI",dict(weights=[1.,1.],spacing=.5,wavelength=1.,angle_deg=90.),dict(normalized_power=1.))
def farfield(weights: 'list[_EDAAny]',spacing: 'float',wavelength: 'float',angle_deg: 'float') -> 'dict[str, _EDAAny]':
    positive(spacing=spacing,wavelength=wavelength);require(1<=len(weights)<=10000 and sum(abs(x) for x in weights)>0,"Array weights");p=2*math.pi*spacing/wavelength*math.cos(math.radians(angle_deg));f=np.sum(np.array(weights)*np.exp(1j*p*np.arange(len(weights))));return result(dict(normalized_power=(abs(f)/sum(abs(x) for x in weights))**2))
@model("D15-F08","Lumped conjugate heat transfer","Series conductive wall and convective fluid film resistances; not CFD","SI",dict(thickness=.1,k=1.,h=10.,area=1.,wall_temperature=400.,fluid_temperature=300.),dict(heat_w=500.))
def conjugate(thickness: 'float',k: 'float',h: 'float',area: 'float',wall_temperature: 'float',fluid_temperature: 'float') -> 'dict[str, _EDAAny]':
    positive(thickness=thickness,k=k,h=h,area=area);q=(wall_temperature-fluid_temperature)/(thickness/(k*area)+1/(h*area));return result(dict(heat_w=q,interface_k=fluid_temperature+q/(h*area)))
@model("D15-F18","Thin plate warpage from prescribed curvature","Small-deflection constant curvature along beam axis, no laminate coupled solve","SI",dict(curvature=.1,length=.2),dict(edge_deflection_m=.0005))
def warpage(curvature: 'float',length: 'float') -> 'dict[str, _EDAAny]':
    positive(length=length);require(abs(curvature*length)<=.1,"Small slope assumption");return result(dict(edge_deflection_m=curvature*length**2/8))
@model("D17-F03","BTI time-power aging","Empirical supplied time-power law at fixed operating condition","V",dict(coefficient=.01,time=100.,exponent=.5),dict(delta_v=.1))
def bti(coefficient: 'float',time: 'float',exponent: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(coefficient=coefficient,time=time);positive(exponent=exponent);return result(dict(delta_v=coefficient*time**exponent))
@model("D17-F04","Hot-carrier empirical aging","Provided field and time exponents, bounded scalar degradation","abstract",dict(coefficient=.01,field_ratio=2.,field_exp=2.,time=4.,time_exp=.5),dict(degradation=.08))
def hci(coefficient: 'float',field_ratio: 'float',field_exp: 'float',time: 'float',time_exp: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(coefficient=coefficient,field_ratio=field_ratio,time=time);positive(field_exp=field_exp,time_exp=time_exp);return result(dict(degradation=coefficient*field_ratio**field_exp*time**time_exp))
@model("D17-F05","TDDB Weibull lifetime distribution","Supplied scale and shape, no extrapolation from voltage or process","SI",dict(time=100.,eta=100.,beta=2.),dict(failed_fraction=1-math.exp(-1)))
def tddb(time: 'float',eta: 'float',beta: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(time=time);positive(eta=eta,beta=beta);return result(dict(failed_fraction=-math.expm1(-(time/eta)**beta)))
@model("D17-F09","Coffin-Manson fatigue","Plastic strain amplitude fatigue life under constant amplitude","cycles",dict(strain_amplitude=.01,ductility=.1,exponent=-.5),dict(cycles=50.))
def coffin(strain_amplitude: 'float',ductility: 'float',exponent: 'float') -> 'dict[str, _EDAAny]':
    positive(strain_amplitude=strain_amplitude,ductility=ductility);require(exponent<0,"Fatigue exponent");return result(dict(cycles=.5*(strain_amplitude/ductility)**(1/exponent)))
@model("D17-F10","Darveaux-form solder fatigue","Provided power-law initiation and crack growth coefficients, not calibrated to package","cycles",dict(energy=2.,a=10.,b=-1.,c=.01,d=1.,crack_length=1.),dict(cycles=55.))
def darveaux(energy: 'float',a: 'float',b: 'float',c: 'float',d: 'float',crack_length: 'float') -> 'dict[str, _EDAAny]':
    positive(energy=energy,a=a,c=c,crack_length=crack_length);init=a*energy**b;growth=c*energy**d;return result(dict(cycles=init+crack_length/growth))
@model("D17-F11","Miner thermal cycle damage","Linear cumulative fatigue from supplied cycle counts and lives","abstract",dict(cycles=[100.,200.],lives=[1000.,1000.]),dict(damage=.3))
def miner(cycles: 'list[_EDAAny]',lives: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=len(cycles)==len(lives)<=10000 and min(cycles)>=0 and min(lives)>0,"Fatigue bins");damage=sum(a/b for a,b in zip(cycles,lives));return result(dict(damage=damage,failed=damage>=1.))
@model("D17-F18","Importance sampling Gaussian tail","Shifted Gaussian proposal with explicit likelihood ratio and uncertainty estimate","abstract",dict(threshold=2.,shift=2.,samples=10000,seed=8),dict(samples=10000))
def importance(threshold: 'float',shift: 'float',samples: 'int',seed: 'int') -> 'dict[str, _EDAAny]':
    require(1<=samples<=100000 and abs(shift)<=10 and abs(threshold)<=10,"Sampling bounds");z=np.random.default_rng(seed).normal(shift,1.,samples);y=(z>=threshold)*np.exp(-shift*z+shift**2/2);return result(dict(samples=samples,estimate=np.mean(y),standard_error=np.std(y)/math.sqrt(samples),analytic=ndtr(-threshold)))
@model("D17-F19","Quadratic process response surface","Least squares quadratic regression in one standardized parameter, no calibrated process window","abstract",dict(x=[-1.,0.,1.],y=[1.,0.,1.],query=.5),dict(prediction=.25))
def response_surface(x: 'list[_EDAAny]',y: 'list[_EDAAny]',query: 'float') -> 'dict[str, _EDAAny]':
    require(3<=len(x)==len(y)<=10000 and len(set(x))>=3 and min(x)<=query<=max(x),"DOE data");a=np.vander(x,3,increasing=True);w,_,rank,_=np.linalg.lstsq(a,y,rcond=None);require(rank==3,"Identifiability");return result(dict(prediction=w@[1.,query,query**2],rmse=np.sqrt(np.mean((a@w-y)**2))))
@model("D18-F10","Vertex healing tolerance","Merge nearby vertices by deterministic representative distance, no topology repair","SI",dict(vertices=[[0.,0.,0.],[.0001,0.,0.],[1.,0.,0.]],tolerance=.001),dict(unique=2))
def heal(vertices: 'list[_EDAAny]',tolerance: 'float') -> 'dict[str, _EDAAny]':
    positive(tolerance=tolerance);require(1<=len(vertices)<=1000 and all(len(v)==3 for v in vertices),"Point limit");unique=[];mapping=[]
    for v in vertices:
        i=next((i for i,u in enumerate(unique) if math.dist(v,u)<=tolerance),None)
        if i is None:i=len(unique);unique.append(v)
        mapping.append(i)
    return result(dict(unique=len(unique)),vertices=unique,mapping=mapping)
@model("D18-F13","Rigid-flex bend geometry","Circular constant-radius neutral axis and outer-fibre strain","SI",dict(radius=.01,thickness=.001,angle_deg=90.),dict(strain=.05,arc_length_m=math.pi*.005))
def flex(radius: 'float',thickness: 'float',angle_deg: 'float') -> 'dict[str, _EDAAny]':
    positive(radius=radius,thickness=thickness);require(radius>thickness/2 and 0<=angle_deg<=360,"Bend dimensions");return result(dict(strain=thickness/(2*radius),arc_length_m=radius*math.radians(angle_deg)))
@model("D18-F14","PCB stackup effective dielectric","Series dielectric slab homogenization perpendicular to layers","SI",dict(thicknesses=[1.,1.],epsilon_r=[2.,4.]),dict(effective_epsilon=8/3))
def stack_dielectric(thicknesses: 'list[_EDAAny]',epsilon_r: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=len(thicknesses)==len(epsilon_r)<=100 and min(thicknesses)>0 and min(epsilon_r)>0,"Layer parameters");return result(dict(effective_epsilon=sum(thicknesses)/sum(t/e for t,e in zip(thicknesses,epsilon_r))))
@model("D18-F16","Rectangular footprint geometry","Row of rectangular pads with clearance and pitch check","SI",dict(count=4,pitch=.001,width=.0005,length=.001),dict(span_m=.0035,clearance_m=.0005),atol=1e-12)
def footprint(count: 'int',pitch: 'float',width: 'float',length: 'float') -> 'dict[str, _EDAAny]':
    positive(pitch=pitch,width=width,length=length);require(1<=count<=10000 and pitch>=width,"Pad clearance")
    return result(dict(span_m=(count-1)*pitch+width,clearance_m=pitch-width),pads=[[i*pitch,0,width,length] for i in range(count)])
@model("D18-F18","Board panel grid nesting","Rectangular orthogonal uniform array with kerf and edge margins, no arbitrary nesting","SI",dict(panel_w=10.,panel_h=10.,board_w=3.,board_h=3.,gap=1.,margin=0.),dict(count=4))
def panel(panel_w: 'float',panel_h: 'float',board_w: 'float',board_h: 'float',gap: 'float',margin: 'float') -> 'dict[str, _EDAAny]':
    positive(panel_w=panel_w,panel_h=panel_h,board_w=board_w,board_h=board_h);nonnegative(gap=gap,margin=margin);a=max(0,math.floor((panel_w-2*margin+gap)/(board_w+gap)));b=max(0,math.floor((panel_h-2*margin+gap)/(board_h+gap)));return result(dict(count=a*b,columns=a,rows=b))
@model("D18-F20","RDL line resistance","Rectangular uniform interposer trace DC resistance","SI",dict(length=.001,width=1e-5,thickness=1e-6,resistivity=1.7e-8),dict(resistance_ohm=1.7))
def rdl(length: 'float',width: 'float',thickness: 'float',resistivity: 'float') -> 'dict[str, _EDAAny]':
    positive(length=length,width=width,thickness=thickness,resistivity=resistivity);return result(dict(resistance_ohm=resistivity*length/(width*thickness)))
@model("D18-F23","Hybrid bonding alignment yield","Isotropic independent Gaussian offsets with radial admissible tolerance","SI",dict(sigma=1e-6,tolerance=1e-6),dict(yield_fraction=1-math.exp(-.5)))
def bond(sigma: 'float',tolerance: 'float') -> 'dict[str, _EDAAny]':
    positive(sigma=sigma,tolerance=tolerance);return result(dict(yield_fraction=-math.expm1(-.5*(tolerance/sigma)**2)))
