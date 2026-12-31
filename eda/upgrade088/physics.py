"""Calibratable device and 3D wave-envelope research solvers, explicit envelopes."""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.optimize import least_squares,brentq
from scipy.constants import hbar,e,m_e
from ..spec import require

def high_field_mobility(field: '_EDAAny',mobility_low: '_EDAAny',saturation_velocity: '_EDAAny',beta: 'float'=2.) -> '_EDAAny':
    E=np.asarray(field,float);require(E.ndim==1 and len(E)>0 and np.isfinite(E).all() and mobility_low>0 and saturation_velocity>0 and beta>0,"Mobility inputs")
    return (mobility_low/(1+(mobility_low*abs(E)/saturation_velocity)**beta)**(1/beta)).tolist()
def density_gradient(density: '_EDAAny',spacing: '_EDAAny',relative_mass: '_EDAAny') -> '_EDAAny':
    """Bohm quantum correction -hbar² laplacian(sqrt(n))/(2*m*sqrt(n)).
    SI eV, second-order centered interior; homogeneous Neumann exterior.
    Not self-consistent quantum TCAD."""
    n=np.asarray(density,float);h=np.asarray(spacing,float);require(n.ndim==3 and min(n.shape)>=3 and n.size<=500000 and np.all(n>0) and np.isfinite(n).all() and h.shape==(3,) and np.all(h>0) and relative_mass>0,"Density gradient domain")
    u=np.sqrt(n);p=np.pad(u,1,mode='edge');lap=np.zeros_like(u)
    for i in range(3):
        lo=[slice(1,-1)]*3;hi=lo.copy();lo[i]=slice(0,-2);hi[i]=slice(2,None);lap+=(p[tuple(lo)]+p[tuple(hi)]-2*u)/h[i]**2
    V=-hbar**2/(2*relative_mass*m_e*e)*lap/u
    return V.tolist()
def ionization_fit(field: '_EDAAny',coefficient: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Fit positive Chynoweth A exp(-B/E) to caller-supplied measurements."""
    E=np.asarray(field,float);a=np.asarray(coefficient,float);require(E.ndim==1 and len(E)>=3 and a.shape==E.shape and np.all(E>0) and np.all(a>0) and np.isfinite(E).all() and np.isfinite(a).all(),"Ionization measurements")
    slope,intercept=np.polyfit(1/E,np.log(a),1);A=math.exp(intercept);B=-slope;require(B>0,"Physically positive ionization field coefficient")
    pred=A*np.exp(-B/E);return dict(A_per_m=A,B_V_m=B,relative_error=float(np.linalg.norm(pred-a)/np.linalg.norm(a)),scope="measurement-input Chynoweth coefficient fit, not full impact-ionization breakdown")
def electrothermal_device(voltage: '_EDAAny',ambient: '_EDAAny',Rth: '_EDAAny',conductance: '_EDAAny',tempco: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Steady lumped self-heating I=G(T)V, T=Tamb+Rth*IV."""
    v=np.asarray(voltage,float);require(v.ndim==1 and 1<=len(v)<=100000 and np.isfinite(v).all() and ambient>0 and Rth>=0 and conductance>0,"Self-heating parameters")
    z=Rth*conductance*tempco*v*v;require(np.all(z<1),"Thermal runaway under linear G(T)")
    d=Rth*conductance*v*v/(1-z);I=conductance*(1+tempco*d)*v
    return dict(current=I.tolist(),temperature=(ambient+d).tolist(),power=(I*v).tolist())
def leakage_fit(voltage: '_EDAAny',temperature: '_EDAAny',current: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """I = I0 * exp(a*V - Ea/(k*T)); log-space fit on measured data."""
    V=np.asarray(voltage,float);T=np.asarray(temperature,float);I=np.asarray(current,float)
    require(V.ndim==1 and len(V)>=4 and V.shape==T.shape==I.shape and np.all(T>0) and np.all(I>0) and np.isfinite(V).all() and np.isfinite(T).all() and np.isfinite(I).all(),"Leakage measurements")
    X=np.column_stack([np.ones(len(V)),V,1/T]);require(np.linalg.matrix_rank(X)==3,"Identifiable bias-temperature data")
    p=np.linalg.lstsq(X,np.log(I),rcond=None)[0];pred=np.exp(X@p);return dict(I0_A=float(np.exp(p[0])),voltage_coefficient=float(p[1]),activation_eV=float(-p[2]*8.617333262145e-5),relative_error=float(np.linalg.norm(pred-I)/np.linalg.norm(I)))
def trap_recovery(times: '_EDAAny',stress_duration: '_EDAAny',amplitude: '_EDAAny',exponent: '_EDAAny',recovery_tau: '_EDAAny') -> '_EDAAny':
    t=np.asarray(times,float);require(t.ndim==1 and np.all(t>=0) and stress_duration>0 and amplitude>=0 and exponent>0 and recovery_tau>0,"BTI recovery")
    return (amplitude*stress_duration**exponent*np.exp(-t/recovery_tau)).tolist()
def em_fit(current_density: '_EDAAny',temperature: '_EDAAny',lifetime: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    j=np.asarray(current_density,float);T=np.asarray(temperature,float);y=np.asarray(lifetime,float)
    require(j.ndim==1 and len(j)>=4 and j.shape==T.shape==y.shape and np.all(j>0) and np.all(T>0) and np.all(y>0),"Black model measurements")
    X=np.column_stack([np.ones(len(j)),np.log(j),1/T]);require(np.linalg.matrix_rank(X)==3,"Independent current/temperature data")
    p=np.linalg.lstsq(X,np.log(y),rcond=None)[0];pred=np.exp(X@p)
    return dict(prefactor=float(np.exp(p[0])),current_exponent=float(-p[1]),activation_eV=float(p[2]*8.617333262145e-5),relative_error=float(np.linalg.norm(pred-y)/np.linalg.norm(y)),scope="fit to supplied data; no foundry certification")
def viscoplastic_cycle(strain: '_EDAAny',dt: '_EDAAny',E: '_EDAAny',yield_stress: '_EDAAny',viscosity: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """1D Maxwell-type overstress viscoplastic update with implicit return."""
    q=np.asarray(strain,float);require(q.ndim==1 and 1<=len(q)<=100000 and np.isfinite(q).all() and dt>0 and E>0 and yield_stress>0 and viscosity>0,"Viscoplastic input")
    plastic=0.;out=[];work=0.
    for x in q:
        trial=E*(x-plastic);excess=max(abs(trial)-yield_stress,0.)
        increment=math.copysign(excess/(E+viscosity/dt),trial);plastic+=increment;stress=E*(x-plastic);work+=stress*increment;out.append([stress,plastic,work])
    return dict(history=out,dissipation=work,scope="uniaxial viscoplastic overstress cyclic law")
def vibration_damage(frequencies: '_EDAAny',stress_psd: '_EDAAny',duration: '_EDAAny',basquin_C: '_EDAAny',exponent: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Narrow-band Gaussian Rayleigh peak approximation, not broad-band Dirlik."""
    f=np.asarray(frequencies,float);S=np.asarray(stress_psd,float);require(f.ndim==1 and len(f)>=3 and S.shape==f.shape and np.all(np.diff(f)>0) and np.all(f>=0) and np.all(S>=0) and duration>0 and basquin_C>0 and exponent>0,"PSD fatigue input")
    m0=float(np.trapezoid(S,f));m2=float(np.trapezoid(S*f*f,f));require(m0>0,"Positive stress variance")
    rate=math.sqrt(m2/m0);moment=(2*m0)**(exponent/2)*math.gamma(1+exponent/2)
    return dict(cycle_rate_hz=rate,variance=m0,damage=duration*rate*moment/basquin_C,scope="narrow-band Gaussian fatigue, amplitude-based S-N convention")
def optical_bend(shape: '_EDAAny',spacing_m: '_EDAAny',wavelength_m: '_EDAAny',steps: 'int',dz_m: '_EDAAny',index_clad: '_EDAAny',index_core: '_EDAAny',core_radius_m: '_EDAAny',bend_radius_m: '_EDAAny',absorber: 'float'=0.) -> 'dict[_EDAAny, _EDAAny]':
    """3D paraxial scalar optical envelope (2D transverse fields over z).
    Shifted circular guide represents bend in paraxial moving-axis geometry.
    Optional nonreflecting numerical edge attenuation, not full Maxwell PML."""
    require(len(shape)==2 and all(type(x) is int and 16<=x<=256 for x in shape) and len(spacing_m)==2 and all(x>0 for x in spacing_m) and wavelength_m>0 and type(steps) is int and 1<=steps<=3000 and dz_m>0 and index_core>=index_clad>0 and core_radius_m>0 and bend_radius_m>=0 and absorber>=0,"Optical bend grid")
    nx,ny=shape;dx,dy=spacing_m;x=(np.arange(nx)-nx//2)*dx;y=(np.arange(ny)-ny//2)*dy;X,Y=np.meshgrid(x,y,indexing='ij')
    u=np.exp(-(X*X+Y*Y)/core_radius_m**2).astype(complex);norm=np.linalg.norm(u);u/=norm;k0=2*math.pi/wavelength_m
    KX,KY=np.meshgrid(2*np.pi*np.fft.fftfreq(nx,dx),2*np.pi*np.fft.fftfreq(ny,dy),indexing='ij')
    half=np.exp(-1j*(KX*KX+KY*KY)*dz_m/(4*k0*index_clad))
    edge=np.maximum(abs(X)/(nx*dx/2),abs(Y)/(ny*dy/2));damp=np.exp(-absorber*dz_m*np.maximum((edge-.7)/.3,0)**3)
    trace=[]
    for i in range(steps):
        z=(i+.5)*dz_m;shift=0 if bend_radius_m==0 else bend_radius_m*(1-math.cos(z/bend_radius_m));require(abs(shift)+core_radius_m<nx*dx/2,"Bend leaves grid")
        n=np.where((X-shift)**2+Y*Y<=core_radius_m**2,index_core,index_clad)
        u=np.fft.ifft2(np.fft.fft2(u)*half);u*=np.exp(1j*k0*(n*n-index_clad**2)*dz_m/(2*index_clad))*damp;u=np.fft.ifft2(np.fft.fft2(u)*half)
        if i%max(1,steps//20)==0 or i==steps-1:trace.append([i+1,float(np.sum(abs(u)**2)),float(np.sum(abs(u)**2*((X-shift)**2+Y*Y<=core_radius_m**2)))])
    return dict(trace=trace,output_power=trace[-1][1],guided_fraction=trace[-1][2],field=np.stack([u.real,u.imag],axis=-1).tolist(),scope="3D scalar paraxial beam propagation through shifted guide, not vector Maxwell calibrated bend loss")
