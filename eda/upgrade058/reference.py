"""Independent closed-form Yee dispersion and uniform conductive decay."""
from typing import Any as _EDAAny
import math
import numpy as np
from .yee import EPS0,MU0,C0,Z0

def wave_reference(spec: '_EDAAny',out: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    N=np.array(spec['shape']);h=np.array(spec['spacing']);m=np.array(spec['mode']);er=spec['epsilon_r'];mr=spec['mu_r'];k=2*np.pi*m/(N*h);q=np.sin(np.pi*m/N)/h;unit=q/np.linalg.norm(q)
    w=2/out['dt_s']*math.asin(C0*out['dt_s']*np.linalg.norm(q)/math.sqrt(er*mr))
    P=np.array(spec['polarization'],float);P=P-unit*np.dot(unit,P);P*=spec.get('amplitude',1.)/np.linalg.norm(P);B=np.cross(unit,P)*math.sqrt(er/mr)/Z0
    E=np.zeros((3,*N));H=E.copy()
    # Independent component-by-component analytical complex phasor evaluation.
    x,y,z=np.meshgrid(*[np.arange(n)*d for n,d in zip(N,h)],indexing='ij');phase=x*k[0]+y*k[1]+z*k[2]
    for c in range(3):
        E[c]=np.real(P[c]*np.exp(1j*(phase+k[c]*h[c]/2-w*out['electric_time_s'])))
        H[c]=np.real(B[c]*np.exp(1j*(phase+sum(k[j]*h[j]/2 for j in range(3) if j!=c)-w*out['magnetic_time_s'])))
    en=np.linalg.norm(np.asarray(out['electric_v_m'])-E)/max(np.linalg.norm(E),1e-300);hn=np.linalg.norm(np.asarray(out['magnetic_a_m'])-H)/max(np.linalg.norm(H),1e-300);scale=np.linalg.norm(q)*np.linalg.norm(P)
    errors=[en,hn,abs(out['plane_wave']['omega_rad_s']-w)/w,out['relative_energy_balance'],out['charge_continuity_max_abs']/max(er*scale,1e-30),out['magnetic_divergence_drift_max_abs']/max(math.sqrt(er*mr)*scale,1e-30)]
    return dict(passed=bool(max(errors)<=1e-6),grade=float(100*(1-max(errors))),electric_relative_l2=float(en),magnetic_relative_l2=float(hn),energy_balance=out['relative_energy_balance'],max_normalized_error=float(max(errors)))

def conductive_reference(spec: '_EDAAny',out: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    dt=out['dt_s'];er=spec['epsilon_r'];sig=spec['conductivity_s_m'];ratio=(1-sig*dt/(2*EPS0*er))/(1+sig*dt/(2*EPS0*er));e=np.asarray(spec['initial_e'])*ratio**spec['steps'];actual=np.asarray(out['electric_v_m']);err=np.linalg.norm(e-actual)/max(np.linalg.norm(e),1e-300)
    return dict(passed=bool(err<=1e-8 and out['relative_energy_balance']<=1e-8),grade=float(100*(1-max(err,out['relative_energy_balance']))),relative_error=float(err))
