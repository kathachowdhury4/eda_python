"""Semiconductor electrostatics, optics and reliability bounded analytical models."""
from typing import Any as _EDAAny
import math
import numpy as np
from .common import scalar, positive, integer, vector, matrix, complex_matrix, crows, finite
from ..spec import require
Q=1.602176634e-19;KB=1.380649e-23;EPS0=8.8541878128e-12;H=6.62607015e-34;C=299792458.
def depletion_junction(na: '_EDAAny',nd: '_EDAAny',epsilon_r: '_EDAAny',potential_V: '_EDAAny') -> 'list[_EDAAny]':
    na=positive(na);nd=positive(nd);eps=EPS0*positive(epsilon_r);v=positive(potential_V);W=math.sqrt(2*eps*v/Q*(1/na+1/nd));return [W,W*nd/(na+nd),W*na/(na+nd),eps/W]
def debye_length(density_m3: '_EDAAny',temperature_K: '_EDAAny',epsilon_r: '_EDAAny') -> '_EDAAny':
    return math.sqrt(EPS0*positive(epsilon_r)*KB*positive(temperature_K)/(Q*Q*positive(density_m3)))
def semiconductor_diffusion(mobility_m2_Vs: '_EDAAny',temperature_K: '_EDAAny',lifetime_s: '_EDAAny') -> 'list[_EDAAny]':
    d=positive(mobility_m2_Vs)*KB*positive(temperature_K)/Q;return [d,math.sqrt(d*positive(lifetime_s))]
def mos_body_effect(vth0_V: '_EDAAny',gamma: '_EDAAny',phi_V: '_EDAAny',vsb_V: '_EDAAny') -> '_EDAAny':
    p=positive(phi_V);v=scalar(vsb_V,0);return scalar(vth0_V)+scalar(gamma,0)*(math.sqrt(p+v)-math.sqrt(p))
def subthreshold_swing(temperature_K: '_EDAAny',ideality: '_EDAAny') -> '_EDAAny':
    return math.log(10)*KB*positive(temperature_K)/Q*scalar(ideality,1)
def fresnel_air(n1: '_EDAAny',n2: '_EDAAny',incidence_rad: '_EDAAny') -> 'list[_EDAAny]':
    a,b=positive(n1),positive(n2);theta=scalar(incidence_rad,0,math.pi/2-1e-12);ct=math.sqrt(max(0,1-(a/b*math.sin(theta))**2))
    if a/b*math.sin(theta)>=1:return [1.,1.]
    ci=math.cos(theta);return [((a*ci-b*ct)/(a*ci+b*ct))**2,((b*ci-a*ct)/(b*ci+a*ct))**2]
def bragg_reflectance(nh: '_EDAAny',nl: '_EDAAny',n_env: '_EDAAny',pairs: '_EDAAny') -> '_EDAAny':
    h,l,e=positive(nh),positive(nl),positive(n_env);N=integer(pairs,1,100);require(h>=l,"High-index layer");y=e*math.exp(2*N*math.log(h/l));return ((e-y)/(e+y))**2
def ring_transfer(roundtrip_amplitude: '_EDAAny',self_coupling: '_EDAAny',phase_rad: '_EDAAny') -> 'float':
    a=scalar(roundtrip_amplitude,0,1);r=scalar(self_coupling,0,1);e=np.exp(-1j*scalar(phase_rad));require(abs(1-a*r*e)>1e-15,"Lossless degenerate resonance");return float(abs((r-a*e)/(1-r*a*e))**2)
def photodiode_noise(power_W: '_EDAAny',responsivity_A_W: '_EDAAny',dark_A: '_EDAAny',bandwidth_Hz: '_EDAAny',load_ohm: '_EDAAny',temperature_K: '_EDAAny') -> 'list[_EDAAny]':
    I=scalar(power_W,0)*positive(responsivity_A_W)+scalar(dark_A,0);B=positive(bandwidth_Hz);return [I,math.sqrt(2*Q*I*B+4*KB*positive(temperature_K)*B/positive(load_ohm))]
def thermal_rc_foster(power_W: '_EDAAny',resistances_K_W: '_EDAAny',time_constants_s: '_EDAAny',time_s: '_EDAAny') -> 'float':
    R=vector(resistances_K_W,lo=0);t=vector(time_constants_s,len(R),lo=1e-15);return float(scalar(power_W,0)*(R@(-np.expm1(-scalar(time_s,0)/t))))
