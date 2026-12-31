"""Thermal, reliability and structural engineering calculations."""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq
from .common import scalar, positive, integer, vector, matrix, complex_matrix, crows, finite
from ..spec import require
def thermal_network(nodes: '_EDAAny',edges: '_EDAAny',power_W: '_EDAAny',boundary_K: '_EDAAny') -> '_EDAAny':
    n=integer(nodes,2,1024);p=vector(power_W,n);T0=positive(boundary_K);require(p[0]==0 and len(edges)<=100000,"Boundary node");
    G=np.zeros((n,n))
    for a,b,R in edges:
        a=integer(a,0,n-1);b=integer(b,0,n-1);require(a!=b,"Self edge");g=1/positive(R);G[a,a]+=g;G[b,b]+=g;G[a,b]-=g;G[b,a]-=g
    T=np.r_[T0,np.linalg.solve(G[1:,1:],p[1:]-G[1:,0]*T0)];require(np.all(T>0),"Nonphysical temperature");return finite(T)
def radiation_equilibrium(power_W: '_EDAAny',area_m2: '_EDAAny',emissivity: '_EDAAny',ambient_K: '_EDAAny',convection_W_m2K: '_EDAAny') -> '_EDAAny':
    p=scalar(power_W,0);A=positive(area_m2);e=scalar(emissivity,0,1);t=positive(ambient_K);h=scalar(convection_W_m2K,0);require(e>0 or h>0,"No heat rejection");sigma=5.670374419e-8
    def residual(T: '_EDAAny') -> '_EDAAny':return A*(e*sigma*(T**4-t**4)+h*(T-t))-p
    if p==0:return t
    upper=t+1
    while residual(upper)<0:
        upper=t+2*(upper-t);require(upper<1e6,"Thermal bracket")
    return float(brentq(residual,t,upper))
def parallel_thermal_resistance(resistances_K_W: '_EDAAny') -> 'float':
    a=vector(resistances_K_W,lo=1e-15);return float(1/np.sum(1/a))
def thermal_mismatch(alpha1_K: '_EDAAny',alpha2_K: '_EDAAny',delta_K: '_EDAAny',length_m: '_EDAAny') -> '_EDAAny':
    return (scalar(alpha1_K)-scalar(alpha2_K))*scalar(delta_K)*positive(length_m)
def beam_buckling(E_Pa: '_EDAAny',I_m4: '_EDAAny',length_m: '_EDAAny',effective_factor: '_EDAAny') -> '_EDAAny':
    return math.pi**2*positive(E_Pa)*positive(I_m4)/(positive(length_m)*positive(effective_factor))**2
def modal_frequencies(stiffness: '_EDAAny',mass: '_EDAAny') -> '_EDAAny':
    K=matrix(stiffness,maxn=256);n=len(K);M=matrix(mass,(n,n));require(K.shape==(n,n) and np.allclose(K,K.T) and np.allclose(M,M.T) and np.min(np.linalg.eigvalsh(M))>0,"Symmetric structural matrices");lam=eigh(K,M,eigvals_only=True);require(lam.min()>=-1e-9*max(1,lam.max()),"Negative stiffness mode");return finite(np.sqrt(np.maximum(lam,0))/(2*np.pi))
def fatigue_damage(cycles: '_EDAAny',cycles_to_failure: '_EDAAny') -> 'float':
    a=vector(cycles,lo=0);b=vector(cycles_to_failure,len(a),lo=1e-12);return float(a@ (1/b))
def weibull_failure(time_s: '_EDAAny',eta_s: '_EDAAny',beta: '_EDAAny') -> '_EDAAny':
    t=scalar(time_s,0);e=positive(eta_s);b=positive(beta);return -math.expm1(-(t/e)**b)
def arrhenius_acceleration(activation_eV: '_EDAAny',use_K: '_EDAAny',stress_K: '_EDAAny') -> '_EDAAny':
    e=scalar(activation_eV,0);u=positive(use_K);s=positive(stress_K);return math.exp(e/8.617333262145e-5*(1/u-1/s))
def warpage_curvature(biaxial_modulus_Pa: '_EDAAny',substrate_thickness_m: '_EDAAny',film_stress_Pa: '_EDAAny',film_thickness_m: '_EDAAny') -> '_EDAAny':
    E=positive(biaxial_modulus_Pa);h=positive(substrate_thickness_m);hf=positive(film_thickness_m);require(hf/h<=.1,"Thin-film Stoney envelope");return 6*scalar(film_stress_Pa)*hf/(E*h*h)
