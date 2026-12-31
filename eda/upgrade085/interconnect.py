"""Sparse circuit/power networks and timing/noise engineering measures."""
from typing import Any as _EDAAny
import numpy as np
import math
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from .common import scalar, positive, integer, vector, matrix, complex_matrix, crows, finite
from ..spec import require
def dc_grid(nodes: '_EDAAny',edges: '_EDAAny',loads_A: '_EDAAny',voltage_V: '_EDAAny') -> '_EDAAny':
    n=integer(nodes,2,20000);l=vector(loads_A,n,lo=0);v=positive(voltage_V);require(l[0]==0 and len(edges)<=100000,"Supply node/load schema");r=[];c=[];data=[]
    for a,b,R in edges:
        a=integer(a,0,n-1);b=integer(b,0,n-1);require(a!=b,"Self edge");g=1/positive(R);r.extend((a,a,b,b));c.extend((a,b,a,b));data.extend((g,-g,-g,g))
    G=coo_matrix((data,(r,c)),shape=(n,n)).tocsr();u=np.r_[v,spsolve(G[1:,1:],-l[1:]-G[1:,0].toarray().ravel()*v)]
    require(np.isfinite(u).all() and np.linalg.norm((G@u+l)[1:])<=1e-7*max(1,np.linalg.norm(l)),"Grid singular or residual");return finite(u)
def ladder_elmore(resistance: '_EDAAny',capacitance: '_EDAAny') -> '_EDAAny':
    r=vector(resistance,lo=0);c=vector(capacitance,len(r),lo=0);return finite(np.cumsum(r*np.cumsum(c[::-1])[::-1]))
def coupled_cap_delay(r_ohm: '_EDAAny',ground_F: '_EDAAny',coupling_F: '_EDAAny',switch_ratio: '_EDAAny') -> '_EDAAny':
    r=positive(r_ohm);g=positive(ground_F);c=scalar(coupling_F,0);s=scalar(switch_ratio,-1,1);return math.log(2)*r*(g+c*(1-s))
def decap_droop(current_A: '_EDAAny',cap_F: '_EDAAny',time_s: '_EDAAny',esr_ohm: '_EDAAny') -> '_EDAAny':
    return scalar(current_A,0)*(scalar(time_s,0)/positive(cap_F)+scalar(esr_ohm,0))
def black_lifetime_ratio(j1: '_EDAAny',j2: '_EDAAny',temp1_K: '_EDAAny',temp2_K: '_EDAAny',activation_eV: '_EDAAny',exponent: '_EDAAny') -> '_EDAAny':
    j1,j2,t1,t2=map(positive,(j1,j2,temp1_K,temp2_K));e=scalar(activation_eV,0);n=positive(exponent)
    return n*math.log(j1/j2)+e/8.617333262145e-5*(1/t2-1/t1)
def transmission_step(z0: '_EDAAny',load_ohm: '_EDAAny',source_ohm: '_EDAAny',source_V: '_EDAAny') -> 'list[_EDAAny]':
    z=positive(z0);l=positive(load_ohm);s=scalar(source_ohm,0);v=scalar(source_V);gamma=(l-z)/(l+z);return [gamma,v*z/(z+s)*(1+gamma)]
def differential_skew(length1_m: '_EDAAny',length2_m: '_EDAAny',epsilon_eff: '_EDAAny') -> '_EDAAny':
    return abs(scalar(length1_m,0)-scalar(length2_m,0))*math.sqrt(positive(epsilon_eff))/299792458.
def via_parallel(resistance_ohm: '_EDAAny',current_A: '_EDAAny') -> 'list[_EDAAny]':
    r=vector(resistance_ohm,lo=1e-15);I=scalar(current_A);g=1/r;return [float(1/g.sum()),*finite(I*g/g.sum())]
def pdn_impedance(frequency_Hz: '_EDAAny',R_ohm: '_EDAAny',L_H: '_EDAAny',C_F: '_EDAAny') -> 'list[_EDAAny]':
    f=positive(frequency_Hz);r=positive(R_ohm);l=scalar(L_H,0);c=positive(C_F);w=2*math.pi*f;z=1/(1/(r+1j*w*l)+1j*w*c);return [z.real,z.imag]
def eye_jitter(ui_s: '_EDAAny',deterministic_s: '_EDAAny',rms_random_s: '_EDAAny',ber: '_EDAAny') -> '_EDAAny':
    ui=positive(ui_s);dj=scalar(deterministic_s,0);r=scalar(rms_random_s,0);b=scalar(ber,1e-18,.1)
    from scipy.special import ndtri
    return ui-dj-2*r*(-ndtri(b/2))
