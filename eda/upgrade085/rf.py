"""RF network processing and measured-channel operations; explicit port impedance."""
from typing import Any as _EDAAny
import math
import numpy as np
from .common import scalar, positive, integer, vector, matrix, complex_matrix, crows, finite
from ..spec import require
def s_to_z(s: '_EDAAny',z0: '_EDAAny') -> '_EDAAny':
    S=complex_matrix(s);n=len(S);require(S.shape==(n,n),"Square scattering matrix");z=positive(z0);I=np.eye(n);return crows(z*np.linalg.solve((I-S).T,(I+S).T).T)
def z_to_s(z: '_EDAAny',z0: '_EDAAny') -> '_EDAAny':
    Z=complex_matrix(z);n=len(Z);require(Z.shape==(n,n),"Square impedance matrix");I=np.eye(n)*positive(z0);return crows(np.linalg.solve((Z+I).T,(Z-I).T).T)
def renormalize(s: '_EDAAny',z_old: '_EDAAny',z_new: '_EDAAny') -> '_EDAAny':return z_to_s(s_to_z(s,z_old),z_new)
def chain_cascade(blocks: 'list[_EDAAny]') -> '_EDAAny':
    require(type(blocks) is list and 1<=len(blocks)<=64,"ABCD cascade budget");M=np.eye(2,dtype=complex)
    for b in blocks:M=M@complex_matrix(b,(2,2))
    return crows(M)
def deembed(measured: '_EDAAny',left: '_EDAAny',right: '_EDAAny') -> '_EDAAny':
    M=complex_matrix(measured,(2,2));L=complex_matrix(left,(2,2));R=complex_matrix(right,(2,2))
    return crows(np.linalg.solve(R.T,np.linalg.solve(L,M).T).T)
def mixed_mode(s: '_EDAAny') -> '_EDAAny':
    S=complex_matrix(s,(4,4));T=np.array([[1,-1,0,0],[0,0,1,-1],[1,1,0,0],[0,0,1,1]],float)/math.sqrt(2)
    return crows(T@S@T.T)
def passivity(s: '_EDAAny') -> 'float':
    S=complex_matrix(s);require(S.shape[0]==S.shape[1],"Square S");return float(np.linalg.svd(S,compute_uv=False)[0])
def rollett(s: '_EDAAny') -> 'list[_EDAAny]':
    A=complex_matrix(s,(2,2));d=np.linalg.det(A);den=2*abs(A[0,1]*A[1,0]);require(den>1e-20,"Bilateral nonzero gain required");return [float((1-abs(A[0,0])**2-abs(A[1,1])**2+abs(d)**2)/den),float(abs(d))]
def group_delay(frequency_hz: '_EDAAny',phase_rad: '_EDAAny') -> '_EDAAny':
    f=vector(frequency_hz,lo=0);p=vector(phase_rad,len(f));require(len(f)>=3 and np.all(np.diff(f)>0),"Strict frequency grid");return finite(-np.gradient(np.unwrap(p),f)/(2*math.pi))
def tdr(impedances_ohm: '_EDAAny',z0: '_EDAAny') -> '_EDAAny':
    z=vector(impedances_ohm,lo=1e-12);r=positive(z0);return finite((z-r)/(z+r))
