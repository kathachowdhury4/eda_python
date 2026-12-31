"""Linear controls/AMS analysis: state-space discretization, observer and estimation."""
from typing import Any as _EDAAny
import numpy as np
from scipy.linalg import expm,solve_continuous_lyapunov,solve_discrete_are
from .common import scalar, positive, integer, vector, matrix, complex_matrix, crows, finite
from ..spec import require
def zoh(A: '_EDAAny',B: '_EDAAny',dt_s: '_EDAAny') -> 'list[_EDAAny]':
    A=matrix(A,maxn=64);n=len(A);require(A.shape==(n,n),"Square A");B=matrix(B,maxn=64);require(B.shape[0]==n,"Input dimensions");m=B.shape[1]
    aug=np.zeros((n+m,n+m));aug[:n,:n]=A;aug[:n,n:]=B;T=expm(positive(dt_s)*aug);return [finite(T[:n,:n]),finite(T[:n,n:])]
def controllability(A: '_EDAAny',B: '_EDAAny') -> 'int':
    A=matrix(A,maxn=64);n=len(A);B=matrix(B,maxn=64);require(A.shape==(n,n) and B.shape[0]==n,"State/input dimensions");blocks=[];P=B
    for _ in range(n):blocks.append(P);P=A@P
    return int(np.linalg.matrix_rank(np.hstack(blocks)))
def observability(A: '_EDAAny',C: '_EDAAny') -> 'int':
    A=matrix(A,maxn=64);n=len(A);C=matrix(C,maxn=64);require(A.shape==(n,n) and C.shape[1]==n,"State/output dimensions");blocks=[];P=C
    for _ in range(n):blocks.append(P);P=P@A
    return int(np.linalg.matrix_rank(np.vstack(blocks)))
def lyapunov(A: '_EDAAny',Q: '_EDAAny') -> '_EDAAny':
    A=matrix(A,maxn=64);n=len(A);Q=matrix(Q,(n,n));require(A.shape==(n,n) and np.max(np.linalg.eigvals(A).real)<0 and np.allclose(Q,Q.T) and np.min(np.linalg.eigvalsh(Q))>0,"Stable matrix and SPD Q")
    P=solve_continuous_lyapunov(A.T,-Q);require(np.linalg.norm(A.T@P+P@A+Q)<1e-8*max(1,np.linalg.norm(Q)),"Lyapunov residual");return finite(P)
def lqr(A: '_EDAAny',B: '_EDAAny',Q: '_EDAAny',R: '_EDAAny') -> '_EDAAny':
    A=matrix(A,maxn=64);n=len(A);B=matrix(B,maxn=64);m=B.shape[1];Q=matrix(Q,(n,n));R=matrix(R,(m,m));require(A.shape==(n,n) and B.shape[0]==n and np.allclose(Q,Q.T) and np.allclose(R,R.T) and np.min(np.linalg.eigvalsh(Q))>=0 and np.min(np.linalg.eigvalsh(R))>0,"LQR dimensions and weights")
    P=solve_discrete_are(A,B,Q,R);K=np.linalg.solve(R+B.T@P@B,B.T@P@A);require(max(abs(np.linalg.eigvals(A-B@K)))<1+1e-10,"Closed loop unstable");return finite(K)
def kalman_scalar(x: '_EDAAny',P: '_EDAAny',measurement: '_EDAAny',R: '_EDAAny') -> 'list[_EDAAny]':
    x=scalar(x);P=positive(P);z=scalar(measurement);R=positive(R);K=P/(P+R);return [x+K*(z-x),(1-K)**2*P+K*K*R,K]
def pid_antiwindup(kp: '_EDAAny',ki: '_EDAAny',kd: '_EDAAny',dt: '_EDAAny',errors: '_EDAAny',limit: '_EDAAny',integral_initial: 'float'=0.) -> 'list[_EDAAny]':
    p=scalar(kp,0);i=scalar(ki,0);d=scalar(kd,0);h=positive(dt);e=vector(errors);lim=positive(limit);I=scalar(integral_initial);prev=e[0];out=[]
    for x in e:
        cand=I+x*h;raw=p*x+i*cand+d*(x-prev)/h;u=np.clip(raw,-lim,lim)
        if raw==u or x*raw<=0:I=cand
        out.append(float(u));prev=x
    return out
def lead_lag_response(frequency_Hz: '_EDAAny',zero_rad_s: '_EDAAny',pole_rad_s: '_EDAAny',gain: '_EDAAny') -> 'list[_EDAAny]':
    w=2*np.pi*positive(frequency_Hz);z=positive(zero_rad_s);p=positive(pole_rad_s);g=scalar(gain);h=g*(1+1j*w/z)/(1+1j*w/p);return [float(h.real),float(h.imag)]
def fir_response(coefficients: '_EDAAny',normalized_frequency: '_EDAAny') -> 'list[_EDAAny]':
    b=vector(coefficients);f=scalar(normalized_frequency,0,.5);h=b@np.exp(-2j*np.pi*f*np.arange(len(b)));return [float(h.real),float(h.imag)]
def quantization_snr(bits: '_EDAAny',full_scale_V: '_EDAAny') -> 'list[_EDAAny]':
    b=integer(bits,1,24);fs=positive(full_scale_V);lsb=fs/(2**b);return [lsb,lsb/np.sqrt(12),20*np.log10((fs/(2*np.sqrt(2)))/(lsb/np.sqrt(12)))]
