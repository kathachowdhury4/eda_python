"""Bounded RF, optical, timing and device data-processing kernels."""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.constants import mu_0
from scipy.optimize import least_squares
from ..spec import require

def impedance(frequency_hz: '_EDAAny',conductivity: '_EDAAny',relative_mu: 'float'=1.) -> 'dict[_EDAAny, _EDAAny]':
    f=np.asarray(frequency_hz,float);require(f.ndim==1 and len(f)>0 and np.all(f>0) and conductivity>0 and relative_mu>0,"Good conductor surface impedance")
    skin=np.sqrt(1/(np.pi*f*mu_0*relative_mu*conductivity));r=1/(conductivity*skin)
    return dict(skin_depth_m=skin.tolist(),surface_impedance_pair=np.stack([r,r],axis=1).tolist())
def passivity_projection(matrices: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    x=np.asarray(matrices,float);require(x.ndim==4 and x.shape[-1]==2 and x.shape[1]==x.shape[2] and x.shape[1]<=64 and len(x)<=5000 and np.isfinite(x).all(),"Complex network matrix sweep")
    out=[];before=[];after=[]
    for q in x:
        A=q[...,0]+1j*q[...,1];u,s,v=np.linalg.svd(A);B=(u*np.minimum(s,1))@v
        before.append(float(s.max()));after.append(float(np.linalg.svd(B,compute_uv=False).max()));out.append(np.stack([B.real,B.imag],axis=-1).tolist())
    return dict(projected=out,before=before,after=after,scope="sample-wise contractive S-matrix projection; no broadband causality guarantee")
def rectangular_modes(width: '_EDAAny',height: '_EDAAny',modes: '_EDAAny',frequency: '_EDAAny',epsilon_r: 'float'=1.,points: 'int'=100) -> 'dict[_EDAAny, _EDAAny]':
    require(width>0 and height>0 and frequency>0 and epsilon_r>0 and 10<=points<=500 and len(modes)<=30,"Rectangular guide")
    x=(np.arange(points)+.5)*width/points;y=(np.arange(points)+.5)*height/points;fields=[];cut=[]
    for m,n in modes:
        require(type(m) is int and type(n) is int and 0<=m<points and 0<=n<points and m+n>0,"TE mode")
        f=np.cos(m*np.pi*x[:,None]/width)*np.cos(n*np.pi*y[None,:]/height)
        fields.append(f.ravel()/np.linalg.norm(f));cut.append(299792458/(2*math.sqrt(epsilon_r))*math.sqrt((m/width)**2+(n/height)**2))
    F=np.asarray(fields);return dict(cutoff_Hz=cut,propagating=[frequency>q for q in cut],orthogonality=(F@F.T).tolist(),scope="rectangular scalar TE longitudinal modal orthogonality; not general full-vector port")
def optical_cascade(blocks: 'list[_EDAAny]') -> '_EDAAny':
    """Redheffer star product for matched modal bases, two-port blocks with n modes."""
    require(type(blocks) is list and 1<=len(blocks)<=100,"Cascade budget")
    def read(b: '_EDAAny') -> '_EDAAny':
        a=np.asarray(b,float);require(a.ndim==3 and a.shape[0]==a.shape[1] and a.shape[0]%2==0 and a.shape[-1]==2 and a.shape[0]<=64 and np.isfinite(a).all(),"2-port modal S")
        return a[...,0]+1j*a[...,1]
    A=read(blocks[0]);n=len(A)//2;I=np.eye(n)
    for b in blocks[1:]:
        B=read(b);require(B.shape==A.shape,"Consistent modal bases")
        a11,a12,a21,a22=A[:n,:n],A[:n,n:],A[n:,:n],A[n:,n:];b11,b12,b21,b22=B[:n,:n],B[:n,n:],B[n:,:n],B[n:,n:]
        X=np.linalg.solve(I-b11@a22,b11@a21);Y=np.linalg.solve(I-b11@a22,b12)
        A=np.block([[a11+a12@X,a12@Y],[b21@(a21+a22@X),b22+b21@a22@Y]])
    return np.stack([A.real,A.imag],axis=-1).tolist()
def kerr_split_step(field: '_EDAAny',dt: '_EDAAny',dz: '_EDAAny',steps: 'int',beta2: '_EDAAny',gamma: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    a=np.asarray(field,float);require(a.ndim==2 and a.shape[1]==2 and 4<=len(a)<=65536 and np.isfinite(a).all() and dt>0 and dz>0 and type(steps) is int and 1<=steps<=20000,"Kerr propagation")
    u=a[:,0]+1j*a[:,1];w=2*np.pi*np.fft.fftfreq(len(u),dt);phase=np.exp(.25j*beta2*w*w*dz);energy0=float(np.vdot(u,u).real)
    for _ in range(steps):
        u=np.fft.ifft(np.fft.fft(u)*phase);u*=np.exp(1j*gamma*abs(u)**2*dz);u=np.fft.ifft(np.fft.fft(u)*phase)
    return dict(field=np.stack([u.real,u.imag],axis=1).tolist(),relative_energy_error=abs(np.vdot(u,u).real-energy0)/max(energy0,1e-30),scope="1D lossless nonlinear Schrödinger envelope, not full-vector Kerr FDTD")
def fermi_half(eta: '_EDAAny') -> 'list[_EDAAny]':
    from scipy.integrate import quad
    from scipy.special import expit
    e=np.asarray(eta,float);require(e.ndim==1 and 1<=len(e)<=2000 and np.all(np.isfinite(e)) and np.max(abs(e))<=100,"Fermi integral envelope")
    return [float(2/math.sqrt(math.pi)*quad(lambda x:math.sqrt(x)*expit(v-x),0,max(80,v+80),epsabs=1e-12,epsrel=1e-10)[0]) for v in e]
def implant_profile(depth: '_EDAAny',dose: '_EDAAny',range_m: '_EDAAny',straggle: '_EDAAny',diffusivity: '_EDAAny',time_s: '_EDAAny') -> '_EDAAny':
    z=np.asarray(depth,float);require(z.ndim==1 and np.all(np.isfinite(z)) and dose>0 and range_m>=0 and straggle>0 and diffusivity>=0 and time_s>=0,"Implant profile")
    s=math.sqrt(straggle**2+2*diffusivity*time_s)
    return (dose/(math.sqrt(2*math.pi)*s)*np.exp(-.5*((z-range_m)/s)**2)).tolist()
def covariance(samples: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    a=np.asarray(samples,float);require(a.ndim==2 and a.shape[0]>=2 and a.shape[1]<=1000 and np.isfinite(a).all(),"Mismatch measurements")
    return dict(mean=np.mean(a,axis=0).tolist(),covariance=np.atleast_2d(np.cov(a,rowvar=False,ddof=1)).tolist())
def flicker_fit(frequency: '_EDAAny',noise: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    f=np.asarray(frequency,float);y=np.asarray(noise,float);require(f.ndim==1 and len(f)>=3 and y.shape==f.shape and np.all(f>0) and np.all(y>0),"Measured PSD")
    # Log-linear power-law fit, no white-noise baseline.
    slope,intercept=np.polyfit(np.log(f),np.log(y),1);pred=np.exp(intercept+slope*np.log(f))
    return dict(coefficient=float(np.exp(intercept)),exponent=float(-slope),relative_l2=float(np.linalg.norm(pred-y)/np.linalg.norm(y)))
def noise_integral(frequency: '_EDAAny',psd: '_EDAAny') -> 'float':
    f=np.asarray(frequency,float);s=np.asarray(psd,float);require(f.ndim==1 and len(f)>=2 and s.shape==f.shape and np.all(np.diff(f)>0) and np.all(f>=0) and np.all(s>=0) and np.isfinite(s).all(),"One-sided PSD")
    return float(np.sqrt(np.trapezoid(s,f)))
def thermal_shift(wavelength: '_EDAAny',group_index: '_EDAAny',dn_dT: '_EDAAny',delta_T: '_EDAAny',expansion: '_EDAAny',effective_index: '_EDAAny') -> '_EDAAny':
    require(wavelength>0 and group_index>0 and effective_index>0,"Ring resonance inputs")
    return wavelength/group_index*(dn_dT+effective_index*expansion)*delta_T
