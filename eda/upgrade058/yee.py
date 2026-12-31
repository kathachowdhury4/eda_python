"""3D vector Maxwell Yee grid, periodic boundary, passive lossy dielectrics.
SI units; staggered E edges and H faces. No claim of open-boundary/PML or
general CAD-conformal scattering. Materials are specified at staggered DOFs.
"""
from typing import Any as _EDAAny
import math
import numpy as np
from ..spec import require
EPS0=8.8541878128e-12
MU0=1.25663706212e-6
C0=1/math.sqrt(EPS0*MU0)
Z0=math.sqrt(MU0/EPS0)

def _diff(x: '_EDAAny',axis: '_EDAAny',h: '_EDAAny',forward: '_EDAAny') -> '_EDAAny':
    return (np.roll(x,-1,axis=axis)-x)/h if forward else (x-np.roll(x,1,axis=axis))/h
def curl(F: '_EDAAny',h: '_EDAAny',forward: '_EDAAny') -> '_EDAAny':
    return np.stack([_diff(F[2],1,h[1],forward)-_diff(F[1],2,h[2],forward),_diff(F[0],2,h[2],forward)-_diff(F[2],0,h[0],forward),_diff(F[1],0,h[0],forward)-_diff(F[0],1,h[1],forward)])
def div(F: '_EDAAny',h: '_EDAAny',forward: '_EDAAny') -> '_EDAAny':
    return sum(_diff(F[i],i,h[i],forward) for i in range(3))
def _field(a: '_EDAAny',shape: '_EDAAny',positive: 'bool'=False,nonnegative: 'bool'=False) -> '_EDAAny':
    x=np.array(a,dtype=float)
    if x.ndim==0:x=np.full((3,*shape),float(x))
    elif x.shape==tuple(shape):x=np.broadcast_to(x,(3,*shape)).copy()
    require(x.shape==(3,*shape) and np.isfinite(x).all(),'Staggered field/material shape')
    require(not positive or np.min(x)>0,'Positive material')
    require(not nonnegative or np.min(x)>=0,'Passive conductivity')
    return x
def _geometry(shape: '_EDAAny',spacing: '_EDAAny',courant: '_EDAAny',steps: 'int') -> 'tuple[_EDAAny, ...]':
    require(isinstance(shape,(list,tuple)) and len(shape)==3 and all(type(n)is int and 4<=n<=128 for n in shape) and math.prod(shape)<=500000,'3D cell budget')
    require(isinstance(spacing,(list,tuple)) and len(spacing)==3 and all(type(h) in (int,float) and math.isfinite(h) and h>0 for h in spacing),'SI grid spacing')
    require(type(steps)is int and 1<=steps<=2000 and math.prod(shape)*steps<=60_000_000 and 0<courant<=1,'CFL/step budget')
    return tuple(shape),tuple(spacing)
def timestep(h: '_EDAAny',er: '_EDAAny',mr: '_EDAAny',courant: '_EDAAny') -> '_EDAAny':
    return courant*math.sqrt(float(np.min(er))*float(np.min(mr)))/(C0*math.sqrt(sum(1/x**2 for x in h)))
def _energy(E: '_EDAAny',H0: '_EDAAny',H1: '_EDAAny',er: '_EDAAny',mr: '_EDAAny',volume: '_EDAAny') -> '_EDAAny':
    return .5*EPS0*volume*float(np.sum(er*E*E+mr*H0*H1))

def solve(shape: '_EDAAny',spacing: '_EDAAny',epsilon_r: '_EDAAny',mu_r: '_EDAAny',conductivity_s_m: '_EDAAny',courant: '_EDAAny',steps: '_EDAAny',initial_e: '_EDAAny',initial_h_a_m: '_EDAAny',store_every: 'int'=0) -> 'dict[_EDAAny, _EDAAny]':
    shape,h=_geometry(shape,spacing,courant,steps);er=_field(epsilon_r,shape,positive=True);mr=_field(mu_r,shape,positive=True);sigma=_field(conductivity_s_m,shape,nonnegative=True);E=_field(initial_e,shape);H=Z0*_field(initial_h_a_m,shape)
    require(type(store_every)is int and 0<=store_every<=steps and (not store_every or (steps//store_every<=100 and math.prod(shape)*(steps//store_every)<=5_000_000)),'Frame budget')
    dt=timestep(h,er,mr,courant);vol=math.prod(h);loss=sigma*dt/(2*EPS0*er);A=(1-loss)/(1+loss);B=dt*C0/(er*(1+loss));Hm=dt*C0/mr
    Hnext=H-Hm*curl(E,h,True);ini=_energy(E,H,Hnext,er,mr,vol);energy=[ini];ohmic=[0.];rho0=div(er*E,h,False);b0=div(mr*H,h,True);charge_res=0.;mag_res=0.;frames=[];loss_total=0.
    for n in range(steps):
        Hnew=H-Hm*curl(E,h,True);Enew=A*E+B*curl(Hnew,h,False);average=.5*(E+Enew)
        loss_total+=dt*vol*float(np.sum(sigma*average*average))
        rho=div(er*Enew,h,False);jdiv=div(sigma*average,h,False)
        charge_res=max(charge_res,float(np.max(abs(rho-div(er*E,h,False)+dt/EPS0*jdiv))))
        mag_res=max(mag_res,float(np.max(abs(div(mr*Hnew,h,True)-b0))))
        E,H=Enew,Hnew;Hnext=H-Hm*curl(E,h,True);energy.append(_energy(E,H,Hnext,er,mr,vol));ohmic.append(loss_total)
        if store_every and (n+1)%store_every==0:frames.append(dict(step=n+1,time_s=(n+1)*dt,electric_norm=np.linalg.norm(E,axis=0).tolist()))
    scale=max(abs(ini),max(map(abs,energy)),loss_total,1e-300);balance=max(abs(x+y-ini) for x,y in zip(energy,ohmic))/scale
    require(np.isfinite(E).all() and np.isfinite(H).all() and balance<=1e-7,'3D discrete energy balance failed')
    return dict(scope='3D staggered full-vector Maxwell, periodic domain, diagonal staggered isotropic/anisotropic material; no PML',shape=list(shape),spacing_m=list(h),dt_s=dt,steps=steps,electric_v_m=E.tolist(),magnetic_a_m=(H/Z0).tolist(),electric_time_s=steps*dt,magnetic_time_s=(steps-.5)*dt,energy_j=energy,ohmic_energy_j=ohmic,relative_energy_balance=balance,charge_continuity_max_abs=charge_res,magnetic_divergence_drift_max_abs=mag_res,initial_electric_displacement_divergence_max_abs=float(np.max(abs(rho0))),initial_magnetic_divergence_max_abs=float(np.max(abs(b0))),frames=frames)

def plane_wave(shape: '_EDAAny',spacing: '_EDAAny',epsilon_r: '_EDAAny',mu_r: '_EDAAny',courant: '_EDAAny',steps: '_EDAAny',mode: '_EDAAny',polarization: '_EDAAny',amplitude: 'float'=1.,store_every: 'int'=0) -> '_EDAAny':
    shape,h=_geometry(shape,spacing,courant,steps)
    require(all(type(x) in (int,float) and math.isfinite(x) and x>0 for x in (epsilon_r,mu_r,amplitude)),'Homogeneous material')
    require(len(mode)==3 and all(type(m)is int and abs(m)<n/2 for m,n in zip(mode,shape)) and any(mode),'Wave mode')
    k=2*np.pi*np.array(mode)/np.array(shape)/np.array(h);kd=2*np.sin(k*np.array(h)/2)/np.array(h);km=np.linalg.norm(kd);u=np.asarray(polarization,float);require(u.shape==(3,) and np.isfinite(u).all(),'Polarization')
    u=u-kd*(u@kd)/(km*km);norm=np.linalg.norm(u);require(norm>1e-12,'Polarization parallel to propagation');u=u/norm*amplitude
    dt=courant*math.sqrt(epsilon_r*mu_r)/(C0*math.sqrt(sum(1/x**2 for x in h)));omega=2/dt*math.asin(C0*dt*km/(2*math.sqrt(epsilon_r*mu_r)));Hamp=math.sqrt(epsilon_r/mu_r)*np.cross(kd/km,u)/Z0
    grid=np.indices(shape,dtype=float);phase=sum(k[i]*h[i]*grid[i] for i in range(3));E=[];H=[]
    for i in range(3):
        E.append(u[i]*np.cos(phase+.5*k[i]*h[i]));H.append(Hamp[i]*np.cos(phase+.5*sum(k[j]*h[j] for j in range(3) if j!=i)+.5*omega*dt))
    out=solve(shape,h,epsilon_r,mu_r,0.,courant,steps,E,H,store_every);out['plane_wave']=dict(mode=list(mode),polarization=u.tolist(),discrete_wavenumber=kd.tolist(),omega_rad_s=omega,continuum_omega_rad_s=C0*np.linalg.norm(k)/math.sqrt(epsilon_r*mu_r),amplitude=amplitude,phase_velocity_m_s=omega/np.linalg.norm(k));return out
