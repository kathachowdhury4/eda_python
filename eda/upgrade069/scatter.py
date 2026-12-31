"""3D split-field Yee FDTD, periodic transverse axes, absorbing z ports.
Pulsed uniform transverse electric excitation and baseline-subtracted zeroth
order scattering. Inhomogeneous diagonal dielectrics inside the active domain;
PML must be homogeneous and matching the incident/outgoing background.
"""
from typing import Any as _EDAAny
import math
import numpy as np
from ..spec import require
from ..upgrade058.yee import _geometry,_field,_diff,C0,Z0,EPS0
from ..errors import ValidationError

def _simulate(shape: '_EDAAny',h: '_EDAAny',er: '_EDAAny',mr: '_EDAAny',sigma: '_EDAAny',steps: '_EDAAny',dt: '_EDAAny',pml: '_EDAAny',target: '_EDAAny',source: '_EDAAny',left: '_EDAAny',right: '_EDAAny',background_er: '_EDAAny',background_mr: '_EDAAny',f0: '_EDAAny',pulse_width_s: '_EDAAny',delay_s: '_EDAAny',store_every: '_EDAAny') -> 'dict[str, _EDAAny]':
    E=np.zeros((3,2,*shape));H=np.zeros_like(E);damping_e=[];damping_h=[]
    velocity=C0/math.sqrt(background_er*background_mr)
    for axis,n in enumerate(shape):
        def damp(offset: '_EDAAny') -> '_EDAAny':
            if axis!=2:return np.zeros((1,1,1))
            x=np.arange(n)+offset;depth=np.maximum(0,np.maximum(pml-x,x-(n-pml)))/pml
            return (-(4)*velocity*math.log(target)/(2*pml*h[axis])*depth**3).reshape(1,1,n)
        damping_e.append(damp(0.));damping_h.append(damp(.5))
    de=[];se=[];dh=[];sh=[]
    # Material loss is applied to each split electric component, preserving loss on their sum.
    for c in range(3):
        de.append([]);se.append([]);dh.append([]);sh.append([])
        for axis in range(3):
            x=(damping_e[axis]+sigma[c]/(EPS0*er[c]))*dt/2
            de[c].append((1-x)/(1+x));se[c].append(dt*C0/(er[c]*(1+x)))
            y=damping_h[axis]*dt/2;dh[c].append((1-y)/(1+y));sh[c].append(dt*C0/(mr[c]*(1+y)))
    mask=np.ones((3,*shape),bool);mask[0,:,:,0]=False;mask[1,:,:,0]=False
    l=[];r=[];energies=[];frames=[]
    for i in range(steps):
        e=E.sum(axis=1)
        for c,j,k in ((0,1,2),(1,2,0),(2,0,1)):
            H[c,0]=dh[c][j]*H[c,0]-sh[c][j]*_diff(e[k],j,h[j],True)
            H[c,1]=dh[c][k]*H[c,1]+sh[c][k]*_diff(e[j],k,h[k],True)
        m=H.sum(axis=1)
        for c,j,k in ((0,1,2),(1,2,0),(2,0,1)):
            E[c,0]=(de[c][j]*E[c,0]+se[c][j]*_diff(m[k],j,h[j],False))*mask[c]
            E[c,1]=(de[c][k]*E[c,1]-se[c][k]*_diff(m[j],k,h[k],False))*mask[c]
        t=(i+1)*dt;wave=math.exp(-((t-delay_s)/pulse_width_s)**2)*math.sin(2*math.pi*f0*(t-delay_s))
        # Soft electric sheet, same excitation in calibration/reference solve.
        E[0,0,:,:,source]+=wave/2;E[0,1,:,:,source]+=wave/2
        e=E.sum(axis=1)
        l.append(float(np.mean(e[0,:,:,left])));r.append(float(np.mean(e[0,:,:,right])))
        energies.append(.5*EPS0*math.prod(h)*float(np.sum(er*e*e+mr*m*m)))
        if store_every and (i+1)%store_every==0:frames.append({'step':i+1,'time_s':t,'electric_norm_v_m':np.linalg.norm(e,axis=0).tolist()})
    require(np.isfinite(E).all() and np.isfinite(H).all() and max(energies)<1e12*max(math.prod(h)*EPS0,1e-30),'Driven Maxwell instability')
    return {'left':np.asarray(l),'right':np.asarray(r),'electric':E.sum(axis=1),'magnetic':H.sum(axis=1)/Z0,'energy_j':energies,'frames':frames}

def solve(shape: '_EDAAny',spacing_m: '_EDAAny',epsilon_r: '_EDAAny',mu_r: 'float'=1.,conductivity_s_m: 'float'=0.,background_er: 'float'=1.,background_mr: 'float'=1.,courant: 'float'=.9,steps: 'int'=1600,pml_cells: 'int'=14,target_reflection: 'float'=1e-8,source_plane: 'int'=25,left_monitor: 'int'=40,right_monitor: 'int'=100,center_frequency_hz: 'float'=10e9,pulse_width_s: 'float'=8e-11,delay_s: 'float'=3.2e-10,frequencies_hz: 'tuple[_EDAAny, ...]'=(7e9,10e9,13e9),store_every: 'int'=0) -> 'dict[str, _EDAAny]':
    shape,h=_geometry(shape,spacing_m,courant,steps)
    require(type(pml_cells) is int and 3<=pml_cells<=shape[2]//4 and 0<target_reflection<1,'PML controls')
    require(all(type(x) is int for x in (source_plane,left_monitor,right_monitor)) and pml_cells+2<=source_plane<left_monitor<right_monitor<shape[2]-pml_cells-2,'Ordered internal source/monitor planes')
    require(all(type(x) in (float,int) and math.isfinite(x) and x>0 for x in (background_er,background_mr,center_frequency_hz,pulse_width_s,delay_s)),'Background/pulse parameters')
    require(type(frequencies_hz) in (tuple,list) and 1<=len(frequencies_hz)<=128 and all(type(x) in (float,int) and math.isfinite(x) and x>0 for x in frequencies_hz),'Requested spectrum frequencies')
    require(type(store_every) is int and 0<=store_every<=steps and (not store_every or math.prod(shape)*(steps//store_every)<=2_000_000),'Frame budget')
    er=_field(epsilon_r,shape,True);mr=_field(mu_r,shape,True);sig=_field(conductivity_s_m,shape,False,True)
    # Source, ports and absorbing layers remain matched background. DUT lives between monitors.
    outside=np.ones(shape[2],bool);outside[left_monitor+1:right_monitor]=False
    require(np.allclose(er[:,:,:,outside],background_er,rtol=1e-12,atol=0) and np.allclose(mr[:,:,:,outside],background_mr,rtol=1e-12,atol=0) and np.all(sig[:,:,:,outside]==0),'Non-background material outside DUT monitor interval')
    dt=courant*math.sqrt(float(er.min())*float(mr.min()))/(C0*math.sqrt(sum(1/x**2 for x in h)))
    require(max(frequencies_hz)<.4/dt and center_frequency_hz<.4/dt and delay_s>=3*pulse_width_s and steps*dt>delay_s+5*pulse_width_s,'Time/frequency sampling envelope')
    # Frequencies should resolve the smallest dielectric wavelength to at least 10 cells.
    require(C0/(max(frequencies_hz)*math.sqrt(float(er.max())*float(mr.max())))/max(h)>=10,'Insufficient cells per minimum wavelength')
    common=(shape,h,steps,dt,pml_cells,target_reflection,source_plane,left_monitor,right_monitor,background_er,background_mr,center_frequency_hz,pulse_width_s,delay_s)
    ref=_simulate(shape,h,np.full_like(er,background_er),np.full_like(mr,background_mr),np.zeros_like(sig),*common[2:],0)
    dut=_simulate(shape,h,er,mr,sig,*common[2:],store_every)
    times=(np.arange(steps)+1)*dt;freq=np.asarray(frequencies_hz,dtype=float)
    kernels=np.exp(2j*np.pi*freq[:,None]*times[None,:])
    incident=kernels@ref['left'];trans_cal=kernels@ref['right'];reflection=kernels@(dut['left']-ref['left']);trans=kernels@dut['right']
    require(np.min(np.abs(incident))>=1e-4*np.max(np.abs(incident)) and np.min(np.abs(trans_cal))>=1e-4*np.max(np.abs(trans_cal)),'Calibration spectrum too weak')
    s11=reflection/incident;s21=trans/trans_cal
    R=np.abs(s11)**2;T=np.abs(s21)**2;A=1-R-T
    late=max(float(np.max(np.abs(x[-max(10,steps//10):]))/max(np.max(np.abs(x)),1e-30)) for x in (ref['left'],ref['right'],dut['left'],dut['right']))
    return {'status':'PASS','shape':list(shape),'spacing_m':list(h),'dt_s':dt,'frequencies_hz':freq.tolist(),'s11_real':s11.real.tolist(),'s11_imag':s11.imag.tolist(),'s21_real':s21.real.tolist(),'s21_imag':s21.imag.tolist(),'reflection_power':R.tolist(),'transmission_power':T.tolist(),'unaccounted_power':A.tolist(),'late_signal_peak_fraction':late,'time_s':times.tolist(),'calibration_left_v_m':ref['left'].tolist(),'calibration_right_v_m':ref['right'].tolist(),'dut_left_v_m':dut['left'].tolist(),'dut_right_v_m':dut['right'].tolist(),'electric_v_m':dut['electric'].tolist(),'magnetic_a_m':dut['magnetic'].tolist(),'energy_j':dut['energy_j'],'frames':dut['frames'],'scope':'3D staggered vector FDTD, matched split-field absorbing z layers and periodic transverse axes; calibrated normal-incidence co-polar zeroth-order S parameters, no arbitrary waveguide modes or higher-order diffraction accounting. S21 normalized to empty propagation; unaccounted power is not necessarily absorption.'}

def slab_reference(frequencies_hz: '_EDAAny',thickness_m: '_EDAAny',epsilon_r: '_EDAAny',mu_r: 'float'=1.,background_er: 'float'=1.,background_mr: 'float'=1.) -> 'dict[str, _EDAAny]':
    freq=np.asarray(frequencies_hz,dtype=float);n1=math.sqrt(background_er*background_mr);n2=math.sqrt(epsilon_r*mu_r);z1=math.sqrt(background_mr/background_er);z2=math.sqrt(mu_r/epsilon_r)
    r=(z2-z1)/(z2+z1);phase=np.exp(2j*math.pi*freq*n2*thickness_m/C0)
    refl=r*(1-phase**2)/(1-r*r*phase**2);tran=(1-r*r)*phase/(1-r*r*phase**2)
    return {'reflection_power':np.abs(refl)**2,'transmission_power':np.abs(tran)**2,'s11_magnitude':np.abs(refl),'s21_magnitude':np.abs(tran)}
