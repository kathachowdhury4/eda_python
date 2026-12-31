"""Six-face matched split-field Yee FDTD, localized electric excitation.
Ideal isotropic or diagonal staggered materials, soft point electric dipole,
and frequency-domain probe transfer measurements. No antenna feed-port
impedance extraction, near-to-far transform or conformal mesh claim.
"""
from typing import Any as _EDAAny
import math
import numpy as np
from ..upgrade058.yee import _field,_diff,C0,Z0,EPS0
from ..spec import require

def solve(shape: '_EDAAny',spacing_m: '_EDAAny',epsilon_r: 'float'=1.,mu_r: 'float'=1.,conductivity_s_m: 'float'=0.,background_er: 'float'=1.,background_mr: 'float'=1.,pml_cells: 'int'=8,target_reflection: 'float'=1e-7,courant: 'float | int'=.9,steps: 'int'=420,source: '_EDAAny'=None,probes: '_EDAAny'=None,frequencies_hz: 'tuple[_EDAAny, ...]'=(8e9,10e9,12e9),store_every: 'int'=0,*,on_frame: '_EDAAny'=None,check: '_EDAAny'=None,runtime_stride: 'int'=0) -> 'dict[str, _EDAAny]':
    require(type(shape) in (list,tuple) and len(shape)==3 and all(type(x) is int and 18<=x<=96 for x in shape) and math.prod(shape)<=350000,'Open grid budget')
    require(type(spacing_m) in (list,tuple) and len(spacing_m)==3 and all(type(x) in (int,float) and math.isfinite(x) and x>0 for x in spacing_m),'Grid spacing')
    shape=tuple(shape);h=tuple(spacing_m)
    require(type(steps) is int and 40<=steps<=2000 and math.prod(shape)*steps<=180_000_000 and type(courant) in (int,float) and 0<courant<=.99,'Open FDTD CFL/step budget')
    require(type(pml_cells) is int and 4<=pml_cells<=min(shape)//4 and 0<target_reflection<.1,'PML thickness/target')
    require(all(type(x) in (int,float) and math.isfinite(x) and x>0 for x in (background_er,background_mr)),'Background properties')
    er=_field(epsilon_r,shape,True);mr=_field(mu_r,shape,True);sig=_field(conductivity_s_m,shape,False,True)
    border=np.ones(shape,bool);border[tuple(slice(pml_cells+1,n-pml_cells-1) for n in shape)]=False
    require(np.allclose(er[:,border],background_er,rtol=1e-12,atol=0) and np.allclose(mr[:,border],background_mr,rtol=1e-12,atol=0) and not np.any(sig[:,border]),'PML and adjacent cells must be homogeneous matched background')
    dt=courant*math.sqrt(float(er.min())*float(mr.min()))/(C0*math.sqrt(sum(1/x**2 for x in h)))
    def point(x: '_EDAAny') -> '_EDAAny':
        return type(x) is list and len(x)==3 and all(type(a) is int and pml_cells+2<=a<n-pml_cells-2 for a,n in zip(x,shape))
    require(type(source) is dict and set(source)=={'point','component','amplitude','frequency_hz','pulse_width_s','delay_s'} and point(source['point']) and type(source['component']) is int and 0<=source['component']<=2,'Dipole source schema')
    amp=source['amplitude'];f0=source['frequency_hz'];width=source['pulse_width_s'];delay=source['delay_s']
    require(all(type(x) in (int,float) and math.isfinite(x) and x>0 for x in (amp,f0,width,delay)) and delay>=3*width and steps*dt>delay+5*width,'Dipole pulse duration')
    require(type(probes) is list and 2<=len(probes)<=64 and all(type(p) is dict and set(p)=={'name','point','component'} and type(p['name']) is str and 1<=len(p['name'])<=48 and point(p['point']) and type(p['component']) is int and 0<=p['component']<=2 and p['point']!=source['point'] for p in probes) and len({p['name'] for p in probes})==len(probes),'Probe schema')
    require(type(frequencies_hz) in (tuple,list) and 1<=len(frequencies_hz)<=64 and all(type(f) in (int,float) and math.isfinite(f) and 0<f<.4/dt for f in frequencies_hz),'Spectrum sampling')
    require(C0/(max(max(frequencies_hz),f0)*math.sqrt(float(er.max())*float(mr.max())))/max(h)>=15,'At least 15 cells per minimum requested wavelength')
    require(type(store_every) is int and 0<=store_every<=steps and (not store_every or math.prod(shape)*(steps//store_every)<=1_500_000),'Frame storage budget')
    E=np.zeros((3,2,*shape));H=np.zeros_like(E);de=[];se=[];dh=[];sh=[]
    velocity=C0/math.sqrt(background_er*background_mr)
    damping_e=[];damping_h=[]
    for axis,n in enumerate(shape):
        def profile(offset: '_EDAAny') -> '_EDAAny':
            x=np.arange(n)+offset;depth=np.maximum(0,np.maximum(pml_cells-x,x-(n-pml_cells)))/pml_cells
            shp=[1,1,1];shp[axis]=n
            return (-4*velocity*math.log(target_reflection)/(2*pml_cells*h[axis])*depth**3).reshape(shp)
        damping_e.append(profile(0.));damping_h.append(profile(.5))
    for c in range(3):
        de.append([]);se.append([]);dh.append([]);sh.append([])
        for axis in range(3):
            x=(damping_e[axis]+sig[c]/(EPS0*er[c]))*dt/2;y=damping_h[axis]*dt/2
            de[c].append((1-x)/(1+x));se[c].append(dt*C0/(er[c]*(1+x)))
            dh[c].append((1-y)/(1+y));sh[c].append(dt*C0/(mr[c]*(1+y)))
    masks=np.ones((3,*shape),bool)
    for axis in range(3):
        for c in range(3):
            if c==axis:continue
            sl=[slice(None)]*4;sl[0]=c;sl[axis+1]=0;masks[tuple(sl)]=False
    cyc=((0,1,2),(1,2,0),(2,0,1))
    trace=np.zeros((len(probes),steps));energies=[];frames=[];waveform=np.zeros(steps)
    src=tuple(source['point']);sc=source['component']
    for i in range(steps):
        if check is not None and i%5==0:check()
        e=E.sum(axis=1)
        for c,j,k in cyc:
            H[c,0]=dh[c][j]*H[c,0]-sh[c][j]*_diff(e[k],j,h[j],True)
            H[c,1]=dh[c][k]*H[c,1]+sh[c][k]*_diff(e[j],k,h[k],True)
        m=H.sum(axis=1)
        for c,j,k in cyc:
            E[c,0]=(de[c][j]*E[c,0]+se[c][j]*_diff(m[k],j,h[j],False))*masks[c]
            E[c,1]=(de[c][k]*E[c,1]-se[c][k]*_diff(m[j],k,h[k],False))*masks[c]
        t=(i+1)*dt;wave=amp*math.exp(-((t-delay)/width)**2)*math.sin(2*math.pi*f0*(t-delay));waveform[i]=wave
        E[(sc,0,*src)]+=wave/2;E[(sc,1,*src)]+=wave/2
        e=E.sum(axis=1)
        for j,p in enumerate(probes):trace[j,i]=e[(p['component'],*p['point'])]
        # Field energy includes PML cells. The source and PML exchange energy;
        # this is diagnostic, not a closed-domain energy certificate.
        energy=.5*EPS0*math.prod(h)*float(np.sum(er*e*e+mr*m*m));energies.append(energy)
        if on_frame is not None and runtime_stride and ((i+1)%runtime_stride==0 or i+1==steps):
            on_frame(t,{"electric_V_m":np.linalg.norm(e,axis=0),"magnetic_A_m":np.linalg.norm(m/Z0,axis=0),"Ex_V_m":e[0],"Ey_V_m":e[1],"Ez_V_m":e[2],"Hx_A_m":m[0]/Z0,"Hy_A_m":m[1]/Z0,"Hz_A_m":m[2]/Z0},{"step":i+1,"energy_J":energy,"dt_s":dt})
        if store_every and (i+1)%store_every==0:frames.append({'step':i+1,'time_s':t,'electric_norm_v_m':np.linalg.norm(e,axis=0).tolist()})
    require(np.isfinite(E).all() and np.isfinite(H).all() and max(energies)<1e12*amp*amp*EPS0*math.prod(h),'Open Maxwell unstable')
    times=(np.arange(steps)+1)*dt;freq=np.asarray(frequencies_hz);K=np.exp(2j*np.pi*freq[:,None]*times[None,:]);spectrum=trace@K.T;source_spectrum=K@waveform
    require(np.min(abs(source_spectrum))>=1e-4*np.max(abs(source_spectrum)),'Weak source spectrum')
    spect=spectrum/source_spectrum
    peak=np.max(abs(trace),axis=1);late=np.max(abs(trace[:,-max(10,steps//10):]),axis=1)
    names=[p['name'] for p in probes]
    return {'status':'PASS','shape':list(shape),'spacing_m':list(h),'dt_s':dt,'frequencies_hz':freq.tolist(),'source':source,'probes':probes,'probe_transfer':{name:[{'real':float(z.real),'imag':float(z.imag),'magnitude':float(abs(z))} for z in row] for name,row in zip(names,spect)},'probe_trace_v_m':{name:row.tolist() for name,row in zip(names,trace)},'late_probe_fraction':{name:float(a/max(b,1e-30)) for name,a,b in zip(names,late,peak)},'time_s':times.tolist(),'electric_v_m':E.sum(axis=1).tolist(),'magnetic_a_m':(H.sum(axis=1)/Z0).tolist(),'energy_j':energies,'late_energy_fraction':energies[-1]/max(max(energies),1e-300),'frames':frames,'scope':'Six-face split-field PML open region, staggered full-vector pulse; localized electric point excitation and probe transfer, not general antenna radiation-pattern or absolute port calibration'}
