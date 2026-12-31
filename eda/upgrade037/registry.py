"""Independent high precision oracle, physical checks and measurable admission."""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
import math,time
import mpmath as mp
import numpy as np
from ..models import MODELS
from ..spec import clean,require
from ..upgrade036.registry import error
from . import kernels as k,mesh
N={
'D01-F09':(k.density_gradient,'quantum_potential_ev',dict(density=[1e21,math.nextafter(1e21,math.inf),1e21]),'Rationalized density gradient'),
'D01-F10':(k.negf,'transmission',dict(left_gamma=1e-200,right_gamma=1e-200,energy=1e-200),'Scale-free coherent transmission'),
'D04-F10':(k.diode_sweep,'series:probe_v',dict(supply=[-1.,0.,10.,100.]),'Monotone bracketed diode KCL'),
'D04-F19':(k.volterra,'fundamental,third',dict(amplitude=1e120,linear=1.,cubic=1e-150),'Compensated cubic harmonic balance'),
'D04-F22':(k.mixed,'final_voltage',dict(events=[[0.,1e100]],initial=0.,end=1e-20,tau=1.,threshold=1e79),'Cancellation-safe RC integrator'),
'D13-F07':(k.rlgc,'attenuation_np,phase_rad,z_magnitude',dict(l=1e100,c=1e100,frequency=1e100,length=1e-100,r=1e100,g=1e100),'Polar telegrapher solver'),
'D13-F08':(k.tline,'attenuation_np,phase_rad,z0_magnitude',dict(l=1e100,c=1e100,f=1e100,length=1e-100,r=1e100,g=1e100),'Scaled lossy line solution'),
'D14-F16':(k.drude,'real_epsilon,imag_epsilon',dict(einf=1.,wp=math.nextafter(1.,math.inf),omega=1.,gamma=1e-8),'Cancellation-safe Drude dispersion'),
'D14-F17':(k.lorentz,'real_epsilon,imag_epsilon',dict(w0=1e100,omega=math.nextafter(1e100,math.inf),gamma=1e80),'Factored resonant dispersion'),
'D17-F07':(k.lognormal,'survival',dict(t=1e-200,median=1e150,sigma=1000.),'Log-space reliability'),
'D17-F08':(k.arrhenius,'lifetime_ratio',dict(t=math.nextafter(350.,math.inf),tref=350.,ea=1e15),'Near-reference temperature difference'),
'D17-F09':(k.coffin,'cycles',dict(strain_amplitude=1e-200,ductility=1e150,exponent=-2.),'Scaled fatigue life'),
'D17-F10':(k.darveaux,'cycles',dict(energy=1e100,a=1e-150,b=4.,c=1.,d=1.,crack_length=1.),'Log-domain solder fatigue'),
'D18-F21':(k.tsv,'resistance_ohm,thermal_conductance_w_k',dict(radius=1e-200,length=1e-150,resistivity=1e-150,conductivity=1e150),'Log-domain via multiphysics'),
'D18-F23':(k.bond,'yield_fraction',dict(sigma=1e-150,tolerance=1e150),'Stable radial alignment yield'),
}
D={'D18-F10':(mesh.heal,dict(vertices=[[i*1.,0.,0.] for i in range(1000)],tolerance=.1),'Spatial hash vertex healing')}
def observe(out: '_EDAAny',key: '_EDAAny') -> '_EDAAny':
    if key.startswith('series:'):return np.asarray(out['series'][key.split(':')[1]],float)
    if key=='quantum_potential_ev':return np.asarray(out[key],float)
    return np.asarray([out['metrics'][x] for x in key.split(',')],float)
def reference(fid: '_EDAAny',p: '_EDAAny') -> '_EDAAny':
    with mp.workdps(100):
        a={x:mp.mpf(y) for x,y in p.items() if type(y) in (int,float)}
        if fid=='D01-F09':
            v=[mp.sqrt(x) for x in p['density']];c=-mp.mpf(k.HBAR)**2/(2*mp.mpf(k.M0)*mp.mpf(k.Q)*a['mass_ratio']*a['spacing']**2)
            z=[c*(v[i-1]+v[(i+1)%len(v)]-2*v[i])/v[i] for i in range(len(v))]
        elif fid=='D01-F10':z=[a['left_gamma']*a['right_gamma']/((a['energy']-a['level'])**2+(a['left_gamma']+a['right_gamma'])**2/4)]
        elif fid=='D04-F10':
            z=[]
            for vv in p['supply']:
                v=mp.mpf(vv);lo=min(0,v);hi=max(0,v)
                for _ in range(355):
                    m=(lo+hi)/2
                    f=m+a['resistance']*a['isat']*mp.expm1(m/a['thermal_voltage'])-v
                    if f>0:hi=m
                    else:lo=m
                z.append((lo+hi)/2)
        elif fid=='D04-F19':
            x=a['amplitude'];w=a['cubic']*x**3;z=[a['linear']*x+3*w/4,-w/4]
        elif fid=='D04-F22':
            v=a['initial']
            for (t,u),(nt,_) in zip(p['events'],p['events'][1:]+[[p['end'],0]]):
                u=mp.mpf(u);v=u+(v-u)*mp.exp(-(mp.mpf(nt)-mp.mpf(t))/a['tau'])
            z=[v]
        elif fid in ('D13-F07','D13-F08'):
            w=2*mp.pi*a.get('f',a.get('frequency'));A=a['r']+1j*w*a['l'];B=a['g']+1j*w*a['c'];q=mp.sqrt(A*B)*a['length'];z=[q.real,q.imag,abs(mp.sqrt(A/B))]
        elif fid=='D14-F16':
            e=a['einf']-a['wp']**2/(a['omega']**2-1j*a['gamma']*a['omega']);z=[e.real,e.imag]
        elif fid=='D14-F17':
            e=a['einf']+a['strength']*a['w0']**2/(a['w0']**2-a['omega']**2+1j*a['gamma']*a['omega']);z=[e.real,e.imag]
        elif fid=='D17-F07':z=[mp.erfc(mp.log(a['t']/a['median'])/(a['sigma']*mp.sqrt(2)))/2]
        elif fid=='D17-F08':z=[mp.exp(a['ea']/mp.mpf(k.K)*(1/a['t']-1/a['tref']))]
        elif fid=='D17-F09':z=[(a['strain_amplitude']/a['ductility'])**(1/a['exponent'])/2]
        elif fid=='D17-F10':z=[a['a']*a['energy']**a['b']+a['crack_length']/(a['c']*a['energy']**a['d'])]
        elif fid=='D18-F21':
            area=mp.pi*a['radius']**2;z=[a['resistivity']*a['length']/area,a['conductivity']*area/a['length']]
        elif fid=='D18-F23':z=[-mp.expm1(-(a['tolerance']/a['sigma'])**2/2)]
        else:raise KeyError(fid)
        return np.array([float(x) for x in z])
def checks(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> 'dict[str, _EDAAny]':
    m=o['metrics']
    if fid=='D01-F09':ok=len(o['quantum_potential_ev'])==len(p['density']) and m['max_abs_ev']==max(abs(x) for x in o['quantum_potential_ev'])
    elif fid=='D01-F10':ok=0<=m['transmission']<=1+1e-14
    elif fid=='D04-F10':
        ok=True
        for v,x in zip(p['supply'],o['series']['probe_v']):
            lhs=(v-x)/p['resistance'];rhs=p['isat']*math.expm1(x/p['thermal_voltage'])
            ok &= min(v,0)<=x<=max(v,0) and math.isclose(lhs,rhs,rel_tol=1e-9,abs_tol=1e-13)
    elif fid=='D04-F22':
        # Independent high-precision segment crossing times.
        with mp.workdps(90):
            v=mp.mpf(p['initial']);tau=mp.mpf(p['tau']);th=mp.mpf(p['threshold']);hits=[]
            for (t,u),(nt,_) in zip(p['events'],p['events'][1:]+[[p['end'],0]]):
                t,u,nt=map(mp.mpf,(t,u,nt));z=u+(v-u)*mp.exp(-(nt-t)/tau)
                if (v<th<=z) or (v>th>=z):hits.append(float(t-tau*mp.log((th-u)/(v-u))))
                v=z
            ok=len(hits)==m['crossings'] and len(hits)==len(o['crossing_times']) and all(math.isclose(a,b,rel_tol=1e-10,abs_tol=1e-300) for a,b in zip(hits,o['crossing_times']))
    elif fid in ('D14-F16','D14-F17'):ok=m['imag_epsilon']<=0
    elif fid=='D04-F19':ok=math.isfinite(m['third'])
    elif fid in ('D17-F07','D18-F23'):ok=all(0<=v<=1 for v in m.values())
    else:ok=all(v>=0 for v in m.values())
    return {'physical_and_exact_invariants':bool(ok)}
def certify(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> '_EDAAny':
    if fid=='D18-F10':
        unique=[];mapping=[]
        for v in p['vertices']:
            candidates=[i for i,w in enumerate(unique) if math.dist(v,w)<=p['tolerance']]
            if candidates:mapping.append(min(candidates))
            else:mapping.append(len(unique));unique.append(v)
        return o['mapping']==mapping and o['vertices']==unique and o['metrics']['unique']==len(unique)
    raise KeyError(fid)
def compare(fid: '_EDAAny',parameters: '_EDAAny'=None,*,include_output: 'bool'=True) -> 'dict[_EDAAny, _EDAAny]':
    model=MODELS[fid];p=model.parameters(parameters);entries=N if fid in N else D;fn=entries[fid][0];r=[];outputs={}
    ref=reference(fid,p) if fid in N else None
    for name,f in [('core',model.solver),('upgrade',fn)]:
        try:
            times=[]
            for _ in range(3):
                t=time.perf_counter();o=clean(f(**p));times.append(time.perf_counter()-t)
            if fid in N:err=error(observe(o,N[fid][1]),ref);ch=checks(fid,p,o)
            else:ch={'exact_independent_verification':bool(certify(fid,p,o))};err=0. if all(ch.values()) else 1.
            grade=100*max(0.,1-err);r.append(dict(option=name,grade=grade,error=err,eligible=grade>=95 and all(ch.values()),checks=ch,seconds=float(np.median(times))));outputs[name]=o
        except Exception as e:r.append(dict(option=name,grade=None,eligible=False,failure=type(e).__name__,message=_eda_handled_error(e)[:160]))
    c,u=r;improved=u['eligible'] and (not c['eligible'] or (c['error']>1e-14 and u['error']<c['error']*.5) or u['seconds']*2<c['seconds'])
    pick='upgrade' if improved else 'core' if c['eligible'] else None
    ret=dict(family_id=fid,upgrade_id=fid+'-U037',principle=entries[fid][-1],comparison=r,material_improvement=improved,selected=pick,scope=model.scope)
    if include_output:ret['output']=outputs.get(pick)
    return ret
from . import routing
D.update({'D10-F01':(routing.lee,dict(rows=180,cols=180,start=[0,0],goal=[179,179],blocked=[]),'Integer FIFO shortest maze route'),
'D10-F02':(routing.astar,dict(rows=180,cols=180,start=[0,0],goal=[179,179],blocked=[]),'Goal-directed A-star tie-break')})
_old_certify=certify
def certify(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> '_EDAAny':
    return routing.certify(p,o) if fid in ('D10-F01','D10-F02') else _old_certify(fid,p,o)
