"""Model-specific upgrade candidates: independently executed and compared against high precision references."""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
import math,time,threading
import numpy as np
import mpmath as mp
from ..models import MODELS
from ..spec import require,clean
from . import kernels as k
LOCK=threading.RLock()
# model, metric (series if specified), principle, difficult independently checkable case
CANDIDATES={
'D01-F04':(k.energy,'temperature_k','Carrier energy relaxation',dict(field=1e12,time=1e-30,initial=300.)),
'D01-F05':(k.momentum,'velocity_m_s','Momentum relaxation',dict(field=1e20,time=1e-30,velocity=1.)),
'D01-F06':(k.bte,'series:forward,backward','Conservative collision/transport generator',dict(forward=[2.,0.,1.],backward=[0.,2.,1.],dt=.4,steps=3)),
'D02-F03':(k.diffusion,'series:concentration','No-flux particle conservation',dict(concentration=[1.,5.,0.],dt=1.,steps=4)),
'D02-F06':(k.collision,'ion_energy_ev','Elastic energy partition',dict(mass_ion=28.,mass_target=math.nextafter(28.,math.inf))),
'D02-F12':(k.cluster,'cluster_m3','Dopant conservation',dict(rate=1e-40,time=.1)),
'D02-F14':(k.conformal,'coating_volume_m3','Steiner coating volume',dict(thickness=1e-18)),
'D02-F15':(k.directional,'thickness_m','Nonnegative projected deposition',dict(angle_deg=90.)),
'D02-F16':(k.sputter,'thickness_m','Nonnegative projected sputter flux',dict(angle_deg=90.)),
'D02-F19':(k.wet_etch,'remaining_m','Planar etch material balance',dict(rate=.1,time=3.,initial=math.nextafter(.3,math.inf))),
'D02-F20':(k.plasma_etch,'remaining_m','Anisotropic recession balance',dict(vertical_rate=.1,time=3.,initial=math.nextafter(.3,math.inf))),
'D02-F23':(k.cmp,'remaining_m','Preston removal balance',dict(k=.1,pressure=3.,speed=1.,time=1.,initial=math.nextafter(.3,math.inf))),
'D02-F25':(k.cd_yield,'yield_fraction','Bounded Gaussian probability',dict(mean=1.,sigma=.1,lower=2.,upper=2.01)),
'D03-F02':(k.schottky,'current_a','Thermionic emission and bias sign',dict(barrier_ev=20.,voltage=2.3)),
'D09-F10':(k.weighted_wire,'smooth_wirelength','Translation invariance',dict(points=[[1e15,1e15],[1e15+1,1e15+2]],gamma=.1)),
'D10-F16':(k.elmore,'delay_s','Positive RC ladder and O(n) suffix accumulation',dict(resistances=[1.]*1000,capacitances=[1.]+[1e-15]*999)),
'D11-F10':(k.sta_rc,'delay_s','RC tree first moment via prefix assembly',dict(resistances=[1.]*1000,capacitances=[1.]+[1e-15]*999)),
'D11-F05':(k.uncertainty,'uncertainty_ns','Independent jitter quadratic norm',dict(sigmas=[3e-200,4e-200],deterministic=0.)),
'D11-F13':(k.ocv,'early_ns,late_ns','Timing derate bounds',dict(delays=[1.]+[1e-16]*9999)),
'D11-F15':(k.ssta,'mean_ns,sigma_ns','Mean and variance aggregation',dict(means=[1.,-1.,1e-16],sigmas=[3e-200,4e-200,0.])),
'D12-F12':(k.clock_gating,'saved_w','Clock energy balance',dict(capacitance=1.,overhead_cap=1e-16,active_fraction=1.,voltage=1.,frequency=1.)),
'D13-F05':(k.mutual,'energy_j','Capacitive energy positivity',dict(c1=1e-20,c2=1e-20,mutual=1.,v1=1.,v2=1.)),
'D14-F19':(k.coupled_mode,'through_power','Lossless optical power conservation',dict(kappa=math.pi/2,length=1.)),
'D15-F04':(k.thermal_rc,'temperature_k','Passive thermal energy response',dict(power=1e20,time=1e-16)),
'D17-F11':(k.miner,'damage','Fatigue damage sum',dict(cycles=[.1,.1,.1],lives=[.30000000000000004]*3)),
'D17-F12':(k.miner2,'damage','Fatigue damage sum',dict(cycles=[.1,.1,.1],allowable=[.30000000000000004]*3)),
'D18-F11':(k.sdf,'distance_m','Signed distance norm',dict(point=[3e-200,4e-200,1e-200],half_extent=[1e-201,1e-201,1e-201])),
'D18-F14':(k.stack_dielectric,'effective_epsilon','Dielectric series homogenization',dict(thicknesses=[1e-250,2e-250],epsilon_r=[1e100,2e100])),
'D18-F24':(k.composite,'k_through,k_in_plane','Series/parallel thermal conservation',dict(thicknesses=[1e-250,2e-250],conductivities=[1e100,2e100])),
}
def reference(fid: '_EDAAny',p: '_EDAAny') -> '_EDAAny':
    if (fid=="D01-F06" and len(p["forward"])>20) or (fid=="D02-F03" and len(p["concentration"])>20):
        from ..upgrade065.transport_reference import reference as uniformization
        with LOCK:return uniformization(fid,p)[0]
    with LOCK,mp.workdps(90):
        a={x:mp.mpf(y) for x,y in p.items() if type(y) in (int,float)}
        def arr(name: '_EDAAny') -> 'list[_EDAAny]':return list(map(mp.mpf,p[name]))
        if fid=='D01-F04':
            s=a['lattice']+2*mp.mpf(k.Q)*a['mobility']*a['field']**2*a['tau']/(3*mp.mpf(k.K))
            val=s+(a['initial']-s)*mp.exp(-a['time']/a['tau'])
        elif fid=='D01-F05':
            s=a['charge_mass']*a['field']*a['tau'];val=s+(a['velocity']-s)*mp.exp(-a['time']/a['tau'])
        elif fid=='D01-F06':
            f,b=arr('forward'),arr('backward');n=len(f);require(n<=20,'independent reference mesh bound')
            A=mp.matrix(2*n);q=a['speed']/a['dx'];h=1/(2*a['tau'])
            for j in range(n):
                A[j,j]=-q-h;A[j,(j-1)%n]=q;A[j,n+j]=h
                A[n+j,n+j]=-q-h;A[n+j,n+(j+1)%n]=q;A[n+j,j]=h
            val=list(mp.expm(A*a['dt']*a['steps'])*mp.matrix(f+b))
        elif fid=='D02-F03':
            f=arr('concentration');D=[a['d0']*(1+a['scale']*d) for d in arr('defects')];n=len(f);require(n<=20,'independent reference mesh bound')
            A=mp.matrix(n)
            for j in range(n-1):
                w=2*D[j]*D[j+1]/(D[j]+D[j+1])/a['dx']**2
                A[j,j]-=w;A[j+1,j+1]-=w;A[j,j+1]+=w;A[j+1,j]+=w
            val=list(mp.expm(A*a['dt']*a['steps'])*mp.matrix(f))
        elif fid=='D02-F06':
            # Derive ion outgoing velocity from momentum balance.
            val=a['energy']*((a['mass_ion']-a['mass_target'])/(a['mass_ion']+a['mass_target']))**2
        elif fid=='D02-F12':val=(a['initial']-a['initial']/(1+2*a['rate']*a['initial']*a['time']))/2
        elif fid=='D02-F14':
            w,d,h,t=[a[x] for x in ('width','depth','height','thickness')];val=2*(w*d+w*h+d*h)*t+mp.pi*(w+d+h)*t*t+4*mp.pi*t**3/3
        elif fid in ('D02-F15','D02-F16'):
            cos=mp.cos(a['angle_deg']*mp.pi/180) if a['angle_deg']<90 else 0
            val=a.get('rate',a.get('normal_rate'))*a['time']*cos**a.get('exponent',1)
        elif fid in ('D02-F19','D02-F20','D02-F23'):
            d=(a['rate'] if fid=='D02-F19' else a['vertical_rate'] if fid=='D02-F20' else a['k']*a['pressure']*a['speed'])*a['time'];val=max(0,a['initial']-d)
        elif fid=='D02-F25':
            lo=(a['lower']-a['mean'])/a['sigma'];hi=(a['upper']-a['mean'])/a['sigma']
            val=mp.quad(lambda x:mp.exp(-x*x/2)/mp.sqrt(2*mp.pi),[lo,hi])
        elif fid=='D03-F02':
            vt=mp.mpf(k.KE)*a['temperature'];val=a['area']*a['richardson']*a['temperature']**2*mp.exp(-a['barrier_ev']/vt)*mp.expm1(a['voltage']/(a['ideality']*vt))
        elif fid=='D09-F10':
            val=0
            for j in range(2):
                x=[mp.mpf(z[j]) for z in p['points']];g=a['gamma'];w=[mp.exp((z-max(x))/g) for z in x];v=[mp.exp((min(x)-z)/g) for z in x]
                val+=mp.fdot(x,w)/sum(w)-mp.fdot(x,v)/sum(v)
        elif fid in ('D10-F16','D11-F10'):
            r,c=arr('resistances'),arr('capacitances');s=0;v=[]
            for x,y in zip(r,c):s+=x;v.append(s*y)
            val=mp.fsum(v)
        elif fid=='D11-F05':val=a['deterministic']+a['multiplier']*mp.sqrt(mp.fsum(x*x for x in arr('sigmas')))
        elif fid=='D11-F13':val=[a['early']*mp.fsum(arr('delays')),a['late']*mp.fsum(arr('delays'))]
        elif fid=='D11-F15':val=[mp.fsum(arr('means')),mp.sqrt(mp.fsum(x*x for x in arr('sigmas')))]
        elif fid=='D12-F12':val=(a['capacitance']-a['capacitance']*a['active_fraction']-a['overhead_cap'])*a['voltage']**2*a['frequency']
        elif fid=='D13-F05':
            v1,v2=a['v1'],a['v2'];C=mp.matrix([[a['c1']+a['mutual'],-a['mutual']],[-a['mutual'],a['c2']+a['mutual']]]);x=mp.matrix([v1,v2]);val=(x.T*C*x)[0]/2
        elif fid=='D14-F19':val=mp.cos(a['kappa']*a['length'])**2
        elif fid=='D15-F04':val=a['ambient']+a['power']*a['r']*(1-mp.exp(-a['time']/(a['r']*a['c'])))
        elif fid in ('D17-F11','D17-F12'):val=mp.fsum(x/y for x,y in zip(arr('cycles'),arr('lives' if fid=='D17-F11' else 'allowable')))
        elif fid=='D18-F11':
            x=[abs(i)-j for i,j in zip(arr('point'),arr('half_extent'))];val=mp.sqrt(mp.fsum(max(0,i)**2 for i in x))+min(max(x),0)
        elif fid=='D18-F14':
            t,e=arr('thicknesses'),arr('epsilon_r');val=mp.fsum(t)/mp.fsum(x/y for x,y in zip(t,e))
        elif fid=='D18-F24':
            t,e=arr('thicknesses'),arr('conductivities');val=[mp.fsum(t)/mp.fsum(x/y for x,y in zip(t,e)),mp.fdot(t,e)/mp.fsum(t)]
        else:raise KeyError(fid)
        return np.asarray([float(v) for v in val] if isinstance(val,list) else [float(val)])

def observe(out: '_EDAAny',key: '_EDAAny') -> '_EDAAny':
    if key.startswith('series:'):
        return np.concatenate([np.atleast_1d(out['series'][x]) for x in key[7:].split(',')]).astype(float)
    return np.asarray([out['metrics'][x] for x in key.split(',')],float)

def error(a: '_EDAAny',b: '_EDAAny') -> '_EDAAny':
    require(a.shape==b.shape and np.all(np.isfinite(a)) and np.all(np.isfinite(b)),'finite shape')
    # Componentwise worst relative error (one tiny observable cannot be hidden by another).
    d=np.abs(a-b);e=np.divide(d,np.abs(b),out=np.where(d==0,0.,np.inf),where=b!=0)
    return min(1e300,float(np.max(e)))

def principles(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> '_EDAAny':
    m=o['metrics'];s=o['series'];checks={}
    if fid=='D01-F04':checks['positive_temperature']=m['temperature_k']>0
    elif fid=='D01-F05':checks['relaxation_bound']=min(p['velocity'],p['charge_mass']*p['field']*p['tau'])<=m['velocity_m_s']<=max(p['velocity'],p['charge_mass']*p['field']*p['tau'])
    elif fid=='D01-F06':checks['conservation']=math.isclose(m['total'],sum(p['forward']+p['backward']),rel_tol=1e-10);checks['positivity']=min(s['forward']+s['backward'])>=-1e-12
    elif fid=='D02-F03':checks['conservation']=math.isclose(m['total_dose'],sum(p['concentration'])*p['dx'],rel_tol=1e-10);checks['positivity']=min(s['concentration'])>=-1e-12
    elif fid=='D02-F06':checks['energy_balance']=math.isclose(m['ion_energy_ev']+m['target_energy_ev'],p['energy'],rel_tol=1e-12)
    elif fid=='D02-F12':checks['atom_balance']=math.isclose(m['active_m3']+2*m['cluster_m3'],p['initial'],rel_tol=1e-12);checks['positive']=m['cluster_m3']>=0
    elif fid=='D02-F14':checks['coating_positive']=m['coating_volume_m3']>=0
    elif fid in ('D02-F15','D02-F16'):checks['deposition_positive']=m['thickness_m']>=0
    elif fid in ('D02-F19','D02-F20','D02-F23'):checks['etch_bounds']=0<=m['remaining_m']<=p['initial']
    elif fid=='D02-F25':checks['probability_bounds']=0<=m['yield_fraction']<=1
    elif fid=='D03-F02':checks['bias_sign']=m['current_a']==0 or math.copysign(1,m['current_a'])==math.copysign(1,p['voltage'])
    elif fid=='D09-F10':checks['geometry_bounds']=m['smooth_wirelength']>=0
    elif fid in ('D10-F16','D11-F10'):checks['passive_delay']=m['delay_s']>=0
    elif fid=='D11-F05':checks['nonnegative_uncertainty']=m['uncertainty_ns']>=p['deterministic']
    elif fid=='D11-F13':checks['derate_order']=m['late_ns']>=m['early_ns']>=0
    elif fid=='D11-F15':checks['sigma_nonnegative']=m['sigma_ns']>=0
    elif fid=='D12-F12':checks['power_balance']=math.isclose(m['original_w'],m['saved_w']+m['gated_w'],rel_tol=1e-12,abs_tol=1e-30)
    elif fid=='D13-F05':checks['energy_positive']=m['energy_j']>=0
    elif fid=='D14-F19':checks['power_conservation']=math.isclose(m['coupled_power']+m['through_power'],1.,abs_tol=1e-14)
    elif fid=='D15-F04':checks['passive_temperature']=p['ambient']<=m['temperature_k']<=p['ambient']+p['power']*p['r']
    elif fid in ('D17-F11','D17-F12'):
        from fractions import Fraction
        life=p['lives' if fid=='D17-F11' else 'allowable'];criterion=sum((Fraction(a)/Fraction(b) for a,b in zip(p['cycles'],life)),Fraction(0))>=1
        checks['damage_nonnegative']=m['damage']>=0;checks['criterion_exact']=bool(m['failed' if fid=='D17-F11' else 'criterion_reached']==criterion)
    elif fid=='D18-F11':checks['inside_outside_sign']=(m['distance_m']>=0)==any(abs(x)>=h for x,h in zip(p['point'],p['half_extent']))
    elif fid=='D18-F14':checks['effective_bounds']=min(p['epsilon_r'])*(1-1e-14)<=m['effective_epsilon']<=max(p['epsilon_r'])*(1+1e-14)
    elif fid=='D18-F24':checks['series_parallel_order']=min(p['conductivities'])*(1-1e-14)<=m['k_through']<=m['k_in_plane']*(1+1e-14)<=max(p['conductivities'])*(1+2e-14)
    return clean(checks)

def compare(fid: '_EDAAny',parameters: '_EDAAny'=None,*,include_output: 'bool'=True) -> '_EDAAny':
    model=MODELS[fid];fn,key,principle,_=CANDIDATES[fid];p=model.parameters(parameters);ref=reference(fid,p);rows=[];outputs={}
    for kind,solver in [('core',model.solver),('upgrade',fn)]:
        try:
            t=time.perf_counter();out=clean(solver(**p));elapsed=time.perf_counter()-t
            err=error(observe(out,key),ref);grade=100*max(0.,1-err);checks=principles(fid,p,out)
            rows.append(dict(option=kind,error=err,grade=grade,seconds=elapsed,checks=checks,eligible=grade>=95 and bool(checks) and all(checks.values())));outputs[kind]=out
        except Exception as e:rows.append(dict(option=kind,eligible=False,error=None,grade=None,failure=type(e).__name__,message=_eda_handled_error(e)[:200]))
    c,u=rows;improved=u['eligible'] and (not c['eligible'] or (c['error']>1e-14 and u['error']<c['error']*.5))
    # Fair performance probe only for the two long ladder variants, both verified.
    faster=bool(u['eligible'] and c['eligible'] and fid in ('D10-F16','D11-F10') and len(p['resistances'])>=500 and u['seconds']*3<c['seconds'] and u['error']<=max(c['error'],1e-13))
    improved=bool(improved or faster);chosen='upgrade' if improved else 'core' if c['eligible'] else None
    r=dict(family_id=fid,upgrade_id=fid+'-U036',principle=principle,scope=model.scope,comparison=rows,material_improvement=improved,performance_probe=faster,selected=chosen,reference='Independent 90-digit model equation or matrix exponential')
    if include_output:r['output']=outputs.get(chosen)
    return clean(r)
