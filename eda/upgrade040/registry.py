"""High precision independent references, including complete sampled outputs."""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
import math,time
import numpy as np
import mpmath as mp
from ..models import MODELS
from ..spec import clean,require
from ..upgrade036.registry import error
from . import kernels as k
N={
'D01-F14':(k.optical,'surface_rate,absorbed_flux,@generation_m3_s',dict(alpha=1e3,flux=1e150,depth=.8,n=9),'Logarithmic Beer–Lambert profile'),
'D02-F02':(k.diffusion,'total_dose,min_concentration,max_concentration,@concentration',dict(dx=1e-100,d0=1e-200,dt=.1,steps=20),'Scaled conservative harmonic flux'),
'D02-F04':(k.implant,'peak_m3,@concentration_m3',dict(dose=1e150,rp=0.,sigma=1.,depth=40.,n=11),'Log-domain Gaussian profile'),
'D03-F01':(k.diode,'current_a',dict(n=1e-200,temperature=1e-121,v=5e-324),'Scaled ideal diode'),
'D03-F08':(k.mos,'drain_a',dict(beta=1e150,vgs=1e-200,vt=0.,vds=5e-201),'Exponent-balanced piecewise MOS current'),
'D03-F20':(k.jfet,'drain_a',dict(idss=.004,vp=-1e-200,vgs=-5e-201,vds=1e-200),'Normalized JFET bias current'),
'D04-F18':(k.noise,'variance_v2',dict(resistance=1e-200,capacitance=1e-150,temperature=300.,time=1e-150),'Wide-exponent fluctuation-dissipation variance'),
'D04-F23':(k.pwl,'first,@value',dict(times=[0.,1e-320],values=[0.,1.],sample=[5e-321]),'Convex-weight piecewise interpolation'),
'D06-F02':(k.mm1,'mean_system_time_s,utilization,mean_queue_length',dict(arrival=1e-200,service=2e-200),'Scaled stationary queue occupancy'),
'D13-F06':(k.inductance,'inductance_h',dict(length=1e150,radius=1e-200),'Log-ratio partial inductance'),
'D14-F06':(k.waveguide,'cutoff_hz',dict(a=1e-310,er=1e150),'Scaled mode cutoff'),
'D14-F07':(k.cavity,'frequency_hz',dict(a=1e-200,b=1e-200,er=1e150),'Scaled cavity eigenfrequency'),
'D14-F09':(k.floquet,'real,imag',dict(k=[1e100,1.,-1e100],translation=[1.,1.,1.]),'Exact rational phase accumulation'),
'D14-F12':(k.modal,'min_velocity,max_velocity,#velocities',dict(inductance=[[2e-200,0.],[0.,4e-200]],capacitance=[[1e-200,0.],[0.,1e-200]]),'Equilibrated SPD modal eigenproblem'),
'D15-F10':(k.microchannel,'pressure_drop_pa,reynolds,heat_transfer_w_m2k',dict(radius=1e-100,length=1e-100,viscosity=1e-100,flow=1e-200,conductivity=1.,density=1e-100),'Exponent-balanced Poiseuille transport'),
'D15-F18':(k.warpage,'edge_deflection_m',dict(curvature=1e150,length=1e-200),'Exponent-balanced plate deflection'),
'D18-F19':(k.transform,'x,y,z',dict(point=[1.,0.,0.],translation=[0.,0.,0.],angle=90.),'Exact cardinal rotation and compensated translation'),
}
D={}
def observe(out: '_EDAAny',key: '_EDAAny') -> '_EDAAny':
    z=[]
    for x in key.split(','):
        if x.startswith('@'):z.extend(out['series'][x[1:]])
        elif x.startswith('#'):z.extend(out[x[1:]])
        else:z.append(out['metrics'][x])
    return np.asarray(z,float)
def reference(fid: '_EDAAny',p: '_EDAAny') -> '_EDAAny':
    with mp.workdps(380 if fid in ("D14-F09","D04-F23") else 90):
        a={x:mp.mpf(y) for x,y in p.items() if type(y) in (int,float)}
        if fid=='D01-F14':
            s=a['alpha']*a['flux'];z=[s,a['flux']*(-mp.expm1(-a['alpha']*a['depth']))]+[s*mp.exp(-a['alpha']*mp.mpf(float(x))) for x in np.linspace(0,p['depth'],p['n'])]
        elif fid=='D02-F02':
            v=list(map(mp.mpf,p['initial']));dx=a['dx']
            for _ in range(p['steps']):
                d=[a['d0']*(1+a['beta']*x) for x in v];f=[mp.mpf(0)]+[-2*d[i]*d[i+1]/(d[i]+d[i+1])*(v[i+1]-v[i])/dx for i in range(len(v)-1)]+[mp.mpf(0)]
                v=[x-a['dt']*(f[i+1]-f[i])/dx for i,x in enumerate(v)]
            z=[sum(v)*dx,min(v),max(v)]+v
        elif fid=='D02-F04':
            peak=a['dose']/(mp.sqrt(2*mp.pi)*a['sigma']);z=[peak]+[peak*mp.exp(-((mp.mpf(float(x))-a['rp'])/a['sigma'])**2/2) for x in np.linspace(0,p['depth'],p['n'])]
        elif fid=='D02-F25':z=[(mp.erfc((a['lower']-a['mean'])/(a['sigma']*mp.sqrt(2)))-mp.erfc((a['upper']-a['mean'])/(a['sigma']*mp.sqrt(2))))/2]
        elif fid=='D03-F01':z=[a['isat']*mp.expm1(a['v']/(a['n']*mp.mpf(k.KE)*a['temperature']))]
        elif fid=='D03-F08':
            o=max(0,a['vgs']-a['vt']);v=min(o,a['vds']);z=[a['beta']*(o*v-v*v/2)*(1+a['lam']*a['vds'])]
        elif fid=='D03-F20':
            o=a['vgs']-a['vp'];v=min(o,a['vds']);z=[a['idss']*(2*o*v-v*v)/a['vp']**2]
        elif fid=='D04-F18':z=[mp.mpf(k.KB)*a['temperature']/a['capacitance']*(-mp.expm1(-2*a['time']/(a['resistance']*a['capacitance'])))]
        elif fid=='D04-F23':
            t=list(map(mp.mpf,p['times']));v=list(map(mp.mpf,p['values']));out=[]
            for s in map(mp.mpf,p['sample']):
                if s<=t[0]:out.append(v[0]);continue
                if s>=t[-1]:out.append(v[-1]);continue
                i=next(i for i in range(len(t)-1) if t[i]<=s<=t[i+1]);out.append((v[i]*(t[i+1]-s)+v[i+1]*(s-t[i]))/(t[i+1]-t[i]))
            z=[out[0]]+out
        elif fid=='D06-F02':z=[1/(a['service']-a['arrival']),a['arrival']/a['service'],a['arrival']**2/(a['service']*(a['service']-a['arrival']))]
        elif fid=='D13-F06':z=[mp.mpf(2e-7)*a['length']*(mp.log(2*a['length']/a['radius'])-1)]
        elif fid=='D14-F06':z=[k.C/(2*mp.sqrt(a['er']))*mp.sqrt((a['m']/a['a'])**2+(a['n']/a['b'])**2)]
        elif fid=='D14-F07':z=[k.C/(2*mp.sqrt(a['er']))*mp.sqrt((a['m']/a['a'])**2+(a['n']/a['b'])**2+(a['p']/a['d'])**2)]
        elif fid=='D14-F09':
            t=sum(mp.mpf(x)*mp.mpf(y) for x,y in zip(p['k'],p['translation']));z=[mp.cos(t),mp.sin(t)]
        elif fid=='D14-F12':
            # Reference directly uses the nonsymmetric LC product rather than a Cholesky transform.
            L=mp.matrix(p['inductance']);C=mp.matrix(p['capacitance']);e=mp.eig(L*C,left=False,right=False);v=sorted([1/mp.sqrt(mp.re(x)) for x in e],reverse=True);z=[min(v),max(v)]+v
        elif fid=='D15-F10':
            r=a['radius'];z=[8*a['viscosity']*a['length']*a['flow']/(mp.pi*r**4),2*a['density']*a['flow']/(mp.pi*r*a['viscosity']),mp.mpf(3.66)*a['conductivity']/(2*r)]
        elif fid=='D15-F18':z=[a['curvature']*a['length']**2/8]
        elif fid=='D18-F19':
            t=a['angle']%360;c=mp.cospi(t/180);s=mp.sinpi(t/180);x,y,z0=map(mp.mpf,p['point']);u,v,w=map(mp.mpf,p['translation']);z=[c*x-s*y+u,s*x+c*y+v,z0+w]
        else:raise KeyError(fid)
        return np.asarray([float(x) for x in z],float)
def checks(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> 'dict[str, _EDAAny]':
    m=o['metrics'];s=o['series'];obs=observe(o,N[fid][1]);ch={'finite':bool(np.isfinite(obs).all())}
    if fid=='D02-F02':ch.update(conservation=math.isclose(m['total_dose'],math.fsum(p['initial'])*p['dx'],rel_tol=1e-12),positivity=min(s['concentration'])>=0)
    elif fid=='D02-F25':ch['probability_bounds']=0<=m['yield_fraction']<=1
    elif fid=='D01-F14':ch.update(flux_balance=0<=m['absorbed_flux']<=p['flux'],monotone=all(a>=b for a,b in zip(s['generation_m3_s'],s['generation_m3_s'][1:])))
    elif fid=='D14-F09':ch['unit_phase']=math.isclose(m['real']**2+m['imag']**2,1,rel_tol=1e-12)
    elif fid=='D06-F02':ch['stable_queue']=0<=m['utilization']<1 and m['mean_queue_length']>=0
    elif fid=='D14-F12':ch['positive_modes']=min(o['velocities'])>0
    elif fid=='D15-F10':ch['laminar']=0<=m['reynolds']<2000 and m['pressure_drop_pa']>=0
    elif fid in ('D03-F08','D03-F20','D04-F18','D02-F04','D13-F06','D14-F06','D14-F07'):ch['nonnegative']=bool((obs>=0).all())
    return ch
def compare(fid: '_EDAAny',parameters: '_EDAAny'=None,*,include_output: 'bool'=True) -> 'dict[_EDAAny, _EDAAny]':
    model=MODELS[fid];p=model.parameters(parameters);fn,key,_,principle=N[fid];ref=reference(fid,p);rows=[];outputs={}
    for name,f in [('core',model.solver),('upgrade',fn)]:
        try:
            t=[]
            for _ in range(3):
                start=time.perf_counter();o=clean(f(**p));t.append(time.perf_counter()-start)
            e=error(observe(o,key),ref);ch=checks(fid,p,o);grade=100*max(0.,1-e);rows.append(dict(option=name,grade=grade,error=e,eligible=grade>=95 and all(ch.values()),checks=ch,seconds=float(np.median(t))));outputs[name]=o
        except Exception as e:rows.append(dict(option=name,grade=None,eligible=False,failure=type(e).__name__,message=_eda_handled_error(e)[:160]))
    c,u=rows;better=u['eligible'] and (not c['eligible'] or (c['error']>1e-14 and u['error']<c['error']*.5) or u['seconds']*2<c['seconds']);pick='upgrade' if better else 'core' if c['eligible'] else None
    r=dict(family_id=fid,upgrade_id=fid+'-U040',principle=principle,comparison=rows,material_improvement=better,selected=pick,scope=model.scope)
    if include_output:r['output']=outputs.get(pick)
    return r
