"""Independent references for exact digital and high-precision numerical checks."""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
import math,time
import numpy as np
import mpmath as mp
from ..models import MODELS
from ..spec import clean
from ..upgrade036.registry import error
from ..upgrade040.registry import observe
from . import kernels as k

N={
'D11-F04':(k.recovery,'recovery_slack,removal_slack',dict(release=1.,previous_clock=0.,next_clock=1e100,recovery=1e100,removal=0.),'Compensated asynchronous timing slack'),
'D12-F03':(k.leakage,'power_w',dict(i0=1e150,vdd=1e150,vgs=-800.,vth=0.,slope_v=1.),'Log-domain subthreshold power'),
'D12-F05':(k.activity,'rising_activity,toggle_fraction',dict(bits=[0,1]*5000),'Packed transition counting'),
'D12-F06':(k.toggle,'power_w',dict(bits=[0,0,1],c=1e-200,v=1e-100,f=1e150),'Balanced switching energy product'),
'D10-F16':(k.elmore,'delay_s',dict(resistances=[1.]*3000,capacitances=[1e-12]*3000),'Linear-time reverse cumulative RC delay'),
'D13-F14':(k.eye,'ber,six_sigma_opening',dict(high=76.,low=0.,sigma=1.),'Log Gaussian tail probability'),
}
D={
'D06-F09':(k.priority,dict(requests=[[0]*127+[1]]*1000),'Cached binary priority encoding'),
'D06-F12':(k.msi,dict(events=[[0,"R"],[1,"R"],[0,"W"],[1,"W"]]*2500),'Finite-state transition table'),
}
def reference(fid: '_EDAAny',p: '_EDAAny') -> '_EDAAny':
    with mp.workdps(160):
        a={x:mp.mpf(y) for x,y in p.items() if type(y) in (int,float)}
        if fid=='D11-F04':z=[a['next_clock']-a['release']-a['recovery'],a['release']-a['previous_clock']-a['removal']]
        elif fid=='D12-F03':z=[a['i0']*a['vdd']*mp.exp((a['vgs']-a['vth'])/a['slope_v'])]
        elif fid in ('D12-F05','D12-F06'):
            b=p['bits'];n=len(b)-1
            # Count direction from total transitions and net endpoint change.
            transitions=sum(x!=y for x,y in zip(b,b[1:]))
            rising=mp.mpf(transitions+int(b[-1])-int(b[0]))/2/n
            z=[rising,mp.mpf(transitions)/n] if fid=='D12-F05' else [rising*a['c']*a['v']**2*a['f']]
        elif fid=='D10-F16':
            # Sum capacitor contribution with accumulated upstream resistance.
            prefix=mp.mpf(0);terms=[]
            for r,c in zip(p['resistances'],p['capacitances']):prefix+=mp.mpf(r);terms.append(prefix*mp.mpf(c))
            z=[mp.fsum(terms)]
        elif fid=='D13-F14':
            gap=a['high']-a['low'];z=[mp.erfc(gap/(2*a['sigma']*mp.sqrt(2)))/2,gap-6*a['sigma']]
        else:raise KeyError(fid)
        return np.asarray([float(x) for x in z],float)
def checks(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> 'dict[str, _EDAAny]':
    values=observe(o,N[fid][1]);ch={'finite':bool(np.isfinite(values).all())}
    if fid in ('D12-F03','D12-F05','D12-F06','D10-F16'):ch['nonnegative']=bool((values>=0).all())
    if fid=='D12-F05':ch['fraction_bounds']=bool((values<=1).all())
    if fid=='D13-F14':ch['probability_bounds']=bool(0<=values[0]<=.5)
    return ch
def certify(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> '_EDAAny':
    m=o['metrics']
    if fid=='D06-F09':
        g=[min((i for i,v in enumerate(row) if v),default=-1) for row in p['requests']]
        return m['grants']==g
    if fid=='D06-F12':
        # A cache line has an optional exclusive owner and a set of clean readers.
        owner=None;readers=set();invalid=0;trace=[]
        for i,op in p['events']:
            if op=='W':
                invalid+=int((owner is not None and owner!=i) or bool(readers-{i}));owner=i;readers=set()
            elif owner!=i:
                if owner is not None:readers.add(owner);owner=None
                readers.add(i)
            trace.append(''.join('M' if owner==j else 'S' if j in readers else 'I' for j in (0,1)))
        return o['trace']==trace and m['invalidations']==invalid and m['final_state']==trace[-1]
    raise KeyError(fid)
def compare(fid: '_EDAAny',parameters: '_EDAAny'=None,*,include_output: 'bool'=True) -> 'dict[_EDAAny, _EDAAny]':
    model=MODELS[fid];p=model.parameters(parameters);v=(N if fid in N else D)[fid];fn=v[0];rows=[];outputs={}
    ref=reference(fid,p) if fid in N else None
    for name,f in [('core',model.solver),('upgrade',fn)]:
        try:
            t=[]
            for _ in range(3):
                start=time.perf_counter();o=clean(f(**p));t.append(time.perf_counter()-start)
            if fid in N:
                e=error(observe(o,v[1]),ref);ch=checks(fid,p,o)
            else:
                ok=bool(certify(fid,p,o));e=0. if ok else 1.;ch={'independent_verification':ok}
            grade=100*max(0.,1-e)
            rows.append(dict(option=name,grade=grade,error=e,eligible=grade>=95 and all(ch.values()),checks=ch,seconds=float(np.median(t))));outputs[name]=o
        except Exception as e:rows.append(dict(option=name,grade=None,eligible=False,failure=type(e).__name__,message=_eda_handled_error(e)[:160]))
    c,u=rows;better=u['eligible'] and (not c['eligible'] or (c['error']>1e-14 and u['error']<c['error']*.5) or u['seconds']*2<c['seconds']);pick='upgrade' if better else 'core' if c['eligible'] else None
    r=dict(family_id=fid,upgrade_id=fid+'-U043',principle=v[-1],comparison=rows,material_improvement=better,selected=pick,scope=model.scope)
    if include_output:r['output']=outputs.get(pick)
    return r
