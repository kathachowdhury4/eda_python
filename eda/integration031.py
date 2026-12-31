"""Bounded redistribution routing, matched die links and sampled analog/digital coupling."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from pathlib import Path
import math,json
import numpy as np
from .spec import require,clean
from .package_layout030 import route,intv
from .workflow031 import seal,finite

def fanout(s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'die','signals','routing'},'Fan-out schema')
    d=s['die'];r=s['routing'];signals=s['signals']
    require(intv(d,4) and 0<=d[0]<d[2]<=r['shape'][0] and 0<=d[1]<d[3]<=r['shape'][1] and isinstance(signals,list) and len(signals)>0,'Die extent')
    require('nets' not in r,'Explicit fanout net ownership')
    def inside(p: '_EDAAny') -> '_EDAAny':return d[0]<=p[0]<d[2] and d[1]<=p[1]<d[3]
    nets=[]
    for x in signals:
        require(set(x)=={'name','pad','ball'} and intv(x['pad'],3) and intv(x['ball'],3) and inside(x['pad']) and not inside(x['ball']),'Pad/ball partition')
        nets.append(dict(name=x['name'],pins=[x['pad'],x['ball']]))
    out=route(dict(r,nets=nets));return dict(scope='grid fan-out redistribution nets, no process deck',die=d,routing=out)

def die_link(s: '_EDAAny') -> '_EDAAny':
    require(set(s)=={'lengths_m','velocity_m_s','attenuation_np_m','source_differential_v','frequency_hz','impedance_ohm'},'Matched differential link schema')
    l=s['lengths_m'];f=s['frequency_hz'];v=s['velocity_m_s'];a=s['attenuation_np_m'];V=s['source_differential_v'];z=s['impedance_ohm']
    require(isinstance(l,list) and len(l)==2 and all(finite(x) and x>0 for x in l+[v,V,z]) and finite(a) and a>=0 and isinstance(f,list) and 1<=len(f)<=100000 and all(finite(x) and 0<=x<=1e15 for x in f),'Link inputs')
    w=2*np.pi*np.asarray(f);H=[np.exp(-a*x-1j*w*x/v) for x in l];D=(H[0]+H[1])/2;C=(H[0]-H[1])/4
    return clean(dict(scope='two uncoupled impedance-matched links; no crosstalk or BER',frequency_hz=f,delay_s=[x/v for x in l],skew_s=abs(l[0]-l[1])/v,differential_magnitude=np.abs(D)*V,common_mode_magnitude=np.abs(C)*V,insertion_loss_db=-20*np.log10(np.maximum(abs(D),1e-300)),input_power_w=V*V/(2*z),reflection=0.))

def mixed_signal(s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(set(s)=={'digital','step_s','resistance_ohm','capacitance_f','logic_voltage_v','low_v','high_v','initial_v'},'Mixed signal schema')
    d=s['digital'];dt,R,C,V,lo,hi,y=(s[k] for k in ('step_s','resistance_ohm','capacitance_f','logic_voltage_v','low_v','high_v','initial_v'))
    require(isinstance(d,list) and 1<=len(d)<=100000 and all(type(x)is int and x in (0,1) for x in d) and all(finite(x) and x>0 for x in (dt,R,C,V)) and all(finite(x) for x in (lo,hi,y)) and 0<=lo<hi<=V and 0<=y<=lo,'RC Schmitt inputs')
    q=-math.expm1(-dt/(R*C));logic=0;ys=[y];tr=[logic]
    for x in d:
        y+=q*(x*V-y)
        if y>=hi:logic=1
        elif y<=lo:logic=0
        ys.append(y);tr.append(logic)
    return dict(scope='ZOH digital driver, exact linear one-pole analog update, sample-boundary Schmitt comparator',time_s=[i*dt for i in range(len(ys))],analog_v=ys,logic=tr)

@_eda_instrument("integration031.execute")
def execute(s: '_EDAAny',dest: '_EDAAny') -> '_EDAAny':
    require(set(s)=={'analysis','controls'} and s['analysis'] in ('fanout','die_link','mixed_signal'),'Integration project')
    out={'fanout':fanout,'die_link':die_link,'mixed_signal':mixed_signal}[s['analysis']](s['controls'])
    d=Path(dest);d.mkdir(parents=True,exist_ok=False)
    for name,obj in [('project.json',s),('results.json',out)]: (d/name).write_text(json.dumps(obj,indent=2,allow_nan=False))
    seal(d);return out
