from typing import Any as _EDAAny
import math
import numpy as np
import mpmath as mp
from ..digital import order
from ..transport_advanced import KB_EV
from . import extra as k
N={
'D01-F18':(k.fermi,'mid_occupation,@occupation',dict(energies=[0.,710*KB_EV*300,720*KB_EV*300]),'Log-domain equilibrium occupation'),
'D02-F22':(k.levelset,'interface_m,@phi',dict(initial=-1e100,velocity=1e100,time=1.0000000000000002,points=[0.,1.]),'Exact affine level-set transport'),
'D11-F08':(k.nldm,'delay',dict(slew=[0.,1.],load=[0.,1.],table=[[0.,1.],[1.,2.]],query=[.4,.6]),'Direct bilinear cell interpolation'),
'D11-F09':(k.ccs,'crossing_s,final_v',dict(times=[float(i) for i in range(1000)],currents=[1.]*1000,capacitance=2.,threshold=250.),'Piecewise analytic charge integration'),
'D11-F13':(k.ocv,'early_ns,late_ns',dict(delays=[1.]+[1e-16]*9999),'Compensated path derating'),
'D11-F14':(k.aocv,'derated_delay',dict(depths=[1.,3.],depth_derates=[1e-200,1e-200],distances=[0.,2.],distance_derates=[1e150,1e150],delay=1e-200),'Scaled depth-distance derates'),
'D12-F07':(k.vectorless,'probabilities',dict(net=dict(inputs=['a','b'],gates=[dict(id='y',op='OR',args=['a','b'])],outputs=['y']),probabilities={'a':1e-100,'b':1e-100}),'Stable independent-gate probability propagation'),
'D12-F08':(k.glitch,'rises,power_w',dict(capacitance=1e150,voltage=1e-200,duration=1e-100),'Scaled transition energy'),
'D12-F16':(k.pdn_z,'first_magnitude,@impedance_ohm',dict(r=1e-310,l=1e-310,c=1e150,frequencies=[1.,2.]),'Wide-exponent one-port impedance'),
}
D={'D02-F07':(k.implant,dict(energy=1.,cutoff=0.9999999999999999,fraction=1e-17,mean_free_path=1e-9,ions=2000,seed=3),'Cancellation-resistant collision count')}
def reference(fid: '_EDAAny',p: '_EDAAny') -> '_EDAAny':
    with mp.workdps(160):
        a={x:mp.mpf(y) for x,y in p.items() if type(y) in (int,float)}
        def linear(x: '_EDAAny',y: '_EDAAny',z: '_EDAAny') -> '_EDAAny':
            i=next(i for i in range(len(x)-1) if x[i]<=z<=x[i+1]);l,r=map(mp.mpf,x[i:i+2]);u,v=map(mp.mpf,y[i:i+2]);return (u*(r-z)+v*(z-l))/(r-l)
        if fid=='D01-F18':
            v=[1/(1+mp.exp((mp.mpf(x)-a['fermi'])/(mp.mpf(KB_EV)*a['temperature']))) for x in p['energies']];z=[v[len(v)//2]]+v
        elif fid=='D02-F22':
            r=a['initial']+a['velocity']*a['time'];z=[r]+[mp.mpf(x)-r for x in p['points']]
        elif fid=='D11-F08':
            y=[linear(p['load'],row,mp.mpf(p['query'][1])) for row in p['table']]
            # y may be mp numbers; mp.mpf accepts them unchanged.
            z=[linear(p['slew'],y,mp.mpf(p['query'][0]))]
        elif fid=='D11-F09':
            ts=list(map(mp.mpf,p['times']));cs=list(map(mp.mpf,p['currents']));v=mp.mpf(0);cross=None
            for i in range(len(ts)-1):
                dt=ts[i+1]-ts[i];delta=(cs[i]+cs[i+1])*dt/(2*a['capacitance'])
                if cross is None and v+delta>=a['threshold']:
                    lo=mp.mpf(0);hi=dt
                    for _ in range(100):
                        m=(lo+hi)/2
                        if v+(cs[i]*m+(cs[i+1]-cs[i])*m*m/(2*dt))/a['capacitance']>=a['threshold']:hi=m
                        else:lo=m
                    cross=ts[i]+(lo+hi)/2
                v+=delta
            z=[cross,v]
        elif fid=='D11-F13':
            v=mp.fsum(p['delays']);z=[a['early']*v,a['late']*v]
        elif fid=='D11-F14':z=[a['delay']*linear(p['depths'],p['depth_derates'],a['depth'])*linear(p['distances'],p['distance_derates'],a['distance'])]
        elif fid=='D12-F07':
            v={i:mp.mpf(x) for i,x in p['probabilities'].items()}
            for g in order(p['net']):
                b=[v[i] for i in g['args']];op=g['op']
                # Compute truth probability in high precision using products.
                if op in ('AND','NAND'):x=mp.fprod(b);x=1-x if op=='NAND' else x
                elif op in ('OR','NOR'):x=mp.fprod(1-i for i in b);x=1-x if op=='OR' else x
                elif op=='XOR':x=(1-mp.fprod(1-2*i for i in b))/2
                else:x=b[0] if op=='BUF' else 1-b[0]
                v[g['id']]=x
            z=[v[x] for x in sorted(v)]
        elif fid=='D12-F08':
            n=sum(x==0 and y==1 for x,y in zip(p['trace'],p['trace'][1:]));z=[n,n*a['capacitance']*a['voltage']**2/a['duration']]
        elif fid=='D12-F16':
            v=[]
            for f in p['frequencies']:
                s=2j*mp.mpf(math.pi)*f;v.append(abs(1/(1/(a['r']+s*a['l'])+s*a['c'])))
            z=[v[0]]+v
        else:raise KeyError(fid)
        return np.asarray([float(x) for x in z],float)
def certify(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> '_EDAAny':
    with mp.workdps(80):
        n=int(mp.ceil(mp.log(mp.mpf(p['cutoff'])/p['energy'])/mp.log1p(-mp.mpf(p['fraction']))))
    s=np.random.default_rng(p['seed']).gamma(n,p['mean_free_path'],size=p['ions']);h,b=np.histogram(s,bins=30);m=o['metrics']
    return m['collisions']==n and m['implanted']==p['ions'] and math.isclose(m['mean_depth_m'],float(s.mean()),rel_tol=1e-12) and math.isclose(m['analytic_mean_m'],n*p['mean_free_path'],rel_tol=1e-12) and o['histogram']==h.tolist() and np.allclose(o['bin_edges_m'],b,rtol=1e-12,atol=0)
