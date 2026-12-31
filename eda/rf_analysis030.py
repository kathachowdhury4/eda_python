"""Bounded periodic nonlinear harmonic balance, load pull, variation and RC signal integrity."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli
import math,json,hashlib,argparse
from pathlib import Path
import numpy as np
from scipy.optimize import root
from .spec import require,clean
def finite(x: '_EDAAny') -> '_EDAAny':return type(x) in (float,int) and math.isfinite(x)
def positive(x: '_EDAAny') -> '_EDAAny':return finite(x) and x>0
def hb(spec: '_EDAAny') -> '_EDAAny':
    require(isinstance(spec,dict) and set(spec)=={'source_fourier_a','frequency_hz','conductance_s','capacitance_f','cubic_a_v3','harmonics','samples'},'Harmonic balance schema')
    src,f,g,c,b,H,M=(spec[k] for k in ('source_fourier_a','frequency_hz','conductance_s','capacitance_f','cubic_a_v3','harmonics','samples'))
    require(positive(f) and positive(g) and finite(c) and c>=0 and finite(b) and b>=0 and type(H)is int and 1<=H<=20 and type(M)is int and 8*H+1<=M<=4096 and isinstance(src,list) and len(src)==2*H+1 and all(finite(v) for v in src),'Harmonic inputs')
    theta=2*math.pi*np.arange(M)/M;omega=2*math.pi*f
    F=np.column_stack([np.ones(M)]+[a for h in range(1,H+1) for a in (np.cos(h*theta),np.sin(h*theta))]);D=np.column_stack([np.zeros(M)]+[a for h in range(1,H+1) for a in (-h*omega*np.sin(h*theta),h*omega*np.cos(h*theta))])
    P=F.T/M;P[1:]*=2;linear=P@(g*F+c*D);src=np.asarray(src)
    def residual(a: '_EDAAny') -> '_EDAAny':
        v=F@a;return linear@a+b*(P@(v**3))-src
    def jac(a: '_EDAAny') -> '_EDAAny':
        v=F@a;return linear+b*P@(3*v[:,None]**2*F)
    sol=root(residual,np.linalg.solve(linear,src),jac=jac,tol=1e-10);a=sol.x;err=float(max(abs(residual(a))));require(np.isfinite(a).all() and err<1e-8*max(1.,max(abs(src))),'Harmonic nonlinear residual')
    v=F@a;s=F@src;pin=float(np.mean(v*s));diss=float(np.mean(g*v*v+b*v**4));require(abs(pin-diss)<1e-8*max(1.,abs(pin),abs(diss)),'Periodic power balance')
    unprojected=g*v+c*(D@a)+b*v**3-s
    return clean(dict(scope='single-node periodic Norton source, passive conductance, capacitor and cubic shunt; truncated Fourier Galerkin',voltage_fourier_v=a,residual_a=err,rms_unprojected_residual_a=float(np.sqrt(np.mean(unprojected**2))),source_power_w=pin,dissipation_w=diss,rms_voltage_v=float(np.sqrt(np.mean(v*v))),waveform_v=v))
def load_pull(spec: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={'source','loads_ohm'},'Load pull schema');src=spec['source'];loads=spec['loads_ohm'];require(isinstance(loads,list) and 1<=len(loads)<=200 and all(positive(x) for x in loads),'Resistive load sweep')
    require(isinstance(src,dict) and 'conductance_s' in src and positive(src['conductance_s']),'Source fixture')
    rows=[]
    for R in loads:
        r=hb(dict(src,conductance_s=src['conductance_s']+1/R));rows.append(dict(load_ohm=R,load_power_w=r['rms_voltage_v']**2/R,voltage_rms_v=r['rms_voltage_v'],residual_a=r['residual_a']))
    return dict(scope='resistive load sweep on cubic single-node periodic source; no complex impedance or active transistor',rows=rows,best=max(rows,key=lambda v:v['load_power_w']))
def monte(spec: '_EDAAny') -> '_EDAAny':
    require(isinstance(spec,dict) and set(spec)=={'mean_r_ohm','sigma_r_ohm','correlation','current_a','samples','seed'},'Variation schema')
    m,s,rho,I,N,seed=(spec[k] for k in ('mean_r_ohm','sigma_r_ohm','correlation','current_a','samples','seed'));require(isinstance(m,list) and isinstance(s,list) and len(m)==len(s)==2 and all(positive(x) for x in m+s) and all(a>8*b for a,b in zip(m,s)) and finite(rho) and -1<rho<1 and finite(I) and type(N)is int and 100<=N<=1000000 and type(seed)is int and 0<=seed<2**32,'Variation bounds')
    rng=np.random.default_rng(seed);z=rng.standard_normal((N,2));r=np.column_stack((z[:,0],rho*z[:,0]+math.sqrt(1-rho*rho)*z[:,1]))*s+m;require(np.all(r>0),'Sampled negative resistance')
    v=I*r.sum(axis=1);return clean(dict(scope='correlated Gaussian two-resistor series voltage, fixed current',mean_v=float(v.mean()),std_v=float(v.std(ddof=1)),sample_correlation=float(np.corrcoef(r.T)[0,1]),sample_count=N,seed=seed,analytic_mean_v=I*sum(m),analytic_std_v=abs(I)*math.sqrt(s[0]**2+s[1]**2+2*rho*s[0]*s[1])))
def rc_eye(spec: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={'bits','bit_period_s','samples_per_bit','resistance_ohm','capacitance_f','supply_v'},'RC eye schema')
    bits,T,N,R,C,V=(spec[k] for k in ('bits','bit_period_s','samples_per_bit','resistance_ohm','capacitance_f','supply_v'))
    require(isinstance(bits,list) and 2<=len(bits)<=10000 and all(type(x)is int and x in (0,1) for x in bits) and 0 in bits and 1 in bits and all(positive(x) for x in (T,R,C,V)) and type(N)is int and 2<=N<=1000 and N%2==0 and N*len(bits)<=1000000,'RC eye bounds')
    dt=T/N;a=math.exp(-dt/(R*C));y=0.;wave=[];mid=[]
    for b in bits:
        for k in range(N):
            y=b*V+(y-b*V)*a;wave.append(y)
            if k+1==N//2:mid.append(y)
    # Worst-case sampled eye height; initial state is explicit (zero).
    opening=min(v for b,v in zip(bits,mid) if b==1)-max(v for b,v in zip(bits,mid) if b==0)
    return dict(scope='single-pole RC link, zero initial state; no bit-error-rate, distributed crosstalk or jitter',waveform_v=wave,center_samples_v=mid,center_eye_opening_v=opening,final_v=y)
@_eda_instrument("rf_analysis030.execute")
def execute(spec: '_EDAAny',dest: '_EDAAny') -> '_EDAAny':
    require(isinstance(spec,dict) and set(spec)=={'analysis','controls'} and spec['analysis'] in ('hb','load_pull','monte','rc_eye'),'RF project schema')
    r={'hb':hb,'load_pull':load_pull,'monte':monte,'rc_eye':rc_eye}[spec['analysis']](spec['controls']);dest=Path(dest);require(not dest.exists(),'New output directory');dest.mkdir(parents=True)
    for n,v in [('project.json',spec),('results.json',r)]: (dest/n).write_text(json.dumps(v,indent=2,allow_nan=False))
    (dest/'manifest.json').write_text(json.dumps({f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in dest.iterdir()},indent=2));return r
@_eda_instrument("rf_analysis030.main")
def main() -> None:
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('project');p.add_argument('output');a=p.parse_args();execute(json.loads(Path(a.project).read_text()),a.output)
if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
