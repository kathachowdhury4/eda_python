"""Independent bounded scalar physics and statistical reference checks."""
from typing import Any as _EDAAny
from decimal import Decimal,localcontext
from collections import Counter
import math
import mpmath as mp
import numpy as np
from scipy.special import ndtr,log_ndtr
from scipy.stats import binomtest
from . import physical as s

def d(x: '_EDAAny') -> '_EDAAny':return Decimal.from_float(x) if type(x)is float else Decimal(x)
def near(a: '_EDAAny',b: '_EDAAny',rtol: 'float'=2e-12,atol: 'float'=0.) -> 'bool':
    return bool(np.allclose(a,b,rtol=rtol,atol=atol,equal_nan=False))
def finite(x: '_EDAAny') -> 'float | None | None':
    try:y=float(x)
    except OverflowError:return None
    return y if math.isfinite(y) else None

def certify(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> '_EDAAny':
    m=o['metrics'];series=o['series']
    if fid=='D12-F05':
        B=p['bits'];N=len(B)-1;C=Counter(zip(B,B[1:]));r=C[0,1];f=C[1,0];runs=o.get('run_lengths')
        return runs is not None and [v for v,n in runs for _ in range(n)]==B and all(n>0 for v,n in runs) and all(a[0]!=b[0] for a,b in zip(runs,runs[1:])) and m==dict(rising_activity=r/N,toggle_fraction=(r+f)/N,falling_activity=f/N,high_duty_cycle=sum(B)/len(B),rise_count=r,fall_count=f) and o.get('transition_counts')==[[a,b,C[a,b]] for a,b in [(0,0),(0,1),(1,0),(1,1)]]
    if fid=='D12-F10':
        V=p['states'];bad=[i for i in range(1,len(V)) if p['preserve'] and V[i-1:i+1]==['ON','OFF']];fix=o.get('repaired_sequence');C=Counter(zip(V,V[1:]))
        expected=[]
        for i,v in enumerate(V):
            if i in bad:expected.append('RETENTION')
            expected.append(v)
        return m==dict(legal=not bad,minimum_retention_insertions=len(bad)) and o.get('illegal_transition_indices')==bad and fix==expected and not(p['preserve'] and ('ON','OFF') in set(zip(fix,fix[1:]))) and o.get('dwell_samples')=={k:V.count(k) for k in ('ON','OFF','RETENTION')} and o.get('transition_counts')==[[a,b,C[a,b]] for a,b in sorted(C)]
    if fid=='D17-F17':
        # Independently reconstruct the seeded standardized Gaussian stream and
        # count using the unrounded high-precision specification coordinates.
        mu,sig,lo,hi=map(np.longdouble,(p['mean'],p['sigma'],p['lower'],p['upper']));a=(lo-mu)/sig;b=(hi-mu)/sig
        z=np.random.default_rng(p['seed']).normal(0.,1.,p['samples']).astype(np.longdouble);n=p['samples'];k=int(np.sum((z>=a)&(z<=b)));y=k/n
        # Independent exact Clopper–Pearson interval.
        if 'exact_binomial_interval' not in o:return False
        ci=binomtest(k,n).proportion_ci(confidence_level=.95,method='exact')
        def L(x: '_EDAAny') -> 'float':return float(log_ndtr(float(x)))
        x0,x1=(L(-b),L(-a)) if a>=0 else (L(a),L(b));exact=0. if x1==-math.inf or x0>=x1 else math.exp(x1)*(-math.expm1(x0-x1))
        zz=1.95996398454**2;center=(2*n*y+zz)/(2*(n+zz));rad=math.sqrt(zz*(zz+4*n*y*(1-y)))/(2*(n+zz))
        return m['yield_fraction']==y and m['samples']==n and m.get('passed')==k and m.get('rejected')==n-k and near([m['ci_low'],m['ci_high']],[max(0.,center-rad),min(1.,center+rad)],atol=1e-14) and near(o['exact_binomial_interval'],[ci.low,ci.high],rtol=1e-8,atol=1e-12) and near(m['analytic_yield'],exact,rtol=1e-10,atol=1e-300) and near(m['absolute_sampling_error'],abs(y-exact),rtol=1e-10,atol=1e-14)
    if fid=='D17-F18':
        n=p['samples'];z=np.random.default_rng(p['seed']).normal(p['shift'],1.,n);y=np.where(z>=p['threshold'],np.exp(-p['shift']*z+p['shift']**2/2),0.);v=float(y.mean());se=float(y.std()/math.sqrt(n));w=y[y>0];ess=float(w.sum()**2/(w@w)) if len(w) else 0.
        if 'effective_weighted_samples' not in m:return False
        return m['samples']==n and near(m['estimate'],v,rtol=1e-10,atol=1e-300) and near(m['standard_error'],se,rtol=1e-8,atol=1e-15*max(1.,v)) and near(m['analytic'],ndtr(-p['threshold'])) and m['proposal_tail_hits']==len(w) and near(m['effective_weighted_samples'],ess,rtol=1e-10) and (o['unbiased_sample_standard_error'] is None if n==1 else near(o['unbiased_sample_standard_error'],y.std(ddof=1)/math.sqrt(n),rtol=1e-8,atol=1e-15*max(1.,v))) and (o['log_estimate'] is None if v==0 else near(o['log_estimate'],math.log(v),rtol=1e-10,atol=1e-12)) and near(o['analytic_log_probability'],log_ndtr(-p['threshold']))
    if fid=='D01-F25':
        with mp.workdps(75):
            x=mp.mpf(p['alpha'])*p['length'];M=mp.exp(x);I=mp.mpf(p['initial'])*M;gen=mp.mpf(p['initial'])*mp.expm1(x)
            if not near(m['current_a'],float(I)) or not near(m['multiplication'],float(M)) or not near(m.get('generated_current_a',math.inf),float(gen)) or not near(m.get('log_multiplication',math.inf),float(x)):return False
            return near(series.get('depth_m',[]),[float(mp.mpf(p['length'])*i/32) for i in range(33)]) and near(series.get('current_a',[]),[float(mp.mpf(p['initial'])*mp.exp(x*i/32)) for i in range(33)]) and near(series.get('multiplication',[]),[float(mp.exp(x*i/32)) for i in range(33)]) and o.get('sensitivity')==dict(d_log_gain_d_alpha_m=p['length'],d_log_gain_d_length_m_inv=p['alpha'])
    if fid=='D11-F07':
        x,y=p['input_slew'],p['rc_slew'];z=math.hypot(x,y);A=x/z if z else 0.;B=y/z if z else 0.
        C=o.get('quadrature_contribution');D=o.get('sensitivity')
        return m['slew']==z and C is not None and D is not None and near([C['input_fraction'],C['rc_fraction']],[A*A,B*B]) and near([D['input_slew'],D['rc_slew']],[A,B]) and o.get('gradient_defined')==bool(z)
    if fid=='D14-F08':
        with mp.workdps(75):
            x=mp.mpf(p['attenuation'])*p['thickness'];A=mp.exp(-x);P=mp.exp(-2*x)
            return near(m['transmission'],float(A)) and near(m.get('power_transmission',math.inf),float(P)) and near(m.get('power_absorbed',math.inf),float(-mp.expm1(-2*x))) and near(m.get('attenuation_db',math.inf),float(20*x/mp.log(10))) and near(o.get('log_amplitude',math.inf),-float(x)) and near(series.get('depth_m',[]),[float(mp.mpf(p['thickness'])*i/32) for i in range(33)]) and near(series.get('amplitude',[]),[float(mp.exp(-x*i/32)) for i in range(33)])
    if fid in ('D17-F13','D17-F14'):
        x=mp.mpf(p['area'])*p['density'];digits=max(65,int(-mp.log10(x))+45) if x>0 and x<1 else 65
        with mp.workdps(digits):
            x=mp.mpf(p['area'])*p['density']
            if fid=='D17-F13':logY=-x;der=-1
            else:
                logY=0 if x==0 else 2*mp.log((-mp.expm1(-x))/x)
                der=-1 if x==0 else 2*(1/mp.expm1(x)-1/x)
            # For very large positive x, mpmath exp can represent the
            # astronomical exponent without materializing a giant integer.
            Y=float(mp.exp(logY));fail=float(-mp.expm1(logY));sensi=o.get('log_yield_sensitivity')
            if sensi is None:return False
            return near(m['yield_fraction'],Y,rtol=1e-11,atol=5e-324) and near(m.get('defect_probability',math.inf),fail,rtol=1e-11,atol=5e-324) and near(m.get('expected_defects',math.inf),float(x)) and near(m.get('log_yield',math.inf),float(logY),rtol=1e-11,atol=5e-324) and near([sensi['area'],sensi['density']],[float(der*p['density']),float(der*p['area'])],rtol=1e-9,atol=5e-324)
    with localcontext() as ctx:
        ctx.prec=1100
        if fid=='D02-F18':
            n,G=p['cycles'],d(p['growth']);t=series.get('cycles');S=o.get('sensitivities')
            return t==sorted({n*i//32 for i in range(33)}) and series['thickness_m']==[float(i*G) for i in t] and m['thickness_m']==float(n*G) and S==dict(d_thickness_d_cycle_m=p['growth'],d_thickness_d_growth=n) and o.get('incremental_growth_m')==(p['growth'] if n else 0.)
        if fid=='D02-F24':
            A,V,T=map(d,(p['initial'],p['velocity'],p['time']));times=[T*i/32 for i in range(33)];return m==dict(thickness_m=float(A+V*T),grown_thickness_m=float(V*T)) and series.get('time_s')==list(map(float,times)) and series.get('interface_position_m')==[float(A+V*t) for t in times] and series.get('grown_thickness_m')==[float(V*t) for t in times] and o.get('sensitivity')==dict(d_position_d_time_m_s=p['velocity'],d_position_d_velocity_s=p['time'],d_position_d_initial=1.)
        if fid=='D11-F11':
            Q,V=map(d,(p['charge'],p['voltage_change']));return m['capacitance_f']==float(Q/V) and m.get('equivalent_stored_energy_j')==float(Q*V/2) and o.get('sensitivity')==dict(d_capacitance_d_charge=finite(1/V),d_capacitance_d_voltage=finite(-Q/(V*V)))
        if fid=='D11-F12':
            S=p['scenarios'];V=[d(x['required'])-d(x['arrival']) for x in S];worst=min(V);bad=[dict(name=s['name'],slack=float(v),minimum_required_time_increase=float(-v)) for s,v in zip(S,V) if v<0]
            return o['slacks']==list(map(float,V)) and m==dict(worst_slack=float(worst),all_pass=worst>=0,total_negative_slack=float(sum(v for v in V if v<0)),violating_scenarios=len(bad)) and o.get('critical_scenarios')==[s['name'] for s,v in zip(S,V) if v==worst] and o.get('violations')==bad
        if fid=='D11-F13':
            A,B=map(d,(p['early'],p['late']));V=list(map(d,p['delays']));from itertools import accumulate
            T=sum(V);pref=[Decimal(0),*accumulate(V)];E=[float(A*x) for x in pref];L=[float(B*x) for x in pref]
            return m==dict(early_ns=E[-1],late_ns=L[-1],nominal_ns=float(T),uncertainty_window_ns=float(T*(B-A))) and series.get('early_arrival_ns')==E and series.get('late_arrival_ns')==L and o.get('segment_uncertainty_ns')==[float(x*(B-A)) for x in V]
        if fid=='D12-F13':
            A,S,F0,J,R=map(d,(p['active_w'],p['sleep_w'],p['active_fraction'],p['transition_j'],p['transitions_per_s']));a=A*F0;b=S*(1-F0);c=J*R;T=a+b+c;threshold=c/(A-S) if A>S else None
            return m==dict(average_w=float(T),power_saved_w=float(A-T),gating_beneficial=T<A) and o.get('power_components')==dict(active_w=float(a),sleep_w=float(b),transition_w=float(c)) and o.get('break_even_sleep_fraction')==(finite(threshold) if threshold is not None else None) and o.get('break_even_possible')==(threshold is not None and threshold<=1)
        if fid=='D13-F13':
            Z,L,X,V=map(d,(p['z0'],p['load'],p['length'],p['velocity']));g=(L-Z)/(L+Z);t=2*X/V;power=g*g;vswr=(1+abs(g))/(1-abs(g)) if abs(g)<1 else None
            return m==dict(reflection=float(g),return_time_s=float(t),reflected_power_fraction=float(power),accepted_power_fraction=float(1-power)) and o.get('standing_wave_ratio')==(finite(vswr) if vswr is not None else None) and o.get('reflection_polarity')==('negative' if g<0 else 'positive' if g>0 else 'matched') and o.get('normalized_reflected_step')==[[float(t),float(g)]] and o.get('round_trip_distance_m')==float(2*X)
        if fid=='D15-F13':
            P,T,A=map(d,(p['power'],p['theta'],p['ambient']));return m==dict(junction_k=float(A+P*T),temperature_rise_k=float(P*T)) and o.get('sensitivity')==dict(d_temperature_d_power_k_w=p['theta'],d_temperature_d_resistance_w=p['power'],d_temperature_d_ambient=1.) and o.get('thermal_balance')==dict(heat_input_w=p['power'],heat_removed_w=p['power'])
        if fid=='D17-F02':
            I,A=map(d,(p['current'],p['area']));J=I/A;return m==dict(current_density_a_m2=float(abs(J)),signed_current_density_a_m2=float(J)) and o.get('current_direction')==('negative' if I<0 else 'positive' if I>0 else 'zero') and o.get('sensitivity')==dict(d_signed_density_d_current=finite(1/A),d_signed_density_d_area=finite(-I/(A*A))) and (o.get('log_abs_current_density') is None if I==0 else near(o.get('log_abs_current_density',math.inf),float(abs(J).ln()),rtol=1e-11,atol=1e-12))
    raise KeyError(fid)

D={
'D01-F25':(s.avalanche,dict(alpha=1e-10,length=1e-10,initial=1e-6),'Analytic avalanche current profile, stable generated current and gain sensitivity'),
'D02-F18':(s.ald,dict(cycles=100000,growth=1e-12),'Exact cycle-resolved ideal ALD growth trajectory and sensitivity'),
'D02-F24':(s.epitaxy,dict(initial=1e-3,velocity=1e-20,time=1e-9),'Moving-interface trajectory retaining sub-resolution growth increments'),
'D11-F07':(s.slew,dict(input_slew=1e150,rc_slew=1e-150),'Scaled RSS slew contribution and analytic sensitivities'),
'D11-F11':(s.ceff,dict(charge=1e-12,voltage_change=1e-6),'Charge-equivalent capacitance energy and sensitivity'),
'D11-F12':(s.mmmc,dict(scenarios=[dict(name='a',arrival=1e16,required=1e16),dict(name='b',arrival=2.,required=1.),dict(name='c',arrival=3.,required=2.)]),'Exact scenario slack, critical modes and repair margins'),
'D11-F13':(s.ocv,dict(delays=[1e16,1.,1.,1.],early=.99,late=1.01),'Exact cumulative early/late path uncertainty envelopes'),
'D12-F05':(s.activity,dict(bits=[1,1,0,0,1,0,1,1]),'Rising/falling activity, duty, transition matrix and run lengths'),
'D12-F10':(s.power_states,dict(states=['ON','OFF','ON','OFF'],preserve=True),'Minimal retention insertion and transition-level audit'),
'D12-F13':(s.leakage,dict(active_w=.01,sleep_w=.001,active_fraction=.8,transition_j=1e-5,transitions_per_s=300.),'Exact power-gating energy decomposition and break-even analysis'),
'D13-F13':(s.tdr,dict(z0=50.,load=0.,length=.02,velocity=2e8),'Lossless reflection, accepted/reflected power and VSWR'),
'D14-F08':(s.absorber,dict(attenuation=1e-10,thickness=1e-10),'Matched 1D absorbing layer, power-loss and depth envelope'),
'D15-F13':(s.junction,dict(power=1e-12,theta=1e-6,ambient=300.),'Exact steady thermal rise and resistance/power sensitivities'),
'D17-F02':(s.stress,dict(current=-.1,area=1e-12),'Signed current-density stress and current/cross-section sensitivities'),
'D17-F13':(s.yield_poisson,dict(area=1e-15,density=1e-15),'Stable log yield and small defect probability'),
'D17-F14':(s.murphy,dict(area=1e-15,density=1e-15),'Stable Murphy yield, log probability and defect gradient'),
'D17-F17':(s.monte,dict(mean=1e16,sigma=.1,lower=1e16-2,upper=1e16+2,samples=1000,seed=42),'Scale-stable seeded yield and exact binomial interval'),
'D17-F18':(s.importance,dict(threshold=8.,shift=8.,samples=1000,seed=5),'Log-domain rare-event weights, ESS and unbiased uncertainty'),
}
