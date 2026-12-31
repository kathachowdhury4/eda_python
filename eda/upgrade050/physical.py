"""Bounded semiconductor, process, timing, power and reliability physics.

Retain the declared original assumptions. Profiles, sensitivities, loss and
uncertainty terms are derived from those assumptions rather than invented
material decks or calibrated process constants.
"""
from typing import Any as _EDAAny
import math
from fractions import Fraction as F
from collections import Counter
import numpy as np
from scipy.special import ndtr,log_ndtr,logsumexp
from scipy.stats import beta
from ..spec import require,result,positive,nonnegative

def _finite_fraction(x: '_EDAAny') -> 'float | None | None':
    try:y=float(x)
    except OverflowError:return None
    return y if math.isfinite(y) else None

def avalanche(alpha: '_EDAAny',length: '_EDAAny',initial: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(alpha=alpha,length=length,initial=initial);optical=F(alpha)*F(length);require(optical<100,'Multiplication range');z=float(optical)
    M=math.exp(z);I=initial*M;generated=initial*math.expm1(z)
    depth=[float(F(length)*F(i,32)) for i in range(33)];gain=[math.exp(z*i/32) for i in range(33)]
    return result(dict(current_a=I,multiplication=M,generated_current_a=generated,log_multiplication=z),dict(depth_m=depth,current_a=[initial*g for g in gain],multiplication=gain),sensitivity=dict(d_log_gain_d_alpha_m=length,d_log_gain_d_length_m_inv=alpha),log_current_a=math.log(initial)+z if initial else None)

def ald(cycles: 'int',growth: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(cycles=cycles,growth=growth);require(type(cycles)is int,'Whole deposition cycles')
    C=F(cycles);G=F(growth);milestones=sorted({cycles*i//32 for i in range(33)})
    return result(dict(thickness_m=float(C*G)),dict(cycles=milestones,thickness_m=[float(F(i)*G) for i in milestones]),sensitivities=dict(d_thickness_d_cycle_m=growth,d_thickness_d_growth=cycles),incremental_growth_m=growth if cycles else 0.)

def epitaxy(initial: '_EDAAny',velocity: '_EDAAny',time: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(initial=initial,velocity=velocity,time=time);A,V,T=map(F,(initial,velocity,time));increment=V*T
    sample=[T*F(i,32) for i in range(33)]
    return result(dict(thickness_m=float(A+increment),grown_thickness_m=float(increment)),dict(time_s=list(map(float,sample)),interface_position_m=[float(A+V*t) for t in sample],grown_thickness_m=[float(V*t) for t in sample]),sensitivity=dict(d_position_d_time_m_s=velocity,d_position_d_velocity_s=time,d_position_d_initial=1.))

def slew(input_slew: '_EDAAny',rc_slew: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(input_slew=input_slew,rc_slew=rc_slew);v=math.hypot(input_slew,rc_slew)
    a=input_slew/v if v else 0.;b=rc_slew/v if v else 0.
    return result(dict(slew=v),quadrature_contribution=dict(input_fraction=a*a,rc_fraction=b*b),sensitivity=dict(input_slew=a,rc_slew=b),gradient_defined=bool(v))

def ceff(charge: '_EDAAny',voltage_change: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(charge=charge);positive(voltage_change=voltage_change);Q,V=map(F,(charge,voltage_change));C=Q/V
    return result(dict(capacitance_f=float(C),equivalent_stored_energy_j=float(Q*V/2)),sensitivity=dict(d_capacitance_d_charge=_finite_fraction(1/V),d_capacitance_d_voltage=_finite_fraction(-Q/(V*V))),scope_energy='Constant equivalent capacitance; not nonlinear terminal-energy integration')

def mmmc(scenarios: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(scenarios)<=1000 and len({x['name'] for x in scenarios})==len(scenarios),'Scenario list')
    gaps=[F(x['required'])-F(x['arrival']) for x in scenarios];worst=min(gaps);critical=[x['name'] for x,v in zip(scenarios,gaps) if v==worst];violations=[dict(name=x['name'],slack=float(v),minimum_required_time_increase=float(-v)) for x,v in zip(scenarios,gaps) if v<0]
    return result(dict(worst_slack=float(worst),all_pass=worst>=0,total_negative_slack=float(sum(v for v in gaps if v<0)),violating_scenarios=len(violations)),slacks=list(map(float,gaps)),critical_scenarios=critical,violations=violations)

def ocv(delays: '_EDAAny',early: '_EDAAny',late: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(early=early,late=late);require(early<=late and 1<=len(delays)<=10000 and min(delays)>=0,'Derating bounds')
    E,L=map(F,(early,late));s=F(0);e=[0.];l=[0.]
    for t in delays:s+=F(t);e.append(float(s*E));l.append(float(s*L))
    return result(dict(early_ns=e[-1],late_ns=l[-1],nominal_ns=float(s),uncertainty_window_ns=float(s*(L-E))),dict(early_arrival_ns=e,late_arrival_ns=l,segment_index=list(range(len(e)))),segment_uncertainty_ns=[float(F(t)*(L-E)) for t in delays])

def activity(bits: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(bits)>=2 and all(b in (0,1) for b in bits),'Binary trace required')
    transitions=Counter(zip(bits,bits[1:]));n=len(bits)-1;rise=transitions[0,1];fall=transitions[1,0]
    runs=[];last=bits[0];count=0
    for x in bits:
        if x!=last:runs.append([last,count]);last=x;count=0
        count+=1
    runs.append([last,count])
    return result(dict(rising_activity=rise/n,toggle_fraction=(rise+fall)/n,falling_activity=fall/n,high_duty_cycle=sum(bits)/len(bits),rise_count=rise,fall_count=fall),run_lengths=runs,transition_counts=[[0,0,transitions[0,0]],[0,1,rise],[1,0,fall],[1,1,transitions[1,1]]])

def power_states(states: '_EDAAny',preserve: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(states)<=10000 and set(states)<={'ON','OFF','RETENTION'},'Power state')
    bad=[];correct=[states[0]];counts=Counter()
    for i,(a,b) in enumerate(zip(states,states[1:])):
        counts[a,b]+=1
        if preserve and a=='ON' and b=='OFF':bad.append(i+1);correct.append('RETENTION')
        correct.append(b)
    return result(dict(legal=not bad,minimum_retention_insertions=len(bad)),illegal_transition_indices=bad,repaired_sequence=correct,dwell_samples={k:states.count(k) for k in ('ON','OFF','RETENTION')},transition_counts=[[a,b,n] for (a,b),n in sorted(counts.items())])

def leakage(active_w: '_EDAAny',sleep_w: '_EDAAny',active_fraction: '_EDAAny',transition_j: '_EDAAny',transitions_per_s: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(active_w=active_w,sleep_w=sleep_w,transition_j=transition_j,transitions_per_s=transitions_per_s);require(0<=active_fraction<=1,'Invalid duty fraction')
    A,S,F0,J,R=map(F,(active_w,sleep_w,active_fraction,transition_j,transitions_per_s));a=A*F0;b=S*(1-F0);c=J*R;mean=a+b+c
    margin=A-S;threshold=c/margin if margin>0 else None
    return result(dict(average_w=float(mean),power_saved_w=float(A-mean),gating_beneficial=mean<A),power_components=dict(active_w=float(a),sleep_w=float(b),transition_w=float(c)),break_even_sleep_fraction=_finite_fraction(threshold) if threshold is not None else None,break_even_possible=threshold is not None and threshold<=1)

def tdr(z0: '_EDAAny',load: '_EDAAny',length: '_EDAAny',velocity: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(z0=z0,velocity=velocity);nonnegative(load=load,length=length);Z,L,D,V=map(F,(z0,load,length,velocity))
    g=(L-Z)/(L+Z);t=2*D/V;power=g*g;vswr=(1+abs(g))/(1-abs(g)) if abs(g)<1 else None
    return result(dict(reflection=float(g),return_time_s=float(t),reflected_power_fraction=float(power),accepted_power_fraction=float(1-power)),standing_wave_ratio=_finite_fraction(vswr) if vswr is not None else None,reflection_polarity='negative' if g<0 else 'positive' if g>0 else 'matched',normalized_reflected_step=[[float(t),float(g)]],round_trip_distance_m=float(2*D))

def absorber(attenuation: '_EDAAny',thickness: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(attenuation=attenuation,thickness=thickness);z=F(attenuation)*F(thickness);zf=float(z);amp=math.exp(-zf);power=math.exp(-2*zf)
    return result(dict(transmission=amp,power_transmission=power,power_absorbed=-math.expm1(-2*zf),attenuation_db=20/math.log(10)*zf),dict(depth_m=[float(F(thickness)*F(i,32)) for i in range(33)],amplitude=[math.exp(-zf*i/32) for i in range(33)]),log_amplitude=-zf)

def junction(power: '_EDAAny',theta: '_EDAAny',ambient: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(power=power,theta=theta);positive(ambient=ambient);P,T,A=map(F,(power,theta,ambient));rise=P*T
    return result(dict(junction_k=float(A+rise),temperature_rise_k=float(rise)),sensitivity=dict(d_temperature_d_power_k_w=theta,d_temperature_d_resistance_w=power,d_temperature_d_ambient=1.),thermal_balance=dict(heat_input_w=power,heat_removed_w=power))

def stress(current: '_EDAAny',area: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(area=area);I,A=map(F,(current,area));j=I/A
    return result(dict(current_density_a_m2=float(abs(j)),signed_current_density_a_m2=float(j)),current_direction='negative' if I<0 else 'positive' if I>0 else 'zero',sensitivity=dict(d_signed_density_d_current=_finite_fraction(1/A),d_signed_density_d_area=_finite_fraction(-I/(A*A))),log_abs_current_density=math.log(abs(current))-math.log(area) if current else None)

def yield_poisson(area: '_EDAAny',density: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(area=area,density=density);z=float(F(area)*F(density));Y=math.exp(-z)
    return result(dict(yield_fraction=Y,defect_probability=-math.expm1(-z),expected_defects=z,log_yield=-z),log_yield_sensitivity=dict(area=-density,density=-area),zero_defect_probability=Y)

def murphy(area: '_EDAAny',density: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(area=area,density=density);x=float(F(area)*F(density))
    if x==0:z=0.
    elif x<1e-3:z=-x+x*x/12-x**4/1440+x**6/90720
    else:z=2*(math.log(-math.expm1(-x))-math.log(x))
    if x<1e-3:der=-1+x/6-x**3/360+x**5/15120
    elif x>700:der=-2/x
    else:der=2*(1/math.expm1(x)-1/x)
    return result(dict(yield_fraction=math.exp(z),defect_probability=-math.expm1(z),expected_defects=x,log_yield=z),log_yield_sensitivity=dict(area=der*density,density=der*area),d_log_yield_d_defect_expectation=der)

def _normal_interval(a: '_EDAAny',b: '_EDAAny') -> 'float':
    # Tail-stable analytic probability, including both narrow and extreme tails.
    if a>=0:
        u=log_ndtr(-a);v=log_ndtr(-b)
    else:
        u=log_ndtr(b);v=log_ndtr(a)
    if u==-math.inf:return 0.
    return float(math.exp(u)*(-math.expm1(v-u))) if v<u else 0.

def monte(mean: '_EDAAny',sigma: '_EDAAny',lower: '_EDAAny',upper: '_EDAAny',samples: '_EDAAny',seed: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(sigma=sigma);require(lower<upper and 1<=samples<=100000 and 0<=seed<=2**32-1,'Invalid sampling plan')
    a=float((np.longdouble(lower)-np.longdouble(mean))/np.longdouble(sigma));b=float((np.longdouble(upper)-np.longdouble(mean))/np.longdouble(sigma));z=np.random.default_rng(seed).standard_normal(samples); passed=int(np.count_nonzero((z>=a)&(z<=b)));p=passed/samples
    zc=1.95996398454;den=1+zc*zc/samples;mid=(p+zc*zc/(2*samples))/den;radius=zc*math.sqrt(p*(1-p)/samples+zc*zc/(4*samples*samples))/den
    cp=[0. if passed==0 else float(beta.ppf(.025,passed,samples-passed+1)),1. if passed==samples else float(beta.ppf(.975,passed+1,samples-passed))]
    exact=_normal_interval(a,b)
    return result(dict(yield_fraction=p,ci_low=max(0.,mid-radius),ci_high=min(1.,mid+radius),samples=samples,passed=passed,rejected=samples-passed,analytic_yield=exact,absolute_sampling_error=abs(p-exact)),exact_binomial_interval=cp,standardized_specification=[a if math.isfinite(a) else None,b if math.isfinite(b) else None])

def importance(threshold: '_EDAAny',shift: '_EDAAny',samples: '_EDAAny',seed: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=samples<=100000 and abs(shift)<=10 and abs(threshold)<=10,'Sampling bounds');z=np.random.default_rng(seed).normal(shift,1.,samples)
    mask=z>=threshold;logw=-shift*z[mask]+shift*shift/2
    if len(logw):
        logsum=float(logsumexp(logw));logsum2=float(logsumexp(2*logw));estimate=math.exp(logsum-math.log(samples));second=math.exp(logsum2-math.log(samples));variance=max(0.,second-estimate*estimate) if samples>1 else 0.;ess=math.exp(2*logsum-logsum2)
    else:estimate=0.;variance=0.;ess=0.;logsum=-math.inf
    se=math.sqrt(variance/samples);sample_se=math.sqrt(variance/(samples-1)) if samples>1 else None
    return result(dict(samples=samples,estimate=estimate,standard_error=se,analytic=float(ndtr(-threshold)),proposal_tail_hits=int(mask.sum()),effective_weighted_samples=ess),unbiased_sample_standard_error=sample_se,log_estimate=logsum-math.log(samples) if math.isfinite(logsum) else None,analytic_log_probability=float(log_ndtr(-threshold)))
