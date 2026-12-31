"""Bounded analytical reliability and frictional point-contact models."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli
import math,json,hashlib,argparse
from pathlib import Path
from .spec import require
def finite(x: '_EDAAny') -> '_EDAAny':return type(x) in (float,int) and math.isfinite(x)
def pos(x: '_EDAAny') -> '_EDAAny':return finite(x) and x>0
def friction(spec: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={'normal_force_n','mu','tangent_stiffness_n_m','displacements_m'},'Friction schema')
    N,mu,k,x=(spec[v] for v in ('normal_force_n','mu','tangent_stiffness_n_m','displacements_m'))
    require(pos(N) and pos(mu) and pos(k) and isinstance(x,list) and 1<=len(x)<=100000 and all(finite(v) for v in x),'Friction parameters')
    p=0.;old=0.;elastic=0.;work=0.;diss=0.;rows=[];limit=N*mu
    for u in x:
        # exact work for monotonic increment: integrate elastic leg until Coulomb limit, then sliding leg
        trial=k*(u-p);f=max(-limit,min(limit,trial));newp=u-f/k;slip=newp-p
        E=f*f/(2*k);diss+=limit*abs(slip);work+=E-elastic+limit*abs(slip)
        rows.append(dict(displacement_m=u,reaction_n=f,slip_m=newp,elastic_energy_j=E,dissipated_j=diss,sliding=abs(slip)>1e-15))
        p=newp;old=u;elastic=E
    return dict(scope='one tangential DOF spring-slider under fixed normal load, not 3D contact FEM',history=rows,work_j=work,dissipation_j=diss,energy_balance_j=abs(work-elastic-diss))
def fatigue(spec: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={'blocks','sn_reference_pa','sn_reference_cycles','sn_exponent','creep_a','creep_n'},'Fatigue creep schema')
    blocks,ref,n,m,A,p=(spec[k] for k in ('blocks','sn_reference_pa','sn_reference_cycles','sn_exponent','creep_a','creep_n'))
    require(all(pos(x) for x in (ref,n,m,A,p)) and isinstance(blocks,list) and 1<=len(blocks)<=100000,'Fatigue constants')
    damage=0.;creep=0.;history=[]
    for b in blocks:
        require(isinstance(b,dict) and set(b)=={'stress_amplitude_pa','cycles','creep_stress_pa','hold_s'} and pos(b['stress_amplitude_pa']) and all(finite(b[k]) and b[k]>=0 for k in ('cycles','creep_stress_pa','hold_s')),'Load block')
        life=n*(ref/b['stress_amplitude_pa'])**m;damage+=b['cycles']/life;creep+=A*b['creep_stress_pa']**p*b['hold_s'];require(math.isfinite(damage) and math.isfinite(creep),'Out of model range');history.append(dict(cycles_to_failure=life,miner_damage=damage,creep_strain=creep))
    return dict(scope='linear Miner accumulation, supplied S-N power law, constant Norton creep coefficients; no temperature, multiaxial or calibrated lifetime',history=history,miner_damage=damage,creep_strain=creep,miner_limit_reached=damage>=1)
def fracture(spec: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={'stress_pa','crack_half_length_m','geometry_factor','young_pa','poisson','plane_strain','toughness_pa_sqrt_m'},'LEFM schema')
    s,a,Y,E,nu,plane,Kc=(spec[k] for k in ('stress_pa','crack_half_length_m','geometry_factor','young_pa','poisson','plane_strain','toughness_pa_sqrt_m'))
    require(all(pos(x) for x in (s,a,Y,E,Kc)) and finite(nu) and -1<nu<.5 and type(plane)is bool,'LEFM bounds');K=Y*s*math.sqrt(math.pi*a);G=K*K/E*(1-nu*nu if plane else 1)
    return dict(scope='Mode I analytical LEFM with caller-supplied geometry factor; no crack mesh or propagation',stress_intensity_pa_sqrt_m=K,energy_release_j_m2=G,critical_threshold_exceeded=K>=Kc)
def thermal_feedback(spec: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(isinstance(spec,dict) and set(spec)=={'ambient_k','r0_ohm','alpha_per_k','thermal_resistance_k_w','current_a'},'Electrothermal schema')
    T,R,a,th,I=(spec[k] for k in ('ambient_k','r0_ohm','alpha_per_k','thermal_resistance_k_w','current_a'));require(all(pos(x) for x in (T,R,th)) and finite(a) and a>=0 and finite(I),'Electrothermal inputs')
    q=R*I*I*th;require(a*q<1,'No stable positive linear electrothermal fixed point')
    # fixed point iteration with explicit convergence gate. Near instability is rejected by iteration budget.
    x=0.
    for i in range(10000):
        y=q*(1+a*x)
        if abs(y-x)<=1e-10*max(1.,y):x=y;break
        x=y
    else:raise ValueError('Electrothermal convergence limit')
    r=R*(1+a*x);P=I*I*r
    return dict(scope='lumped constant-current electrothermal resistor and thermal resistance feedback',temperature_k=T+x,resistance_ohm=r,power_w=P,thermal_balance_w=abs(P-x/th),iterations=i+1)
@_eda_instrument("reliability030.execute")
def execute(spec: '_EDAAny',dest: '_EDAAny') -> '_EDAAny':
    require(isinstance(spec,dict) and set(spec)=={'analysis','controls'} and spec['analysis'] in ('friction','fatigue','fracture','thermal_feedback'),'Reliability project schema')
    r={'friction':friction,'fatigue':fatigue,'fracture':fracture,'thermal_feedback':thermal_feedback}[spec['analysis']](spec['controls']);dest=Path(dest);require(not dest.exists(),'New output directory');dest.mkdir(parents=True)
    for n,v in [('project.json',spec),('results.json',r)]: (dest/n).write_text(json.dumps(v,indent=2,allow_nan=False))
    (dest/'manifest.json').write_text(json.dumps({f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in dest.iterdir()},indent=2));return r
@_eda_instrument("reliability030.main")
def main() -> None:
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('project');p.add_argument('output');a=p.parse_args();execute(json.loads(Path(a.project).read_text()),a.output)
if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
