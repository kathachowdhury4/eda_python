"""Model discovery, independent comparison, physical admission, and OR selection."""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
from eda.observability import instrument as _eda_instrument
from pathlib import Path
from time import perf_counter
import json, math, hashlib, inspect
import numpy as np
from ..models import MODELS
from ..spec import require, clean
from . import kernels as k
from .reference import reference
from .or14 import select as or_select, METHODS

# Each tuple: implementation, primary observable, method, mandatory law/probe.
UPGRADES={
 'D01-F01':(k.poisson,'midpoint_v','Exact quadratic potential and analytic electric field','Poisson equation / Dirichlet boundary'),
 'D01-F02':(k.continuity,'density_m3','Exponential finite-volume reaction integration','Particle balance / nonnegative density'),
 'D01-F03':(k.drift,'current_density_a_m2','Closed-form fitted drift-diffusion flux','Charge transport / nonnegative density'),
 'D01-F11':(k.srh,'rate_m3_s','Extended precision detailed balance numerator','Shockley–Read–Hall detailed balance'),
 'D01-F12':(k.auger,'rate_m3_s','Extended precision Auger rate','Auger detailed balance'),
 'D01-F13':(k.radiative,'rate_m3_s','Extended precision radiative recombination','Radiative detailed balance'),
 'D02-F11':(k.activation,'active_m3','Cancellation-free activation propagator','Conservation of active/inactive dopants'),
 'D04-F06':(k.rc_exp,'final_v','Exponential integrator','KCL / passive RC response'),
 'D04-F07':(k.rc_pade,'final_v','Fourth-order Padé with passive subcycling','KCL / passive RC response'),
 'D04-F08':(k.rc_bdf,'final_v','Refined BDF2 with exact initial step','KCL / passive RC response'),
 'D04-F09':(k.rc_adaptive,'final_v','Adaptive implicit Radau collocation','KCL / passive RC response'),
 'D04-F12':(k.rc_exact,'final_v','Cancellation-free closed form','KCL / passive RC response'),
 'D04-F13':(k.shooting,'initial_v,peak_v','Stable periodic affine fixed point','Periodic KCL / passive RC response'),
 'D04-F17':(k.noise,'variance_v2','Stable band integration via arctangent difference identity','Johnson–Nyquist nonnegative variance'),
 'D14-F02':(k.maxwell,'electric','Fourier exponential Maxwell propagation','Periodic Maxwell norm conservation'),
 'D15-F01':(k.thermal,'cell_heat_flux_w_m2','Exact layered source-driven flux on 3D tetrahedral mesh','Fourier heat flux / interface and energy balance'),
 'D15-F07':(k.radiation,'heat_w','Factored Stefan–Boltzmann temperature difference','Thermal flux direction / radiative equilibrium'),
 'D15-F19':(k.coupling,'temperature_k,power_w','Direct coupled Schur elimination','Joule heating / electrothermal equilibrium'),
 'D03-F03':(k.bjt,'collector_a','Extended precision coupled junction transport','BJT reciprocity and KCL'),
 'D03-F17':(k.ekv,'drain_a','Stable softplus difference for weak/strong inversion','Source/drain antisymmetry'),
 'D09-F09':(k.lse,'smooth_wirelength','Common-mode centered log-sum-exp','Translation invariance / HPWL lower bound'),
 'D12-F15':(k.rlc,'voltage_v','Equilibrated exact matrix state transition','RLC initial condition / passive envelope'),
 'D17-F15':(k.clustered,'yield_fraction','Log-domain clustered defect yield','Probability bounds'),
 'D19-F19':(k.expected_improvement,'expected_improvement','Positive-integral Gaussian tail acquisition','Nonnegative expected improvement'),

}
DATA=Path(__file__).resolve().parents[2]/'data'/'family_detailed_design.json'

def catalog(query: 'str'='') -> 'list[_EDAAny]':
    require(type(query)is str and len(query)<=200,'query bounds')
    rows=[]
    for d in json.loads(DATA.read_text()):
        fid=d['family_id'];u=UPGRADES.get(fid);core=MODELS.get(fid)
        row=dict(family_id=fid,name=d['family_name'],domain=d['source_family']['domain'],core_available=core is not None,
                 unit=core.unit if core else None,scope=core.scope if core else None,
                 candidate_status='implemented_pending_case_gate' if u else ('not_implemented' if core else 'blocked_exact_core'),
                 upgrade_id=f'{fid}-U035' if u else None,method=u[2] if u else None,
                 principle=u[3] if u else None,design=d['algorithm_design'])
        words=query.lower().split();hay=' '.join(str(v) for v in row.values()).lower()
        if all(w in hay for w in words):rows.append(row)
    return rows

def observed(fid: '_EDAAny',out: '_EDAAny',key: '_EDAAny') -> '_EDAAny':
    if fid=='D15-F01':return np.asarray(out['field'][key])[:,2]
    if ',' in key:return np.array([out['metrics'][x] for x in key.split(',')])
    return np.asarray(out['series'][key] if key in out['series'] else [out['metrics'][key]],float)

def error(actual: '_EDAAny',ref: '_EDAAny') -> 'float':
    actual=np.asarray(actual,float);ref=np.asarray(ref,float)
    require(actual.shape==ref.shape and np.all(np.isfinite(actual)) and np.all(np.isfinite(ref)),'comparison shape/finite gate')
    return float(np.linalg.norm(actual-ref)/max(np.linalg.norm(ref),1e-290))

def physical(fid: '_EDAAny',p: '_EDAAny',out: '_EDAAny') -> '_EDAAny':
    s=out['series'];m=out['metrics'];checks={}
    if fid=='D01-F01':
        checks['dirichlet']=bool(np.allclose([s['potential_v'][0],s['potential_v'][-1]],[p['v0'],p['v1']],rtol=0,atol=1e-12))
        checks['poisson_field_gradient']=bool(np.allclose(np.diff(s['electric_field_v_m'])/np.diff(s['x']),p['rho']/p['epsilon'],rtol=1e-6,atol=1e-5))
    elif fid=='D01-F02':
        n=np.asarray(s['density_m3']);expected=sum(p['initial'])*math.exp(-p['dt']*p['steps']/p['lifetime'])+len(n)*p['generation']*p['lifetime']*(-math.expm1(-p['dt']*p['steps']/p['lifetime']))
        checks.update(positivity=bool(np.min(n)>=0),particle_balance=math.isclose(float(n.sum()),expected,rel_tol=1e-7,abs_tol=1e-12))
    elif fid=='D01-F03':
        n=s['density_m3'];checks.update(positivity=min(n)>=0,contacts=math.isclose(n[0],p['left'],rel_tol=1e-12) and math.isclose(n[-1],p['right'],rel_tol=1e-12))
    elif fid in ('D01-F11','D01-F12','D01-F13'):
        ref=reference(fid,p,out)[0];checks['detailed_balance_sign']=bool(np.sign(m['rate_m3_s'])==np.sign(ref))
    elif fid=='D02-F11':
        checks.update(positivity=0<=m['active_m3']<=p['total'],atom_balance=math.isclose(m['active_m3']+m['inactive_m3'],p['total'],rel_tol=1e-13))
    elif fid in ('D04-F06','D04-F07','D04-F08','D04-F09','D04-F12'):
        y=np.asarray(s['voltage_v']);initial=p.get('x0',0.);v=p['v'];eps=1e-10*max(1,abs(v),abs(initial))
        checks.update(initial=abs(y[0]-initial)<=eps,passive=bool(np.min(y)>=min(initial,v)-eps and np.max(y)<=max(initial,v)+eps),monotone=bool(np.all(np.diff(y)*np.sign(v-initial)>=-eps)))
        # Dissipative energy decreases monotonically, independent of the numerical stepper.
        checks['energy_decay']=bool(np.all(np.diff((y-v)**2)<=eps*max(1,abs(v),abs(initial))))
    elif fid=='D04-F13':
        checks.update(periodic=m['periodic_error']<=1e-10*max(1,abs(p['high']),abs(p['low'])),passive=min(p['high'],p['low'])<=m['initial_v']<=max(p['high'],p['low']) and min(p['high'],p['low'])<=m['peak_v']<=max(p['high'],p['low']))
    elif fid=='D04-F17':
        checks['nonnegative_variance']=m['variance_v2']>=0;checks['thermal_bound']=not p['capacitance'] or m['variance_v2']<=1.380649e-23*p['temperature']/p['capacitance']*(1+1e-12)
    elif fid=='D14-F02':
        y=np.array(s['electric']);checks['energy_conservation']=abs(float(y@y)*2/p['cells']-1)<1e-10
    elif fid=='D15-F01':
        checks['energy_balance']=abs(m['hot_face_input_w']+m['cold_face_input_w']+m['generated_w'])<=1e-8*max(1,abs(m['hot_face_input_w']),abs(m['cold_face_input_w']),abs(m['generated_w']))
        v=np.asarray(out['geometry']['vertices_m']);T=np.asarray(out['field']['nodal_values']);checks['dirichlet']=bool(np.allclose(T[v[:,2]==v[:,2].min()],p['cold']) and np.allclose(T[v[:,2]==v[:,2].max()],p['hot']))
    elif fid=='D15-F07':checks['heat_direction']=bool(np.sign(m['heat_w'])==np.sign(p['surface']-p['ambient'])) if p['emissivity']*p['area'] else m['heat_w']==0
    elif fid=='D15-F19':
        t,power=m['temperature_k'],m['power_w'];checks['thermal_balance']=math.isclose(t,p['ambient']+p['theta']*power,rel_tol=1e-12,abs_tol=p['tol']);checks['joule_balance']=math.isclose(power,p['i']**2*p['r0']*(1+p['alpha']*(t-p['ambient'])),rel_tol=1e-9,abs_tol=p['tol'])
    elif fid=='D03-F03':
        checks['kcl']=math.isclose(m['emitter_a'],m['collector_a']+m['base_a'],rel_tol=1e-12,abs_tol=1e-30)
    elif fid=='D03-F17':
        checks['drain_direction']=bool(np.sign(m['drain_a'])==np.sign(p['vd']-p['vs']))
    elif fid=='D09-F09':
        points=np.asarray(p['points']);hpwl=float(np.ptp(points,axis=0).sum());checks['hpwl_bound']=m['smooth_wirelength']>=hpwl-1e-12*max(1,hpwl)
    elif fid=='D12-F15':
        checks['initial_voltage']=math.isclose(s['voltage_v'][0],p['voltage'],rel_tol=1e-12,abs_tol=1e-15)
        checks['passive_energy_envelope']=max(abs(np.asarray(s['voltage_v'])-(p['voltage']-p['r']*p['load'])))<=abs(p['load'])*math.hypot(p['r'],math.sqrt(p['l']/p['c']))+1e-10*max(1,p['voltage'])
    elif fid=='D17-F15':checks['probability_bounds']=0<=m['yield_fraction']<=1
    elif fid=='D19-F19':checks['nonnegative_acquisition']=m['expected_improvement']>=0
    return clean(checks)

def compare(fid: '_EDAAny',parameters: '_EDAAny'=None,*,run_or: 'bool'=True) -> '_EDAAny':
    require(fid in MODELS,'Core unavailable; no substitution')
    if fid not in UPGRADES:return dict(family_id=fid,selected='core',status='no_upgrade_implemented',output=MODELS[fid].run(parameters))
    model=MODELS[fid];p=model.parameters(parameters);solver,key,method,principle=UPGRADES[fid];rows=[];outputs={}
    for label,fn in [('core',model.solver),('upgrade',solver)]:
        try:
            t=perf_counter();out=clean(fn(**p));elapsed=max(1e-9,perf_counter()-t)
            ref=reference(fid,p,out);err=error(observed(fid,out,key),ref)
            grade=100*max(0.,1-err);checks=physical(fid,p,out)
            rows.append(dict(option=label,error=err,grade=grade,seconds=elapsed,checks=checks,reference_count=len(ref),eligible=grade>=95 and all(checks.values())))
            outputs[label]=out
        except Exception as e:rows.append(dict(option=label,eligible=False,error=None,grade=None,failure=type(e).__name__,message=_eda_handled_error(e)[:300]))
    core,up=rows;improvement=up['eligible'] and (not core['eligible'] or up['error']<max(1e-13,core['error'])*.5 and core['error']>1e-13)
    # Accuracy improvement and all physical probes required. OR never bypasses a hard constraint.
    allowed=[r for r in rows if r['eligible'] and (r['option']=='core' or improvement)]
    chosen='core';or_result=None
    if allowed and not core['eligible']:chosen=allowed[0]['option']
    if len(allowed)==2 and run_or:
        X=np.array([[max(0,1-r['error']/max(core['error'],up['error'],1e-13)),min(1,r['grade']/100),1.] for r in allowed])
        times=np.array([r['seconds'] for r in allowed]);or_result=or_select(X,np.array([.7,.2,.1]),times,['relative_accuracy','grade','physics'],float(max(times)*1.01))
        chosen=allowed[or_result['pick']]['option']
    elif improvement and not run_or:chosen='upgrade'
    if chosen not in outputs or not next(r['eligible'] for r in rows if r['option']==chosen):
        chosen=None
    return clean(dict(family_id=fid,upgrade_id=f'{fid}-U035',method=method,principle=principle,reference='independent 80-digit analytical/linear-system reference',unit=model.unit,scope=model.scope,comparison=rows,material_improvement=improvement,selected=chosen,or_selection=or_result,output=outputs.get(chosen)))

@_eda_instrument("upgrade035.registry.execute")
def execute(project: '_EDAAny',dest: '_EDAAny') -> '_EDAAny':
    from ..workflow031 import seal
    require(isinstance(project,dict) and set(project)<= {'family_id','parameters','query','extension'} and sum(x in project for x in ('family_id','query','extension'))==1,'model selection request')
    dest=Path(dest);dest.mkdir()
    if 'extension' in project:
        from .poisson3d import solve
        require(project['extension']=='electrostatic_volume_3d' and isinstance(project.get('parameters'),dict),'extension contract')
        result=solve(**project['parameters'])
    else:result=compare(project['family_id'],project.get('parameters')) if 'family_id' in project else dict(families=catalog(project['query']))
    (dest/'model_selection.json').write_text(json.dumps(result,indent=2,allow_nan=False));seal(dest);return result
