"""Independent finite-difference, charge/current balance and AC certificates."""
from typing import Any as _EDAAny
import math
import numpy as np
from ..compact_research import MODELS
from ..compact_research_reference import oracle

def check(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny',*,derivatives: 'bool'=True) -> 'dict[_EDAAny, _EDAAny]':
    m=o['metrics'];r=oracle(fid,p)
    values=[('output_current_a',r['output_current_a']),('control_current_a',r['control_current_a']),('return_current_a',r['return_current_a']),('stored_charge_c',r['stored_charge_c']),('power_w',r['power_w'])]
    errs=[abs(m[k]-v)/max(abs(v),1e-28) for k,v in values]
    current=np.array(o['currents_a']);charge=np.array(o['terminal_charges_c']);J=np.array(o['current_jacobian']);C=np.array(o['charge_jacobian']);G3=np.array(o['conductance_matrix_s']);C3=np.array(o['capacitance_matrix_f']);Y=np.array(o['y_imag_s'])
    def balance(x: '_EDAAny',axis: '_EDAAny') -> 'bool':return bool(np.all(abs(x.sum(axis=axis))<=1e-12*np.maximum(abs(x).sum(axis=axis),1e-30)))
    checks=dict(dc=max(errs)<=5e-8,current_conservation=balance(current,0) and balance(J,0),charge_conservation=balance(charge,0) and balance(C,0),matrix_conservation=balance(G3,0) and balance(G3,1) and balance(C3,0) and balance(C3,1),frequency_identity=np.allclose(Y,2*math.pi*o['frequency_hz']*C3,rtol=1e-12,atol=1e-30))
    # Independent local numerical derivatives of the high-precision oracle.
    # Mixed scale is documented; near-zero and piecewise kinks use one-sided
    # limits, never claim smoothness where the terminal model is nonsmooth.
    if derivatives:
        keys=['vbe','vce','temperature_k'] if 'vbe' in p else ['vgs','vds','temperature_k'];frac=0. if 'vbe' in p else .5
        def vec(x: '_EDAAny') -> '_EDAAny':
            rr=oracle(fid,x);return np.array([rr['control_current_a'],rr['output_current_a'],rr['return_current_a'],rr['stored_charge_c'],rr['power_w']])
        base=np.array([r['control_current_a'],r['output_current_a'],r['return_current_a'],r['stored_charge_c'],r['power_w']])
        ad=np.vstack([J,C[0],o['power_gradient']]);max_der=0.;passed=True
        for n,key in enumerate(keys):
            h=2e-6*max(1.,abs(p[key])) if n<2 else 1e-5*max(1.,abs(p[key]));lo,hi,_=MODELS[fid].parameters_schema[key]
            left=vec(dict(p,**{key:p[key]-h})) if p[key]-h>=lo else None;right=vec(dict(p,**{key:p[key]+h})) if p[key]+h<=hi else None
            candidates=[]
            if left is not None and right is not None:candidates.append((right-left)/(2*h))
            if left is not None:candidates.append((base-left)/h)
            if right is not None:candidates.append((right-base)/h)
            # Near a piecewise boundary the analytic convention may use
            # either side; verify the whole vector against one admissible
            # derivative, not per component cherry-picking.
            es=[np.max(abs(ad[:,n]-ref)/np.maximum(np.maximum(abs(ref),abs(base)*1e-5/max(1.,abs(p[key]))),1e-25)) for ref in candidates]
            e=min(es);max_der=max(max_der,float(e));passed&=e<=.02
        checks['independent_derivative']=bool(passed);errs.append(max_der)
        checks['charge_partition']=np.allclose(C[1],-frac*C[0],rtol=1e-12,atol=1e-30) and np.allclose(C[2],-(1-frac)*C[0],rtol=1e-12,atol=1e-30)
    return dict(checks={k:bool(v) for k,v in checks.items()},grade=100*max(0.,1-max(errs)),passed=all(checks.values()) and max(errs)<=.05,dc_reference=r,max_normalized_error=max(errs))

def coupled_check(spec: '_EDAAny',out: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Independent residual check in high-precision device equations, including
    each implicit charge and thermal step, not the candidate's Newton residual."""
    f=spec['fid'];p=MODELS[f].params(spec['parameters']);gate='vbe' if 'vbe' in p else 'vgs';node='vce' if 'vbe' in p else 'vds';frac=0. if gate=='vbe' else .5;dt=spec['dt_s'];C=spec['capacitance_f'];R=spec['load_ohm'];Rt=spec['thermal_resistance_k_w'];Ct=spec['thermal_capacitance_j_k'];V=spec['supply_v'];ambient=spec['ambient_k'];T0=spec['initial_temperature_k'];prev=oracle(f,dict(p,**{node:spec['initial_node_v'],'temperature_k':T0}));q0=C*spec['initial_node_v']-frac*prev['stored_charge_c'];Psum=Hsum=0.;errors=[]
    for g,row in zip(spec['controls'],out['steps']):
        v=row['output_v'];T=row['temperature_k'];o=oracle(f,dict(p,**{gate:g,node:v,'temperature_k':T}));q=C*v-frac*o['stored_charge_c'];I=o['output_current_a'];P=o['power_w'];elec=(q-q0)/dt+I-(V-v)/R;H=(T-ambient)/Rt;thermal=Ct*(T-T0)/dt+H-P
        e=abs(elec)/max(1e-11,abs((q-q0)/dt),abs(I),abs((V-v)/R));t=abs(thermal)/max(1e-11,abs(Ct*(T-T0)/dt),abs(H),abs(P));errors.extend([e,t,abs(row['device_current_a']-I)/max(abs(I),1e-15),abs(row['node_charge_c']-q)/max(abs(q),1e-20)])
        T0=T;q0=q;Psum+=P*dt;Hsum+=H*dt
    energy=Psum-Hsum-Ct*(T0-spec['initial_temperature_k'])
    return dict(passed=len(out['steps'])==len(spec['controls']) and max(errors)<=.01 and abs(energy)<=1e-10+1e-6*abs(Psum),grade=100*max(0,1-max(errors)),max_normalized_residual=max(errors),thermal_conservation_error_j=energy)
