"""Independent high-precision compact current/charge and moment reference.
The intrinsic DC and charge oracle does not use production automatic
differentiation. Charge partition is independently integrated polynomially;
junction charge uses algebraically rationalized formulas.
"""
from typing import Any as _EDAAny
import math,numpy as np
from ..compact_research_reference import oracle
from ..compact_research import K_OVER_Q,MODELS

def state(fid: '_EDAAny',p: '_EDAAny',c: '_EDAAny') -> '_EDAAny':
    r=oracle(fid,p);q=r['stored_charge_c']
    if 'vbe' in p:
        v=p['vbe'];d=p['vce'];Vj=c['junction_builtin_v']
        qbe=2*c['base_emitter_zero_bias_f']*v/(1+math.sqrt(1-v/Vj))
        qbc=2*c['base_collector_zero_bias_f']*(v-d)/(1+math.sqrt(1+(d-v)/Vj))
        charges=[q+qbe+qbc,-qbc,-q-qbe]
    else:
        v=p['vgs'];d=p['vds'];vt=K_OVER_Q*p['temperature_k'];th=p['vth']+p['body_gamma']*p['body_bias_v']/(math.sqrt(p['surface_phi_v']+p['body_bias_v'])+math.sqrt(p['surface_phi_v']))
        x=(v-th)/vt;u=vt*(math.log1p(math.exp(x)) if x<=0 else x+math.log1p(math.exp(-x)))
        a=1-d/(u+vt+d)
        # Exact quadrature of affine charge density using endpoint Simpson.
        total=(1+4*(1+a)/2+a)/6;moment=(4*.5*(1+a)/2+a)/6;drain=q*moment/total
        width=p['width_m'] if fid!='D03-F14' else p['fin_count']*(p['fin_thickness_m']+2*p['fin_height_m'])
        area=p['cox_f_m2']*width*p['length_m'];gs=area*c['gate_source_overlap_fraction']*v;gd=area*c['gate_drain_overlap_fraction']*(v-d);ds=area*c['drain_source_overlap_fraction']*d
        charges=[q+gs+gd,-drain-gd+ds,-q+drain-gs-ds]
    return np.array([r['control_current_a'],r['output_current_a'],r['return_current_a'],*charges],dtype=float)

def check(fid: '_EDAAny',p: '_EDAAny',result: '_EDAAny') -> 'dict[str, _EDAAny]':
    c=result['parasitic_parameters'];ref=state(fid,p,c);actual=np.array([*result['currents_a'],*result['terminal_charges_c']]);errors=[]
    def relative(a: '_EDAAny',b: '_EDAAny',floor: '_EDAAny') -> 'float':return float(np.max(abs(a-b)/np.maximum(np.maximum(abs(b),floor),1e-300)))
    errors.append(relative(actual[:3],ref[:3],max(abs(ref[:3]).max()*1e-9,1e-25)));errors.append(relative(actual[3:],ref[3:],max(abs(ref[3:]).max()*1e-9,1e-30)))
    J=np.array(result['conductance_matrix_s']);C=np.array(result['capacitance_matrix_f']);mat=np.vstack([J,C]);names=('vbe','vce') if 'vbe' in p else ('vgs','vds')
    for i,name in enumerate(names):
        h=2e-6*max(1.,abs(p[name]));lo,hi,_=MODELS[fid].parameters_schema[name];left=state(fid,dict(p,**{name:p[name]-h}),c) if p[name]-h>=lo else None;right=state(fid,dict(p,**{name:p[name]+h}),c) if p[name]+h<=hi else None
        candidates=[]
        if left is not None and right is not None:candidates.append((right-left)/(2*h))
        if left is not None:candidates.append((ref-left)/h)
        if right is not None:candidates.append((right-ref)/h)
        # Piecewise derivatives at a breakpoint may match either valid side;
        # use one consistent derivative vector per bias axis.
        er=[]
        for b in candidates:
            e1=relative(mat[:3,i],b[:3],max(np.max(abs(b[:3]))*1e-6,np.max(abs(ref[:3]))*1e-5,1e-24))
            e2=relative(mat[3:,i],b[3:],max(np.max(abs(b[3:]))*1e-6,np.max(abs(ref[3:]))*1e-5,1e-29));er.append(max(e1,e2))
        errors.append(min(er))
    def balance(z: '_EDAAny',axis: '_EDAAny') -> 'bool':return bool(np.all(abs(z.sum(axis=axis))<=1e-12*np.maximum(np.sum(abs(z),axis=axis),1e-30)))
    checks={'finite':bool(np.isfinite(actual).all() and np.isfinite(mat).all()),'charge_conservation':balance(actual[3:],0) and balance(C,0) and balance(C,1),'current_conservation':balance(actual[:3],0) and balance(J,0) and balance(J,1),'ac_identity':bool(np.allclose(result['y_imag_s'],2*math.pi*result['frequency_hz']*C,atol=1e-29,rtol=1e-12)),'independent_dc_charge':max(errors[:2])<=1e-7,'independent_jacobians':max(errors[2:])<=.05,'partition_range':0<=result['metrics']['drain_partition_fraction']<=.5+1e-12}
    grade=100*max(0.,1-max(errors))
    return {'grade':grade,'checks':checks,'passed':grade>=95 and all(checks.values()),'reference_state':ref.tolist(),'max_normalized_error':max(errors)}
