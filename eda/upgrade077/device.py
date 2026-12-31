"""18-family U077 reduced research models.
Original DC kernel + bias-dependent linear-channel Ward-Dutton-style charge
partition, explicit overlap capacitance and bipolar depletion capacitance.
Three-terminal charge and current exact conservation, AD Jacobians and AC Y.
Approximate channel shape, not published compact model/PDK or process fit.
"""
from typing import Any as _EDAAny
import math
import numpy as np
from ..compact_research import MODELS
from ..upgrade056.device import _evaluate,AD,sqrt,softplus
from ..spec import require

DEFAULT_PARASITICS={'gate_source_overlap_fraction':.04,'gate_drain_overlap_fraction':.03,'drain_source_overlap_fraction':.015,'base_emitter_zero_bias_f':2e-14,'base_collector_zero_bias_f':1e-14,'junction_builtin_v':1.2}
def parasitics(overrides: '_EDAAny'=None) -> 'dict[_EDAAny, _EDAAny]':
    p=dict(DEFAULT_PARASITICS)
    if overrides is not None:
        require(type(overrides) is dict and set(overrides)<=set(p),'Unknown research parasitic parameter');p.update(overrides)
    require(all(type(v) in (int,float) and math.isfinite(v) and v>=0 for v in p.values()),'Finite passive parasitics')
    require(all(p[k]<=1 for k in ('gate_source_overlap_fraction','gate_drain_overlap_fraction','drain_source_overlap_fraction')) and 1.0<=p['junction_builtin_v']<=3.0 and p['base_emitter_zero_bias_f']<=1e-9 and p['base_collector_zero_bias_f']<=1e-9,'Research parasitic envelope')
    return p
def evaluate(fid: '_EDAAny',parameters: '_EDAAny'=None,frequency_hz: 'float | int'=1e6,parasitic_parameters: '_EDAAny'=None) -> 'dict[str, _EDAAny]':
    require(fid in MODELS and type(frequency_hz) in (int,float) and math.isfinite(frequency_hz) and 0<=frequency_hz<=1e15,'Device/AC scope')
    p=MODELS[fid].params(parameters);cap=parasitics(parasitic_parameters);I,G,Q,g,v,vt=_evaluate(fid,p)
    require(I.v>=0 and Q.v>=0,'Forward compact operating envelope')
    if 'vbe' in p:
        Vj=cap['junction_builtin_v']
        # Integrated abrupt-junction depletion, forward BE below Vj;
        # signed reverse base/collector charge.
        require(g.v<Vj and v.v>=g.v,'Bipolar forward active depletion envelope')
        qbe=2*cap['base_emitter_zero_bias_f']*Vj*(1-sqrt(1-g/Vj))
        qbc=-2*cap['base_collector_zero_bias_f']*Vj*(sqrt(1+(v-g)/Vj)-1)
        charges=(Q+qbe+qbc,-qbc,-Q-qbe);fraction=0.
    else:
        # Positive channel slope ratio and linear normalized source-to-drain
        # charge sheet. Drain moment integral / total integral equals
        # (1+2*a)/(3*(1+a)); 1/2 uniform, 1/3 pinched.
        th=p['vth']+p['body_gamma']*(math.sqrt(p['surface_phi_v']+p['body_bias_v'])-math.sqrt(p['surface_phi_v']))
        u=vt*softplus((g-th)/vt);a=(u+vt)/(u+vt+v);fraction=(1+2*a)/(3*(1+a))
        width=p['width_m']
        if fid=='D03-F14':width=p['fin_count']*(2*p['fin_height_m']+p['fin_thickness_m'])
        C0=p['cox_f_m2']*width*p['length_m']
        qgs=C0*cap['gate_source_overlap_fraction']*g;qgd=C0*cap['gate_drain_overlap_fraction']*(g-v);qds=C0*cap['drain_source_overlap_fraction']*v
        charges=(Q+qgs+qgd,-fraction*Q-qgd+qds,-(1-fraction)*Q-qgs-qds);fraction=fraction.v
    currents=(G,I,-G-I);P=g*G+v*I
    def matrix(vals: '_EDAAny') -> '_EDAAny':
        J=np.array([x.d[:2] for x in vals]);return np.column_stack([J,-J.sum(axis=1)])
    conductance=matrix(currents);C=matrix(charges)
    require(np.isfinite(conductance).all() and np.isfinite(C).all() and all(math.isfinite(x.v) for x in charges),'Finite upgraded terminal state')
    return {'family_id':fid,'revision':'RCD-U077','qualification':'original reduced charge-partition and junction research model, not standardized release or process deck','frequency_hz':frequency_hz,'metrics':{'output_current_a':I.v,'control_current_a':G.v,'return_current_a':-G.v-I.v,'intrinsic_stored_charge_c':Q.v,'power_w':P.v,'drain_partition_fraction':fraction},'currents_a':[x.v for x in currents],'terminal_charges_c':[x.v for x in charges],'conductance_matrix_s':conductance.tolist(),'capacitance_matrix_f':C.tolist(),'terminal_current_temperature_derivative_a_k':[x.d[2] for x in currents],'terminal_charge_temperature_derivative_c_k':[x.d[2] for x in charges],'y_real_s':conductance.tolist(),'y_imag_s':(2*math.pi*frequency_hz*C).tolist(),'parasitic_parameters':cap}
