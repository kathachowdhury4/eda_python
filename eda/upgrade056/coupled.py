"""Charge-based implicit electrothermal circuit integration for reduced devices."""
from typing import Any as _EDAAny
import math
import numpy as np
from ..compact_research import MODELS
from ..spec import require
from ..errors import NumericalError
from .device import evaluate

def run(fid: '_EDAAny',parameters: '_EDAAny',supply_v: '_EDAAny',load_ohm: '_EDAAny',capacitance_f: '_EDAAny',thermal_resistance_k_w: '_EDAAny',thermal_capacitance_j_k: '_EDAAny',ambient_k: '_EDAAny',dt_s: '_EDAAny',controls: '_EDAAny',initial_node_v: '_EDAAny',initial_temperature_k: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(fid in MODELS and all(type(x) in (int,float) and math.isfinite(x) for x in (supply_v,load_ohm,capacitance_f,thermal_resistance_k_w,thermal_capacitance_j_k,ambient_k,dt_s,initial_node_v,initial_temperature_k)),'Finite circuit inputs')
    require(supply_v>0 and load_ohm>0 and capacitance_f>0 and thermal_resistance_k_w>0 and thermal_capacitance_j_k>0 and dt_s>0 and 250<=ambient_k<=400 and isinstance(controls,list) and 1<=len(controls)<=1000,'Positive circuit/budget')
    model=MODELS[fid];p=model.params(parameters);gate='vbe' if 'vbe' in p else 'vgs';node='vce' if 'vbe' in p else 'vds';vlo,vhi,_=model.parameters_schema[node];tlo,thi,_=model.parameters_schema['temperature_k']
    require(vlo<=initial_node_v<=vhi and tlo<=initial_temperature_k<=thi and vlo<supply_v<=vhi,'Supply and initial state within device envelope')
    prev=np.array([initial_node_v,initial_temperature_k],float)
    def dev(x: '_EDAAny',g: '_EDAAny') -> '_EDAAny':return evaluate(fid,dict(p,**{gate:g,node:float(x[0]),'temperature_k':float(x[1])}),0.)
    initial=dev(prev,p[gate]);prevq=capacitance_f*prev[0]+initial['terminal_charges_c'][1]
    rows=[];total_src=0.;total_res=0.;total_device=0.;total_heat=0.
    for step,g in enumerate(controls,1):
        require(type(g) in (int,float) and math.isfinite(g),'Finite control waveform');lower=max(vlo,g) if gate=='vbe' else vlo
        require(lower<=prev[0]<=vhi,'Previous state outside new control bias envelope')
        def residual(x: '_EDAAny') -> 'tuple[_EDAAny, ...]':
            out=dev(x,g);m=out['metrics'];q=capacitance_f*x[0]+out['terminal_charges_c'][1];I=m['output_current_a'];P=m['power_w'];load=(supply_v-x[0])/load_ohm
            F=np.array([(q-prevq)/dt_s+I-load,thermal_capacitance_j_k*(x[1]-prev[1])/dt_s+(x[1]-ambient_k)/thermal_resistance_k_w-P])
            cq=out['charge_jacobian'][1];ji=out['current_jacobian'][1];jp=out['power_gradient']
            J=np.array([[(capacitance_f+cq[1])/dt_s+ji[1]+1/load_ohm,cq[2]/dt_s+ji[2]],[-jp[1],thermal_capacitance_j_k/dt_s+1/thermal_resistance_k_w-jp[2]]])
            S=np.array([max(abs(I),abs(load),abs(q-prevq)/dt_s,1e-15),max(abs(P),abs((x[1]-ambient_k)/thermal_resistance_k_w),abs(thermal_capacitance_j_k*(x[1]-prev[1])/dt_s),1e-15)])
            return F,J,S,out,q
        x=prev.copy();history=[]
        for iteration in range(1,81):
            F,J,S,o,q=residual(x);norm=float(np.max(abs(F)/S));history.append(norm)
            if np.all(abs(F)<=1e-12+1e-8*S):break
            try:delta=np.linalg.solve(J,-F)
            except np.linalg.LinAlgError as e:raise NumericalError('Singular electrothermal Jacobian') from e
            damping=1.;accepted=False
            for _ in range(28):
                y=x+damping*delta
                if lower<=y[0]<=vhi and tlo<=y[1]<=thi:
                    FF,_,_,_,_=residual(y)
                    if np.max(abs(FF)/S)<norm:x=y;accepted=True;break
                damping*=.5
            if not accepted:raise NumericalError('Electrothermal Newton step rejected')
        else:raise NumericalError('Electrothermal convergence limit')
        F,J,S,o,q=residual(x);m=o['metrics'];load=(supply_v-x[0])/load_ohm;source=supply_v*load+g*m['control_current_a'];resistor=(supply_v-x[0])*load;device=m['power_w'];heat=(x[1]-ambient_k)/thermal_resistance_k_w;capacitor_power=x[0]*(q-prevq)/dt_s
        total_src+=dt_s*source;total_res+=dt_s*resistor;total_device+=dt_s*device;total_heat+=dt_s*heat
        rows.append(dict(step=step,time_s=step*dt_s,control_v=g,output_v=float(x[0]),temperature_k=float(x[1]),device_current_a=m['output_current_a'],device_power_w=device,thermal_loss_w=heat,node_charge_c=float(q),electrical_kcl_residual_a=float(F[0]),thermal_balance_residual_w=float(F[1]),electrical_energy_balance_w=float(source-resistor-device-capacitor_power),newton_iterations=iteration,residual_history=history,jacobian_determinant=float(np.linalg.det(J)),conductance_matrix_s=o['conductance_matrix_s'],capacitance_matrix_f=o['capacitance_matrix_f']))
        prev=x;prevq=q
    return dict(family_id=fid,qualification='bounded reduced research electrothermal model; not exact compact release or process qualification',steps=rows,energy=dict(supply_j=total_src,resistor_j=total_res,device_j=total_device,ambient_j=total_heat,thermal_storage_change_j=thermal_capacitance_j_k*(prev[1]-initial_temperature_k),thermal_conservation_error_j=total_device-total_heat-thermal_capacitance_j_k*(prev[1]-initial_temperature_k)))
