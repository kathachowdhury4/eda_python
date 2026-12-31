"""Source continuation, resistor noise and deterministic analysis execution."""
from typing import Any as _EDAAny
import math,copy
import numpy as np
from scipy.linalg import solve
from ..upgrade070.mna import Circuit,require,finite
from ..errors import NumericalError
KB=1.380649e-23

def dc_sweep(spec: '_EDAAny',source: '_EDAAny',start: '_EDAAny',stop: '_EDAAny',step: '_EDAAny',initial_node_voltages: '_EDAAny'=None) -> 'dict[str, _EDAAny]':
    require(all(finite(x) for x in (start,stop,step)) and step!=0 and (stop-start)/step>=0,'DC sweep bounds')
    count=int(math.floor((stop-start)/step+1e-10))+1;require(1<=count<=2000,'DC sweep budget')
    c=Circuit(spec);matches=[e for e,w in c.source if e['name']==source]
    require(len(matches)==1,'Independent source for DC sweep required')
    e=matches[0];old=e['value'];x=None;rows=[]
    for i in range(count):
        value=start+i*step;e['value']=value
        if x is None:x=c.initial(initial_node_voltages)
        x,q,data,h,F=c.newton(x,c.z())
        rows.append({'sweep_value':value,**c.display(x),'device_states':data,'max_absolute_residual':float(np.max(abs(F))),'newton_iterations':len(h)})
    e['value']=old
    return {'status':'PASS','source':source,'rows':rows,'scope':'Ordered DC bias continuation on a single independent source; initial bias must be inside device envelope'}

def resistor_noise(c: '_EDAAny',output_node: '_EDAAny',input_source: '_EDAAny',frequencies_hz: 'list[_EDAAny]',temperature_k: 'float'=300.,initial_node_voltages: '_EDAAny'=None) -> 'dict[str, _EDAAny]':
    require(output_node in c.idx and type(frequencies_hz) is list and 1<=len(frequencies_hz)<=10000 and all(finite(f) and f>0 for f in frequencies_hz) and finite(temperature_k) and 150<=temperature_k<=600,'Noise analysis contract')
    inputs=[w for e,w in c.source if e['name']==input_source];require(len(inputs)==1,'Named independent input source')
    x,_,dc=c.dc(initial_node_voltages);_,_,g,cap,_=c.nonlinear(x)
    sources=[]
    for e in c.elements:
        if e['kind']!='R':continue
        q=np.zeros(c.N)
        if e['a']!='0':q[c.idx[e['a']]]=1.
        if e['b']!='0':q[c.idx[e['b']]]=-1.
        sources.append((e['name'],q,4*KB*temperature_k/e['value']))
    require(sources,'Resistor noise source required')
    unit=np.zeros(c.N);unit[c.idx[output_node]]=1;rows=[]
    for f in frequencies_hz:
        A=c.G+g+2j*math.pi*f*(c.C+cap)
        try:adj=solve(A.T,unit,assume_a='gen')
        except Exception as ex:raise NumericalError('Noise adjoint solve failed') from ex
        gain=complex(adj@inputs[0]);terms={name:float(abs(adj@q)**2*density) for name,q,density in sources}
        total=sum(terms.values());require(math.isfinite(total) and total>=0 and math.isfinite(abs(gain)),'Nonfinite noise result')
        rows.append({'frequency_hz':f,'output_noise_psd_v2_hz':total,'output_noise_v_sqrt_hz':math.sqrt(total),'input_referred_noise_psd':total/abs(gain)**2 if abs(gain)>1e-30 else None,'input_gain_magnitude':abs(gain),'resistor_contributions_v2_hz':terms})
    return {'status':'PASS','dc':dc,'rows':rows,'scope':'Independent resistor Johnson noise only, linearized at DC; no transistor shot, flicker, correlated or foundry noise models'}

def run_analyses(parsed: '_EDAAny',initial: '_EDAAny'=None,temperature_k: 'float'=300.) -> 'dict[_EDAAny, _EDAAny]':
    c=Circuit(parsed['circuit']);results={}
    for a in parsed['analyses']:
        kind=a['kind'];p=a['parameters']
        if kind=='dc':r=c.dc(initial)[2]
        elif kind=='ac':r=c.ac(initial_node_voltages=initial,**p)
        elif kind=='transient':r=c.transient(initial_node_voltages=initial,**p)
        elif kind=='dc_sweep':r=dc_sweep(parsed['circuit'],initial_node_voltages=initial,**p)
        elif kind=='noise':r=resistor_noise(c,initial_node_voltages=initial,temperature_k=temperature_k,**p)
        else:raise ValueError('Unknown analysis')
        results[a['name']]=r
    return results
