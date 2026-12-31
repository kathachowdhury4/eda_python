"""Gate-level DFT and graph/timing analysis. Abstract gates, no technology claims."""
from typing import Any as _EDAAny
from collections import Counter
import math,hashlib
from .netlist import order,packed_evaluate,packed_inputs
from ..digital_project029 import timing
from ..errors import ValidationError

def stuck_at(net: '_EDAAny') -> 'dict[str, _EDAAny]':
    """Exhaustive single stuck-at-0/1 detection of input and gate-output sites."""
    seq=order(net);initial=packed_inputs(net);base=packed_evaluate(net,seq,seed=initial);faults=[]
    sites=net['inputs']+[g['id'] for g in seq]
    for site in sites:
        for value in (0,1):
            actual=packed_evaluate(net,seq,(site,value),seed=initial);changed=0
            for k in base:changed|=base[k]^actual[k]
            first=(changed&-changed).bit_length()-1 if changed else None
            pattern={n:(first>>(len(net['inputs'])-i-1))&1 for i,n in enumerate(net['inputs'])} if first is not None else None
            faults.append({'site':site,'stuck_at':value,'detected':bool(changed),'detecting_vectors':changed.bit_count(),'first_pattern':pattern})
    detected=sum(x['detected'] for x in faults)
    return {'faults':len(faults),'detected':detected,'undetected_or_redundant':len(faults)-detected,'coverage':detected/len(faults),'input_vectors':1<<len(net['inputs']),'fault_matrix':faults,'scope':'single stuck-at input and gate-output fault model; not transistor faults, scan insertion or production DFT'}

def graph_metrics(net: '_EDAAny') -> 'dict[str, _EDAAny]':
    seq=order(net);depth={k:0 for k in net['inputs']};fanout=Counter();parent={}
    for g in seq:
        top=max(g['args'],key=lambda k:depth[k]);depth[g['id']]=depth[top]+1;parent[g['id']]=top
        fanout.update(g['args'])
    endpoint=max(net['outputs'],key=lambda k:depth[k]);path=[endpoint]
    while path[-1] in parent:path.append(parent[path[-1]])
    return {'inputs':len(net['inputs']),'outputs':len(net['outputs']),'gates':len(seq),'gate_types':dict(Counter(g['op'] for g in seq)),'logic_depth':depth[endpoint],'critical_logic_path':list(reversed(path)),'max_fanout':max(fanout.values(),default=0),'depth_by_node':depth,'scope':'unweighted gate graph depth, not timing in seconds'}

def analyze(net: '_EDAAny',*,corners: '_EDAAny'=None,fault_coverage: 'bool'=True) -> 'dict[str, _EDAAny]':
    if type(fault_coverage) is not bool:raise ValidationError('Invalid fault coverage option')
    result={'structure':graph_metrics(net),'fault_coverage':stuck_at(net) if fault_coverage else {'status':'NOT_RUN'},'timing':{'status':'NOT_RUN','reason':'No explicit user timing corners supplied'}}
    if corners is not None:
        if len(net['inputs'])>12 or len(net['gates'])>256:raise ValidationError('Existing EDA timing kernel requires <=12 inputs and <=256 gates')
        result['timing']={'status':'COMPUTED','corners':timing(net,corners),'scope':'user-supplied early/late gate delays and constraints; no RC extraction, Liberty or clock-tree analysis'}
    return result

def compare_packed(net: '_EDAAny',observations: '_EDAAny') -> 'dict[str, _EDAAny]':
    """Compare bit-packed gate truth table with independently supplied rows."""
    seq=order(net);packed=packed_evaluate(net,seq);n=len(net['inputs']);seen=set();failed=0
    for inputs,outputs in observations:
        if set(inputs)!=set(net['inputs']) or set(outputs)!=set(net['outputs']):raise ValidationError('Invalid observation port map')
        index=0
        for key in net['inputs']:
            if inputs[key] not in (0,1):raise ValidationError('Nonbinary observation')
            index=(index<<1)|int(inputs[key])
        if index in seen:raise ValidationError('Duplicate observation')
        seen.add(index)
        failed+=int(any((packed[k]>>index)&1!=outputs[k] for k in packed))
    return {'checked':len(seen),'failed':failed,'exhaustive':len(seen)==1<<n}
