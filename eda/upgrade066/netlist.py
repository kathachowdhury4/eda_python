"""Extended, deterministic structural validation and packed binary evaluation.
Existing EDA D05 order/eval remains the cross-check for <=12 inputs/256 gates.
"""
from typing import Any as _EDAAny
from ..errors import ValidationError
from ..digital import GATES,order as eda_order
MAX_INPUT_BITS=16
MAX_GATES=512
MAX_OUTPUT_BITS=128

def require(ok: '_EDAAny',msg: '_EDAAny') -> None:
    if not ok:raise ValidationError(msg)

def order(net: 'dict[_EDAAny, _EDAAny]') -> 'list[_EDAAny]':
    require(type(net) is dict and set(net)=={'inputs','gates','outputs'},'Invalid netlist schema')
    ins,gates,outs=net['inputs'],net['gates'],net['outputs']
    require(type(ins) is list and type(gates) is list and type(outs) is list,'Invalid netlist collections')
    require(1<=len(ins)<=MAX_INPUT_BITS and 0<len(outs)<=MAX_OUTPUT_BITS and len(gates)<=MAX_GATES,'Gate network resource bounds')
    valid=lambda x:type(x) is str and x.isidentifier() and len(x)<=64
    require(all(valid(x) for x in ins+outs) and len(set(ins))==len(ins) and len(set(outs))==len(outs),'Invalid port identity')
    ids=set(ins);pending={}
    for g in gates:
        require(type(g) is dict and set(g)=={'id','op','args'},'Invalid gate schema')
        k,op,args=g['id'],g['op'],g['args']
        require(valid(k) and k not in ids and type(op) is str and op in GATES and type(args) is list,'Invalid gate identity')
        require((len(args)==1 if op in ('NOT','BUF') else 2<=len(args)<=16) and all(valid(x) for x in args),'Invalid gate arguments')
        ids.add(k);pending[k]=g
    require(set(outs)<=ids and all(set(g['args'])<=ids for g in gates),'Unknown wire')
    seen=set(ins);seq=[]
    while pending:
        ready=[g for g in pending.values() if set(g['args'])<=seen]
        require(ready,'Combinational cycle')
        for g in ready:seq.append(g);seen.add(g['id']);del pending[g['id']]
    if len(ins)<=12 and len(gates)<=256:
        require([g['id'] for g in eda_order(net)]==[g['id'] for g in seq],'EDA topological ordering disagreement')
    return seq

def packed_inputs(net: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    n=len(net['inputs']);nv=1<<n;mask=(1<<nv)-1;values={}
    for i,p in enumerate(net['inputs']):
        block=1<<(n-i-1);span=2*block;pattern=((1<<block)-1)<<block
        while span<nv:pattern|=pattern<<span;span*=2
        values[p]=pattern
    return values,mask

def packed_evaluate(net: '_EDAAny',seq: '_EDAAny'=None,fault: '_EDAAny'=None,seed: '_EDAAny'=None) -> 'dict[_EDAAny, _EDAAny]':
    seq=order(net) if seq is None else seq
    if seed is None:values,mask=packed_inputs(net)
    else:original,mask=seed;values=original.copy()
    if fault and fault[0] in values:values[fault[0]]=mask if fault[1] else 0
    for g in seq:
        op=g['op'];args=[values[x] for x in g['args']];v=args[0]
        if op in ('AND','NAND'):
            for x in args[1:]:v&=x
        elif op in ('OR','NOR'):
            for x in args[1:]:v|=x
        elif op=='XOR':
            for x in args[1:]:v^=x
        elif op not in ('BUF','NOT'):raise ValidationError('Invalid gate')
        if op in ('NAND','NOR','NOT'):v^=mask
        if fault and fault[0]==g['id']:v=mask if fault[1] else 0
        values[g['id']]=v
    return {k:values[k] for k in net['outputs']}

def scalar_evaluate(net: '_EDAAny',values: '_EDAAny',seq: '_EDAAny'=None) -> 'dict[_EDAAny, _EDAAny]':
    seq=order(net) if seq is None else seq
    require(set(values)==set(net['inputs']) and all(v in (0,1) for v in values.values()),'Exact binary inputs')
    d=dict(values)
    for g in seq:d[g['id']]=int(GATES[g['op']]([d[x] for x in g['args']]))
    return {k:d[k] for k in net['outputs']}
