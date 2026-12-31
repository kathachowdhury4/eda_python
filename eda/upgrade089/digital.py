"""Small, exhaustive digital signoff kernels with bounded search."""
from typing import Any as _EDAAny
import itertools,re
from ..spec import require
from ..upgrade086.digital import gates

def parameters(package: '_EDAAny',overrides: '_EDAAny',generate_count: 'int') -> 'dict[_EDAAny, _EDAAny]':
    from .ams import expression
    require(len(package)<=1000 and set(overrides)<=set(package) and type(generate_count) is int and 0<=generate_count<=10000,"Explicit parameter package")
    vals={}
    for k,v in package.items():
        require(re.fullmatch(r'[A-Za-z_]\w*',k) is not None,"Parameter name")
        vals[k]=float(overrides[k]) if k in overrides else expression(str(v),vals)
    return dict(parameters=vals,instances=[f'g[{i}]' for i in range(generate_count)])
def memory_soundness(depth: 'int',width: 'int',operations: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(type(depth) is int and 1<=depth<=1024 and type(width) is int and 1<=width<=32,"Memory bounds")
    mem={};abstract={};reads=[]
    for op in operations:
        addr=op['address'];require(type(addr) is int and 0<=addr<depth,"Address")
        if op['kind']=='write':
            v=op['value'];require(type(v) is int and 0<=v<2**width,"Value");mem[addr]=v;abstract[addr]=(v,v)
        elif op['kind']=='forget':abstract.pop(addr,None)
        elif op['kind']=='read':
            concrete=mem.get(addr);lo,hi=abstract.get(addr,(0,2**width-1));reads.append(dict(address=addr,range=[lo,hi],concrete=concrete,sound=concrete is None or lo<=concrete<=hi))
        else:raise ValueError("Unknown memory operation")
    return dict(reads=reads,sound=all(x['sound'] for x in reads))
def at_speed(inputs: '_EDAAny',netlist: '_EDAAny',outputs: '_EDAAny',target: '_EDAAny',direction: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(1<=len(inputs)<=8 and direction in ('rise','fall'),"ATPG budget")
    vectors=list(itertools.product([0,1],repeat=len(inputs)));witness=[]
    # Evaluate the target as an additional observable, then force it to its
    # launch value at capture to emulate a single slow transition.
    for first in vectors:
        a=gates(inputs,netlist,[target],first)[0]
        for second in vectors:
            if first==second:continue
            v=dict(zip(inputs,second));b=gates(inputs,netlist,[target],second)[0]
            if (a,b)!=((0,1) if direction=='rise' else (1,0)):continue
            good=gates(inputs,netlist,outputs,second);bad=gates(inputs,netlist,outputs,second,fault=(target,a))
            if good!=bad:return dict(detected=True,launch=dict(zip(inputs,first)),capture=v,good=good,faulty=bad)
    return dict(detected=False)
def path_delay(inputs: '_EDAAny',netlist: '_EDAAny',path: '_EDAAny',delays: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(len(path)>=2 and len(path)==len(set(path)) and len(inputs)<=12,"Path budget")
    names={g[0]:g for g in netlist};values=[]
    for a,b in zip(path,path[1:]):
        require(b in names and a in names[b][2] and b in delays and delays[b]>=0,"Path connectivity");values.append(delays[b])
    for bits in itertools.product([0,1],repeat=len(inputs)):
        v=dict(zip(inputs,bits));require(path[0] in v,"Primary input path start")
        other=v.copy();other[path[0]]=1-v[path[0]]
        a=gates(inputs,netlist,path,[v[n] for n in inputs]);b=gates(inputs,netlist,path,[other[n] for n in inputs])
        if all(x!=y for x,y in zip(a,b)):return dict(sensitized=True,launch=v,capture=other,delay=sum(values))
    return dict(sensitized=False)
def boundary_scan(cells: '_EDAAny',connections: '_EDAAny',shift: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(len(cells)==len(set(cells)) and len(cells)==len(shift) and all(x in (0,1) for x in shift),"Boundary scan data")
    require(connections==[[a,b] for a,b in zip(cells,cells[1:])],"Disconnected or branched scan chain")
    return dict(chain=cells,shift_out=list(reversed(shift)),bsdl_fragment='BOUNDARY_LENGTH = '+str(len(cells)))
def tester_vectors(inputs: '_EDAAny',outputs: '_EDAAny',patterns: '_EDAAny') -> '_EDAAny':
    require(len(set(inputs+outputs))==len(inputs)+len(outputs),"Pin names")
    rows=[]
    for p in patterns:
        require(set(p)==set(inputs+outputs) and all(v in '01X' and len(v)==1 for v in p.values()),"Tester vector")
        rows.append(''.join(p[k] for k in inputs+outputs))
    return 'pins,'+','.join(inputs+outputs)+'\n'+'\n'.join('vector,'+','.join(r) for r in rows)+'\n'
