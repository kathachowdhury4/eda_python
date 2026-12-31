"""Small exact gate-level formal/ATPG and timing kernels. Not HDL parser."""
from typing import Any as _EDAAny
import itertools
import numpy as np
from ..spec import require
def gates(inputs: '_EDAAny',netlist: '_EDAAny',outputs: '_EDAAny',vector: '_EDAAny',fault: '_EDAAny'=None) -> 'tuple[_EDAAny, ...]':
    require(len(inputs)==len(vector) and len(set(inputs))==len(inputs) and len(netlist)<=10000,"Netlist bounds")
    vals=dict(zip(inputs,vector));require(all(v in (0,1) for v in vals.values()),"Binary inputs")
    if fault and fault[0] in vals:vals[fault[0]]=fault[1]
    for name,op,args in netlist:
        require(name not in vals and all(x in vals for x in args),"Topological netlist")
        v=[vals[x] for x in args]
        if op=='NOT':require(len(v)==1,"Inverter arity");x=1-v[0]
        elif op=='BUF':require(len(v)==1,"Buffer arity");x=v[0]
        else:
            require(len(v)>=2 and op in ('AND','OR','XOR','NAND','NOR','XNOR'),"Gate operator/arity")
            x=int(all(v)) if op in ('AND','NAND') else int(any(v)) if op in ('OR','NOR') else sum(v)%2
            if op in ('NAND','NOR','XNOR'):x=1-x
        vals[name]=fault[1] if fault and fault[0]==name else x
    require(all(o in vals for o in outputs),"Output pins")
    return tuple(vals[o] for o in outputs)
def atpg(inputs: '_EDAAny',netlist: '_EDAAny',outputs: '_EDAAny',exclude: '_EDAAny'=None) -> 'dict[_EDAAny, _EDAAny]':
    require(1<=len(inputs)<=14 and 1<=len(netlist)<=500,"Exhaustive ATPG budget")
    names=inputs+[x[0] for x in netlist];excluded=set(tuple(x) for x in (exclude or []));faults=[(n,v) for n in names for v in (0,1) if (n,v) not in excluded];remain=set(faults);patterns=[]
    for vec in itertools.product((0,1),repeat=len(inputs)):
        gold=gates(inputs,netlist,outputs,vec);caught=[f for f in sorted(remain) if gates(inputs,netlist,outputs,vec,f)!=gold]
        if caught:patterns.append(dict(input=list(vec),detected=[list(f) for f in caught]));remain.difference_update(caught)
        if not remain:break
    return dict(patterns=patterns,faults=len(faults),detected=len(faults)-len(remain),undetected=[list(f) for f in sorted(remain)],coverage=(len(faults)-len(remain))/max(1,len(faults)),excluded=len(excluded))
def equivalence(inputs: '_EDAAny',first: '_EDAAny',second: '_EDAAny',outputs: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(1<=len(inputs)<=16,"Exact truth table budget")
    for vec in itertools.product((0,1),repeat=len(inputs)):
        a=gates(inputs,first,outputs,vec);b=gates(inputs,second,outputs,vec)
        if a!=b:return dict(equivalent=False,witness=list(vec),first=list(a),second=list(b))
    return dict(equivalent=True,vectors=2**len(inputs))
def transition_check(next_a: '_EDAAny',out_a: '_EDAAny',next_b: '_EDAAny',out_b: '_EDAAny',initial_a: '_EDAAny',initial_b: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Exact product-state reachability for explicitly enumerated deterministic FSMs."""
    A=np.asarray(next_a);B=np.asarray(next_b);oa=np.asarray(out_a);ob=np.asarray(out_b)
    require(A.ndim==2 and B.ndim==2 and A.dtype.kind in 'iu' and B.dtype.kind in 'iu' and A.shape[1]==B.shape[1] and A.size*B.size<=10000000 and A.min()>=0 and B.min()>=0 and A.max()<len(A) and B.max()<len(B),"FSM transition tables")
    require(oa.shape==A.shape and ob.shape==B.shape and 0<=initial_a<len(A) and 0<=initial_b<len(B),"FSM outputs")
    initial=(initial_a,initial_b);seen={initial:None};q=[initial]
    for a,b in q:
        for i in range(A.shape[1]):
            if oa[a,i]!=ob[b,i]:
                path=[i];p=(a,b)
                while seen[p] is not None:p,j=seen[p];path.append(j)
                return dict(equivalent=False,witness=path[::-1])
            p=(int(A[a,i]),int(B[b,i]))
            if p not in seen:seen[p]=((a,b),i);q.append(p)
    return dict(equivalent=True,reachable_pairs=len(seen))
def four_state(op: '_EDAAny',inputs: '_EDAAny') -> '_EDAAny':
    require(len(inputs)>0 and all(x in '01XZ' and len(x)==1 for x in inputs),"Four state logic")
    v=[x if x in '01' else 'X' for x in inputs]
    if op=='NOT':require(len(v)==1,"NOT arity");return {'0':'1','1':'0','X':'X'}[v[0]]
    if op=='AND':return '0' if '0' in v else 'X' if 'X' in v else '1'
    if op=='OR':return '1' if '1' in v else 'X' if 'X' in v else '0'
    if op=='XOR':return 'X' if 'X' in v else str(sum(int(x) for x in v)%2)
    raise ValueError("Unsupported four-state gate")
def pulse_checks(edges: '_EDAAny',min_high: '_EDAAny',min_low: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(len(edges)>=2 and min_high>=0 and min_low>=0,"Pulse conditions")
    result=[]
    for i,((t,s),(u,v)) in enumerate(zip(edges,edges[1:])):
        require(u>t and s in (0,1) and v==1-s,"Alternating edge list")
        margin=u-t-(min_high if s else min_low);result.append([i,margin])
    return dict(margins=result,violations=[i for i,v in result if v<0])
def cppr(launch: '_EDAAny',capture: '_EDAAny',early: '_EDAAny',late: '_EDAAny',setup: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Common-prefix clock pessimism correction on explicit arc IDs."""
    require(len(launch)>0 and len(capture)>0 and len(set(launch))==len(launch) and len(set(capture))==len(capture),"Clock arc paths")
    ids=set(launch)|set(capture);require(ids<=set(early) and ids<=set(late) and all(0<=early[x]<=late[x] for x in ids),"Clock arc bounds")
    common=[]
    for x,y in zip(launch,capture):
        if x!=y:break
        common.append(x)
    correction=sum(late[x]-early[x] for x in common);return dict(raw_setup=setup,correction=correction,corrected_setup=setup+correction,common=common)
