"""D05–D08, D16: bounded binary logic/netlist workflows. Not a Verilog parser or foundry synthesis."""
from typing import Any as _EDAAny
from itertools import product
from collections import deque, Counter
import math
import sympy as sp
from .spec import model, result, require, positive, nonnegative
GATES={"AND":lambda x:all(x),"OR":lambda x:any(x),"XOR":lambda x:sum(x)%2==1,"NOT":lambda x:not x[0],"BUF":lambda x:x[0],"NAND":lambda x:not all(x),"NOR":lambda x:not any(x)}
NET={"inputs":["a","b","c"],"gates":[{"id":"n1","op":"AND","args":["a","b"]},{"id":"y","op":"OR","args":["n1","c"]}],"outputs":["y"]}
def order(net: '_EDAAny') -> 'list[_EDAAny]':
    require(isinstance(net,dict) and set(net)=={"inputs","gates","outputs"},"Netlist requires inputs/gates/outputs")
    ins=net["inputs"];gates=net["gates"];outs=net["outputs"]
    require(1<=len(ins)<=12 and len(set(ins))==len(ins) and 0<len(outs)<=128 and len(gates)<=256,"Netlist size, input, or output limit")
    require(all(isinstance(s,str) and s.isidentifier() and len(s)<=64 for s in ins+outs),"Invalid net name")
    ids=set(ins);pending={}
    for g in gates:
        require(isinstance(g,dict) and set(g)=={"id","op","args"},"Gate requires id/op/args")
        k,op,a=g["id"],g["op"],g["args"]
        require(isinstance(k,str) and k.isidentifier() and len(k)<=64 and k not in ids and op in GATES,"Invalid or duplicate gate")
        require(isinstance(a,list) and ((len(a)==1) if op in ("NOT","BUF") else 2<=len(a)<=16),"Invalid gate arity")
        ids.add(k);pending[k]=g
    require(set(outs)<=ids and all(set(g["args"])<=ids for g in gates),"Unknown net")
    seen=set(ins); sequence=[]
    while pending:
        ready=[g for g in pending.values() if set(g["args"])<=seen];require(ready,"Combinational cycle")
        for g in ready: sequence.append(g);seen.add(g["id"]);del pending[g["id"]]
    return sequence
def eval_net(net: '_EDAAny',values: '_EDAAny',fault: '_EDAAny'=None,sequence: '_EDAAny'=None) -> 'dict[_EDAAny, _EDAAny]':
    require(set(values)==set(net["inputs"]) and all(v in (0,1) for v in values.values()),"Exact binary inputs required")
    d={k:int(v) for k,v in values.items()}
    if fault and fault[0] in d:d[fault[0]]=fault[1]
    for g in order(net) if sequence is None else sequence:
        d[g["id"]]=int(GATES[g["op"]]([d[a] for a in g["args"]]))
        if fault and fault[0]==g["id"]:d[g["id"]]=fault[1]
    return {k:d[k] for k in net["outputs"]}
def truth(net: '_EDAAny') -> 'list[_EDAAny]':
    seq=order(net); ins=net["inputs"];rows=[]
    for v in product((0,1),repeat=len(ins)):
        row=dict(zip(ins,v));rows.append({**row,**eval_net(net,row,sequence=seq)})
    return rows
def canonical(inputs: '_EDAAny',minterms: '_EDAAny',mode: '_EDAAny') -> '_EDAAny':
    require(1<=len(inputs)<=8 and len(set(inputs))==len(inputs) and all(isinstance(x,str) and x.isidentifier() for x in inputs),"Invalid variable names")
    require(len(set(minterms))==len(minterms) and all(type(x) is int and 0<=x<2**len(inputs) for x in minterms),"Invalid minterm")
    terms=[];k=len(inputs);m=set(minterms)
    if mode=="sop":
        for i in sorted(m):terms.append("("+" & ".join(s if i>>(k-j-1)&1 else "~"+s for j,s in enumerate(inputs))+")")
        return " | ".join(terms) or "0"
    for i in sorted(set(range(2**k))-m):terms.append("("+" | ".join("~"+s if i>>(k-j-1)&1 else s for j,s in enumerate(inputs))+")")
    return " & ".join(terms) or "1"
@model("D05-F02","Canonical SOP","Enumerated canonical minterms; 8 inputs max","binary",dict(inputs=["a","b"],minterms=[1,3]),dict(expression="(~a & b) | (a & b)"))
def sop(inputs: 'list[_EDAAny]',minterms: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':return result({"expression":canonical(inputs,minterms,"sop")})
@model("D05-F03","Canonical POS","Enumerated canonical maxterms; 8 inputs max","binary",dict(inputs=["a","b"],minterms=[1,3]),dict(expression="(a | b) & (~a | b)"))
def pos(inputs: 'list[_EDAAny]',minterms: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':return result({"expression":canonical(inputs,minterms,"pos")})
@model("D05-F05","Exact Boolean minimization","Small truth-table exact SOP via SymPy; no HDL parsing","binary",dict(inputs=["a","b"],minterms=[1,3]),dict(expression="b"))
def minimize(inputs: 'list[_EDAAny]',minterms: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    canonical(inputs,minterms,"sop");x=sp.symbols(" ".join(inputs),seq=True);expr=sp.SOPform(x,minterms)
    # Verify every truth vector independently against the minterm enumeration.
    verified=all(bool(expr.subs(dict(zip(x,v))))==(i in minterms) for i,v in enumerate(product((0,1),repeat=len(x))))
    require(verified,"Boolean equivalence failed")
    return result({"expression":str(expr),"equivalent":verified,"minterms":len(minterms)})
@model("D05-F11","Combinational DAG","Topological sort and binary gate evaluation for JSON netlists","binary",dict(net=NET,values={"a":1,"b":0,"c":1}),dict(first_output=1))
def dag(net: '_EDAAny',values: 'dict[str, _EDAAny]') -> 'dict[str, _EDAAny]':
    seq=order(net);out=eval_net(net,values,sequence=seq)
    return result({"first_output":out[net["outputs"][0]],"gates":len(seq)},outputs=out,order=[g["id"] for g in seq])
@model("D05-F12","Finite state machine","Deterministic explicit transition table, no HDL inference","states",dict(initial="idle",events=["start","tick","stop"],transitions={"idle":{"start":"busy"},"busy":{"tick":"busy","stop":"idle"}}),dict(final_state="idle"))
def fsm(initial: 'str',events: 'list[_EDAAny]',transitions: 'dict[str, _EDAAny]') -> 'dict[str, _EDAAny]':
    require(initial in transitions and len(events)<=10000,"Invalid initial state or events")
    state=initial;path=[state]
    for event in events:
        require(state in transitions and event in transitions[state],"Undefined transition")
        state=transitions[state][event];require(state in transitions,"Undefined state");path.append(state)
    return result({"final_state":state},states=path)
@model("D05-F15","Register-transfer state","Single clocked bounded-width accumulator, reset and enable","binary",dict(width=4,initial=0,inputs=[3,4,15],enables=[True,True,True],resets=[False,False,False]),dict(final=6))
def rtl(width: 'int',initial: 'int',inputs: 'list[_EDAAny]',enables: 'list[_EDAAny]',resets: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=width<=32 and len(inputs)==len(enables)==len(resets)<=10000,"RTL vector size mismatch");mask=(1<<width)-1
    require(0<=initial<=mask and all(type(x) is int and 0<=x<=mask for x in inputs),"Input width mismatch")
    require(all(type(x) is bool for x in enables+resets),"Boolean control expected")
    y=[initial]
    for a,e,r in zip(inputs,enables,resets):y.append(0 if r else (y[-1]+a)&mask if e else y[-1])
    return result({"final":y[-1]},{"cycle":list(range(len(y))),"register":y})

@model("D06-F02","M/M/1 queue","Stationary single-server exponential queue","requests/s",dict(arrival=4.,service=5.),dict(mean_system_time_s=1.,utilization=.8))
def mm1(arrival: 'float',service: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(arrival=arrival);positive(service=service);require(arrival<service,"Unstable queue")
    return result({"mean_system_time_s":1/(service-arrival),"utilization":arrival/service,"mean_queue_length":arrival**2/(service*(service-arrival))})
@model("D06-F04","Mesh NoC topology","Manhattan shortest path on unobstructed rectangular mesh","hops",dict(rows=4,cols=4,src=[0,0],dst=[3,2]),dict(hops=5))
def noc(rows: 'int',cols: 'int',src: 'list[_EDAAny]',dst: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=rows<=100 and 1<=cols<=100,"Mesh range")
    require(len(src)==len(dst)==2 and all(type(x) is int for x in src+dst) and all(0<=p[0]<rows and 0<=p[1]<cols for p in (src,dst)),"Invalid endpoints")
    a,b=src;path=[[a,b]]
    while a!=dst[0]:a+=1 if a<dst[0] else -1;path.append([a,b])
    while b!=dst[1]:b+=1 if b<dst[1] else -1;path.append([a,b])
    return result({"hops":len(path)-1},path=path)
@model("D06-F07","Round-robin arbitration","Finite request traces; pointer advances after grant","cycles",dict(requests=[[1,1,1],[1,1,1],[1,1,1],[1,0,1]],initial=0),dict(grants=[0,1,2,0]))
def rr(requests: 'list[_EDAAny]',initial: 'int') -> 'dict[str, _EDAAny]':
    require(0<len(requests)<=10000 and len(requests[0])>0,"Empty request trace");n=len(requests[0]);require(n<=128 and 0<=initial<n,"Requester limit")
    p=initial;grants=[]
    for req in requests:
        require(len(req)==n and all(v in (0,1) for v in req),"Invalid requests")
        chosen=next(((p+i)%n for i in range(n) if req[(p+i)%n]),-1);grants.append(chosen)
        if chosen>=0:p=(chosen+1)%n
    return result({"grants":grants,"granted_cycles":sum(g>=0 for g in grants)})
@model("D06-F14","Memory roofline","Bound on attainable operations/s","SI",dict(peak_ops=1e12,bandwidth=1e11,intensity=2.),dict(attainable_ops=2e11))
def roofline(peak_ops: 'float',bandwidth: 'float',intensity: 'float') -> 'dict[str, _EDAAny]':
    positive(peak_ops=peak_ops,bandwidth=bandwidth);nonnegative(intensity=intensity);return result({"attainable_ops":min(peak_ops,bandwidth*intensity)})
@model("D07-F01","Logic rewrite","Truth-table minimization of one combinational netlist output with exhaustive check; no cell library","binary",dict(net=NET),dict(equivalent=True,minterms=5))
def rewrite(net: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(net["outputs"])==1 and len(net["inputs"])<=8,"One output, 8 inputs max")
    rows=truth(net);m=[i for i,r in enumerate(rows) if r[net["outputs"][0]]];return minimize(net["inputs"],m)
@model("D08-F01","K-LUT covering","One bounded small combinational cone; truth-table bit mask, no vendor bitstream","binary",dict(net=NET,k=4),dict(mask=234))
def lut(net: '_EDAAny',k: 'int') -> 'dict[str, _EDAAny]':
    require(1<=len(net["inputs"])<=k<=8 and len(net["outputs"])==1,"Cone cannot fit single K-LUT")
    mask=sum(row[net["outputs"][0]]<<i for i,row in enumerate(truth(net)));return result({"mask":mask,"inputs":len(net["inputs"]),"luts":1})
@model("D16-F02","Cycle-based binary simulation","Combinational network evaluated independently at each input cycle","binary",dict(net=NET,vectors=[{"a":0,"b":0,"c":0},{"a":1,"b":1,"c":0}]),dict(final_first_output=1))
def cycle(net: '_EDAAny',vectors: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=len(vectors)<=10000,"Trace size");seq=order(net);outs=[eval_net(net,v,sequence=seq) for v in vectors]
    return result({"final_first_output":outs[-1][net["outputs"][0]]},outputs=outs)
@model("D16-F04","Functional coverage bins","Coverage of user-defined discrete bins, no formal completeness","dimensionless",dict(bins=["a","b","c"],observed=["a","b","b"]),dict(coverage=2/3))
def cover(bins: 'list[_EDAAny]',observed: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(len(bins)>0 and len(set(bins))==len(bins),"Bins must be unique");return result({"coverage":len(set(bins)&set(observed))/len(bins),"missing":sorted(set(bins)-set(observed))})
@model("D16-F10","Combinational equivalence","Exhaustive binary truth vectors for small matching I/O JSON networks","binary",dict(left=NET,right=NET),dict(equivalent=True,checked=8))
def equiv(left: '_EDAAny',right: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(left["inputs"]==right["inputs"] and left["outputs"]==right["outputs"],"Mismatched interface")
    a=truth(left);b=truth(right);counter=next((i for i,(x,y) in enumerate(zip(a,b)) if x!=y),None)
    return result({"equivalent":counter is None,"checked":len(a)},counterexample=None if counter is None else {"left":a[counter],"right":b[counter]})
@model("D16-F14","Stuck-at fault simulation","Exhaustive binary vectors for single-net stuck-at faults in small combinational graphs","binary",dict(net=NET,site="y",stuck=0),dict(detected_vectors=5))
def fault(net: '_EDAAny',site: 'str',stuck: 'int') -> 'dict[str, _EDAAny]':
    seq=order(net);require(stuck in (0,1) and site in set(net["inputs"]+[g["id"] for g in seq]),"Invalid fault")
    detect=0
    for v in product((0,1),repeat=len(net["inputs"])):
        d=dict(zip(net["inputs"],v));detect+=eval_net(net,d,sequence=seq)!=eval_net(net,d,(site,stuck),seq)
    return result({"detected_vectors":detect,"total_vectors":2**len(net["inputs"])})
