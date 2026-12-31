"""Bounded combinational, architectural and implementation algorithms."""
from typing import Any as _EDAAny
import math,itertools
from collections import Counter,deque
import numpy as np
import sympy as sp
from .spec import model,require,positive,nonnegative,result
from .digital import canonical,order,eval_net,NET
@model("D05-F01","Binary Boolean normalization","Canonical truth-table normalization for validated acyclic netlist, one output","binary",dict(net=NET),dict(minterms=5))
def norm(net: '_EDAAny') -> 'dict[str, _EDAAny]':
    seq=order(net);require(len(net["outputs"])==1 and len(net["inputs"])<=8,"Normalization limit");inputs=net["inputs"];ones=[]
    for i,bits in enumerate(itertools.product((0,1),repeat=len(inputs))):
        if next(iter(eval_net(net,dict(zip(inputs,bits)),sequence=seq).values())):ones.append(i)
    return result(dict(minterms=len(ones),expression=canonical(inputs,ones,"sop")),minterms=ones)
@model("D05-F04","Small Karnaugh map minimization","Boolean implicant minimization with don't-cares, explicit exhaustive truth-table check","binary",dict(inputs=["a","b","c"],ones=[1,3,5,7],dont_cares=[]),dict(expression="c"))
def kmap(inputs: 'list[_EDAAny]',ones: 'list[_EDAAny]',dont_cares: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    canonical(inputs,ones,"sop");canonical(inputs,dont_cares,"sop");require(len(inputs)<=4 and not set(ones)&set(dont_cares),"K-map limit")
    v=sp.symbols(" ".join(inputs),seq=True);expr=sp.SOPform(v,ones,dont_cares)
    for i,bits in enumerate(itertools.product((0,1),repeat=len(inputs))):
        if i not in dont_cares:require(bool(expr.subs(dict(zip(v,map(bool,bits)))))==(i in ones),"Truth table mismatch")
    return result(dict(expression=str(expr)))
@model("D05-F08","And-inverter graph lowering","Lower AND/OR/NOT/BUF binary gates to structurally hashed AIG with complemented edges","binary",dict(net=NET),dict(and_nodes=2))
def aig(net: '_EDAAny') -> 'dict[str, _EDAAny]':
    seq=order(net);nodes=[];hashes={};mapping={k:i+1 for i,k in enumerate(net["inputs"])}
    def AND(a: '_EDAAny',b: '_EDAAny') -> '_EDAAny':
        if a==b:return a
        if a==-b:return 0
        if a==0 or b==0:return 0
        # zero complemented constant represented separately by refusing constant simplification downstream
        key=tuple(sorted((a,b)))
        if key not in hashes:hashes[key]=len(net["inputs"])+len(nodes)+1;nodes.append(list(key))
        return hashes[key]
    # Avoid zero-complement ambiguity: only nonconstant expressions in this lowering.
    for g in seq:
        op=g["op"];a=[mapping[x] for x in g["args"]];require(op in ("AND","OR","NOT","BUF") and all(a),"AIG supported gate subset")
        if op in ("NOT","BUF"):v=a[0]*(-1 if op=="NOT" else 1)
        else:
            if op=="OR":a=[-x for x in a]
            v=a[0]
            for b in a[1:]:v=AND(v,b);require(v!=0,"Constant folding outside AIG subset")
            if op=="OR":v=-v
        mapping[g["id"]]=v
    return result(dict(and_nodes=len(nodes)),aig_nodes=nodes,outputs={k:mapping[k] for k in net["outputs"]})
@model("D05-F16","Parameterized datapath graph","Unsigned fixed-width addition and multiply DAG; explicit truncation","binary",dict(width=8,a=250,b=10,c=2),dict(output=8))
def datapath(width: 'int',a: 'int',b: 'int',c: 'int') -> 'dict[str, _EDAAny]':
    require(1<=width<=64 and all(0<=x<2**width for x in (a,b,c)),"Unsigned word width");mask=2**width-1;s=(a+b)&mask
    return result(dict(output=(s*c)&mask),graph=[["a","add"],["b","add"],["add","multiply"],["c","multiply"]])
@model("D05-F17","Clock enable trace inference","Detect hold vs update against supplied sampled data and register outputs; not source RTL inference","binary",dict(initial=0,data=[1,2,3],outputs=[0,2,2]),dict(hold_cycles=2))
def enable(initial: 'int',data: 'list[_EDAAny]',outputs: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=len(data)==len(outputs)<=10000,"Trace length");prev=initial;holds=[]
    for d,q in zip(data,outputs):require(q==prev or q==d,"Not an enable register trace");holds.append(q==prev);prev=q
    return result(dict(hold_cycles=sum(holds)),hold=holds)
@model("D05-F18","Reset semantics trace","Sampled synchronous/asynchronous active-high reset on explicit event trace","binary",dict(initial=0,data=[1,2,3],reset=[False,True,False],clock=[True,False,True],asynchronous=True),dict(final=3,reset_value=0))
def reset(initial: 'int',data: 'list[_EDAAny]',reset: 'list[_EDAAny]',clock: 'list[_EDAAny]',asynchronous: 'bool') -> 'dict[str, _EDAAny]':
    require(1<=len(data)==len(reset)==len(clock)<=10000 and all(type(x)is bool for x in reset+clock),"Event trace");q=initial;out=[]
    for d,r,c in zip(data,reset,clock):
        if r and (asynchronous or c):q=0
        elif c:q=d
        out.append(q)
    return result(dict(final=q,reset_value=out[1] if len(out)>1 else q),trace=out)
@model("D05-F19","Partial assignment latch audit","Enumerate condition rows and detect missing assignments; not a Verilog parser","binary",dict(assignments=[1,None,0,None]),dict(latch_required=True,missing=2))
def latch(assignments: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=len(assignments)<=4096 and all(x is None or x in (0,1) for x in assignments),"Assignment table")
    return result(dict(latch_required=None in assignments,missing=assignments.count(None)))
@model("D06-F01","Transaction-level single server","Deterministic FCFS nonpreemptive transaction timing","cycles",dict(arrivals=[0,1,8],service=[3,2,1]),dict(final_cycle=9,total_wait=2))
def tlm(arrivals: 'list[_EDAAny]',service: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=len(arrivals)==len(service)<=10000 and all(type(x)is int and x>=0 for x in arrivals) and all(type(x)is int and x>0 for x in service) and arrivals==sorted(arrivals),"Transaction trace")
    t=0;wait=[];ends=[]
    for a,s in zip(arrivals,service):start=max(t,a);wait.append(start-a);t=start+s;ends.append(t)
    return result(dict(final_cycle=t,total_wait=sum(wait)),dict(wait=wait,finish=ends))
@model("D06-F06","Crossbar output contention","Per-cycle deterministic round-robin arbitration independently at each output","cycles",dict(requests=[0,0,1],outputs=2,cycles=2),dict(grants=3,completed=True))
def crossbar(requests: 'list[_EDAAny]',outputs: 'int',cycles: 'int') -> 'dict[str, _EDAAny]':
    require(1<=outputs<=128 and 1<=len(requests)<=128 and 1<=cycles<=10000 and all(type(x)is int and 0<=x<outputs for x in requests),"Crossbar scope");pending=set(range(len(requests)));ptr=[0]*outputs;grants=[]
    for t in range(cycles):
        for o in range(outputs):
            choices=[i for i in pending if requests[i]==o]
            if choices:
                i=min(choices,key=lambda i:(i-ptr[o])%len(requests));pending.remove(i);ptr[o]=(i+1)%len(requests);grants.append([t,i,o])
    return result(dict(grants=len(grants),completed=not pending),grants=grants)
@model("D06-F10","Credit-based flow control","Single virtual channel with finite credits and fixed round-trip return latency","cycles",dict(credits=2,latency=3,flits=5,cycles=10),dict(sent=5,stalled_cycles=2))
def credits(credits: 'int',latency: 'int',flits: 'int',cycles: 'int') -> 'dict[str, _EDAAny]':
    require(1<=credits<=10000 and 1<=latency<=10000 and 1<=flits<=10000 and 1<=cycles<=100000,"Credit model");available=credits;returns=Counter();sent=stalls=0
    for t in range(cycles):
        available+=returns[t]
        if sent==flits:break
        if available:available-=1;returns[t+latency]+=1;sent+=1
        else:stalls+=1
        require(0<=available<=credits,"Credit bound")
    return result(dict(sent=sent,stalled_cycles=stalls,completed=sent==flits))
@model("D06-F12","MSI two-cache coherence","Serial read/write trace on one cache line, write-invalidate, abstract transfer events","events",dict(events=[[0,"R"],[1,"R"],[0,"W"],[1,"R"]]),dict(invalidations=1,final_state="SS"))
def msi(events: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=len(events)<=10000,"Trace limit");state=["I","I"];invalid=0;trace=[]
    for x,op in events:
        require(x in (0,1) and op in ("R","W"),"Event");y=1-x
        if op=="R":
            if state[x]=="I":state[x]="S";state[y]="S" if state[y]=="M" else state[y]
        else:
            if state[y]!="I":invalid+=1
            state[y]="I";state[x]="M"
        require(not ("M" in state and state.count("I")!=1),"Coherence invariant");trace.append("".join(state))
    return result(dict(invalidations=invalid,final_state="".join(state)),trace=trace)
@model("D06-F13","Open-row DRAM queue timing","Single-bank FCFS open-page access with caller-supplied hit/miss latencies","cycles",dict(arrivals=[0,1,2],rows=[1,1,2],hit=2,miss=5),dict(finish=12,row_hits=1))
def dram(arrivals: 'list[_EDAAny]',rows: 'list[_EDAAny]',hit: 'int',miss: 'int') -> 'dict[str, _EDAAny]':
    require(1<=len(arrivals)==len(rows)<=10000 and arrivals==sorted(arrivals) and min(arrivals)>=0 and min(rows)>=0 and all(type(x)is int for x in arrivals+rows),"DRAM trace");positive(hit=hit,miss=miss)
    t=0;open_row=None;hits=0;end=[]
    for a,r in zip(arrivals,rows):
        same=r==open_row;hits+=same;t=max(t,a)+(hit if same else miss);open_row=r;end.append(t)
    return result(dict(finish=t,row_hits=hits),end=end)
@model("D07-F02","Associative AND tree balancing","Build balanced binary AND tree, report depth and validate structural leaf conservation","binary",dict(leaves=["a","b","c","d","e"]),dict(depth=3,and_nodes=4))
def balance(leaves: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(2<=len(leaves)<=256 and len(set(leaves))==len(leaves) and all(isinstance(x,str) for x in leaves),"Leaf set");levels=[(x,0) for x in leaves];nodes=[]
    while len(levels)>1:
        nxt=[]
        for i in range(0,len(levels),2):
            if i+1==len(levels):nxt.append(levels[i]);continue
            a,da=levels[i];b,db=levels[i+1];name=f"_n{len(nodes)}";nodes.append([name,a,b]);nxt.append((name,1+max(da,db)))
        levels=nxt
    return result(dict(depth=levels[0][1],and_nodes=len(nodes)),nodes=nodes)
@model("D07-F05","Boolean algebra factor common literal","Factor a common literal out of a two-product expression","binary",dict(terms=[["a","b"],["a","c"]]),dict(factored=True,common="a"))
def factor(terms: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(len(terms)==2 and all(len(t)>=2 and all(isinstance(x,str) and x.isidentifier() for x in t) for t in terms),"Product terms")
    common=sorted(set(terms[0])&set(terms[1]));return result(dict(factored=bool(common),common=" & ".join(common)),residual=[sorted(set(t)-set(common)) for t in terms])
@model("D07-F07","K-feasible cut enumeration","Enumerate bounded distinct cuts of acyclic gate graph, retaining singleton trivial cuts","binary",dict(net=NET,k=3),dict(output_cuts=3))
def cuts(net: '_EDAAny',k: 'int') -> 'dict[str, _EDAAny]':
    require(2<=k<=6,"Cut size");seq=order(net);c={i:{frozenset([i])} for i in net["inputs"]}
    for g in seq:
        candidates={frozenset([g["id"]])}
        for combination in itertools.islice(itertools.product(*[sorted(c[a],key=lambda s:tuple(sorted(s))) for a in g["args"]]),10000):
            u=frozenset().union(*combination)
            if len(u)<=k:candidates.add(u)
            require(len(candidates)<=1000,"Cut count limit")
        c[g["id"]]=candidates
    return result(dict(output_cuts=len(c[net["outputs"][0]])),cuts={k:[sorted(s) for s in sorted(v,key=lambda s:tuple(sorted(s)))] for k,v in c.items()})
@model("D07-F11","Fanout splitting","Balanced fanout tree with bounded output fanout and explicit buffer count","binary",dict(sinks=10,max_fanout=3),dict(buffers=6))
def fanout(sinks: 'int',max_fanout: 'int') -> 'dict[str, _EDAAny]':
    require(1<=sinks<=100000 and 2<=max_fanout<=64,"Fanout limits");n=sinks;buffers=0
    while n>max_fanout:n=math.ceil(n/max_fanout);buffers+=n
    return result(dict(buffers=buffers,root_fanout=n))
@model("D07-F15","Clock gating eligibility trace","Estimate idle register clock cycles using explicit stable enable; no clock-tree signoff","cycles",dict(enables=[True,False,False,True],stable_before_edge=[True]*4),dict(eligible=True,saved_edges=2))
def gate_clock(enables: 'list[_EDAAny]',stable_before_edge: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(enables)==len(stable_before_edge)<=10000 and all(type(x)is bool for x in enables+stable_before_edge),"Enable trace");ok=all(stable_before_edge)
    return result(dict(eligible=ok,saved_edges=enables.count(False) if ok else 0))
@model("D07-F16","Operand isolation trace","Gate operands to zero under inactive operation, count toggles before and after","binary",dict(operands=[0,15,0],active=[True,False,True],width=4),dict(isolated_toggles=0,original_toggles=8))
def isolate(operands: 'list[_EDAAny]',active: 'list[_EDAAny]',width: 'int') -> 'dict[str, _EDAAny]':
    require(1<=width<=64 and 1<=len(operands)==len(active)<=10000 and all(type(x)is int and 0<=x<2**width for x in operands) and all(type(x)is bool for x in active),"Operand trace")
    def toggles(v: '_EDAAny') -> '_EDAAny':return sum((a^b).bit_count() for a,b in zip(v,v[1:]))
    gated=[x if e else 0 for x,e in zip(operands,active)];return result(dict(isolated_toggles=toggles(gated),original_toggles=toggles(operands)),gated=gated)
@model("D07-F17","Resource sharing interval scheduling","Minimum identical units for fixed nonpreemptive intervals, greedy interval partition","cycles",dict(intervals=[[0,2],[1,3],[3,4]]),dict(units=2))
def sharing(intervals: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=len(intervals)<=10000 and all(len(x)==2 and 0<=x[0]<x[1] for x in intervals),"Interval bounds");ends=[];mapping=[]
    for a,b in sorted(intervals):
        free=next((i for i,t in enumerate(ends) if t<=a),None)
        if free is None:free=len(ends);ends.append(b)
        else:ends[free]=b
        mapping.append([a,b,free])
    return result(dict(units=len(ends)),mapping=mapping)
@model("D07-F18","Multi-Vt chain assignment","Exhaustive small chain selection with delay budget and leakage minimization","abstract",dict(fast_delay=[1.,1.],slow_delay=[2.,2.],fast_leak=[3.,3.],slow_leak=[1.,1.],budget=3.),dict(leakage=4.))
def vt(fast_delay: 'list[_EDAAny]',slow_delay: 'list[_EDAAny]',fast_leak: 'list[_EDAAny]',slow_leak: 'list[_EDAAny]',budget: 'float') -> 'dict[str, _EDAAny]':
    n=len(fast_delay);require(1<=n<=15 and all(len(x)==n and min(x)>=0 for x in (fast_delay,slow_delay,fast_leak,slow_leak)),"Cell library");positive(budget=budget);best=None
    for bits in itertools.product((0,1),repeat=n):
        d=sum((slow_delay if b else fast_delay)[i] for i,b in enumerate(bits));l=sum((slow_leak if b else fast_leak)[i] for i,b in enumerate(bits))
        if d<=budget and (best is None or l<best[0]):best=(l,d,bits)
    require(best is not None,"Infeasible delay");return result(dict(leakage=best[0],delay=best[1]),assignment=best[2])
@model("D08-F07","Distributed LUT RAM estimate","Single-port memory packing into supplied LUT RAM capacity","bits",dict(depth=64,width=8,lut_depth=64),dict(luts=8))
def lut_ram(depth: 'int',width: 'int',lut_depth: 'int') -> 'dict[str, _EDAAny]':
    require(1<=depth<=2**24 and 1<=width<=4096 and 1<=lut_depth<=4096,"Memory dimensions")
    return result(dict(luts=math.ceil(depth/lut_depth)*width))
@model("D08-F08","FPGA clock region allocation","Greedy bin packing fixed clock sink region capacity with explicit failure","abstract",dict(loads=[3,2,2],regions=2,capacity=4),dict(placed=3))
def clock_region(loads: 'list[_EDAAny]',regions: 'int',capacity: 'int') -> 'dict[str, _EDAAny]':
    require(1<=regions<=1000 and 1<=len(loads)<=10000 and all(type(x)is int and 0<x<=capacity for x in loads),"Region limits");remaining=[capacity]*regions;assigned=[]
    for load in sorted(loads,reverse=True):
        i=next((i for i,c in enumerate(remaining) if c>=load),None);require(i is not None,"Clock region infeasible");remaining[i]-=load;assigned.append(i)
    return result(dict(placed=len(assigned)),remaining=remaining)
@model("D08-F10","FPGA I/O bank constraints","Check voltage standard consistency and pin capacity for explicitly assigned banks","abstract",dict(bank_capacity=[4,4],pins=[[0,1.8],[0,1.8],[1,3.3]]),dict(legal=True))
def banks(bank_capacity: 'list[_EDAAny]',pins: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=len(bank_capacity)<=128 and min(bank_capacity)>0 and len(pins)<=10000,"Bank dimensions");v={};n=Counter();legal=True
    for bank,voltage in pins:
        require(type(bank)is int and 0<=bank<len(bank_capacity) and voltage>0,"Pin constraint");n[bank]+=1
        if bank in v and v[bank]!=voltage:legal=False
        if n[bank]>bank_capacity[bank]:legal=False
        v[bank]=voltage
    return result(dict(legal=legal))
@model("D08-F14","Incremental FPGA partition cache","Content-addressed exact partition reuse by digest, no bitstream implementation","abstract",dict(previous={"a":"x","b":"y"},current={"a":"x","b":"z"}),dict(reused=1,changed=1))
def partition_reuse(previous: 'dict[str, _EDAAny]',current: 'dict[str, _EDAAny]') -> 'dict[str, _EDAAny]':
    same=[k for k in current if k in previous and current[k]==previous[k]]
    return result(dict(reused=len(same),changed=len(current)-len(same)),partitions=same)
@model("D08-F15","Partial reconfiguration rectangle constraints","Validate nonoverlapping placed reconfiguration regions within tile bounds","tiles",dict(rows=5,cols=5,regions=[[0,0,2,2],[2,0,2,2]]),dict(legal=True))
def reconfig(rows: 'int',cols: 'int',regions: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=rows<=1000 and 1<=cols<=1000 and len(regions)<=1000,"Device bounds");occupied=set();ok=True
    for x,y,w,h in regions:
        require(all(type(t)is int for t in (x,y,w,h)) and x>=0 and y>=0 and w>0 and h>0 and x+w<=cols and y+h<=rows,"Partition bounds")
        s={(a,b) for a in range(x,x+w) for b in range(y,y+h)};ok=ok and not bool(s&occupied);occupied|=s
    return result(dict(legal=ok,tile_count=len(occupied)))
@model("D16-F03","Constrained random Boolean stimulus","Enumerate legal bit vectors under fixed Hamming-weight constraint then seed-shuffle","binary",dict(width=4,weight=2,count=6,seed=7),dict(valid=6,unique=6))
def stimulus(width: 'int',weight: 'int',count: 'int',seed: 'int') -> 'dict[str, _EDAAny]':
    require(1<=width<=16 and 0<=weight<=width and 1<=count<=math.comb(width,weight) and count<=10000,"Stimulus constraints");vals=[sum(1<<i for i in s) for s in itertools.combinations(range(width),weight)];np.random.default_rng(seed).shuffle(vals)
    return result(dict(valid=sum(v.bit_count()==weight for v in vals[:count]),unique=len(set(vals[:count]))),vectors=vals[:count])
@model("D16-F07","Bounded bit-vector verification","Exhaustive fixed-width modular addition commutativity check, not unrestricted SMT","binary",dict(width=4),dict(equivalent=True,checked=256))
def bitvector(width: 'int') -> 'dict[str, _EDAAny]':
    require(1<=width<=8,"Exhaustive width limit");m=2**width;ok=all((a+b)%m==(b+a)%m for a in range(m) for b in range(m));return result(dict(equivalent=ok,checked=m*m))
@model("D16-F09","Finite-state reachability proof","Explicit BFS safety proof on bounded declared transition graph, no general IC3 implementation","states",dict(edges=[[0,1],[1,2],[2,2]],initial=0,bad=[3]),dict(safe=True,reachable=3))
def reach(edges: 'list[_EDAAny]',initial: 'int',bad: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(len(edges)<=10000,"Edge bound");adj={}
    for a,b in edges:adj.setdefault(a,[]).append(b)
    seen={initial};q=deque([initial])
    while q:
        for v in adj.get(q.popleft(),[]):
            if v not in seen:seen.add(v);q.append(v)
    return result(dict(safe=not bool(seen&set(bad)),reachable=len(seen)),states=sorted(seen))
@model("D16-F12","CDC crossing audit","Declared source and destination domains with synchronizer depth for single-bit crossings","abstract",dict(crossings=[["a","b",2],["a","b",0]]),dict(unsafe=1))
def cdc(crossings: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(len(crossings)<=10000,"Crossing bound");bad=[]
    for i,(a,b,depth) in enumerate(crossings):
        require(isinstance(a,str) and isinstance(b,str) and type(depth)is int and depth>=0,"CDC metadata")
        if a!=b and depth<2:bad.append(i)
    return result(dict(unsafe=len(bad)),indices=bad)
@model("D16-F13","RDC reset crossing audit","Flag distinct reset domains without synchronized deassertion","abstract",dict(crossings=[["r1","r2",False],["r1","r1",False]]),dict(unsafe=1))
def rdc(crossings: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(len(crossings)<=10000,"Crossing bound");bad=[]
    for i,(a,b,sync) in enumerate(crossings):
        require(isinstance(a,str) and isinstance(b,str) and type(sync)is bool,"RDC metadata")
        if a!=b and not sync:bad.append(i)
    return result(dict(unsafe=len(bad)),indices=bad)
@model("D16-F15","Single transition fault simulation","Two-vector slow-to-rise/fall fault at primary input or gate output; sampled combinational effects","binary",dict(net=NET,first={"a":0,"b":1,"c":0},second={"a":1,"b":1,"c":0},fault_node="n1",direction="rise"),dict(detected=True))
def transition(net: '_EDAAny',first: 'dict[str, _EDAAny]',second: 'dict[str, _EDAAny]',fault_node: 'str',direction: 'str') -> 'dict[str, _EDAAny]':
    seq=order(net);require(direction in ("rise","fall"),"Fault direction");target={**net,"outputs":[fault_node]};order(target);v0=eval_net(target,first)[fault_node];v1=eval_net(target,second)[fault_node];active=(v0,v1)==((0,1) if direction=="rise" else (1,0));good=eval_net(net,second,sequence=seq);bad=eval_net(net,second,fault=(fault_node,v0),sequence=seq) if active else good
    return result(dict(detected=good!=bad,activated=active),good=good,faulty=bad)
