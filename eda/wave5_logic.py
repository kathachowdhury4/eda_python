"""Bounded synthesis, HDL, mixed-domain event and verification kernels."""
from typing import Any as _EDAAny
import itertools,math,re
from collections import deque,Counter
import numpy as np
from .spec import model,require,positive,nonnegative,result
from .digital import order,eval_net,NET
from .ai import retrieve

@model("D05-F06","Two-level cover minimization","Original expand/reduce irredundant cube heuristic with explicit don't-cares; not the proprietary Espresso implementation","binary",dict(width=3,ones=[1,3,5,7],dont_cares=[]),dict(cubes=1.,equivalent=True))
def cover(width: 'int',ones: 'list[_EDAAny]',dont_cares: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=width<=8 and len(set(ones))==len(ones) and len(set(dont_cares))==len(dont_cares) and not set(ones)&set(dont_cares) and all(type(x)is int and 0<=x<2**width for x in ones+dont_cares),"Truth table")
    universe=set(range(2**width));on=set(ones);allowed=on|set(dont_cares)
    def matches(c: '_EDAAny') -> 'set[_EDAAny]':return {x for x in universe if all(a=="-" or a==b for a,b in zip(c,format(x,f"0{width}b")))}
    cubes=[]
    for x in ones:
        if any(x in matches(c) for c in cubes):continue
        c=list(format(x,f"0{width}b"))
        for i in range(width):
            r=c.copy();r[i]="-"
            if matches(r)<=allowed:c=r
        cubes.append("".join(c))
    for c in cubes[:]:
        rest=[r for r in cubes if r!=c]
        if on<=set().union(*(matches(r) for r in rest)):cubes=rest
    union=set().union(*(matches(r) for r in cubes));require(on<=union<=allowed,"Cover verification")
    return result(dict(cubes=len(cubes),equivalent=True),cover=cubes)
@model("D05-F09","XOR-majority graph evaluation","Typed DAG of XOR2, MAJ3 and inverted edge literals; binary simulation","binary",dict(inputs={"a":1,"b":1,"c":0},nodes=[{"id":"n","op":"MAJ","args":["a","b","c"]},{"id":"y","op":"XOR","args":["n","!c"]}],output="y"),dict(output=0.))
def xmg(inputs: 'dict[str, _EDAAny]',nodes: 'list[_EDAAny]',output: 'str') -> 'dict[str, _EDAAny]':
    require(1<=len(inputs)<=128 and len(nodes)<=1000 and all(v in (0,1) for v in inputs.values()),"Graph scope");v=dict(inputs)
    for g in nodes:
        args=g["args"];op=g["op"];require(g["id"] not in v and op in ("MAJ","XOR") and len(args)==(3 if op=="MAJ" else 2),"Node shape")
        a=[]
        for p in args:
            inv=p.startswith("!");k=p[1:] if inv else p;require(k in v,"Forward or missing edge");a.append(v[k]^int(inv))
        v[g["id"]]=int(sum(a)>=2) if op=="MAJ" else a[0]^a[1]
    require(output in v,"Unknown output");return result(dict(output=v[output]),values=v)
@model("D06-F03","Single-path wormhole flit flow","Cycle-accurate linear router chain with finite per-hop FIFO and backpressure, fixed injection/ejection schedule","cycles",dict(hops=3,flits=5,buffer=1,cycles=20,sink_ready=[True]*20),dict(delivered=5.,complete=True))
def wormhole(hops: 'int',flits: 'int',buffer: 'int',cycles: 'int',sink_ready: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=hops<=100 and 1<=flits<=10000 and 1<=buffer<=100 and 1<=cycles<=10000 and len(sink_ready)>=cycles and all(type(x)is bool for x in sink_ready),"Flit trace")
    q=[deque() for _ in range(hops)];sent=0;recv=[];stall=0
    for t in range(cycles):
        if sink_ready[t] and q[-1]:recv.append(q[-1].popleft())
        for i in reversed(range(hops-1)):
            if q[i] and len(q[i+1])<buffer:q[i+1].append(q[i].popleft())
            elif q[i]:stall+=1
        if sent<flits and len(q[0])<buffer:q[0].append(sent);sent+=1
        if len(recv)==flits:break
    require(recv==list(range(len(recv))) and sent==len(recv)+sum(map(len,q)),"Flit conservation")
    return result(dict(delivered=len(recv),complete=len(recv)==flits,cycles=t+1,stalls=stall),received=recv)
def signatures(net: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    seq=order(net);ins=net["inputs"];require(len(ins)<=8,"Truth table limit");mask=(1<<(2**len(ins)))-1
    s={k:sum(v[i]<<j for j,v in enumerate(itertools.product([0,1],repeat=len(ins)))) for i,k in enumerate(ins)}
    for g in seq:
        a=[s[k] for k in g["args"]];op=g["op"]
        if op in ("AND","NAND"):x=math.prod([1]) * a[0]
        elif op in ("OR","NOR","XOR"):x=a[0]
        else:x=a[0]
        for b in a[1:]:
            if op in ("AND","NAND"):x&=b
            elif op in ("OR","NOR"):x|=b
            elif op=="XOR":x^=b
        if op in ("NOT","NAND","NOR"):x^=mask
        s[g["id"]]=x
    return s,seq
DUP=dict(inputs=["a","b"],gates=[dict(id="n",op="AND",args=["a","b"]),dict(id="m",op="AND",args=["b","a"]),dict(id="y",op="OR",args=["n","m"])],outputs=["y"])
@model("D07-F04","Truth-signature resubstitution","Exact small-input internal node substitution with earlier equivalent divisor; check all output signatures","binary",dict(net=DUP),dict(equivalent=True,removed=2.))
def resub(net: '_EDAAny') -> 'dict[str, _EDAAny]':
    s,seq=signatures(net);representatives={s[k]:k for k in net["inputs"]};aliases={};gates=[]
    for g in seq:
        if s[g["id"]] in representatives:aliases[g["id"]]=representatives[s[g["id"]]]
        else:
            representatives[s[g["id"]]]=g["id"];gates.append({**g,"args":[aliases.get(k,k) for k in g["args"]]})
    q={"inputs":net["inputs"],"gates":gates,"outputs":[aliases.get(k,k) for k in net["outputs"]]};z,_=signatures(q);require([s[k] for k in net["outputs"]]==[z[k] for k in q["outputs"]],"Equivalence")
    return result(dict(equivalent=True,removed=len(seq)-len(gates)),netlist=q,aliases=aliases)
@model("D07-F03","Bounded truth-cut refactoring","Refactor one-output Boolean cut into original two-level SOP using exact truth table; independently verify every vector","binary",dict(net=NET),dict(equivalent=True,truth_vectors=8.))
def refactor(net: '_EDAAny') -> 'dict[str, _EDAAny]':
    import sympy as sp
    s,seq=signatures(net);require(len(net["outputs"])==1,"One output");ins=net["inputs"];n=2**len(ins);mask=s[net["outputs"][0]];ones=[i for i in range(n) if (mask>>i)&1];symbols=sp.symbols(" ".join(ins),seq=True);expr=sp.SOPform(symbols,ones)
    # SOP is a candidate cut; do not claim area gain absent cell mapping.
    verified=all(bool(expr.subs(dict(zip(symbols,v))))==bool((mask>>i)&1) for i,v in enumerate(itertools.product([0,1],repeat=len(ins))));require(verified,"Cut verification")
    return result(dict(equivalent=True,truth_vectors=n),candidate=str(expr),original_gates=len(seq))
@model("D07-F08","Delay-optimal tree technology mapping","Exact bottom-up minimum delay mapping of a chain of 1 or 2 primitive stages, characterized alternatives","ns",dict(stages=4,span=[1,2],delay=[1.,1.5],area=[1.,1.8]),dict(delay=3.))
def delay_map(stages: 'int',span: 'list[_EDAAny]',delay: 'list[_EDAAny]',area: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=stages<=1000 and 1<=len(span)==len(delay)==len(area)<=100 and all(type(i)is int and 1<=i<=stages for i in span) and min(delay+area)>0,"Mapping bounds")
    dp={0:(0.,0.,[])}
    for n in range(1,stages+1):
        a=[(dp[n-s][0]+d,dp[n-s][1]+w,dp[n-s][2]+[i]) for i,(s,d,w) in enumerate(zip(span,delay,area)) if n-s in dp]
        if a:dp[n]=min(a)
    require(stages in dp,"Not mappable");d,a,p=dp[stages];return result(dict(delay=d,area=a),cells=p)
@model("D07-F09","Area recovery with delay constraint","Exact bounded composition of characterized cells on linear primitive chain; minimize area under delay budget","cost",dict(stages=4,span=[1,2],delay=[1.,1.5],area=[.5,2.],budget=4.),dict(area=2.,delay=4.))
def area_map(stages: 'int',span: 'list[_EDAAny]',delay: 'list[_EDAAny]',area: 'list[_EDAAny]',budget: 'float') -> 'dict[str, _EDAAny]':
    require(1<=stages<=20 and 1<=len(span)==len(delay)==len(area)<=5 and all(type(i)is int and 1<=i<=stages for i in span) and min(delay+area)>0 and budget>0,"Mapping scope")
    best=None;front={0:[(0.,0.,[])]}
    for n in range(1,stages+1):
        a=[(w+area[i],d+delay[i],p+[i]) for i,s in enumerate(span) for w,d,p in front.get(n-s,[]) if d+delay[i]<=budget]
        a.sort();q=[];bestd=math.inf
        for v in a:
            if v[1]<bestd:q.append(v);bestd=v[1]
        front[n]=q
    require(front[stages],"No timing-feasible mapping");w,d,p=front[stages][0];return result(dict(area=w,delay=d),cells=p)
@model("D07-F13","Retiming legality and optimization","Enumerate bounded integer retimings, nonnegative register edges and fixed boundary labels; no reset/enable transformation","registers",dict(vertices=3,edges_spec=[[0,1,0],[1,2,1]],fixed=[0,2],bound=1),dict(registers=1.,legal=True))
def retime(vertices: 'int',edges_spec: 'list[_EDAAny]',fixed: 'list[_EDAAny]',bound: 'int') -> 'dict[str, _EDAAny]':
    require(1<=vertices<=8 and 0<=bound<=2 and set(fixed)<=set(range(vertices)) and all(len(e)==3 and all(type(v)is int for v in e) and 0<=e[0]<vertices and 0<=e[1]<vertices and e[2]>=0 for e in edges_spec),"Retiming bounds")
    free=[i for i in range(vertices) if i not in fixed];require((2*bound+1)**len(free)<=100000,"Enumeration budget");best=None
    for p in itertools.product(range(-bound,bound+1),repeat=len(free)):
        r=[0]*vertices
        for i,v in zip(free,p):r[i]=v
        a=[w+r[j]-r[i] for i,j,w in edges_spec]
        if min(a,default=0)>=0:
            t=(sum(a),sum(map(abs,r)),r,a)
            if best is None or t<best:best=t
    require(best is not None,"No legal retiming")
    return result(dict(registers=best[0],legal=True),retiming=best[2],edge_registers=best[3])
@model("D07-F14","Sequential state equivalence reduction","Exact deterministic Moore-machine partition refinement; state minimization across all declared inputs","states",dict(output=[0,0,1],transitions=[[1,2],[0,2],[2,2]]),dict(states=2.))
def seq_reduce(output: 'list[_EDAAny]',transitions: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    n=len(output);require(1<=n==len(transitions)<=1000 and len(transitions[0])>0 and all(len(t)==len(transitions[0]) and all(type(i)is int and 0<=i<n for i in t) for t in transitions),"FSM domain")
    def classes(keys: '_EDAAny') -> 'list[_EDAAny]':
        seen={};return [seen.setdefault(k,len(seen)) for k in keys]
    p=classes(output)
    for _ in range(n):
        q=classes([(p[i],tuple(p[j] for j in t)) for i,t in enumerate(transitions)])
        if q==p:break
        p=q
    return result(dict(states=len(set(p))),partition=p)
@model("D07-F20","Incremental netlist update dependency","Compute transitive fanout impacted by edited nodes, recompute truth signatures and compare unchanged subgraph","binary",dict(net=NET,changed=["n1"]),dict(affected=2.))
def incremental(net: '_EDAAny',changed: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    s,seq=signatures(net);require(set(changed)<=set(s),"Unknown edited node");impact=set(changed)
    for g in seq:
        if set(g["args"])&impact:impact.add(g["id"])
    return result(dict(affected=len(impact)),affected_nodes=sorted(impact),unchanged_nodes=sorted(set(s)-impact))
@model("D04-F15","Periodic AC linearized harmonic coupling","Harmonic balance of scalar periodically modulated conductance and capacitor; three or more sidebands","SI",dict(g0=2.,g1=0.,c=1.,frequency=0.,modulation=1.,harmonics=2),dict(center_gain=.5))
def periodic_ac(g0: 'float',g1: 'float',c: 'float',frequency: 'float',modulation: 'float',harmonics: 'int') -> 'dict[str, _EDAAny]':
    positive(g0=g0,c=c,modulation=modulation);nonnegative(frequency=frequency);require(abs(g1)<g0 and 1<=harmonics<=20,"Stable conductance scope")
    k=np.arange(-harmonics,harmonics+1);A=np.diag(g0+1j*c*(frequency+k*modulation));A+=np.diag(np.full(2*harmonics,g1/2),1)+np.diag(np.full(2*harmonics,g1/2),-1);b=np.zeros(len(k),complex);b[harmonics]=1;x=np.linalg.solve(A,b)
    return result(dict(center_gain=abs(x[harmonics]),residual=np.linalg.norm(A@x-b)),sideband=k,amplitude=np.abs(x))
@model("D04-F16","Periodic noise covariance propagation","Linear harmonic noise conversion using supplied real conversion matrix and independent sideband PSD","PSD",dict(conversion=[[1.,.5],[0.,1.]],noise=[2.,4.]),dict(output_psd=3.))
def periodic_noise(conversion: 'list[_EDAAny]',noise: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    H=np.array(conversion,float);require(H.ndim==2 and 1<=H.shape[0]<=100 and H.shape[1]==len(noise)<=100 and min(noise)>=0,"Conversion model")
    C=(H*np.array(noise))@H.T;return result(dict(output_psd=C[0,0]),covariance=C)
@model("D04-F22","Event-driven RC mixed-signal threshold","Exact RC integration between digital source events, crossing times within each constant segment","SI",dict(events=[[0.,1.],[2.,0.]],initial=0.,tau=1.,threshold=.5,end=4.),dict(crossings=2.,first_crossing=math.log(2)))
def mixed(events: 'list[_EDAAny]',initial: 'float',tau: 'float',threshold: 'float',end: 'float') -> 'dict[str, _EDAAny]':
    positive(tau=tau,end=end);require(1<=len(events)<=1000 and events[0][0]==0 and all(len(e)==2 for e in events) and all(a[0]<b[0] for a,b in zip(events,events[1:])) and events[-1][0]<end,"Event order")
    v=initial;hits=[]
    for (t,u),next_event in zip(events,events[1:]+[[end,0]]):
        dt=next_event[0]-t;z=u+(v-u)*math.exp(-dt/tau)
        if (v<threshold<=z) or (v>threshold>=z):
            ratio=(threshold-u)/(v-u);require(0<ratio<=1,"Threshold calculation");hits.append(t-tau*math.log(ratio))
        v=z
    return result(dict(crossings=len(hits),first_crossing=hits[0] if hits else None,final_voltage=v),crossing_times=hits)
@model("D16-F20","LVS labeled circuit graph isomorphism","Exact bounded permutation comparison of typed vertices and undirected labeled device edges; layout extraction is upstream","binary",dict(types_a=["P","N","N"],types_b=["N","P","N"],edges_a=[[0,1,"R"],[1,2,"C"]],edges_b=[[1,0,"R"],[0,2,"C"]]),dict(equivalent=True))
def lvs(types_a: 'list[_EDAAny]',types_b: 'list[_EDAAny]',edges_a: 'list[_EDAAny]',edges_b: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    n=len(types_a);require(1<=n==len(types_b)<=8 and all(len(e)==3 and all(type(i)is int and 0<=i<n for i in e[:2]) for e in edges_a+edges_b),"LVS scope")
    def sig(e: '_EDAAny',p: '_EDAAny') -> '_EDAAny':return Counter((min(p[i],p[j]),max(p[i],p[j]),t) for i,j,t in e)
    b=sig(edges_b,list(range(n)));match=None
    for p in itertools.permutations(range(n)):
        if all(types_a[i]==types_b[p[i]] for i in range(n)) and sig(edges_a,p)==b:match=p;break
    return result(dict(equivalent=match is not None),mapping=match)
@model("D16-F17","PODEM-style bounded stuck-at test search","Input-oriented backtracking with ternary simulation and output fault observation; bounded combinational JSON netlists","binary",dict(net=NET,fault_net="n1",stuck=0),dict(detected=True))
def podem(net: '_EDAAny',fault_net: 'str',stuck: 'int') -> 'dict[str, _EDAAny]':
    seq=order(net);ins=net["inputs"];require(fault_net in set(ins)|{g["id"] for g in seq} and stuck in (0,1) and len(ins)<=10,"Fault scope")
    # Exact ternary possible value sets; reconvergent correlations ignored for safe pruning.
    def sim(partial: '_EDAAny',fault: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
        d={k:{partial[k]} if k in partial else {0,1} for k in ins}
        if fault and fault_net in d:d[fault_net]={stuck}
        for g in seq:
            op=g["op"];a=[d[x] for x in g["args"]]
            if op in ("AND","NAND"):s={int(all(v)) for v in itertools.product(*a)}
            elif op in ("OR","NOR"):s={int(any(v)) for v in itertools.product(*a)}
            elif op=="XOR":s={sum(v)%2 for v in itertools.product(*a)}
            else:s=set(a[0])
            if op in ("NOT","NAND","NOR"):s={1-x for x in s}
            d[g["id"]]={stuck} if fault and g["id"]==fault_net else s
        return d
    nodes=0
    def dfs(partial: '_EDAAny') -> '_EDAAny':
        nonlocal nodes;nodes+=1;a=sim(partial,False);b=sim(partial,True)
        if all(len(a[k]|b[k])==1 for k in net["outputs"]):return None
        if len(partial)==len(ins):return partial.copy() if any(a[k]!=b[k] for k in net["outputs"]) else None
        k=next(x for x in ins if x not in partial)
        for v in (1-stuck,stuck):
            p=dfs({**partial,k:v})
            if p is not None:return p
        return None
    p=dfs({});return result(dict(detected=p is not None,search_nodes=nodes),pattern=p)
@model("D20-F01","Grounded extractive documentation retrieval","Permission and revision-filtered retrieval followed by exact cited snippets; extractive fallback, not live LLM","workflow",dict(query="clock timing",documents=[{"id":"A","text":"clock timing analysis","allowed":True,"revision":"r1"},{"id":"B","text":"clock timing secret","allowed":False,"revision":"r1"}],revision="r1"),dict(sources=1.,abstained=False))
def rag(query: 'str',documents: 'list[_EDAAny]',revision: 'str') -> 'dict[str, _EDAAny]':
    allowed=[{"id":d["id"],"text":d["text"]} for d in documents if d["allowed"] is True and d["revision"]==revision];require(len(allowed)<=1000 and len({d["id"] for d in allowed})==len(allowed),"Document scope");hits=retrieve(query,allowed);return result(dict(sources=len(hits),abstained=not hits),citations=[d["id"] for d in hits],answer="\n".join(f"[{d['id']}] {d['text']}" for d in hits) if hits else "No authorized evidence.")
@model("D20-F02","Typed requirement to RTL draft","Allowlisted combinational unsigned operator template with exhaustive small word independent simulation; no arbitrary HDL execution","workflow",dict(module="adder",width=3,operator="ADD"),dict(verified=True,vectors=64.))
def req_rtl(module: 'str',width: 'int',operator: 'str') -> 'dict[str, _EDAAny]':
    require(re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]{0,30}",module) is not None and 1<=width<=6 and operator in ("ADD","AND","XOR"),"Typed requirement")
    op={"ADD":"+","AND":"&","XOR":"^"}[operator];hdl=f"module {module}(input [{width-1}:0] a,b, output [{width-1}:0] y);\nassign y = a {op} b;\nendmodule\n";mask=(1<<width)-1
    # Validate operator's bit semantics independently via carry ripple or per-bit logic.
    for a,b in itertools.product(range(1<<width),repeat=2):
        q=0;carry=0
        for i in range(width):
            x=(a>>i)&1;z=(b>>i)&1
            if operator=="ADD":bit=x^z^carry;carry=(x&z)|(carry&(x^z))
            else:bit=x&z if operator=="AND" else x^z
            q|=bit<<i
        expected=(a+b)&mask if operator=="ADD" else a&b if operator=="AND" else a^b
        require(q==expected,"Word semantics mismatch")
    return result(dict(verified=True,vectors=1<<(2*width)),rtl_draft=hdl,scope="template semantics verified, external HDL compilation not performed")
@model("D20-F08","Bounded specialist task orchestration","Deterministic DAG planning with allowlisted tools, budget, dependencies and approval before external effects","workflow",dict(tasks=[{"id":"design","deps":[],"tool":"propose"},{"id":"verify","deps":["design"],"tool":"check"}],allowlist=["propose","check"],budget=2),dict(tasks=2.,complete=True))
def agents(tasks: 'list[_EDAAny]',allowlist: 'list[_EDAAny]',budget: 'int') -> 'dict[str, _EDAAny]':
    require(1<=len(tasks)<=budget<=1000 and len({t["id"] for t in tasks})==len(tasks),"Task budget");pending={t["id"]:t for t in tasks};done=[]
    require(all(t["tool"] in allowlist and set(t["deps"])<=set(pending) for t in tasks),"Task tool or dependency")
    while pending:
        ready=sorted(k for k,t in pending.items() if set(t["deps"])<=set(done));require(ready,"Dependency cycle")
        for k in ready:done.append(k);del pending[k]
    return result(dict(tasks=len(done),complete=True),plan=done,approval_required=True,executed_external_effects=False)
