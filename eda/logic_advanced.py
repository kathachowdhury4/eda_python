"""Bounded synthesis, digital logic and architectural algorithms."""
from typing import Any as _EDAAny
import heapq, math
from collections import defaultdict,deque
from .digital import NET,GATES,order,eval_net,truth
from .spec import model,result,require,positive,nonnegative

@model("D07-F12","Common subexpression sharing","Merge structurally identical combinational gates; restore aliased output ports and exhaustively verify","gates",dict(net={"inputs":["a","b"],"gates":[{"id":"x","op":"AND","args":["a","b"]},{"id":"z","op":"AND","args":["b","a"]},{"id":"y","op":"OR","args":["x","z"]}],"outputs":["y"]}),dict(removed_gates=1,equivalent=True))
def share(net: 'dict[str, _EDAAny]') -> 'dict[str, _EDAAny]':
    seq=order(net);aliases={x:x for x in net["inputs"]};cache={};gates=[]
    for g in seq:
        op=g["op"];args=[aliases[x] for x in g["args"]]
        key=(op,tuple(sorted(args)) if op not in ("NOT","BUF") else tuple(args))
        if key in cache:aliases[g["id"]]=cache[key]
        else:
            aliases[g["id"]]=g["id"];cache[key]=g["id"];gates.append({"id":g["id"],"op":op,"args":args})
    for o in net["outputs"]:
        if aliases[o]!=o:gates.append({"id":o,"op":"BUF","args":[aliases[o]]})
    optimized={"inputs":net["inputs"],"gates":gates,"outputs":net["outputs"]}
    equivalent=truth(net)==truth(optimized);require(equivalent,"Sharing changed logic")
    return result({"removed_gates":len(seq)-len(gates),"equivalent":equivalent},netlist=optimized)
@model("D05-F10","Four-valued logic","IEEE-style resolved gate semantics for 0/1/X/Z; Z is unknown at Boolean gate input","logic",dict(op="AND",values=["1","Z","0"]),dict(output="0"))
def logic4(op: 'str',values: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(op in GATES and all(v in ("0","1","X","Z") for v in values),"Invalid four-state logic")
    require((len(values)==1 if op in ("BUF","NOT") else 2<=len(values)<=32),"Invalid arity")
    v=["X" if x=="Z" else x for x in values]
    invert=op in ("NOT","NAND","NOR");base={"NOT":"BUF","NAND":"AND","NOR":"OR"}.get(op,op)
    if base=="BUF":q=v[0]
    elif base=="AND":q="0" if "0" in v else "X" if "X" in v else "1"
    elif base=="OR":q="1" if "1" in v else "X" if "X" in v else "0"
    else:q="X" if "X" in v else str(sum(int(x) for x in v)%2)
    if invert and q!="X":q=str(1-int(q))
    return result({"output":q})
@model("D05-F07","Reduced ordered BDD","Exact recursive Shannon decomposition of one truth table with unique-table reduction","nodes",dict(variables=["a","b"],bits=[0,1,0,1]),dict(nonterminal_nodes=1))
def bdd(variables: 'list[_EDAAny]',bits: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=len(variables)<=10 and len(set(variables))==len(variables) and len(bits)==2**len(variables) and all(x in (0,1) for x in bits),"Invalid truth table")
    unique={};nodes={}
    def build(v: '_EDAAny',depth: '_EDAAny') -> '_EDAAny':
        if all(x==v[0] for x in v):return int(v[0])
        mid=len(v)//2;lo=build(v[:mid],depth+1);hi=build(v[mid:],depth+1)
        if lo==hi:return lo
        key=(depth,lo,hi)
        if key not in unique:
            k=len(unique)+2;unique[key]=k;nodes[str(k)]={"variable":variables[depth],"low":lo,"high":hi}
        return unique[key]
    root=build(bits,0);return result({"nonterminal_nodes":len(nodes),"root":root},nodes=nodes)
@model("D05-F13","Mealy machine","Explicit transitions and transition-emitted output","cycles",dict(states=["A","B"],initial="A",symbols=["x","x","x"],table={"A":{"x":["B",0]},"B":{"x":["A",1]}}),dict(final_state="B",outputs=[0,1,0]))
def mealy(states: 'list[_EDAAny]',initial: 'str',symbols: 'list[_EDAAny]',table: 'dict[str, _EDAAny]') -> 'dict[str, _EDAAny]':
    require(initial in states and len(states)<=128 and len(symbols)<=10000,"State/symbol limit")
    q=initial;y=[]
    for x in symbols:
        require(q in table and x in table[q] and len(table[q][x])==2,"Missing transition")
        q,o=table[q][x];require(q in states,"Unknown target state");y.append(o)
    return result({"final_state":q,"outputs":y})
@model("D05-F14","Moore machine","Output belongs to state; includes initial output before events","cycles",dict(initial="A",symbols=["x","x"],table={"A":{"x":"B"},"B":{"x":"A"}},outputs={"A":0,"B":1}),dict(final_state="A",outputs=[0,1,0]))
def moore(initial: 'str',symbols: 'list[_EDAAny]',table: 'dict[str, _EDAAny]',outputs: 'dict[str, _EDAAny]') -> 'dict[str, _EDAAny]':
    require(initial in table and initial in outputs and len(symbols)<=10000,"Invalid state")
    q=initial;y=[outputs[q]]
    for x in symbols:
        require(q in table and x in table[q],"Missing transition");q=table[q][x];require(q in outputs,"Unknown target state");y.append(outputs[q])
    return result({"final_state":q,"outputs":y})

@model("D05-F20","RTL dataflow scheduling","Earliest-start scheduling of acyclic operations with integer latencies; unlimited resources","cycles",dict(operations=[{"id":"a","deps":[],"cycles":2},{"id":"b","deps":["a"],"cycles":3},{"id":"c","deps":["a"],"cycles":1}]),dict(makespan=5))
def schedule(operations: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=len(operations)<=500,"Operation count");pending={o["id"]:o for o in operations};require(len(pending)==len(operations),"Duplicate operation")
    done={}
    while pending:
        ready=[o for o in pending.values() if set(o["deps"])<=set(done)];require(ready,"Cycle or missing dependency")
        for o in ready:
            require(type(o["cycles"]) is int and 1<=o["cycles"]<=100000,"Bad latency");start=max((done[x]["end"] for x in o["deps"]),default=0);done[o["id"]]={"start":start,"end":start+o["cycles"]};del pending[o["id"]]
    return result({"makespan":max(x["end"] for x in done.values())},schedule=done)
@model("D06-F08","Weighted round-robin","Continuous-backlog cyclic weighted service, integer weights","grants",dict(weights=[2,1],cycles=6),dict(grants=[0,0,1,0,0,1]))
def weighted_rr(weights: 'list[_EDAAny]',cycles: 'int') -> 'dict[str, _EDAAny]':
    require(1<=len(weights)<=128 and all(type(w) is int and 1<=w<=1000 for w in weights) and 0<=cycles<=10000,"Weight/cycle limit")
    pattern=[i for i,w in enumerate(weights) for _ in range(w)]
    return result({"grants":[pattern[k%len(pattern)] for k in range(cycles)]})
@model("D06-F09","Priority arbitration","Fixed strict priority, lowest requester index wins","cycles",dict(requests=[[0,1,1],[1,1,0],[0,0,0]]),dict(grants=[1,0,-1]))
def priority(requests: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=len(requests)<=10000 and all(isinstance(r,list) and 1<=len(r)<=128 and all(x in (0,1) for x in r) for r in requests),"Request trace")
    return result({"grants":[next((i for i,v in enumerate(r) if v),-1) for r in requests]})
@model("D06-F11","Set-associative LRU cache","Integer address trace, line size, sets and ways; cold start, deterministic LRU","requests",dict(addresses=[0,4,0,8,4],line_bytes=4,sets=1,ways=2),dict(hits=1,misses=4))
def cache(addresses: 'list[_EDAAny]',line_bytes: 'int',sets: 'int',ways: 'int') -> 'dict[str, _EDAAny]':
    require(1<=line_bytes<=65536 and 1<=sets<=1024 and 1<=ways<=64 and 1<=len(addresses)<=20000 and all(type(x)is int and x>=0 for x in addresses),"Cache bounds")
    contents=[[] for i in range(sets)];hits=0
    for a in addresses:
        b=a//line_bytes;line=contents[b%sets]
        if b in line:hits+=1;line.remove(b)
        line.append(b)
        if len(line)>ways:line.pop(0)
    return result({"hits":hits,"misses":len(addresses)-hits,"hit_rate":hits/len(addresses)})
@model("D06-F05","Ring interconnect hop latency","Bidirectional ring shortest distance with fixed per-hop delay","ns",dict(nodes=8,src=0,dst=6,hop_ns=3.),dict(latency_ns=6.,hops=2))
def ring(nodes: 'int',src: 'int',dst: 'int',hop_ns: 'float') -> 'dict[str, _EDAAny]':
    positive(hop_ns=hop_ns);require(2<=nodes<=4096 and 0<=src<nodes and 0<=dst<nodes,"Invalid ring")
    h=min(abs(src-dst),nodes-abs(src-dst));return result({"hops":h,"latency_ns":hop_ns*h})
@model("D06-F15","Architecture PPA budget","Sum block area/power and max latency against user budgets","SI",dict(blocks=[{"area":2.,"power":3.,"latency":4.},{"area":3.,"power":2.,"latency":6.}],area_limit=5.,power_limit=6.,latency_limit=7.),dict(area=5.,power=5.,fits=True))
def ppa(blocks: 'list[_EDAAny]',area_limit: 'float',power_limit: 'float',latency_limit: 'float') -> 'dict[str, _EDAAny]':
    positive(area_limit=area_limit,power_limit=power_limit,latency_limit=latency_limit);require(1<=len(blocks)<=1000,"Block limit")
    for b in blocks:require(set(b)=={"area","power","latency"},"Invalid block");nonnegative(**b)
    a=sum(x["area"] for x in blocks);p=sum(x["power"] for x in blocks);t=max(x["latency"] for x in blocks)
    return result({"area":a,"power":p,"latency":t,"fits":a<=area_limit and p<=power_limit and t<=latency_limit})
@model("D16-F05","Bounded response assertion","Check that each request is followed by ack within inclusive bounded cycles; finite trace pending at end distinguished","cycles",dict(request=[1,0,1,0],ack=[0,1,0,1],bound=1),dict(violations=0,pending=0))
def assertion(request: 'list[_EDAAny]',ack: 'list[_EDAAny]',bound: 'int') -> 'dict[str, _EDAAny]':
    require(len(request)==len(ack)>0 and len(request)<=20000 and 0<=bound<=1000 and all(x in (0,1) for x in request+ack),"Invalid traces/bound")
    bad=[];pending=[]
    for i,v in enumerate(request):
        if v and not any(ack[i:min(i+bound+1,len(ack))]):
            (bad if i+bound<len(ack) else pending).append(i)
    return result({"violations":len(bad),"pending":len(pending)},violating_cycles=bad,pending_cycles=pending)
@model("D16-F18","Scan chain partition","Balanced contiguous assignment of unique flop names to k scan chains","flops",dict(flops=["a","b","c","d","e"],chains=2),dict(max_length=3,min_length=2))
def scan(flops: 'list[_EDAAny]',chains: 'int') -> 'dict[str, _EDAAny]':
    require(1<=chains<=len(flops)<=10000 and len(set(flops))==len(flops),"Invalid scan chains")
    q,r=divmod(len(flops),chains);a=[];p=0
    for i in range(chains):
        n=q+(i<r);a.append(flops[p:p+n]);p+=n
    return result({"max_length":max(map(len,a)),"min_length":min(map(len,a))},chains=a)
