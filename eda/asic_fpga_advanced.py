"""Bounded technology-independent mapping, FPGA resource mapping and formal exploration."""
from typing import Any as _EDAAny
from collections import deque
from itertools import combinations,product
import heapq,math
import sympy as sp
from .digital import NET,order,truth
from .spec import model,result,require,positive,nonnegative,ValidationError
@model("D07-F06","Cut enumeration","Enumerate minimal bounded cuts of an acyclic combinational graph by fanin cut products; includes trivial cut","nodes",dict(net=NET,node="y",k=3),dict(cut_count=3))
def cuts(net: '_EDAAny',node: 'str',k: 'int') -> 'dict[str, _EDAAny]':
    require(1<=k<=6,"Cut size bound");seq=order(net);memo={x:{frozenset([x])} for x in net["inputs"]}
    for g in seq:
        candidates={frozenset([g["id"]])}
        for combo in product(*(sorted(memo[a],key=lambda c:tuple(sorted(c))) for a in g["args"])):
            C=frozenset().union(*combo)
            if len(C)<=k:candidates.add(C)
            require(len(candidates)<=2000,"Cut enumeration cap")
        # Drop supersets of existing smaller cuts, retain node's trivial cut.
        ordered=sorted(candidates,key=lambda x:(len(x),sorted(x)));minimal=[]
        for c in ordered:
            if not any(a<=c for a in minimal):minimal.append(c)
        memo[g["id"]]=set(minimal)
    require(node in memo,"Unknown output node")
    return result({"cut_count":len(memo[node])},cuts=[sorted(c) for c in sorted(memo[node],key=lambda x:(len(x),sorted(x)))])
@model("D07-F10","Buffer insertion fanout sizing","Balanced buffer-tree fanout with integer maximum children; leaf sink count and number of inserted buffers","cells",dict(sinks=8,max_fanout=2),dict(buffers=6,levels=3))
def buffer_tree(sinks: 'int',max_fanout: 'int') -> 'dict[str, _EDAAny]':
    require(1<=sinks<=100000 and 2<=max_fanout<=100,"Fanout tree bounds");n=sinks;buffers=0;levels=1
    while n>max_fanout:n=math.ceil(n/max_fanout);buffers+=n;levels+=1
    return result({"buffers":buffers,"levels":levels,"sinks":sinks})
@model("D07-F19","Physical-aware synthesis cost","Explicit weighted area, max path delay, wirelength and switching power of candidate designs","score",dict(area=2.,delay=3.,wirelength=4.,power=5.,weights=[1.,2.,.5,1.]),dict(cost=15.))
def cost(area: 'float',delay: 'float',wirelength: 'float',power: 'float',weights: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    nonnegative(area=area,delay=delay,wirelength=wirelength,power=power);require(len(weights)==4 and min(weights)>=0,"Cost weights")
    return result({"cost":sum(x*w for x,w in zip([area,delay,wirelength,power],weights))})
@model("D08-F02","LUT packing","Greedy bounded dual-output LUT packing when union of input pins fits site; each function consumes one of two outputs","LUT sites",dict(functions=[{"name":"f1","inputs":["a","b"]},{"name":"f2","inputs":["b","c"]},{"name":"f3","inputs":["d","e","f"]}],max_inputs=3),dict(sites=2))
def pack_lut(functions: 'list[_EDAAny]',max_inputs: 'int') -> 'dict[str, _EDAAny]':
    require(1<=max_inputs<=8 and 1<=len(functions)<=500,"LUT limit");sites=[];names=set()
    for f in functions:
        require(set(f)=={"name","inputs"} and f["name"] not in names and 1<=len(set(f["inputs"]))<=max_inputs,"Function input bound");names.add(f["name"])
        ins=set(f["inputs"]);selected=None
        for s in sites:
            if len(s["names"])<2 and len(s["inputs"]|ins)<=max_inputs:selected=s;break
        if selected is None:sites.append({"names":[f["name"]],"inputs":ins})
        else:selected["names"].append(f["name"]);selected["inputs"]|=ins
    return result({"sites":len(sites)},packing=[{"names":s["names"],"inputs":sorted(s["inputs"])} for s in sites])
@model("D08-F03","CLB clustering","Greedy placement of LUT resource blocks in abstract CLB with LUT and external unique input budgets","CLBs",dict(luts=[{"name":"a","inputs":["p","q"]},{"name":"b","inputs":["p","r"]},{"name":"c","inputs":["s","t"]}],luts_per_clb=2,pins_per_clb=3),dict(clbs=2))
def clb(luts: 'list[_EDAAny]',luts_per_clb: 'int',pins_per_clb: 'int') -> 'dict[str, _EDAAny]':
    require(1<=len(luts)<=1000 and 1<=luts_per_clb<=32 and 1<=pins_per_clb<=100,"CLB bounds");groups=[]
    for item in luts:
        pins=set(item["inputs"]);require(len(pins)<=pins_per_clb,"Single LUT exceeds CLB pins")
        group=next((g for g in groups if len(g["members"])<luts_per_clb and len(g["pins"]|pins)<=pins_per_clb),None)
        if group:group["members"].append(item["name"]);group["pins"]|=pins
        else:groups.append({"members":[item["name"]],"pins":pins})
    return result({"clbs":len(groups)},groups=[{"members":g["members"],"pins":sorted(g["pins"])} for g in groups])
@model("D08-F04","FPGA carry-chain mapping","Bitwise ripple adder mapped to abstract carry-chain slices of fixed maximum length; exact integer checks","binary",dict(width=8,a=173,b=89,carry_in=0,chain_length=4),dict(sum=6,carry_out=1,chains=2))
def carry_chain(width: 'int',a: 'int',b: 'int',carry_in: 'int',chain_length: 'int') -> 'dict[str, _EDAAny]':
    require(1<=width<=128 and 0<=a<2**width and 0<=b<2**width and carry_in in (0,1) and 1<=chain_length<=128,"Adder constraints")
    c=carry_in;s=0;bits=[]
    for i in range(width):
        x=(a>>i)&1;y=(b>>i)&1;z=x^y^c;s|=z<<i;c=(x&y)|(c&(x^y));bits.append({"bit":i,"sum":z,"carry":c})
    return result({"sum":s,"carry_out":c,"chains":math.ceil(width/chain_length)},bits=bits)
@model("D08-F05","DSP resource capacity","Abstract multiply width tiling into fixed native operand width DSP units; assumes full precision unsigned product, no hardware-specific packing","DSPs",dict(a_width=32,b_width=16,dsp_a=16,dsp_b=16),dict(dsp_count=2))
def dsp(a_width: 'int',b_width: 'int',dsp_a: 'int',dsp_b: 'int') -> 'dict[str, _EDAAny]':
    require(all(1<=x<=1024 for x in (a_width,b_width,dsp_a,dsp_b)),"Operand width bound")
    return result({"dsp_count":min(math.ceil(a_width/dsp_a)*math.ceil(b_width/dsp_b),math.ceil(a_width/dsp_b)*math.ceil(b_width/dsp_a))})
@model("D08-F06","Block RAM mapping","Choose least rectangular tiling from supplied supported BRAM width/depth modes; single memory, no vendor-specific special modes","BRAMs",dict(depth=1024,width=32,modes=[[512,36],[1024,18]]),dict(blocks=2))
def bram(depth: 'int',width: 'int',modes: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=depth<=2**24 and 1<=width<=4096 and 1<=len(modes)<=100 and all(len(m)==2 and min(m)>0 for m in modes),"BRAM bounds")
    b=min((math.ceil(depth/d)*math.ceil(width/w),d,w) for d,w in modes);return result({"blocks":b[0],"mode_depth":b[1],"mode_width":b[2]})
@model("D08-F09","FPGA pin assignment","Bipartite augmenting-path assignment against explicit per-signal allowed pins","pins",dict(signals={"a":["P1","P2"],"b":["P1"]}),dict(assigned=2))
def pin_assignment(signals: 'dict[str, _EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=len(signals)<=500 and all(1<=len(v)<=1000 for v in signals.values()),"Pin assignment bound");owner={}
    def assign(s: '_EDAAny',seen: '_EDAAny') -> 'bool':
        for p in signals[s]:
            if p in seen:continue
            seen.add(p)
            if p not in owner or assign(owner[p],seen):owner[p]=s;return True
        return False
    for s in signals:require(assign(s,set()),f"No complete pin assignment for {s}")
    return result({"assigned":len(owner)},mapping={s:p for p,s in owner.items()})
@model("D08-F13","FPGA weighted resource graph route","Dijkstra on directed resource arcs with explicit positive edge cost and blocked vertices","cost",dict(edges=[["a","b",1.],["b","c",1.],["a","c",5.]],source="a",sink="c",blocked=[]),dict(total_cost=2.))
def graph_route(edges: 'list[_EDAAny]',source: 'str',sink: 'str',blocked: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=len(edges)<=10000 and source not in blocked and sink not in blocked,"Route bounds");adj={};blk=set(blocked)
    for a,b,w in edges:
        positive(weight=w)
        if a not in blk and b not in blk:adj.setdefault(a,[]).append((b,w))
    q=[(0.,source)];d={source:0.};p={}
    while q:
        cost,u=heapq.heappop(q)
        if cost!=d[u]:continue
        if u==sink:
            path=[u]
            while u!=source:u=p[u];path.append(u)
            return result({"total_cost":cost},path=path[::-1])
        for v,w in adj.get(u,[]):
            if cost+w<d.get(v,math.inf):d[v]=cost+w;p[v]=u;heapq.heappush(q,(cost+w,v))
    raise ValidationError("No FPGA resource path")
@model("D16-F06","Bounded exhaustive finite-state model checking","Explicit-state breadth-first bounded reachability; not a SAT backend; returns shortest counterexample","states",dict(transitions={"A":["B"],"B":["C"],"C":["C"]},initial="A",bad=["C"],depth=2),dict(safe_within_bound=False,counterexample_depth=2))
def bounded(transitions: 'dict[str, _EDAAny]',initial: 'str',bad: 'list[_EDAAny]',depth: 'int') -> 'dict[str, _EDAAny]':
    require(initial in transitions and 0<=depth<=1000 and 1<=len(transitions)<=5000 and all(set(v)<=set(transitions) for v in transitions.values()),"Transition graph scope")
    q=deque([(initial,0)]);p={initial:None}
    while q:
        u,k=q.popleft()
        if u in bad:
            path=[u]
            while p[u] is not None:u=p[u];path.append(u)
            return result({"safe_within_bound":False,"counterexample_depth":k},counterexample=path[::-1])
        if k<depth:
            for v in transitions[u]:
                if v not in p:p[v]=u;q.append((v,k+1))
    return result({"safe_within_bound":True,"counterexample_depth":-1,"visited":len(p)})
@model("D16-F08","Finite-state invariant induction","Check initiation, consecution and safety against full supplied explicit finite graph; no SMT backend","boolean",dict(transitions={"A":["B"],"B":["A"],"C":["C"]},initial=["A"],invariant=["A","B"],bad=["C"]),dict(proven=True))
def inductive(transitions: 'dict[str, _EDAAny]',initial: 'list[_EDAAny]',invariant: 'list[_EDAAny]',bad: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    states=set(transitions);I=set(invariant);require(1<=len(states)<=5000 and I<=states and set(initial)<=states and set(bad)<=states and all(set(v)<=states for v in transitions.values()),"Graph bounds")
    initiation=set(initial)<=I;consecution=all(set(transitions[s])<=I for s in I);safe=not(I&set(bad))
    return result({"proven":initiation and consecution and safe,"initiation":initiation,"consecution":consecution,"safety":safe})
@model("D16-F11","Sequential equivalence finite Mealy machines","Reachability in product automaton for total identical symbol alphabet, checks transition outputs and returns counterexample","boolean",dict(left={"A":{"x":["B",0]},"B":{"x":["A",1]}},right={"q0":{"x":["q1",0]},"q1":{"x":["q0",1]}},initial_left="A",initial_right="q0",alphabet=["x"]),dict(equivalent=True,reachable_pairs=2))
def sequential_equiv(left: 'dict[str, _EDAAny]',right: 'dict[str, _EDAAny]',initial_left: 'str',initial_right: 'str',alphabet: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=len(left)*len(right)<=10000 and 1<=len(alphabet)<=100 and initial_left in left and initial_right in right,"Automaton bounds")
    q=deque([(initial_left,initial_right,[])]);seen={(initial_left,initial_right)}
    while q:
        a,b,path=q.popleft()
        for symbol in alphabet:
            require(symbol in left[a] and symbol in right[b] and len(left[a][symbol])==len(right[b][symbol])==2,"Non-total machine")
            x,out=left[a][symbol];y,other=right[b][symbol];require(x in left and y in right,"Unknown target")
            if out!=other:return result({"equivalent":False,"reachable_pairs":len(seen)},counterexample=path+[symbol])
            if (x,y) not in seen:seen.add((x,y));q.append((x,y,path+[symbol]))
    return result({"equivalent":True,"reachable_pairs":len(seen)})
