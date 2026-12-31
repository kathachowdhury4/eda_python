"""Checkpoint 049: exact digital logic, sequential analysis and architecture models.

All functions accept the existing family parameter schema; additional fields
are computed engineering results, not certification labels.
"""
from typing import Any as _EDAAny
from collections import Counter,defaultdict,deque,OrderedDict
from fractions import Fraction as F
from bisect import bisect_right
import json,math
from ..spec import require,result,positive,nonnegative
from ..digital import GATES,order

def _possible(op: '_EDAAny',a: '_EDAAny') -> 'set[_EDAAny]':
    # Set-valued Boolean abstract interpretation. Z at a gate input means
    # unresolved logic rather than an electrical drive-strength model.
    if op in ('BUF','NOT'):
        S=set(a[0])
        return {1-x for x in S} if op=='NOT' else S
    if op in ('AND','NAND'):
        S={int(all(x)) for x in ((min(s) for s in a),(max(s) for s in a))}
    elif op in ('OR','NOR'):
        S={int(any(x)) for x in ((min(s) for s in a),(max(s) for s in a))}
    else:
        S={0}
        for values in a:S={x^y for x in S for y in values}
    return {1-x for x in S} if op in ('NAND','NOR') else S

def logic4(op: '_EDAAny',values: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(op in GATES and all(x in ('0','1','X','Z') for x in values),'Invalid four-state logic')
    require(len(values)==1 if op in ('BUF','NOT') else 2<=len(values)<=32,'Invalid arity')
    a=[{int(x)} if x in ('0','1') else {0,1} for x in values];S=_possible(op,a)
    influence=[]
    for i,x in enumerate(values):
        if x in ('X','Z'):
            x0=_possible(op,a[:i]+[{0}]+a[i+1:]);x1=_possible(op,a[:i]+[{1}]+a[i+1:])
            # Boolean cofactors can each have the same possible set and
            # still be different functions (e.g. XOR with other unknowns).
            if op=='XOR':influential=True
            elif op in ('AND','NAND'):influential=all(1 in x for j,x in enumerate(a) if i!=j)
            elif op in ('OR','NOR'):influential=all(0 in x for j,x in enumerate(a) if i!=j)
            else:influential=True
            influence.append(dict(input=i,if_zero=sorted(x0),if_one=sorted(x1),influential=influential))
    return result(dict(output=str(next(iter(S))) if len(S)==1 else 'X'),possible_outputs=sorted(S),unknown_cofactors=influence)

def _state_analysis(initial: '_EDAAny',table: '_EDAAny',valid: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    require(len(table)<=1000 and sum(len(v) for v in table.values())<=100000,'State graph bound')
    seen={initial};q=deque([initial]);parents={initial:None};depth={initial:0};edges=[]
    while q:
        state=q.popleft()
        for e,target in table.get(state,{}).items():
            if target not in valid:continue
            edges.append([state,e,target])
            if target not in seen:seen.add(target);parents[target]=[state,e];depth[target]=depth[state]+1;q.append(target)
    return sorted(seen),parents,depth,edges

def fsm(initial: '_EDAAny',events: '_EDAAny',transitions: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(initial in transitions and len(events)<=10000,'Invalid initial state or events')
    reachable,parents,depth,edges=_state_analysis(initial,transitions,set(transitions));state=initial;path=[state];counts=Counter()
    for e in events:
        require(state in transitions and e in transitions[state],'Undefined transition');n=transitions[state][e];require(n in transitions,'Undefined state')
        counts[state,e,n]+=1;path.append(n);state=n
    uncovered=[edge for edge in edges if tuple(edge) not in counts]
    return result(dict(final_state=state,transition_coverage=len(counts)/len(edges) if edges else 1.),states=path,reachable_states=reachable,unreachable_states=sorted(set(transitions)-set(reachable)),shortest_predecessors=parents,shortest_depth=depth,transition_counts=[list(k)+[v] for k,v in sorted(counts.items())],uncovered_transitions=sorted(uncovered))

def moore(initial: '_EDAAny',symbols: '_EDAAny',table: '_EDAAny',outputs: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(initial in table and initial in outputs and len(symbols)<=10000,'Invalid state')
    reachable,_,_,_=_state_analysis(initial,table,set(outputs));q=initial;y=[outputs[q]];states=[q]
    for x in symbols:
        require(q in table and x in table[q],'Missing transition');q=table[q][x];require(q in outputs,'Unknown target state');y.append(outputs[q]);states.append(q)
    # Partition refinement on the reachable partial machine. The undefined
    # transition stays distinct from every defined target state.
    alphabet=sorted({e for s in reachable for e in table.get(s,{})})
    canonical=lambda x:json.dumps(x,sort_keys=True,separators=(',',':'))
    groups={}
    for s in reachable:groups.setdefault(canonical(outputs[s]),[]).append(s)
    P=sorted([sorted(v) for v in groups.values()])
    while True:
        idx={s:i for i,g in enumerate(P) for s in g};groups={}
        for s in reachable:
            sig=(idx[s],tuple(idx.get(table.get(s,{}).get(e),-1) for e in alphabet));groups.setdefault(sig,[]).append(s)
        Q=sorted(sorted(v) for v in groups.values())
        if Q==P:break
        P=Q
    mapping={s:i for i,g in enumerate(P) for s in g}
    quotient=[{'class':i,'output':outputs[g[0]],'transitions':{e:mapping[table.get(g[0],{})[e]] for e in alphabet if e in table.get(g[0],{}) and table[g[0]][e] in mapping}} for i,g in enumerate(P)]
    return result(dict(final_state=q,outputs=y,reachable_states=len(reachable),minimal_states=len(P)),state_trace=states,equivalence_classes=P,quotient=quotient)

def rtl(width: '_EDAAny',initial: '_EDAAny',inputs: '_EDAAny',enables: '_EDAAny',resets: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=width<=32 and len(inputs)==len(enables)==len(resets)<=10000,'RTL vector size mismatch')
    mask=(1<<width)-1;require(0<=initial<=mask and all(type(x)is int and 0<=x<=mask for x in inputs),'Input width mismatch');require(all(type(x)is bool for x in enables+resets),'Boolean control expected')
    state=initial;states=[state];carry=[];toggles=[];causes=[]
    for a,e,r in zip(inputs,enables,resets):
        total=state+a if e and not r else 0
        n=0 if r else total&mask if e else state
        carry.append(int(e and not r and total>mask));toggles.append((state^n).bit_count());causes.append('reset' if r else 'accumulate' if e else 'hold')
        state=n;states.append(n)
    return result(dict(final=state,overflow_cycles=sum(carry),register_bit_transitions=sum(toggles)),dict(cycle=list(range(len(states))),register=states,carry_out=carry,bit_transitions=toggles),cycle_actions=causes)

def datapath(width: '_EDAAny',a: '_EDAAny',b: '_EDAAny',c: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=width<=64 and all(type(x)is int and 0<=x<2**width for x in (a,b,c)),'Unsigned word width')
    mod=1<<width;sum_full=a+b;low=sum_full%mod
    # Explicit shift-and-add multiplier with per-bit partial products.
    partial=[[i,low<<i] for i in range(width) if c>>i&1];full=sum(v for _,v in partial)
    return result(dict(output=full%mod,add_carry=sum_full//mod,multiply_high=full//mod),graph=[['a','add'],['b','add'],['add','multiply'],['c','multiply']],node_values={'add':low,'multiply':full%mod},partial_products=partial,untruncated_product=full)

def reset_state(initial: '_EDAAny',data: '_EDAAny',reset: '_EDAAny',clock: '_EDAAny',asynchronous: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(data)==len(reset)==len(clock)<=10000 and all(type(x)is bool for x in reset+clock),'Event trace')
    q=initial;out=[];actions=[];missed=[];recovery=[]
    active=False
    for i,(v,r,c) in enumerate(zip(data,reset,clock)):
        if r and (asynchronous or c):q=0;actions.append('reset');active=True
        elif c:
            q=v;actions.append('sample')
            if active:recovery.append(i);active=False
        else:actions.append('hold')
        if r and not asynchronous and not c:missed.append(i)
        out.append(q)
    return result(dict(final=q,reset_value=out[1] if len(out)>1 else q),trace=out,actions=actions,unsampled_reset_indices=missed,first_data_sample_after_reset=recovery)

def tlm(arrivals: '_EDAAny',service: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(arrivals)==len(service)<=10000 and all(type(x)is int and x>=0 for x in arrivals) and all(type(x)is int and x>0 for x in service) and arrivals==sorted(arrivals),'Transaction trace')
    t=0;wait=[];end=[];starts=[];responses=[];queue=[];idle=[]
    for i,(a,s) in enumerate(zip(arrivals,service)):
        start=max(t,a);starts.append(start);wait.append(start-a);idle.append(start-t);queue.append(i+1-bisect_right(end,a));t=start+s;end.append(t);responses.append(t-a)
    return result(dict(final_cycle=t,total_wait=sum(wait),max_outstanding=max(queue),busy_cycles=sum(service),idle_cycles=sum(idle),utilization=sum(service)/t),dict(wait=wait,finish=end,start=starts,response=responses,outstanding_at_arrival=queue))

def noc(rows: '_EDAAny',cols: '_EDAAny',src: '_EDAAny',dst: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=rows<=100 and 1<=cols<=100,'Mesh range');require(len(src)==len(dst)==2 and all(type(x)is int for x in src+dst) and all(0<=p[0]<rows and 0<=p[1]<cols for p in (src,dst)),'Invalid endpoints')
    dx,dy=dst[0]-src[0],dst[1]-src[1]
    def route(axes: '_EDAAny') -> 'list[_EDAAny]':
        q=list(src);out=[q.copy()]
        for axis in axes:
            delta=dst[axis]-q[axis]
            for _ in range(abs(delta)):q[axis]+=1 if delta>0 else -1;out.append(q.copy())
        return out
    P=route((0,1));Q=route((1,0));n=abs(dx)+abs(dy)
    return result(dict(hops=n,shortest_path_count=math.comb(n,abs(dx)),edge_disjoint_dimension_order_paths=1 if n and (not dx or not dy) else 2 if n else 0),path=P,alternate_path=Q,links=[[P[i],P[i+1]] for i in range(n)])

def ring(nodes: 'int',src: 'int',dst: 'int',hop_ns: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(hop_ns=hop_ns);require(type(nodes)is int and type(src)is int and type(dst)is int and 2<=nodes<=4096 and 0<=src<nodes and 0<=dst<nodes,'Invalid ring')
    a=(dst-src)%nodes;b=(src-dst)%nodes
    paths=[]
    if a<=b:paths.append([(src+i)%nodes for i in range(a+1)])
    if b<=a and (src!=dst and nodes!=2):paths.append([(src-i)%nodes for i in range(b+1)])
    if not paths:paths=[[(src-i)%nodes for i in range(b+1)]]
    h=min(a,b)
    return result(dict(hops=h,latency_ns=float(F(hop_ns)*h)),shortest_paths=paths,clockwise_hops=a,counterclockwise_hops=b,path=paths[0])

def cache(addresses: '_EDAAny',line_bytes: '_EDAAny',sets: '_EDAAny',ways: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=line_bytes<=65536 and 1<=sets<=1024 and 1<=ways<=64 and 1<=len(addresses)<=20000 and all(type(x)is int and x>=0 for x in addresses),'Cache bounds')
    cache=[OrderedDict() for _ in range(sets)];shadow=OrderedDict();seen=set();events=[];count=Counter();evictions=0
    for a in addresses:
        b=a//line_bytes;line=cache[b%sets]
        if b in line:kind='hit';line.move_to_end(b)
        else:
            kind='compulsory' if b not in seen else 'conflict' if b in shadow else 'capacity';line[b]=None
            if len(line)>ways:line.popitem(last=False);evictions+=1
        if b in shadow:shadow.move_to_end(b)
        else:
            shadow[b]=None
            if len(shadow)>sets*ways:shadow.popitem(last=False)
        seen.add(b);events.append(kind);count[kind]+=1
    return result(dict(hits=count['hit'],misses=len(addresses)-count['hit'],hit_rate=count['hit']/len(addresses),compulsory_misses=count['compulsory'],capacity_misses=count['capacity'],conflict_misses=count['conflict'],evictions=evictions),miss_classification=events)

def msi(events: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(events)<=10000,'Trace limit')
    state=['I','I'];invalid=0;trace=[];bus=[];dirty=[]
    for i,(x,op) in enumerate(events):
        require(type(x)is int and x in (0,1) and op in ('R','W'),'Event');y=1-x;old=state[x];peer=state[y]
        if op=='R':
            cmd='BusRd' if old=='I' else 'Hit'
            if old=='I':
                state[x]='S'
                if peer=='M':dirty.append(i);state[y]='S'
        else:
            cmd='Hit' if old=='M' else 'BusUpgr' if old=='S' else 'BusRdX'
            if peer!='I':invalid+=1
            if peer=='M':dirty.append(i)
            state[x]='M';state[y]='I'
        require(not ('M' in state and state.count('I')!=1),'Coherence invariant')
        trace.append(''.join(state));bus.append(cmd)
    return result(dict(invalidations=invalid,final_state=''.join(state),bus_transactions=sum(x!='Hit' for x in bus),dirty_peer_transfers=len(dirty)),trace=trace,bus_events=bus,dirty_transfer_indices=dirty)

def dram(arrivals: '_EDAAny',rows: '_EDAAny',hit: '_EDAAny',miss: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(arrivals)==len(rows)<=10000 and arrivals==sorted(arrivals) and min(arrivals)>=0 and min(rows)>=0 and all(type(x)is int for x in arrivals+rows),'DRAM trace');positive(hit=hit,miss=miss)
    end=[];starts=[];types=[];wait=[];service=[];q=0;old=None
    for a,row in zip(arrivals,rows):
        kind='closed' if old is None else 'hit' if old==row else 'conflict';t=max(q,a);l=hit if kind=='hit' else miss;q=t+l;starts.append(t);end.append(q);types.append(kind);wait.append(t-a);service.append(l);old=row
    return result(dict(finish=q,row_hits=types.count('hit'),row_conflicts=types.count('conflict'),closed_row_accesses=types.count('closed'),total_wait=sum(wait),busy_cycles=sum(service)),end=end,start=starts,wait=wait,access_kind=types,service=service)

def roofline(peak_ops: '_EDAAny',bandwidth: '_EDAAny',intensity: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(peak_ops=peak_ops,bandwidth=bandwidth);nonnegative(intensity=intensity)
    P,B,I=map(F,(peak_ops,bandwidth,intensity));M=B*I;actual=min(P,M);cross=P/B
    try:threshold=float(cross)
    except OverflowError:threshold=None
    return result(dict(attainable_ops=float(actual),compute_utilization=float(actual/P),bottleneck='balanced' if M==P else 'memory' if M<P else 'compute'),break_even_intensity=threshold,log10_break_even=math.log10(peak_ops)-math.log10(bandwidth),intensity_derivative=bandwidth if M<P else 0. if M>P else None)

def factor(terms: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(terms)==2 and all(len(t)>=2 and all(isinstance(x,str) and x.isidentifier() for x in t) for t in terms),'Product terms')
    A,B=map(set,terms);common=A&B;L=A-common;R=B-common
    def conj(s: '_EDAAny') -> '_EDAAny':return {'and':sorted(s)} if len(s)>1 else next(iter(s)) if s else True
    if not L or not R:expr=conj(common);gates=max(0,len(common)-1)
    elif common:
        expr={'and':[conj(common),{'or':[conj(L),conj(R)]}]};gates=max(0,len(common)-1)+max(0,len(L)-1)+max(0,len(R)-1)+2
    else:expr={'or':[conj(A),conj(B)]};gates=len(A)+len(B)-1
    base=len(A)+len(B)-1
    return result(dict(factored=bool(common),common=' & '.join(sorted(common)),two_input_gates_before=base,two_input_gates_after=gates,gates_saved=base-gates),residual=[sorted(L),sorted(R)],expression_tree=expr)

def gate_clock(enables: '_EDAAny',stable_before_edge: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(enables)==len(stable_before_edge)<=10000 and all(type(x)is bool for x in enables+stable_before_edge),'Enable trace')
    ok=all(stable_before_edge);unstable=[i for i,s in enumerate(stable_before_edge) if not s]
    # Per-cycle bypass policy: assume an independently glitch-free bypass
    # mechanism, not a claim that combinational clock gating is safe.
    bypass=[e or not s for e,s in zip(enables,stable_before_edge)]
    windows=[];start=None
    for i,s in enumerate(stable_before_edge+[False]):
        if s and start is None:start=i
        elif not s and start is not None:windows.append([start,i]);start=None
    return result(dict(eligible=ok,saved_edges=enables.count(False) if ok else 0,conditional_bypass_saved=bypass.count(False)),unstable_cycles=unstable,stable_windows=windows,conditional_edge_pass=bypass)

def isolate(operands: '_EDAAny',active: '_EDAAny',width: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=width<=64 and 1<=len(operands)==len(active)<=10000 and all(type(x)is int and 0<=x<2**width for x in operands) and all(type(x)is bool for x in active),'Operand trace')
    def toggles(values: '_EDAAny') -> '_EDAAny':return sum((a^b).bit_count() for a,b in zip(values,values[1:]))
    g=[x if e else 0 for x,e in zip(operands,active)];first=next((x for x,e in zip(operands,active) if e),0);q=first;alternative=[]
    for x,e in zip(operands,active):
        if e:q=x
        alternative.append(q)
    return result(dict(isolated_toggles=toggles(g),original_toggles=toggles(operands),dont_care_hold_toggles=toggles(alternative)),gated=g,minimum_toggle_inactive_hold=alternative)

def cost(area: '_EDAAny',delay: '_EDAAny',wirelength: '_EDAAny',power: '_EDAAny',weights: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(area=area,delay=delay,wirelength=wirelength,power=power);require(len(weights)==4 and min(weights)>=0,'Cost weights')
    v=list(map(F,[area,delay,wirelength,power]));w=list(map(F,weights));c=[a*b for a,b in zip(v,w)];total=sum(c,F(0))
    return result(dict(cost=float(total)),weighted_contributions=list(map(float,c)),relative_contributions=[float(x/total) if total else 0. for x in c],gradient_wrt_metrics=weights,gradient_wrt_weights=[area,delay,wirelength,power])
