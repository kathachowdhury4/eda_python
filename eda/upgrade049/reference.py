"""Independent verification of checkpoint 049 expanded capabilities.

The new admission clauses require the additional computed functionality as
well as the pre-existing principal output. This is an expanded bounded
functional comparison, not a claim that a correct legacy result was wrong.
"""
from typing import Any as _EDAAny
from collections import Counter,deque,defaultdict
from decimal import Decimal,localcontext
from fractions import Fraction as F
from itertools import product
import math,heapq,json
from ..models import MODELS
from ..digital import GATES,order,NET
from . import digital as a,design as b

def d(x: '_EDAAny') -> '_EDAAny':return Decimal.from_float(x) if type(x)is float else Decimal(x)
def _truth(op: '_EDAAny',values: '_EDAAny') -> 'set[_EDAAny]':
    # Independent truth-table/cofactor formulation, without exponential
    # expansion for a 32-input gate.
    U=[i for i,v in enumerate(values) if v in ('X','Z')]
    if len(U)<=12:
        z=set()
        for bits in product((0,1),repeat=len(U)):
            q=list(values)
            for i,v in zip(U,bits):q[i]=v
            z.add(int(GATES[op](list(map(int,q)))))
        return z
    if op=='XOR':return {0,1}
    if op in ('AND','NAND') and '0' in values:return {int(op=='NAND')}
    if op in ('OR','NOR') and '1' in values:return {int(op=='OR')}
    return {0,1}

def _reach(initial: '_EDAAny',table: '_EDAAny',valid: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    # Reachability by repeated layer closure, not the candidate's predecessor BFS.
    dist={initial:0};front={initial};step=0
    while front:
        step+=1;front={v for s in front for v in table.get(s,{}).values() if v in valid and v not in dist}
        dist.update({s:step for s in front})
    return dist

def _heap_cache(addresses: '_EDAAny',line_bytes: '_EDAAny',sets: '_EDAAny',ways: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    # Independently simulate both LRU structures via timestamp minima.
    slots=[{} for _ in range(sets)];shadow={};heap=[];seen=set();out=[];evict=0
    for i,addr in enumerate(addresses):
        n=addr//line_bytes;L=slots[n%sets]
        if n in L:kind='hit'
        else:
            kind='compulsory' if n not in seen else 'conflict' if n in shadow else 'capacity'
            if len(L)>=ways:del L[min(L,key=L.get)];evict+=1
        L[n]=i
        if n not in shadow and len(shadow)>=sets*ways:
            while heap:
                stamp,key=heapq.heappop(heap)
                if shadow.get(key)==stamp:del shadow[key];break
        shadow[n]=i;heapq.heappush(heap,(i,n));seen.add(n);out.append(kind)
    return out,evict

def _event_reference(net: '_EDAAny',delays: '_EDAAny',events: '_EDAAny') -> 'tuple[_EDAAny, ...] | None':
    # Actual global event queue simulation with full waveform recording.
    gates=order(net);by={g['id']:g for g in gates};fan=defaultdict(set);names=net['inputs']+list(by)
    for g in gates:
        for arg in g['args']:fan[arg].add(g['id'])
    q=[];serial=0
    for e in events:heapq.heappush(q,(e['time'],serial,e['signal'],e['value']));serial+=1
    val=dict.fromkeys(names,'X');wave={k:[] for k in names};counts=Counter();processed=0
    while q:
        t=q[0][0];changed=set()
        while q and q[0][0]==t:
            _,_,name,v=heapq.heappop(q);processed+=1
            if val[name]!=v:val[name]=v;wave[name].append([t,v]);changed|=fan[name]
        for name in sorted(changed):
            g=by[name];S=_truth(g['op'],[val[x] for x in g['args']]);v=str(next(iter(S))) if len(S)==1 else 'X'
            counts[name]+=1;heapq.heappush(q,(t+delays[name],serial,name,v));serial+=1
        if processed>100000:return None
    return wave,counts,processed

def certify(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]') -> '_EDAAny':
    m=o['metrics']
    handler = _REFERENCE_STRATEGIES.get(fid)
    if handler is not None:
        return handler(fid, p, o, m)
    with localcontext() as ctx:
        ctx.prec=1100
        if fid=='D06-F14':
            P,B,I=map(d,(p['peak_ops'],p['bandwidth'],p['intensity']));M=B*I;value=min(P,M)
            threshold=float(P/B);threshold=threshold if math.isfinite(threshold) else None
            return m['attainable_ops']==float(value) and m.get('compute_utilization')==float(value/P) and m.get('bottleneck')==('memory' if M<P else 'compute' if M>P else 'balanced') and o.get('break_even_intensity')==threshold and math.isclose(o.get('log10_break_even',math.inf),float((P/B).log10()),rel_tol=1e-12,abs_tol=1e-12) and o.get('intensity_derivative')==(p['bandwidth'] if M<P else 0. if M>P else None)
        if fid=='D07-F19':
            vals=[p[k] for k in ('area','delay','wirelength','power')];z=[d(x)*d(w) for x,w in zip(vals,p['weights'])];T=sum(z)
            return m['cost']==float(T) and o.get('weighted_contributions')==list(map(float,z)) and o.get('relative_contributions')==[float(v/T) if T else 0. for v in z] and o.get('gradient_wrt_metrics')==p['weights'] and o.get('gradient_wrt_weights')==vals
    raise KeyError(fid)

EVENT_NET={'inputs':['a','b','c'],'gates':[{'id':'g','op':'XOR','args':['a','b']},{'id':'y','op':'NAND','args':['g','c']}],'outputs':['y']}
D={
'D05-F10':(a.logic4,dict(op='XOR',values=['X','Z','1']),'Four-state Boolean cofactor and unknown-influence analysis'),
'D05-F12':(a.fsm,dict(initial='A',events=['x','x','x'],transitions={'A':{'x':'B','y':'C'},'B':{'x':'A'},'C':{'x':'B'},'D':{'x':'D'}}),'Reachability, shortest state witnesses and transition coverage'),
'D05-F14':(a.moore,dict(initial='A',symbols=['x','y','x'],table={'A':{'x':'B','y':'C'},'B':{'x':'C','y':'A'},'C':{'x':'B','y':'A'}},outputs={'A':0,'B':1,'C':1}),'Reachable Moore quotient and minimum state equivalence'),
'D05-F15':(a.rtl,dict(width=4,initial=15,inputs=[1,15,2,0],enables=[True,True,False,True],resets=[False,False,False,True]),'Exact accumulator overflow, control trace and activity'),
'D05-F16':(a.datapath,dict(width=64,a=2**63,b=2**63-1,c=2**64-1),'Fixed-width arithmetic graph with explicit partial products and carry'),
'D05-F18':(a.reset_state,dict(initial=7,data=[1,2,3,4],reset=[True,True,False,False],clock=[False,True,False,True],asynchronous=False),'Reset priority, missed assertion and recovery-cycle analysis'),
'D06-F01':(a.tlm,dict(arrivals=[0,0,1,2,12],service=[3,3,1,2,1]),'FCFS queue occupancy, latency and server utilization'),
'D06-F04':(a.noc,dict(rows=100,cols=100,src=[0,99],dst=[99,0]),'Shortest-path multiplicity and dimension-order route diversity'),
'D06-F05':(a.ring,dict(nodes=10,src=2,dst=7,hop_ns=.1),'Exact bidirectional ring route selection, including ties'),
'D06-F11':(a.cache,dict(addresses=[0,1,2,0,4,1,6,0,2,7,0],line_bytes=1,sets=2,ways=2),'Three-C cache miss classification using fully associative shadow LRU'),
'D06-F12':(a.msi,dict(events=[[0,'W'],[1,'R'],[1,'W'],[0,'W'],[0,'R']]),'MSI bus transaction and dirty-peer transfer analysis'),
'D06-F13':(a.dram,dict(arrivals=[0,0,1,7],rows=[0,1,1,0],hit=1,miss=5),'Open-row queue schedule and row-conflict accounting'),
'D06-F14':(a.roofline,dict(peak_ops=1e150,bandwidth=1e-300,intensity=1e150),'Roofline transition, utilization and local intensity sensitivity'),
'D07-F05':(a.factor,dict(terms=[['a','b'],['a','b','c']]),'Boolean absorption and minimized factored gate representation'),
'D07-F15':(a.gate_clock,dict(enables=[False,False,True,False],stable_before_edge=[True,False,True,True]),'Stable gating windows and safe-bypass conditional policy'),
'D07-F16':(a.isolate,dict(operands=[15,0,0,15,0],active=[True,False,False,True,False],width=4),'Optimal inactive-hold switching reduction versus zero isolation'),
'D07-F19':(a.cost,dict(area=1e16,delay=1.,wirelength=1.,power=1.,weights=[1.,1.,1.,1.]),'Exact physical cost contributions and analytic sensitivities'),
'D08-F04':(b.carry_chain,dict(width=64,a=2**64-1,b=1,carry_in=0,chain_length=7),'Segment-level carry generate/propagate and exact slice mapping'),
'D08-F07':(b.lut_ram,dict(depth=130,width=17,lut_depth=64),'Distributed-memory bank mapping, address decomposition and waste'),
'D08-F12':(b.fpga_place,dict(anchors=[[1e16,0.],[0.,0.]],sites=[[0.,1.],[1e16,2.],[0.,2.]],weights=[1.,1.]),'Exact integer primal-dual timing-weighted FPGA assignment'),
'D08-F14':(b.partition_reuse,dict(previous={'A':'x','B':'y','D':'z'},current={'A':'x','B':'q','C':'r'}),'Incremental build, reuse, invalidation and retirement plan'),
'D09-F01':(b.floorplan,dict(a=[2.,10.],b=[5.,3.],direction='horizontal'),'Exact two-cut floorplan utilization and area-optimal alternative'),
'D16-F01':(b.eventsim,dict(net=EVENT_NET,delays={'g':2,'y':1},events=[dict(time=0,signal='a',value='1'),dict(time=0,signal='b',value='0'),dict(time=0,signal='c',value='1'),dict(time=2,signal='b',value='1'),dict(time=3,signal='a',value='0')]),'Topological transport-delay waveform propagation with internal traces'),
'D16-F04':(b.cover,dict(bins=['a','b','c'],observed=['a','a','x','b']),'Per-bin coverage statistics and out-of-schema observation audit'),
'D16-F12':(b.cdc,dict(crossings=[['a','b',0],['a','b',1],['b','a',2],['b','b',0]]),'Per-domain CDC crossing aggregation and minimum stage repair plan'),
'D16-F13':(b.rdc,dict(crossings=[['a','b',False],['a','b',True],['b','a',False],['a','a',False]]),'Per-domain RDC crossing aggregation and deassertion repairs'),
'D16-F18':(b.scan,dict(flops=[f'q{i}' for i in range(17)],chains=4),'Explicit balanced scan connectivity and shift cycle budget'),
}


def _certify_d05_f10(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> 'bool':
    V=p['values'];op=p['op'];S=_truth(op,V)
    if m['output']!=(str(next(iter(S))) if len(S)==1 else 'X') or o.get('possible_outputs')!=sorted(S):return False
    expected=[]
    for i,v in enumerate(V):
        if v not in ('X','Z'):continue
        Z=_truth(op,V[:i]+['0']+V[i+1:]);O=_truth(op,V[:i]+['1']+V[i+1:])
        influential=not ('0' in V and op in ('AND','NAND') or '1' in V and op in ('OR','NOR'))
        expected.append(dict(input=i,if_zero=sorted(Z),if_one=sorted(O),influential=influential))
    return o.get('unknown_cofactors')==expected


def _certify_d05_f12(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    T=p['transitions'];initial=p['initial'];dist=_reach(initial,T,set(T));q=initial;path=[q];counts=Counter()
    for e in p['events']:n=T[q][e];counts[q,e,n]+=1;q=n;path.append(q)
    edges={(s,e,v) for s in dist for e,v in T[s].items() if v in T};pred=o.get('shortest_predecessors')
    if pred is None or set(pred)!=set(dist) or pred[initial] is not None:return False
    for n in dist:
        if n==initial:continue
        s,e=pred[n]
        if dist[s]+1!=dist[n] or T[s][e]!=n:return False
    return m['final_state']==q and o['states']==path and o.get('reachable_states')==sorted(dist) and o.get('unreachable_states')==sorted(set(T)-set(dist)) and o.get('shortest_depth')==dist and o.get('transition_counts')==[list(k)+[v] for k,v in sorted(counts.items())] and o.get('uncovered_transitions')==[list(x) for x in sorted(edges-set(counts))] and math.isclose(m.get('transition_coverage',-1),len(counts)/len(edges) if edges else 1.)


def _certify_d05_f14(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    T=p['table'];O=p['outputs'];initial=p['initial'];dist=_reach(initial,T,set(O));q=initial;y=[O[q]];path=[q]
    for e in p['symbols']:q=T[q][e];y.append(O[q]);path.append(q)
    classes=o.get('equivalence_classes')
    if not classes:return False
    state=sorted(dist);index={s:i for i,s in enumerate(state)};alphabet=sorted({e for s in state for e in T.get(s,{})})
    # Independently derive minimal equivalence via pair-distinguishability
    # for small graphs; use iterative signatures for larger inputs.
    if len(state)<=120:
        distinguish={(u,v) for i,u in enumerate(state) for v in state[i+1:] if O[u]!=O[v]}
        while True:
            plus=set()
            for i,u in enumerate(state):
                for v in state[i+1:]:
                    if (u,v) in distinguish:continue
                    for e in alphabet:
                        x=T.get(u,{}).get(e);z=T.get(v,{}).get(e);x=x if x in index else None;z=z if z in index else None
                        if (x is None)!=(z is None) or (x is not None and z is not None and tuple(sorted((x,z))) in distinguish):plus.add((u,v));break
            if not plus:break
            distinguish|=plus
        mapping={s:i for i,g in enumerate(classes) for s in g}
        if set(mapping)!=set(state) or any((mapping[u]!=mapping[v])!=((u,v) in distinguish) for i,u in enumerate(state) for v in state[i+1:]):return False
    else:
        color={s:json.dumps(O[s],sort_keys=True) for s in state}
        for _ in state:
            signatures={s:(color[s],tuple(color.get(T.get(s,{}).get(e),-1) for e in alphabet)) for s in state};lookup={};new={s:lookup.setdefault(sig,len(lookup)) for s,sig in signatures.items()}
            if len(set(new.values()))==len(set(color.values())):color=new;break
            color=new
        expected={frozenset(s for s in state if color[s]==v) for v in color.values()}
        if expected!={frozenset(g) for g in classes}:return False
    mapping={s:i for i,g in enumerate(classes) for s in g};quotient=o.get('quotient')
    if len(mapping)!=sum(map(len,classes)) or not quotient or len(quotient)!=len(classes):return False
    for i,g in enumerate(classes):
        Q=quotient[i];t={e:mapping[v] for e,v in T.get(g[0],{}).items() if v in mapping}
        if Q!=dict(class_=i,output=O[g[0]],transitions=t) and Q!={'class':i,'output':O[g[0]],'transitions':t}:return False
    return m['final_state']==q and m['outputs']==y and o.get('state_trace')==path and m.get('reachable_states')==len(state) and m.get('minimal_states')==len(classes)


def _certify_d05_f15(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    n=1<<p['width'];old=p['initial'];y=[old];carry=[];toggle=[];actions=[]
    for x,e,r in zip(p['inputs'],p['enables'],p['resets']):
        if r:new=0;c=0;action='reset'
        elif e:c,new=divmod(old+x,n);action='accumulate'
        else:new=old;c=0;action='hold'
        y.append(new);carry.append(c);toggle.append(sum(a!=b for a,b in zip(format(old,f"0{p['width']}b"),format(new,f"0{p['width']}b"))));actions.append(action);old=new
    return m['final']==y[-1] and o['series']['register']==y and o['series'].get('carry_out')==carry and o['series'].get('bit_transitions')==toggle and o.get('cycle_actions')==actions and m.get('overflow_cycles')==sum(carry) and m.get('register_bit_transitions')==sum(toggle)


def _certify_d05_f16(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    n=2**p['width'];carry,x=divmod(p['a']+p['b'],n);hi,y=divmod(x*p['c'],n);parts=o.get('partial_products')
    return parts is not None and m==dict(output=y,add_carry=carry,multiply_high=hi) and o['node_values']==dict(add=x,multiply=y) and parts==[[i,x*2**i] for i in range(p['width']) if p['c']//2**i%2] and o.get('untruncated_product')==x*p['c']


def _certify_d05_f18(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    trace=MODELS[fid].solver(**p)['trace'];actions=[];miss=[];release=[];last_reset=-1
    for i,(r,c) in enumerate(zip(p['reset'],p['clock'])):
        event='reset' if r and (c or p['asynchronous']) else 'sample' if c else 'hold';actions.append(event)
        if event=='reset':last_reset=i
        if event=='sample' and last_reset>=0:release.append(i);last_reset=-1
        if r and not c and not p['asynchronous']:miss.append(i)
    return o['trace']==trace and m['final']==trace[-1] and m['reset_value']==trace[min(1,len(trace)-1)] and o.get('actions')==actions and o.get('unsampled_reset_indices')==miss and o.get('first_data_sample_after_reset')==release


def _certify_d06_f01(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    arr=p['arrivals'];svc=p['service'];ends=[];starts=[];Q=[]
    completed=0
    for i,a0 in enumerate(arr):
        while completed<len(ends) and ends[completed]<=a0:completed+=1
        Q.append(i+1-completed);t=max(a0,ends[-1] if ends else 0);starts.append(t);ends.append(t+svc[i])
    wait=[s-a for s,a in zip(starts,arr)];response=[t-a for t,a in zip(ends,arr)];series=o['series']
    return m['final_cycle']==ends[-1] and m['total_wait']==sum(wait) and m.get('max_outstanding')==max(Q) and m.get('busy_cycles')==sum(svc) and m.get('idle_cycles')==ends[-1]-sum(svc) and math.isclose(m.get('utilization',-1),sum(svc)/ends[-1]) and series.get('start')==starts and series['finish']==ends and series['wait']==wait and series.get('response')==response and series.get('outstanding_at_arrival')==Q


def _certify_d06_f04(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    src,dst=p['src'],p['dst'];dx,dy=[abs(x-y) for x,y in zip(src,dst)];N=dx+dy
    def valid(path: '_EDAAny') -> '_EDAAny':return path is not None and path[0]==src and path[-1]==dst and len(path)==N+1 and all(0<=x<p['rows'] and 0<=y<p['cols'] for x,y in path) and all(sum(abs(x-y) for x,y in zip(u,v))==1 for u,v in zip(path,path[1:]))
    if not valid(o['path']) or not valid(o.get('alternate_path')):return False
    P=o['path'];Q=o['alternate_path'];E=lambda L:{tuple(sorted((tuple(a),tuple(b)))) for a,b in zip(L,L[1:])}
    disjoint=0 if N==0 else 1 if E(P)&E(Q) else 2
    return m['hops']==N and m.get('shortest_path_count')==math.factorial(N)//(math.factorial(dx)*math.factorial(dy)) and m.get('edge_disjoint_dimension_order_paths')==disjoint and o.get('links')==[[a,b] for a,b in zip(P,P[1:])]


def _certify_d06_f05(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    N=p['nodes'];s,t=p['src'],p['dst'];cw=(t-s)%N;cc=(s-t)%N;h=min(cw,cc);paths=[]
    for step in (1,-1):
        P=[(s+i*step)%N for i in range(h+1)]
        if P[-1]==t and P not in paths:paths.append(P)
    return m['hops']==h and m['latency_ns']==float(F(p['hop_ns'])*h) and o.get('shortest_paths')==paths and o.get('clockwise_hops')==cw and o.get('counterclockwise_hops')==cc and o.get('path')==paths[0]


def _certify_d06_f11(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    ev,evict=_heap_cache(**p);C=Counter(ev)
    return m['hits']==C['hit'] and m['misses']==len(ev)-C['hit'] and m['hit_rate']==C['hit']/len(ev) and m.get('compulsory_misses')==C['compulsory'] and m.get('conflict_misses')==C['conflict'] and m.get('capacity_misses')==C['capacity'] and m.get('evictions')==evict and o.get('miss_classification')==ev


def _certify_d06_f12(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    state='II';trace=[];bus=[];dirty=[];inv=0
    for i,(x,op) in enumerate(p['events']):
        pair=list(state);s=pair[x];peer=pair[1-x]
        if op=='R':
            bus.append('BusRd' if s=='I' else 'Hit')
            if s=='I':pair[x]='S';pair[1-x]='S' if peer=='M' else peer
            if s=='I' and peer=='M':dirty.append(i)
        else:
            bus.append({'I':'BusRdX','S':'BusUpgr','M':'Hit'}[s]);pair[x]='M';pair[1-x]='I';inv+=peer!='I'
            if peer=='M':dirty.append(i)
        state=''.join(pair);trace.append(state)
    return o['trace']==trace and m['invalidations']==inv and m['final_state']==state and m.get('bus_transactions')==len(bus)-bus.count('Hit') and m.get('dirty_peer_transfers')==len(dirty) and o.get('bus_events')==bus and o.get('dirty_transfer_indices')==dirty


def _certify_d06_f13(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    A,R=p['arrivals'],p['rows'];types=['closed']+['hit' if a==b else 'conflict' for a,b in zip(R,R[1:])];svc=[p['hit'] if x=='hit' else p['miss'] for x in types];end=[];start=[]
    for t,s in zip(A,svc):start.append(max(t,end[-1] if end else 0));end.append(start[-1]+s)
    wait=[s-a for s,a in zip(start,A)]
    return m['finish']==end[-1] and m['row_hits']==types.count('hit') and m.get('row_conflicts')==types.count('conflict') and m.get('closed_row_accesses')==1 and m.get('total_wait')==sum(wait) and m.get('busy_cycles')==sum(svc) and o.get('start')==start and o['end']==end and o.get('wait')==wait and o.get('access_kind')==types and o.get('service')==svc


def _certify_d07_f05(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    A,B=map(set,p['terms']);common=A&B;expr=o.get('expression_tree')
    if expr is None:return False
    def expand(x: '_EDAAny') -> '_EDAAny':
        if x is True:return {frozenset()}
        if isinstance(x,str):return {frozenset([x])}
        op,items=next(iter(x.items()));sets=[expand(v) for v in items]
        if op=='or':return set.union(set(),*sets)
        out={frozenset()}
        for T in sets:out={u|v for u in out for v in T}
        return out
    def absorb(S: '_EDAAny') -> 'set[_EDAAny]':return {u for u in S if not any(v<u for v in S)}
    def gates(x: '_EDAAny') -> '_EDAAny':
        if x is True or isinstance(x,str):return 0
        op,items=next(iter(x.items()));return len(items)-1+sum(map(gates,items))
    base=len(A)+len(B)-1;count=gates(expr)
    return absorb(expand(expr))==absorb({frozenset(A),frozenset(B)}) and m['factored']==bool(common) and m['common']==' & '.join(sorted(common)) and o['residual']==[sorted(A-common),sorted(B-common)] and m.get('two_input_gates_before')==base and m.get('two_input_gates_after')==count and m.get('gates_saved')==base-count


def _certify_d07_f15(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    E,S=p['enables'],p['stable_before_edge'];unstable=[i for i,x in enumerate(S) if not x];passes=[bool(e or not s) for e,s in zip(E,S)]
    windows=[];i=0
    while i<len(S):
        if not S[i]:i+=1;continue
        j=i
        while j<len(S) and S[j]:j+=1
        windows.append([i,j]);i=j
    return m['eligible']==(not unstable) and m['saved_edges']==(E.count(False) if not unstable else 0) and m.get('conditional_bypass_saved')==passes.count(False) and o.get('unstable_cycles')==unstable and o.get('stable_windows')==windows and o.get('conditional_edge_pass')==passes


def _certify_d07_f16(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    O,E=p['operands'],p['active'];g=[v*int(e) for v,e in zip(O,E)];alt=o.get('minimum_toggle_inactive_hold');fixed=[v for v,e in zip(O,E) if e]
    if alt is None or len(alt)!=len(O) or any(e and u!=v for u,v,e in zip(alt,O,E)):return False
    toggles=lambda x:sum((a^b).bit_count() for a,b in zip(x,x[1:]))
    # Triangle inequality in Hamming metric proves the lower bound
    # for arbitrary values at inactive samples.
    return o['gated']==g and m['isolated_toggles']==toggles(g) and m['original_toggles']==toggles(O) and m.get('dont_care_hold_toggles')==toggles(alt)==toggles(fixed)


def _certify_d08_f04(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    A,B,c,w=p['a'],p['b'],p['carry_in'],p['width'];bits=o['bits'];seg=o.get('chain_segments');s=(A+B+c)%(1<<w)
    if seg is None or len(bits)!=w or m['sum']!=s or m['carry_out']!=(A+B+c)>>w:return False
    for i,row in enumerate(bits):
        mask=(1<<(i+1))-1
        if row!=dict(bit=i,sum=(s>>i)&1,carry=((A&mask)+(B&mask)+c)>>(i+1)):return False
    k=p['chain_length'];expected=[]
    for i in range(0,w,k):
        n=min(k,w-i);mask=(1<<n)-1;x=(A>>i)&mask;y=(B>>i)&mask;inc=c if i==0 else bits[i-1]['carry'];expected.append(dict(first_bit=i,width=n,generate=int(x+y>=1<<n),propagate=int((x^y)==mask),carry_in=inc,carry_out=bits[i+n-1]['carry']))
    return seg==expected and m['chains']==len(expected)


def _certify_d08_f07(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    D,W,L=p['depth'],p['width'],p['lut_depth'];n=math.ceil(D/L);g=o.get('bank_layout')
    if not g:return False
    return m['luts']==n*W and m.get('unused_bit_capacity')==n*W*L-D*W and m.get('address_mux_levels')==(n-1).bit_length() and g==dict(banks=n,full_bank_depth=L,last_bank_depth=D-(n-1)*L,luts_per_bank=W,address_bits=(D-1).bit_length(),bank_select_bits=(n-1).bit_length(),in_bank_address_bits=(L-1).bit_length())


def _certify_d08_f12(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    A,S,W=p['anchors'],p['sites'],p['weights'];k=o['assignment'];cert=o.get('primal_dual_certificate')
    if not cert or sorted(set(k))!=sorted(k) or len(k)!=len(A) or any(not 0<=i<len(S) for i in k):return False
    den=int(cert['denominator']);u=[F(int(v),den) for v in cert['row_potential']];v=[F(int(x),den) for x in cert['column_potential']]
    if den<=0 or len(u)!=len(A) or len(v)!=len(S) or max(v)>0:return False
    total=F(0)
    for i,(x,y) in enumerate(A):
        for j,(a0,b0) in enumerate(S):
            z=(abs(F(x)-F(a0))+abs(F(y)-F(b0)))*F(W[i])
            if u[i]+v[j]>z:return False
            if j==k[i]:
                if u[i]+v[j]!=z:return False
                total+=z
    return total==sum(u)+sum(v)==F(int(cert['objective_numerator']),den) and m['cost']==float(total) and m['assigned']==len(A) and o['positions']==[S[j] for j in k]


def _certify_d08_f14(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    A,B=p['previous'],p['current'];same=[x for x in B if x in A and A[x]==B[x]];new=set(B)-set(A);removed=set(A)-set(B);modified=set(A)&set(B)-set(same)
    expected={x:'reuse' for x in same}|{x:'rebuild_modified' for x in modified}|{x:'build_new' for x in new}|{x:'retire' for x in removed}
    actions=o.get('actions')
    return actions is not None and len(actions)==len(expected) and {v['partition']:v['action'] for v in actions}==expected and o['partitions']==same and m==dict(reused=len(same),changed=len(B)-len(same),new_partitions=len(new),modified_partitions=len(modified),retired_partitions=len(removed)) and set(o.get('invalidated',[]))==removed|modified


def _certify_d09_f01(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    with localcontext() as ctx:
        ctx.prec=1000;A,B=[list(map(d,p[k])) for k in ('a','b')];occ=A[0]*A[1]+B[0]*B[1];D={'horizontal':(A[0]+B[0],max(A[1],B[1])),'vertical':(max(A[0],B[0]),A[1]+B[1])};w,h=D[p['direction']];area=w*h
        alt=[dict(direction=k,width=float(x),height=float(y),area=float(x*y)) for k,(x,y) in D.items()]
        return m['width']==float(w) and m['height']==float(h) and m['area']==float(area) and m.get('unoccupied_area')==float(area-occ) and m.get('utilization')==float(occ/area) and o.get('alternatives')==alt and o.get('minimum_area_direction')==min(D,key=lambda k:(D[k][0]*D[k][1],k))


def _certify_d16_f01(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    if 'internal_waveforms' not in o:return False
    ref=_event_reference(**p)
    if ref is None:return False
    wave,c,processed=ref;traces={n:wave[n] for n in p['net']['outputs']};first=traces[p['net']['outputs'][0]];known=[t for t,v in first if v in ('0','1')];ids=[g['id'] for g in p['net']['gates']]
    return o['waveforms']==traces and o['internal_waveforms']=={n:wave[n] for n in ids} and o.get('gate_input_batches')=={n:c[n] for n in ids} and m==dict(final_output=first[-1][1] if first else 'X',first_known_time=known[0] if known else None,last_event_time=first[-1][0] if first else None,events_processed=processed)


def _certify_d16_f04(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    C=Counter(p['observed']);S=set(p['bins']);missing=sorted(S-set(C));return math.isclose(m['coverage'],len(S&set(C))/len(S)) and m['missing']==missing and o.get('bin_counts')==[[x,C[x]] for x in p['bins']] and o.get('unknown_observations')==[[x,C[x]] for x in sorted(set(C)-S)] and o.get('successful_bin_samples')==sum(C[x] for x in S) and o.get('uncovered_bins')==missing


def _certify_d16_f12_d16_f13(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    R=p['crossings'];cdc=fid=='D16-F12';pairs=sorted({(a0,b0) for a0,b0,v in R if a0!=b0});bad=[];actions=[];groups=[]
    for i,(x,y,v) in enumerate(R):
        if x!=y and (v<2 if cdc else not v):
            bad.append(i);actions.append(dict(index=i,source=x,destination=y,additional_stages=2-v) if cdc else dict(index=i,source_reset=x,destination_reset=y,required='synchronized_deassertion'))
    for x,y in pairs:
        V=[v for a0,b0,v in R if (a0,b0)==(x,y)];z=[v for v in V if (v<2 if cdc else not v)]
        row=dict(source=x,destination=y,crossings=len(V),unsafe=len(z))
        if cdc:row['additional_stages']=sum(2-v for v in z)
        groups.append(row)
    return m['unsafe']==len(bad) and o['indices']==bad and o.get('domain_pairs')==groups and o.get('minimum_stage_repairs' if cdc else 'synchronization_repairs')==actions and m.get('cross_domain_edges' if cdc else 'cross_reset_edges')==sum(x!=y for x,y,v in R)


def _certify_d16_f18(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    N=len(p['flops']);K=p['chains'];parts=o['chains'];conn=o.get('scan_connectivity')
    if not conn or len(parts)!=K or sum(parts,[])!=p['flops'] or len(conn)!=K:return False
    lo=N//K;hi=math.ceil(N/K)
    if min(map(len,parts))!=lo or max(map(len,parts))!=hi:return False
    return m==dict(max_length=hi,min_length=lo,parallel_shift_cycles=hi,serial_shift_cycles=N) and all(c==dict(chain=i,scan_in_target=x[0],scan_out_source=x[-1],connections=[[u,v] for u,v in zip(x,x[1:])]) for i,(c,x) in enumerate(zip(conn,parts)))

from types import MappingProxyType as _ReferenceMappingProxy
_REFERENCE_STRATEGIES = _ReferenceMappingProxy({
    'D05-F10': _certify_d05_f10,
    'D05-F12': _certify_d05_f12,
    'D05-F14': _certify_d05_f14,
    'D05-F15': _certify_d05_f15,
    'D05-F16': _certify_d05_f16,
    'D05-F18': _certify_d05_f18,
    'D06-F01': _certify_d06_f01,
    'D06-F04': _certify_d06_f04,
    'D06-F05': _certify_d06_f05,
    'D06-F11': _certify_d06_f11,
    'D06-F12': _certify_d06_f12,
    'D06-F13': _certify_d06_f13,
    'D07-F05': _certify_d07_f05,
    'D07-F15': _certify_d07_f15,
    'D07-F16': _certify_d07_f16,
    'D08-F04': _certify_d08_f04,
    'D08-F07': _certify_d08_f07,
    'D08-F12': _certify_d08_f12,
    'D08-F14': _certify_d08_f14,
    'D09-F01': _certify_d09_f01,
    'D16-F01': _certify_d16_f01,
    'D16-F04': _certify_d16_f04,
    'D16-F12': _certify_d16_f12_d16_f13,
    'D16-F13': _certify_d16_f12_d16_f13,
    'D16-F18': _certify_d16_f18,
})
