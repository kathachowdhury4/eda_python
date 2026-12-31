"""New explicit-state, logic and physical resource kernels for checkpoint 046."""
from typing import Any as _EDAAny
from collections import defaultdict,deque,OrderedDict
from functools import lru_cache
from itertools import groupby
import math
from ..spec import require,result,ValidationError

def xmg(inputs: '_EDAAny',nodes: '_EDAAny',output: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(inputs)<=128 and len(nodes)<=1000 and all(v in (0,1) for v in inputs.values()),'Graph scope')
    val=dict(inputs); specs={}; children=defaultdict(list);degree={}
    for g in nodes:
        n,op,args=g['id'],g['op'],g['args']
        require(n not in inputs and n not in specs and op in ('MAJ','XOR') and len(args)==(3 if op=='MAJ' else 2),'Node shape')
        specs[n]=(op,[(a[1:] if a.startswith('!') else a,a.startswith('!')) for a in args])
    for n,(op,args) in specs.items():
        degree[n]=0
        for a,_ in args:
            require(a in val or a in specs,'Missing edge')
            if a in specs:degree[n]+=1;children[a].append(n)
    q=deque(n for n in specs if degree[n]==0)
    while q:
        n=q.popleft();op,args=specs[n];bits=[val[a]^int(inv) for a,inv in args]
        val[n]=int(sum(bits)>=2) if op=='MAJ' else bits[0]^bits[1]
        for g in children[n]:
            degree[g]-=1
            if degree[g]==0:q.append(g)
    require(len(val)==len(inputs)+len(nodes) and output in val,'Cyclic graph or missing output')
    return result(dict(output=val[output]),values=val)

@lru_cache(maxsize=128)
def _canonical_terms(names: '_EDAAny',mode: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    join=' & ' if mode=='sop' else ' | '
    rows=[]
    for i in range(2**len(names)):
        bits=format(i,f'0{len(names)}b')
        rows.append('('+join.join(n if (b=='1')==(mode=='sop') else '~'+n for b,n in zip(bits,names))+')')
    return tuple(rows)
def _canonical(inputs: '_EDAAny',minterms: '_EDAAny',mode: '_EDAAny') -> '_EDAAny':
    require(1<=len(inputs)<=8 and len(set(inputs))==len(inputs) and all(isinstance(x,str) and x.isidentifier() for x in inputs),'Variable names')
    require(len(set(minterms))==len(minterms) and all(type(x)is int and 0<=x<2**len(inputs) for x in minterms),'Invalid minterm')
    rows=_canonical_terms(tuple(inputs),mode)
    if mode=='sop':return ' | '.join(rows[i] for i in sorted(minterms)) or '0'
    return ' & '.join(rows[i] for i in sorted(set(range(len(rows)))-set(minterms))) or '1'
def sop(inputs: '_EDAAny',minterms: '_EDAAny') -> 'dict[str, _EDAAny]':return result(dict(expression=_canonical(inputs,minterms,'sop')))
def pos(inputs: '_EDAAny',minterms: '_EDAAny') -> 'dict[str, _EDAAny]':return result(dict(expression=_canonical(inputs,minterms,'pos')))

def _run_state(initial: '_EDAAny',events: '_EDAAny',table: '_EDAAny',allowed: '_EDAAny') -> 'list[_EDAAny]':
    state=initial;path=[state]
    for event,run in groupby(events):
        count=sum(1 for _ in run);visited={};chain=[]
        while count:
            if state in visited:
                cycle=chain[visited[state]:];n=len(cycle);times,remainder=divmod(count,n)
                path.extend(cycle*times+cycle[:remainder])
                if remainder:state=cycle[remainder-1]
                break
            visited[state]=len(chain)
            require(state in table and event in table[state],'Undefined transition')
            state=table[state][event];require(state in allowed,'Undefined state')
            chain.append(state);path.append(state);count-=1
    return path
def fsm(initial: '_EDAAny',events: '_EDAAny',transitions: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(initial in transitions and len(events)<=10000,'Invalid initial state or events')
    path=_run_state(initial,events,transitions,transitions)
    return result(dict(final_state=path[-1]),states=path)
def moore(initial: '_EDAAny',symbols: '_EDAAny',table: '_EDAAny',outputs: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(initial in table and initial in outputs and len(symbols)<=10000,'Invalid state')
    path=_run_state(initial,symbols,table,outputs)
    return result(dict(final_state=path[-1],outputs=[outputs[x] for x in path]))

def enable(initial: '_EDAAny',data: '_EDAAny',outputs: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(data)==len(outputs)<=10000,'Trace length')
    prev=initial;hold=[];classification=[];allows=[]
    for d,q in zip(data,outputs):
        h=q==prev;u=q==d;require(h or u,'Not an enable register trace')
        hold.append(h);classification.append('ambiguous' if h and u else 'must_hold' if h else 'must_update')
        allows.append([int(v) for v,b in ((0,h),(1,u)) if b]);prev=q
    # A trace with equal data and previous state cannot identify enable.
    return result(dict(hold_cycles=sum(hold),required_hold_cycles=classification.count('must_hold'),required_update_cycles=classification.count('must_update'),ambiguous_cycles=classification.count('ambiguous')),hold=hold,classification=classification,feasible_enable=allows)

def latch(assignments: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(assignments)<=4096 and all(x is None or x in (0,1) for x in assignments),'Assignment table')
    missing=[i for i,v in enumerate(assignments) if v is None]
    # Explicit completion sets, e.g. a missing row can retain either old bit.
    return result(dict(latch_required=bool(missing),missing=len(missing)),missing_rows=missing,transition_table=[[old if v is None else v for old in (0,1)] for v in assignments])

def balance(leaves: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(2<=len(leaves)<=256 and len(set(leaves))==len(leaves) and all(isinstance(x,str) for x in leaves),'Leaf set')
    used=set(leaves);nodes=[];serial=0
    def tree(seq: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        nonlocal serial
        if len(seq)==1:return seq[0],0
        mid=len(seq)//2;a,da=tree(seq[:mid]);b,db=tree(seq[mid:])
        while f'_n{serial}' in used:serial+=1
        n=f'_n{serial}';serial+=1;used.add(n);nodes.append([n,a,b])
        return n,1+max(da,db)
    root,depth=tree(leaves)
    return result(dict(depth=depth,and_nodes=len(nodes)),nodes=nodes,root=root)

def fanout(sinks: 'int',max_fanout: 'int') -> 'dict[str, _EDAAny]':
    require(type(sinks)is int and type(max_fanout)is int and 1<=sinks<=100000 and 2<=max_fanout<=64,'Fanout bounds')
    # A k-ary expansion increases leaf capacity by k-1. Breadth-first
    # expansion achieves the lower bound without introducing depth imbalance.
    k=max_fanout;buffers=max(0,(sinks-k+k-2)//(k-1))
    if not buffers:return result(dict(buffers=0,root_fanout=sinks),buffer_tree=[],sink_depths={str(1):sinks})
    tree=[];leaves=deque((0,j,1) for j in range(k));remaining=sinks-k
    for i in range(1,buffers+1):
        parent,slot,depth=leaves.popleft();n=min(k,remaining+1);remaining-=n-1
        tree.append([parent,slot,i,n]);leaves.extend((i,j,depth+1) for j in range(n))
    depths=defaultdict(int)
    for _,_,d in leaves:depths[str(d)]+=1
    return result(dict(buffers=buffers,root_fanout=k),buffer_tree=tree,sink_depths=dict(depths))

def banks(bank_capacity: '_EDAAny',pins: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(bank_capacity)<=128 and min(bank_capacity)>0 and len(pins)<=10000,'Bank dimensions')
    groups=[defaultdict(list) for _ in bank_capacity]
    for i,(b,v) in enumerate(pins):
        require(type(b)is int and 0<=b<len(bank_capacity) and v>0,'Pin constraint')
        groups[b][v].append(i)
    witnesses=[]
    for b,g in enumerate(groups):
        ids=sorted(i for a in g.values() for i in a)
        if len(g)>1:witnesses.append(dict(bank=b,kind='mixed_voltage',pin_indices=sorted(min(a) for a in g.values())))
        if len(ids)>bank_capacity[b]:witnesses.append(dict(bank=b,kind='capacity',pin_indices=ids[:int(bank_capacity[b])+1]))
    return result(dict(legal=not witnesses),violations=witnesses,occupied=[sum(map(len,g.values())) for g in groups])

def cache(addresses: '_EDAAny',line_bytes: '_EDAAny',sets: '_EDAAny',ways: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=line_bytes<=65536 and 1<=sets<=1024 and 1<=ways<=64 and 1<=len(addresses)<=20000 and all(type(x)is int and x>=0 for x in addresses),'Cache bounds')
    contents=[OrderedDict() for _ in range(sets)];hits=0
    for a in addresses:
        b=a//line_bytes;line=contents[b%sets]
        if b in line:hits+=1;line.move_to_end(b)
        else:
            line[b]=None
            if len(line)>ways:line.popitem(last=False)
    return result(dict(hits=hits,misses=len(addresses)-hits,hit_rate=hits/len(addresses)))

def inductive(transitions: '_EDAAny',initial: '_EDAAny',invariant: '_EDAAny',bad: '_EDAAny') -> 'dict[str, _EDAAny]':
    states=set(transitions);I=set(invariant);require(1<=len(states)<=5000 and I<=states and set(initial)<=states and set(bad)<=states and all(set(v)<=states for v in transitions.values()),'Graph bounds')
    misses=sorted(set(initial)-I);violations=sorted([s,t] for s in I for t in transitions[s] if t not in I);unsafe=sorted(I&set(bad))
    return result(dict(proven=not(misses or violations or unsafe),initiation=not misses,consecution=not violations,safety=not unsafe),initial_counterexamples=misses,transition_counterexamples=violations,bad_counterexamples=unsafe)

def reach(edges: '_EDAAny',initial: '_EDAAny',bad: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(edges)<=10000,'Edge bound');adj=defaultdict(list)
    for a,b in edges:adj[a].append(b)
    parent={initial:None};dist={initial:0};q=deque([initial]);targets=set(bad);counter=None
    while q:
        u=q.popleft()
        if counter is None and u in targets:counter=u
        for v in adj[u]:
            if v not in parent:parent[v]=u;dist[v]=dist[u]+1;q.append(v)
    path=[]
    if counter is not None:
        u=counter
        while True:
            path.append(u)
            if u==initial:break
            u=parent[u]
        path.reverse()
    return result(dict(safe=counter is None,reachable=len(parent)),states=sorted(parent),counterexample=path,distances=[[s,dist[s]] for s in sorted(dist)])
