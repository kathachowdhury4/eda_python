"""Scalable verified bounded logic synthesis and finite-state algorithms."""
from typing import Any as _EDAAny
import itertools,math,heapq
from collections import defaultdict,deque
from functools import lru_cache
import numpy as np
from ..spec import require,result,positive
from ..digital import GATES
from ..upgrade044.digital_more import minimize

def order(net: '_EDAAny') -> 'list[_EDAAny]':
    require(isinstance(net,dict) and set(net)=={'inputs','gates','outputs'},'net schema')
    ins=net['inputs'];gates=net['gates'];outs=net['outputs']
    require(1<=len(ins)<=12 and len(set(ins))==len(ins) and 0<len(outs)<=128 and len(gates)<=256,'net bounds')
    require(all(isinstance(s,str) and s.isidentifier() and len(s)<=64 for s in ins+outs),'net names')
    ids=set(ins);ix={}
    for i,g in enumerate(gates):
        require(isinstance(g,dict) and set(g)=={'id','op','args'},'gate schema')
        k,op,a=g['id'],g['op'],g['args']
        require(isinstance(k,str) and k.isidentifier() and len(k)<=64 and k not in ids and op in GATES,'gate identity')
        require(isinstance(a,list) and (len(a)==1 if op in ('NOT','BUF') else 2<=len(a)<=16),'gate arity')
        ids.add(k);ix[k]=i
    require(set(outs)<=ids and all(set(g['args'])<=ids for g in gates),'unknown net')
    f=defaultdict(list);degree={}
    for g in gates:
        deps=set(g['args'])-set(ins);degree[g['id']]=len(deps)
        for a in deps:f[a].append(g['id'])
    # Same stable level order as original, without scanning all pending nodes.
    ready=[i for i,g in enumerate(gates) if degree[g['id']]==0];seq=[]
    while ready:
        nxt=[]
        for i in ready:
            g=gates[i];seq.append(g)
            for a in f[g['id']]:
                degree[a]-=1
                if degree[a]==0:nxt.append(ix[a])
        ready=sorted(nxt)
    require(len(seq)==len(gates),'combinational cycle')
    return seq

@lru_cache(maxsize=16)
def patterns(n: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    return tuple(sum(1<<j for j in range(1<<n) if j>>(n-1-i)&1) for i in range(n))

def signatures(net: '_EDAAny',seq: '_EDAAny'=None) -> 'tuple[_EDAAny, ...]':
    seq=order(net) if seq is None else seq;ins=net['inputs'];require(len(ins)<=8,'truth table limit')
    mask=(1<<(1<<len(ins)))-1;v=dict(zip(ins,patterns(len(ins))))
    for g in seq:
        a=[v[i] for i in g['args']];op=g['op'];x=a[0]
        if op in ('AND','NAND'):
            for b in a[1:]:x&=b
        elif op in ('OR','NOR'):
            for b in a[1:]:x|=b
        elif op=='XOR':
            for b in a[1:]:x^=b
        if op in ('NOT','NAND','NOR'):x^=mask
        v[g['id']]=x
    return v,seq

# Signed edge convention extended with reserved explicit true constant.
TRUE=(1<<31)-1
def aig(net: '_EDAAny') -> 'dict[str, _EDAAny]':
    seq=order(net);nodes=[];keys={};v={s:i+1 for i,s in enumerate(net['inputs'])}
    def inv(a: '_EDAAny') -> '_EDAAny':return TRUE if a==0 else 0 if a==TRUE else -a
    def land(a: '_EDAAny',b: '_EDAAny') -> '_EDAAny':
        if a==0 or b==0 or a==inv(b):return 0
        if a==TRUE:return b
        if b==TRUE or a==b:return a
        key=tuple(sorted((a,b)))
        if key not in keys:keys[key]=len(net['inputs'])+len(nodes)+1;nodes.append(list(key))
        return keys[key]
    for g in seq:
        op=g['op'];a=[v[x] for x in g['args']];require(op in ('AND','OR','NOT','BUF'),'AIG supported gates')
        if op=='NOT':x=inv(a[0])
        elif op=='BUF':x=a[0]
        else:
            if op=='OR':a=[inv(x) for x in a]
            x=a[0]
            for b in a[1:]:x=land(x,b)
            if op=='OR':x=inv(x)
        v[g['id']]=x
    return result(dict(and_nodes=len(nodes)),aig_nodes=nodes,outputs={s:v[s] for s in net['outputs']},constant_literals={'false':0,'true':TRUE})

def rewrite(net: '_EDAAny') -> '_EDAAny':
    s,seq=signatures(net);require(len(net['outputs'])==1,'one output')
    mask=s[net['outputs'][0]];ones=[i for i in range(1<<len(net['inputs'])) if mask>>i&1]
    return minimize(net['inputs'],ones)

def refactor(net: '_EDAAny') -> 'dict[str, _EDAAny]':
    o=rewrite(net);return result(dict(equivalent=True,truth_vectors=1<<len(net['inputs'])),candidate=o['metrics']['expression'],original_gates=len(net['gates']))

def resub(net: '_EDAAny') -> 'dict[str, _EDAAny]':
    s,seq=signatures(net);rep={s[x]:x for x in net['inputs']};alias={};gates=[]
    for g in seq:
        x=g['id'];v=s[x]
        if v in rep:alias[x]=rep[v]
        else:rep[v]=x;gates.append(dict(id=x,op=g['op'],args=[alias.get(a,a) for a in g['args']]))
    q=dict(inputs=net['inputs'],gates=gates,outputs=[alias.get(a,a) for a in net['outputs']])
    return result(dict(equivalent=True,removed=len(seq)-len(gates)),netlist=q,aliases=alias)

def cuts(net: '_EDAAny',k: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(2<=k<=6,'cut size');seq=order(net);c={i:{frozenset([i])} for i in net['inputs']}
    for g in seq:
        if len(g['args'])==1:
            cand=set(c[g['args'][0]]);cand.add(frozenset([g['id']]));require(len(cand)<=1000,'cut count budget');c[g['id']]=cand;continue
        cand={frozenset()}
        for a in g['args']:
            nxt=set()
            for p in cand:
                for q in c[a]:
                    u=p|q
                    if len(u)<=k:nxt.add(u)
                    require(len(nxt)<=1000,'cut count budget')
            cand=nxt
        cand.add(frozenset([g['id']]));require(len(cand)<=1000,'cut count budget');c[g['id']]=cand
    return result(dict(output_cuts=len(c[net['outputs'][0]])),cuts={a:[sorted(s) for s in sorted(v,key=lambda x:tuple(sorted(x)))] for a,v in c.items()})

def incremental(net: '_EDAAny',changed: '_EDAAny') -> 'dict[str, _EDAAny]':
    seq=order(net);ids=set(net['inputs'])|{g['id'] for g in seq}
    require(len(net['inputs'])<=8 and set(changed)<=ids,'edited node')
    adj=defaultdict(list)
    for g in seq:
        for a in g['args']:adj[a].append(g['id'])
    seen=set(changed);q=deque(seen)
    while q:
        for x in adj[q.popleft()]:
            if x not in seen:seen.add(x);q.append(x)
    return result(dict(affected=len(seen)),affected_nodes=sorted(seen),unchanged_nodes=sorted(ids-seen))

def rtl(width: '_EDAAny',initial: '_EDAAny',inputs: '_EDAAny',enables: '_EDAAny',resets: '_EDAAny') -> 'dict[str, _EDAAny]':
    n=len(inputs);require(1<=width<=32 and n==len(enables)==len(resets)<=10000,'trace length');mask=(1<<width)-1
    require(0<=initial<=mask and all(type(x)is int and 0<=x<=mask for x in inputs),'width')
    require(all(type(x)is bool for x in enables+resets),'control')
    if n==0:return result(dict(final=initial),dict(cycle=[0],register=[initial]))
    r=np.asarray(resets);a=np.asarray(inputs,np.int64)*np.asarray(enables);a[r]=0
    pref=np.r_[0,np.cumsum(a,dtype=np.int64)];last=np.maximum.accumulate(np.r_[0,np.where(r,np.arange(1,n+1),0)])
    y=(pref-pref[last]+(last==0)*initial)&mask
    return result(dict(final=y[-1]),dict(cycle=np.arange(n+1),register=y))

def tlm(arrivals: '_EDAAny',service: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(arrivals)==len(service)<=10000 and all(type(x)is int and x>=0 for x in arrivals) and all(type(x)is int and x>0 for x in service) and arrivals==sorted(arrivals),'transaction trace')
    if sum(service)+arrivals[-1]<2**62:
        a=np.asarray(arrivals,np.int64);s=np.asarray(service,np.int64);p=np.r_[0,np.cumsum(s)]
        ends=np.maximum.accumulate(a-p[:-1])+p[1:];wait=ends-s-a
        return result(dict(final_cycle=int(ends[-1]),total_wait=sum(map(int,wait))),dict(wait=wait,finish=ends))
    t=0;wait=[];ends=[]
    for a,s in zip(arrivals,service):start=max(t,a);wait.append(start-a);t=start+s;ends.append(t)
    return result(dict(final_cycle=t,total_wait=sum(wait)),dict(wait=wait,finish=ends))

def dram(arrivals: '_EDAAny',rows: '_EDAAny',hit: '_EDAAny',miss: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(arrivals)==len(rows)<=10000 and arrivals==sorted(arrivals) and min(arrivals)>=0 and min(rows)>=0 and all(type(x)is int for x in arrivals+rows),'DRAM trace')
    positive(hit=hit,miss=miss);r=np.asarray(rows);same=np.r_[False,r[1:]==r[:-1]]
    if max(arrivals)+len(rows)*max(hit,miss)<2**52:
        s=np.where(same,hit,miss);p=np.r_[0,np.cumsum(s)];end=np.maximum.accumulate(np.asarray(arrivals)-p[:-1])+p[1:]
    else:
        end=[];t=0
        for a,h in zip(arrivals,same):t=max(t,a)+(hit if h else miss);end.append(t)
    return result(dict(finish=end[-1],row_hits=int(same.sum())),end=end)

def delay_map(stages: '_EDAAny',span: '_EDAAny',delay: '_EDAAny',area: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=stages<=1000 and 1<=len(span)==len(delay)==len(area)<=100 and all(type(x)is int and 1<=x<=stages for x in span) and min(delay+area)>0,'mapping bounds')
    cost=[None]*(stages+1);cost[0]=(0.,0.);prev=[None]*(stages+1)
    def path(n: '_EDAAny') -> '_EDAAny':
        q=[]
        while n:
            i=prev[n];q.append(i);n-=span[i]
        return q[::-1]
    for n in range(1,stages+1):
        for i,(s,d,a) in enumerate(zip(span,delay,area)):
            if s>n or cost[n-s] is None:continue
            w=(cost[n-s][0]+d,cost[n-s][1]+a)
            if cost[n] is None or w<cost[n] or (w==cost[n] and path(n-s)+[i]<path(n)):
                cost[n]=w;prev[n]=i
    require(cost[stages] is not None,'not mappable');d,a=cost[stages]
    return result(dict(delay=d,area=a),cells=path(stages))

def retime(vertices: '_EDAAny',edges_spec: '_EDAAny',fixed: '_EDAAny',bound: '_EDAAny') -> 'dict[str, _EDAAny]':
    from scipy.optimize import milp,Bounds,LinearConstraint
    require(1<=vertices<=8 and 0<=bound<=2 and set(fixed)<=set(range(vertices)) and all(len(e)==3 and all(type(v)is int for v in e) and 0<=e[0]<vertices and 0<=e[1]<vertices and e[2]>=0 for e in edges_spec),'retiming bounds')
    n=vertices;M=[];limits=[];cost=np.zeros(2*n);base=2*bound+1;lex=np.array([base**(n-i-1) for i in range(n)]);L=base**n;P=(n*bound+1)*L
    cost[:n]=lex;cost[n:]=L
    for i,j,w in edges_spec:
        row=np.zeros(2*n);row[i]+=1;row[j]-=1;M.append(row);limits.append(w);cost[i]-=P;cost[j]+=P
    for i in range(n):
        for sign in (-1,1):
            row=np.zeros(2*n);row[i]=sign;row[n+i]=-1;M.append(row);limits.append(0)
    lo=np.r_[np.full(n,-bound),np.zeros(n)];hi=np.full(2*n,bound,dtype=float)
    for i in fixed:lo[i]=hi[i]=0
    opt=milp(cost,integrality=np.ones(2*n),bounds=Bounds(lo,hi),constraints=LinearConstraint(np.asarray(M),-np.inf,np.asarray(limits)),options={'time_limit':5,'mip_rel_gap':0.})
    require(opt.success,'integer retiming optimum unavailable')
    r=np.rint(opt.x[:n]).astype(int);a=[w+int(r[j])-int(r[i]) for i,j,w in edges_spec];require(min(a,default=0)>=0,'retiming legality')
    return result(dict(registers=sum(a),legal=True),retiming=r,edge_registers=a)

def seq_reduce(output: '_EDAAny',transitions: '_EDAAny') -> 'dict[str, _EDAAny]':
    n=len(output);require(1<=n==len(transitions)<=1000 and len(transitions[0])>0 and all(len(t)==len(transitions[0]) and all(type(i)is int and 0<=i<n for i in t) for t in transitions),'FSM domain')
    k=len(transitions[0]);blocks=[];index={};cls=[0]*n
    for i,v in enumerate(output):
        if v not in index:index[v]=len(blocks);blocks.append(set())
        b=index[v];blocks[b].add(i);cls[i]=b
    inv=[[[] for _ in range(n)] for _ in range(k)]
    for i,t in enumerate(transitions):
        for j,x in enumerate(t):inv[j][x].append(i)
    work=deque(range(len(blocks)));queued=set(work)
    while work:
        b=work.popleft();queued.discard(b);target=tuple(blocks[b])
        for a in range(k):
            split=defaultdict(set)
            for x in target:
                for y in inv[a][x]:split[cls[y]].add(y)
            for i,left in split.items():
                right=blocks[i]-left
                if not right:continue
                blocks[i]=right;new=len(blocks);blocks.append(left)
                for y in left:cls[y]=new
                if i in queued:work.append(new);queued.add(new)
                else:
                    q=i if len(right)<=len(left) else new
                    if q not in queued:work.append(q);queued.add(q)
    mapping={};p=[mapping.setdefault(x,len(mapping)) for x in cls]
    return result(dict(states=len(blocks)),partition=p)

def sharing(intervals: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(intervals)<=10000 and all(len(x)==2 and 0<=x[0]<x[1] for x in intervals),'interval bounds')
    busy=[];free=[];count=0;mapping=[]
    for a,b in sorted(intervals):
        while busy and busy[0][0]<=a:heapq.heappush(free,heapq.heappop(busy)[1])
        if free:i=heapq.heappop(free)
        else:i=count;count+=1
        heapq.heappush(busy,(b,i));mapping.append([a,b,i])
    return result(dict(units=count),mapping=mapping)

def bounded(transitions: '_EDAAny',initial: '_EDAAny',bad: '_EDAAny',depth: '_EDAAny') -> 'dict[str, _EDAAny]':
    states=set(transitions);bad=set(bad);require(initial in states and 0<=depth<=1000 and 1<=len(states)<=5000 and all(set(v)<=states for v in transitions.values()),'transition graph')
    q=deque([(initial,0)]);parent={initial:None}
    while q:
        u,d=q.popleft()
        if u in bad:
            path=[]
            while u is not None:path.append(u);u=parent[u]
            return result(dict(safe_within_bound=False,counterexample_depth=d),counterexample=path[::-1])
        if d<depth:
            for v in transitions[u]:
                if v not in parent:parent[v]=u;q.append((v,d+1))
    return result(dict(safe_within_bound=True,counterexample_depth=-1,visited=len(parent)))

def sequential_equiv(left: '_EDAAny',right: '_EDAAny',initial_left: '_EDAAny',initial_right: '_EDAAny',alphabet: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(left)*len(right)<=10000 and 1<=len(alphabet)<=100 and initial_left in left and initial_right in right,'automaton bounds')
    start=(initial_left,initial_right);parent={start:None};q=deque([start])
    while q:
        pair=q.popleft();a,b=pair
        for s in alphabet:
            require(s in left[a] and s in right[b] and len(left[a][s])==len(right[b][s])==2,'non-total machine')
            x,u=left[a][s];y,v=right[b][s];require(x in left and y in right,'unknown target')
            if u!=v:
                path=[s]
                while parent[pair] is not None:pair,z=parent[pair];path.append(z)
                return result(dict(equivalent=False,reachable_pairs=len(parent)),counterexample=path[::-1])
            nxt=(x,y)
            if nxt not in parent:parent[nxt]=(pair,s);q.append(nxt)
    return result(dict(equivalent=True,reachable_pairs=len(parent)))
