"""Alternative bounded discrete algorithms; no core solver calls."""
from typing import Any as _EDAAny
import math
from collections import deque,Counter
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from ..spec import require,result

def crossbar(requests: '_EDAAny',outputs: '_EDAAny',cycles: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=outputs<=128 and 1<=len(requests)<=128 and 1<=cycles<=10000 and all(type(x)is int and 0<=x<outputs for x in requests),'Crossbar scope')
    # Every source issues exactly one request. Each output's circular pointer
    # starts at 0, hence increasing source ID is the exact grant order.
    q=[[] for _ in range(outputs)]
    for i,o in enumerate(requests):q[o].append(i)
    g=[[t,ids[t],o] for o,ids in enumerate(q) for t in range(min(cycles,len(ids)))]
    g.sort(key=lambda x:(x[0],x[2]))
    return result(dict(grants=len(g),completed=len(g)==len(requests)),grants=g)

def credits(credits: '_EDAAny',latency: '_EDAAny',flits: '_EDAAny',cycles: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=credits<=10000 and 1<=latency<=10000 and 1<=flits<=10000 and 1<=cycles<=100000,'Credit model')
    # Periodic burst schedule when window is below latency; otherwise 1 flit/cycle.
    k=min(credits,latency);blocks,tail=divmod(cycles,latency);sent=min(flits,blocks*k+min(k,tail))
    active=cycles if sent<flits else ((flits-1)//k)*latency+(flits-1)%k+1
    return result(dict(sent=sent,stalled_cycles=active-sent,completed=sent==flits))

def tlm(cells: '_EDAAny',steps: '_EDAAny',source: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(2<=cells<=10000 and 0<=steps<=10000 and 0<=source<cells,'Line scope')
    i=(source+steps)%cells;a=np.zeros(cells);a[i]=1.
    return result(dict(peak_cell=i,energy=1.),voltage=a)

def pins(signals: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(signals)<=500 and all(1<=len(v)<=1000 for v in signals.values()),'Pin bounds')
    keys=list(signals);pins=sorted({p for v in signals.values() for p in v});ix={p:i for i,p in enumerate(pins)}
    i=[];j=[]
    for a,s in enumerate(keys):
        for p in set(signals[s]):i.append(a);j.append(ix[p])
    mat=csr_matrix((np.ones(len(i)),(i,j)),shape=(len(keys),len(pins)));m=maximum_bipartite_matching(mat,perm_type='column')
    require(np.all(m>=0),'No complete pin assignment')
    return result(dict(assigned=len(keys)),mapping={s:pins[int(k)] for s,k in zip(keys,m)})

def lvs(types_a: '_EDAAny',types_b: '_EDAAny',edges_a: '_EDAAny',edges_b: '_EDAAny') -> 'dict[str, _EDAAny]':
    n=len(types_a);require(1<=n==len(types_b)<=8 and all(len(e)==3 and all(type(i)is int and 0<=i<n for i in e[:2]) for e in edges_a+edges_b),'LVS scope')
    def adj(e: '_EDAAny') -> 'list[_EDAAny]':
        a=[[Counter() for _ in range(n)] for _ in range(n)]
        for i,j,t in e:
            a[i][j][t]+=1
            if i!=j:a[j][i][t]+=1
        return a
    A,B=adj(edges_a),adj(edges_b)
    def signatures(A: '_EDAAny',types: '_EDAAny') -> 'list[_EDAAny]':return [(types[i],tuple(sorted(Counter((types[j],k) for j in range(n) for k,c in A[i][j].items() for _ in range(c)).items()))) for i in range(n)]
    sa,sb=signatures(A,types_a),signatures(B,types_b);allow=[[j for j in range(n) if sa[i]==sb[j]] for i in range(n)];p={}
    def rec() -> 'bool':
        if len(p)==n:return True
        i=min((i for i in range(n) if i not in p),key=lambda i:(len(allow[i]),i))
        for j in allow[i]:
            if j in p.values() or A[i][i]!=B[j][j] or any(A[i][k]!=B[j][v] for k,v in p.items()):continue
            p[i]=j
            if rec():return True
            del p[i]
        return False
    ok=rec();return result(dict(equivalent=ok),mapping=[p[i] for i in range(n)] if ok else None)

def stimulus(width: '_EDAAny',weight: '_EDAAny',count: '_EDAAny',seed: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=width<=16 and 0<=weight<=width and 1<=count<=math.comb(width,weight) and count<=10000,'Stimulus constraints')
    # Sample exact ranks without enumerating the combinatorial universe.
    rng=np.random.default_rng(seed);ranks=rng.choice(math.comb(width,weight),size=count,replace=False);out=[]
    for rank in ranks:
        r=int(rank);v=0;start=0
        for k in range(weight,0,-1):
            for i in range(start,width):
                c=math.comb(width-i-1,k-1)
                if r<c:v|=1<<i;start=i+1;break
                r-=c
        out.append(v)
    return result(dict(valid=count,unique=len(set(out))),vectors=out)
