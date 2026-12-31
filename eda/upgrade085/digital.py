"""Discrete design, timing exceptions, verification and ECC kernels."""
from typing import Any as _EDAAny
import math
import collections
import numpy as np
from .common import scalar, positive, integer, vector, matrix, complex_matrix, crows, finite
from ..spec import require
def gray_encode(value: '_EDAAny',width: '_EDAAny') -> '_EDAAny':
    w=integer(width,1,64);v=integer(value,0,(1<<w)-1);return v^(v>>1)
def gray_decode(value: '_EDAAny',width: '_EDAAny') -> '_EDAAny':
    w=integer(width,1,64);v=integer(value,0,(1<<w)-1);out=0
    while v:out^=v;v>>=1
    return out
def secded_encode(data: '_EDAAny') -> '_EDAAny':
    d=integer(data,0,15);a=[0]*8
    for j,i in enumerate((2,4,5,6)):a[i]=(d>>j)&1
    for p in (1,2,4):a[p-1]=sum(a[i-1] for i in range(1,8) if i&p)&1
    a[7]=sum(a[:7])&1;return sum(b<<i for i,b in enumerate(a))
def secded_decode(word: '_EDAAny') -> 'list[_EDAAny]':
    w=integer(word,0,255);a=[(w>>i)&1 for i in range(8)];s=sum(p for p in (1,2,4) if sum(a[i-1] for i in range(1,8) if i&p)&1);par=sum(a)&1
    if s and not par:return [-1,2]
    if par:a[s-1 if s else 7]^=1
    return [sum(a[i]<<j for j,i in enumerate((2,4,5,6))),int(bool(par))]
def crc8(data: 'list[_EDAAny]',poly: 'int'=7) -> '_EDAAny':
    require(type(data) is list and 0<=len(data)<=1000000,"Byte payload budget");p=integer(poly,1,255);r=0
    for x in data:
        r^=integer(x,0,255)
        for _ in range(8):r=((r<<1)^p if r&128 else r<<1)&255
    return r
def min_cut_capacity(nodes: '_EDAAny',edges: 'list[_EDAAny]',source: '_EDAAny',sink: '_EDAAny') -> '_EDAAny':
    n=integer(nodes,2,512);require(type(edges) is list and len(edges)<=20000 and source!=sink,"Flow graph");source=integer(source,0,n-1);sink=integer(sink,0,n-1)
    adj=[{} for _ in range(n)]
    for a,b,c in edges:
        a=integer(a,0,n-1);b=integer(b,0,n-1);c=integer(c,0,10**9)
        require(a!=b,"Self edge");adj[a][b]=adj[a].get(b,0)+c;adj[b].setdefault(a,0)
    flow=0
    while True:
        parent={source:None};q=collections.deque([source])
        while q and sink not in parent:
            a=q.popleft()
            for b,c in adj[a].items():
                if c>0 and b not in parent:parent[b]=a;q.append(b)
        if sink not in parent:return flow
        path=[];b=sink
        while b!=source:a=parent[b];path.append((a,b));b=a
        cap=min(adj[a][b] for a,b in path);flow+=cap
        for a,b in path:adj[a][b]-=cap;adj[b][a]+=cap
def clock_uncertainty(period_s: '_EDAAny',cycles: '_EDAAny',setup_s: '_EDAAny',hold_s: '_EDAAny',launch_early_s: '_EDAAny',launch_late_s: '_EDAAny',capture_early_s: '_EDAAny',capture_late_s: '_EDAAny',data_early_s: '_EDAAny',data_late_s: '_EDAAny',jitter_s: '_EDAAny') -> 'list[_EDAAny]':
    p=positive(period_s);c=integer(cycles,1,32);vals=[scalar(v,0) for v in (setup_s,hold_s,launch_early_s,launch_late_s,capture_early_s,capture_late_s,data_early_s,data_late_s,jitter_s)]
    su,ho,le,ll,ce,cl,de,dl,j=vals;require(le<=ll and ce<=cl and de<=dl,"Arrival envelope")
    # Explicit same-cycle hold policy; multicycle setup does not shift hold.
    return [c*p+ce-su-j-ll-dl,le+de-cl-ho-j]
def fifo_depth(arrivals: '_EDAAny',service: '_EDAAny') -> 'list[_EDAAny]':
    a=vector(arrivals,lo=0);b=vector(service,len(a),lo=0);require(np.all(a==np.floor(a)) and np.all(b==np.floor(b)),"Integral arrivals/services")
    q=peak=0
    for x,y in zip(a,b):q+=int(x);peak=max(peak,q);q=max(0,q-int(y))
    return [peak,q]
def synchronizer_mtbf(clock_hz: '_EDAAny',data_hz: '_EDAAny',tau_s: '_EDAAny',resolution_s: '_EDAAny',t0_s: '_EDAAny') -> '_EDAAny':
    f=positive(clock_hz);d=positive(data_hz);tau=positive(tau_s);r=scalar(resolution_s,0);t0=positive(t0_s)
    # log-MTBF avoids overflow and exposes the technology-specific T0 assumption.
    return r/tau-math.log(f*d*t0)
def assign_scan_chains(lengths: '_EDAAny',chains: '_EDAAny') -> '_EDAAny':
    a=vector(lengths,lo=1);require(np.all(a==np.floor(a)),"Integer scan lengths");k=integer(chains,1,len(a));loads=[0]*k
    for x in sorted(a,reverse=True):i=min(range(k),key=lambda j:(loads[j],j));loads[i]+=int(x)
    return sorted(loads)
