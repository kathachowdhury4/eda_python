"""Wide-range and exact arithmetic models on existing bounded schemas."""
from typing import Any as _EDAAny
from fractions import Fraction as F
from bisect import bisect_right
from collections import defaultdict
import math,heapq
from ..spec import require,positive,nonnegative,result,ValidationError

def clocks(parent_period: '_EDAAny',divide: '_EDAAny',multiply: '_EDAAny',phase_ns: '_EDAAny',edges: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(parent_period=parent_period,divide=divide,multiply=multiply);require(1<=edges<=10000,'Edge count')
    period=F(parent_period)*F(divide)/F(multiply);phase=F(phase_ns)
    v=[float(phase+i*period) for i in range(edges)]
    return result(dict(period_ns=float(period),last_edge_ns=v[-1]),edges_ns=v)

def graph_route(edges: '_EDAAny',source: '_EDAAny',sink: '_EDAAny',blocked: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(edges)<=10000 and source not in blocked and sink not in blocked,'Route bounds')
    blk=set(blocked);adj=defaultdict(list)
    for a,b,w in edges:
        positive(weight=w)
        if a not in blk and b not in blk:adj[a].append((b,F(w)))
    dist={source:F(0)};parent={};q=[(F(0),source)]
    while q:
        d,u=heapq.heappop(q)
        if d!=dist[u]:continue
        if u==sink:
            path=[u]
            while u!=source:u=parent[u];path.append(u)
            return result(dict(total_cost=float(d)),path=path[::-1])
        for v,w in adj[u]:
            cand=d+w
            if v not in dist or cand<dist[v]:dist[v]=cand;parent[v]=u;heapq.heappush(q,(cand,v))
    raise ValidationError('No FPGA resource path')

def internal_power(slew: '_EDAAny',energy: '_EDAAny',query: '_EDAAny',rate: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(2<=len(slew)==len(energy)<=1000 and all(a<b for a,b in zip(slew,slew[1:])) and min(energy)>=0 and slew[0]<=query<=slew[-1],'Table range');nonnegative(rate=rate)
    i=min(len(slew)-2,bisect_right(slew,query)-1);u=(F(query)-F(slew[i]))/(F(slew[i+1])-F(slew[i]))
    y=(1-u)*F(energy[i])+u*F(energy[i+1])
    return result(dict(power_w=float(y*F(rate))))

def timing_weights(slack: '_EDAAny',period: '_EDAAny',max_weight: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(period=period);require(1<=len(slack)<=10000 and max_weight>=1,'Weights bounds')
    P=F(period);M=F(max_weight)
    w=[float(1+(M-1)*min(F(1),max(F(0),(P-F(s))/P))) for s in slack]
    return result(dict(max_weight=max(w),min_weight=min(w)),weights=w)

def hpwl(points: '_EDAAny',nets: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(all(isinstance(p,list) and len(p)==2 for p in points.values()) and len(nets)<=2000,'Bad coordinates or net count')
    total=F(0);per=[]
    for net in nets:
        require(net and all(n in points for n in net),'Unknown pin')
        x,y=zip(*(points[n] for n in net));v=F(max(x))-F(min(x))+F(max(y))-F(min(y));total+=v;per.append(float(v))
    return result(dict(hpwl=float(total)),net_hpwl=per)

def clock_size(resistances: '_EDAAny',powers: '_EDAAny',capacitance: '_EDAAny',max_delay: '_EDAAny',max_slew: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(capacitance=capacitance,max_delay=max_delay,max_slew=max_slew)
    require(1<=len(resistances)==len(powers)<=1000 and min(resistances)>0 and min(powers)>=0,'Library')
    c=F(capacitance);D=F(max_delay);S=F(max_slew);a=[]
    for i,(r,p) in enumerate(zip(resistances,powers)):
        rc=F(r)*c;delay=F(.69)*rc;slew=F(2.2)*rc
        if delay<=D and slew<=S:a.append((p,i,delay,slew))
    require(a,'No feasible buffer');p,i,d,s=min(a)
    return result(dict(chosen=i,power=p,delay=float(d),slew=float(s)))

def leakage(active_w: '_EDAAny',sleep_w: '_EDAAny',active_fraction: '_EDAAny',transition_j: '_EDAAny',transitions_per_s: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(active_w=active_w,sleep_w=sleep_w,transition_j=transition_j,transitions_per_s=transitions_per_s);require(0<=active_fraction<=1,'Invalid duty fraction')
    f=F(active_fraction);a=F(active_w)*f;b=F(sleep_w)*(1-f);c=F(transition_j)*F(transitions_per_s)
    return result(dict(average_w=float(a+b+c)))

def cascade(transmissions: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(transmissions)<=1000 and all(0<=t<=1 for t in transmissions),'Passive matched network')
    import math
    product=math.prod(map(F,transmissions));v=float(product)
    # Maintain log-domain attenuation when the linear transmission underflows.
    db=None if 0 in transmissions else -20*math.fsum(math.log10(t) for t in transmissions)
    return result(dict(s21=v),insertion_loss_db=db,zero_transmission=0 in transmissions)
