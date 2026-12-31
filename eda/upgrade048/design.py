"""Bounded exact placement/routing, synthesis and resource proof upgrades."""
from typing import Any as _EDAAny, Iterator as _EDAIterator
from collections import defaultdict,deque
from fractions import Fraction as F
import heapq,math
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix,eye,kron,hstack
from ..digital import order
from ..spec import require,positive,nonnegative,result,ValidationError

def cuts(net: '_EDAAny',k: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(2<=k<=6,'Cut size');seq=order(net);C={x:{frozenset([x])} for x in net['inputs']}
    for g in seq:
        partial={frozenset()}
        for x in g['args']:
            merged=set()
            for a in partial:
                for b in C[x]:
                    if len(a|b)<=k:merged.add(a|b)
            # Never silently truncate the Cartesian product. An explicit
            # intermediate budget rejects without claiming completeness.
            require(len(merged)<=100000,'Intermediate cut budget exhausted')
            partial=merged
        partial.add(frozenset([g['id']]));require(len(partial)<=1000,'Cut count limit')
        C[g['id']]=partial
    return result(dict(output_cuts=len(C[net['outputs'][0]])),cuts={x:[sorted(v) for v in sorted(rows,key=lambda v:tuple(sorted(v)))] for x,rows in C.items()},complete=True)

def buffer_tree(sinks: 'int',max_fanout: 'int') -> 'dict[str, _EDAAny]':
    require(type(sinks)is int and type(max_fanout)is int and 1<=sinks<=100000 and 2<=max_fanout<=100,'Fanout tree bounds')
    k=max_fanout;n=sinks;B=max(0,(n-k+k-2)//(k-1));slots=deque((0,i,1) for i in range(min(n,k)));tree=[];remaining=max(0,n-k)
    for node in range(1,B+1):
        parent,port,depth=slots.popleft();children=min(k,remaining+1);remaining-=children-1;tree.append([parent,port,node,children]);slots.extend((node,j,depth+1) for j in range(children))
    levels=max(x[2] for x in slots)
    return result(dict(buffers=B,levels=levels,sinks=n),buffer_tree=tree,root_fanout=min(n,k))

def ppa(blocks: '_EDAAny',area_limit: '_EDAAny',power_limit: '_EDAAny',latency_limit: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(area_limit=area_limit,power_limit=power_limit,latency_limit=latency_limit);require(1<=len(blocks)<=1000,'Block limit')
    for b in blocks:require(set(b)=={'area','power','latency'},'Invalid block');nonnegative(**b)
    A=sum((F(x['area']) for x in blocks),F(0));P=sum((F(x['power']) for x in blocks),F(0));T=max(x['latency'] for x in blocks)
    limits=[F(area_limit),F(power_limit),F(latency_limit)];actual=[A,P,F(T)];margins=[float(a-b) for a,b in zip(limits,actual)]
    return result(dict(area=float(A),power=float(P),latency=T,fits=all(a<=b for a,b in zip(actual,limits))),budget_margins=margins)

def via_select(options: '_EDAAny',current: '_EDAAny',weights: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(current=current);require(1<=len(options)<=100 and len(weights)==3 and min(weights)>=0,'Via options')
    w=list(map(F,weights));choices=[]
    for v in options:
        require(set(v)=={'name','r','c','cost','max_i'},'Via schema');nonnegative(r=v['r'],c=v['c'],cost=v['cost'],max_i=v['max_i'])
        if v['max_i']>=current:choices.append((sum((w[i]*F(v[k]) for i,k in enumerate(('r','c','cost'))),F(0)),v['name']))
    require(choices,'No current-feasible via');score,name=min(choices)
    return result(dict(selected=name,score=float(score)))

def pattern(start: '_EDAAny',goal: '_EDAAny',blocked: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(start)==len(goal)==2 and all(type(v)is int for v in start+goal) and max(map(abs,start+goal))<=1000,'Coordinates')
    require(all(len(p)==2 and all(type(x)is int and abs(x)<=1000 for x in p) for p in blocked),'Block coordinate bound')
    source,target=tuple(start),tuple(goal);block=set(map(tuple,blocked));require(source not in block and target not in block,'Blocked endpoint')
    # A* on finite board expanded by one exterior track. This includes
    # all shortest obstacle detours for the bounded rectangular-board model.
    allp=[source,target]+list(block);lo=(min(p[0] for p in allp)-1,min(p[1] for p in allp)-1);hi=(max(p[0] for p in allp)+1,max(p[1] for p in allp)+1)
    h=lambda a:abs(a[0]-target[0])+abs(a[1]-target[1])
    dist={source:0};parent={};q=[(h(source),0,source)]
    while q:
        _,g,u=heapq.heappop(q)
        if g!=dist[u]:continue
        if u==target:
            path=[u]
            while u!=source:u=parent[u];path.append(u)
            return result(dict(length=g),path=path[::-1])
        require(len(dist)<=1000000,'Routing exploration budget exhausted')
        for v in ((u[0]+1,u[1]),(u[0]-1,u[1]),(u[0],u[1]+1),(u[0],u[1]-1)):
            if v in block or not(lo[0]<=v[0]<=hi[0] and lo[1]<=v[1]<=hi[1]):continue
            if g+1<dist.get(v,math.inf):dist[v]=g+1;parent[v]=u;heapq.heappush(q,(g+1+h(v),g+1,v))
    raise ValidationError('No legal grid route')

def gridless(start: '_EDAAny',goal: '_EDAAny',obstacles: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(start)==len(goal)==2 and len(obstacles)<=30 and all(len(o)==4 and o[0]<o[2] and o[1]<o[3] for o in obstacles),'Geometry bounds')
    X=sorted({start[0],goal[0]}|{o[i] for o in obstacles for i in (0,2)});Y=sorted({start[1],goal[1]}|{o[i] for o in obstacles for i in (1,3)})
    inside=lambda x,y:any(a<x<c and b<y<d for a,b,c,d in obstacles)
    source=(X.index(start[0]),Y.index(start[1]));target=(X.index(goal[0]),Y.index(goal[1]));require(not inside(*start) and not inside(*goal),'Blocked endpoint')
    # Adjacent visibility-grid edges suffice: longer rectilinear links can
    # be decomposed along every intervening coordinate without cost increase.
    def neighbors(u: '_EDAAny') -> '_EDAIterator[_EDAAny]':
        i,j=u;x,y=X[i],Y[j]
        for l,m in ((i+1,j),(i-1,j),(i,j+1),(i,j-1)):
            if not(0<=l<len(X) and 0<=m<len(Y)):continue
            a,b=X[l],Y[m]
            if inside(a,b):continue
            if i==l and any(A<x<C and max(min(y,b),B)<min(max(y,b),D) for A,B,C,D in obstacles):continue
            if j==m and any(B<y<D and max(min(x,a),A)<min(max(x,a),C) for A,B,C,D in obstacles):continue
            yield (l,m),abs(F(a)-F(x))+abs(F(b)-F(y))
    dist={source:F(0)};parent={};q=[(F(0),source)]
    while q:
        d,u=heapq.heappop(q)
        if d!=dist[u]:continue
        if u==target:break
        for v,w in neighbors(u):
            C=d+w
            if C<dist.get(v,math.inf):dist[v]=C;parent[v]=u;heapq.heappush(q,(C,v))
    require(target in dist,'No route');u=target;path=[]
    while True:
        path.append([X[u[0]],Y[u[1]]])
        if u==source:break
        u=parent[u]
    return result(dict(length=float(dist[target])),path=path[::-1])

def flow(vertices: '_EDAAny',edge_specs: '_EDAAny',commodities: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(2<=vertices<=50 and 1<=len(edge_specs)<=200 and 1<=len(commodities)<=20,'Flow bounds')
    m=len(edge_specs);k=len(commodities);row=[];col=[];data=[];cap=[];cost=[]
    for i,(u,v,q,w) in enumerate(edge_specs):
        require(type(u)is int and type(v)is int and 0<=u<vertices and 0<=v<vertices and u!=v and q>=0 and w>=0,'Edge bounds')
        row.extend([u,v]);col.extend([i,i]);data.extend([1.,-1.]);cap.append(q);cost.append(w)
    B=coo_matrix((data,(row,col)),shape=(vertices,m)).tocsr();b=np.zeros((k,vertices))
    for i,(u,v,q) in enumerate(commodities):
        require(type(u)is int and type(v)is int and 0<=u<vertices and 0<=v<vertices and u!=v and q>0,'Commodity');b[i,u]=q;b[i,v]=-q
    A=kron(eye(k,format='csr'),B,format='csr');U=hstack([eye(m,format='csr')]*k,format='csr');C=np.tile(cost,k)
    r=linprog(C,A_ub=U,b_ub=cap,A_eq=A,b_eq=b.ravel(),bounds=(0,None),method='highs')
    require(r.success,'Flow infeasible');lam=r.eqlin.marginals;mu=r.ineqlin.marginals
    return result(dict(cost=r.fun,flow_conservation_error=np.max(abs(A@r.x-b.ravel()))),flows=r.x.reshape(k,m),dual_node_potentials=lam.reshape(k,vertices),dual_capacity=mu)

def bram(depth: 'int',width: 'int',modes: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(type(depth)is int and type(width)is int and 1<=depth<=2**24 and 1<=width<=4096 and 1<=len(modes)<=100 and all(len(m)==2 and all(type(x)is int and x>0 for x in m) for m in modes),'BRAM bounds')
    n,d,w=min((((depth+d-1)//d)*((width+w-1)//w),d,w) for d,w in modes)
    nr=(depth+d-1)//d;nc=(width+w-1)//w
    return result(dict(blocks=n,mode_depth=d,mode_width=w),tile_grid=dict(depth_tiles=nr,width_tiles=nc,last_depth=depth-(nr-1)*d,last_width=width-(nc-1)*w,unused_bits=n*d*w-depth*width))

def dsp(a_width: '_EDAAny',b_width: '_EDAAny',dsp_a: '_EDAAny',dsp_b: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(all(type(x)is int and 1<=x<=1024 for x in (a_width,b_width,dsp_a,dsp_b)),'Operand width bound')
    n,wa,wb=min((((a_width+x-1)//x)*((b_width+y-1)//y),x,y) for x,y in ((dsp_a,dsp_b),(dsp_b,dsp_a)))
    A=[[i,min(wa,a_width-i)] for i in range(0,a_width,wa)];B=[[i,min(wb,b_width-i)] for i in range(0,b_width,wb)]
    return result(dict(dsp_count=n),operand_a_tiles=A,operand_b_tiles=B,native_widths=[wa,wb],accumulation_rule='unsigned partial product shifted by sum of operand tile offsets')
