"""Original exact routing and geometry candidates for checkpoint 051."""
from typing import Any as _EDAAny
import math,itertools
from fractions import Fraction as F
from functools import lru_cache
from collections import defaultdict
import numpy as np
from ..spec import require,positive,result

def steiner_dp(terminals: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(2<=len(terminals)<=7 and all(len(p)==2 and all(type(q)is int and abs(q)<=100000 for q in p) for p in terminals),'2–7 integer terminals required')
    points=list(map(tuple,terminals));require(len(set(points))==len(points),'Distinct terminals')
    X=sorted({x for x,y in points});Y=sorted({y for x,y in points});nx,ny=len(X),len(Y);N=nx*ny;P=list(itertools.product(X,Y));index={v:i for i,v in enumerate(P)};K=len(points);M=1<<K
    inf=10**12;dp=np.full((M,N),inf,dtype=np.int64);merge=np.zeros((M,N),int);source=np.zeros((M,N),int)
    for i,(x,y) in enumerate(points):
        mask=1<<i;dp[mask]=[abs(x-a)+abs(y-b) for a,b in P];source[mask]=index[(x,y)]
    # Separable Manhattan distance transform of the merge costs, O(nx*ny)
    # per mask, replacing a dense all-pairs relaxation.
    def distance_transform(cost: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        z=cost.copy().reshape(nx,ny);arg=np.arange(N).reshape(nx,ny)
        for i in range(1,nx):
            temp=z[i-1]+X[i]-X[i-1];take=temp<z[i];z[i,take]=temp[take];arg[i,take]=arg[i-1,take]
        for i in range(nx-2,-1,-1):
            temp=z[i+1]+X[i+1]-X[i];take=temp<z[i];z[i,take]=temp[take];arg[i,take]=arg[i+1,take]
        for j in range(1,ny):
            temp=z[:,j-1]+Y[j]-Y[j-1];take=temp<z[:,j];z[take,j]=temp[take];arg[take,j]=arg[take,j-1]
        for j in range(ny-2,-1,-1):
            temp=z[:,j+1]+Y[j+1]-Y[j];take=temp<z[:,j];z[take,j]=temp[take];arg[take,j]=arg[take,j+1]
        return z.ravel(),arg.ravel()
    for mask in range(1,M):
        if mask&(mask-1)==0:continue
        best=np.full(N,inf,dtype=np.int64);which=np.zeros(N,int);sub=(mask-1)&mask
        while sub:
            other=mask^sub
            if sub<other:
                candidate=dp[sub]+dp[other];take=candidate<best;best[take]=candidate[take];which[take]=sub
            sub=(sub-1)&mask
        dp[mask],source[mask]=distance_transform(best);merge[mask]=which
    def walk(a: '_EDAAny',b: '_EDAAny') -> '_EDAAny':
        i,j=divmod(a,ny);x,y=divmod(b,ny);edges=set()
        while i!=x:
            step=1 if x>i else -1;u=i*ny+j;v=(i+step)*ny+j;edges.add(tuple(sorted((u,v))));i+=step
        while j!=y:
            step=1 if y>j else -1;u=i*ny+j;v=i*ny+j+step;edges.add(tuple(sorted((u,v))));j+=step
        return frozenset(edges)
    @lru_cache(maxsize=None)
    def restore(mask: '_EDAAny',node: '_EDAAny') -> '_EDAAny':
        a=int(source[mask,node]);path=walk(a,node)
        if mask&(mask-1):
            sub=int(merge[mask,a]);require(sub and sub<mask,'Invalid DP reconstruction');path=path|restore(sub,a)|restore(mask^sub,a)
        return path
    root=int(np.argmin(dp[M-1]));tree=restore(M-1,root);length=sum(abs(P[a][0]-P[b][0])+abs(P[a][1]-P[b][1]) for a,b in tree)
    require(length==int(dp[M-1,root]),'Steiner reconstruction mismatch')
    reached={root};adj=defaultdict(set)
    for a,b in tree:adj[a].add(b);adj[b].add(a)
    todo=[root]
    while todo:
        for u in adj[todo.pop()]-reached:reached.add(u);todo.append(u)
    require(all(index[x] in reached for x in points),'Disconnected Steiner result')
    return result(dict(length=length,connected=True,edges=len(tree),nodes=len(reached)),segments=[[list(P[a]),list(P[b])] for a,b in sorted(tree)],method='Original separable Manhattan subset DP',optimality_certificate=dict(dp_lower_bound=int(dp[M-1,root]),full_mask=M-1,hanan_vertices=N,root=list(P[root])))

def diff_pair(start: '_EDAAny',goal: '_EDAAny',separation: 'int') -> 'dict[str, _EDAAny]':
    require(len(start)==len(goal)==2 and all(type(x)is int for x in start+goal) and type(separation)is int and 1<=separation<=1000 and ((start[0]==goal[0])!=(start[1]==goal[1])),'Straight orthogonal channel scope')
    horizontal=start[1]==goal[1];delta=[0,separation] if horizontal else [separation,0];a=[x+y for x,y in zip(start,delta)];b=[x+y for x,y in zip(goal,delta)];L=sum(abs(x-y) for x,y in zip(start,goal))
    return result(dict(length_mismatch=0,separation=separation,length=L),routes=[[start,goal],[a,b]],orientation='horizontal' if horizontal else 'vertical',normal_offset=delta)

def lengthmatch(length: '_EDAAny',target: '_EDAAny',available_height: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(all(type(x)is int for x in (length,target,available_height)) and 1<=length<=10000 and target>=length and (target-length)%2==0 and available_height>=0,'Meander constraints')
    remaining=(target-length)//2;max_excursions=(length+1)//2;require(remaining<=max_excursions*available_height,'Infeasible channel meander')
    route=[[0,0]];x=0;excursions=[]
    for i in range(max_excursions):
        if remaining==0:break
        left=2*i;height=min(available_height,remaining);right=left+1
        if left!=x:route.append([left,0])
        route.extend([[left,height],[right,height],[right,0]])
        x=right;remaining-=height;excursions.append(dict(left=left,right=right,height=height))
    if x!=length:route.append([length,0])
    L=sum(abs(a[0]-b[0])+abs(a[1]-b[1]) for a,b in zip(route,route[1:]));require(L==target,'Meander length mismatch')
    return result(dict(length=L,mismatch=0),route=route,excursions=excursions,max_channel_addition=2*max_excursions*available_height)

def shield(length: '_EDAAny',spacing: '_EDAAny',channel_width: '_EDAAny',ground_id: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(length>0 and spacing>0 and 2*spacing<=channel_width and bool(ground_id),'Shield feasibility')
    L,S=F(length),F(spacing);end=float(L);gap=float(S);top=float(2*S)
    signal=[[0,gap],[end,gap]];rails=[dict(net=ground_id,points=[[0,0],[end,0]]),dict(net=ground_id,points=[[0,top],[end,top]])]
    # Tie beyond the signal's starting endpoint; it stays at least S away
    # from the signal in this planar, unbounded longitudinal channel.
    tie=[[0,0],[-gap,0],[-gap,top],[0,top]]
    return result(dict(shields=2,min_spacing=gap,ground_tie_length=float(4*S)),signal=signal,shield_routes=rails,ground_tie_route=dict(net=ground_id,points=tie),scope='Planar empty channel with longitudinal extension; no EM/shielding-effectiveness qualification')

def clock_size(resistances: '_EDAAny',powers: '_EDAAny',capacitance: '_EDAAny',max_delay: '_EDAAny',max_slew: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(capacitance=capacitance,max_delay=max_delay,max_slew=max_slew);require(1<=len(resistances)==len(powers)<=1000 and min(resistances)>0 and min(powers)>=0,'Library')
    C,Fd,Fs=map(F,(capacitance,max_delay,max_slew));rows=[]
    for i,(r,p) in enumerate(zip(resistances,powers)):
        rc=F(r)*C;delay=F(.69)*rc;slew=F(2.2)*rc
        if delay<=Fd and slew<=Fs:rows.append((F(p),i,delay,slew))
    require(rows,'No feasible buffer');power,i,delay,slew=min(rows)
    # Delay and slew monotonic in resistance for this fixed C; exact Pareto
    # frontier needs just one scan in increasing power, retaining fast points.
    frontier=[];best=None
    for row in sorted(rows,key=lambda z:(z[0],z[2],z[1])):
        if best is None or row[2]<best:frontier.append(row[1]);best=row[2]
    return result(dict(chosen=i,power=float(power),delay=float(delay),slew=float(slew)),feasible_options=[dict(index=i,power=float(p),delay=float(d),slew=float(s),delay_margin=float(Fd-d),slew_margin=float(Fs-s)) for p,i,d,s in rows],pareto_options=frontier)

def footprint(count: 'int',pitch: '_EDAAny',width: '_EDAAny',length: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(pitch=pitch,width=width,length=length);require(type(count)is int and 1<=count<=10000 and pitch>=width,'Pad clearance')
    P,W,L=map(F,(pitch,width,length));span=(count-1)*P+W;area=count*W*L;pads=[];polygons=[]
    for i in range(count):
        x=i*P;y=x+W;pads.append([float(x),0,width,length]);polygons.append([[float(x),0.],[float(y),0.],[float(y),length],[float(x),length]])
    return result(dict(span_m=float(span),clearance_m=float(P-W),copper_area_m2=float(area),bounding_area_m2=float(span*L),copper_fill_fraction=float(area/(span*L))),pads=pads,pad_polygons=polygons,centroid_m=[float(span/2),float(L/2)],bounding_box_m=[0.,0.,float(span),length])
