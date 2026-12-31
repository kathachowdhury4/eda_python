"""Dataflow, physical placement and sparse graph upgrades with bounded contracts."""
from typing import Any as _EDAAny
import math
from collections import defaultdict,deque
import numpy as np
from scipy.sparse import csr_matrix
from ..spec import require,positive,result

def rtl(width: '_EDAAny',initial: '_EDAAny',inputs: '_EDAAny',enables: '_EDAAny',resets: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=width<=32 and len(inputs)==len(enables)==len(resets)<=10000,'RTL vector size mismatch');mask=(1<<width)-1
    require(0<=initial<=mask and all(type(x)is int and 0<=x<=mask for x in inputs) and all(type(x)is bool for x in enables+resets),'RTL controls')
    a=np.asarray(inputs,dtype=np.int64);e=np.asarray(enables,bool);r=np.asarray(resets,bool)
    prefix=np.r_[initial,initial+np.cumsum(np.where(e&~r,a,0))]
    idx=np.maximum.accumulate(np.r_[0,np.where(r,np.arange(1,len(r)+1),0)])
    base=np.where(idx==0,0,prefix[idx]);v=(prefix-base)&mask
    return result(dict(final=int(v[-1])),dict(cycle=list(range(len(v))),register=v))

def schedule(operations: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(operations)<=500,'Operation count');ops={o['id']:o for o in operations};require(len(ops)==len(operations),'Duplicate operation')
    out=defaultdict(list);left={};finish={};start=defaultdict(int)
    for i,o in ops.items():
        require(type(o['cycles']) is int and 1<=o['cycles']<=100000 and set(o['deps'])<=set(ops),'Bad dependency or latency')
        deps=set(o['deps']);left[i]=len(deps)
        for j in deps:out[j].append(i)
    q=deque(i for i in ops if not left[i])
    while q:
        i=q.popleft();finish[i]={'start':start[i],'end':start[i]+ops[i]['cycles']}
        for j in out[i]:
            start[j]=max(start[j],finish[i]['end']);left[j]-=1
            if not left[j]:q.append(j)
    require(len(finish)==len(ops),'Cycle or missing dependency')
    return result(dict(makespan=max(x['end'] for x in finish.values())),schedule=finish)

def dram(arrivals: '_EDAAny',rows: '_EDAAny',hit: '_EDAAny',miss: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(arrivals)==len(rows)<=10000 and arrivals==sorted(arrivals) and min(arrivals)>=0 and min(rows)>=0 and all(type(x)is int for x in arrivals+rows),'DRAM trace');positive(hit=hit,miss=miss)
    same=np.r_[False,np.asarray(rows[1:])==np.asarray(rows[:-1])]
    s=np.where(same,hit,miss).astype(np.longdouble);prefix=np.r_[np.longdouble(0),np.cumsum(s)]
    end=prefix[1:]+np.maximum.accumulate(np.asarray(arrivals,dtype=np.longdouble)-prefix[:-1])
    return result(dict(finish=float(end[-1]),row_hits=int(same.sum())),end=np.asarray(end,float))

def reconfig(rows: '_EDAAny',cols: '_EDAAny',regions: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=rows<=1000 and 1<=cols<=1000 and len(regions)<=1000,'Device bounds');D=np.zeros((rows+1,cols+1),np.int32)
    for x,y,w,h in regions:
        require(all(type(t)is int for t in (x,y,w,h)) and x>=0 and y>=0 and w>0 and h>0 and x+w<=cols and y+h<=rows,'Partition bounds')
        D[y,x]+=1;D[y+h,x]-=1;D[y,x+w]-=1;D[y+h,x+w]+=1
    A=D.cumsum(0).cumsum(1)[:-1,:-1]
    return result(dict(legal=bool(A.max()<=1),tile_count=int(np.count_nonzero(A))))

def seqpair(sizes: '_EDAAny',positive_seq: '_EDAAny',negative_seq: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(sizes)<=200 and len(positive_seq)==len(negative_seq)==len(sizes) and set(positive_seq)==set(negative_seq)==set(sizes),'Sequence permutations')
    require(all(len(x)==2 and min(x)>0 for x in sizes.values()),'Rectangle dimensions')
    n=len(sizes);rank={v:i+1 for i,v in enumerate(negative_seq)}
    def solve(order: '_EDAAny',component: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
        tree=[0.]*(n+1);ans={}
        for v in order:
            j=rank[v]-1;a=0.
            while j:a=max(a,tree[j]);j-=j&-j
            ans[v]=a;j=rank[v];end=a+sizes[v][component]
            while j<=n:tree[j]=max(tree[j],end);j+=j&-j
        return ans
    x=solve(positive_seq,0);y=solve(positive_seq[::-1],1)
    w=max(x[v]+sizes[v][0] for v in sizes);h=max(y[v]+sizes[v][1] for v in sizes)
    return result(dict(width=w,height=h,area=w*h),locations={v:[x[v],y[v]] for v in sizes})

def legalize(widths: '_EDAAny',targets: '_EDAAny',rows: '_EDAAny',sites: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=rows<=50 and 1<=sites<=1000 and 1<=len(widths)<=500 and set(widths)==set(targets),'Row bounds')
    occ=np.zeros((rows,sites),np.int8);pos={}
    for c in sorted(widths,key=lambda k:(targets[k][0],k)):
        w=widths[c];require(type(w)is int and 1<=w<=sites and len(targets[c])==2,'Invalid width/target')
        s=np.c_[np.zeros(rows,dtype=int),np.cumsum(occ,axis=1)];r,x=np.where(s[:,w:]-s[:,:-w]==0)
        require(len(r)>0,'No legal position')
        costs=np.abs(x-targets[c][0])+np.abs(r-targets[c][1]);i=int(np.argmin(costs));a,b=int(x[i]),int(r[i]);occ[b,a:a+w]=1;pos[c]=[a,b]
    return result(dict(placed=len(pos),overlap=False,used_sites=int(occ.sum())),positions=pos)

def congestion(positions: '_EDAAny',nets: '_EDAAny',bins: '_EDAAny',width: '_EDAAny',height: '_EDAAny',capacity: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(width=width,height=height,capacity=capacity);require(1<=bins<=100 and all(len(p)==2 and 0<=p[0]<=width and 0<=p[1]<=height for p in positions),'Bin bounds')
    a=np.asarray(positions);D=np.zeros((bins+1,bins+1));dx=width/bins;dy=height/bins
    for net in nets:
        require(len(net)>0 and all(type(i)is int and 0<=i<len(a) for i in net),'Net reference')
        lo=a[net].min(0);hi=a[net].max(0);d=float(sum(hi-lo));x0=min(bins-1,int(lo[0]/dx));x1=min(bins-1,int(hi[0]/dx));y0=min(bins-1,int(lo[1]/dy));y1=min(bins-1,int(hi[1]/dy));q=d/((x1-x0+1)*(y1-y0+1))
        D[y0,x0]+=q;D[y1+1,x0]-=q;D[y0,x1+1]-=q;D[y1+1,x1+1]+=q
    g=D.cumsum(0).cumsum(1)[:-1,:-1];g=np.maximum(g,0)
    return result(dict(total_demand=float(g.sum()),overflow=float(np.maximum(g-capacity,0).sum())),demand=g)

def graph_embedding(features: '_EDAAny',edges_spec: '_EDAAny',weights: '_EDAAny') -> 'dict[str, _EDAAny]':
    X=np.asarray(features,float);W=np.asarray(weights,float);require(X.ndim==W.ndim==2 and 1<=len(X)<=1000 and X.shape[1]==W.shape[0]<=100 and all(len(e)==2 and all(type(i)is int and 0<=i<len(X) for i in e) for e in edges_spec),'Graph tensors')
    pairs={(i,j) for i,j in edges_spec}|{(j,i) for i,j in edges_spec};r,c=zip(*pairs) if pairs else ([],[])
    A=csr_matrix((np.ones(len(r)),(r,c)),shape=(len(X),len(X)));degree=np.asarray(A.sum(1)).ravel()
    Y=np.maximum(0,(X+(A@X)/np.maximum(degree[:,None],1))@W)
    return result(dict(first_embedding=Y[0,0]),embedding=Y)

def orchestrate(tasks: '_EDAAny',allowlist: '_EDAAny',budget: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(tasks)<=budget<=1000 and len({t['id'] for t in tasks})==len(tasks),'Task budget');T={t['id']:t for t in tasks};S=set(allowlist)
    out=defaultdict(list);degree={}
    for i,t in T.items():
        deps=set(t['deps']);require(t['tool'] in S and deps<=set(T),'Task tool or dependency');degree[i]=len(deps)
        for j in deps:out[j].append(i)
    ready=sorted(i for i in T if not degree[i]);done=[]
    while ready:
        next_ready=[];done+=ready
        for i in ready:
            for j in out[i]:
                degree[j]-=1
                if degree[j]==0:next_ready.append(j)
        ready=sorted(next_ready)
    require(len(done)==len(T),'Dependency cycle')
    return result(dict(tasks=len(done),complete=True),plan=done,approval_required=True,executed_external_effects=False)

def delay_map(stages: '_EDAAny',span: '_EDAAny',delay: '_EDAAny',area: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=stages<=1000 and 1<=len(span)==len(delay)==len(area)<=100 and all(type(i)is int and 1<=i<=stages for i in span) and min(delay+area)>0,'Mapping bounds')
    # Keep compact predecessor chain; tie-break lexicographically by forward cell IDs.
    costs=[None]*(stages+1);costs[0]=(0.,0.,())
    for j in range(1,stages+1):
        best=None
        for i,(s,d,a) in enumerate(zip(span,delay,area)):
            if j>=s and costs[j-s] is not None:
                D,A,P=costs[j-s];key=(D+d,A+a)
                if best is None or key<best[:2]:best=(*key,P+(i,))
                elif key==best[:2]:
                    candidate=(*key,P+(i,));best=min(best,candidate)
        costs[j]=best
    require(costs[-1] is not None,'Not mappable');D,A,P=costs[-1];return result(dict(delay=D,area=A),cells=list(P))
