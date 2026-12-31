"""Small, deterministic physical-design kernels; grid/rectangular abstractions only."""
from typing import Any as _EDAAny
import itertools,math,heapq
from collections import Counter,deque
import numpy as np
from scipy.optimize import linprog,linear_sum_assignment
from .spec import model,require,positive,nonnegative,result

def rectangles(sizes: '_EDAAny') -> None:
    require(1<=len(sizes)<=20 and all(len(s)==2 and min(s)>0 and all(type(x)is int for x in s) for s in sizes),"Integer cell dimensions")
def overlap(a: '_EDAAny',b: '_EDAAny') -> '_EDAAny':return a[0]<b[0]+b[2] and b[0]<a[0]+a[2] and a[1]<b[1]+b[3] and b[1]<a[1]+a[3]
def pack(sizes: '_EDAAny',perm: '_EDAAny',cols: '_EDAAny') -> 'list[_EDAAny]':
    out={}
    for i in perm:
        w,h=sizes[i];require(w<=cols,"Cell exceeds width")
        poses=[]
        for x in range(cols-w+1):
            y=0
            while True:
                a=[x,y,w,h];hits=[b for b in out.values() if overlap(a,b)]
                if not hits:break
                y=max(b[1]+b[3] for b in hits)
            poses.append((y,x))
        y,x=min(poses);out[i]=[x,y,w,h]
    return [out[i] for i in range(len(sizes))]
def height(layout: '_EDAAny') -> '_EDAAny':return max(a[1]+a[3] for a in layout)
def wirelength(positions: '_EDAAny',nets: '_EDAAny',weights: '_EDAAny'=None) -> 'float':
    require(1<=len(positions)<=1000 and all(len(p)==2 for p in positions),"Point list")
    if weights is None:weights=[1.]*len(nets)
    require(len(nets)==len(weights)<=2000 and all(len(n)>=2 and len(set(n))==len(n) and all(type(i)is int and 0<=i<len(positions) for i in n) for n in nets) and min(weights,default=0)>=0,"Invalid nets or weights")
    p=np.asarray(positions);return float(sum(w*sum(np.ptp(p[n],axis=0)) for n,w in zip(nets,weights)))
@model("D08-F12","Timing-weighted FPGA site assignment","Exact min-cost independent cell-to-site matching with fixed supplied timing anchors, not detailed FPGA routing","grid",dict(anchors=[[0.,0.],[2.,0.]],sites=[[0.,0.],[1.,0.],[2.,0.]],weights=[1.,2.]),dict(cost=0.,assigned=2))
def fpga_place(anchors: 'list[_EDAAny]',sites: 'list[_EDAAny]',weights: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=len(anchors)==len(weights)<=len(sites)<=500 and min(weights)>0 and all(len(p)==2 for p in anchors+sites) and len({tuple(p) for p in sites})==len(sites),"Site model")
    c=np.abs(np.array(anchors)[:,None,:]-np.array(sites)[None,:,:]).sum(2)*np.array(weights)[:,None];r,k=linear_sum_assignment(c)
    return result(dict(cost=c[r,k].sum(),assigned=len(r)),positions=np.array(sites)[k],assignment=k)
@model("D09-F03","B-star tree contour packing","Fixed-width rectangular modules packed using valid rooted ordered B-star topology; no rotations","grid",dict(sizes=[[2,1],[1,2],[2,1]],left=[1,-1,-1],right=[2,-1,-1]),dict(area=6.))
def bstar(sizes: 'list[_EDAAny]',left: 'list[_EDAAny]',right: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    rectangles(sizes);n=len(sizes);require(len(left)==len(right)==n,"Tree width");seen=set();out={};stack=[(0,0)]
    while stack:
        i,x=stack.pop();require(type(i)is int and 0<=i<n and i not in seen,"Invalid B-star tree");seen.add(i);w,h=sizes[i];y=0
        while True:
            cand=[x,y,w,h];hits=[b for b in out.values() if overlap(cand,b)]
            if not hits:break
            y=max(b[1]+b[3] for b in hits)
        out[i]=cand
        if right[i]!=-1:stack.append((right[i],x))
        if left[i]!=-1:stack.append((left[i],x+w))
    require(len(seen)==n,"Disconnected tree");p=list(out.values());return result(dict(area=max(a[0]+a[2] for a in p)*height(p)),placements=[out[i] for i in range(n)])
@model("D09-F04","Simulated annealing strip floorplan","Seeded permutation swaps plus legal bottom-left packing and best feasible strip height","grid",dict(sizes=[[2,1],[1,2],[1,1]],columns=3,steps=80,seed=3),dict(height=2.))
def anneal(sizes: 'list[_EDAAny]',columns: 'int',steps: 'int',seed: 'int') -> 'dict[str, _EDAAny]':
    rectangles(sizes);require(1<=columns<=100 and 1<=steps<=5000,"Annealing bounds");rng=np.random.default_rng(seed);order=list(range(len(sizes)));p=pack(sizes,order,columns);best=p;cost=height(p)
    for k in range(steps):
        if len(order)<2:break
        a,b=rng.choice(len(order),2,replace=False);q=order.copy();q[a],q[b]=q[b],q[a];r=pack(sizes,q,columns);d=height(r)-cost
        if d<=0 or rng.random()<math.exp(-d/max(.01,1-k/steps)):order=q;cost=height(r)
        if height(r)<height(best):best=r
    return result(dict(height=height(best),area=height(best)*columns),placements=best)
@model("D09-F05","Mixed-size analytical placement","Bounded smooth quadratic wire energy plus overlap penalty, not legalized placement","grid",dict(positions=[[0.,0.],[3.,0.]],sizes=[[1.,1.],[2.,1.]],nets=[[0,1]],width=5.,height=4.,steps=100),dict(in_bounds=True))
def analytic(positions: 'list[_EDAAny]',sizes: 'list[_EDAAny]',nets: 'list[_EDAAny]',width: 'float',height: 'float',steps: 'int') -> 'dict[str, _EDAAny]':
    from scipy.optimize import minimize
    positive(width=width,height=height);require(len(positions)==len(sizes)<=40 and 1<=steps<=500 and all(len(s)==2 and 0<s[0]<=width and 0<s[1]<=height for s in sizes),"Placement domain")
    wirelength(positions,nets);s=np.array(sizes);q=np.array(positions);bounds=[(s[i,j]/2,([width,height][j]-s[i,j]/2)) for i in range(len(s)) for j in range(2)]
    def energy(x: '_EDAAny') -> '_EDAAny':
        a=x.reshape(-1,2);e=sum(np.sum((a[i]-a[j])**2) for net in nets for i,j in zip(net,net[1:]))
        for i in range(len(a)):
            for j in range(i):
                d=np.maximum(0,(s[i]+s[j])/2-np.abs(a[i]-a[j]));e+=50*(d[0]*d[1])**2
        return e
    r=minimize(energy,q.ravel(),bounds=bounds,method="L-BFGS-B",options={"maxiter":steps});a=r.x.reshape(-1,2);valid=all(lo-1e-8<=v<=hi+1e-8 for v,(lo,hi) in zip(r.x,bounds))
    return result(dict(in_bounds=valid,energy=r.fun,hpwl=wirelength(a,nets),converged=bool(r.success)),positions=a)
@model("D09-F07","Force-directed placement","Damped graph spring attraction with bounded Coulomb-like repulsion and box constraints","grid",dict(positions=[[1.,1.],[3.,1.]],edges=[[0,1]],width=5.,height=5.,steps=30,spring=.2,repulsion=.05),dict(in_bounds=True))
def force(positions: 'list[_EDAAny]',edges: 'list[_EDAAny]',width: 'float',height: 'float',steps: 'int',spring: 'float',repulsion: 'float') -> 'dict[str, _EDAAny]':
    positive(width=width,height=height,spring=spring);nonnegative(repulsion=repulsion);require(1<=len(positions)<=100 and 1<=steps<=1000 and all(len(e)==2 for e in edges),"Graph scope");wirelength(positions,edges)
    p=np.array(positions,float)
    for _ in range(steps):
        f=np.zeros_like(p)
        for i,j in edges:d=p[j]-p[i];f[i]+=spring*d;f[j]-=spring*d
        for i in range(len(p)):
            for j in range(i):
                d=p[i]-p[j];z=repulsion*d/(np.dot(d,d)+.01)**1.5;f[i]+=z;f[j]-=z
        p=np.clip(p+.05*np.clip(f,-10,10),0,[width,height])
    return result(dict(in_bounds=bool((p>=0).all() and (p<=np.array([width,height])).all()),hpwl=wirelength(p,edges)),positions=p)
@model("D09-F08","Periodic electrostatic placement density","Zero-mean charge FFT Poisson solve on periodic density bins; returns potential and force proxy","normalized",dict(density=[[1.,1.],[1.,1.]]),dict(max_force=0.,mean_potential=0.))
def density_field(density: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    q=np.asarray(density,float);require(q.ndim==2 and 2<=min(q.shape)<=max(q.shape)<=128 and np.min(q)>=0,"Density grid")
    q-=q.mean();ky=2*math.pi*np.fft.fftfreq(q.shape[0]);kx=2*math.pi*np.fft.fftfreq(q.shape[1]);k2=ky[:,None]**2+kx[None,:]**2;v=np.fft.fft2(q);p=np.zeros_like(v);np.divide(v,k2,out=p,where=k2>0);phi=np.fft.ifft2(p).real;fx=np.fft.ifft2(-1j*kx[None,:]*p).real;fy=np.fft.ifft2(-1j*ky[:,None]*p).real
    return result(dict(max_force=np.max(np.hypot(fx,fy)),mean_potential=phi.mean()),potential=phi,force_x=fx,force_y=fy)
@model("D09-F12","Timing-driven net weighting","Explicit clipped criticality weights from slack and positive reference period","dimensionless",dict(slack=[0.,1.,2.],period=2.,max_weight=5.),dict(max_weight=5.,min_weight=1.))
def timing_weights(slack: 'list[_EDAAny]',period: 'float',max_weight: 'float') -> 'dict[str, _EDAAny]':
    positive(period=period);require(1<=len(slack)<=10000 and max_weight>=1,"Weights bounds");w=1+(max_weight-1)*np.clip(1-np.array(slack)/period,0,1)
    return result(dict(max_weight=w.max(),min_weight=w.min()),weights=w)
@model("D09-F13","Rectangular uniform wire-density congestion","RUDY-style bounding-box demand rasterization over uniform bins; not detailed-route legality","normalized",dict(positions=[[0.,0.],[2.,2.]],nets=[[0,1]],bins=2,width=2.,height=2.,capacity=1.),dict(total_demand=4.,overflow=0.))
def congestion(positions: 'list[_EDAAny]',nets: 'list[_EDAAny]',bins: 'int',width: 'float',height: 'float',capacity: 'float') -> 'dict[str, _EDAAny]':
    positive(width=width,height=height,capacity=capacity);require(1<=bins<=100 and all(0<=p[0]<=width and 0<=p[1]<=height for p in positions),"Bin bounds");wirelength(positions,nets)
    a=np.array(positions);g=np.zeros((bins,bins));dx=width/bins;dy=height/bins
    for net in nets:
        lo=a[net].min(axis=0);hi=a[net].max(axis=0);d=float(sum(hi-lo));x0=min(bins-1,int(lo[0]/dx));x1=min(bins-1,int(hi[0]/dx));y0=min(bins-1,int(lo[1]/dy));y1=min(bins-1,int(hi[1]/dy));g[y0:y1+1,x0:x1+1]+=d/((x1-x0+1)*(y1-y0+1))
    return result(dict(total_demand=g.sum(),overflow=np.maximum(g-capacity,0).sum()),demand=g)
@model("D09-F14","Region-constrained site placement","Exact bipartite matching with allowed region tags per cell and nearest legal site cost","grid",dict(anchors=[[0.,0.],[2.,0.]],sites=[[0.,0.],[2.,0.]],cell_regions=["A","B"],site_regions=["A","B"]),dict(cost=0.,placed=2))
def regions(anchors: 'list[_EDAAny]',sites: 'list[_EDAAny]',cell_regions: 'list[_EDAAny]',site_regions: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(1<=len(anchors)==len(cell_regions)<=len(sites)==len(site_regions)<=200 and all(len(p)==2 for p in anchors+sites) and len({tuple(p) for p in sites})==len(sites),"Region bounds")
    c=np.abs(np.array(anchors)[:,None,:]-np.array(sites)[None,:,:]).sum(2);c[np.not_equal.outer(cell_regions,site_regions)]=np.inf
    try:r,k=linear_sum_assignment(c)
    except ValueError:require(False,"No feasible region matching")
    return result(dict(cost=c[r,k].sum(),placed=len(k)),assignment=k,positions=np.array(sites)[k])
@model("D09-F16","FM-style hypergraph bisection","Single-vertex gain moves with locked vertices and count balance, retain best feasible prefix","cuts",dict(vertices=4,nets=[[0,1],[2,3],[0,1,2]],partition=[0,1,0,1],imbalance=2,passes=4),dict(cut=1.))
def fm(vertices: 'int',nets: 'list[_EDAAny]',partition: 'list[_EDAAny]',imbalance: 'int',passes: 'int') -> 'dict[str, _EDAAny]':
    require(2<=vertices<=100 and len(partition)==vertices and set(partition)=={0,1} and 0<=imbalance<=vertices and 1<=passes<=20 and all(2<=len(n)<=vertices and all(type(i)is int and 0<=i<vertices for i in n) for n in nets),"Hypergraph bounds")
    def cost(p: '_EDAAny') -> '_EDAAny':return sum(len({p[i] for i in n})==2 for n in nets)
    def legal(p: '_EDAAny') -> '_EDAAny':return abs(p.count(0)-p.count(1))<=imbalance and 0 in p and 1 in p
    require(legal(partition),"Initial balance invalid");p=partition.copy();best=cost(p)
    for _ in range(passes):
        q=p.copy();remaining=set(range(vertices));bestq=p.copy()
        while remaining:
            options=[]
            for i in remaining:
                r=q.copy();r[i]=1-r[i]
                if legal(r):options.append((cost(r),i,r))
            if not options:break
            c,i,q=min(options);remaining.remove(i)
            if c<cost(bestq):bestq=q.copy()
        if cost(bestq)>=best:break
        p=bestq;best=cost(p)
    return result(dict(cut=best,balance=abs(p.count(0)-p.count(1))),partition=p)
@model("D09-F18","Single-row cluster legalization","Abacus-style ordered quadratic displacement projection via isotonic regression, integer sites","grid",dict(targets=[0.,1.,2.],widths=[2,2,2],row_width=8),dict(legal=True,total_displacement=3.))
def legalize(targets: 'list[_EDAAny]',widths: 'list[_EDAAny]',row_width: 'int') -> 'dict[str, _EDAAny]':
    from sklearn.isotonic import IsotonicRegression
    require(1<=len(targets)==len(widths)<=1000 and all(type(w)is int and w>0 for w in widths) and sum(widths)<=row_width and 1<=row_width<=100000,"Row infeasible")
    idx=np.argsort(targets,kind="stable");w=np.array(widths)[idx];offset=np.r_[0,np.cumsum(w)[:-1]];t=np.array(targets)[idx]-offset;z=IsotonicRegression(y_min=0,y_max=row_width-sum(w)).fit_transform(np.arange(len(t)),t) if len(t)>1 else np.clip(t,0,row_width-sum(w));x=np.rint(z).astype(int)+offset;out=np.zeros(len(w),int);out[idx]=x
    return result(dict(legal=True,total_displacement=np.abs(out-targets).sum()),positions=out)
@model("D09-F19","Detailed placement pair swapping","Equal-size fixed-site swaps accepted only on wirelength improvement; legal sites retained","grid",dict(positions=[[0.,0.],[2.,0.],[1.,0.]],nets=[[0,1]],passes=3),dict(hpwl=1.))
def swaps(positions: 'list[_EDAAny]',nets: 'list[_EDAAny]',passes: 'int') -> 'dict[str, _EDAAny]':
    require(1<=len(positions)<=100 and len({tuple(p) for p in positions})==len(positions) and 1<=passes<=20,"Swap bounds");p=[list(x) for x in positions];cost=wirelength(p,nets)
    for _ in range(passes):
        for i,j in itertools.combinations(range(len(p)),2):
            p[i],p[j]=p[j],p[i];c=wirelength(p,nets)
            if c<cost:cost=c
            else:p[i],p[j]=p[j],p[i]
    return result(dict(hpwl=cost),positions=p)
@model("D09-F20","Multi-height row legalization","Rectangular integer site occupancy, bottom-left feasible multi-row placement","grid",dict(sizes=[[2,2],[1,1],[1,2]],columns=3,rows=3),dict(legal=True))
def multirow(sizes: 'list[_EDAAny]',columns: 'int',rows: 'int') -> 'dict[str, _EDAAny]':
    rectangles(sizes);require(1<=columns<=100 and 1<=rows<=100,"Row grid");p=pack(sizes,sorted(range(len(sizes)),key=lambda i:-sizes[i][1]),columns);require(height(p)<=rows,"No feasible greedy placement")
    return result(dict(legal=True,occupied_area=sum(w*h for w,h in sizes)),placements=p)

def graph_paths(rows: '_EDAAny',cols: '_EDAAny',start: '_EDAAny',goal: '_EDAAny',blocked: 'tuple[_EDAAny, ...]'=(),costs: '_EDAAny'=None) -> '_EDAAny':
    require(1<=rows<=80 and 1<=cols<=80,"Grid scope")
    start=tuple(start);goal=tuple(goal);blocked=set(map(tuple,blocked));require(all(len(p)==2 and all(type(i)is int for i in p) and 0<=p[0]<rows and 0<=p[1]<cols for p in [start,goal]+list(blocked)) and start not in blocked and goal not in blocked,"Invalid route endpoints")
    d={start:0.};prev={};q=[(0.,start)]
    while q:
        c,p=heapq.heappop(q)
        if c!=d[p]:continue
        if p==goal:
            path=[p]
            while path[-1]!=start:path.append(prev[path[-1]])
            return path[::-1]
        for x,y in ((p[0]-1,p[1]),(p[0]+1,p[1]),(p[0],p[1]-1),(p[0],p[1]+1)):
            n=(x,y)
            if 0<=x<rows and 0<=y<cols and n not in blocked:
                nc=c+1+(costs or {}).get(tuple(sorted([p,n])),0)
                if nc<d.get(n,math.inf):d[n]=nc;prev[n]=p;heapq.heappush(q,(nc,n))
    require(False,"Unroutable grid")
def edges(path: '_EDAAny') -> 'list[_EDAAny]':return [tuple(sorted([a,b])) for a,b in zip(path,path[1:])]
def negotiate(rows: '_EDAAny',cols: '_EDAAny',nets: '_EDAAny',capacity: '_EDAAny',iterations: '_EDAAny',history_weight: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    require(1<=len(nets)<=40 and 1<=iterations<=100 and 1<=capacity<=len(nets) and history_weight>0,"Routing scope")
    hist=Counter();paths=[];overflow=0
    for _ in range(iterations):
        usage=Counter();paths=[]
        for s,t in nets:
            penalties={e:hist[e]+5*max(0,n+1-capacity) for e,n in usage.items()};penalties.update({e:h for e,h in hist.items() if e not in penalties});p=graph_paths(rows,cols,s,t,costs=penalties);paths.append(p);usage.update(edges(p))
        overflow=sum(max(0,n-capacity) for n in usage.values())
        if overflow==0:break
        for e,n in usage.items():hist[e]+=history_weight*max(0,n-capacity)
    return paths,overflow
@model("D08-F11","PathFinder-style negotiated routing","Grid edges as programmable resources, historical/present congestion and bounded iterations; no device bitstream","grid",dict(rows=3,cols=3,nets=[[[0,0],[2,2]],[[0,2],[2,0]]],capacity=1,iterations=30,history_weight=2.),dict(overflow=0.))
def pathfinder(rows: 'int',cols: 'int',nets: 'list[_EDAAny]',capacity: 'int',iterations: 'int',history_weight: 'float') -> 'dict[str, _EDAAny]':
    p,o=negotiate(rows,cols,nets,capacity,iterations,history_weight);return result(dict(overflow=o,legal=o==0),paths=p)
@model("D10-F07","Negotiated grid congestion routing","Capacity-aware multi-net history iterations; legal only if returned overflow zero","grid",dict(rows=4,cols=4,nets=[[[0,0],[3,3]],[[0,3],[3,0]]],capacity=1,iterations=20,history_weight=2.),dict(overflow=0.))
def negotiated(rows: 'int',cols: 'int',nets: 'list[_EDAAny]',capacity: 'int',iterations: 'int',history_weight: 'float') -> 'dict[str, _EDAAny]':
    p,o=negotiate(rows,cols,nets,capacity,iterations,history_weight);return result(dict(overflow=o,legal=o==0),paths=p)
@model("D10-F04","Rectilinear Steiner tree for three terminals","Exact rectilinear median junction for one to three terminals; union of axis-aligned paths","grid",dict(terminals=[[0,0],[2,0],[1,2]]),dict(length=4.))
def steiner(terminals: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(2<=len(terminals)<=3 and all(len(p)==2 and all(type(x)is int and 0<=x<=1000 for x in p) for p in terminals),"Three-terminal scope")
    x,y=[sorted(p[i] for p in terminals)[len(terminals)//2] for i in (0,1)];es=set()
    for a,b in terminals:
        p=[(a,b)]
        while a!=x:a+=1 if a<x else -1;p.append((a,b))
        while b!=y:b+=1 if b<y else -1;p.append((a,b))
        es.update(edges(p))
    return result(dict(length=len(es)),edges=sorted(es),junction=[x,y])
@model("D10-F08","Transactional rip-up and reroute","Route changed nets on shared grid with fixed obstacles; old route is not mutated on failure","grid",dict(rows=4,cols=4,start=[0,0],goal=[3,3],old_path=[[0,0],[1,0],[2,0],[3,0],[3,1],[3,2],[3,3]],blocked=[[1,0]]),dict(length=6.,rerouted=True))
def ripup(rows: 'int',cols: 'int',start: 'list[_EDAAny]',goal: 'list[_EDAAny]',old_path: 'list[_EDAAny]',blocked: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(old_path and old_path[0]==start and old_path[-1]==goal,"Old route endpoints");p=graph_paths(rows,cols,start,goal,blocked);return result(dict(length=len(p)-1,rerouted=[list(x) for x in p]!=old_path),path=p,old_path=old_path)
@model("D10-F12","Straight differential-pair routing","Parallel axis-aligned equal-length pair with prescribed separation on empty channel","grid",dict(start=[0,0],goal=[5,0],separation=2),dict(length_mismatch=0.,separation=2.))
def diff_pair(start: 'list[_EDAAny]',goal: 'list[_EDAAny]',separation: 'int') -> 'dict[str, _EDAAny]':
    require(len(start)==len(goal)==2 and all(type(x)is int for x in start+goal) and 1<=separation<=1000 and start[1]==goal[1] and start[0]!=goal[0],"Straight channel scope")
    return result(dict(length_mismatch=0,separation=separation,length=abs(goal[0]-start[0])),routes=[ [start,goal],[[start[0],start[1]+separation],[goal[0],goal[1]+separation]]])
@model("D10-F13","Length matching rectangular meander","One horizontal trace, widen path by rectangular detour within given channel; exact even-grid addition","grid",dict(length=10,target=16,available_height=4),dict(length=16.,mismatch=0.))
def lengthmatch(length: 'int',target: 'int',available_height: 'int') -> 'dict[str, _EDAAny]':
    require(1<=length<=10000 and target>=length and (target-length)%2==0 and (target-length)//2<=available_height,"Infeasible meander");h=(target-length)//2
    p=[[0,0],[0,h],[length,h],[length,0]] if h else [[0,0],[length,0]]
    return result(dict(length=sum(abs(a[0]-b[0])+abs(a[1]-b[1]) for a,b in zip(p,p[1:])),mismatch=0),route=p)
@model("D10-F14","Parallel grounded shielding geometry","Straight signal track, two parallel shield tracks with ground endpoint IDs and spacing; no EM qualification","grid",dict(length=10,spacing=2,channel_width=6,ground_id="VSS"),dict(shields=2.,min_spacing=2.))
def shield(length: 'int',spacing: 'int',channel_width: 'int',ground_id: 'str') -> 'dict[str, _EDAAny]':
    require(length>0 and spacing>0 and 2*spacing<=channel_width and bool(ground_id),"Shield feasibility")
    return result(dict(shields=2,min_spacing=spacing),signal=[[0,spacing],[length,spacing]],shield_routes=[dict(net=ground_id,points=[[0,0],[length,0]]),dict(net=ground_id,points=[[0,2*spacing],[length,2*spacing]])])
@model("D10-F15","Layer assignment dynamic programming","Sequence of wire segments with allowed layers and layer costs; exact min sum wire+via cost","cost",dict(allowed=[[0,1],[1],[0,1]],costs=[[1.,2.],[1.,1.],[1.,2.]],via_cost=3.),dict(cost=5.,vias=0.))
def layers(allowed: 'list[_EDAAny]',costs: 'list[_EDAAny]',via_cost: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(via_cost=via_cost);require(1<=len(allowed)==len(costs)<=1000 and all(a and all(type(j)is int and 0<=j<len(c) for j in a) and min(c)>=0 for a,c in zip(allowed,costs)),"Layer model")
    d={j:(costs[0][j],[j]) for j in allowed[0]}
    for a,c in zip(allowed[1:],costs[1:]):d={j:min((v+c[j]+via_cost*(k!=j),p+[j]) for k,(v,p) in d.items()) for j in a}
    v,p=min(d.values());return result(dict(cost=v,vias=sum(a!=b for a,b in zip(p,p[1:]))),layer_assignment=p)
@model("D10-F19","Useful clock skew feasibility LP","Minimize maximum skew magnitude under linear setup/hold interval differences","ns",dict(lower=[-1.],upper=[2.],edges_spec=[[0,1]],clocks=2),dict(max_skew=0.))
def useful_skew(lower: 'list[_EDAAny]',upper: 'list[_EDAAny]',edges_spec: 'list[_EDAAny]',clocks: 'int') -> 'dict[str, _EDAAny]':
    require(2<=clocks<=100 and len(lower)==len(upper)==len(edges_spec)<=1000 and all(l<=u for l,u in zip(lower,upper)),"Skew bounds");A=[];b=[]
    for (i,j),l,u in zip(edges_spec,lower,upper):
        require(type(i)is int and type(j)is int and 0<=i<clocks and 0<=j<clocks and i!=j,"Clock edge");v=np.zeros(clocks+1);v[j]=1;v[i]=-1;A.extend([v,-v]);b.extend([u,-l])
    for i in range(clocks):
        v=np.zeros(clocks+1);v[i]=1;v[-1]=-1;A.append(v);v=v.copy();v[i]=-1;A.append(v);b.extend([0,0])
    c=np.r_[np.zeros(clocks),1.];r=linprog(c,A_ub=A,b_ub=b,bounds=[(0,0)]+[(None,None)]*(clocks-1)+[(0,None)],method="highs");require(r.success,"Infeasible skew constraints")
    return result(dict(max_skew=r.x[-1]),skew=r.x[:-1])
@model("D10-F20","Clock buffer feasible sizing","Choose lowest supplied power candidate satisfying RC delay and slew bounds","SI",dict(resistances=[100.,50.],powers=[1.,2.],capacitance=1e-12,max_delay=5e-11,max_slew=2e-10),dict(chosen=1.))
def clock_size(resistances: 'list[_EDAAny]',powers: 'list[_EDAAny]',capacitance: 'float',max_delay: 'float',max_slew: 'float') -> 'dict[str, _EDAAny]':
    positive(capacitance=capacitance,max_delay=max_delay,max_slew=max_slew);require(1<=len(resistances)==len(powers)<=1000 and min(resistances)>0 and min(powers)>=0,"Library")
    a=[(powers[i],i,r) for i,r in enumerate(resistances) if .69*r*capacitance<=max_delay and 2.2*r*capacitance<=max_slew];require(a,"No feasible buffer");p,i,r=min(a)
    return result(dict(chosen=i,power=p,delay=.69*r*capacitance,slew=2.2*r*capacitance))
@model("D12-F18","Power mesh parallel strap sizing","Discrete equal parallel conductors under current density, drop and routing area constraints","SI",dict(current=.1,length=.001,rho=2e-8,thickness=1e-6,width=1e-5,max_drop=.1,max_j=1e10,max_straps=100),dict(feasible=True))
def straps(current: 'float',length: 'float',rho: 'float',thickness: 'float',width: 'float',max_drop: 'float',max_j: 'float',max_straps: 'int') -> 'dict[str, _EDAAny]':
    positive(current=current,length=length,rho=rho,thickness=thickness,width=width,max_drop=max_drop,max_j=max_j);require(1<=max_straps<=10000,"Strap bound")
    n=max(1,math.ceil(max(current*rho*length/(width*thickness*max_drop),current/(width*thickness*max_j))));require(n<=max_straps,"Infeasible mesh");return result(dict(feasible=True,straps=n,area=n*width*length,drop=current*rho*length/(n*width*thickness)))
@model("D12-F19","Voltage-island constrained assignment","Exact enumeration up to 12 cells, two voltage domains, unary energy and crossing penalty","cost",dict(cost_low=[1.,4.],cost_high=[3.,1.],edges_spec=[[0,1]],crossing_penalty=.5),dict(cost=2.5))
def islands(cost_low: 'list[_EDAAny]',cost_high: 'list[_EDAAny]',edges_spec: 'list[_EDAAny]',crossing_penalty: 'float') -> 'dict[str, _EDAAny]':
    n=len(cost_low);require(1<=n==len(cost_high)<=12 and min(cost_low+cost_high)>=0 and crossing_penalty>=0 and all(len(e)==2 and all(type(i)is int and 0<=i<n for i in e) for e in edges_spec),"Island scope")
    q=min((sum((cost_low if v==0 else cost_high)[i] for i,v in enumerate(p))+crossing_penalty*sum(p[i]!=p[j] for i,j in edges_spec),p) for p in itertools.product([0,1],repeat=n));return result(dict(cost=q[0]),islands=q[1])
@model("D12-F20","Feasible multi-objective power Pareto front","Exact nondominated filter over supplied measured power, delay, area triples and timing constraint","cost",dict(points=[[1.,2.,3.],[2.,1.,3.],[3.,3.,4.]],max_delay=3.),dict(pareto_count=2.))
def power_pareto(points: 'list[_EDAAny]',max_delay: 'float') -> 'dict[str, _EDAAny]':
    positive(max_delay=max_delay);require(1<=len(points)<=2000 and all(len(p)==3 and min(p)>=0 for p in points),"Objective triples");q=[i for i,p in enumerate(points) if p[1]<=max_delay]
    front=[i for i in q if not any(all(a<=b for a,b in zip(points[j],points[i])) and any(a<b for a,b in zip(points[j],points[i])) for j in q)]
    return result(dict(pareto_count=len(front)),indices=front,points=[points[i] for i in front])
