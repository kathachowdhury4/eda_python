"""Sparse routing, placement optimization and exact geometry/physical-design algorithms."""
from typing import Any as _EDAAny
import math,heapq,itertools
from collections import Counter,deque
from fractions import Fraction
from functools import lru_cache
import numpy as np
from scipy.optimize import linprog,minimize
from scipy.sparse import coo_matrix,kron,eye,hstack
from scipy.linalg import eigh
from ..spec import result,require,positive,nonnegative
from ..wave5_layout import rectangles,wirelength

def clb(luts: '_EDAAny',luts_per_clb: '_EDAAny',pins_per_clb: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(luts)<=1000 and 1<=luts_per_clb<=32 and 1<=pins_per_clb<=100,'CLB bounds')
    index={};mask=[];names=[];groups=[];active=[]
    for item in luts:
        pins=set(item['inputs']);require(len(pins)<=pins_per_clb,'LUT pin budget')
        b=0
        for x in pins:b|=1<<index.setdefault(x,len(index))
        chosen=None
        for i in active:
            if (mask[i]|b).bit_count()<=pins_per_clb:chosen=i;break
        if chosen is None:chosen=len(groups);groups.append([item['name']]);mask.append(b);active.append(chosen)
        else:groups[chosen].append(item['name']);mask[chosen]|=b
        if len(groups[chosen])==luts_per_clb:active.remove(chosen)
    inv=list(index)
    def names(b: '_EDAAny') -> '_EDAAny':
        q=[]
        while b:
            t=b&-b;b^=t;q.append(inv[t.bit_length()-1])
        return sorted(q)
    return result(dict(clbs=len(groups)),groups=[dict(members=g,pins=names(b)) for g,b in zip(groups,mask)])

def _pack(sizes: '_EDAAny',perm: '_EDAAny',cols: '_EDAAny') -> 'list[_EDAAny]':
    # Column bitsets, each bit a occupied integer row. Exact bottom-left rule.
    occupied=[0]*cols;out={}
    for i in perm:
        w,h=sizes[i];require(w<=cols,'cell width');win=(1<<h)-1;best=None
        for x in range(cols-w+1):
            union=0
            for b in occupied[x:x+w]:union|=b
            y=0
            while union&(win<<y):
                hit=union&(win<<y);y=hit.bit_length()
            if best is None or (y,x)<best:best=(y,x)
            if y==0:break
        y,x=best;out[i]=[x,y,w,h]
        for j in range(x,x+w):occupied[j]|=win<<y
    return [out[i] for i in range(len(sizes))]

def multirow(sizes: '_EDAAny',columns: '_EDAAny',rows: '_EDAAny') -> 'dict[str, _EDAAny]':
    rectangles(sizes);require(1<=columns<=100 and 1<=rows<=100,'row grid')
    p=_pack(sizes,sorted(range(len(sizes)),key=lambda i:-sizes[i][1]),columns);require(max(y+h for x,y,w,h in p)<=rows,'no greedy packing')
    return result(dict(legal=True,occupied_area=sum(w*h for w,h in sizes)),placements=p)

def anneal(sizes: '_EDAAny',columns: '_EDAAny',steps: '_EDAAny',seed: '_EDAAny') -> 'dict[str, _EDAAny]':
    rectangles(sizes);require(1<=columns<=100 and 1<=steps<=5000,'annealing bounds');rng=np.random.default_rng(seed);perm=list(range(len(sizes)))
    @lru_cache(maxsize=2048)
    def pack(q: '_EDAAny') -> '_EDAAny':return _pack(sizes,q,columns)
    def height(p: '_EDAAny') -> '_EDAAny':return max(y+h for x,y,w,h in p)
    best=pack(tuple(perm));cost=height(best)
    for k in range(steps):
        if len(perm)<2:break
        a,b=rng.choice(len(perm),2,replace=False);q=perm.copy();q[a],q[b]=q[b],q[a];r=pack(tuple(q));d=height(r)-cost
        if d<=0 or rng.random()<math.exp(-d/max(.01,1-k/steps)):perm=q;cost=height(r)
        if height(r)<height(best):best=r
    return result(dict(height=height(best),area=height(best)*columns),placements=best)

def bstar(sizes: '_EDAAny',left: '_EDAAny',right: '_EDAAny') -> 'dict[str, _EDAAny]':
    rectangles(sizes);n=len(sizes);require(len(left)==len(right)==n,'tree width');seen=set();out={};stack=[(0,0)]
    while stack:
        i,x=stack.pop();require(type(i)is int and 0<=i<n and i not in seen,'invalid B-star tree');seen.add(i);w,h=sizes[i]
        blocked=sorted((b,b+d) for a,b,c,d in out.values() if a<x+w and x<a+c);y=0
        for lo,hi in blocked:
            if y+h<=lo:break
            if y<hi:y=hi
        out[i]=[x,y,w,h]
        if right[i]!=-1:stack.append((right[i],x))
        if left[i]!=-1:stack.append((left[i],x+w))
    require(len(seen)==n,'disconnected tree');p=[out[i] for i in range(n)]
    return result(dict(area=max(x+w for x,y,w,h in p)*max(y+h for x,y,w,h in p)),placements=p)

def analytic(positions: '_EDAAny',sizes: '_EDAAny',nets: '_EDAAny',width: '_EDAAny',height: '_EDAAny',steps: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(width=width,height=height);require(len(positions)==len(sizes)<=40 and 1<=steps<=500 and all(len(s)==2 and 0<s[0]<=width and 0<s[1]<=height for s in sizes),'placement domain')
    wirelength(positions,nets);S=np.asarray(sizes,float);q=np.asarray(positions,float);n=len(q)
    bounds=[(S[i,j]/2,([width,height][j]-S[i,j]/2)) for i in range(n) for j in range(2)]
    u,v=np.tril_indices(n,-1);half=(S[u]+S[v])/2
    ee=[(i,j) for net in nets for i,j in zip(net,net[1:])];a,b=np.asarray(ee,dtype=int).reshape(-1,2).T
    def f(x: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        p=x.reshape(-1,2);g=np.zeros_like(p);d=p[a]-p[b]
        e=float(np.sum(d*d));np.add.at(g,a,2*d);np.add.at(g,b,-2*d)
        d=p[u]-p[v];over=np.maximum(0,half-abs(d));area=over[:,0]*over[:,1];e+=50*float(area@area)
        deriv=-100*area[:,None]*over[:,::-1]*np.sign(d)*(over>0)
        np.add.at(g,u,deriv);np.add.at(g,v,-deriv)
        return e,g.ravel()
    r=minimize(f,q.ravel(),jac=True,bounds=bounds,method='L-BFGS-B',options={'maxiter':steps,'ftol':1e-12})
    p=r.x.reshape(-1,2);ok=all(lo-1e-8<=v<=hi+1e-8 for v,(lo,hi) in zip(r.x,bounds))
    return result(dict(in_bounds=ok,energy=r.fun,hpwl=wirelength(p,nets),converged=bool(r.success)),positions=p)

def force(positions: '_EDAAny',edges: '_EDAAny',width: '_EDAAny',height: '_EDAAny',steps: '_EDAAny',spring: '_EDAAny',repulsion: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(width=width,height=height,spring=spring);nonnegative(repulsion=repulsion);require(1<=len(positions)<=100 and 1<=steps<=1000 and all(len(e)==2 for e in edges),'graph scope')
    wirelength(positions,edges);p=np.asarray(positions,float);n=len(p);u,v=np.tril_indices(n,-1);a,b=np.asarray(edges,dtype=int).reshape(-1,2).T
    for _ in range(steps):
        f=np.zeros_like(p);d=spring*(p[b]-p[a]);np.add.at(f,a,d);np.add.at(f,b,-d)
        d=p[u]-p[v];z=repulsion*d/(np.sum(d*d,axis=1)+.01)[:,None]**1.5
        np.add.at(f,u,z);np.add.at(f,v,-z);p=np.clip(p+.05*np.clip(f,-10,10),0,[width,height])
    return result(dict(in_bounds=bool((p>=0).all() and (p<=np.array([width,height])).all()),hpwl=wirelength(p,edges)),positions=p)

def density_field(density: '_EDAAny') -> 'dict[str, _EDAAny]':
    q=np.asarray(density,float);require(q.ndim==2 and 2<=min(q.shape)<=max(q.shape)<=128 and np.min(q)>=0,'density grid')
    scale=max(float(q.max()),np.finfo(float).tiny);q=q/scale;q-=q.mean()
    ny,nx=q.shape;ky=2*math.pi*np.fft.fftfreq(ny);kx=2*math.pi*np.fft.rfftfreq(nx)
    K=ky[:,None]**2+kx[None,:]**2;P=np.fft.rfft2(q);P[0,0]=0
    np.divide(P,K,out=P,where=K>0)
    phi=np.fft.irfft2(P,s=q.shape)*scale
    dx=-1j*kx[None,:]*P;dy=-1j*ky[:,None]*P
    if nx%2==0:dx[:,-1]=0
    if ny%2==0:dy[ny//2,:]=0
    fx=np.fft.irfft2(dx,s=q.shape)*scale;fy=np.fft.irfft2(dy,s=q.shape)*scale
    return result(dict(max_force=np.max(np.hypot(fx,fy)),mean_potential=float(np.mean(phi/scale)*scale)),potential=phi,force_x=fx,force_y=fy)

def spectral(adjacency: '_EDAAny') -> 'dict[str, _EDAAny]':
    a=np.asarray(adjacency,float);require(a.ndim==2 and a.shape[0]==a.shape[1] and 2<=len(a)<=200 and np.allclose(a,a.T) and np.all(a>=0) and np.allclose(np.diag(a),0),'graph')
    scale=float(a.max());require(scale>0,'disconnected graph');q=a/scale
    w,v=eigh(np.diag(q.sum(axis=1))-q,subset_by_index=(0,1));require(w[1]>1e-12,'disconnected or numerically unresolved graph')
    p=np.argsort(v[:,1]);left=p[:len(p)//2];right=p[len(p)//2:]
    return result(dict(cut_weight=float(np.sum(q[np.ix_(left,right)])*scale),lambda2=float(w[1]*scale)),partitions=[left,right],fiedler=v[:,1])

def _grid(rows: '_EDAAny',cols: '_EDAAny',points: '_EDAAny') -> None:
    require(1<=rows<=80 and 1<=cols<=80 and all(len(p)==2 and all(type(v)is int for v in p) and 0<=p[0]<rows and 0<=p[1]<cols for p in points),'grid endpoints')
def _astar(rows: '_EDAAny',cols: '_EDAAny',s: '_EDAAny',t: '_EDAAny',blocked: 'tuple[_EDAAny, ...]'=(),usage: '_EDAAny'=None,hist: '_EDAAny'=None,capacity: 'int'=1) -> '_EDAAny':
    blocked=set(blocked);require(s not in blocked and t not in blocked,'blocked endpoint')
    def h(i: '_EDAAny') -> '_EDAAny':return abs(i//cols-t//cols)+abs(i%cols-t%cols)
    d={s:0.};prev={};q=[(h(s),h(s),0.,s)]
    while q:
        _,_,g,i=heapq.heappop(q)
        if g!=d[i]:continue
        if i==t:
            path=[i]
            while i!=s:i=prev[i];path.append(i)
            return path[::-1]
        r,c=divmod(i,cols);nbr=[]
        if r:nbr.append(i-cols)
        if r+1<rows:nbr.append(i+cols)
        if c:nbr.append(i-1)
        if c+1<cols:nbr.append(i+1)
        for j in nbr:
            if j in blocked:continue
            e=(min(i,j),max(i,j));cost=g+1
            if usage is not None:cost+=hist.get(e,0)+5*max(0,usage.get(e,0)+1-capacity)
            if cost<d.get(j,math.inf):d[j]=cost;prev[j]=i;hj=h(j);heapq.heappush(q,(cost+hj,hj,cost,j))
    raise ValueError('unroutable grid')
def ripup(rows: '_EDAAny',cols: '_EDAAny',start: '_EDAAny',goal: '_EDAAny',old_path: '_EDAAny',blocked: '_EDAAny') -> 'dict[str, _EDAAny]':
    _grid(rows,cols,[start,goal]+blocked);require(old_path and old_path[0]==start and old_path[-1]==goal,'old path endpoints')
    v=lambda p:p[0]*cols+p[1];path=[list(divmod(i,cols)) for i in _astar(rows,cols,v(start),v(goal),list(map(v,blocked)))]
    return result(dict(length=len(path)-1,rerouted=path!=old_path),path=path,old_path=old_path)

def negotiate(rows: '_EDAAny',cols: '_EDAAny',nets: '_EDAAny',capacity: '_EDAAny',iterations: '_EDAAny',history_weight: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(nets)<=40 and 1<=iterations<=100 and 1<=capacity<=len(nets) and history_weight>0 and all(len(n)==2 for n in nets),'routing scope')
    _grid(rows,cols,[p for n in nets for p in n]);v=lambda p:p[0]*cols+p[1];hist=Counter();best=None
    for _ in range(iterations):
        usage=Counter();paths=[]
        for s,t in nets:
            q=_astar(rows,cols,v(s),v(t),usage=usage,hist=hist,capacity=capacity);paths.append(q);usage.update((min(i,j),max(i,j)) for i,j in zip(q,q[1:]))
        overflow=sum(max(0,n-capacity) for n in usage.values());score=(overflow,sum(len(x) for x in paths))
        if best is None or score<best[0]:best=(score,paths)
        if overflow==0:break
        for e,n in usage.items():hist[e]+=history_weight*max(0,n-capacity)
    (over,_),q=best
    return result(dict(overflow=over,legal=over==0),paths=[[list(divmod(i,cols)) for i in path] for path in q])

def flow(vertices: '_EDAAny',edge_specs: '_EDAAny',commodities: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(2<=vertices<=50 and 1<=len(edge_specs)<=200 and 1<=len(commodities)<=20,'flow bounds');m=len(edge_specs);k=len(commodities);row=[];col=[];val=[];cap=[];c=[]
    for j,(u,v,q,w) in enumerate(edge_specs):
        require(type(u)is int and type(v)is int and 0<=u<vertices and 0<=v<vertices and u!=v and q>=0 and w>=0,'edge bounds')
        row.extend([u,v]);col.extend([j,j]);val.extend([1,-1]);cap.append(q);c.append(w)
    B=coo_matrix((val,(row,col)),shape=(vertices,m)).tocsc();b=np.zeros((k,vertices))
    for i,(u,v,q) in enumerate(commodities):
        require(type(u)is int and type(v)is int and 0<=u<vertices and 0<=v<vertices and u!=v and q>0,'commodity')
        b[i,u]=q;b[i,v]=-q
    A=kron(eye(k),B,format='csc');U=hstack([eye(m,format='csc')]*k,format='csc')
    r=linprog(np.tile(c,k),A_ub=U,b_ub=cap,A_eq=A,b_eq=b.ravel(),bounds=(0,None),method='highs');require(r.success,'flow infeasible')
    return result(dict(cost=r.fun,flow_conservation_error=np.max(abs(A@r.x-b.ravel()))),flows=r.x.reshape(k,m))

def layers(allowed: '_EDAAny',costs: '_EDAAny',via_cost: '_EDAAny') -> 'dict[str, _EDAAny]':
    nonnegative(via_cost=via_cost);require(1<=len(allowed)==len(costs)<=1000 and all(a and all(type(j)is int and 0<=j<len(c) for j in a) and min(c)>=0 for a,c in zip(allowed,costs)),'layer model')
    d={j:(costs[0][j],i) for i,j in enumerate(sorted(set(allowed[0])))};parents=[]
    for a,c in zip(allowed[1:],costs[1:]):
        best=sorted(d,key=lambda j:(d[j][0],d[j][1]))[:2];nextd={};parent={}
        for j in set(a):
            opts=[]
            if j in d:opts.append((d[j][0]+c[j],d[j][1],j))
            k=next((k for k in best if k!=j),None)
            if k is not None:opts.append((d[k][0]+c[j]+via_cost,d[k][1],k))
            v,r,k=min(opts);nextd[j]=(v,r);parent[j]=k
        seq=sorted(nextd,key=lambda j:(nextd[j][1],j));d={j:(nextd[j][0],i) for i,j in enumerate(seq)};parents.append(parent)
    j=min(d,key=lambda j:d[j]);cost=d[j][0];p=[j]
    for parent in reversed(parents):j=parent[j];p.append(j)
    p=p[::-1];return result(dict(cost=cost,vias=sum(a!=b for a,b in zip(p,p[1:]))),layer_assignment=p)

def useful_skew(lower: '_EDAAny',upper: '_EDAAny',edges_spec: '_EDAAny',clocks: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(2<=clocks<=100 and len(lower)==len(upper)==len(edges_spec)<=1000 and all(l<=u for l,u in zip(lower,upper)),'skew bounds');rows=[];cols=[];data=[];b=[]
    def add(entries: '_EDAAny',lim: '_EDAAny') -> None:
        i=len(b)
        for j,v in entries:rows.append(i);cols.append(j);data.append(v)
        b.append(lim)
    for (i,j),l,u in zip(edges_spec,lower,upper):
        require(type(i)is int and type(j)is int and 0<=i<clocks and 0<=j<clocks and i!=j,'clock edge')
        add([(i,-1),(j,1)],u);add([(i,1),(j,-1)],-l)
    # If zero satisfies all interval constraints it is a proven global optimum.
    if all(l<=0<=u for l,u in zip(lower,upper)):return result(dict(max_skew=0.),skew=[0.]*clocks)
    for i in range(clocks):add([(i,1),(clocks,-1)],0);add([(i,-1),(clocks,-1)],0)
    A=coo_matrix((data,(rows,cols)),shape=(len(b),clocks+1)).tocsc()
    r=linprog(np.r_[np.zeros(clocks),1.],A_ub=A,b_ub=b,bounds=[(0,0)]+[(None,None)]*(clocks-1)+[(0,None)],method='highs');require(r.success,'infeasible skew')
    return result(dict(max_skew=r.x[-1]),skew=r.x[:-1])

def hierarchy(cells: '_EDAAny',top: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(cells)<=100 and top in cells,'cell scope');active=set();cache={}
    def expand(name: '_EDAAny') -> '_EDAAny':
        require(name in cells and name not in active,'hierarchy cycle or unknown cell')
        if name in cache:return cache[name]
        active.add(name);c=cells[name];flat=[];depth=1
        for r in c['rects']:
            a,b,d,e=r['box'];layer=r['layer'];require(all(type(i)is int for i in [a,b,d,e,layer]) and a<d and b<e,'integer rectangle');flat.append((layer,a,b,d,e))
        for i in c['instances']:
            q,w=i['offset'];require(type(q)is int and type(w)is int,'integer translation');sub,dep=expand(i['cell']);depth=max(depth,dep+1);require(depth<=20 and len(flat)+len(sub)<=10000,'hierarchy budget')
            flat.extend((layer,a+q,b+w,d+q,e+w) for layer,a,b,d,e in sub)
        require(len(flat)<=10000,'flatten budget');active.remove(name);cache[name]=(flat,depth);return cache[name]
    flat,_=expand(top);return result(dict(rectangles=len(flat),area=sum((d-a)*(e-b) for _,a,b,d,e in flat)),flat=[dict(layer=l,box=[a,b,d,e]) for l,a,b,d,e in flat])

def panel(panel_w: '_EDAAny',panel_h: '_EDAAny',board_w: '_EDAAny',board_h: '_EDAAny',gap: '_EDAAny',margin: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(panel_w=panel_w,panel_h=panel_h,board_w=board_w,board_h=board_h);nonnegative(gap=gap,margin=margin)
    P,Q,w,h,g,m=map(Fraction,(panel_w,panel_h,board_w,board_h,gap,margin))
    a=max(0,(P-2*m+g)//(w+g));b=max(0,(Q-2*m+g)//(h+g))
    return result(dict(count=a*b,columns=a,rows=b))
def bga(rows: '_EDAAny',cols: '_EDAAny',pitch: '_EDAAny',diameter: '_EDAAny',min_clearance: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(pitch=pitch,diameter=diameter);nonnegative(min_clearance=min_clearance);require(rows>0 and cols>0 and 2<=rows*cols<=10000,'array bounds')
    c=Fraction(pitch)-Fraction(diameter)
    return result(dict(minimum_clearance_m=float(c),passes=c>=Fraction(min_clearance),balls=rows*cols))

def straps(current: '_EDAAny',length: '_EDAAny',rho: '_EDAAny',thickness: '_EDAAny',width: '_EDAAny',max_drop: '_EDAAny',max_j: '_EDAAny',max_straps: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(current=current,length=length,rho=rho,thickness=thickness,width=width,max_drop=max_drop,max_j=max_j);require(1<=max_straps<=10000,'strap bound')
    I,L,r,t,w,V,J=map(Fraction,(current,length,rho,thickness,width,max_drop,max_j));n=max(1,math.ceil(max(I*r*L/(w*t*V),I/(w*t*J))));require(n<=max_straps,'infeasible mesh')
    return result(dict(feasible=True,straps=n,area=float(n*w*L),drop=float(I*r*L/(n*w*t))))

def islands(cost_low: '_EDAAny',cost_high: '_EDAAny',edges_spec: '_EDAAny',crossing_penalty: '_EDAAny') -> 'dict[str, _EDAAny]':
    n=len(cost_low);require(1<=n==len(cost_high)<=12 and min(cost_low+cost_high)>=0 and crossing_penalty>=0 and all(len(e)==2 and all(type(i)is int and 0<=i<n for i in e) for e in edges_spec),'island scope')
    # Exhaustive SIMD enumeration; lexicographic row order is maintained.
    U=(np.arange(1<<n)[:,None]>>np.arange(n-1,-1,-1))&1
    C=np.sum(np.where(U,np.asarray(cost_high),np.asarray(cost_low)),axis=1)
    if edges_spec:
        i,j=np.asarray(edges_spec).T;C+=crossing_penalty*np.count_nonzero(U[:,i]!=U[:,j],axis=1)
    k=int(np.argmin(C));return result(dict(cost=C[k]),islands=U[k])

def power_pareto(points: '_EDAAny',max_delay: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(max_delay=max_delay);require(1<=len(points)<=2000 and all(len(p)==3 and min(p)>=0 for p in points),'objective triples')
    q=sorted((p[0],p[1],p[2],i) for i,p in enumerate(points) if p[1]<=max_delay);delays=sorted({a[1] for a in q});r={d:i+1 for i,d in enumerate(delays)};tree=[math.inf]*(len(r)+1);front=[]
    def query(i: '_EDAAny') -> '_EDAAny':
        v=math.inf
        while i:v=min(v,tree[i]);i-=i&-i
        return v
    def update(i: '_EDAAny',v: '_EDAAny') -> None:
        while i<len(tree):tree[i]=min(tree[i],v);i+=i&-i
    for (a,b),g in itertools.groupby(q,key=lambda v:v[:2]):
        group=list(g);j=r[b];lowest=group[0][2];previous=query(j)
        if previous>lowest:front.extend(i for _,_,c,i in group if c==lowest)
        update(j,lowest)
    front.sort();return result(dict(pareto_count=len(front)),indices=front,points=[points[i] for i in front])
