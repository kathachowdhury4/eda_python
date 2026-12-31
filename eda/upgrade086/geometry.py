"""CAD surface cleanup and structured grid operations with explicit limits."""
from typing import Any as _EDAAny
import numpy as np
from scipy.spatial import cKDTree
from ..spec import require

def heal(vertices: '_EDAAny',triangles: '_EDAAny',tolerance: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    v=np.asarray(vertices,float);t=np.asarray(triangles)
    require(v.ndim==2 and v.shape[1]==3 and 3<=len(v)<=100000 and np.isfinite(v).all() and t.ndim==2 and t.shape[1]==3 and t.dtype.kind in 'iu' and len(t)>0 and t.min()>=0 and t.max()<len(v) and tolerance>0,"Triangle surface cleanup")
    # Greedy representative within actual tolerance; no transitive long-distance merge.
    tree=cKDTree(v);owner=np.full(len(v),-1,int);representatives=[]
    for i,p in enumerate(v):
        if owner[i]>=0:continue
        k=len(representatives);representatives.append(p)
        for j in tree.query_ball_point(p,tolerance):
            if owner[j]<0:owner[j]=k
    r=np.asarray(representatives);f=owner[t];good=np.array([len(set(x))==3 for x in f]);f=f[good]
    area=np.linalg.norm(np.cross(r[f[:,1]]-r[f[:,0]],r[f[:,2]]-r[f[:,0]]),axis=1)
    f=f[area>tolerance**2*1e-6]
    _,idx=np.unique(np.sort(f,axis=1),axis=0,return_index=True);f=f[np.sort(idx)]
    require(len(f)>0,"Empty healed surface");edges,count=np.unique(np.sort(np.vstack([f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]]),axis=1),axis=0,return_counts=True)
    return dict(vertices=r.tolist(),triangles=f.tolist(),merged=len(v)-len(r),removed=len(t)-len(f),nonmanifold_edges=edges[count>2].tolist(),open_edges=edges[count==1].tolist())
def prism(vertices: '_EDAAny',triangles: '_EDAAny',normal: '_EDAAny',thickness: '_EDAAny',layers: 'int') -> 'dict[_EDAAny, _EDAAny]':
    v=np.asarray(vertices,float);t=np.asarray(triangles);n=np.asarray(normal,float)
    require(v.ndim==2 and v.shape[1]==3 and t.ndim==2 and t.shape[1]==3 and t.dtype.kind in 'iu' and t.min()>=0 and t.max()<len(v) and n.shape==(3,) and np.linalg.norm(n)>0 and thickness>0 and type(layers) is int and 1<=layers<=100,"Prism extrusion")
    n=n/np.linalg.norm(n);cross=np.cross(v[t[:,1]]-v[t[:,0]],v[t[:,2]]-v[t[:,0]])
    require(np.all(cross@n>0),"Oriented planar faces required")
    require(np.ptp(v@n)<=1e-9*max(1,np.ptp(v,axis=0).max()),"Planar prism base")
    x=np.vstack([v+i*thickness/layers*n for i in range(layers+1)])
    p=np.vstack([np.hstack([t+i*len(v),t+(i+1)*len(v)]) for i in range(layers)])
    return dict(nodes=x.tolist(),prisms=p.tolist(),volume=float((cross@n).sum()*thickness/2))
def partition(nodes: '_EDAAny',tets: '_EDAAny',parts: 'int') -> 'dict[_EDAAny, _EDAAny]':
    x=np.asarray(nodes,float);t=np.asarray(tets)
    require(x.ndim==2 and x.shape[1]==3 and t.ndim==2 and t.shape[1]==4 and t.dtype.kind in 'iu' and t.min()>=0 and t.max()<len(x) and type(parts) is int and 1<=parts<=len(t),"Mesh partition")
    center=x[t].mean(1);order=np.argsort(center[:,np.argmax(np.ptp(center,axis=0))],kind='stable');owner=np.empty(len(t),int)
    for rank,chunk in enumerate(np.array_split(order,parts)):owner[chunk]=rank
    allnodes=[set(t[owner==rank].ravel()) for rank in range(parts)]
    shared=[]
    for i in range(parts):
        for j in range(i+1,parts):
            overlap=sorted(allnodes[i]&allnodes[j])
            if overlap:shared.append([i,j,[int(k) for k in overlap]])
    return dict(owner=owner.tolist(),halo=shared,element_counts=np.bincount(owner,minlength=parts).tolist())
def route(grid: '_EDAAny',start: '_EDAAny',end: '_EDAAny',via_cost: 'int'=4) -> 'dict[_EDAAny, _EDAAny]':
    """3D Manhattan A* with explicit layer transition cost and occupied cells."""
    import heapq
    g=np.asarray(grid);start=tuple(start);end=tuple(end);require(g.ndim==3 and g.size<=500000 and via_cost>=1 and len(start)==len(end)==3,"Routing budget")
    def valid(p: '_EDAAny') -> '_EDAAny':return all(0<=p[i]<g.shape[i] for i in range(3)) and g[p]==0
    require(valid(start) and valid(end),"Blocked endpoints");q=[(0,0,start)];dist={start:0};prev={}
    while q:
        _,cost,p=heapq.heappop(q)
        if cost!=dist[p]:continue
        if p==end:
            path=[end]
            while path[-1]!=start:path.append(prev[path[-1]])
            return dict(path=[list(p) for p in path[::-1]],cost=cost,vias=sum(a[0]!=b[0] for a,b in zip(path,path[1:])))
        for axis in range(3):
            for d in (-1,1):
                v=list(p);v[axis]+=d;v=tuple(v)
                if not valid(v):continue
                k=cost+(via_cost if axis==0 else 1)
                if k<dist.get(v,float('inf')):
                    dist[v]=k;prev[v]=p
                    heuristic=sum(abs(v[i]-end[i])*(via_cost if i==0 else 1) for i in range(3));heapq.heappush(q,(k+heuristic,k,v))
    raise ValueError("No legal route")
