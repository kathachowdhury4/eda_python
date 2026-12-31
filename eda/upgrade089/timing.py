"""Bounded explicit timing/implementation analyses; no proprietary deck."""
from typing import Any as _EDAAny
import math,itertools
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from ..spec import require

def timing_paths(nodes: '_EDAAny',arcs: '_EDAAny',starts: '_EDAAny',ends: '_EDAAny',limit: 'int'=100000) -> 'dict[_EDAAny, _EDAAny]':
    require(len(nodes)==len(set(nodes)) and set(starts)<=set(nodes) and set(ends)<=set(nodes) and len(nodes)<=10000,"Timing graph")
    child={n:[] for n in nodes}; indeg=dict.fromkeys(nodes,0)
    for a in arcs:
        u,v,d=a['from'],a['to'],a['delay'];require(u in child and v in child and d>=0 and math.isfinite(d),"Timing arc")
        child[u].append((v,d));indeg[v]+=1
    q=[n for n in nodes if indeg[n]==0];arrival={n:0. for n in starts}
    for u in q:
        for v,d in child[u]:
            if u in arrival:arrival[v]=max(arrival.get(v,-math.inf),arrival[u]+d)
            indeg[v]-=1
            if not indeg[v]:q.append(v)
    require(len(q)==len(nodes),"Timing cycle")
    result={};count=0;stack=[(n,[n],0.) for n in starts]
    while stack:
        u,path,d=stack.pop();count+=1;require(count<=limit,"Path expansion budget")
        if u in ends:
            k=(path[0],u)
            if k not in result or d>result[k][0]:result[k]=(d,path)
        stack.extend((v,path+[v],d+x) for v,x in child[u])
    return dict(paths=[dict(start=k[0],end=k[1],delay=d,path=p) for k,(d,p) in sorted(result.items())],graph_bounds={k:arrival[k] for k in ends if k in arrival})
def hierarchy_abstract(nodes: '_EDAAny',arcs: '_EDAAny',inputs: '_EDAAny',outputs: '_EDAAny',abstract: '_EDAAny',tolerance: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    r=timing_paths(nodes,arcs,inputs,outputs);actual={(p['start'],p['end']):p['delay'] for p in r['paths']}
    supplied={(p['start'],p['end']):p['delay'] for p in abstract};require(len(supplied)==len(abstract) and tolerance>=0,"Timing abstract")
    keys=set(actual)|set(supplied);bad=[list(k) for k in sorted(keys) if k not in actual or k not in supplied or abs(actual[k]-supplied[k])>tolerance]
    return dict(actual=r['paths'],violations=bad,valid=not bad)
def lvf_table(axes: '_EDAAny',mean: '_EDAAny',sigma: '_EDAAny',query: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    from scipy.interpolate import RegularGridInterpolator
    a=[np.asarray(x,float) for x in axes];m=np.asarray(mean,float);s=np.asarray(sigma,float)
    require(1<=len(a)<=4 and all(len(x)>=2 and np.all(np.diff(x)>0) for x in a) and m.shape==s.shape==tuple(map(len,a)) and np.isfinite(m).all() and np.isfinite(s).all() and np.all(s>=0),"LVF typed tables")
    return dict(mean=float(RegularGridInterpolator(a,m)([query])[0]),sigma=float(RegularGridInterpolator(a,s)([query])[0]))
def legalize(cells: '_EDAAny',sites: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Min cost assignment of single-site standard cells by displacement/criticality."""
    from scipy.optimize import linear_sum_assignment
    require(0<len(cells)<=len(sites)<=5000,"Placement capacity")
    p=np.array([c['xy'] for c in cells],float);s=np.asarray(sites,float);w=np.array([c.get('criticality',1) for c in cells]);require(p.shape==(len(cells),2) and s.shape==(len(sites),2) and np.all(w>0) and len(set(map(tuple,s)))==len(s),"Placement sites")
    C=np.abs(p[:,None]-s[None,:]).sum(2)*w[:,None];i,j=linear_sum_assignment(C)
    return dict(placements={cells[a]['id']:s[b].tolist() for a,b in zip(i,j)},weighted_displacement=float(C[i,j].sum()))
def power_grid(shape: '_EDAAny',pitch: '_EDAAny',resistance: '_EDAAny',loads: '_EDAAny',sources: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Nodal DC sheet mesh resistor network with explicit voltage anchors."""
    nx,ny=shape;require(2<=nx<=200 and 2<=ny<=200 and pitch>0 and resistance>0,"Grid")
    N=nx*ny;edges=[];g=1/resistance
    for x in range(nx):
        for y in range(ny):
            k=x*ny+y
            if x+1<nx:edges.append((k,k+ny))
            if y+1<ny:edges.append((k,k+1))
    r=[];c=[];v=[]
    for a,b in edges:r.extend([a,a,b,b]);c.extend([a,b,a,b]);v.extend([g,-g,-g,g])
    A=coo_matrix((v,(r,c)),shape=(N,N)).tocsr();I=np.zeros(N)
    for k,val in loads:require(0<=k<N and val>=0,"Load");I[k]-=val
    fixed=np.array([k for k,v in sources],int);vals=np.array([v for k,v in sources],float)
    require(len(fixed)>0 and len(set(fixed))==len(fixed) and np.all((fixed>=0)&(fixed<N)),"Supply anchors")
    free=np.setdiff1d(np.arange(N),fixed);V=np.zeros(N);V[fixed]=vals
    if len(free):V[free]=spsolve(A[free][:,free],I[free]-A[free][:,fixed]@vals)
    return dict(voltage=V.reshape(shape),max_drop=float(vals.max()-V.min()),edge_currents=[(float(V[a]-V[b])*g) for a,b in edges],kcl_residual=float(np.max(abs((A@V-I)[free]),initial=0)))
def eco_route(grid: '_EDAAny',existing: '_EDAAny',changed: '_EDAAny') -> 'list[_EDAAny]':
    from ..upgrade086.geometry import route
    g=np.asarray(grid,int).copy();require(g.ndim==3 and len(changed)==len(set(changed)),"ECO grid")
    for item in existing:
        if item['id'] in changed:continue
        for p in item['path']:g[tuple(p)]=1
    out=[]
    for item in existing:
        if item['id'] not in changed:out.append(item);continue
        r=route(g.tolist(),item['path'][0],item['path'][-1])
        for p in r['path']:g[tuple(p)]=1
        out.append(dict(id=item['id'],path=r['path']))
    return out
