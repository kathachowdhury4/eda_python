"""Independent model admissibility checks for 048."""
from typing import Any as _EDAAny
from collections import defaultdict,deque,Counter
from decimal import Decimal,localcontext
import math,heapq
import numpy as np
from ..digital import order,NET
from . import design as a
def d(x: '_EDAAny') -> '_EDAAny':return Decimal.from_float(x) if type(x)is float else Decimal(x)
def certify(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> '_EDAAny':
    m=o['metrics']
    if fid=='D07-F07':
        C={x:{(x,)} for x in p['net']['inputs']}
        for g in order(p['net']):
            # Enumerate by branch-and-bound, avoiding a truncated product.
            out={(g['id'],)};inputs=g['args'];seen=set()
            def visit(i: '_EDAAny',selected: '_EDAAny') -> None:
                key=i,selected
                if key in seen:return
                seen.add(key)
                if i==len(inputs):out.add(tuple(sorted(selected)));return
                for v in C[inputs[i]]:
                    z=selected.union(v)
                    if len(z)<=p['k']:visit(i+1,z)
            visit(0,frozenset());C[g['id']]=out
        got={k:{tuple(v) for v in rows} for k,rows in o['cuts'].items()}
        return got==C and m['output_cuts']==len(C[p['net']['outputs'][0]])
    if fid=='D07-F10':
        N,k=p['sinks'],p['max_fanout'];minB=max(0,math.ceil((N-k)/(k-1)));tree=o.get('buffer_tree')
        if tree is None or m['buffers']!=minB:return False
        caps={0:min(N,k)};dep={0:0};used=set()
        for parent,port,node,children in tree:
            if parent not in caps or node in caps or not 0<=port<caps[parent] or (parent,port) in used or not 2<=children<=k:return False
            used.add((parent,port));caps[node]=children;dep[node]=dep[parent]+1
        depths=[dep[i]+1 for i,n in caps.items() for j in range(n) if (i,j) not in used]
        return len(tree)==minB and len(depths)==m['sinks']==N and max(depths)==m['levels'] and max(depths)-min(depths)<=1
    if fid=='D10-F09':
        start,goal=map(tuple,(p['start'],p['goal']));blocked=set(map(tuple,p['blocked']));path=list(map(tuple,o['path']))
        if path[0]!=start or path[-1]!=goal or set(path)&blocked or any(abs(x-u)+abs(y-v)!=1 for (x,y),(u,v) in zip(path,path[1:])):return False
        allp=[start,goal]+list(blocked);lo=[min(x[i] for x in allp)-1 for i in (0,1)];hi=[max(x[i] for x in allp)+1 for i in (0,1)];seen={start};q=deque([(start,0)])
        while q:
            (x,y),n=q.popleft()
            if (x,y)==goal:return n==len(path)-1==m['length']
            for v in ((x+1,y),(x-1,y),(x,y+1),(x,y-1)):
                if lo[0]<=v[0]<=hi[0] and lo[1]<=v[1]<=hi[1] and v not in seen and v not in blocked:seen.add(v);q.append((v,n+1))
        return False
    if fid=='D10-F10':
        obs=p['obstacles'];start,goal=map(tuple,(p['start'],p['goal']));path=list(map(tuple,o['path']))
        X=sorted({start[0],goal[0]}|{z[i] for z in obs for i in (0,2)});Y=sorted({start[1],goal[1]}|{z[i] for z in obs for i in (1,3)})
        def visible(u: '_EDAAny',v: '_EDAAny') -> 'bool':
            x,y=u;a,b=v
            if x==a:return not any(l<x<r and max(min(y,b),bot)<min(max(y,b),top) for l,bot,r,top in obs)
            if y==b:return not any(bot<y<top and max(min(x,a),l)<min(max(x,a),r) for l,bot,r,top in obs)
            return False
        if path[0]!=start or path[-1]!=goal or not all(visible(u,v) for u,v in zip(path,path[1:])):return False
        with localcontext() as ctx:
            ctx.prec=1000
            length=lambda u,v:sum(abs(d(a)-d(b)) for a,b in zip(u,v))
            cost=sum((length(u,v) for u,v in zip(path,path[1:])),Decimal(0));nodes={(x,y) for x in X for y in Y if not any(l<x<r and b<y<t for l,b,r,t in obs)}
            # Full collinear visibility graph rather than candidate's adjacent-edge graph.
            groups=defaultdict(list)
            for x,y in nodes:groups[0,x].append((x,y));groups[1,y].append((x,y))
            dist={start:Decimal(0)};q=[(Decimal(0),start)]
            while q:
                c,u=heapq.heappop(q)
                if c!=dist[u]:continue
                if u==goal:return c==cost and m['length']==float(cost)
                for v in groups[0,u[0]]+groups[1,u[1]]:
                    if u!=v and visible(u,v):
                        z=c+length(u,v)
                        if v not in dist or z<dist[v]:dist[v]=z;heapq.heappush(q,(z,v))
            return False
    if fid=='D10-F06':
        f=np.array(o['flows']);spec=p['edge_specs'];N=p['vertices'];K=len(p['commodities']);M=len(spec)
        if f.shape!=(K,M) or f.min()<-1e-8:return False
        cap=np.array([r[2] for r in spec]);cost=np.array([r[3] for r in spec]);net=np.zeros((K,N));b=np.zeros_like(net)
        for j,(u,v,_,_) in enumerate(spec):net[:,u]+=f[:,j];net[:,v]-=f[:,j]
        for i,(u,v,q) in enumerate(p['commodities']):b[i,u]=q;b[i,v]=-q
        if np.any(f.sum(0)>cap+1e-7) or not np.allclose(net,b,atol=1e-7,rtol=1e-7):return False
        objective=float(np.sum(f*cost))
        if not math.isclose(objective,m['cost'],rel_tol=1e-7,abs_tol=1e-9):return False
        if 'dual_node_potentials' not in o:return False
        y=np.array(o['dual_node_potentials']);z=np.array(o['dual_capacity'])
        if y.shape!=(K,N) or z.shape!=(M,) or z.max()>1e-8:return False
        for j,(u,v,_,w) in enumerate(spec):
            if np.any(y[:,u]-y[:,v]+z[j]>w+1e-7):return False
        lower=float(np.sum(y*b)+z@cap)
        return math.isclose(lower,objective,rel_tol=1e-7,abs_tol=1e-7)
    if fid=='D08-F06':
        D,W=p['depth'],p['width'];n,dd,ww=min((math.ceil(D/x)*math.ceil(W/y),x,y) for x,y in p['modes']);g=o.get('tile_grid')
        if not g:return False
        return m==dict(blocks=n,mode_depth=dd,mode_width=ww) and g['depth_tiles']*g['width_tiles']==n and 1<=g['last_depth']<=dd and 1<=g['last_width']<=ww and (g['depth_tiles']-1)*dd+g['last_depth']==D and (g['width_tiles']-1)*ww+g['last_width']==W and g['unused_bits']==n*dd*ww-D*W
    if fid=='D08-F05':
        A,B=p['a_width'],p['b_width'];x,y=p['dsp_a'],p['dsp_b'];n=min(math.ceil(A/x)*math.ceil(B/y),math.ceil(A/y)*math.ceil(B/x))
        if 'native_widths' not in o:return False
        wa,wb=o['native_widths'];a0,b0=o['operand_a_tiles'],o['operand_b_tiles']
        def cover(rows: '_EDAAny',n: '_EDAAny',w: '_EDAAny') -> '_EDAAny':return [i for offset,len0 in rows for i in range(offset,offset+len0)]==list(range(n)) and all(0<len0<=w for _,len0 in rows)
        return sorted([wa,wb])==sorted([x,y]) and m['dsp_count']==n==len(a0)*len(b0) and cover(a0,A,wa) and cover(b0,B,wb)
    with localcontext() as ctx:
        ctx.prec=1000
        if fid=='D06-F15':
            A=sum((d(x['area']) for x in p['blocks']),Decimal(0));P=sum((d(x['power']) for x in p['blocks']),Decimal(0));T=max(x['latency'] for x in p['blocks']);lim=[d(p[k]) for k in ('area_limit','power_limit','latency_limit')];actual=[A,P,d(T)]
            return m==dict(area=float(A),power=float(P),latency=T,fits=all(v<=w for v,w in zip(actual,lim))) and o.get('budget_margins')==[float(y-x) for x,y in zip(actual,lim)]
        if fid=='D10-F11':
            scores=[(sum(d(w)*d(row[k]) for w,k in zip(p['weights'],('r','c','cost'))),row['name']) for row in p['options'] if row['max_i']>=p['current']];z,n=min(scores)
            return m['selected']==n and m['score']==float(z)
    raise KeyError(fid)
# Large product of repeated cuts: distinct unions remain within 1000.
N={'inputs':['a'],'gates':[{'id':f'b{i}','op':'BUF','args':['a' if i==0 else f'b{i-1}']} for i in range(7)]+[{'id':'y','op':'AND','args':['b6']*8}],'outputs':['y']}
D={
'D07-F07':(a.cuts,dict(net=N,k=2),'Complete bounded cut enumeration without silent Cartesian truncation'),
'D07-F10':(a.buffer_tree,dict(sinks=37,max_fanout=3),'Minimal balanced buffer tree with explicit connectivity'),
'D06-F15':(a.ppa,dict(blocks=[dict(area=1e16,power=1.,latency=1.),dict(area=1.,power=1.,latency=1.)],area_limit=1e16,power_limit=2.,latency_limit=1.),'Exact PPA budget feasibility with signed budget margins'),
'D10-F11':(a.via_select,dict(options=[dict(name='a',r=1e16,c=1.,cost=0.,max_i=1.),dict(name='b',r=1e16,c=0.,cost=0.,max_i=1.)],current=.5,weights=[1.,1.,1.]),'Exact weighted current-feasible via selection'),
'D10-F09':(a.pattern,dict(start=[0,0],goal=[2,2],blocked=[[0,1],[1,0]]),'Obstacle-aware shortest grid detour beyond two L patterns'),
'D10-F10':(a.gridless,dict(start=[0.,0.],goal=[1e16,0.],obstacles=[[1.,-1.,2.,1.],[3.,-1.,4.,1.]]),'Exact weighted continuous visibility-grid route'),
'D10-F06':(a.flow,dict(vertices=4,edge_specs=[[0,1,2.,1.],[1,3,2.,1.],[0,2,1.,2.],[2,3,1.,1.]],commodities=[[0,3,1.],[0,3,1.]]),'Sparse multi-commodity LP with primal-dual optimality certificate'),
'D08-F06':(a.bram,dict(depth=1301,width=37,modes=[[512,36],[1024,18]]),'Exact rectangular BRAM tiling with edge block occupancy'),
'D08-F05':(a.dsp,dict(a_width=37,b_width=47,dsp_a=16,dsp_b=24),'Explicit unsigned partial-product DSP decomposition'),
}
