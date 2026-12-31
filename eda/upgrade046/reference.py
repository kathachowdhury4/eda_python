"""Independent exact comparisons, witnesses and bounded proof checks."""
from typing import Any as _EDAAny
from collections import Counter,deque,defaultdict
from decimal import Decimal,localcontext
from itertools import product
import math
import numpy as np
from ..spec import require
from ..models import MODELS
from . import digital as a,numeric as b,physical as c
def d(x: '_EDAAny') -> '_EDAAny':return Decimal.from_float(x) if type(x)is float else Decimal(x)
def _close(a: '_EDAAny',b: '_EDAAny',r: 'float'=2e-13) -> 'bool':
    return bool(np.allclose(a,b,rtol=r,atol=0,equal_nan=False))
def certify(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]') -> '_EDAAny':
    m=o['metrics']
    handler = _REFERENCE_STRATEGIES.get(fid)
    if handler is not None:
        return handler(fid, p, o, m)
    with localcontext() as ctx:
        ctx.prec=1100
        if fid=='D11-F06':
            T=d(p['parent_period'])*d(p['divide'])/d(p['multiply']);y=[float(d(p['phase_ns'])+i*T) for i in range(p['edges'])]
            return m['period_ns']==float(T) and m['last_edge_ns']==y[-1] and o['edges_ns']==y
        if fid=='D08-F13':
            # Bellman-Ford is independent of the Dijkstra kernel, handles exact ties.
            edges=[(a,b,d(w)) for a,b,w in p['edges'] if a not in p['blocked'] and b not in p['blocked']];dist={p['source']:Decimal(0)}
            nodes={u for u,v,w in edges}|{v for u,v,w in edges}
            for _ in nodes:
                changed=False
                for u,v,w in edges:
                    if u in dist and (v not in dist or dist[u]+w<dist[v]):dist[v]=dist[u]+w;changed=True
                if not changed:break
            path=o['path'];pairs=defaultdict(list)
            for u,v,w in edges:pairs[u,v].append(w)
            if path[0]!=p['source'] or path[-1]!=p['sink'] or any((u,v) not in pairs for u,v in zip(path,path[1:])):return False
            cost=sum((min(pairs[u,v]) for u,v in zip(path,path[1:])),Decimal(0))
            return cost==dist[p['sink']] and m['total_cost']==float(cost)
        if fid=='D12-F09':
            i=next(i for i in range(len(p['slew'])-1) if p['slew'][i]<=p['query']<=p['slew'][i+1]);x0,x1=map(d,p['slew'][i:i+2]);y0,y1=map(d,p['energy'][i:i+2]);q=d(p['query'])
            v=d(p['rate'])*((x1-q)*y0+(q-x0)*y1)/(x1-x0)
            return m['power_w']==float(v)
        if fid=='D09-F12':
            T,M=map(d,(p['period'],p['max_weight']));v=[float(1+(M-1)*max(Decimal(0),min(Decimal(1),(T-d(s))/T))) for s in p['slack']]
            return o['weights']==v and m==dict(max_weight=max(v),min_weight=min(v))
        if fid=='D09-F11':
            pts=p['points'];ys=[]
            for n in p['nets']:
                arr=[tuple(map(d,pts[x])) for x in n];ys.append(sum(max(t[i] for t in arr)-min(t[i] for t in arr) for i in range(2)))
            return m['hpwl']==float(sum(ys)) and o.get('net_hpwl')==list(map(float,ys))
        if fid=='D10-F20':
            C=d(p['capacitance']);a=[]
            for i,(r,w) in enumerate(zip(p['resistances'],p['powers'])):
                x=d(r)*C;D=x*d(.69);S=x*d(2.2)
                if D<=d(p['max_delay']) and S<=d(p['max_slew']):a.append((w,i,D,S))
            w,i,D,S=min(a)
            return m['chosen']==i and m['power']==w and m['delay']==float(D) and m['slew']==float(S)
        if fid=='D12-F13':
            f=d(p['active_fraction']);exact=d(p['active_w'])*f+d(p['sleep_w'])*(1-f)+d(p['transition_j'])*d(p['transitions_per_s'])
            return m['average_w']==float(exact)
        if fid=='D13-F12':
            exact=math.prod(map(d,p['transmissions']))
            if m['s21']!=float(exact) or o.get('zero_transmission')!=(exact==0):return False
            if exact==0:return o.get('insertion_loss_db') is None
            return _close(o.get('insertion_loss_db',math.inf),float(-20*exact.log10()))
    raise KeyError(fid)

STATES={'A':{'x':'B'},'B':{'x':'C'},'C':{'x':'A'}}
D={
'D05-F09':(a.xmg,dict(inputs={'a':1,'b':0,'c':1},nodes=[{'id':'y','op':'XOR','args':['n','!c']},{'id':'n','op':'MAJ','args':['a','b','c']}],output='y'),'Order-independent XOR-majority DAG topological simulation'),
'D05-F02':(a.sop,dict(inputs=list('abcdefgh'),minterms=list(range(256))),'Cached canonical minterm expansions with truth-table reconstruction'),
'D05-F03':(a.pos,dict(inputs=list('abcdefgh'),minterms=[0]),'Cached canonical maxterm expansions with truth-table reconstruction'),
'D05-F12':(a.fsm,dict(initial='A',events=['x']*10000,transitions=STATES),'Run-length cycle expansion for deterministic explicit FSM traces'),
'D05-F14':(a.moore,dict(initial='A',symbols=['x']*10000,table=STATES,outputs={'A':0,'B':1,'C':2}),'Cycle-accelerated Moore output traces'),
'D05-F17':(a.enable,dict(initial=0,data=[0,2,2,4],outputs=[0,0,2,2]),'Exact feasible enable sets distinguishing observational ambiguity'),
'D05-F19':(a.latch,dict(assignments=[None,0,1,None]),'State-dependent latch completion relation and missing-row witness'),
'D07-F02':(a.balance,dict(leaves=['_n0','_n1','a','b','c']),'Collision-free balanced AND DAG with leaf conservation'),
'D07-F11':(a.fanout,dict(sinks=37,max_fanout=3),'Minimum buffer count with explicit balanced k-ary construction'),
'D08-F10':(a.banks,dict(bank_capacity=[2,1],pins=[[0,1.8],[0,3.3],[0,1.8],[1,1.8],[1,1.8]]),'Capacity and conflicting voltage DRC witnesses'),
'D06-F11':(a.cache,dict(addresses=list(range(64))*300,line_bytes=1,sets=1,ways=64),'Constant-time ordered-map LRU cache simulation'),
'D16-F08':(a.inductive,dict(transitions={'A':['B'],'B':['C'],'C':['C']},initial=['A','C'],invariant=['A','B'],bad=['B']),'Explicit induction counterexample certificates'),
'D16-F09':(a.reach,dict(edges=[[0,1],[1,2],[0,3],[3,4],[4,2]],initial=0,bad=[2]),'Shortest counterexample path and total reachable-state distances'),
'D11-F06':(b.clocks,dict(parent_period=.1,divide=1,multiply=1,phase_ns=-.3,edges=4),'Exact rational clock edges with cancellation-free phase arithmetic'),
'D08-F13':(b.graph_route,dict(edges=[['s','a',1e16],['a','b',1.],['b','c',1.],['c','t',1.],['s','d',1e16],['d','t',2.]],source='s',sink='t',blocked=[]),'Exact rational shortest route with Bellman-Ford proof'),
'D12-F09':(b.internal_power,dict(slew=[0.,1e-300],energy=[0.,1e150],query=5e-301,rate=1.),'Overflow-safe barycentric characteristic interpolation'),
'D09-F12':(b.timing_weights,dict(slack=[math.nextafter(3.,0.),1.,3.],period=3.,max_weight=1e17),'Exact near-critical timing weight scaling'),
'D09-F11':(b.hpwl,dict(points={'a':[0.,0.],'b':[1e16,0.],'c':[1.,1.]},nets=[['a','b']]+[['a','c']]*25),'Exact accumulated HPWL and individual net wirelengths'),
'D10-F20':(b.clock_size,dict(resistances=[1e-300,1e-200],powers=[1.,2.],capacitance=1e-10,max_delay=7e-311,max_slew=3e-310),'Exact feasible clock sizing at subnormal RC bounds'),
'D12-F13':(b.leakage,dict(active_w=1e-300,sleep_w=0.,active_fraction=.5,transition_j=1e-300,transitions_per_s=.5),'Exact three-term leakage-energy balance'),
'D13-F12':(b.cascade,dict(transmissions=[1e-10]*50),'Exact passive cascade and retained logarithmic insertion loss'),
'D10-F04':(c.steiner,dict(terminals=[[0,0],[1000,1000],[1000,0]]),'Direct merged-span rectilinear Steiner geometry'),
'D10-F18':(c.htree,dict(span=1e-200,levels=5),'Exact dyadic clock geometry and total wirelength certificate'),
'D19-F17':(c.kmeans,dict(x=[[0.],[0.],[1e-200],[1e-200]],clusters=2,seed=42),'Scale-conditioned k-means++ with centroid and assignment proof'),
}


def _certify_d05_f09(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    values=dict(p['inputs']);net={g['id']:g for g in p['nodes']}
    waiting=set(net)
    for _ in range(len(net)+1):
        for n in list(waiting):
            g=net[n];deps=[v[1:] if v.startswith('!') else v for v in g['args']]
            if not all(k in values for k in deps):continue
            arr=[1-values[k] if raw.startswith('!') else values[k] for k,raw in zip(deps,g['args'])]
            values[n]=int(arr.count(1)>1) if g['op']=='MAJ' else (arr[0]+arr[1])%2;waiting.remove(n)
        if not waiting:break
    return not waiting and values==o['values'] and values[p['output']]==m['output']


def _certify_d05_f02_d05_f03(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    e=m['expression'];sop=fid=='D05-F02';names=p['inputs'];truth=set(p['minterms'])
    if e in ('0','1'):return truth==(set(range(2**len(names))) if e=='1' else set())
    groups=e.split(' | ' if sop else ' & ');decoded=set()
    for g in groups:
        if not(g.startswith('(') and g.endswith(')')):return False
        lits=g[1:-1].split(' & ' if sop else ' | ')
        if len(lits)!=len(names) or [x.lstrip('~') for x in lits]!=names:return False
        val=0
        for x in lits:val=2*val+int(x.startswith('~')!=sop)
        decoded.add(val)
    return len(decoded)==len(groups) and decoded==(truth if sop else set(range(2**len(names)))-truth)


def _certify_d05_f12_d05_f14_d06_f11(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> 'bool':
    ref=MODELS[fid].solver(**p)
    return ref==o


def _certify_d05_f17(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    prev=p['initial'];poss=[]
    for dat,q in zip(p['data'],p['outputs']):
        poss.append([e for e in (0,1) if (dat if e else prev)==q]);prev=q
    cl=['ambiguous' if len(v)==2 else 'must_update' if v==[1] else 'must_hold' for v in poss]
    return poss==o.get('feasible_enable') and cl==o.get('classification') and m['hold_cycles']==sum(0 in e for e in poss) and m.get('required_hold_cycles')==cl.count('must_hold') and m.get('required_update_cycles')==cl.count('must_update') and m.get('ambiguous_cycles')==cl.count('ambiguous')


def _certify_d05_f19(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    arr=p['assignments'];truth=[[v if v is not None else i for i in range(2)] for v in arr];miss=[i for i,t in enumerate(truth) if t[0]!=t[1]]
    return o.get('transition_table')==truth and o.get('missing_rows')==miss and m['missing']==len(miss) and m['latch_required']==bool(miss)


def _certify_d07_f02(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    leaves=p['leaves'];counts={x:Counter([x]) for x in leaves};depth={x:0 for x in leaves}
    for n,x,y in o['nodes']:
        if n in counts or x not in counts or y not in counts:return False
        counts[n]=counts[x]+counts[y];depth[n]=1+max(depth[x],depth[y])
    root=o['nodes'][-1][0]
    return counts[root]==Counter(leaves) and m['and_nodes']==len(leaves)-1 and m['depth']==depth[root]==(len(leaves)-1).bit_length()


def _certify_d07_f11(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    k=p['max_fanout'];n=p['sinks'];B=max(0,math.ceil((n-k)/(k-1)))
    if m['buffers']!=B or m['root_fanout']!=min(k,n):return False
    tree=o.get('buffer_tree')
    if tree is None:return False
    capacities={0:min(k,n)};depth={0:0};used=set()
    for parent,slot,node,cap in tree:
        if parent not in capacities or not 0<=slot<capacities[parent] or (parent,slot) in used or node in capacities or not 2<=cap<=k:return False
        used.add((parent,slot));capacities[node]=cap;depth[node]=depth[parent]+1
    leaves=Counter(str(depth[i]+1) for i,cap in capacities.items() for j in range(cap) if (i,j) not in used)
    return len(tree)==B and sum(leaves.values())==n and leaves==o.get('sink_depths') and max(map(int,leaves))-min(map(int,leaves))<=1


def _certify_d08_f10(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> 'bool':
    pins=p['pins'];cap=p['bank_capacity'];group=[[i for i,(b,_) in enumerate(pins) if b==j] for j in range(len(cap))]
    needed=set()
    for j,ids in enumerate(group):
        if len(ids)>cap[j]:needed.add((j,'capacity'))
        if len({pins[i][1] for i in ids})>1:needed.add((j,'mixed_voltage'))
    if m['legal']!=(not needed) or o.get('occupied')!=list(map(len,group)):return False
    proven=set()
    for row in o.get('violations',[]):
        j,kind,ids=row['bank'],row['kind'],row['pin_indices']
        if not set(ids)<=set(group[j]) or len(ids)!=len(set(ids)):return False
        if kind=='capacity' and len(ids)>cap[j] or kind=='mixed_voltage' and len({pins[i][1] for i in ids})>1:proven.add((j,kind))
        else:return False
    return proven==needed


def _certify_d16_f08(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    I=set(p['invariant']);s=sorted(set(p['initial'])-I);z=sorted(set(p['bad'])&I);e=sorted([u,v] for u,vs in p['transitions'].items() if u in I for v in vs if v not in I)
    return m==dict(proven=not(s or z or e),initiation=not s,consecution=not e,safety=not z) and o.get('initial_counterexamples')==s and o.get('transition_counterexamples')==e and o.get('bad_counterexamples')==z


def _certify_d16_f09(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    edges=p['edges'];initial=p['initial'];adj=defaultdict(set)
    for u,v in edges:adj[u].add(v)
    seen={initial};layer={initial};distance={initial:0};steps=0
    while layer:
        layer=set.union(set(),*(adj[u] for u in layer))-seen;steps+=1;seen.update(layer)
        for u in layer:distance[u]=steps
    hit=set(p['bad'])&seen;path=o.get('counterexample')
    if m!=dict(safe=not hit,reachable=len(seen)) or o['states']!=sorted(seen) or o.get('distances')!=[[x,distance[x]] for x in sorted(seen)]:return False
    if not hit:return path==[]
    return bool(path) and path[0]==initial and path[-1] in hit and len(path)-1==min(distance[x] for x in hit) and all(v in adj[u] for u,v in zip(path,path[1:]))


def _certify_d10_f04(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    es=[tuple(map(tuple,e)) for e in o['edges']];term=list(map(tuple,p['terminals']));adj=defaultdict(set)
    for u,v in es:
        if sum(abs(a-b) for a,b in zip(u,v))!=1:return False
        adj[u].add(v);adj[v].add(u)
    seen={term[0]};todo=[term[0]]
    while todo:
        for v in adj[todo.pop()]-seen:seen.add(v);todo.append(v)
    box=sum(max(t[i] for t in term)-min(t[i] for t in term) for i in (0,1))
    return set(term)<=seen and len(es)==len(set(es))==m['length']==box


def _certify_d10_f18(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    levels=p['levels'];den=2**(levels+1);es=o.get('lattice_edges')
    if es is None or o.get('lattice_denominator')!=den:return False
    adj=defaultdict(list);incoming=Counter();wire=0
    for u,v in es:
        u=tuple(u);v=tuple(v);w=sum(abs(x-y) for x,y in zip(u,v))
        if w<=0 or (u[0]!=v[0] and u[1]!=v[1]):return False
        adj[u].append((v,w));incoming[v]+=1;wire+=w
    todo=[((0,0),0)];dist=[];seen=set()
    while todo:
        u,L=todo.pop()
        if u in seen:return False
        seen.add(u)
        if not adj[u]:dist.append(L)
        for v,w in adj[u]:todo.append((v,L+w))
    with localcontext() as ctx:
        ctx.prec=1000;S=d(p['span'])/den
        physical=[[[float(d(x)*S) for x in v] for v in e] for e in es]
        return len(dist)==m['sinks']==4**levels and len(seen)==len(es)+1 and len(set(dist))==1 and m['root_to_leaf_length']==float(S*dist[0]) and m['skew_length']==0 and m.get('total_wirelength')==float(wire*S) and physical==o['edges']


def _certify_d19_f17(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    X=np.array(p['x'],float);C=np.array(o['centers'],float);labels=np.array(o['labels']);K=p['clusters'];scale=float(np.max(np.abs(X))) or 1.;Y=X/scale;C=C/scale
    if labels.shape!=(len(X),) or C.shape!=(K,X.shape[1]) or np.any(labels<0) or np.any(labels>=K):return False
    dist=np.column_stack([np.sum((Y-v)**2,axis=1) for v in C]);s=dist[np.arange(len(X)),labels]
    if np.any(s>dist.min(axis=1)+1e-12):return False
    for j in range(K):
        data=Y[labels==j]
        if len(data) and not np.allclose(C[j],data.mean(axis=0),rtol=1e-12,atol=1e-14):return False
    unique=len(np.unique(Y,axis=0))
    if unique<=K and np.max(s)>1e-24:return False
    if 'normalized_inertia' in m and not np.isclose(m['normalized_inertia'],s.sum(),rtol=1e-8,atol=1e-25):return False
    return np.isclose(m['inertia'],float(np.longdouble(s.sum())*np.longdouble(scale)**2),rtol=1e-8,atol=0) or (s.sum()<1e-25 and m['inertia']==0)

from types import MappingProxyType as _ReferenceMappingProxy
_REFERENCE_STRATEGIES = _ReferenceMappingProxy({
    'D05-F09': _certify_d05_f09,
    'D05-F02': _certify_d05_f02_d05_f03,
    'D05-F03': _certify_d05_f02_d05_f03,
    'D05-F12': _certify_d05_f12_d05_f14_d06_f11,
    'D05-F14': _certify_d05_f12_d05_f14_d06_f11,
    'D06-F11': _certify_d05_f12_d05_f14_d06_f11,
    'D05-F17': _certify_d05_f17,
    'D05-F19': _certify_d05_f19,
    'D07-F02': _certify_d07_f02,
    'D07-F11': _certify_d07_f11,
    'D08-F10': _certify_d08_f10,
    'D16-F08': _certify_d16_f08,
    'D16-F09': _certify_d16_f09,
    'D10-F04': _certify_d10_f04,
    'D10-F18': _certify_d10_f18,
    'D19-F17': _certify_d19_f17,
})
