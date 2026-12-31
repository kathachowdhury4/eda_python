from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
import math,time,itertools
from collections import Counter,deque
import numpy as np
from ..models import MODELS
from ..spec import clean
from ..digital import truth,order
from ..upgrade037.routing import certify as route_check
from . import kernels as k
N={}
def chain(n: 'int'=100,inputs: 'int'=8) -> 'dict[_EDAAny, _EDAAny]':
    ins=[f'a{i}' for i in range(inputs)];g=[]
    for i in range(n):g.append(dict(id=f'g{i}',op='AND' if i%2 else 'OR',args=[ins[i%inputs],f'g{i-1}' if i else ins[1]]))
    return dict(inputs=ins,gates=g,outputs=[g[-1]['id']])
def dense_nets(n: '_EDAAny') -> 'list[_EDAAny]':return [[i,(i+1)%n,(i+7)%n] for i in range(n)]
D={
'D05-F07':(k.bdd,dict(variables=[f'x{i}' for i in range(10)],bits=[int((i*i+i//7)%17<8) for i in range(1024)]),'Bottom-up canonical reduced ordered decision diagram'),
'D06-F07':(k.rr,dict(requests=[[0]*127+[1]]*1000,initial=0),'Packed requester arbitration'),
'D07-F06':(k.cuts,dict(net=chain(120,3),node='g3',k=3),'Bit-mask minimal cut propagation'),
'D07-F07':(k.feasible,dict(net=chain(25,3),k=3),'Bit-mask feasible cut propagation'),
'D07-F12':(k.share,dict(net=chain(180,8)),'Structural hash with bit-parallel exhaustive verification'),
'D09-F06':(k.quadratic,dict(anchors={'L':[1.,2.],'R':[10.,5.]},free=[f'a{i}' for i in range(200)],edges=[['L','a0',1.]]+[[f'a{i}',f'a{i+1}',1.] for i in range(199)]+[['a199','R',1.]]),'Sparse anchored Laplacian'),
'D09-F16':(k.fm,dict(vertices=60,nets=dense_nets(60),partition=[i%2 for i in range(60)],imbalance=4,passes=3),'Incremental hyperedge gain counts'),
'D09-F18':(k.legalize,dict(targets=[float(i%100) for i in range(1000)],widths=[1]*1000,row_width=1500),'Linear-time pool adjacent violators'),
'D09-F19':(k.swaps,dict(positions=[[float(i),0.] for i in range(60)],nets=dense_nets(60),passes=2),'Incident-net incremental HPWL'),
'D10-F03':(k.route,dict(rows=180,cols=180,start=[0,0],goal=[179,179],blocked=[]),'Exact admissible A* with depth tie-break'),
'D18-F03':(k.stack,dict(width=.01,depth=.01,layers=[dict(name=f'L{i}',thickness=.0001,conductivity=1.) for i in range(8)]),'Indexed rectangular solid assembly'),
'D18-F22':(k.bumps,dict(rows=8,cols=8,radius=1e-5,height=2e-5,pitch=5e-5),'Indexed cylindrical microbump tessellation'),
'D20-F03':(k.assertion,dict(request=[1]*10000,ack=[0]*10000,bound=1000),'Reverse nearest-ack bounded-response monitor'),
'D20-F04':(k.vectors,dict(net=chain(150,8)),'Bit-parallel exhaustive test-vector generation'),
}
def cut_reference(net: '_EDAAny',k: '_EDAAny',minimal: '_EDAAny',target: '_EDAAny'=None) -> 'dict[_EDAAny, _EDAAny]':
    memo={x:{frozenset([x])} for x in net['inputs']}
    seq=order(net)
    if target is not None:
        needed={target}
        for g in reversed(seq):
            if g['id'] in needed:needed.update(g['args'])
        seq=[g for g in seq if g['id'] in needed]
    for g in seq:
        v={frozenset([g['id']])}
        for t in itertools.product(*(memo[a] for a in g['args'])):
            u=frozenset.union(*t)
            if len(u)<=k:v.add(u)
            if len(v)>2500:raise ValueError('reference cut cap')
        if minimal:v={x for x in v if not any(frozenset(t) in v for n in range(1,len(x)) for t in itertools.combinations(x,n))}
        memo[g['id']]=v
    return memo
def mesh_component(v: '_EDAAny',f: '_EDAAny',expected: '_EDAAny',tol: '_EDAAny') -> '_EDAAny':
    if len(f)==0 or np.any(f<0) or np.any(f>=len(v)):return False
    e=Counter((int(a),int(b)) for t in f for a,b in zip(t,(t[1],t[2],t[0])))
    if any(n!=1 or e.get((b,a),0)!=1 for (a,b),n in e.items()):return False
    if len(v)-len(e)//2+len(f)!=2:return False
    v=v-v[0];a,b,c=v[f[:,0]],v[f[:,1]],v[f[:,2]];vol=math.fsum(np.einsum('ij,ij->i',a,np.cross(b,c)))/6
    return vol>0 and math.isclose(vol,expected,rel_tol=tol)
def truth_array(net: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    # Separate vectorized Boolean algebra (not integer bit-packed implementation).
    n=len(net['inputs']);seq=order(net);a=np.indices((2,)*n).reshape(n,-1).astype(bool);d={x:a[i] for i,x in enumerate(net['inputs'])}
    for g in seq:
        x=np.stack([d[i] for i in g['args']]);op=g['op']
        if op in ('AND','NAND'):v=np.all(x,axis=0)
        elif op in ('OR','NOR'):v=np.any(x,axis=0)
        elif op=='XOR':v=np.logical_xor.reduce(x,axis=0)
        elif op=='NOT':v=~x[0]
        else:v=x[0]
        if op in ('NAND','NOR'):v=~v
        d[g['id']]=v
    return d
def hpwl(p: '_EDAAny',net: '_EDAAny') -> 'float':
    a=np.asarray(p);return float(sum(np.ptp(a[n],axis=0).sum() for n in net))
def certify(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]',*,candidate: 'bool'=True) -> '_EDAAny':
    m=o['metrics']
    handler = _REFERENCE_STRATEGIES.get(fid)
    if handler is not None:
        return handler(fid, p, o, m, candidate)
    raise KeyError(fid)
def compare(fid: '_EDAAny',parameters: '_EDAAny'=None,*,include_output: 'bool'=True) -> 'dict[_EDAAny, _EDAAny]':
    model=MODELS[fid];p=model.parameters(parameters);fn,_,principle=D[fid];rows=[];outputs={}
    for name,f in [('core',model.solver),('upgrade',fn)]:
        try:
            t=[]
            for _ in range(3):
                start=time.perf_counter();o=clean(f(**p));t.append(time.perf_counter()-start)
            ok=bool(certify(fid,p,o,candidate=name=='upgrade'));rows.append(dict(option=name,grade=100. if ok else 0.,error=0. if ok else 1.,eligible=ok,checks={'independent_verification':ok},seconds=float(np.median(t))));outputs[name]=o
        except Exception as e:rows.append(dict(option=name,grade=None,eligible=False,failure=type(e).__name__,message=_eda_handled_error(e)[:160]))
    c,u=rows;better=u['eligible'] and (not c['eligible'] or u['seconds']*2<c['seconds']);pick='upgrade' if better else 'core' if c['eligible'] else None
    r=dict(family_id=fid,upgrade_id=fid+'-U041',principle=principle,comparison=rows,material_improvement=better,selected=pick,scope=model.scope)
    if include_output:r['output']=outputs.get(pick)
    return r


def _certify_d05_f07(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]', candidate: bool) -> 'bool':
    nodes=o['nodes'];vars=p['variables'];bits=p['bits'];n=len(vars)
    sig=set()
    for i in range(n):
        length=2**(n-i)
        for j in range(0,len(bits),length):
            ss=tuple(bits[j:j+length])
            if ss[:length//2]!=ss[length//2:]:sig.add((i,ss))
    # Every distinct dependent Shannon subfunction corresponds to one reduced node.
    if len(nodes)!=len(sig) or m['nonterminal_nodes']!=len(nodes):return False
    pairs=set()
    for a in nodes.values():
        key=(a['variable'],a['low'],a['high'])
        if key in pairs or a['low']==a['high']:return False
        pairs.add(key)
    for i,expected in enumerate(bits):
        q=m['root'];last=-1
        while q>1:
            row=nodes[str(q)];j=vars.index(row['variable'])
            if j<=last:return False
            last=j;q=row['high' if i>>(n-1-j)&1 else 'low']
        if q!=expected:return False
    return True


def _certify_d06_f07(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]', candidate: bool) -> '_EDAAny':
    a=p['initial'];g=[];n=len(p['requests'][0])
    for row in p['requests']:
        opts=[i for i,x in enumerate(row) if x];v=min(opts,key=lambda i:(i-a)%n) if opts else -1;g.append(v)
        if v>=0:a=(v+1)%n
    return m['grants']==g and m['granted_cycles']==sum(v>=0 for v in g)


def _certify_d07_f06_d07_f07(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]', candidate: bool) -> '_EDAAny':
    ref=cut_reference(p['net'],p['k'],fid=='D07-F06',p.get('node'))
    if fid=='D07-F06':return {frozenset(a) for a in o['cuts']}==ref[p['node']] and m['cut_count']==len(ref[p['node']])
    return set(o['cuts'])==set(ref) and all({frozenset(a) for a in v}==ref[x] for x,v in o['cuts'].items()) and m['output_cuts']==len(ref[p['net']['outputs'][0]])


def _certify_d07_f12(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]', candidate: bool) -> '_EDAAny':
    d=truth_array(p['net']);e=truth_array(o['netlist'])
    return m['equivalent'] and all(np.array_equal(d[x],e[x]) for x in p['net']['outputs']) and m['removed_gates']==len(p['net']['gates'])-len(o['netlist']['gates'])


def _certify_d09_f06(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]', candidate: bool) -> '_EDAAny':
    v=o['locations'];free=p['free'];anchors=p['anchors'];res={i:np.zeros(2) for i in free};scale={i:0. for i in free};adj={i:set() for i in v}
    if set(v)!=set(free)|set(anchors) or any(v[i]!=x for i,x in anchors.items()):return False
    for a,b,w in p['edges']:
        adj[a].add(b);adj[b].add(a)
        for i,j in ((a,b),(b,a)):
            if i in res:res[i]+=w*(np.asarray(v[i])-np.asarray(v[j]));scale[i]+=w*max(1,np.linalg.norm(v[i]),np.linalg.norm(v[j]))
    seen=set(anchors);q=deque(seen)
    while q:
        for j in adj[q.popleft()]-seen:seen.add(j);q.append(j)
    return set(free)<=seen and all(np.linalg.norm(res[i])<=1e-8*scale[i] for i in free) and np.allclose(v[free[0]],[m['first_x'],m['first_y']],rtol=1e-12,atol=1e-14)


def _certify_d09_f16(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]', candidate: bool) -> '_EDAAny':
    first=p['partition'];v=first.copy();n=p['vertices'];nets=p['nets']
    def cost(x: '_EDAAny') -> '_EDAAny':return sum(len({x[i] for i in net})==2 for net in nets)
    def legal(x: '_EDAAny') -> '_EDAAny':return 0<sum(x)<n and abs(n-2*sum(x))<=p['imbalance']
    for _ in range(p['passes']):
        q=v.copy();left=set(range(n));bestq=v.copy();best=cost(v)
        while left:
            opts=[]
            for i in left:
                a=q.copy();a[i]=1-a[i]
                if legal(a):opts.append((cost(a),i,a))
            if not opts:break
            c,i,q=min(opts);left.remove(i)
            if c<best:best=c;bestq=q.copy()
        if bestq==v:break
        v=bestq
    return o['partition']==v and m['cut']==cost(v) and m['balance']==abs(n-2*sum(v))


def _certify_d09_f18(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]', candidate: bool) -> '_EDAAny':
    t=np.asarray(p['targets']);w=np.asarray(p['widths']);idx=np.argsort(t,kind='stable');pos=np.asarray(o['positions']);x=pos[idx];ww=w[idx];slack=p['row_width']-sum(w);off=np.r_[0,np.cumsum(ww)[:-1]]
    if not m['legal'] or not (min(x)>=0 and x[-1]+ww[-1]<=p['row_width'] and np.all(x[:-1]+ww[:-1]<=x[1:])):return False
    q=np.arange(slack+1);dp=np.zeros(len(q))
    for i,z in enumerate(t[idx]-off):dp=np.minimum.accumulate(dp)+(q-z)**2
    return math.isclose(float(((pos-t)**2).sum()),float(dp.min()),rel_tol=1e-10,abs_tol=1e-9) and math.isclose(m['total_displacement'],float(abs(pos-t).sum()),rel_tol=1e-12,abs_tol=1e-12)


def _certify_d09_f19(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]', candidate: bool) -> '_EDAAny':
    a=[x.copy() for x in p['positions']];cost=hpwl(a,p['nets'])
    for _ in range(p['passes']):
        for i,j in itertools.combinations(range(len(a)),2):
            a[i],a[j]=a[j],a[i];c=hpwl(a,p['nets'])
            if c<cost:cost=c
            else:a[i],a[j]=a[j],a[i]
    return sorted(o['positions'])==sorted(p['positions']) and math.isclose(m['hpwl'],hpwl(o['positions'],p['nets']),rel_tol=1e-10,abs_tol=1e-10) and math.isclose(m['hpwl'],cost,rel_tol=1e-10,abs_tol=1e-10)


def _certify_d10_f03(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]', candidate: bool) -> '_EDAAny':
    return route_check(p, o)


def _certify_d18_f03(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]', candidate: '_EDAAny') -> 'bool':
    h=[l['thickness'] for l in p['layers']];A=p['width']*p['depth'];total=A*sum(h)
    if not (m['solid_count']==len(h) and math.isclose(m['volume_m3'],total,rel_tol=1e-9)):return False
    if not candidate:return True
    g=o['geometry'];v=np.asarray(g['vertices_m']);f=np.asarray(g['surface_triangles'])
    if len(v)!=8*len(h) or len(f)!=12*len(h):return False
    z=0.
    for i,d in enumerate(h):
        a=v[8*i:8*(i+1)];b=f[12*i:12*(i+1)]-8*i
        if not mesh_component(a,b,A*d,1e-9) or not np.allclose(a.min(0),[0,0,z],rtol=1e-10,atol=1e-15) or not np.allclose(a.max(0),[p['width'],p['depth'],z+d],rtol=1e-10,atol=1e-15):return False
        z+=d
    return True


def _certify_d18_f22(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]', candidate: '_EDAAny') -> '_EDAAny':
    count=p['rows']*p['cols'];A=math.pi*p['radius']**2;vol=A*p['height']
    if not (m['bumps']==m['solid_count']==count and math.isclose(m['total_contact_m2'],count*A,rel_tol=1e-9) and math.isclose(m['volume_m3'],count*vol,rel_tol=1e-9)):return False
    if not candidate:return True
    g=o['geometry'];v=np.asarray(g['vertices_m']);f=np.asarray(g['surface_triangles'])
    if len(v)!=98*count or len(f)!=192*count:return False
    # Vectorized per-solid signed volume, fixed indexed manifold verified for each distinct connectivity.
    V=v.reshape(count,98,3);F=f.reshape(count,192,3)-98*np.arange(count)[:,None,None]
    if not np.all(F==F[0]) or not mesh_component(V[0],F[0],vol,.004):return False
    W=V-V[:,-2:-1,:];a,b,c=W[:,F[0,:,0]],W[:,F[0,:,1]],W[:,F[0,:,2]];volumes=np.einsum('ijk,ijk->ij',a,np.cross(b,c)).sum(axis=1)/6
    centers=np.array([[i*p['pitch'],j*p['pitch'],0.] for i in range(p['cols']) for j in range(p['rows'])])
    return np.allclose(volumes,vol,rtol=.004,atol=0) and np.allclose(V[:,-2,:],centers,rtol=1e-10,atol=1e-15) and np.allclose(np.linalg.norm(W[:,:48,:2],axis=2),p['radius'],rtol=1e-9,atol=0)


def _certify_d20_f03(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]', candidate: bool) -> '_EDAAny':
    bad=[];pending=[];a=p['ack'];b=p['bound']
    for i,x in enumerate(p['request']):
        if x and not any(a[i:i+b+1]):(bad if i+b<len(a) else pending).append(i)
    return o['failed_samples']==bad and o['pending_samples']==pending and m['violations']==len(bad) and m['pending']==len(pending) and m['passed']==(not bad and not pending)


def _certify_d20_f04(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]', candidate: bool) -> '_EDAAny':
    d=truth_array(p['net']);v=[dict(stimulus={x:int(d[x][i]) for x in p['net']['inputs']},expected={x:int(d[x][i]) for x in p['net']['outputs']}) for i in range(2**len(p['net']['inputs']))]
    return o['vectors']==v and m['vectors']==len(v) and m['input_coverage']==1.

from types import MappingProxyType as _ReferenceMappingProxy
_REFERENCE_STRATEGIES = _ReferenceMappingProxy({
    'D05-F07': _certify_d05_f07,
    'D06-F07': _certify_d06_f07,
    'D07-F06': _certify_d07_f06_d07_f07,
    'D07-F07': _certify_d07_f06_d07_f07,
    'D07-F12': _certify_d07_f12,
    'D09-F06': _certify_d09_f06,
    'D09-F16': _certify_d09_f16,
    'D09-F18': _certify_d09_f18,
    'D09-F19': _certify_d09_f19,
    'D10-F03': _certify_d10_f03,
    'D18-F03': _certify_d18_f03,
    'D18-F22': _certify_d18_f22,
    'D20-F03': _certify_d20_f03,
    'D20-F04': _certify_d20_f04,
})
