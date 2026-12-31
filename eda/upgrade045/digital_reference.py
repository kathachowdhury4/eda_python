"""Independent exhaustive logic, graph and schedule acceptance checks."""
from typing import Any as _EDAAny
import math,itertools
from collections import deque,defaultdict
import numpy as np
from ..digital import order,eval_net,NET
from ..upgrade044.digital_reference import mask_expression
from . import digital as kernel
def chain(n: 'int'=256) -> 'dict[_EDAAny, _EDAAny]':
    return dict(inputs=['a','b','c','d','e','f','g','h'],gates=[dict(id=f'n{i}',op='AND' if i==0 else 'BUF',args=['a','b'] if i==0 else [f'n{i-1}']) for i in range(n)][::-1],outputs=[f'n{n-1}'])
def cycle(n: '_EDAAny',prefix: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    return {f'{prefix}{i}':{'x':[f'{prefix}{(i+1)%n}',0]} for i in range(n)}
CONST=dict(inputs=['a'],gates=[dict(id='na',op='NOT',args=['a']),dict(id='zero',op='AND',args=['a','na']),dict(id='one',op='NOT',args=['zero'])],outputs=['zero','one'])
D={
'D05-F08':(kernel.aig,dict(net=CONST),'Constant-aware structural AIG hashing'),
'D07-F01':(kernel.rewrite,dict(net=chain()),'Bit-parallel truth table and exact prime-cover synthesis'),
'D07-F03':(kernel.refactor,dict(net=chain()),'Bit-parallel cut refactoring'),
'D07-F04':(kernel.resub,dict(net=chain()),'Linear-time netlist scheduling and bit signature resubstitution'),
'D07-F07':(kernel.cuts,dict(net=chain(256),k=3),'Incremental unique-cut union enumeration'),
'D07-F20':(kernel.incremental,dict(net=chain(),changed=['n0']),'Dependency-indexed incremental fanout closure'),
'D05-F15':(kernel.rtl,dict(width=32,initial=0,inputs=[2**32-1]*10000,enables=[True]*10000,resets=[False]*10000),'Segmented modular prefix scan'),
'D06-F01':(kernel.tlm,dict(arrivals=list(range(10000)),service=[5]*10000),'Max-plus prefix FCFS schedule'),
'D06-F13':(kernel.dram,dict(arrivals=list(range(10000)),rows=[i//3 for i in range(10000)],hit=2,miss=5),'Vectorized row-hit and max-plus timing'),
'D07-F08':(kernel.delay_map,dict(stages=1000,span=[1],delay=[.1],area=[.2]),'Backpointer dynamic programming'),
'D07-F13':(kernel.retime,dict(vertices=8,edges_spec=[[i,i+1,1] for i in range(7)],fixed=[],bound=2),'Exact bounded integer retiming optimization'),
'D07-F14':(kernel.seq_reduce,dict(output=[0]*999+[1],transitions=[[min(i+1,999)] for i in range(1000)]),'Inverse-transition partition refinement'),
'D07-F17':(kernel.sharing,dict(intervals=[[i,20000+i] for i in range(10000)]),'Heap-based optimal interval partition'),
'D16-F06':(kernel.bounded,dict(transitions={str(i):[str(min(i+1,999))] for i in range(1000)},initial='0',bad=['999'],depth=1000),'Linear-time bounded reachability'),
'D16-F11':(kernel.sequential_equiv,dict(left=cycle(99,'l'),right=cycle(100,'r'),initial_left='l0',initial_right='r0',alphabet=['x']),'Parent-pointer product-automaton equivalence'),
}
def sig(net: '_EDAAny') -> 'list[_EDAAny]':
    # Independent explicit simulation using original topological evaluator.
    ins=net['inputs'];seq=order(net);s={o:0 for o in net['outputs']}
    for idx,bits in enumerate(itertools.product((0,1),repeat=len(ins))):
        out=eval_net(net,dict(zip(ins,bits)),sequence=seq)
        for o,v in out.items():s[o]|=int(v)<<idx
    return [s[o] for o in net['outputs']]
def certify(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]') -> '_EDAAny':
    m=o['metrics']
    handler = _REFERENCE_STRATEGIES.get(fid)
    if handler is not None:
        return handler(fid, p, o, m)
    raise KeyError(fid)


def _certify_d05_f08(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    net=p['net'];nodes=o['aig_nodes'];ins=net['inputs'];expected=sig(net);n=1<<len(ins);mask=(1<<n)-1;v={i+1:sum(1<<j for j in range(n) if j>>(len(ins)-i-1)&1) for i in range(len(ins))}
    const=o.get('constant_literals',{'false':0,'true':kernel.TRUE})
    def read(a: '_EDAAny') -> '_EDAAny':
        if a==const['false']:return 0
        if a==const['true']:return mask
        return v[abs(a)]^(mask if a<0 else 0)
    for i,(a,b) in enumerate(nodes,len(ins)+1):v[i]=read(a)&read(b)
    return m['and_nodes']==len(nodes) and set(o['outputs'])==set(net['outputs']) and expected==[read(o['outputs'][s]) for s in net['outputs']]


def _certify_d07_f01_d07_f03(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    net=p['net'];mask=sig(net)[0];expr=m['expression'] if fid=='D07-F01' else o['candidate']
    return mask_expression(expr,net['inputs'])==mask and m['equivalent'] and (m['minterms']==mask.bit_count() if fid=='D07-F01' else m['truth_vectors']==1<<len(net['inputs']))


def _certify_d07_f04(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    net=p['net'];q=o['netlist'];return sig(net)==sig(q) and m['equivalent'] and m['removed']==len(net['gates'])-len(q['gates'])


def _certify_d07_f07(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    net=p['net'];s=order(net);k=p['k'];c={x:{frozenset([x])} for x in net['inputs']}
    for g in s:
        out={frozenset([g['id']])}
        # Exhaustive Cartesian products for small reference cases.
        combinations=math.prod(len(c[a]) for a in g['args']);require_budget=2_000_000
        if combinations>require_budget:raise ValueError('reference cut budget')
        for t in itertools.product(*(c[a] for a in g['args'])):
            u=frozenset().union(*t)
            if len(u)<=k:out.add(u)
        c[g['id']]=out
    return set(c)==set(o['cuts']) and all(c[x]=={frozenset(t) for t in o['cuts'][x]} for x in c) and m['output_cuts']==len(c[net['outputs'][0]])


def _certify_d07_f20(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    net=p['net'];s=order(net);impact=set(p['changed']);allnodes=set(net['inputs'])|{g['id'] for g in s}
    for g in s:
        if any(a in impact for a in g['args']):impact.add(g['id'])
    return o['affected_nodes']==sorted(impact) and o['unchanged_nodes']==sorted(allnodes-impact) and m['affected']==len(impact)


def _certify_d05_f15(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    q=p['initial'];y=[q];mod=1<<p['width']
    for a,e,r in zip(p['inputs'],p['enables'],p['resets']):
        if r:q=0
        elif e:q=(q+a)%mod
        y.append(q)
    return m['final']==q and o['series']['register']==y and o['series']['cycle']==list(range(len(y)))


def _certify_d06_f01_d06_f13(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    t=0;ends=[];wait=[];old=None;hits=0
    if fid=='D06-F13':
        ss=[]
        for r in p['rows']:
            same=r==old;hits+=same;ss.append(p['hit'] if same else p['miss']);old=r
    else:ss=p['service']
    for a,s in zip(p['arrivals'],ss):
        x=max(t,a);wait.append(x-a);t=x+s;ends.append(t)
    if fid=='D06-F13':return m['row_hits']==hits and math.isclose(m['finish'],t,rel_tol=1e-9) and np.allclose(o['end'],ends,rtol=1e-9,atol=0)
    return m['final_cycle']==t and m['total_wait']==sum(wait) and o['series']['wait']==wait and o['series']['finish']==ends


def _certify_d07_f08(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    n=p['stages'];dp=[None]*(n+1);dp[0]=(0.,0.)
    for i in range(1,n+1):
        c=[(dp[i-s][0]+d,dp[i-s][1]+a) for s,d,a in zip(p['span'],p['delay'],p['area']) if i>=s and dp[i-s] is not None]
        if c:dp[i]=min(c)
    q=o['cells'];return sum(p['span'][i] for i in q)==n and math.isclose(sum(p['delay'][i] for i in q),m['delay'],rel_tol=1e-9) and math.isclose(sum(p['area'][i] for i in q),m['area'],rel_tol=1e-9) and dp[n]==(m['delay'],m['area'])


def _certify_d07_f13(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    n=p['vertices'];free=[i for i in range(n) if i not in p['fixed']];best=None;it=itertools.product(range(-p['bound'],p['bound']+1),repeat=len(free))
    # Independent batched exhaustive enumeration, including lexicographic tie rule.
    while True:
        t=list(itertools.islice(it,8192))
        if not t:break
        R=np.zeros((len(t),n),dtype=np.int64);R[:,free]=np.asarray(t,dtype=np.int64).reshape(len(t),len(free))
        a=np.asarray([w+R[:,j]-R[:,i] for i,j,w in p['edges_spec']],dtype=np.int64).T
        if not p['edges_spec']:a=np.empty((len(t),0),dtype=np.int64)
        ok=np.all(a>=0,axis=1)
        if not np.any(ok):continue
        R=R[ok];a=a[ok];regs=a.sum(axis=1);ab=abs(R).sum(axis=1);keys=tuple(R[:,i] for i in range(n-1,-1,-1))+(ab,regs);j=np.lexsort(keys)[0];v=(int(regs[j]),int(ab[j]),R[j].tolist(),a[j].tolist())
        if best is None or v<best:best=v
    return m['legal'] and best[0]==m['registers'] and best[2]==o['retiming'] and best[3]==o['edge_registers']


def _certify_d07_f14(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    def classes(keys: '_EDAAny') -> 'list[_EDAAny]':
        d={};return [d.setdefault(x,len(d)) for x in keys]
    q=classes(p['output'])
    for _ in range(len(q)):
        v=classes([(q[i],tuple(q[j] for j in t)) for i,t in enumerate(p['transitions'])])
        if v==q:break
        q=v
    return m['states']==len(set(q)) and classes(o['partition'])==q


def _certify_d07_f17(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> 'bool':
    events=sorted([(a,1) for a,b in p['intervals']]+[(b,-1) for a,b in p['intervals']]);x=peak=0
    for _,d in events:x+=d;peak=max(x,peak)
    if peak!=m['units'] or sorted([q[:2] for q in o['mapping']])!=sorted(p['intervals']):return False
    last={}
    for a,b,u in sorted(o['mapping']):
        if not 0<=u<peak or last.get(u,-math.inf)>a:return False
        last[u]=b
    return True


def _certify_d16_f06(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    frontier={p['initial']};seen=set();bad=set(p['bad']);T=p['transitions']
    for d in range(p['depth']+1):
        if frontier&bad:
            path=o.get('counterexample',[]);return not m['safe_within_bound'] and m['counterexample_depth']==d and len(path)==d+1 and path[0]==p['initial'] and path[-1] in bad and all(b in T[a] for a,b in zip(path,path[1:]))
        seen|=frontier;frontier={b for a in frontier for b in T[a]}-seen
    return m['safe_within_bound'] and m['counterexample_depth']==-1 and m['visited']==len(seen)


def _certify_d16_f11(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    L,R=p['left'],p['right'];q=deque([(p['initial_left'],p['initial_right'],0)]);seen={(p['initial_left'],p['initial_right'])}
    while q:
        a,b,d=q.popleft()
        for x in p['alphabet']:
            aa,u=L[a][x];bb,v=R[b][x]
            if u!=v:
                z=o.get('counterexample',[]);i=p['initial_left'];j=p['initial_right'];diff=False
                for y in z:i,l=L[i][y];j,r=R[j][y];diff=l!=r
                return not m['equivalent'] and m['reachable_pairs']==len(seen) and len(z)==d+1 and diff
            if (aa,bb) not in seen:seen.add((aa,bb));q.append((aa,bb,d+1))
    return m['equivalent'] and m['reachable_pairs']==len(seen)

from types import MappingProxyType as _ReferenceMappingProxy
_REFERENCE_STRATEGIES = _ReferenceMappingProxy({
    'D05-F08': _certify_d05_f08,
    'D07-F01': _certify_d07_f01_d07_f03,
    'D07-F03': _certify_d07_f01_d07_f03,
    'D07-F04': _certify_d07_f04,
    'D07-F07': _certify_d07_f07,
    'D07-F20': _certify_d07_f20,
    'D05-F15': _certify_d05_f15,
    'D06-F01': _certify_d06_f01_d06_f13,
    'D06-F13': _certify_d06_f01_d06_f13,
    'D07-F08': _certify_d07_f08,
    'D07-F13': _certify_d07_f13,
    'D07-F14': _certify_d07_f14,
    'D07-F17': _certify_d07_f17,
    'D16-F06': _certify_d16_f06,
    'D16-F11': _certify_d16_f11,
})
