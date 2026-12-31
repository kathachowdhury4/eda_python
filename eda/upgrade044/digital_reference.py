from typing import Any as _EDAAny
import ast,itertools,math
from collections import deque
from functools import lru_cache
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from . import digital_more as k
D={
'D05-F04':(k.kmap,dict(inputs=['a','b','c','d'],ones=[1,3,5,7,9,11,13,15],dont_cares=[]),'Prime-implicant exact K-map covering'),
'D05-F05':(k.minimize,dict(inputs=[f'x{i}' for i in range(8)],minterms=list(range(1,256,2))),'Exact minimum prime-implicant set cover'),
'D05-F06':(k.cover,dict(width=8,ones=list(range(1,256,2)),dont_cares=[]),'Bitset prime-implicant irredundant cover'),
'D05-F13':(k.mealy,dict(states=[str(i) for i in range(128)],initial='127',symbols=['x']*10000,table={'127':{'x':['127',1]}}),'Cached deterministic transition execution'),
'D05-F18':(k.reset,dict(initial=0,data=list(range(10000)),reset=[False]*10000,clock=[True,False]*5000,asynchronous=True),'Prefix-index register event resolution'),
'D06-F11':(k.cache,dict(addresses=[i%64 for i in range(20000)],line_bytes=1,sets=1,ways=64),'Constant-time LRU recency map'),
'D06-F03':(k.wormhole,dict(hops=100,flits=5000,buffer=1,cycles=10000,sink_ready=[True]*10000),'Bitset FIFO occupancy and backpressure'),
}
def mask_expression(expr: '_EDAAny',inputs: '_EDAAny') -> '_EDAAny':
    tree=ast.parse(expr,mode='eval');N=1<<len(inputs);mask=(1<<N)-1
    v={x:sum(1<<i for i in range(N) if i>>(len(inputs)-j-1)&1) for j,x in enumerate(inputs)}
    def visit(x: '_EDAAny') -> '_EDAAny':
        if isinstance(x,ast.Name):return v[x.id]
        if isinstance(x,ast.Constant) and type(x.value)is bool:return mask if x.value else 0
        if isinstance(x,ast.UnaryOp) and isinstance(x.op,ast.Invert):return mask^visit(x.operand)
        if isinstance(x,ast.BinOp):
            if isinstance(x.op,ast.BitAnd):return visit(x.left)&visit(x.right)
            if isinstance(x.op,ast.BitOr):return visit(x.left)|visit(x.right)
        raise ValueError('unsupported expression syntax')
    return visit(tree.body)
def objective(expr: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    def flatten(node: '_EDAAny',op: '_EDAAny') -> '_EDAAny':
        if isinstance(node,ast.BinOp) and isinstance(node.op,op):return flatten(node.left,op)+flatten(node.right,op)
        return [node]
    n=ast.parse(expr,mode='eval').body
    if isinstance(n,ast.Constant):return (int(n.value),0)
    terms=flatten(n,ast.BitOr);return len(terms),sum(len(flatten(t,ast.BitAnd)) for t in terms)
@lru_cache(maxsize=12)
def cubes(width: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    # Independent ternary enumeration, immutable truth-table masks.
    n=1<<width; full=(1<<n)-1
    one=[sum(1<<i for i in range(n) if i>>j&1) for j in range(width)]
    out=[]
    for c in itertools.product((-1,0,1),repeat=width):
        mask=full; cost=0
        for j,x in enumerate(c):
            if x!=-1:mask &= one[j] if x else full^one[j];cost+=1
        out.append((mask,cost))
    return tuple(out)
def mincover(width: '_EDAAny',ones: '_EDAAny',dc: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    # Exact cover independent from the candidate prime-implicant algorithm.
    if not ones:return (0,0)
    on=sum(1<<x for x in set(ones));allow=on|sum(1<<x for x in set(dc))
    cols={}
    for mask,cost in cubes(width):
        cov=mask&on
        if cov and not mask&~allow:cols[cov]=min(cost,cols.get(cov,width+1))
    # Eliminate dominated columns; each replacement has equal or lower cost.
    best=[]
    for cov,cost in sorted(cols.items(),key=lambda x:(x[1],-x[0].bit_count())):
        if not any(cov&~other==0 for other,_ in best):best.append((cov,cost))
    essential={}
    for x in set(ones):
        bit=1<<x; choices=[(a,b) for a,b in best if a&bit]
        if len(choices)==1:essential[choices[0][0]]=choices[0][1]
    remaining=on
    for a in essential:remaining &= ~a
    if not remaining:return len(essential),sum(essential.values())
    rows=[x for x in set(ones) if remaining>>x&1];active=[(a,b) for a,b in best if a&remaining]
    A=np.asarray([[int(a>>x&1) for a,b in active] for x in rows],dtype=float)
    cost=np.asarray([b for a,b in active]);big=width*len(ones)+1
    opt=milp(big+cost,integrality=np.ones(len(cost)),bounds=Bounds(0,1),constraints=LinearConstraint(A,1,np.inf),options={'time_limit':5})
    if not opt.success:raise ValueError('Independent exact cover proof unavailable')
    selected=np.rint(opt.x).astype(int);return len(essential)+int(selected.sum()),sum(essential.values())+int(cost@selected)
def certify(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> '_EDAAny':
    m=o['metrics']
    if fid in ('D05-F04','D05-F05'):
        ones=p['ones'] if fid=='D05-F04' else p['minterms'];dc=p.get('dont_cares',[]);ins=p['inputs'];on=sum(1<<x for x in ones);allowed=on|sum(1<<x for x in dc)
        got=mask_expression(m['expression'],ins)
        if got&on!=on or got&~allowed:return False
        if fid=='D05-F05' and (not m['equivalent'] or m['minterms']!=len(ones)):return False
        return objective(m['expression'])==mincover(len(ins),ones,dc)
    if fid=='D05-F06':
        width=p['width'];allow=set(p['ones'])|set(p['dont_cares']);on=set(p['ones']);covers=[]
        for cube in o['cover']:
            if len(cube)!=width or any(x not in '01-' for x in cube):return False
            covers.append({x for x in range(2**width) if all(a=='-' or a==b for a,b in zip(cube,format(x,f'0{width}b')))})
        union=set().union(*covers)
        return on<=union<=allow and m['equivalent'] and m['cubes']==len(covers) and all(not on<=set().union(*(covers[:i]+covers[i+1:])) for i in range(len(covers)))
    if fid=='D05-F13':
        q=p['initial'];y=[]
        for s in p['symbols']:q,v=p['table'][q][s];y.append(v)
        return m['final_state']==q and m['outputs']==y
    if fid=='D05-F18':
        q=p['initial'];v=[]
        for d,r,c in zip(p['data'],p['reset'],p['clock']):
            if c:q=0 if r else d
            elif r and p['asynchronous']:q=0
            v.append(q)
        return o['trace']==v and m['final']==q and m['reset_value']==(v[1] if len(v)>1 else q)
    if fid=='D06-F11':
        # Independent reuse-distance calculation by last-access timestamps.
        stamp=[{} for _ in range(p['sets'])];hits=0
        for i,a in enumerate(p['addresses']):
            b=a//p['line_bytes'];s=stamp[b%p['sets']]
            if b in s:hits+=1
            s[b]=i
            if len(s)>p['ways']:del s[min(s,key=s.get)]
        return m['hits']==hits and m['misses']==len(p['addresses'])-hits and m['hit_rate']==hits/len(p['addresses'])
    if fid=='D06-F03':
        q=[deque() for _ in range(p['hops'])];sent=0;recv=[];stall=0
        for t in range(p['cycles']):
            if p['sink_ready'][t] and q[-1]:recv.append(q[-1].popleft())
            for i in range(len(q)-2,-1,-1):
                if q[i]:
                    if len(q[i+1])<p['buffer']:q[i+1].append(q[i].popleft())
                    else:stall+=1
            if sent<p['flits'] and len(q[0])<p['buffer']:q[0].append(sent);sent+=1
            if len(recv)==p['flits']:break
        return o['received']==recv and m['delivered']==len(recv) and m['complete']==(len(recv)==p['flits']) and m['stalls']==stall and m['cycles']==t+1
    raise KeyError(fid)
