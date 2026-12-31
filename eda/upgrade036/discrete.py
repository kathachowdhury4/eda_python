"""Independent exact discrete logic, placement and validation upgrades."""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
from collections import deque,defaultdict,OrderedDict
from functools import reduce,lru_cache
from itertools import product
import operator,time,math
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import coo_matrix
from ..spec import require,result,clean
from ..models import MODELS

def order(net: '_EDAAny') -> 'list[_EDAAny]':
    require(isinstance(net,dict) and set(net)=={'inputs','gates','outputs'},'net schema')
    ins,gates,outs=net['inputs'],net['gates'],net['outputs'];require(1<=len(ins)<=12 and len(set(ins))==len(ins) and 1<=len(outs)<=128 and len(gates)<=256,'net limits')
    ids=set(ins);by={}
    for g in gates:
        require(set(g)=={'id','op','args'} and g['id'] not in ids and g['op'] in ('AND','OR','XOR','NOT','BUF','NAND','NOR'),'gate schema')
        require((len(g['args'])==1 if g['op'] in ('NOT','BUF') else 2<=len(g['args'])<=16),'arity');ids.add(g['id']);by[g['id']]=g
    require(all(isinstance(x,str) and x.isidentifier() and len(x)<=64 for x in ids|set(outs)) and set(outs)<=ids,'names')
    degree={};uses=defaultdict(list)
    for g in gates:
        require(set(g['args'])<=ids,'unknown signal')
        deps=set(g['args'])-set(ins);degree[g['id']]=len(deps)
        for d in deps:uses[d].append(g['id'])
    q=deque(x for x in by if degree[x]==0);seq=[]
    while q:
        v=q.popleft();seq.append(by[v])
        for w in uses[v]:
            degree[w]-=1
            if not degree[w]:q.append(w)
    require(len(seq)==len(gates),'cycle');return seq

def bit_eval(net: '_EDAAny',d: '_EDAAny',mask: '_EDAAny',fault: '_EDAAny'=None,seq: '_EDAAny'=None) -> 'dict[_EDAAny, _EDAAny]':
    d=dict(d)
    if fault and fault[0] in d:d[fault[0]]=mask if fault[1] else 0
    for g in order(net) if seq is None else seq:
        a=[d[x] for x in g['args']];op=g['op']
        if op in ('AND','NAND'):v=reduce(operator.and_,a)
        elif op in ('OR','NOR'):v=reduce(operator.or_,a)
        elif op=='XOR':v=reduce(operator.xor,a)
        else:v=a[0]
        if op in ('NOT','NAND','NOR'):v^=mask
        d[g['id']]=mask if fault and fault==(g['id'],1) else 0 if fault and fault==(g['id'],0) else v
    return {x:d[x] for x in net['outputs']}

def truth_bits(net: '_EDAAny',fault: '_EDAAny'=None) -> '_EDAAny':
    n=len(net['inputs']);N=1<<n;mask=(1<<N)-1;d={}
    for j,x in enumerate(net['inputs']):
        block=1<<(n-1-j);pattern=((1<<block)-1)<<block
        d[x]=pattern*(mask//((1<<(2*block))-1))
    return bit_eval(net,d,mask,fault)

def norm(net: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(net['outputs'])==1 and 1<=len(net['inputs'])<=8,'normalization limit')
    ins=net['inputs'];bits=truth_bits(net)[net['outputs'][0]];ones=[i for i in range(1<<len(ins)) if bits>>i&1]
    expr=' | '.join('('+' & '.join(x if i>>(len(ins)-j-1)&1 else '~'+x for j,x in enumerate(ins))+')' for i in ones) or '0'
    return result(dict(minterms=len(ones),expression=expr),minterms=ones)

def lut(net: '_EDAAny',k: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(net['inputs'])<=k<=8 and len(net['outputs'])==1,'LUT scope')
    return result(dict(mask=truth_bits(net)[net['outputs'][0]],inputs=len(net['inputs']),luts=1))

def equiv(left: '_EDAAny',right: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(left['inputs']==right['inputs'] and left['outputs']==right['outputs'],'interface mismatch')
    a,b=truth_bits(left),truth_bits(right);d=reduce(operator.or_,(a[x]^b[x] for x in a),0);counter=None
    if d:
        i=(d&-d).bit_length()-1;inputs={x:i>>(len(left['inputs'])-j-1)&1 for j,x in enumerate(left['inputs'])}
        counter={'left':dict(inputs,**{x:v>>i&1 for x,v in a.items()}),'right':dict(inputs,**{x:v>>i&1 for x,v in b.items()})}
    return result(dict(equivalent=not d,checked=1<<len(left['inputs'])),counterexample=counter)

def fault(net: '_EDAAny',site: '_EDAAny',stuck: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(stuck in (0,1) and site in set(net['inputs'])|{g['id'] for g in net['gates']},'fault scope')
    a,b=truth_bits(net),truth_bits(net,(site,stuck));d=reduce(operator.or_,(a[x]^b[x] for x in a),0)
    return result(dict(detected_vectors=d.bit_count(),total_vectors=1<<len(net['inputs'])))

def cycle(net: '_EDAAny',vectors: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(vectors)<=10000,'trace bound');seq=order(net);ins=net['inputs'];mask=(1<<len(vectors))-1;d={}
    for v in vectors:require(set(v)==set(ins) and all(x in (0,1) for x in v.values()),'binary vector')
    # Pack traces by byte arrays to avoid quadratic integer shifts.
    for x in ins:d[x]=int.from_bytes(np.packbits(np.asarray([v[x] for v in vectors],dtype=np.uint8),bitorder='little').tobytes(),'little')
    bits=bit_eval(net,d,mask,seq=seq)
    a={x:np.unpackbits(np.frombuffer(v.to_bytes((len(vectors)+7)//8,'little'),dtype=np.uint8),bitorder='little')[:len(vectors)].tolist() for x,v in bits.items()}
    out=[{x:a[x][i] for x in bits} for i in range(len(vectors))]
    return result(dict(final_first_output=out[-1][net['outputs'][0]]),outputs=out)

def dag(net: '_EDAAny',values: '_EDAAny') -> 'dict[str, _EDAAny]':
    seq=order(net);require(set(values)==set(net['inputs']) and all(v in (0,1) for v in values.values()),'binary input')
    out=bit_eval(net,values,1,seq=seq);return result(dict(first_output=out[net['outputs'][0]],gates=len(seq)),outputs=out,order=[g['id'] for g in seq])

def response(request: '_EDAAny',ack: '_EDAAny',bound: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(request)==len(ack)>0 and len(request)<=20000 and 0<=bound<=1000 and all(v in (0,1) for v in request+ack),'trace limits')
    nxt=len(ack)+bound+1;bad=[];pending=[]
    for i in reversed(range(len(ack))):
        if ack[i]:nxt=i
        if request[i] and nxt>i+bound:(bad if i+bound<len(ack) else pending).append(i)
    return result(dict(violations=len(bad),pending=len(pending)),violating_cycles=bad[::-1],pending_cycles=pending[::-1])

def pack_lut(functions: '_EDAAny',max_inputs: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=max_inputs<=8 and 1<=len(functions)<=500 and len({x['name'] for x in functions})==len(functions),'LUT scope')
    n=len(functions);sets=[set(x['inputs']) for x in functions];require(all(1<=len(x)<=max_inputs for x in sets),'inputs')
    edges=[(i,j) for i in range(n) for j in range(i+1,n) if len(sets[i]|sets[j])<=max_inputs]
    require(len(edges)<=50000,'optimization budget')
    pairs=[]
    if edges:
        A=coo_matrix((np.ones(2*len(edges)),([i for e in edges for i in e],np.repeat(np.arange(len(edges)),2))),shape=(n,len(edges))).tocsc()
        r=milp(-np.ones(len(edges)),integrality=np.ones(len(edges)),bounds=Bounds(0,1),constraints=LinearConstraint(A,0,1),options={'time_limit':10.})
        require(r.success,'exact matching not proven');pairs=[e for e,x in zip(edges,r.x) if x>.5]
    used={i for e in pairs for i in e};groups=[list(e) for e in pairs]+[[i] for i in range(n) if i not in used]
    return result(dict(sites=len(groups)),packing=[dict(names=[functions[i]['name'] for i in g],inputs=sorted(set.union(*(sets[i] for i in g)))) for g in groups])

def clock_region(loads: '_EDAAny',regions: '_EDAAny',capacity: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=regions<=1000 and 1<=len(loads)<=10000 and all(type(x)is int and 0<x<=capacity for x in loads),'region bounds')
    # Exact bounded search only if greedy misses, branch symmetry removed.
    vals=sorted(loads,reverse=True);left=[capacity]*regions;ok=True
    for v in vals:
        i=next((j for j,c in enumerate(left) if c>=v),None)
        if i is None:ok=False;break
        left[i]-=v
    if not ok:
        require(len(vals)<=45 and regions<=15 and sum(vals)<=regions*capacity,'exact search scope')
        left=[capacity]*regions;visited=0
        def rec(i: '_EDAAny') -> 'bool':
            nonlocal visited
            visited+=1;require(visited<=200000,'search budget')
            if i==len(vals):return True
            seen=set()
            for j,c in enumerate(left):
                if c>=vals[i] and c not in seen:
                    seen.add(c);left[j]-=vals[i]
                    if rec(i+1):return True
                    left[j]+=vals[i]
            return False
        require(rec(0),'infeasible clock region')
    return result(dict(placed=len(loads)),remaining=left)

def drc(rectangles: '_EDAAny',min_width: '_EDAAny',min_spacing: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(0<len(rectangles)<=500 and min_width>=0 and min_spacing>=0,'DRC bounds')
    r=np.asarray(rectangles,float);require(r.shape==(len(rectangles),4) and np.all(r[:,0]<r[:,2]) and np.all(r[:,1]<r[:,3]),'rectangles')
    v=[['width',i] for i,a in enumerate(r) if min(a[2]-a[0],a[3]-a[1])<min_width]
    # Sweep x interval, retaining only pairs whose x gap can violate spacing.
    active=[];s=[]
    for i in np.argsort(r[:,0],kind='stable'):
        a=r[i];active=[j for j in active if a[0]-r[j,2]<min_spacing]
        for j in active:
            b=r[j];dy=max(0,a[1]-b[3],b[1]-a[3]);dx=max(0,a[0]-b[2],b[0]-a[2])
            if math.hypot(dx,dy)<min_spacing:s.append(['spacing',int(min(i,j)),int(max(i,j))])
        active.append(i)
    v+=s;v.sort(key=lambda q:(q[-1],0 if q[0]=='width' else 1,q[1]))
    return result(dict(violations=len(v),passes=not v),violations=v)

def cache(addresses: '_EDAAny',line_bytes: '_EDAAny',sets: '_EDAAny',ways: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=line_bytes<=65536 and 1<=sets<=1024 and 1<=ways<=64 and 1<=len(addresses)<=20000 and all(type(a)is int and a>=0 for a in addresses),'cache bounds')
    store=[OrderedDict() for _ in range(sets)];hits=0
    for a in addresses:
        b=a//line_bytes;t=store[b%sets]
        if b in t:hits+=1;t.move_to_end(b)
        else:
            t[b]=None
            if len(t)>ways:t.popitem(last=False)
    return result(dict(hits=hits,misses=len(addresses)-hits,hit_rate=hits/len(addresses)))

def weighted_rr(weights: '_EDAAny',cycles: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(weights)<=128 and all(type(w)is int and 1<=w<=1000 for w in weights) and 0<=cycles<=10000,'weights')
    from bisect import bisect_right
    from itertools import accumulate
    p=list(accumulate(weights));return result(dict(grants=[bisect_right(p,i%p[-1]) for i in range(cycles)]))

# Exact independent reference with scalar recursive gate logic (not original or packed engine).
def scalar(net: '_EDAAny',values: '_EDAAny',fault: '_EDAAny'=None) -> 'dict[_EDAAny, _EDAAny]':
    d=dict(values);gates={g['id']:g for g in net['gates']}
    def val(x: '_EDAAny') -> '_EDAAny':
        if fault and x==fault[0]:return fault[1]
        if x in d:return int(d[x])
        g=gates[x];a=[val(t) for t in g['args']];op=g['op']
        if op in ('AND','NAND'):v=int(all(a))
        elif op in ('OR','NOR'):v=int(any(a))
        elif op=='XOR':v=sum(a)%2
        else:v=a[0]
        if op in ('NOT','NAND','NOR'):v=1-v
        d[x]=v;return v
    return {x:val(x) for x in net['outputs']}

def trace(net: '_EDAAny') -> 'list[_EDAAny]':
    return [scalar(net,dict(zip(net['inputs'],v))) for v in product((0,1),repeat=len(net['inputs']))]

def certify(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> '_EDAAny':
    m=o['metrics']
    if fid=='D05-F01':
        a=trace(p['net']);one=[i for i,v in enumerate(a) if next(iter(v.values()))]
        return m['minterms']==len(one) and o['minterms']==one
    if fid=='D08-F01':
        a=trace(p['net']);return m['mask']==sum(next(iter(v.values()))<<i for i,v in enumerate(a))
    if fid=='D16-F10':return m['equivalent']==(trace(p['left'])==trace(p['right'])) and m['checked']==2**len(p['left']['inputs'])
    if fid=='D16-F14':
        net=p['net'];n=sum(scalar(net,dict(zip(net['inputs'],v)))!=scalar(net,dict(zip(net['inputs'],v)),(p['site'],p['stuck'])) for v in product((0,1),repeat=len(net['inputs'])))
        return m['detected_vectors']==n and m['total_vectors']==2**len(net['inputs'])
    if fid=='D16-F02':return o['outputs']==[scalar(p['net'],v) for v in p['vectors']]
    if fid=='D05-F11':return o['outputs']==scalar(p['net'],p['values']) and m['gates']==len(p['net']['gates'])
    if fid=='D16-F05':
        ack=np.flatnonzero(p['ack']);bad=[];pending=[]
        for i,v in enumerate(p['request']):
            j=int(np.searchsorted(ack,i));ok=j<len(ack) and ack[j]<=i+p['bound']
            if v and not ok:(bad if i+p['bound']<len(p['ack']) else pending).append(i)
        return o['violating_cycles']==bad and o['pending_cycles']==pending
    if fid=='D08-F02':
        f=p['functions'];require(len(f)<=22,'independent optimality proof scope')
        s=[set(x['inputs']) for x in f]
        @lru_cache(None)
        def opt(mask: '_EDAAny') -> '_EDAAny':
            if not mask:return 0
            i=(mask&-mask).bit_length()-1;rest=mask^(1<<i);v=1+opt(rest)
            for j in range(i+1,len(f)):
                if rest>>j&1 and len(s[i]|s[j])<=p['max_inputs']:v=min(v,1+opt(rest^(1<<j)))
            return v
        groups=o['packing'];return m['sites']==opt((1<<len(f))-1) and sorted(x for g in groups for x in g['names'])==sorted(x['name'] for x in f) and all(len(g['names'])<=2 and len(g['inputs'])<=p['max_inputs'] for g in groups)
    if fid=='D08-F08':
        # Exact separate subset partition DP for bounded references.
        a=p['loads'];require(len(a)<=22,'independent partition bound')
        n=len(a);cap=p['capacity'];bins=[(n+1,0)]*(1<<n);bins[0]=(1,cap)
        for mask in range(1,1<<n):
            # DP minimizes used bins, breaks ties by maximum remaining capacity.
            best=(n+1,0)
            for j in range(n):
                if mask>>j&1:
                    b,r=bins[mask^(1<<j)];z=(b,r-a[j]) if r>=a[j] else (b+1,cap-a[j])
                    if (z[0],-z[1])<(best[0],-best[1]):best=z
            bins[mask]=best
        return bins[-1][0]<=p['regions'] and m['placed']==n and min(o['remaining'])>=0 and sum(o['remaining'])==cap*p['regions']-sum(a)
    if fid=='D16-F19':
        r=np.asarray(p['rectangles']);n=len(r);v=[]
        for i in range(n):
            a=r[i]
            if min(a[2]-a[0],a[3]-a[1])<p['min_width']:v.append(['width',i])
            b=r[:i];dx=np.maximum(0,np.maximum(a[0]-b[:,2],b[:,0]-a[2]));dy=np.maximum(0,np.maximum(a[1]-b[:,3],b[:,1]-a[3]))
            for j in np.flatnonzero(np.hypot(dx,dy)<p['min_spacing']):v.append(['spacing',int(j),i])
        return o['violations']==v and m['violations']==len(v)
    if fid=='D06-F11':
        # Last-use timestamps, independently reconstruct LRU choices.
        store=[{} for _ in range(p['sets'])];hits=0
        for t,a in enumerate(p['addresses']):
            b=a//p['line_bytes'];d=store[b%p['sets']]
            if b in d:hits+=1
            elif len(d)==p['ways']:del d[min(d,key=d.get)]
            d[b]=t
        return m['hits']==hits and m['misses']==len(p['addresses'])-hits
    if fid=='D06-F08':
        grants=[]
        for i in range(p['cycles']):
            r=i%sum(p['weights']);j=0
            while r>=p['weights'][j]:r-=p['weights'][j];j+=1
            grants.append(j)
        return m['grants']==grants
    raise KeyError(fid)

def long_net(n: 'int'=8,gates: 'int'=200) -> 'dict[_EDAAny, _EDAAny]':
    ins=[f'i{i}' for i in range(n)];g=[];prev=ins[0]
    for i in range(gates):
        x=f'g{i}';g.append(dict(id=x,op='XOR' if i%3 else 'AND',args=[prev,ins[(i+1)%n]]));prev=x
    return dict(inputs=ins,gates=g,outputs=[prev])
N8=long_net();N12=long_net(12,80)
D={
'D05-F01':(norm,dict(net=N8),'Bit-parallel normalization'),
'D08-F01':(lut,dict(net=N8,k=8),'Bit-parallel truth LUT'),
'D16-F10':(equiv,dict(left=N12,right=N12),'Bit-parallel exact equivalence'),
'D16-F14':(fault,dict(net=N12,site='g10',stuck=0),'Bit-parallel fault simulation'),
'D16-F02':(cycle,dict(net=N8,vectors=[{x:(i>>j)&1 for j,x in enumerate(N8['inputs'])} for i in range(1500)]),'Packed trace simulation'),
'D05-F11':(dag,dict(net=N8,values={x:1 for x in N8['inputs']}),'Kahn dependency scheduling'),
'D16-F05':(response,dict(request=[1]*10000,ack=[0]*10000,bound=1000),'Reverse linear temporal assertion scan'),
'D08-F02':(pack_lut,dict(functions=[dict(name='a',inputs=['x']),dict(name='b',inputs=['y']),dict(name='c',inputs=['x','z']),dict(name='d',inputs=['y','w'])],max_inputs=2),'Exact maximum matching LUT packing'),
'D08-F08':(clock_region,dict(loads=[6,5,3,2,2,2],regions=2,capacity=10),'Exact bounded bin packing fallback'),
'D16-F19':(drc,dict(rectangles=[[i*3.,0.,i*3.+1.,1.] for i in range(500)],min_width=.5,min_spacing=.5),'Sweep-line geometry DRC'),
'D06-F11':(cache,dict(addresses=list(range(64))*300,line_bytes=1,sets=1,ways=64),'Constant-time LRU'),
'D06-F08':(weighted_rr,dict(weights=[1000]*128,cycles=1),'Compressed schedule prefix search'),
}
def compare(fid: '_EDAAny',parameters: '_EDAAny'=None,*,include_output: 'bool'=True,repeat: 'int'=3) -> 'dict[_EDAAny, _EDAAny]':
    model=MODELS[fid];fn,_,principle=D[fid];p=model.parameters(parameters);rows=[];outputs={}
    for name,fn0 in [('core',model.solver),('upgrade',fn)]:
        try:
            times=[]
            for _ in range(repeat):
                t=time.perf_counter();o=clean(fn0(**p));times.append(time.perf_counter()-t)
            ok=bool(certify(fid,p,o));rows.append(dict(option=name,grade=100. if ok else 0.,eligible=ok,seconds=float(np.median(times)),checks={'exact_independent_verification':ok}));outputs[name]=o
        except Exception as e:rows.append(dict(option=name,grade=None,eligible=False,failure=type(e).__name__,message=_eda_handled_error(e)[:160]))
    c,u=rows;improved=u['eligible'] and (not c['eligible'] or u['seconds']*2<c['seconds'])
    selected='upgrade' if improved else 'core' if c['eligible'] else None
    r=dict(family_id=fid,upgrade_id=fid+'-U036',principle=principle,comparison=rows,material_improvement=improved,selected=selected,scope=model.scope)
    if include_output:r['output']=outputs.get(selected)
    return r
