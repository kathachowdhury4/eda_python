"""Bounded synthesis, verification, placement and indexed solid geometry kernels."""
from typing import Any as _EDAAny
import math,itertools,heapq
from collections import deque,defaultdict
from fractions import Fraction
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from ..digital import order
from ..spec import require,positive,result
from ..geometry import geo

def bdd(variables: '_EDAAny',bits: '_EDAAny') -> 'dict[str, _EDAAny]':
    n=len(variables);require(1<=n<=10 and len(set(variables))==n and len(bits)==2**n and all(x in (0,1) for x in bits),'truth table')
    row=list(bits);nodes={};idx=2
    for var in reversed(variables):
        pairs={};nxt=[]
        for a,b in zip(row[::2],row[1::2]):
            if a==b:nxt.append(a);continue
            if (a,b) not in pairs:pairs[a,b]=idx;nodes[str(idx)]={'variable':var,'low':a,'high':b};idx+=1
            nxt.append(pairs[a,b])
        row=nxt
    return result(dict(nonterminal_nodes=len(nodes),root=row[0]),nodes=nodes)

def rr(requests: '_EDAAny',initial: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(0<len(requests)<=10000 and 1<=len(requests[0])<=128,'request bounds');n=len(requests[0]);require(0<=initial<n and all(len(x)==n for x in requests),'request shape')
    a=np.asarray(requests);require(np.all((a==0)|(a==1)),'binary requests')
    packed=np.packbits(a.astype(np.uint8),axis=1,bitorder='little');p=initial;g=[]
    for row in packed:
        mask=int.from_bytes(row.tobytes(),'little');hi=mask>>p
        if hi:q=p+(hi&-hi).bit_length()-1
        elif mask:q=(mask&-mask).bit_length()-1
        else:q=-1
        g.append(q)
        if q>=0:p=(q+1)%n
    return result(dict(grants=g,granted_cycles=sum(x>=0 for x in g)))

def bitcuts(net: '_EDAAny',k: '_EDAAny',*,minimal: '_EDAAny',target: '_EDAAny'=None) -> 'dict[_EDAAny, _EDAAny]':
    seq=order(net)
    if target is not None:
        by={g['id']:g for g in seq};needed={target};todo=[target]
        while todo:
            g=by.get(todo.pop())
            if g:
                for a in g['args']:
                    if a not in needed:needed.add(a);todo.append(a)
        seq=[g for g in seq if g['id'] in needed]
    ids=net['inputs']+[x['id'] for x in seq];index={x:i for i,x in enumerate(ids)};c={i:{1<<index[i]} for i in net['inputs']}
    for g in seq:
        acc={0}
        for a in g['args']:
            acc={x|y for x in acc for y in c[a] if (x|y).bit_count()<=k};require(len(acc)<=2000,'cut cap')
        acc.add(1<<index[g['id']]);require(len(acc)<=(2000 if minimal else 1000),'cut cap')
        if minimal:
            q=set()
            for x in acc:
                y=(x-1)&x
                while y and y not in acc:y=(y-1)&x
                if not y:q.add(x)
            acc=q
        c[g['id']]=acc
    def decode(x: '_EDAAny') -> '_EDAAny':
        result=[]
        while x:
            bit=x&-x;result.append(ids[bit.bit_length()-1]);x^=bit
        return sorted(result)
    if target is not None:c={target:c[target]}
    return {i:[sorted(x) for x in sorted([decode(b) for b in v],key=lambda s:(len(s),s) if minimal else tuple(s))] for i,v in c.items()}

def cuts(net: '_EDAAny',node: '_EDAAny',k: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=k<=6,'cut bound');c=bitcuts(net,k,minimal=True,target=node);require(node in c,'node');return result(dict(cut_count=len(c[node])),cuts=c[node])

def feasible(net: '_EDAAny',k: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(2<=k<=6,'cut bound');c=bitcuts(net,k,minimal=False);return result(dict(output_cuts=len(c[net['outputs'][0]])),cuts=c)

def bittruth(net: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    seq=order(net);n=len(net['inputs']);N=2**n;mask=(1<<N)-1;d={}
    for j,x in enumerate(net['inputs']):d[x]=sum(1<<i for i in range(N) if i>>(n-j-1)&1)
    for g in seq:
        a=[d[x] for x in g['args']];op=g['op'];v=a[0]
        if op=='NOT':v^=mask
        elif op!='BUF':
            for b in a[1:]:
                if op in ('AND','NAND'):v&=b
                elif op in ('OR','NOR'):v|=b
                elif op=='XOR':v^=b
                else:raise ValueError('unsupported gate')
            if op in ('NAND','NOR'):v^=mask
        d[g['id']]=v
    return {x:d[x] for x in net['outputs']}

def share(net: '_EDAAny') -> 'dict[str, _EDAAny]':
    seq=order(net);aliases={x:x for x in net['inputs']};cache={};gates=[]
    for g in seq:
        op=g['op'];a=[aliases[x] for x in g['args']];key=(op,tuple(sorted(a)) if op not in ('NOT','BUF') else tuple(a))
        if key in cache:aliases[g['id']]=cache[key]
        else:aliases[g['id']]=g['id'];cache[key]=g['id'];gates.append(dict(id=g['id'],op=op,args=a))
    for x in net['outputs']:
        if aliases[x]!=x:gates.append(dict(id=x,op='BUF',args=[aliases[x]]))
    new=dict(inputs=net['inputs'],gates=gates,outputs=net['outputs']);ok=bittruth(net)==bittruth(new);require(ok,'logic mismatch')
    return result(dict(removed_gates=len(seq)-len(gates),equivalent=ok),netlist=new)

def quadratic(anchors: '_EDAAny',free: '_EDAAny',edges: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(free)<=200 and len(set(free))==len(free) and not set(free)&set(anchors) and all(isinstance(x,list) and len(x)==2 for x in anchors.values()),'placement input')
    idx={x:i for i,x in enumerate(free)};nodes=set(idx)|set(anchors);n=len(free);a=[];b=[];v=[];rhs=np.zeros((n,2));adj=defaultdict(set)
    for u,w,c in edges:
        positive(weight=c);require(u!=w and {u,w}<=nodes,'edge');adj[u].add(w);adj[w].add(u)
        for i,j in ((u,w),(w,u)):
            if i not in idx:continue
            s=idx[i];a.append(s);b.append(s);v.append(c)
            if j in idx:a.append(s);b.append(idx[j]);v.append(-c)
            else:rhs[s]+=c*np.asarray(anchors[j])
    seen=set(anchors);q=deque(seen)
    while q:
        for j in adj[q.popleft()]-seen:seen.add(j);q.append(j)
    require(set(free)<=seen,'unanchored component')
    A=coo_matrix((v,(a,b)),shape=(n,n)).tocsc();x=spsolve(A,rhs);x=np.reshape(x,(n,2));require(np.linalg.norm(A@x-rhs,np.inf)<1e-6*max(1,np.linalg.norm(rhs,np.inf)),'residual')
    return result(dict(first_x=x[0,0],first_y=x[0,1]),locations={**anchors,**dict(zip(free,x))})

def fm(vertices: '_EDAAny',nets: '_EDAAny',partition: '_EDAAny',imbalance: '_EDAAny',passes: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(2<=vertices<=100 and len(partition)==vertices and set(partition)=={0,1} and 0<=imbalance<=vertices and 1<=passes<=20 and all(2<=len(n)<=vertices and all(type(i)is int and 0<=i<vertices for i in n) for n in nets),'hypergraph')
    def legal(n: '_EDAAny') -> '_EDAAny':return 0<n<vertices and abs(vertices-2*n)<=imbalance
    require(legal(sum(partition)),'initial balance')
    nets=[set(n) for n in nets];inc=[[] for _ in partition]
    for j,n in enumerate(nets):
        for i in n:inc[i].append(j)
    def crossing(n: '_EDAAny',j: '_EDAAny') -> 'int':return int(0<n<len(nets[j]))
    p=partition.copy()
    for _ in range(passes):
        q=p.copy();cnt=[sum(q[i] for i in n) for n in nets];cost=sum(crossing(x,j) for j,x in enumerate(cnt));best=cost;bestq=q.copy();ones=sum(q);left=set(range(vertices))
        while left:
            cand=[]
            for i in left:
                d=1-2*q[i]
                if legal(ones+d):cand.append((sum(crossing(cnt[j]+d,j)-crossing(cnt[j],j) for j in inc[i]),i))
            if not cand:break
            delta,i=min(cand);d=1-2*q[i];ones+=d;q[i]=1-q[i];left.remove(i);cost+=delta
            for j in inc[i]:cnt[j]+=d
            if cost<best:best=cost;bestq=q.copy()
        if p==bestq:break
        p=bestq
    return result(dict(cut=sum(len({p[i] for i in n})==2 for n in nets),balance=abs(vertices-2*sum(p))),partition=p)

def legalize(targets: '_EDAAny',widths: '_EDAAny',row_width: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(targets)==len(widths)<=1000 and all(type(w)is int and w>0 for w in widths) and sum(widths)<=row_width and 1<=row_width<=100000,'row bounds')
    idx=np.argsort(targets,kind='stable');w=np.asarray(widths)[idx];offset=np.r_[0,np.cumsum(w)[:-1]];t=np.asarray(targets)[idx]-offset;blocks=[]
    for x in t:
        blocks.append([float(x),1])
        while len(blocks)>1 and blocks[-2][0]/blocks[-2][1]>blocks[-1][0]/blocks[-1][1]:
            b,n=blocks.pop();blocks[-1][0]+=b;blocks[-1][1]+=n
    z=np.repeat([s/n for s,n in blocks],[n for s,n in blocks]);x=np.rint(np.clip(z,0,row_width-sum(widths))).astype(int)+offset;out=np.zeros(len(w),int);out[idx]=x
    return result(dict(legal=True,total_displacement=np.abs(out-targets).sum()),positions=out)

def swaps(positions: '_EDAAny',nets: '_EDAAny',passes: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=len(positions)<=100 and len({tuple(p) for p in positions})==len(positions) and 1<=passes<=20,'swap bounds')
    p=[list(x) for x in positions];n=len(p);inc=[set() for _ in p]
    require(all(len(net)>=2 and all(type(i)is int and 0<=i<n for i in net) for net in nets),'net')
    for j,net in enumerate(nets):
        for i in net:inc[i].add(j)
    def wire(net: '_EDAAny') -> '_EDAAny':
        q=[p[i] for i in net];x,y=zip(*q);return max(x)-min(x)+max(y)-min(y)
    cache=[wire(net) for net in nets]
    for _ in range(passes):
        for i,j in itertools.combinations(range(n),2):
            affected=inc[i]|inc[j];old=math.fsum(cache[k] for k in affected);p[i],p[j]=p[j],p[i];new={k:wire(nets[k]) for k in affected}
            if math.fsum(new.values())<old:
                for k,v in new.items():cache[k]=v
            else:p[i],p[j]=p[j],p[i]
    return result(dict(hpwl=math.fsum(cache)),positions=p)

def route(rows: '_EDAAny',cols: '_EDAAny',start: '_EDAAny',goal: '_EDAAny',blocked: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=rows<=200 and 1<=cols<=200 and len(blocked)<=40000,'grid bound')
    require(all(isinstance(p,list) and len(p)==2 and all(type(x)is int for x in p) and 0<=p[0]<rows and 0<=p[1]<cols for p in [start,goal]+blocked),'point')
    s=tuple(start);g=tuple(goal);b=set(map(tuple,blocked));require(s not in b and g not in b,'blocked endpoint')
    # Unit edge weights: exact Manhattan A* with greater-g tie break.
    q=[(abs(s[0]-g[0])+abs(s[1]-g[1]),0,s)];cost={s:0};prev={};visited=0
    while q:
        _,ng,u=heapq.heappop(q);d=-ng
        if d!=cost[u]:continue
        visited+=1
        if u==g:
            path=[u]
            while u!=s:u=prev[u];path.append(u)
            return result(dict(length=d,visited=visited),path=path[::-1],blocked=sorted(b),grid=[rows,cols])
        for v in ((u[0]+1,u[1]),(u[0]-1,u[1]),(u[0],u[1]+1),(u[0],u[1]-1)):
            if 0<=v[0]<rows and 0<=v[1]<cols and v not in b and d+1<cost.get(v,math.inf):cost[v]=d+1;prev[v]=u;heapq.heappush(q,(d+1+abs(v[0]-g[0])+abs(v[1]-g[1]),-d-1,v))
    raise ValueError('no path')

def stack(width: '_EDAAny',depth: '_EDAAny',layers: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(width=width,depth=depth);require(1<=len(layers)<=8,'layer bound')
    vs=[];fs=[];solids=[];z=0.
    F=[[0,2,1],[0,3,2],[4,5,6],[4,6,7],[0,1,5],[0,5,4],[1,2,6],[1,6,5],[2,3,7],[2,7,6],[3,0,4],[3,4,7]]
    for layer in layers:
        require(set(layer)=={'name','thickness','conductivity'},'layer fields');h=layer['thickness'];positive(thickness=h,conductivity=layer['conductivity']);Z=z+h;require(Z>z,'collapsed layer')
        base=len(vs);vs.extend([[x,y,t] for t in (z,Z) for x,y in ((0.,0.),(width,0.),(width,depth),(0.,depth))]);fs.extend([[base+i for i in f] for f in F]);solids.append(dict(name=layer['name'],first_face=len(fs)-12,face_count=12,z_min=z,z_max=Z));z=Z
    return result(dict(volume_m3=width*depth*math.fsum(l['thickness'] for l in layers),solid_count=len(layers)),geometry=dict(vertices_m=vs,surface_triangles=fs,solids=solids))

def bumps(rows: '_EDAAny',cols: '_EDAAny',radius: '_EDAAny',height: '_EDAAny',pitch: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(radius=radius,height=height,pitch=pitch);require(1<=rows*cols<=100 and rows>0 and cols>0 and pitch>=2*radius,'array')
    # 48-sided indexed cylindrical mesh: sagitta <0.22%, volume error <0.3%.
    n=48;theta=np.arange(n)*2*math.pi/n;ring=np.column_stack((radius*np.cos(theta),radius*np.sin(theta)))
    V=np.vstack((np.column_stack((ring,np.zeros(n))),np.column_stack((ring,np.full(n,height))),[[0,0,0],[0,0,height]]));F=[]
    for i in range(n):
        j=(i+1)%n;F.extend([[i,j,j+n],[i,j+n,i+n],[2*n,j,i],[2*n+1,i+n,j+n]])
    F=np.asarray(F);vs=[];fs=[]
    for i in range(cols):
        for j in range(rows):
            fs.extend((F+len(vs)).tolist());vs.extend((V+[i*pitch,j*pitch,0]).tolist())
    count=rows*cols;return result(dict(volume_m3=count*math.pi*radius**2*height,solid_count=count,bumps=count,total_contact_m2=count*math.pi*radius**2),geometry=dict(vertices_m=vs,surface_triangles=fs))

def assertion(request: '_EDAAny',ack: '_EDAAny',bound: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(request)==len(ack) and 1<=len(request)<=10000 and 0<=bound<=1000 and all(type(x)is int and x in (0,1) for x in request+ack),'binary trace')
    bad=[];pending=[];next_ack=len(ack)+bound+1
    for i in range(len(ack)-1,-1,-1):
        if ack[i]:next_ack=i
        if request[i] and next_ack-i>bound:(bad if i+bound<len(ack) else pending).append(i)
    return result(dict(violations=len(bad),pending=len(pending),passed=not bad and not pending),failed_samples=bad[::-1],pending_samples=pending[::-1],systemverilog_template=f'assert property (@(posedge clk) req |-> ##[0:{bound}] ack);',scope='Assumes binary samples, no reset; pending suffix is not proven. Template not compiled in external HDL simulator.')

def vectors(net: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(len(net['inputs'])<=8,'input bound');out=bittruth(net);n=len(net['inputs']);N=2**n
    v=[dict(stimulus={x:(i>>(n-j-1))&1 for j,x in enumerate(net['inputs'])},expected={x:(a>>i)&1 for x,a in out.items()}) for i in range(N)]
    return result(dict(vectors=N,input_coverage=1.),vectors=v)
