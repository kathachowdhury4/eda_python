"""Original bounded algorithms; no proprietary lookup tables or vendor binaries."""
from typing import Any as _EDAAny
import itertools, math, heapq
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path
from .spec import model,result,require,positive,nonnegative
from .digital import NET,GATES,order,eval_net

@model("D10-F05","Original Hanan-grid rectilinear Steiner optimizer","Exact small-terminal rectilinear Steiner tree by subset dynamic programming on Hanan grid; alternative to FLUTE, no FLUTE tables","grid",dict(terminals=[[0,0],[2,0],[1,2],[1,1]]),dict(length=4.,connected=True))
def steiner_dp(terminals: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    require(2<=len(terminals)<=7 and all(len(p)==2 and all(type(q) is int and abs(q)<=100000 for q in p) for p in terminals),"2–7 integer terminals required")
    points=[tuple(x) for x in terminals];require(len(set(points))==len(points),"Distinct terminals")
    xs=sorted({a for a,b in points});ys=sorted({b for a,b in points});v=list(itertools.product(xs,ys));idx={p:i for i,p in enumerate(v)};n=len(v);edges={}
    for i,x in enumerate(xs):
        for j,y in enumerate(ys):
            a=idx[x,y]
            if i+1<len(xs):edges[a,idx[xs[i+1],y]]=xs[i+1]-x
            if j+1<len(ys):edges[a,idx[x,ys[j+1]]]=ys[j+1]-y
    rows=[];cols=[];vals=[]
    for (a,b),w in edges.items():rows.extend([a,b]);cols.extend([b,a]);vals.extend([w,w])
    dist,pred=shortest_path(csr_matrix((vals,(rows,cols)),shape=(n,n)),directed=False,return_predecessors=True)
    def path(a: '_EDAAny',b: '_EDAAny') -> 'set[_EDAAny]':
        out=set()
        while a!=b:
            p=int(pred[a,b]);require(p>=0,"Missing grid path");out.add(tuple(sorted((p,b))));b=p
        return out
    k=len(points);dp=np.full((1<<k,n),np.inf);back={}
    for i,p in enumerate(points):
        a=idx[p];dp[1<<i]=dist[a]
        for j in range(n):back[1<<i,j]=("base",a)
    for mask in range(1,1<<k):
        if mask&(mask-1)==0:continue
        best=np.full(n,np.inf);merges=np.zeros(n,dtype=int);sub=(mask-1)&mask
        while sub:
            other=mask^sub
            if sub<other:
                s=dp[sub]+dp[other];better=s<best;best[better]=s[better];merges[better]=sub
            sub=(sub-1)&mask
        costs=best[:,None]+dist
        for j in range(n):
            a=int(costs[:,j].argmin());dp[mask,j]=costs[a,j];back[mask,j]=("merge",a,int(merges[a]))
    def restore(mask: '_EDAAny',j: '_EDAAny') -> '_EDAAny':
        kind,a,*other=back[mask,j];out=path(a,j)
        if kind=="merge":
            sub=other[0];out|=restore(sub,a);out|=restore(mask^sub,a)
        return out
    full=(1<<k)-1;root=int(dp[full].argmin());tree=restore(full,root);length=sum(edges[e] for e in tree)
    adj={a:set() for a in range(n)}
    for a,b in tree:adj[a].add(b);adj[b].add(a)
    reached={root};stack=[root]
    while stack:
        a=stack.pop()
        for b in adj[a]-reached:reached.add(b);stack.append(b)
    require(all(idx[p] in reached for p in points) and math.isclose(length,dp[full,root]),"Steiner reconstruction inconsistency")
    return result(dict(length=length,connected=True,edges=len(tree),nodes=len(reached)),segments=[[list(v[a]),list(v[b])] for a,b in sorted(tree)],method="Hanan grid subset-DP, not FLUTE")

# Good/faulty pairs: 0=0/0, 1=1/1, D=1/0, Dbar=0/1.
PAIR=((0,0),(1,1),(1,0),(0,1))
@model("D16-F16","D/D-bar ATPG constraint search","Single stuck-at fault, D-cube propagation and internal signal justification by finite-domain gate constraints and backtracking; max four inputs per gate","binary",dict(net=NET,fault_net="n1",stuck=0),dict(detected=True))
def dalgorithm(net: '_EDAAny',fault_net: 'str',stuck: 'int') -> 'dict[str, _EDAAny]':
    seq=order(net);names=net["inputs"]+[g["id"] for g in seq];require(fault_net in names and type(stuck) is int and stuck in (0,1),"Invalid stuck-at fault")
    require(all(len(g["args"])<=4 and len(set(g["args"]))==len(g["args"]) for g in seq),"Repeated fanin or gate arity exceeds D-cube limit")
    initial={s:set(range(4)) for s in names}
    for s in net["inputs"]:initial[s]={0,1} if s!=fault_net else ({0,2} if stuck==0 else {1,3})
    relations=[]
    for g in seq:
        signals=g["args"]+[g["id"]];rows=[]
        for tup in itertools.product(range(4),repeat=len(g["args"])):
            good=int(GATES[g["op"]]([PAIR[x][0] for x in tup]));bad=stuck if g["id"]==fault_net else int(GATES[g["op"]]([PAIR[x][1] for x in tup]));rows.append(tup+(PAIR.index((good,bad)),))
        relations.append((signals,rows))
    visits=0
    def propagate(dom: '_EDAAny') -> '_EDAAny':
        change=True
        while change:
            change=False
            for signals,rows in relations:
                allowed=[r for r in rows if all(a in dom[s] for s,a in zip(signals,r))]
                if not allowed:return False
                for i,s in enumerate(signals):
                    new=dom[s]&{r[i] for r in allowed}
                    if new!=dom[s]:dom[s]=new;change=True
        return all(dom.values())
    def search(dom: '_EDAAny') -> '_EDAAny':
        nonlocal visits
        visits+=1;require(visits<=50000,"ATPG search budget exhausted; not untestable proof")
        if not propagate(dom):return None
        undecided=[s for s in names if len(dom[s])>1]
        if not undecided:return dom
        s=min(undecided,key=lambda x:(len(dom[x]),0 if x in net["inputs"] else 1,x))
        for a in sorted(dom[s]):
            d={k:set(v) for k,v in dom.items()};d[s]={a};out=search(d)
            if out is not None:return out
        return None
    for target in net["outputs"]:
        dom={k:set(v) for k,v in initial.items()};dom[target]&={2,3}
        if not dom[target]:continue
        found=search(dom)
        if found is not None:
            vector={s:PAIR[next(iter(found[s]))][0] for s in net["inputs"]};good=eval_net(net,vector,sequence=seq);bad=eval_net(net,vector,(fault_net,stuck),seq);require(good!=bad,"Independent binary fault simulation rejected vector")
            return result(dict(detected=True,search_nodes=visits),vector=vector,good_outputs=good,faulty_outputs=bad,dcube={s:("0","1","D","Dbar")[next(iter(found[s]))] for s in names})
    return result(dict(detected=False,search_nodes=visits),vector=None,proof="bounded exhaustive D-cube constraint search")

@model("D19-F08","Original regularized second-order gradient tree boosting","Squared-error gradient/Hessian trees, L2 leaf weights, split gain, learning rate, deterministic inference; original bounded XGBoost-style method, not upstream XGBoost","ML",dict(x=[[0.],[1.],[2.],[3.]],y=[0.,0.,2.,2.],query=[[0.],[3.]],trees=4,max_depth=2,learning_rate=.5,reg_lambda=0.,gamma=0.,min_child=1),dict(train_rmse=.0625),rtol=1e-8)
def gradient_trees(x: 'list[_EDAAny]',y: 'list[_EDAAny]',query: 'list[_EDAAny]',trees: 'int',max_depth: 'int',learning_rate: 'float',reg_lambda: 'float',gamma: 'float',min_child: 'int') -> 'dict[str, _EDAAny]':
    X=np.asarray(x,float);Y=np.asarray(y,float);Q=np.asarray(query,float)
    require(X.ndim==Q.ndim==2 and Y.shape==(len(X),) and 2<=len(X)<=2000 and 1<=X.shape[1]<=32 and Q.shape[1]==X.shape[1] and 1<=len(Q)<=2000,"Matrix shape/budget")
    require(np.isfinite(X).all() and np.isfinite(Y).all() and np.isfinite(Q).all(),"Finite data")
    require(1<=trees<=100 and 1<=max_depth<=6 and 1<=min_child<=len(X) and 0<learning_rate<=1,"Boosting controls");nonnegative(reg_lambda=reg_lambda,gamma=gamma)
    base=float(Y.mean());pred=np.full(len(Y),base);out=np.full(len(Q),base);forest=[]
    def estimate(node: '_EDAAny',A: '_EDAAny') -> '_EDAAny':
        if "leaf" in node:return np.full(len(A),node["leaf"])
        m=A[:,node["feature"]]<=node["threshold"];p=np.empty(len(A));p[m]=estimate(node["left"],A[m]);p[~m]=estimate(node["right"],A[~m]);return p
    for _ in range(trees):
        g=pred-Y
        def train(ids: '_EDAAny',depth: '_EDAAny') -> 'dict[str, _EDAAny]':
            G=float(g[ids].sum());N=len(ids);leaf=-G/(N+reg_lambda)
            if depth>=max_depth or N<2*min_child:return {"leaf":leaf}
            best=None;best_gain=0.
            for f in range(X.shape[1]):
                si=ids[np.argsort(X[ids,f],kind="stable")];val=X[si,f];c=np.cumsum(g[si])
                for j in range(min_child,N-min_child+1):
                    if val[j-1]==val[j]:continue
                    L=float(c[j-1]);R=G-L;gain=.5*(L*L/(j+reg_lambda)+R*R/(N-j+reg_lambda)-G*G/(N+reg_lambda))-gamma
                    if gain>best_gain+1e-15:best_gain=gain;best=(f,float(val[j-1]+(val[j]-val[j-1])/2),si[:j],si[j:])
            if best is None:return {"leaf":leaf}
            f,t,L,R=best;return {"feature":f,"threshold":t,"gain":best_gain,"left":train(L,depth+1),"right":train(R,depth+1)}
        node=train(np.arange(len(X)),0);forest.append(node);pred+=learning_rate*estimate(node,X);out+=learning_rate*estimate(node,Q)
    return result(dict(train_rmse=np.sqrt(np.mean((Y-pred)**2)),trees=len(forest),baseline_rmse=np.sqrt(np.mean((Y-base)**2))),predictions=out,model_card={"algorithm":"original_squared_error_second_order_tree_boosting","base_score":base,"learning_rate":learning_rate,"trees":forest})
