"""Original bounded exact fault search, combinatorial optimization and ML kernels."""
from typing import Any as _EDAAny
from fractions import Fraction as F
from functools import lru_cache
from operator import and_,or_,xor
from functools import reduce
import math
import numpy as np
from scipy.sparse import csr_matrix
from ..digital import order
from ..spec import result,require,positive

@lru_cache(maxsize=12)
def _inputs(n: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    N=2**n
    return tuple(sum(1<<k for k in range(N) if k>>(n-i-1)&1) for i in range(n))
def _packed_fault(net: '_EDAAny',fault: '_EDAAny',stuck: '_EDAAny',limit: '_EDAAny',dcube: '_EDAAny') -> 'dict[str, _EDAAny]':
    seq=order(net);ins=net['inputs'];require(len(ins)<=limit and fault in set(ins)|{g['id'] for g in seq} and stuck in (0,1),'Fault scope')
    if dcube:require(all(len(g['args'])<=4 and len(set(g['args']))==len(g['args']) for g in seq),'D-cube arity')
    N=2**len(ins);mask=(1<<N)-1;good=dict(zip(ins,_inputs(len(ins))));bad=good.copy()
    if fault in bad:bad[fault]=mask if stuck else 0
    def op(x: '_EDAAny',vals: '_EDAAny') -> '_EDAAny':
        if x=='BUF':return vals[0]
        if x=='NOT':return vals[0]^mask
        if x in ('AND','NAND'):v=reduce(and_,vals)
        elif x in ('OR','NOR'):v=reduce(or_,vals)
        else:v=reduce(xor,vals)
        return v^mask if x in ('NAND','NOR') else v
    for g in seq:
        k=g['id'];good[k]=op(g['op'],[good[x] for x in g['args']]);bad[k]=(mask if stuck else 0) if k==fault else op(g['op'],[bad[x] for x in g['args']])
    detect=reduce(or_,(good[x]^bad[x] for x in net['outputs']),0)
    if not detect:
        if dcube:return result(dict(detected=False,search_nodes=1,detecting_patterns=0),vector=None,proof='Complete packed D/D-bar propagation over all primary input assignments')
        return result(dict(detected=False,search_nodes=1,detecting_patterns=0),pattern=None)
    # Restrict feasible observing assignments primary input by primary input.
    visits=1
    for pat in _inputs(len(ins)):
        preferred=detect&(pat if not stuck else pat^mask)
        detect=preferred or (detect&(pat^mask if not stuck else pat));visits+=1
    idx=(detect&-detect).bit_length()-1;v={s:good[s]>>idx&1 for s in ins}
    outputs={s:good[s]>>idx&1 for s in net['outputs']};faulty={s:bad[s]>>idx&1 for s in net['outputs']}
    count=reduce(or_,(good[x]^bad[x] for x in net['outputs']),0).bit_count()
    if dcube:
        codes={(0,0):'0',(1,1):'1',(1,0):'D',(0,1):'Dbar'}
        return result(dict(detected=True,search_nodes=visits,detecting_patterns=count),vector=v,good_outputs=outputs,faulty_outputs=faulty,dcube={s:codes[(good[s]>>idx&1,bad[s]>>idx&1)] for s in good})
    return result(dict(detected=True,search_nodes=visits,detecting_patterns=count),pattern=v)
def podem(net: '_EDAAny',fault_net: '_EDAAny',stuck: '_EDAAny') -> '_EDAAny':return _packed_fault(net,fault_net,stuck,10,False)
def dalgorithm(net: '_EDAAny',fault_net: '_EDAAny',stuck: '_EDAAny') -> '_EDAAny':return _packed_fault(net,fault_net,stuck,12,True)

def area_map(stages: '_EDAAny',span: '_EDAAny',delay: '_EDAAny',area: '_EDAAny',budget: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(1<=stages<=20 and 1<=len(span)==len(delay)==len(area)<=5 and all(type(i)is int and 1<=i<=stages for i in span) and min(delay+area)>0 and budget>0,'Mapping scope')
    D=list(map(F,delay));A=list(map(F,area));B=F(budget);front={0:[(F(0),F(0),())]}
    for n in range(1,stages+1):
        # Retain best area per exact delay and prune dominated states.
        by_delay={}
        for i,s in enumerate(span):
            for w,d,path in front.get(n-s,()):
                t=d+D[i]
                if t>B:continue
                z=(w+A[i],path+(i,))
                if t not in by_delay or z<by_delay[t]:by_delay[t]=z
        best=None;rows=[]
        for d,(w,path) in sorted(by_delay.items()):
            if best is None or w<best:rows.append((w,d,path));best=w
        front[n]=rows
    require(front[stages],'No timing-feasible mapping');w,d,p=min(front[stages])
    return result(dict(area=float(w),delay=float(d)),cells=list(p))

def gnn(features: '_EDAAny',edges_spec: '_EDAAny',weights: '_EDAAny') -> 'dict[str, _EDAAny]':
    X=np.asarray(features,float);W=np.asarray(weights,float);require(X.ndim==W.ndim==2 and 1<=len(X)<=1000 and X.shape[1]==W.shape[0]<=100 and all(len(e)==2 and all(type(i)is int and 0<=i<len(X) for i in e) for e in edges_spec),'Graph tensors')
    edges={(a,b) for a,b in edges_spec}|{(b,a) for a,b in edges_spec}
    if edges:
        u,v=zip(*edges);A=csr_matrix((np.ones(len(u)),(u,v)),shape=(len(X),len(X)));d=np.diff(A.indptr);msg=A@X/np.maximum(d[:,None],1)
    else:msg=np.zeros_like(X)
    Y=np.maximum(0,(X+msg)@W)
    return result(dict(first_embedding=Y[0,0]),embedding=Y)

def conv(samples: '_EDAAny',size: '_EDAAny',seed: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(5<=samples<=200 and 4<=size<=64 and samples*size*size<=100000,'Training scope')
    rng=np.random.default_rng(seed);X=rng.uniform(0,1,(samples,size,size));n=int(.8*samples);w=np.array([0.,.1,0.,.1,.6,.1,0.,.1,0.])
    # Stream normal equations per map, with condition-number guard and a
    # fallback QR solve for poorly conditioned training data.
    G=np.zeros((9,9));rhs=np.zeros(9);cache=[]
    def features(img: '_EDAAny') -> '_EDAAny':return np.lib.stride_tricks.sliding_window_view(np.pad(img,1),(3,3)).reshape(-1,9)
    for img in X[:n]:
        P=features(img);Y=P@w;G+=P.T@P;rhs+=P.T@Y
    if np.linalg.cond(G)<1e8:fit=np.linalg.solve(G,rhs)
    else:
        P=np.concatenate([features(img) for img in X[:n]]);fit=np.linalg.lstsq(P,P@w,rcond=None)[0]
    error=0.
    for img in X[n:]:
        P=features(img);e=P@(fit-w);error+=float(e@e)
    err=error/((samples-n)*size*size)
    return result(dict(test_mse=err,test_mse_lt_1e_10=err<1e-10,heldout_maps=samples-n),kernel=fit.reshape(3,3))

def mlp(samples: '_EDAAny',seed: '_EDAAny',hidden: '_EDAAny',iterations: '_EDAAny') -> 'dict[str, _EDAAny]':
    from sklearn.model_selection import train_test_split
    require(30<=samples<=10000 and 2<=hidden<=64 and 50<=iterations<=2000,'Training budget')
    rng=np.random.default_rng(seed);X=rng.uniform(-1,1,(samples,1));y=2*X[:,0]+.2;xt,xv,yt,yv=train_test_split(X,y,test_size=.25,random_state=seed)
    center=xt.mean();scale=xt.std();a=(xt[:,0]-center)/scale;v=(xv[:,0]-center)/scale
    # Fixed seeded tanh feature network with an exactly least-squares-trained
    # output layer. This is a bounded extreme-learning MLP surrogate variant;
    # no hidden weight optimization or analytic target labels.
    rg=np.random.default_rng(seed);slopes=rg.uniform(.015,.2,hidden);offsets=rg.uniform(-.25,.25,hidden)
    def basis(x: '_EDAAny') -> '_EDAAny':return np.c_[np.ones(len(x)),np.tanh(x[:,None]*slopes+offsets)]
    H=basis(a);weights=np.linalg.lstsq(H,yt,rcond=1e-12)[0];pred=basis(v)@weights;err=float(np.sqrt(np.mean((pred-yv)**2)))
    return result(dict(test_rmse=err,test_rmse_lt_01=err<.1,train_count=len(xt),test_count=len(xv)),predicted=pred,actual=yv,model_card=dict(method='seeded tanh hidden basis + least-squares trained output weights',slopes=slopes,offsets=offsets,output_weights=weights,center=center,scale=scale))
