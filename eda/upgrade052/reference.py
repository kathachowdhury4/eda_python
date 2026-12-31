"""Independent replay and mathematical certificates for the learning engines."""
from typing import Any as _EDAAny
import math
import numpy as np
from . import learning as l,optimization as a

def close(x: '_EDAAny',y: '_EDAAny',atol: 'float'=1e-9) -> 'bool | None':
    try:return bool(np.allclose(x,y,rtol=1e-8,atol=atol,equal_nan=False))
    except (TypeError,ValueError):return False

def tree_verify(t: '_EDAAny',X: '_EDAAny',z: '_EDAAny',ids: '_EDAAny',depth: '_EDAAny',max_depth: '_EDAAny',reg: 'float'=0.,gamma: 'float'=0.,minchild: 'int'=1) -> '_EDAAny':
    if t['count']!=len(ids):return False
    y=z[ids];S=math.fsum(y);n=len(ids)
    if 'leaf' in t:return close(t['leaf'],S/(n+reg))
    if depth>=max_depth:return False
    f=t['feature'];cut=t['threshold'];mask=X[ids,f]<=cut;L,R=ids[mask],ids[~mask]
    if min(len(L),len(R))<minchild:return False
    gain=.5*(math.fsum(z[L])**2/(len(L)+reg)+math.fsum(z[R])**2/(len(R)+reg)-S*S/(n+reg))-gamma
    return gain>0 and close(t['gain'],gain) and tree_verify(t['left'],X,z,L,depth+1,max_depth,reg,gamma,minchild) and tree_verify(t['right'],X,z,R,depth+1,max_depth,reg,gamma,minchild)
def pred(t: '_EDAAny',row: '_EDAAny') -> '_EDAAny':
    while 'leaf' not in t:t=t['left'] if row[t['feature']]<=t['threshold'] else t['right']
    return t['leaf']
def values(t: '_EDAAny',X: '_EDAAny') -> '_EDAAny':return np.array([pred(t,row) for row in X])
def reg_metrics(p: '_EDAAny',o: '_EDAAny',X: '_EDAAny',Y: '_EDAAny',G: '_EDAAny',tr: '_EDAAny',te: '_EDAAny',U: '_EDAAny',V: '_EDAAny') -> '_EDAAny':
    m=o['metrics'];actual=Y[te];ss=np.sum((actual-U)**2);den=np.sum((actual-actual.mean())**2);r2=1-ss/den if den else float(ss==0)
    return close(o['predictions'],V) and close(o['series']['predicted'],U) and close(o['series']['actual'],actual) and close(m['first_prediction'],V[0]) and close(m['heldout_mae'],np.mean(abs(actual-U))) and close(m['heldout_r2'],r2) and m['train_count']==tr.sum() and m['test_count']==te.sum() and sorted(o['provenance']['training_groups'])==sorted(set(G[tr])) and str(p['heldout'])==o['provenance']['heldout_group']
def certify(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]') -> '_EDAAny':
    m=o['metrics']
    handler = _REFERENCE_STRATEGIES.get(fid)
    if handler is not None:
        return handler(fid, p, o, m)
    raise KeyError(fid)

ST=dict(x=[[0.],[1.],[2.],[3.],[4.],[5.]],y=[0.,1.,4.,9.,16.,25.],groups=['a','a','b','b','h','h'],heldout='h',predict=[[.5],[2.5]])
D={
'D19-F06':(l.forest,dict(**ST,trees=12,seed=13),'Original bootstrap CART, OOB uncertainty and group holdout'),
'D19-F07':(l.boost,dict(**ST,trees=12,seed=13),'Original residual CART boosting and stage loss'),
'D19-F08':(l.gradient_trees,dict(x=[[0.],[1.],[2.],[3.],[4.]],y=[0.,1.,3.,4.,5.],query=[[.5],[3.5]],trees=5,max_depth=2,learning_rate=.4,reg_lambda=.2,gamma=.01,min_child=1),'Scaled original second-order tree boosting, split gain certificate'),
'D19-F09':(l.svr,dict(**ST,c=2.,epsilon=.15),'Original epsilon SVR dual optimization, primal-dual certificate'),
'D19-F11':(l.gnn,dict(features=[[1.,-1.],[2.,1.],[-3.,2.]],edges_spec=[[0,1],[1,2],[0,1]],weights=[[1.,2.],[-2.,1.]]),'Sparse graph message passing with explicit neighborhood and activation'),
'D19-F16':(l.isolation,dict(x=[[0.],[.01],[.02],[.03],[100.],[101.]],contamination=.3,seed=42),'Original isolation forest with seeded partition and depth certificate'),
'D19-F21':(a.genetic,dict(target=[1.,-1.,.5],bound=2.,population=28,generations=30,seed=4),'Dimensionless tournament genetic search, elitism and objective gap'),
'D19-F23':(a.pso,dict(target=[1.,-1.,.5],bound=2.,particles=28,iterations=30,seed=4),'Dimensionless bounded swarm, adaptive inertia and objective gap'),
'D19-F24':(a.anneal,dict(grid=[-5.,-2.,0.,2.,5.],target=1.3,iterations=200,seed=4),'Scaled annealing with finite global objective bound'),
'D19-F25':(a.rl,dict(episodes=100,seed=42,alpha=.4,gamma=.95),'Tabular Q learning with exact Bellman and policy evidence'),
}


def _certify_d19_f06_d19_f07_d19_f09_d19_f08(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    card=o['model_card'];X=np.array(p['x'],float);Y=np.array(p['y'],float)
    if fid=='D19-F08':tr=np.ones(len(Y),bool);Q=np.array(p['query'],float);te=~tr
    else:
        G=np.array(p['groups']);tr=G!=p['heldout'];te=~tr;Q=np.array(p['predict'],float)
    A=X[tr]
    if fid=='D19-F09':
        ctr=np.mean(A.astype(np.longdouble),axis=0);scale=np.sqrt(np.mean((A.astype(np.longdouble)-ctr)**2,axis=0));scale[scale==0]=1
        Z=np.asarray((A-ctr)/scale,float);b=np.array(card['dual']);C=card['C_normalized'];eps=card['epsilon_normalized'];B=card['target_base'];S=card['target_scale'];bias=card['normalized_bias'];g=card['gamma'];z=(Y[tr]-B)/S
        if not (close(card['feature_center'],ctr) and close(card['feature_scale'],scale) and close(B,np.mean(Y[tr])) and close(C,p['c']/S) and close(eps,p['epsilon']/S) and close(g,1/(Z.shape[1]*Z.var()) if Z.var() else 1.) and abs(b.sum())<=1e-7 and np.max(abs(b))<=C+1e-8):return False
        def kernel(U: '_EDAAny',V: '_EDAAny') -> '_EDAAny':return np.exp(-g*np.sum((U[:,None,:]-V[None,:,:])**2,axis=2))
        raw=kernel(Z,Z)@b;norm=b@raw;pr=.5*norm+C*np.maximum(0,abs(z-raw-bias)-eps).sum();du=z@b-eps*abs(b).sum()-.5*norm
        if pr-du>1e-5*max(1.,abs(pr),abs(du)) or not close(card['primal'],pr) or not close(card['dual_objective'],du):return False
        def infer(U: '_EDAAny') -> '_EDAAny':return B+S*(bias+kernel(np.asarray((U-ctr)/scale,float),Z)@b)
        return reg_metrics(p,o,X,Y,G,tr,te,infer(X[te]),infer(Q))
    B=card['base_score'];S=card['target_scale'];z=(Y[tr]-B)/S;trees=card['trees']
    if not close(B,np.mean(Y[tr])) or S<=0 or len(trees)!=p['trees']:return False
    if fid=='D19-F06':
        seeds=np.random.default_rng(p['seed']).integers(0,2**32,size=p['trees'],dtype=np.uint64)
        if list(map(int,seeds))!=card['tree_seeds']:return False
        U=[];V=[];oob=[[] for _ in A]
        for t,ss in zip(trees,seeds):
            ids=np.random.default_rng(int(ss)).integers(len(A),size=len(A))
            if not tree_verify(t,A,z,ids,0,12):return False
            U.append(values(t,X[te]));V.append(values(t,Q))
            for i in set(range(len(A)))-set(ids):oob[i].append(pred(t,A[i]))
        if o['oob_counts']!=list(map(len,oob)):return False
        for v,x in zip(o['oob_predictions'],oob):
            if not (v is None if not x else close(v,B+S*np.mean(x))):return False
        return close(o['prediction_std'],S*np.std(V,axis=0)) and reg_metrics(p,o,X,Y,G,tr,te,B+S*np.mean(U,axis=0),B+S*np.mean(V,axis=0))
    F=np.zeros(len(A));V=np.zeros(len(Q));U=np.zeros(te.sum());hist=[];lr=card['learning_rate'];reg=p.get('reg_lambda',0.);gamma=float(np.longdouble(p.get('gamma',0.))/np.longdouble(S)**2);d=p.get('max_depth',3);minimum=p.get('min_child',1)
    for t in trees:
        if not tree_verify(t,A,z-F,np.arange(len(A)),0,d,reg,gamma,minimum):return False
        F+=lr*values(t,A);V+=lr*values(t,Q);U+=lr*values(t,X[te]);hist.append(np.sqrt(np.mean((z-F)**2))*S)
    if not close(o['training_rmse_history'],hist):return False
    if fid=='D19-F08':return close(m['train_rmse'],hist[-1]) and close(o['predictions'],B+S*V) and close(m['baseline_rmse'],np.sqrt(np.mean(z*z))*S)
    return reg_metrics(p,o,X,Y,G,tr,te,B+S*U,B+S*V)


def _certify_d19_f11(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    X=np.array(p['features']);W=np.array(p['weights']);neighbors=[set() for _ in X]
    for u,v in p['edges_spec']:neighbors[u].add(v);neighbors[v].add(u)
    M=np.array([np.mean(X[sorted(n)],axis=0) if n else np.zeros(X.shape[1]) for n in neighbors]);P=(X+M)@W;Z=np.maximum(P,0)
    return close(o['embedding'],Z) and close(o['preactivation'],P) and close(o['mean_neighbor_message'],M) and o['neighbor_degree']==list(map(len,neighbors)) and np.array_equal(o['relu_active'],P>0) and close(m['first_embedding'],Z[0,0])


def _certify_d19_f16(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    X=np.array(p['x']);N=len(X);card=o['model_card'];psi=min(256,N);depth=math.ceil(math.log2(psi));seeds=np.random.default_rng(p['seed']).integers(0,2**32,size=100,dtype=np.uint64)
    if card['tree_seeds']!=list(map(int,seeds)) or card['max_depth']!=depth or card['subsample_size']!=psi:return False
    def verify(t: '_EDAAny',ids: '_EDAAny',level: '_EDAAny',rng: '_EDAAny') -> '_EDAAny':
        lo=X[ids].min(axis=0);hi=X[ids].max(axis=0);features=np.flatnonzero(lo<hi)
        if len(ids)<=1 or level>=depth or not len(features):return t.get('size')==len(ids)
        k=int(rng.choice(features));u=rng.random();s=float(np.longdouble(lo[k])+(np.longdouble(hi[k])-lo[k])*u)
        if s>=hi[k]:s=float(lo[k])
        left=ids[X[ids,k]<=s];right=ids[X[ids,k]>s]
        return t['feature']==k and t['threshold']==s and verify(t['left'],left,level+1,rng) and verify(t['right'],right,level+1,rng)
    def H(n: '_EDAAny') -> '_EDAAny':return 0. if n<=1 else 2*(math.fsum(1/i for i in range(1,n))-(n-1)/n)
    def path(t: '_EDAAny',row: '_EDAAny') -> '_EDAAny':
        d=0
        while 'size' not in t:d+=1;t=t['left'] if row[t['feature']]<=t['threshold'] else t['right']
        return d+H(t['size'])
    paths=[]
    for t,ss in zip(card['trees'],seeds):
        rng=np.random.default_rng(int(ss));ids=rng.choice(N,psi,replace=False)
        if not verify(t,ids,0,rng):return False
        paths.append([path(t,row) for row in X])
    if len(paths)!=100:return False
    mean=np.mean(paths,axis=0);scores=2**(-mean/H(psi));th=np.quantile(scores,1-p['contamination']);labels=np.where(scores>th,-1,1)
    return close(o['mean_isolation_depth'],mean) and close(o['anomaly_scores'],scores) and close(o['threshold'],th) and close(o['scores'],th-scores) and np.array_equal(o['labels'],labels) and m['anomalies']==sum(labels==-1)


def _certify_d19_f21_d19_f23(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    b=p['bound'];t=np.array(p['target'])/b;seed=p['seed'];rng=np.random.default_rng(seed);n=p.get('population',p.get('particles'));kmax=p.get('generations',p.get('iterations'));d=len(t);X=rng.uniform(-1,1,(n,d));history=[]
    def score(x: '_EDAAny') -> '_EDAAny':return np.sum((x-t)**2,axis=-1)
    def phys(v: '_EDAAny') -> 'float':return float(np.longdouble(v)*np.longdouble(b)**2)
    if fid=='D19-F21':
        for k in range(kmax):
            f=score(X);ix=np.argsort(f,kind='stable');history.append(phys(f[ix[0]]));tours=rng.integers(n,size=(n-2,2,3));w=rng.random((n-2,d));noise=rng.normal(0,max(.002,.1*(1-k/kmax)),(n-2,d));children=[]
            for i,pair in enumerate(tours):
                a,b0=[X[g[np.argmin(f[g])]] for g in pair];children.append(np.clip(w[i]*a+(1-w[i])*b0+noise[i],-1,1))
            X=np.vstack([X[ix[:2]],children])
        best=X[np.argmin(score(X))]
    else:
        P=X.copy();V=np.zeros_like(X)
        for k in range(kmax):
            f=score(P);j=np.argmin(f);history.append(phys(f[j]));g=P[j];r=rng.random(X.shape);s=rng.random(X.shape);w=.9-.5*k/max(1,kmax-1)
            V=np.clip(w*V+1.5*r*(P-X)+1.5*s*(g-X),-.5,.5);X=np.clip(X+V,-1,1);better=score(X)<f;P[better]=X[better]
        best=P[np.argmin(score(P))]
    v=phys(score(best));history.append(v)
    return close(o['best'],best*b) and close(o['series']['best_objective'],history) and close(m['best_objective'],v) and m['near_optimum']==(v<.01) and close(o['normalized_optimality_gap'],score(best)) and o['objective_lower_bound']==0 and o['evaluations']==n*(kmax+1)


def _certify_d19_f24(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    grid=p['grid'];cost=np.array([(x-p['target'])**2 for x in grid]);span=max(float(max(cost)-min(cost)),np.finfo(float).tiny);rng=np.random.default_rng(p['seed']);cur=best=0;accept=uphill=0
    for k in range(p['iterations']):
        j=int(rng.integers(len(grid)));delta=float(cost[j]-cost[cur])/span
        if delta<=0 or rng.random()<math.exp(-delta/max(1e-6,1-k/p['iterations'])):cur=j;accept+=1;uphill+=delta>0
        if cost[cur]<cost[best]:best=cur
    return o['best_index']==best and m['best_x']==grid[best] and close(m['best_objective'],cost[best]) and o['accepted_moves']==accept and o['uphill_moves']==uphill and close(o['objective_lower_bound'],min(cost)) and close(o['optimality_gap'],cost[best]-min(cost))


def _certify_d19_f25(fid: 'str', p: 'dict[str, _EDAAny]', o: 'dict[str, _EDAAny]', m: 'dict[str, _EDAAny]') -> '_EDAAny':
    Q=np.zeros((4,2));rng=np.random.default_rng(p['seed']);visits=np.zeros((4,2),int);g=p['gamma'];alpha=p['alpha'];goals=0
    def choices(s: '_EDAAny') -> 'list[_EDAAny]':return [1] if s==0 else [0,1]
    def greedy(s: '_EDAAny') -> '_EDAAny':return max(choices(s),key=lambda a:Q[s,a])
    for _ in range(p['episodes']):
        s=0
        for i in range(20):
            if rng.random()<.2:a=1 if s==0 else int(rng.integers(2))
            else:a=greedy(s)
            t=s+2*a-1;visits[s,a]+=1;Q[s,a]=(1-alpha)*Q[s,a]+alpha*((1. if t==3 else -.05)+g*(0. if t==3 else max(Q[t,b] for b in choices(t))));s=t
            if s==3:goals+=1;break
    path=[0]
    for _ in range(10):
        s=path[-1];path.append(s+2*greedy(s)-1)
        if path[-1]==3:break
    S=np.zeros((4,2))
    for _ in range(2000):
        new=S.copy()
        for s in range(3):
            for act in choices(s):
                t=s+2*act-1;new[s,act]=(1. if t==3 else -.05)+g*(0. if t==3 else max(S[t,b] for b in choices(t)))
        if np.array_equal(S,new):break
        S=new
    res=max(abs(Q[s,a]-((1. if s+2*a-1==3 else -.05)+g*(0. if s+2*a-1==3 else max(Q[s+2*a-1,b] for b in choices(s+2*a-1))))) for s in range(3) for a in choices(s))
    return close(o['q_table'],Q) and o['policy_path']==path and m['goal_reached']==(path[-1]==3) and np.array_equal(o['state_action_visits'],visits) and o['episode_goal_count']==goals and close(o['exact_optimal_q'],S) and close(o['bellman_residual'],res) and close(o['optimal_q_sup_error'],np.max(abs(Q-S)))

from types import MappingProxyType as _ReferenceMappingProxy
_REFERENCE_STRATEGIES = _ReferenceMappingProxy({
    'D19-F06': _certify_d19_f06_d19_f07_d19_f09_d19_f08,
    'D19-F07': _certify_d19_f06_d19_f07_d19_f09_d19_f08,
    'D19-F09': _certify_d19_f06_d19_f07_d19_f09_d19_f08,
    'D19-F08': _certify_d19_f06_d19_f07_d19_f09_d19_f08,
    'D19-F11': _certify_d19_f11,
    'D19-F16': _certify_d19_f16,
    'D19-F21': _certify_d19_f21_d19_f23,
    'D19-F23': _certify_d19_f21_d19_f23,
    'D19-F24': _certify_d19_f24,
    'D19-F25': _certify_d19_f25,
})
